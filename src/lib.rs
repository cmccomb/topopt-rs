#![warn(clippy::all)]
#![warn(missing_docs)]
#![warn(clippy::missing_docs_in_private_items)]
#![doc = include_str!("../README.md")]

use nalgebra::{DMatrix, DVector};
use nalgebra_sparse::{csc::CscMatrix, factorization::CscCholesky};
mod output;
mod utils;
use utils::{max, min};
pub mod cookbook;
#[cfg(all(test, feature = "mocktave-tests"))]
mod mocktave;

/// The topology optimization solver.
///
/// It takes the following inputs
/// - `nelx`, the number of elements in the *x* direction
/// - `nely`, the number of elements in the *y* direction
/// - `volume_fraction`, the volume fraction of material to be optimized for
/// - `penalty` the penalty weight
/// - `r_min`, the filter radius
/// - `loads`, an optional `nelx+1`-by-`nely+1` matrix of `f64` tuples indicating the load applied to each node in *x*/*y* pairs.
/// - `boundary`, an optional `nelx+1`-by-`nely+1` matrix of `bool` tuples indicating the degrees of freedom of each node in *x*/*y* pairs
/// - `passive`, an optional `nely`-by-`nelx` mask of elements that must remain void
/// - `active`, an optional `nely`-by-`nelx` mask of elements that must remain filled
pub(crate) fn top(
    nelx: usize,
    nely: usize,
    volume_fraction: f64,
    penalty: f64,
    r_min: f64,
    loads: Option<DMatrix<(f64, f64)>>,
    boundary: Option<DMatrix<(bool, bool)>>,
    passive: Option<DMatrix<bool>>,
    active: Option<DMatrix<bool>>,
    x_init: Option<DMatrix<f64>>,
) -> DMatrix<f64> {
    // INITIALIZE
    let mut x: DMatrix<f64> = match x_init {
        Some(matrix) => matrix.clone(),
        None => DMatrix::from_element(nely, nelx, volume_fraction),
    };
    let mut xold: DMatrix<f64>;
    let mut dc: DMatrix<f64> = DMatrix::from_element(nely, nelx, 1.0);
    let mut iter: usize = 0;
    let mut change: f64 = 1.0;

    while change > 0.01 {
        iter += 1;
        xold = x.clone();
        // FE-ANALYSIS
        let u = finite_element(nelx, nely, &x, penalty, &loads, &boundary);

        let mut c = 0.0;
        for ely in 1..=nely {
            for elx in 1..=nelx {
                let n1 = (nely + 1) * (elx - 1) + ely;
                let n2 = (nely + 1) * elx + ely;
                let ueidx = [
                    2 * n1 - 1,
                    2 * n1,
                    2 * n2 - 1,
                    2 * n2,
                    2 * n2 + 1,
                    2 * n2 + 2,
                    2 * n1 + 1,
                    2 * n1 + 2,
                ];
                let ue: DVector<f64> = DVector::from_fn(8, |idx, _jdx| u[ueidx[idx] - 1]);
                let ukeu = (ue.transpose() * lk() * ue)[(0, 0)];
                c += x[(ely - 1, elx - 1)].powf(penalty) * ukeu;
                dc[(ely - 1, elx - 1)] =
                    -penalty * x[(ely - 1, elx - 1)].powf(penalty - 1.0) * ukeu;
            }
        }

        // FILTERING OF SENSITIVITIES
        dc = check(nelx, nely, r_min, &x, &dc);

        // % Design update by the optimality criteria method
        x = optimality_criteria_update(nelx, nely, &x, volume_fraction, &dc, &active, &passive);

        // PRINT RESULTS
        change = (&x - xold).abs().max();
        output::print_progress(iter, c, x.sum() / ((nelx * nely) as f64), change, &x);
    }
    x
}

/// Solve the topology optimization problem specified in `settings`.
///
/// The density matrix has `nely` rows and `nelx` columns. Index it by `(y, x)`,
/// just like the element masks in [`Settings`].
pub fn solve(settings: Settings) -> DMatrix<f64> {
    top(
        settings.nelx,
        settings.nely,
        settings.volume_fraction,
        settings.penalty_weight,
        settings.filter_radius,
        Some(settings.loads),
        Some(settings.boundary),
        Some(settings.passive),
        Some(settings.active),
        Some(settings.x_init),
    )
}

/// Optimality criteria update
pub(crate) fn optimality_criteria_update(
    nelx: usize,
    nely: usize,
    x: &DMatrix<f64>,
    volfrac: f64,
    dc: &DMatrix<f64>,
    active: &Option<DMatrix<bool>>,
    passive: &Option<DMatrix<bool>>,
) -> DMatrix<f64> {
    let mut l1: f64 = 0.0;
    let mut l2: f64 = 100_000.0;
    let delta: f64 = 0.2;
    let mut xnew: DMatrix<f64> = DMatrix::from_element(nelx, nely, 0.0);
    while l2 - l1 > 1e-4 {
        let lmid = 0.5 * (l2 + l1);
        xnew = x.zip_map(dc, |xel, dcel| {
            max(
                0.001,
                max(
                    xel - delta,
                    min(1.0, min(xel + delta, xel * (-dcel / lmid).sqrt())),
                ),
            )
        });

        // Handle active elements
        if let Some(m) = active {
            xnew.zip_apply(m, |xel, ael| {
                if ael {
                    *xel = 1.0;
                }
            });
        }

        // Handle passive elements
        if let Some(m) = passive {
            xnew.zip_apply(m, |xel, pel| {
                if pel {
                    *xel = 0.001;
                }
            });
        }

        if xnew.sum() - volfrac * (nelx as f64) * (nely as f64) > 0.0 {
            l1 = lmid;
        } else {
            l2 = lmid;
        }
    }
    xnew
}

#[cfg(test)]
mod oc_tests {
    use nalgebra::DMatrix;

    #[test]
    fn test_oc() {
        let oc = crate::optimality_criteria_update(
            3,
            3,
            &DMatrix::from_element(3, 3, 1.0),
            0.5,
            &-DMatrix::from_element(3, 3, 0.1),
            &None,
            &None,
        );
        assert!((oc - DMatrix::from_element(3, 3, 0.8)).max() < 0.001)
    }
}

/// Mesh-independency filter
pub(crate) fn check(
    nelx: usize,
    nely: usize,
    rmin: f64,
    x: &DMatrix<f64>,
    dc: &DMatrix<f64>,
) -> DMatrix<f64> {
    let mut dcn: DMatrix<f64> = DMatrix::from_element(nely, nelx, 0.0);
    for idx in 1..=nelx {
        for jdx in 1..=nely {
            let mut sum = 0.0;
            for kdx in max(idx - rmin.floor() as usize, 1)..=min(idx + rmin.floor() as usize, nelx)
            {
                for ldx in
                    max(jdx - rmin.floor() as usize, 1)..=min(jdx + rmin.floor() as usize, nely)
                {
                    let fac = rmin
                        - (((idx as i32 - kdx as i32).pow(2) + (jdx as i32 - ldx as i32).pow(2))
                            as f64)
                            .sqrt();
                    sum += max(0.0, fac as f64);
                    dcn[(jdx - 1, idx - 1)] +=
                        max(0.0, fac as f64) * x[(ldx - 1, kdx - 1)] * dc[(ldx - 1, kdx - 1)];
                }
            }
            dcn[(jdx - 1, idx - 1)] /= x[(jdx - 1, idx - 1)] * sum;
        }
    }
    dcn
}

#[cfg(test)]
mod check_tests {
    use nalgebra::DMatrix;

    #[test]
    fn test_check() {
        assert!(
            (crate::check(
                3,
                3,
                1.5,
                &DMatrix::from_element(3, 3, 1.0),
                &DMatrix::from_element(3, 3, 0.1)
            ) - DMatrix::from_element(3, 3, 0.1))
            .max()
                < 0.001
        )
    }

    #[test]
    fn test_check_realistic() {
        assert!(
            (crate::check(
                2,
                2,
                1.5,
                &DMatrix::from_element(2, 2, 0.5),
                &DMatrix::from_fn(2, 2, |idx, jdx| {
                    let x = [[-165.5927, -25.7591], [-88.0966, -132.6057]];
                    x[idx][jdx]
                }),
            ) - DMatrix::from_fn(2, 2, |idx, jdx| {
                let x = [[-122.4744, -75.5265], [-109.6200, -104.4333]];
                x[idx][jdx]
            }))
            .abs()
            .max()
                < 0.001
        )
    }
}

/// FE Analysis
fn assemble_load_vector(
    nelx: usize,
    nely: usize,
    loads: &Option<DMatrix<(f64, f64)>>,
) -> DVector<f64> {
    let node_count = (nelx + 1) * (nely + 1);
    let mut f: DVector<f64> = DVector::from_element(2 * node_count, 0.0);

    match loads {
        None => {
            f[1] = -1.0;
        }
        Some(load_matrix) => {
            for idx in 0..=nelx {
                for jdx in 0..=nely {
                    let (fx, fy) = load_matrix[(idx, jdx)];
                    let node_index = idx * (nely + 1) + jdx;
                    let dof_index = 2 * node_index;
                    f[dof_index] = fx;
                    f[dof_index + 1] = fy;
                }
            }
        }
    }

    f
}

pub(crate) fn finite_element(
    nelx: usize,
    nely: usize,
    x: &DMatrix<f64>,
    penalty: f64,
    loads: &Option<DMatrix<(f64, f64)>>,
    boundary: &Option<DMatrix<(bool, bool)>>,
) -> DVector<f64> {
    let ke = lk();
    let mut k: DMatrix<f64> = DMatrix::from_element(
        2 * (nelx + 1) * (nely + 1),
        2 * (nelx + 1) * (nely + 1),
        0.0,
    );
    for elx in 1..=nelx {
        for ely in 1..=nely {
            let n1 = (nely + 1) * (elx - 1) + ely;
            let n2 = (nely + 1) * elx + ely;
            let edof = [
                2 * n1 - 1,
                2 * n1,
                2 * n2 - 1,
                2 * n2,
                2 * n2 + 1,
                2 * n2 + 2,
                2 * n1 + 1,
                2 * n1 + 2,
            ];
            for (i, xidx) in edof.iter().enumerate() {
                for (j, yidx) in edof.iter().enumerate() {
                    k[(*xidx - 1, *yidx - 1)] += x[(ely - 1, elx - 1)].powf(penalty) * ke[(i, j)]
                }
            }
        }
    }
    // DEFINE LOADS AND SUPPORTS (HALF MBB-BEAM)
    let mut f = assemble_load_vector(nelx, nely, loads);

    let mut fixeddofs: Vec<usize> = vec![];
    match boundary {
        None => {
            fixeddofs = (1..(2 * (nely + 1))).step_by(2).collect();
            fixeddofs.push(2 * (nelx + 1) * (nely + 1));
        }
        Some(boundary_matrix) => {
            let mut counter: usize = 1;
            for idx in 0..=nelx {
                for jdx in 0..=nely {
                    if boundary_matrix[(idx, jdx)].0 {
                        fixeddofs.push(counter);
                    }

                    if boundary_matrix[(idx, jdx)].1 {
                        fixeddofs.push(counter + 1);
                    }

                    counter += 2;
                }
            }
        }
    }
    fixeddofs.sort_by(|a, b| b.cmp(a));

    // Do magic
    for idx in fixeddofs.to_owned() {
        f = f.remove_row(idx - 1);
        k = k.remove_column(idx - 1);
        k = k.remove_row(idx - 1);
    }

    // Solve matrix
    let k_sparse = CscMatrix::from(&k);
    let u_as_matrix = CscCholesky::factor(&k_sparse)
        .expect("Cannot factor the matrix")
        .solve(&f);
    let mut u: DVector<f64> =
        DVector::from_fn(u_as_matrix.shape().0, |idx, _jdx| u_as_matrix[(idx, 0)]);

    // Undo magic
    fixeddofs.reverse();
    for idx in fixeddofs.to_owned() {
        u = u.insert_row(idx - 1, 0.0);
    }
    u
}

#[cfg(test)]
mod fe_tests {
    use nalgebra::{DMatrix, DVector};

    use crate::Settings;

    #[test]
    fn test_finite_element() {
        let u_from_matlab: DVector<f64> = DVector::from_vec(vec![
            0.0, -5.6222, 0.0, -4.6222, 1.7222, -1.0000, -2.3222, 0.0,
        ]);

        assert!(
            (crate::finite_element(1, 1, &DMatrix::from_element(1, 1, 1.0), 10.0, &None, &None)
                - u_from_matlab)
                .abs()
                .max()
                < 0.001
        );
    }

    #[test]
    fn bottom_right_load_is_applied() {
        let nelx = 2;
        let nely = 2;
        let mut settings = Settings::new(nelx, nely, 0.5);
        let load = (1.5_f64, -3.0_f64);

        settings.with_bottom_right_load(load.0, load.1);

        let force_vector = super::assemble_load_vector(nelx, nely, &Some(settings.loads.clone()));
        let bottom_right_node = nelx * (nely + 1) + nely;
        let dof_index = 2 * bottom_right_node;

        assert!(force_vector[dof_index].abs() > f64::EPSILON);
        assert!(force_vector[dof_index + 1].abs() > f64::EPSILON);
        assert!((force_vector[dof_index] - load.0).abs() <= f64::EPSILON);
        assert!((force_vector[dof_index + 1] - load.1).abs() <= f64::EPSILON);
    }
}

/// Element stiffness matrix
pub(crate) fn lk() -> DMatrix<f64> {
    let elastic_modulus: f64 = 1.0;
    let nu: f64 = 0.3;
    let k = [
        1. / 2. - nu / 6.,
        1. / 8. + nu / 8.,
        -1. / 4. - nu / 12.,
        -1. / 8. + 3. * nu / 8.,
        -1. / 4. + nu / 12.,
        -1. / 8. - nu / 8.,
        nu / 6.,
        1. / 8. - 3. * nu / 8.,
    ];
    DMatrix::from_fn(8, 8, |i, j| {
        let idx = [
            [1, 2, 3, 4, 5, 6, 7, 8],
            [2, 1, 8, 7, 6, 5, 4, 3],
            [3, 8, 1, 6, 7, 4, 5, 2],
            [4, 7, 6, 1, 8, 3, 2, 5],
            [5, 6, 7, 8, 1, 2, 3, 4],
            [6, 5, 4, 3, 2, 1, 8, 7],
            [7, 4, 5, 2, 3, 8, 1, 6],
            [8, 3, 2, 5, 4, 7, 6, 1],
        ];
        elastic_modulus / (1.0 - nu * nu) * k[idx[i][j] - 1]
    })
}

#[cfg(all(test, feature = "mocktave-tests"))]
mod lk_tests {
    #[test]
    fn test_lk() {
        assert!(crate::lk().relative_eq(&crate::mocktave::mocktave_lk(), 1e-10, 0.0))
    }
}

/// Boundary conditions, loads, and elements for a rectangular mesh.
///
/// Node matrices use `(x, y)` indices, with `x` in `0..=nelx` from left to
/// right and `y` in `0..=nely` from top to bottom. Element masks and the
/// density returned by [`solve`] use `(y, x)` indices, with `y` in `0..nely`
/// and `x` in `0..nelx`.
///
/// A 4-by-2 mesh has a 5-by-3 node grid. Fix the left edge and apply a
/// vertical load at the middle node on the right edge.
///
/// ```
/// use topopt::{solve, Settings};
///
/// let settings = Settings::new(4, 2, 0.5)
///     .with_left_bc(true, true)
///     .set_load(4, 1, 0.0, -1.0);
/// let density = solve(settings);
/// assert_eq!(density.shape(), (2, 4)); // 2 rows, 4 columns
/// ```
#[derive(Clone)]
pub struct Settings {
    nelx: usize,
    nely: usize,
    volume_fraction: f64,
    filter_radius: f64,
    penalty_weight: f64,
    loads: DMatrix<(f64, f64)>,
    boundary: DMatrix<(bool, bool)>,
    passive: DMatrix<bool>,
    active: DMatrix<bool>,
    x_init: DMatrix<f64>,
}

impl Default for Settings {
    /// ```
    /// use topopt::Settings;
    /// Settings::default();
    /// ```
    fn default() -> Self {
        Self {
            nelx: 60,
            nely: 20,
            volume_fraction: 0.5,
            filter_radius: 1.5,
            penalty_weight: 3.0,
            loads: DMatrix::from_fn(61, 21, |idx, jdx| {
                if idx == 0 && jdx == 0 {
                    (0.0, -1.0)
                } else {
                    (0.0, 0.0)
                }
            }),
            boundary: DMatrix::from_fn(61, 21, |idx, jdx| {
                if idx == 0 {
                    (true, false)
                } else if idx == 60 && jdx == 20 {
                    (false, true)
                } else {
                    (false, false)
                }
            }),
            passive: DMatrix::from_element(20, 60, false),
            active: DMatrix::from_element(20, 60, false),
            x_init: DMatrix::from_element(20, 60, 0.5),
        }
    }
}

impl Settings {
    /// Specify the number of elements and volume fraction
    /// ```
    /// use topopt::Settings;
    /// Settings::new(60, 20, 0.5);
    /// ```
    pub fn new(nelx: usize, nely: usize, volume_fraction: f64) -> Self {
        Self {
            nelx,
            nely,
            volume_fraction,
            filter_radius: 1.5,
            penalty_weight: 3.0,
            loads: DMatrix::from_element(nelx + 1, nely + 1, (0.0, 0.0)),
            boundary: DMatrix::from_element(nelx + 1, nely + 1, (false, false)),
            passive: DMatrix::from_element(nely, nelx, false),
            active: DMatrix::from_element(nely, nelx, false),
            x_init: DMatrix::from_element(nely, nelx, volume_fraction),
        }
    }

    /// Specify the filter radius. If not specified, the default value is 1.5.
    pub fn with_filter_radius(&mut self, filter_radius: f64) -> Self {
        self.filter_radius = filter_radius;
        self.clone()
    }

    /// Specify the penalty weight. If not specified, the default value is 1.5.
    pub fn with_penalty_weight(&mut self, penalty_weight: f64) -> Self {
        self.penalty_weight = penalty_weight;
        self.clone()
    }

    /// Specify elements that must remain active (i.e., filled). The active element boolean mask
    /// must have shape `nely` &times; `nelx`.
    ///
    /// # Panics
    /// Panics if `mask` does not have `nely` rows and `nelx` columns.
    pub fn with_active_elements(&mut self, mask: DMatrix<bool>) -> Self {
        assert!(
            mask.shape() == (self.nely, self.nelx),
            "The active element boolean mask must have shape (nely, nelx) = ({}, {}), got {:?}",
            self.nely,
            self.nelx,
            mask.shape()
        );
        self.active = mask;
        self.clone()
    }

    /// Specify elements that must remain passive (i.e., void). The passive element boolean mask
    /// must have shape `nely` &times; `nelx`.
    ///
    /// # Panics
    /// Panics if `mask` does not have `nely` rows and `nelx` columns.
    pub fn with_passive_elements(&mut self, mask: DMatrix<bool>) -> Self {
        assert!(
            mask.shape() == (self.nely, self.nelx),
            "The passive element boolean mask must have shape (nely, nelx) = ({}, {}), got {:?}",
            self.nely,
            self.nelx,
            mask.shape()
        );
        self.passive = mask;
        self.clone()
    }

    /// Specify the dimensions of the domain.
    ///
    /// Changing either dimension resets loads, boundary conditions, element masks,
    /// and initial density to the defaults of [`Settings::new`] for the new size.
    /// Volume fraction, filter radius and penalty weight are preserved. Requesting
    /// the current dimensions leaves all settings unchanged.
    pub fn with_size(&mut self, nelx: usize, nely: usize) -> Self {
        if (nelx, nely) != (self.nelx, self.nely) {
            *self = Self {
                filter_radius: self.filter_radius,
                penalty_weight: self.penalty_weight,
                ..Self::new(nelx, nely, self.volume_fraction)
            };
        }
        self.clone()
    }

    /// Specify the dimensions of the domain.
    pub fn with_random_initialization(&mut self) -> Self {
        self.x_init = DMatrix::new_random(self.nely, self.nelx) * self.volume_fraction * 2.0;
        self.clone()
    }
}

/// # Modifying the Boundary Conditions
/// This group of methods provides utilities for changing the boundary conditions. These methods are applied like so:
///```
/// # use topopt::Settings;
/// let settings = Settings::new(120, 30, 0.5)
///     .with_bottom_right_bc(false, true)
///     .with_bottom_left_bc(false, true);
/// ```
impl Settings {
    /// Apply a boundary condition to the left side of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_left_bc(&mut self, x: bool, y: bool) -> Self {
        for jdx in 0..=self.nely {
            self.boundary[(0, jdx)] = (x, y);
        }
        self.clone()
    }

    /// Apply a boundary condition to the right side of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_right_bc(&mut self, x: bool, y: bool) -> Self {
        let rightmost_column = self.nelx;
        for jdx in 0..=self.nely {
            self.boundary[(rightmost_column, jdx)] = (x, y);
        }
        self.clone()
    }

    /// Apply a boundary condition to the top side of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_top_bc(&mut self, x: bool, y: bool) -> Self {
        for idx in 0..=self.nelx {
            self.boundary[(idx, 0)] = (x, y);
        }
        self.clone()
    }

    /// Apply a boundary condition to the bottom side of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_bottom_bc(&mut self, x: bool, y: bool) -> Self {
        for idx in 0..=self.nelx {
            self.boundary[(idx, self.nely)] = (x, y);
        }
        self.clone()
    }

    /// Apply a boundary condition to the vertical midline of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_vertical_midline_bc(&mut self, x: bool, y: bool) -> Self {
        for idx in 0..=self.nelx {
            for jdx in 0..=self.nely {
                if idx == self.nelx / 2 {
                    self.boundary[(idx, jdx)] = (x, y);
                }
            }
        }
        self.clone()
    }

    /// Apply a boundary condition to the horizontal midline of the domain. The arguments define whether or not the nodes are fixed in the _x_ and _y_ directions.
    pub fn with_horizontal_midline_bc(&mut self, x: bool, y: bool) -> Self {
        for idx in 0..=self.nelx {
            for jdx in 0..=self.nely {
                if jdx == self.nely / 2 {
                    self.boundary[(idx, jdx)] = (x, y);
                }
            }
        }
        self.clone()
    }

    /// Apply a boundary condition to the bottom right corner of the domain. The arguments define whether or not the node is fixed in the _x_ and _y_ directions.
    pub fn with_bottom_right_bc(&mut self, x: bool, y: bool) -> Self {
        self.boundary[(self.nelx, self.nely)] = (x, y);
        self.clone()
    }

    /// Apply a boundary condition to the bottom left corner of the domain. The arguments define whether or not the node is fixed in the _x_ and _y_ directions.
    pub fn with_bottom_left_bc(&mut self, x: bool, y: bool) -> Self {
        self.boundary[(0, self.nely)] = (x, y);
        self.clone()
    }

    /// Apply a boundary condition to the top right corner of the domain. The arguments define whether or not the node is fixed in the _x_ and _y_ directions.
    pub fn with_top_right_bc(&mut self, x: bool, y: bool) -> Self {
        self.boundary[(self.nelx, 0)] = (x, y);
        self.clone()
    }

    /// Apply a boundary condition to the top left corner of the domain. The arguments define whether or not the node is fixed in the _x_ and _y_ directions.
    pub fn with_top_left_bc(&mut self, x: bool, y: bool) -> Self {
        self.boundary[(0, 0)] = (x, y);
        self.clone()
    }

    /// Set the supports at every node. The matrix has `nelx + 1` rows and `nely + 1` columns.
    /// At `(x, y)`, where `x` is in `0..=nelx` and `y` is in `0..=nely`, each pair
    /// indicates whether motion is fixed in the x and y directions, respectively.
    pub fn with_bc(&mut self, boundary: DMatrix<(bool, bool)>) -> Self {
        self.boundary = boundary;
        self.clone()
    }

    /// Set the supports at node `(idx, jdx)`. The horizontal index `idx` is in
    /// `0..=nelx` and the vertical index `jdx` is in `0..=nely`. Set `x` or `y`
    /// to `true` to fix motion in that direction.
    pub fn set_bc(&mut self, idx: usize, jdx: usize, x: bool, y: bool) -> Self {
        self.boundary[(idx, jdx)] = (x, y);
        self.clone()
    }
}
/// # Modifying the Load Case
/// This group of methods provides utilities for changing the load case. These methods are applied like so:
///```
/// # use topopt::Settings;
/// let settings = Settings::new(120, 30, 0.5)
///     .with_bottom_right_bc(false, true)
///     .with_bottom_left_bc(false, true)
///     .with_top_middle_load(0.0, -1.0);
/// ```
impl Settings {
    /// Set a load at the bottom right corner of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_bottom_right_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx, self.nely)] = (x, y);
        self.clone()
    }

    /// Set a load at the bottom left corner of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_bottom_left_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(0, self.nely)] = (x, y);
        self.clone()
    }

    /// Set a load at the top right corner of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_top_right_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx, 0)] = (x, y);
        self.clone()
    }

    /// Set a load at the top left corner of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_top_left_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(0, 0)] = (x, y);
        self.clone()
    }

    /// Set a load at the middle of the top side of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_top_middle_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx / 2, 0)] = (x, y);
        self.clone()
    }

    /// Set a load at the middle of the bottom side of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_bottom_middle_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx / 2, self.nely)] = (x, y);
        self.clone()
    }

    /// Set a load at the middle of the right side of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_right_middle_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx, self.nely / 2)] = (x, y);
        self.clone()
    }

    /// Set a load at the middle of the left side of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_left_middle_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(0, self.nely / 2)] = (x, y);
        self.clone()
    }

    /// Set a load at the center of the domain. The argument define loads in the _x_ and _y_ directions.
    pub fn with_centered_load(&mut self, x: f64, y: f64) -> Self {
        self.loads[(self.nelx / 2, self.nely / 2)] = (x, y);
        self.clone()
    }

    /// Set the loads at every node. The matrix has `nelx + 1` rows and `nely + 1` columns.
    /// At `(x, y)`, where `x` is in `0..=nelx` and `y` is in `0..=nely`, each pair
    /// gives the horizontal and vertical load components, respectively.
    pub fn with_loads(&mut self, loads: DMatrix<(f64, f64)>) -> Self {
        self.loads = loads;
        self.clone()
    }

    /// Set the load at node `(idx, jdx)`. The horizontal index `idx` is in
    /// `0..=nelx` and the vertical index `jdx` is in `0..=nely`. The arguments
    /// `x` and `y` give the horizontal and vertical load components.
    pub fn set_load(&mut self, idx: usize, jdx: usize, x: f64, y: f64) -> Self {
        self.loads[(idx, jdx)] = (x, y);
        self.clone()
    }
}

#[cfg(test)]
mod settings_tests {
    use super::*;

    fn configured_settings() -> Settings {
        let mut settings = Settings::new(4, 2, 0.35);
        settings.with_filter_radius(2.5);
        settings.with_penalty_weight(4.0);
        settings.set_load(4, 2, 1.0, -2.0);
        settings.set_bc(4, 2, true, true);
        let mut active = DMatrix::from_element(2, 4, false);
        active[(0, 0)] = true;
        settings.with_active_elements(active);
        let mut passive = DMatrix::from_element(2, 4, false);
        passive[(1, 3)] = true;
        settings.with_passive_elements(passive);
        settings.x_init.fill(0.7);
        settings
    }

    fn assert_settings_eq(actual: &Settings, expected: &Settings) {
        assert_eq!((actual.nelx, actual.nely), (expected.nelx, expected.nely));
        assert_eq!(actual.volume_fraction, expected.volume_fraction);
        assert_eq!(actual.filter_radius, expected.filter_radius);
        assert_eq!(actual.penalty_weight, expected.penalty_weight);
        assert_eq!(actual.loads, expected.loads);
        assert_eq!(actual.boundary, expected.boundary);
        assert_eq!(actual.active, expected.active);
        assert_eq!(actual.passive, expected.passive);
        assert_eq!(actual.x_init, expected.x_init);
    }

    fn check_resize(nelx: usize, nely: usize) {
        let mut settings = configured_settings();
        let resized = settings.with_size(nelx, nely);
        let mut expected = Settings::new(nelx, nely, 0.35);
        expected.with_filter_radius(2.5);
        expected.with_penalty_weight(4.0);
        assert_settings_eq(&settings, &expected);
        assert_settings_eq(&resized, &expected);

        settings.set_load(nelx, nely, 0.0, -1.0);
        settings.set_bc(nelx, nely, true, false);
        assert_eq!(settings.loads[(nelx, nely)], (0.0, -1.0));
        assert_eq!(settings.boundary[(nelx, nely)], (true, false));
        assert_eq!(settings.loads.shape(), (nelx + 1, nely + 1));
        assert_eq!(settings.boundary.shape(), (nelx + 1, nely + 1));
        assert_eq!(settings.active.shape(), (nely, nelx));
        assert_eq!(settings.passive.shape(), (nely, nelx));
        assert_eq!(settings.x_init.shape(), (nely, nelx));
    }

    #[test]
    fn resize_grows_settings_matrices() {
        check_resize(6, 3);
    }

    #[test]
    fn resize_shrinks_settings_matrices() {
        check_resize(2, 1);
    }

    #[test]
    fn resize_one_dimension_resets_settings_matrices() {
        check_resize(4, 3);
        check_resize(3, 2);
    }

    #[test]
    fn resize_same_dimensions_preserves_all_settings() {
        let mut settings = configured_settings();
        let expected = settings.clone();
        let resized = settings.with_size(4, 2);
        assert_settings_eq(&settings, &expected);
        assert_settings_eq(&resized, &expected);
    }

    #[test]
    fn set_load_updates_assembled_vector() {
        let mut settings = Settings::new(2, 2, 0.5);
        let target_idx = 1;
        let target_jdx = 1;
        let load = (3.5_f64, -4.25_f64);

        settings.with_left_bc(true, false);
        settings.with_bottom_right_bc(false, true);
        settings.set_load(target_idx, target_jdx, load.0, load.1);

        // Ensure the configuration remains solvable end-to-end.
        let _ = crate::solve(settings.clone());

        let mut assembled_loads: Vec<f64> = Vec::with_capacity(2 * settings.nelx * settings.nely);
        for idx in 0..settings.nelx {
            for jdx in 0..settings.nely {
                let (fx, fy) = settings.loads[(idx, jdx)];
                assembled_loads.push(fx);
                assembled_loads.push(fy);
            }
        }

        let mut expected = vec![0.0_f64; 2 * settings.nelx * settings.nely];
        let offset = ((target_idx * settings.nely) + target_jdx) * 2;
        expected[offset] = load.0;
        expected[offset + 1] = load.1;

        assert_eq!(assembled_loads, expected);
    }

    #[test]
    fn right_bc_sets_rightmost_column() {
        let mut settings = Settings::new(3, 2, 0.5);
        let fixed_directions = (true, false);

        settings.with_right_bc(fixed_directions.0, fixed_directions.1);

        for jdx in 0..=settings.nely {
            assert_eq!(settings.boundary[(settings.nelx, jdx)], fixed_directions);
        }

        for jdx in 0..=settings.nely {
            assert_eq!(settings.boundary[(settings.nelx - 1, jdx)], (false, false));
        }
    }
}

#[cfg(test)]
mod element_mask_tests {
    use super::*;
    use std::panic::{catch_unwind, AssertUnwindSafe};

    #[test]
    fn accepts_rectangular_masks_and_preserves_element_positions() {
        let mut settings = Settings::new(3, 2, 0.5);
        let mut active = DMatrix::from_element(2, 3, false);
        active[(1, 2)] = true;
        let mut passive = DMatrix::from_element(2, 3, false);
        passive[(0, 1)] = true;

        let configured = settings
            .with_active_elements(active.clone())
            .with_passive_elements(passive.clone());

        assert_eq!(settings.active, active);
        assert_eq!(configured.active, active);
        assert_eq!(configured.passive, passive);

        let updated = optimality_criteria_update(
            3,
            2,
            &DMatrix::from_element(2, 3, 0.5),
            0.5,
            &DMatrix::from_element(2, 3, -1.0),
            &Some(configured.active),
            &Some(configured.passive),
        );
        assert_eq!(updated.shape(), (2, 3));
        assert_eq!(updated[(1, 2)], 1.0);
        assert_eq!(updated[(0, 1)], 0.001);
    }

    #[test]
    fn rejects_invalid_active_masks_before_mutating_settings() {
        let mut settings = Settings::new(3, 2, 0.5);
        let original = DMatrix::from_element(2, 3, true);
        settings.with_active_elements(original.clone());

        // Transposed, undersized, oversized, and empty matrices.
        for shape in [(3, 2), (1, 3), (2, 4), (0, 3), (2, 0)] {
            let result = catch_unwind(AssertUnwindSafe(|| {
                settings.with_active_elements(DMatrix::from_element(shape.0, shape.1, false));
            }));
            let error = result.expect_err("invalid active mask should be rejected by the setter");
            let message = error.downcast_ref::<String>().expect("panic message");
            assert!(message.contains("active element boolean mask"));
            assert!(message.contains("(nely, nelx) = (2, 3)"));
            assert!(message.contains(&format!("got {shape:?}")));
            assert_eq!(settings.active, original);
        }
    }

    #[test]
    fn rejects_invalid_passive_masks_before_mutating_settings() {
        let mut settings = Settings::new(3, 2, 0.5);
        let original = DMatrix::from_element(2, 3, true);
        let configured = settings.with_passive_elements(original.clone());
        assert_eq!(configured.passive, original);

        for shape in [(3, 2), (1, 3), (2, 4), (0, 3), (2, 0)] {
            let result = catch_unwind(AssertUnwindSafe(|| {
                settings.with_passive_elements(DMatrix::from_element(shape.0, shape.1, false));
            }));
            let error = result.expect_err("invalid passive mask should be rejected by the setter");
            let message = error.downcast_ref::<String>().expect("panic message");
            assert!(message.contains("passive element boolean mask"));
            assert!(message.contains("(nely, nelx) = (2, 3)"));
            assert!(message.contains(&format!("got {shape:?}")));
            assert_eq!(settings.passive, original);
        }
    }
}
