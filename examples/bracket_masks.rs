use nalgebra::DMatrix;
use topopt::{solve, Settings};

fn main() {
    let (nelx, nely) = (6, 3);

    // Element masks and densities use (y, x) indices.
    let pad = (nely - 1, nelx - 1);
    let opening = (1, 3);
    let mut active = DMatrix::from_element(nely, nelx, false);
    let mut passive = DMatrix::from_element(nely, nelx, false);
    active[pad] = true;
    passive[opening] = true;

    let settings = Settings::new(nelx, nely, 0.5)
        .with_left_bc(true, true)
        .with_bottom_right_load(0.0, -1.0)
        .with_active_elements(active)
        .with_passive_elements(passive);
    let density = solve(settings);

    assert_eq!(density.shape(), (nely, nelx));
    assert_eq!(density[pad], 1.0);
    assert_eq!(density[opening], 0.001);
}
