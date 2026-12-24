use super::*;

/// The table is the 20-point rule: it integrates every even power up to the 38th.
#[test]
fn the_gauss_points_are_the_rules() {
    for k in 0..20 {
        let sum: f64 = gauss(-1.0, 1.0).map(|(t, w)| w * t.powi(2 * k)).sum();
        let want = 2.0 / f64::from(2 * k + 1);
        assert!(
            (sum / want - 1.0).abs() < 2e-15,
            "x^{}: {sum} {want}",
            2 * k
        );
    }
}
