use super::*;
use crate::{BigRat, Rat, plane_name_exact};

fn r(n: i128) -> Rat {
    Rat::from_int(n)
}

/// The cylinder on the z axis, its seam along x, of squared radius `r2`.
fn rod(r2: BigRat) -> CylinderDef {
    CylinderDef::new([r(0); 3], [r(0), r(0), r(1)], [r(1), r(0), r(0)], r2).expect("a statement")
}

/// The plane `x + k·z = 0`.
fn slope(k: i128) -> PlaneName {
    plane_name_exact([r(0); 3], [r(0), r(1), r(0)], [r(k), r(0), r(-1)]).expect("a plane")
}

/// **A tilt is the truth's, each component its nearest `f64`, a zero `+0.0`** — the plane
/// `x + 2z = 0` tilts the rod of radius 3 by `t = −3·(1, 0)/2`; its normal is off `w = ŷ`, so `t₁`
/// is exactly `+0.0`. A plane holding the axis direction (`x = 0`) cuts no circle.
#[test]
fn a_tilt_is_the_truths_nearest_f64s() {
    let rod3 = rod(BigRat::square_of(r(3)));
    let t = rim_tilt_f64(&slope(2), &rod3).expect("oblique");
    assert_eq!(t.map(f64::to_bits), [(-1.5f64).to_bits(), 0.0f64.to_bits()]);
    let along = plane_name_exact([r(0); 3], [r(0), r(1), r(0)], [r(0), r(0), r(1)]).expect("x = 0");
    assert_eq!(rim_tilt_f64(&along, &rod3), None);
}

/// **A component whose nearest `f64` is not normal is `NaN`**, as every `_f64` realization's is —
/// `x + z = 0` tilts a rod by `t₀ = −r`, so `r = 10⁻³¹⁰` (below the normal range) and `r = 10³¹⁰`
/// (above it) read `NaN`, while the exact zero `t₁` stays `+0.0`.
#[test]
fn a_tilt_past_the_normal_range_is_nan() {
    use num_bigint::BigInt;
    let ten = BigInt::from(10).pow(620);
    for r2 in [
        num_rational::Ratio::new(BigInt::from(1), ten.clone()),
        num_rational::Ratio::from_integer(ten),
    ] {
        let t = rim_tilt_f64(&slope(1), &rod(BigRat(r2))).expect("oblique");
        assert!(t[0].is_nan(), "{t:?}");
        assert_eq!(t[1].to_bits(), 0.0f64.to_bits());
    }
}
