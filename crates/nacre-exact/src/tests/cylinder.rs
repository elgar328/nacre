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

/// **A tilt with a component whose nearest `f64` is not normal has no answer**, as every `_f64`
/// realization — `x + z = 0` tilts a rod by `t₀ = −r`, so `r = 10⁻³¹⁰` (below the normal range)
/// and `r = 10³¹⁰` (above it) give `None` though `t₁` is an exact zero; so does the radius itself.
#[test]
fn a_tilt_past_the_normal_range_is_no_answer() {
    use num_bigint::BigInt;
    let ten = BigInt::from(10).pow(620);
    for r2 in [
        num_rational::Ratio::new(BigInt::from(1), ten.clone()),
        num_rational::Ratio::from_integer(ten),
    ] {
        let def = rod(BigRat(r2));
        assert_eq!(rim_tilt_f64(&slope(1), &def), None);
        assert_eq!(def.radius_f64(), None);
    }
}

/// **The scaled part across an axis keeps exactly what is off the axis** — `(m·m)v − (v·m)m`,
/// against `+z` and a non-unit `+z`, and against an axis on no coordinate axis with negative
/// components, where the answer must also be square to the axis.
#[test]
fn the_scaled_part_across_an_axis_removes_the_axial_part() {
    let z = [r(0), r(0), r(1)];
    // Already across: unchanged up to the `m·m` scale (1 here).
    assert_eq!(
        off_axis_scaled_rat(&[r(1), r(0), r(0)], &z),
        Some([r(1), r(0), r(0)])
    );
    // Leaning: `(1, 0, 5)` against `+z` keeps only its `x`.
    assert_eq!(
        off_axis_scaled_rat(&[r(1), r(0), r(5)], &z),
        Some([r(1), r(0), r(0)])
    );
    // A non-unit axis scales but still projects: `(0, 0, 2)` gives `m·m = 4`.
    assert_eq!(
        off_axis_scaled_rat(&[r(3), r(0), r(7)], &[r(0), r(0), r(2)]),
        Some([r(12), r(0), r(0)])
    );
    // `m = (1, 2, 3)`, `v = (4, −5, 6)`: `m·m = 14`, `v·m = 12`, so `14v − 12m`.
    let m = [r(1), r(2), r(3)];
    let across = off_axis_scaled_rat(&[r(4), r(-5), r(6)], &m).expect("narrow");
    assert_eq!(across, [r(44), r(-94), r(48)]);
    assert_eq!(dot3_rat(&across, &m), Some(r(0)));
    // Along the axis, either sense: nothing is across.
    assert_eq!(
        off_axis_scaled_rat(&[r(-3), r(-6), r(-9)], &m),
        Some([r(0); 3])
    );
}

/// **A component that leaves `i128` is `None`** — `(m·m)v` with `m·m = 3` on a component near
/// the ceiling.
#[test]
fn the_scaled_part_across_an_axis_overflows_to_none() {
    let big = Rat::from_int(i128::MAX / 2);
    let m = [r(1), r(1), r(1)];
    assert_eq!(off_axis_scaled_rat(&[r(0), r(0), big], &m), None);
}
