use super::*;
use crate::{BigRat, Rat, plane_name_exact};

fn r(n: i128) -> Rat {
    Rat::from_int(n)
}

/// The cylinder on the z axis, its seam along x, of squared radius `r2`.
fn rod(r2: BigRat) -> CylinderRat {
    CylinderRat::new([r(0); 3], [r(0), r(0), r(1)], [r(1), r(0), r(0)], r2).expect("a statement")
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
    assert_eq!(dot_rat(&across, &m), Some(r(0)));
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

fn n(v: i128) -> NumDef {
    NumDef::from(r(v))
}

fn root(v: i128) -> NumDef {
    n(v).sqrt().expect("a non-negative radicand")
}

fn hash_of(c: &CylinderDef) -> u64 {
    use core::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    c.hash(&mut h);
    h.finish()
}

/// The cylinder about the line through `(√2, 1, 0)` along `z`, seam along `x`, `r² = 2`.
fn off_rational() -> CylinderDef {
    CylinderDef::new(
        [root(2), n(1), n(0)],
        [r(0), r(0), r(1)],
        [n(1), n(0), n(0)],
        n(2),
    )
    .expect("a cylinder")
}

/// **A statement with a radical in it is a cylinder; only what names no cylinder is refused** —
/// a zero axis, a squared radius that is not positive (one that is zero only by value included),
/// a seam direction along the axis (again by value).
#[test]
fn a_stated_cylinder_is_refused_only_where_it_names_none() {
    let z = [r(0), r(0), r(1)];
    let x = || [n(1), n(0), n(0)];
    let o = || [root(2), root(3), n(0)];
    assert!(CylinderDef::new(o(), z, x(), root(5)).is_some());
    assert!(CylinderDef::new(o(), [r(0); 3], x(), n(1)).is_none());
    assert!(CylinderDef::new(o(), z, x(), n(0)).is_none());
    assert!(CylinderDef::new(o(), z, x(), n(-1)).is_none());
    // √8 − 2√2: zero, and no leaf.
    let zero = root(8).sub(&n(2).mul(&root(2)));
    assert!(zero.as_rat().is_none());
    assert!(CylinderDef::new(o(), z, x(), zero.clone()).is_none());
    assert!(CylinderDef::new(o(), z, x(), n(1).sub(&root(2))).is_none());
    // A seam along the axis, and one whose part across it is zero by value.
    assert!(CylinderDef::new(o(), z, [n(0), n(0), root(2)], n(1)).is_none());
    assert!(CylinderDef::new(o(), z, [zero.clone(), n(0), n(1)], n(1)).is_none());
    assert!(CylinderDef::new(o(), z, [zero, root(2), n(1)], n(1)).is_some());
}

/// **`==` is the statement's, `same_surface` the surface's.** Two spellings of one squared
/// radius, and an origin moved along the axis, are two statements of one surface; a different
/// seam is two statements of one surface too; a different radius or an axis beside it is another
/// surface.
#[test]
fn a_stated_cylinder_has_two_equalities() {
    let z = [r(0), r(0), r(1)];
    let make = |o: [NumDef; 3], e: [NumDef; 3], r2: NumDef| CylinderDef::new(o, z, e, r2).unwrap();
    let x = || [n(1), n(0), n(0)];
    let o = || [root(2), n(1), n(0)];
    let a = make(o(), x(), root(8));
    assert!(a == make(o(), x(), root(8)));
    assert_eq!(hash_of(&a), hash_of(&make(o(), x(), root(8))));
    let respelled = make(o(), x(), n(2).mul(&root(2)));
    let slid = make([root(2), n(1), root(7)], x(), root(8));
    let reseamed = make(o(), [n(0), root(3), n(5)], root(8));
    for (what, b) in [("r²", &respelled), ("origin", &slid), ("seam", &reseamed)] {
        assert!(a != *b, "{what}: another statement");
        assert_ne!(hash_of(&a), hash_of(b), "{what}");
        assert!(
            a.same_surface(b) && b.same_surface(&a),
            "{what}: one surface"
        );
    }
    let wider = make(o(), x(), root(9).add(&root(2)));
    let beside = make([root(2), root(2), n(0)], x(), root(8));
    let tilted = CylinderDef::new(o(), [r(0), r(1), r(1)], x(), root(8)).unwrap();
    for (what, b) in [("r²", &wider), ("origin", &beside), ("axis", &tilted)] {
        assert!(
            a != *b && !a.same_surface(b) && !b.same_surface(&a),
            "{what}"
        );
    }
}

/// **The rational reading is the statement where it is written in rationals, and the cause where
/// it is not** — a radical before a width, so a statement with both is `Irrational`; a radical
/// whose value is rational is still a radical.
#[test]
fn the_rational_reading_names_why_it_has_none() {
    let rat = CylinderRat::new(
        [r(1), r(2), r(3)],
        [r(0), r(0), r(2)],
        [r(1), r(1), r(0)],
        BigRat::square_of(Rat::new(i128::MAX, 3).unwrap()),
    )
    .unwrap();
    let def = CylinderDef::from(&rat);
    assert_eq!(def.rat().as_ref(), Ok(&rat));
    assert!(def == CylinderDef::from(rat.clone()));
    assert_eq!(def.radius_f64(), rat.radius_f64());
    assert_eq!(off_rational().rat(), Err(Carry::Irrational));
    let wide = NumDef::rat(BigRat::square_of(r(i128::MAX)));
    let z = [r(0), r(0), r(1)];
    let x = || [n(1), n(0), n(0)];
    let at = |o: [NumDef; 3], e: [NumDef; 3], r2: NumDef| CylinderDef::new(o, z, e, r2).unwrap();
    assert_eq!(
        at([wide.clone(), n(0), n(0)], x(), n(1)).rat(),
        Err(Carry::Width)
    );
    assert_eq!(
        at([n(0), n(0), n(0)], [wide.clone(), n(0), n(0)], n(1)).rat(),
        Err(Carry::Width)
    );
    // The squared radius is read wide, so its width is no cause.
    assert!(at([n(0), n(0), n(0)], x(), wide.clone()).rat().is_ok());
    // A width and a radical together: the radical is the cause, wherever each stands.
    for def in [
        at([wide.clone(), root(2), n(0)], x(), n(1)),
        at([wide.clone(), n(0), n(0)], x(), root(2)),
        at([wide.clone(), n(0), n(0)], [root(2), n(1), n(0)], n(1)),
    ] {
        assert_eq!(def.rat(), Err(Carry::Irrational));
    }
    // (√2)² is 2, written with a radical.
    let two = root(2).mul(&root(2));
    assert_eq!(
        at([two, n(0), n(0)], x(), n(1)).rat(),
        Err(Carry::Irrational)
    );
}

/// **The radius is `√r²`'s nearest `f64`, whatever `r²` is written as.**
#[test]
fn a_stated_radius_is_its_nearest_f64() {
    assert_eq!(off_rational().radius_f64(), Some(2f64.sqrt()));
    let z = [r(0), r(0), r(1)];
    let with =
        |r2: NumDef| CylinderDef::new([n(0), n(0), n(0)], z, [n(1), n(0), n(0)], r2).unwrap();
    // r² = (1 + √2)² = 3 + 2√2: the radius is 1 + √2.
    let r2 = n(3).add(&n(2).mul(&root(2)));
    assert_eq!(with(r2).radius_f64(), n(1).add(&root(2)).nearest_f64());
    assert_eq!(with(root(2).mul(&root(2))).radius_f64(), Some(2f64.sqrt()));
}
