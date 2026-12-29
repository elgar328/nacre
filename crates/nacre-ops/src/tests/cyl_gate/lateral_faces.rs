//! A lateral face's reach, box and angular extent.

use super::*;

/// **The reach of a lateral face along a direction, and the clearance read off it** — hand
/// geometry, every arm of the two predicates.
///
/// The face: a cylinder on the `z` axis through the origin, radius `1/5`, span `t ∈ [0, 2]`
/// (`z ∈ [0, 2]`). Along `d = (0, 0, 1)` its reach is the span itself (`d·m ≠ 0`, no radial
/// part: `|d⊥| = 0`); along `d = (0, 1, 0)` it is `[−1/5, 1/5]` whatever the span — and with
/// no span at all, which is the only arm a production boolean reaches today.
#[test]
fn a_lateral_faces_reach_and_what_clears_it() {
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let def = nacre_topo::CylinderRat::new(
        [z(0); 3],
        [z(0), z(0), z(1)],
        [z(1), z(0), z(0)],
        nacre_exact::BigRat::from(q(1, 25)), // radius 1/5, as r²
    )
    .unwrap();
    let fp = |span: Option<[Rat; 2]>| Footprint {
        span,
        theta: Theta::Whole,
    };
    let span = Some([z(0), z(2)]);
    // A whole-circle reach is `lo − √ρ² .. hi + √ρ²` with one `ρ²` on both ends.
    let whole = |r: &Reach| {
        assert_eq!(
            r.rho2_lo, r.rho2_hi,
            "a whole circle reaches both ways alike"
        );
        (r.lo, r.hi, r.rho2_hi)
    };
    // Along its own axis: the projected span, no radial reach.
    let along = lateral_reach(&def, &fp(span), &[z(0), z(0), z(1)]).unwrap();
    assert_eq!(whole(&along), (z(0), z(2), z(0)));
    // Across it: a point widened by r² — with or without a span.
    for s in [span, None] {
        let across = lateral_reach(&def, &fp(s), &[z(0), z(1), z(0)]).unwrap();
        assert_eq!(whole(&across), (z(0), z(0), q(1, 25)));
    }
    // No span and a projection that needs one: nothing proved.
    assert!(lateral_reach(&def, &fp(None), &[z(0), z(0), z(1)]).is_none());
    // Slanted, `d = (0, 1, 1)`: `d·m = 1`, `|d⊥|² = 2 − 1 = 1` — span and radial part both.
    let slant = lateral_reach(&def, &fp(span), &[z(0), z(1), z(1)]).unwrap();
    assert_eq!(whole(&slant), (z(0), z(2), q(1, 25)));
    // Reversed, the projection's ends swap and the reach is still stated low end first.
    let back = lateral_reach(&def, &fp(span), &[z(0), z(0), z(-1)]).unwrap();
    assert_eq!(whole(&back), (z(-2), z(0), z(0)));
    // Overflow is `None`, never a verdict.
    assert!(lateral_reach(&def, &fp(span), &[q(i128::MAX / 2, 1); 3]).is_none());

    // Clearance against the across reach, `0 ± 1/5`:
    let reach = lateral_reach(&def, &fp(None), &[z(0), z(1), z(0)]).unwrap();
    assert_eq!(reach_clears(&reach, q(1, 4), z(1)), Some(true)); // past the far end
    assert_eq!(reach_clears(&reach, z(-1), q(-1, 4)), Some(true)); // past the near end
    assert_eq!(reach_clears(&reach, q(1, 5), z(1)), Some(false)); // touches the end: a point
    assert_eq!(reach_clears(&reach, q(-1, 10), q(1, 10)), Some(false)); // inside
    assert_eq!(reach_clears(&reach, q(-1, 10), z(1)), Some(false)); // straddles

    // **An arc reaches less than its circle.** The quarter arc from `(−r, 0)` to
    // `(0, −r)` — the third quadrant, counter-clockwise about `+z`.
    let m = [z(0), z(0), z(1)];
    let arc = RimArc {
        from: [q(-1, 5), z(0), z(0)],
        to: [z(0), q(-1, 5), z(0)],
    };
    assert_eq!(
        arc_contains(&arc, &rat_dir(&[z(-1), z(-1), z(0)]), &m),
        Some(true)
    ); // 225°
    assert_eq!(arc_contains(&arc, &rat_dir(&arc.from), &m), Some(true)); // an end is on it
    assert_eq!(
        arc_contains(&arc, &rat_dir(&[z(0), z(1), z(0)]), &m),
        Some(false)
    ); // 90°
    assert_eq!(
        arc_contains(&arc, &rat_dir(&[z(1), z(-1), z(0)]), &m),
        Some(false)
    ); // 315°
    // A direction carrying a radical — a root of the circle on a line — is read the same way.
    let root =
        |c: [(Rat, Rat); 2]| c.map(|(a, b)| nacre_exact::quad::QuadVal::new(a, b, z(3)).unwrap());
    let [x240, y240] = root([(q(-1, 2), z(0)), (z(0), q(-1, 2))]);
    let [x330, y330] = root([(z(0), q(1, 2)), (q(-1, 2), z(0))]);
    let zq = nacre_exact::quad::QuadVal::from_rat(z(0));
    assert_eq!(arc_contains(&arc, &[x240, y240, zq], &m), Some(true)); // 240°
    assert_eq!(arc_contains(&arc, &[x330, y330, zq], &m), Some(false)); // 330°
    let long = RimArc {
        from: arc.to,
        to: arc.from,
    }; // the other three quarters
    assert_eq!(
        arc_contains(&long, &rat_dir(&[z(1), z(1), z(0)]), &m),
        Some(true)
    );
    assert_eq!(
        arc_contains(&long, &rat_dir(&[z(-1), z(-1), z(0)]), &m),
        Some(false)
    );
    let half = RimArc {
        from: [z(1), z(0), z(0)],
        to: [z(-1), z(0), z(0)],
    }; // exactly a half turn, through +y
    assert_eq!(
        arc_contains(&half, &rat_dir(&[z(0), z(1), z(0)]), &m),
        Some(true)
    );
    assert_eq!(
        arc_contains(&half, &rat_dir(&[z(0), z(-1), z(0)]), &m),
        Some(false)
    );
    let fq = |span: Option<[Rat; 2]>| Footprint {
        span,
        theta: Theta::Arc(arc),
    };
    // `d = +y`: the peak direction `+y` (90°) is off the arc, so the far end is the larger of
    // the ends' `d·v` — `0` at `(−r, 0)` — with no radical; `−y` (270°) is the arc's own end,
    // so the near side keeps `ρ²`.
    let up = lateral_reach(&def, &fq(None), &[z(0), z(1), z(0)]).unwrap();
    assert_eq!(
        (up.lo, up.hi, up.rho2_lo, up.rho2_hi),
        (z(0), z(0), q(1, 25), z(0))
    );
    // `d = −y`: the mirror image.
    let down = lateral_reach(&def, &fq(None), &[z(0), z(-1), z(0)]).unwrap();
    assert_eq!(
        (down.lo, down.hi, down.rho2_lo, down.rho2_hi),
        (z(0), z(0), z(0), q(1, 25))
    );
    // `d = (1, 1, 0)`: `+d⊥` at 45° is off, `−d⊥` at 225° is on; both ends give `−1/5`.
    let diag = lateral_reach(&def, &fq(None), &[z(1), z(1), z(0)]).unwrap();
    assert_eq!(
        (diag.lo, diag.hi, diag.rho2_lo, diag.rho2_hi),
        (z(0), q(-1, 5), q(2, 25), z(0))
    );
    // And what the arc clears that the circle did not: a station at `+1/10` along `+y`.
    assert_eq!(reach_clears(&up, q(1, 10), q(1, 10)), Some(true));
    assert_eq!(reach_clears(&reach, q(1, 10), q(1, 10)), Some(false));
    // Along the axis the arc changes nothing.
    let along_arc = lateral_reach(&def, &fq(span), &[z(0), z(0), z(1)]).unwrap();
    assert_eq!(whole(&along_arc), (z(0), z(2), z(0)));
}

/// **A lateral face's box is stated at any radius** — 0.3, 0.6 and 2.34 on the `z` axis over
/// `z ∈ [0, 2]`, whose roots are rational, and `r² = 2` and `3/10`, whose roots are not: the box is
/// centred on the axis, its side is the radius exactly (`side² = r²`), and along the axis it is the
/// span.
#[test]
fn a_lateral_faces_box_is_stated_at_any_radius() {
    use nacre_exact::NumDef;
    use std::cmp::Ordering;
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    for (r2, rational) in [
        (q(9, 100), true),
        (q(9, 25), true),
        (q(13689, 2500), true),
        (z(2), false),
        (q(3, 10), false),
    ] {
        let def = nacre_topo::CylinderRat::new(
            [z(0); 3],
            [z(0), z(0), z(1)],
            [z(1), z(0), z(0)],
            nacre_exact::BigRat::from(r2),
        )
        .unwrap();
        let fp = Footprint {
            span: Some([z(0), z(2)]),
            theta: Theta::Whole,
        };
        let b = lateral_box(&def, &fp).unwrap_or_else(|| panic!("r² = {r2:?} has a box"));
        for k in 0..2 {
            assert_eq!(
                b.lo[k].neg().cmp_value(&b.hi[k]),
                Ordering::Equal,
                "r² = {r2:?}: the box is centred on the axis"
            );
            assert_eq!(
                b.hi[k].mul(&b.hi[k]).cmp_value(&NumDef::from(r2)),
                Ordering::Equal,
                "r² = {r2:?}: the box's side is the radius"
            );
            assert_eq!(b.hi[k].sign(), nacre_exact::Orient::Positive);
            assert_eq!(b.hi[k].as_rat().is_some(), rational, "r² = {r2:?}");
        }
        for (end, want) in [(&b.lo[2], 0), (&b.hi[2], 2)] {
            assert_eq!(
                end.cmp_value(&NumDef::from(z(want))),
                Ordering::Equal,
                "r² = {r2:?}: along the axis, the span"
            );
        }
        // A box that only touches an end is not apart: the ends are closed.
        if let Some(side) = b.hi[0].as_rat().and_then(nacre_exact::BigRat::narrow) {
            let at = [side, z(0), z(0)];
            assert!(
                !b.apart_from(&at, &at),
                "r² = {r2:?}: touching the high end"
            );
            let at = [z(0).checked_sub(side).unwrap(), z(0), z(0)];
            assert!(!b.apart_from(&at, &at), "r² = {r2:?}: touching the low end");
            let past = [side.checked_add(q(1, 1000)).unwrap(), z(0), z(0)];
            assert!(b.apart_from(&past, &past), "r² = {r2:?}: past the high end");
        }
        // The `f64` box holds the stated one, and by no more than a few steps.
        let (lo, hi) = b.reach_f64();
        let r = r2.to_f64().sqrt();
        for k in 0..2 {
            assert!(lo[k] <= -r && hi[k] >= r && hi[k] - lo[k] < 2.0 * r * (1.0 + 1e-14));
        }
    }
}

/// **A box whose ends are wider than a `Rat` is stated all the same** — the base a 17-digit
/// decimal at `10⁻⁷`, the radius `3⁻³⁵`: the end's denominator is the least common multiple of
/// the base's and the root's, past `i128`.
#[test]
fn a_box_end_wider_than_a_rat_is_stated() {
    use nacre_exact::NumDef;
    use std::cmp::Ordering;
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let h = Rat::from_decimal(1.0000000000000001e-7).expect("a decimal");
    let r = q(1, 50_031_545_098_999_707);
    let def = nacre_topo::CylinderRat::new(
        [h, h, z(0)],
        [z(0), z(0), z(1)],
        [z(1), z(0), z(0)],
        nacre_exact::BigRat::square_of(r),
    )
    .unwrap();
    let fp = Footprint {
        span: Some([z(0), z(1)]),
        theta: Theta::Whole,
    };
    assert!(h.checked_sub(r).is_none(), "the end is past a `Rat`");
    let b = lateral_box(&def, &fp).expect("the box is stated");
    let want = NumDef::from(h).sub(&NumDef::from(r));
    assert_eq!(b.lo[0].cmp_value(&want), Ordering::Equal);
    let (lo, hi) = b.reach_f64();
    let (h, r) = (h.to_f64(), r.to_f64());
    assert!(lo[0] <= h - r && lo[0] > (h - r) * (1.0 - 1e-14));
    assert!(hi[0] >= h + r && hi[0] < (h + r) * (1.0 + 1e-14));
}

/// **Each reader of a box reads an end that has a root in it** — a cylinder of radius `√2` about
/// the line through the origin along `(1, 1, 1)`: on every world axis the face reaches
/// `√(r²·2/3) = √(4/3)` past its span, so all three coordinates of every corner carry a radical.
#[test]
fn a_box_with_roots_in_its_ends_is_read_by_each_reader() {
    use nacre_exact::{BigRat, NumDef, Orient};
    use std::cmp::Ordering;
    let z = |v: i128| Rat::from_int(v);
    let def = nacre_topo::CylinderRat::new(
        [z(0); 3],
        [z(1), z(1), z(1)],
        [z(1), z(-1), z(0)],
        BigRat::from(z(2)),
    )
    .unwrap();
    let fp = Footprint {
        span: Some([z(0), z(3)]),
        theta: Theta::Whole,
    };
    let b = lateral_box(&def, &fp).expect("the box is stated");
    for k in 0..3 {
        assert!(
            b.lo[k].as_rat().is_none() && b.hi[k].as_rat().is_none(),
            "axis {k}"
        );
        assert_eq!(b.hi[k].cmp_value(&b.lo[k]), Ordering::Greater);
    }

    // `faces_apart`'s comparison: a rational box a hair beyond the high end on `x` is apart, one
    // a hair short of it is not.
    let (lo_f, hi_f) = b.reach_f64();
    let past = Rat::try_from_f64(hi_f[0]).unwrap();
    let short = Rat::try_from_f64(b.hi[0].lower_f64()).unwrap();
    assert_eq!(NumDef::from(past).cmp_value(&b.hi[0]), Ordering::Greater);
    assert_eq!(NumDef::from(short).cmp_value(&b.hi[0]), Ordering::Less);
    let mid = [z(0); 3];
    let far = |x: Rat| ([x, z(0), z(0)], [x.checked_add(z(1)).unwrap(), z(0), z(0)]);
    let (l, h) = far(past);
    assert!(b.apart_from(&l, &h));
    let (l, h) = far(short);
    assert!(!b.apart_from(&l, &h));
    assert!(!b.apart_from(&mid, &mid));

    // `clear_of`'s reading: the rational box holds the stated one, by a few steps of `f64`.
    let [olo, ohi] = b.outward_rat().expect("ends a `Rat` holds");
    for k in 0..3 {
        assert_ne!(
            NumDef::from(olo[k]).cmp_value(&b.lo[k]),
            Ordering::Greater,
            "axis {k}"
        );
        assert_ne!(
            NumDef::from(ohi[k]).cmp_value(&b.hi[k]),
            Ordering::Less,
            "axis {k}"
        );
        assert!(ohi[k].to_f64() - olo[k].to_f64() <= (hi_f[k] - lo_f[k]) * (1.0 + 1e-12));
        // The wide reading a ring's box takes.
        assert!(b.lo[k].hp(128).is_some() && b.hi[k].hp(128).is_some());
    }

    // `piece_inside`: against a cylinder about `z` whose radius is the far corner's distance from
    // the axis, a hair more and a hair less.
    assert_eq!(
        b.hi[0].add(&b.lo[0]).sign(),
        Orient::Positive,
        "the far corner is the high one"
    );
    let far2 = b.hi[0].mul(&b.hi[0]).add(&b.hi[1].mul(&b.hi[1]));
    let about_z = |r2: f64| {
        nacre_topo::CylinderRat::new(
            [z(0); 3],
            [z(0), z(0), z(1)],
            [z(1), z(0), z(0)],
            BigRat::from(Rat::try_from_f64(r2).unwrap()),
        )
        .unwrap()
    };
    assert!(piece_inside(&def, &fp, &about_z(far2.upper_f64())));
    assert!(!piece_inside(&def, &fp, &about_z(far2.lower_f64())));
}

/// **A line along the axis, against a lateral face's angular extent** — the half turn
/// `(1, 0) → (−1, 0)` counter-clockwise about `+z`, the upper half: a line through `(0, −1)` is shown
/// apart from the face, through `(0, 1)` is not, and neither is a line on an end (a line on a
/// face's end ruling is its edge). The witness is the line's own radial direction
/// ([`separating_dirs`]). The height the point is given at does not matter, a whole circle is never
/// apart from a line, and a second statement running its axis the other way reads the same arc as
/// the lower half — which holds `(0, −1)`.
#[test]
fn a_line_off_a_faces_angular_extent_is_apart_from_it_ends_excluded() {
    let z = Rat::from_int;
    let (o, m) = ([z(0); 3], [z(0), z(0), z(1)]);
    let def =
        nacre_topo::CylinderRat::new(o, m, [z(1), z(0), z(0)], nacre_exact::BigRat::from(z(1)))
            .unwrap();
    let upper = Footprint {
        span: None,
        theta: Theta::Arc(RimArc {
            from: [z(1), z(0), z(0)],
            to: [z(-1), z(0), z(0)],
        }),
    };
    let line = |p: [Rat; 3]| Footprint {
        span: None,
        theta: Theta::at_line(&p, &o, &m).unwrap(),
    };
    for (p, apart) in [
        ([z(0), z(1), z(5)], false),
        ([z(0), z(-1), z(0)], true),
        ([z(1), z(0), z(3)], false),
        ([z(-1), z(0), z(-2)], false),
    ] {
        assert_eq!(pieces_clear(&def, &line(p), &def, &upper), apart, "{p:?}");
        assert_eq!(
            pieces_clear(&def, &upper, &def, &line(p)),
            apart,
            "{p:?} swapped"
        );
        // The witness that decides a line, read three ways.
        assert_eq!(line_apart(&def, &line(p), &upper), Some(apart), "{p:?}");
    }
    let whole = Footprint {
        span: None,
        theta: Theta::Whole,
    };
    assert!(!pieces_clear(
        &def,
        &line([z(0), z(-1), z(0)]),
        &def,
        &whole
    ));
    let flipped = nacre_topo::CylinderRat::new(
        o,
        [z(0), z(0), z(-1)],
        [z(1), z(0), z(0)],
        nacre_exact::BigRat::from(z(1)),
    )
    .unwrap();
    assert!(!pieces_clear(
        &def,
        &line([z(0), z(-1), z(0)]),
        &flipped,
        &upper
    ));
}

/// **A line's angle is its point off the axis**, wherever the axis stands and whichever way it
/// runs: on the axis `(1, 2, 3) + s·(1, 1, 0)`, the point `(3, 2, 3)` is `(1, −1, 0)` off it (its
/// component along the axis, `(1, 1, 0)`, removed).
#[test]
fn a_lines_angle_is_its_point_off_the_axis() {
    let z = Rat::from_int;
    assert_eq!(
        Theta::at_line(
            &[z(3), z(2), z(3)],
            &[z(1), z(2), z(3)],
            &[z(1), z(1), z(0)]
        ),
        Some(Theta::At([z(1), z(-1), z(0)]))
    );
}

/// **A class whose faces cannot be listed still has a piece to ask about** — [`lateral_pieces`]
/// answers an unusable list (here none at all) with one piece of no span and the whole circle, so
/// «every piece is apart» is not an empty truth: a line at any angle is not shown apart from it.
#[test]
fn an_unusable_face_list_is_one_unbounded_piece() {
    let z = Rat::from_int;
    let pieces = lateral_pieces(&[], &[], 0);
    assert_eq!(
        pieces,
        vec![Footprint {
            span: None,
            theta: Theta::Whole
        }]
    );
    let (o, axis) = ([z(0); 3], [z(0), z(0), z(1)]);
    let def =
        nacre_topo::CylinderRat::new(o, axis, [z(1), z(0), z(0)], nacre_exact::BigRat::from(z(1)))
            .unwrap();
    let line = Footprint {
        span: None,
        theta: Theta::at_line(&[z(0), z(-1), z(0)], &o, &axis).unwrap(),
    };
    assert!(!pieces.iter().all(|fp| pieces_clear(&def, &line, &def, fp)));
}

/// **Where a lateral lies on the two sides of a ruling, whatever its edges are curves of.** The shaft of
/// radius 5 about `z`, `|z| ≤ 20`, drilled along `x` with radius 3 through `(0, 0, 2)`: the ruling at
/// `(5, 0)` meets the hole's curve at `−1` and `5`; at `(4, 3)` the curve only comes to the ruling, at `z = 2`,
/// from the side of the lesser `y`, so that side is parted there; at `(24/5, 7/5)` it crosses at
/// `2 ± √(176/25)`. The half of it `y ≤ 0` ends on the ruling at `(5, 0)`: the edges along the ruling stand
/// on neither side, and the half's own arcs end there. What the hole took out of the shaft, `x ≥ 0`, comes
/// to the ruling at `(4, 3)` in the one point: the line lies on none of it.
/// With the axis stated the other way the sides trade places and the heights change sign.
#[test]
fn a_lateral_lies_on_each_side_of_a_ruling() {
    use nacre_exact::QuadVal;
    let z = Rat::from_int;
    let r = |n: i128, d: i128| Rat::new(n, d).expect("a value");
    let v = |x: i128| QuadVal::from_rat(z(x));
    let s = |sign: i128| QuadVal::new(z(2), z(sign), r(176, 25)).expect("a root");
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Body {
        Drilled,
        Half,
        Plug,
    }
    use crate::BoolKind::{Common, Cut};
    let build = |body: Body| {
        let mut m = Model::new();
        let bar = |m: &mut Model, o: [f64; 3], a: [f64; 3], e: [f64; 3], r: f64, h: f64| {
            let [a, e] = [a, e].map(nacre_math::Vector3::from_array);
            crate::fixtures::cylinder_with_seam(m, Point3::from_array(o), a, e, r, h).solid
        };
        let shaft = bar(
            &mut m,
            [0.0, 0.0, -20.0],
            [0.0, 0.0, 1.0],
            [0.0, -1.0, 0.0],
            5.0,
            40.0,
        );
        let hole = bar(
            &mut m,
            [if body == Body::Plug { 0.0 } else { -9.0 }, 0.0, 2.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            3.0,
            18.0,
        );
        let (kind, tool) = match body {
            Body::Drilled | Body::Half => (Cut, hole),
            Body::Plug => (Common, hole),
        };
        let mut s = crate::boolean(&mut m, kind, shaft, tool).expect("built")[0];
        if body == Body::Half {
            let b = crate::fixtures::cuboid(&mut m, [-6.0, 0.0, -21.0], [6.0, 6.0, 21.0]);
            s = crate::boolean(&mut m, Cut, s, b).expect("halved")[0];
        }
        (m, s)
    };
    let (parted, crossed) = (
        vec![[v(-20), v(-1)], [v(5), v(20)]],
        vec![[v(-20), s(-1)], [s(1), v(20)]],
    );
    let shaft = || vec![[v(-20), v(20)]];
    for (body, foot, want, cover) in [
        (
            Body::Drilled,
            [z(5), z(0), z(0)],
            [parted.clone(), parted.clone()],
            parted.clone(),
        ),
        (
            Body::Drilled,
            [z(4), z(3), z(0)],
            [shaft(), vec![[v(-20), v(2)], [v(2), v(20)]]],
            shaft(),
        ),
        (
            Body::Drilled,
            [r(24, 5), r(7, 5), z(0)],
            [crossed.clone(), crossed.clone()],
            crossed,
        ),
        (
            Body::Half,
            [z(5), z(0), z(0)],
            [vec![], parted.clone()],
            parted,
        ),
        (
            Body::Plug,
            [z(4), z(3), z(0)],
            [vec![], vec![[v(2), v(2)]]],
            vec![],
        ),
    ] {
        let (m, solid) = build(body);
        let laterals: Vec<_> = m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .filter(|&&f| matches!(m.surface(m.face(f).surface), Surface::Cylinder { .. }))
            .map(|&f| (f, m.world_cylinder_rat(m.face(f).surface).expect("stated")))
            .filter(|(_, def)| *def.r2() == nacre_exact::BigRat::from(z(25)))
            .collect();
        let [(lateral, own)] = &laterals[..] else {
            panic!("one lateral face, not {}", laterals.len())
        };
        let unit = |d: i128| {
            nacre_topo::CylinderRat::new(
                [z(0); 3],
                [z(0), z(0), z(d)],
                own.ref_dir(),
                own.r2().clone(),
            )
            .expect("the shaft's cylinder")
        };
        let read = |def: &nacre_topo::CylinderRat| {
            lateral_sides_on_ruling(&m, m.face(*lateral), def, own, &foot).expect("read")
        };
        let same = |got: &Pieces, want: &Pieces| {
            got.len() == want.len()
                && got
                    .iter()
                    .flatten()
                    .zip(want.iter().flatten())
                    .all(|(a, b)| a.cmp_value(b).is_some_and(core::cmp::Ordering::is_eq))
        };
        let got = read(&unit(1));
        assert!(
            same(&got[0], &want[0]) && same(&got[1], &want[1]),
            "{body:?} {foot:?}: {got:?}"
        );
        let on = cover_of(&got[0], &got[1]).expect("ordered");
        assert!(
            same(&on, &cover),
            "{body:?} {foot:?}, the line on it: {on:?}"
        );
        let turned = |side: &Pieces| -> Pieces {
            side.iter()
                .rev()
                .map(|[lo, hi]| [hi, lo].map(|h| h.checked_neg().expect("small")))
                .collect()
        };
        let got = read(&unit(-1));
        assert!(
            same(&got[0], &turned(&want[1])) && same(&got[1], &turned(&want[0])),
            "{body:?} {foot:?}, the axis the other way: {got:?}"
        );
    }
}
