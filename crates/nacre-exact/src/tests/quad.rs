//! Gates for the quadratic sign tower.
//!
//! Two instruments, deliberately different: the case fixtures carry **hand-derived** expected
//! signs (the spec's ladder, exercised arm by arm), and the differential tests compare against
//! a 512-bit astro-float realization — an oracle whose own resolving power is verified by a
//! negative control before it is trusted.

use super::*;
use crate::HP_RM;
use astro_float::BigFloat;

/// The point at parameter `s` in plain `f64` — each part rounded, then multiplied and added, so
/// no nearest-`f64` promise. The tests read it as a picture of where the exact point lies (order
/// around the axis, which side of a plane); nothing in the kernel needs it.
trait PointApprox {
    fn point_approx(&self, s: &QuadVal) -> [f64; 3];
}

impl PointApprox for MeetLine {
    fn point_approx(&self, s: &QuadVal) -> [f64; 3] {
        let sf = s.to_f64_approx();
        core::array::from_fn(|k| self.base()[k].to_f64() + sf * self.dir()[k].to_f64())
    }
}

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d).expect("test rational")
}

fn ri(n: i128) -> Rat {
    Rat::from_int(n)
}

fn qv(a: Rat, b: Rat, c: Rat) -> QuadVal {
    QuadVal::new(a, b, c).expect("test value exists")
}

/// The 512-bit oracle: realize `a + b·√c` and read the sign, calling anything below 1e−120
/// zero. Our fixtures either separate far above that or are constructed to be exactly zero —
/// `the_oracle_actually_resolves_the_adversarial_gap` proves the instrument moves at the
/// smallest separation this file uses.
fn oracle_val(a: Rat, b: Rat, c: Rat) -> BigFloat {
    const P: usize = 512;
    let bf = |x: Rat| {
        BigFloat::from_i128(x.numer(), P).div(&BigFloat::from_i128(x.denom(), P), P, HP_RM)
    };
    bf(a).add(&bf(b).mul(&bf(c).sqrt(P, HP_RM), P, HP_RM), P, HP_RM)
}

fn oracle_sign(a: Rat, b: Rat, c: Rat) -> Orient {
    bigfloat_sign(&oracle_val(a, b, c))
}

fn oracle_biquad(a: Rat, b: Rat, c: Rat, d: Rat, u: Rat, v: Rat) -> Orient {
    const P: usize = 512;
    let bf = |x: Rat| {
        BigFloat::from_i128(x.numer(), P).div(&BigFloat::from_i128(x.denom(), P), P, HP_RM)
    };
    let (su, sv) = (bf(u).sqrt(P, HP_RM), bf(v).sqrt(P, HP_RM));
    let suv = su.mul(&sv, P, HP_RM);
    let val = bf(a)
        .add(&bf(b).mul(&su, P, HP_RM), P, HP_RM)
        .add(&bf(c).mul(&sv, P, HP_RM), P, HP_RM)
        .add(&bf(d).mul(&suv, P, HP_RM), P, HP_RM);
    bigfloat_sign(&val)
}

fn bigfloat_sign(val: &BigFloat) -> Orient {
    const P: usize = 512;
    // Never compare against a `from_f64(0.0)` zero: astro-float's comparison against zero is a
    // known upstream issue (measured here: 0.414 answers "< 0" against a from_f64 zero while
    // `sign()` and a nonzero-eps comparison stay consistent). The sign is read from `sign()`
    // directly.
    let eps = BigFloat::from_f64(1e-120, P);
    if val.abs().cmp(&eps).is_some_and(|s| s < 0) {
        return Orient::Zero;
    }
    match val.sign() {
        Some(astro_float::Sign::Neg) => Orient::Negative,
        _ => Orient::Positive,
    }
}

/// The spec's case ladder, arm by arm, with hand-derived answers — including `c = 0` first and the
/// opposite-sign arm, which is a *product*.
#[test]
fn the_sign_cases_are_exhaustive() {
    let cases: [(Rat, Rat, Rat, Orient); 18] = [
        // c = 0 first — b√0 = 0 whatever b is (the spec trap: sign(b) here would be wrong).
        (ri(0), ri(5), ri(0), Orient::Zero),
        (ri(-3), ri(7), ri(0), Orient::Negative),
        (ri(2), ri(-9), ri(0), Orient::Positive),
        // b = 0 / a = 0 — the rational fast path, integer and fractional `a`, against the
        // oracle below and (further down) against the BigInt road it short-circuits.
        (ri(3), ri(0), ri(2), Orient::Positive),
        (ri(-3), ri(0), ri(2), Orient::Negative),
        (ri(0), ri(0), ri(2), Orient::Zero),
        (r(-3, 7), ri(0), r(2, 3), Orient::Negative),
        (r(5, 11), ri(0), r(7, 5), Orient::Positive),
        (ri(0), ri(2), ri(2), Orient::Positive),
        (ri(0), ri(-2), ri(2), Orient::Negative),
        // Same sign.
        (ri(1), ri(1), ri(2), Orient::Positive),
        (ri(-1), ri(-1), ri(2), Orient::Negative),
        // Opposite signs — all four (sign(a) × relation) quadrants.
        (ri(2), ri(-1), ri(2), Orient::Positive), // 2 − √2 > 0, a² > b²c
        (ri(1), ri(-1), ri(2), Orient::Negative), // 1 − √2 < 0, a² < b²c
        (ri(-2), ri(1), ri(2), Orient::Negative), // −2 + √2 < 0
        (ri(-1), ri(1), ri(2), Orient::Positive), // −1 + √2 > 0
        // Exact zero needs a rational √c: perfect-square radicand.
        (ri(2), ri(-1), ri(4), Orient::Zero), // 2 − √4
        (ri(-2), ri(1), ri(4), Orient::Zero),
    ];
    for (a, b, c, want) in cases {
        assert_eq!(qv(a, b, c).sign(), want, "sign({a:?} + {b:?}√{c:?})");
        assert_eq!(
            oracle_sign(a, b, c),
            want,
            "oracle disagrees on {a:?} + {b:?}√{c:?}"
        );
    }
    // A rational radicand exercises the √(p/q) = √(pq)/q integerization: −1 + 2·√(1/4) = 0.
    assert_eq!(qv(ri(-1), ri(2), r(1, 4)).sign(), Orient::Zero);
    // The `b == 0` fast path answers exactly what the BigInt road answers.
    for (a, c) in [
        (ri(0), ri(2)),
        (ri(3), ri(0)),
        (ri(-3), r(1, 4)),
        (r(-3, 7), r(2, 3)),
        (r(5, 11), r(7, 5)),
        (r(-1, 1_000_000), ri(999_999)),
    ] {
        let (ba, bb, bc) = super::integerize(a, ri(0), c);
        assert_eq!(
            qv(a, ri(0), c).sign(),
            super::sign1_int(&ba, &bb, &bc),
            "{a:?} + 0√{c:?}"
        );
    }
}

/// One value, two spellings — within one radical (√4 beside a rational) and across two
/// (√8 = 2√2, which drives the biquad recursion through its `P² − v·Q² = 0` arm).
#[test]
fn two_spellings_of_one_value_cancel() {
    let x = qv(ri(1), ri(1), ri(4)); // 1 + √4 = 3, kept unsimplified by construction
    let y = QuadVal::from_rat(ri(3));
    assert_eq!(x.checked_sub(&y).expect("compatible").sign(), Orient::Zero);
    // √8 − 2√2 = 0: opposite-sign P/Q, and P² − vQ² = 8 − 2·4 = 0 exactly.
    assert_eq!(
        biquad_sign(ri(0), ri(1), ri(-2), ri(0), ri(8), ri(2)),
        Some(Orient::Zero)
    );
}

/// **Order by value, not by spelling.** The two spellings a mixed ring met on one ruling —
/// `−(1/4)·√(1276/625)` and `−(1/8)·√(5104/625)` (`5104 = 4 · 1276`) — are one value, and
/// subtracting them is the same-radical arithmetic that refuses; `cmp_value` answers. Two genuinely
/// different radicals answer too, and so does a rational against either.
#[test]
fn cmp_value_answers_across_two_spellings() {
    use core::cmp::Ordering;
    let one = qv(r(-31, 25), r(-1, 4), r(1276, 625));
    let other = qv(r(-31, 25), r(-1, 8), r(5104, 625));
    assert_eq!(one.cmp_value(&other), Some(Ordering::Equal));
    let nudged = qv(r(-30, 25), r(-1, 8), r(5104, 625));
    assert_eq!(one.cmp_value(&nudged), Some(Ordering::Less));
    assert_eq!(nudged.cmp_value(&one), Some(Ordering::Greater));
    // √2 ≈ 1.414 against 1 + √3 − 1.3 ≈ 1.432.
    let root2 = qv(ri(0), ri(1), ri(2));
    let near = qv(r(-3, 10), ri(1), ri(3));
    assert_eq!(root2.cmp_value(&near), Some(Ordering::Less));
    // A rational against a radical is one-radical arithmetic.
    assert_eq!(
        QuadVal::from_rat(r(7, 5)).cmp_value(&root2),
        Some(Ordering::Less)
    );
    assert_eq!(root2.cmp_value(&root2), Some(Ordering::Equal));
}

#[test]
fn biquad_hand_cases() {
    let cases: [(Rat, Rat, Rat, Rat, Orient); 5] = [
        // 1 + √2 − √3 ≈ 0.68.
        (ri(1), ri(1), ri(-1), ri(0), Orient::Positive),
        // −4 + √2 + √3 ≈ −0.85.
        (ri(-4), ri(1), ri(1), ri(0), Orient::Negative),
        // (√2−1)(√3−1) = 1 − √2 − √3 + √6 ≈ 0.30.
        (ri(1), ri(-1), ri(-1), ri(1), Orient::Positive),
        // Its negation.
        (ri(-1), ri(1), ri(1), ri(-1), Orient::Negative),
        // Pure √6 term.
        (ri(0), ri(0), ri(0), ri(-3), Orient::Negative),
    ];
    for (a, b, c, d, want) in cases {
        assert_eq!(
            biquad_sign(a, b, c, d, ri(2), ri(3)),
            Some(want),
            "sign({a:?} + {b:?}√2 + {c:?}√3 + {d:?}√6)"
        );
        assert_eq!(oracle_biquad(a, b, c, d, ri(2), ri(3)), want);
    }
    // Degenerate radicals collapse to the lower storeys.
    assert_eq!(
        biquad_sign(ri(-1), ri(1), ri(9), ri(9), ri(2), ri(0)),
        Some(Orient::Positive), // v = 0: just −1 + √2
    );
    assert_eq!(biquad_sign(ri(1), ri(1), ri(1), ri(1), ri(-1), ri(2)), None);
}

/// **The adversarial ladder is self-verifying**: Pell convergents `p/q` of √2 satisfy
/// `p² − 2q² = ±1`, so `√2 − p/q` has the sign `−sign(p² − 2q²)` **by construction** — no
/// magic literals — while the separation shrinks like `1/(2√2·q²)`, reaching ~1e−73 before
/// `p, q` leave `i128`. Every rung must agree with both the derived answer and the oracle.
#[test]
fn pell_convergents_walk_the_precision_ladder() {
    let (mut p, mut q) = (1i128, 1i128);
    let mut rungs = 0;
    loop {
        let big = num_bigint::BigInt::from;
        let pell = big(p) * big(p) - big(2) * big(q) * big(q);
        let want = match i32::try_from(pell).expect("±1") {
            -1 => Orient::Positive, // p² − 2q² = −1 → p/q < √2
            1 => Orient::Negative,  // p/q > √2
            _ => unreachable!("Pell residue is ±1"),
        };
        // sign(√2 − p/q) = sign(−p/q + 1·√2).
        let val = qv(r(-p, q), ri(1), ri(2));
        assert_eq!(val.sign(), want, "rung p/q = {p}/{q}");
        assert_eq!(
            oracle_sign(r(-p, q), ri(1), ri(2)),
            want,
            "oracle at {p}/{q}"
        );
        rungs += 1;
        match pell_next(p, q) {
            Some((np, nq)) => (p, q) = (np, nq),
            None => break,
        }
    }
    assert!(
        rungs > 80,
        "the ladder should run deep into i128, got {rungs}"
    );
}

/// The next √2 convergent, `None` once it leaves `i128`.
fn pell_next(p: i128, q: i128) -> Option<(i128, i128)> {
    Some((p.checked_add(q.checked_mul(2)?)?, p.checked_add(q)?))
}

/// The oracle itself resolves the smallest gap the ladder reaches — the negative control that
/// licenses trusting it everywhere else.
#[test]
fn the_oracle_actually_resolves_the_adversarial_gap() {
    // Walk to the deepest in-range convergent, then check the oracle answers ±, not Zero.
    let (mut p, mut q) = (1i128, 1i128);
    while let Some((np, nq)) = pell_next(p, q) {
        (p, q) = (np, nq);
    }
    let got = oracle_sign(r(-p, q), ri(1), ri(2));
    assert_ne!(
        got,
        Orient::Zero,
        "oracle blind at separation ~1/(2√2·q²), q = {q}"
    );
}

#[test]
fn arithmetic_agrees_with_the_oracle() {
    // The differential runs against the **inputs' realizations** — feeding the result's own
    // coefficients back to the oracle would verify `sign()` but let a wrong `checked_mul`
    // coefficient pass unseen (the shared-derivation trap): the oracle must derive the product from
    // x and y, never from the thing under test.
    const P: usize = 512;
    for a1 in -2..=2i128 {
        for b1 in -2..=2i128 {
            for a2 in -2..=2i128 {
                for b2 in -2..=2i128 {
                    let (x, y) = (qv(ri(a1), ri(b1), ri(3)), qv(ri(a2), ri(b2), ri(3)));
                    let (xv, yv) = (
                        oracle_val(ri(a1), ri(b1), ri(3)),
                        oracle_val(ri(a2), ri(b2), ri(3)),
                    );
                    let prod = x.checked_mul(&y).expect("small values");
                    assert_eq!(
                        prod.sign(),
                        bigfloat_sign(&xv.mul(&yv, P, HP_RM)),
                        "({a1}+{b1}√3)({a2}+{b2}√3)"
                    );
                    let sum = x.checked_add(&y).expect("small values");
                    assert_eq!(sum.sign(), bigfloat_sign(&xv.add(&yv, P, HP_RM)));
                    let negated = x.checked_neg().expect("small values");
                    assert_eq!(
                        negated.sign(),
                        bigfloat_sign(&xv.mul(&BigFloat::from_i128(-1, P), P, HP_RM))
                    );
                }
            }
        }
    }
}

#[test]
fn the_constructor_refuses_a_negative_radicand_and_normalizes_a_dead_radical() {
    assert!(QuadVal::new(ri(1), ri(1), ri(-2)).is_none());
    let dead = QuadVal::new(ri(5), ri(0), ri(7)).expect("b = 0 is fine");
    assert_eq!(dead.c(), ri(0), "b = 0 stores one spelling");
    let dead2 = QuadVal::new(ri(5), ri(7), ri(0)).expect("c = 0 is fine");
    assert_eq!(dead2.b(), ri(0));
}

#[test]
#[cfg(debug_assertions)]
#[should_panic(expected = "same-radical arithmetic")]
fn mixing_radicals_is_a_caller_bug() {
    let x = qv(ri(1), ri(1), ri(2));
    let y = qv(ri(1), ri(1), ri(3));
    let _ = x.checked_add(&y);
}

#[test]
fn the_approx_lands_near_the_value() {
    let x = qv(ri(1), ri(2), ri(2)); // 1 + 2√2
    assert!((x.to_f64_approx() - (1.0 + 2.0 * 2f64.sqrt())).abs() < 1e-15);
}

mod props {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
        ))]
        /// Random rationals against the oracle — both storeys.
        #[test]
        fn sign1_matches_the_oracle(
            an in -1000i128..1000, ad in 1i128..100,
            bn in -1000i128..1000, bd in 1i128..100,
            c in 0i128..1000,
        ) {
            let (a, b, c) = (r(an, ad), r(bn, bd), ri(c));
            prop_assert_eq!(qv(a, b, c).sign(), oracle_sign(a, b, c));
        }

        #[test]
        fn biquad_matches_the_oracle(
            a in -50i128..50, b in -50i128..50, c in -50i128..50, d in -50i128..50,
            u in 0i128..60, v in 0i128..60,
        ) {
            let got = biquad_sign(ri(a), ri(b), ri(c), ri(d), ri(u), ri(v)).expect("radicands ≥ 0");
            prop_assert_eq!(got, oracle_biquad(ri(a), ri(b), ri(c), ri(d), ri(u), ri(v)));
        }
    }
}

// ──────────────────── plane · plane · cylinder ────────────────────

/// The unit z-cylinder at the origin, radius 1 — the degenerate ladder's stage.
fn zcyl() -> ([Rat; 3], [Rat; 3], crate::BigRat) {
    ([ri(0), ri(0), ri(0)], [ri(0), ri(0), ri(1)], big(1))
}

/// A squared radius stated as a small integer.
fn big(r2: i128) -> crate::BigRat {
    crate::BigRat::from(ri(r2))
}

fn plane(a: i128, b: i128, c: i128, d: i128) -> [Rat; 4] {
    [ri(a), ri(b), ri(c), ri(d)]
}

/// Every rung of the degenerate ladder answers with its own name — no silent fallback.
#[test]
fn the_degenerate_ladder_names_every_outcome() {
    let (o, m, r1) = zcyl();
    let meet = |p1: &[Rat; 4], p2: &[Rat; 4]| {
        plane_plane_cylinder(p1, p2, &o, &m, &r1).expect("no overflow in fixtures")
    };
    // One plane, two spellings (x = 1 and 2x = 2).
    assert!(matches!(
        meet(&plane(1, 0, 0, -1), &plane(2, 0, 0, -2)),
        CylinderMeet::CoincidentPlanes
    ));
    assert!(matches!(
        meet(&plane(1, 0, 0, -1), &plane(1, 0, 0, -2)),
        CylinderMeet::ParallelPlanes
    ));
    // x = 1 ∧ y = 0: the vertical line ON the surface — a ruling, not points.
    assert!(matches!(
        meet(&plane(1, 0, 0, -1), &plane(0, 1, 0, 0)),
        CylinderMeet::OnRuling(_)
    ));
    // x = 2 ∧ y = 0: vertical, off the surface.
    assert!(matches!(
        meet(&plane(1, 0, 0, -2), &plane(0, 1, 0, 0)),
        CylinderMeet::AxisParallelMiss(_)
    ));
    // x = 1 ∧ z = 0: horizontal, touching at (1, 0, 0) — a rational double root.
    match meet(&plane(1, 0, 0, -1), &plane(0, 0, 1, 0)) {
        CylinderMeet::Tangent { line, s } => {
            let p = line.point_approx(&QuadVal::from_rat(s));
            assert_eq!(p, [1.0, 0.0, 0.0], "the tangency point");
        }
        other => panic!("expected Tangent, got {other:?}"),
    }
    // x = 0 ∧ z = 0: through the axis — two points (0, ±1, 0), s ascending.
    match meet(&plane(1, 0, 0, 0), &plane(0, 0, 1, 0)) {
        CylinderMeet::Pair { line, s } => {
            let (lo, hi) = (line.point_approx(&s[0]), line.point_approx(&s[1]));
            assert_eq!(lo[1].abs(), 1.0);
            assert_eq!(hi[1], -lo[1]);
            // Both roots lie on both cutting planes — the zero cross-check for plane_side,
            // meaningful precisely because the general root is irrational.
            for sv in &s {
                assert_eq!(plane_side(&plane(1, 0, 0, 0), &line, sv), Orient::Zero);
                assert_eq!(plane_side(&plane(0, 0, 1, 0), &line, sv), Orient::Zero);
            }
            // And the membership planes y = ±1 pin which root is which.
            assert_eq!(
                plane_side(&plane(0, 1, 0, -1), &line, &s[0]),
                if lo[1] > 0.0 {
                    Orient::Zero
                } else {
                    Orient::Negative
                }
            );
        }
        other => panic!("expected Pair, got {other:?}"),
    }
    // x = 2 ∧ z = 0: crosses nothing.
    assert!(matches!(
        meet(&plane(1, 0, 0, -2), &plane(0, 0, 1, 0)),
        CylinderMeet::Miss(_)
    ));
}

/// A tilted axis: the roots are genuinely irrational; their realizations must sit on the
/// cylinder and on both cutting planes.
#[test]
fn a_tilted_meet_realizes_onto_its_carriers() {
    let o = [ri(1), r(-1, 2), ri(2)];
    let m = [ri(1), ri(2), ri(2)];
    let radius = crate::BigRat::from(r(9, 4)); // r = 3/2, stated as r²
    let p1 = plane(1, 0, 0, -1); // x = 1 (contains the base point)
    let p2 = plane(0, 0, 1, -2); // z = 2
    match plane_plane_cylinder(&p1, &p2, &o, &m, &radius).expect("fits") {
        CylinderMeet::Pair { line, s } => {
            for sv in &s {
                let p = line.point_approx(sv);
                // Plane residuals.
                assert!((p[0] - 1.0).abs() < 1e-12 && (p[2] - 2.0).abs() < 1e-12);
                // Cylinder residual: |w|²|m|² − (w·m)² = r²|m|².
                let w = [p[0] - 1.0, p[1] + 0.5, p[2] - 2.0];
                let mf = [1.0, 2.0, 2.0];
                let dot = |x: &[f64; 3], y: &[f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
                let lhs = dot(&w, &w) * dot(&mf, &mf) - dot(&w, &mf).powi(2);
                let rhs = 1.5f64.powi(2) * dot(&mf, &mf);
                assert!((lhs - rhs).abs() < 1e-9, "off the cylinder: {lhs} vs {rhs}");
                // plane_side against its own carriers is exactly zero.
                assert_eq!(plane_side(&p1, &line, sv), Orient::Zero);
                assert_eq!(plane_side(&p2, &line, sv), Orient::Zero);
            }
        }
        other => panic!("expected Pair, got {other:?}"),
    }
}

/// Cut the unit z-cylinder (seam +x) by x = c planes and sort every root with the exact
/// comparator: the order must equal the f64 angle order wherever f64 can see it.
#[test]
fn the_circular_order_matches_the_realized_angles() {
    let (o, m, radius) = zcyl();
    let ref_dir = [ri(1), ri(0), ri(0)]; // seam at +x, θ right-handed about +z
    let mut points: Vec<(MeetLine, QuadVal)> = Vec::new();
    for (cn, cd) in [(-9, 10), (-1, 2), (0, 1), (1, 2), (9, 10)] {
        let cut = [ri(1), ri(0), ri(0), r(-cn, cd)]; // x = cn/cd
        match plane_plane_cylinder(&cut, &plane(0, 0, 1, 0), &o, &m, &radius).expect("fits") {
            CylinderMeet::Pair { line, s } => {
                for sv in s {
                    points.push((line.clone(), sv));
                }
            }
            other => panic!("expected Pair, got {other:?}"),
        }
    }
    let theta = |p: [f64; 3]| -> f64 {
        let t = p[1].atan2(p[0]);
        if t <= 0.0 {
            t + std::f64::consts::TAU
        } else {
            t
        }
    };
    let order = |a: &(MeetLine, QuadVal), b: &(MeetLine, QuadVal)| -> std::cmp::Ordering {
        match circular_order_about_seam(&o, &m, &ref_dir, (&a.0, &a.1), (&b.0, &b.1))
            .expect("no overflow")
        {
            SeamOrder::Ordered(ord) => ord,
            SeamOrder::SeamIncident { .. } => panic!("no fixture point sits on the seam"),
        }
    };
    let mut by_exact = points.clone();
    by_exact.sort_by(order);
    let mut by_angle = points.clone();
    by_angle.sort_by(|a, b| {
        theta(a.0.point_approx(&a.1))
            .partial_cmp(&theta(b.0.point_approx(&b.1)))
            .unwrap()
    });
    let realized: Vec<[f64; 3]> = by_exact.iter().map(|(l, s)| l.point_approx(s)).collect();
    let realized_angle: Vec<[f64; 3]> = by_angle.iter().map(|(l, s)| l.point_approx(s)).collect();
    assert_eq!(
        realized, realized_angle,
        "exact order ≠ realized angle order"
    );
}

/// A point on the seam generator is answered by name, never ranked — and θ = π is a real
/// class of its own (the y = 0 cut hits both at once).
#[test]
fn the_seam_point_is_surfaced_not_ranked() {
    let (o, m, radius) = zcyl();
    let ref_dir = [ri(1), ri(0), ri(0)];
    // y = 0 ∧ z = 0: the diameter through the seam — points (±1, 0, 0).
    let meet = plane_plane_cylinder(&plane(0, 1, 0, 0), &plane(0, 0, 1, 0), &o, &m, &radius)
        .expect("fits");
    let CylinderMeet::Pair { line, s } = meet else {
        panic!("expected Pair, got {meet:?}");
    };
    // Which root is +x?
    let (seam_s, pi_s) = if line.point_approx(&s[0])[0] > 0.0 {
        (&s[0], &s[1])
    } else {
        (&s[1], &s[0])
    };
    let got = circular_order_about_seam(&o, &m, &ref_dir, (&line, seam_s), (&line, pi_s))
        .expect("no overflow");
    assert_eq!(
        got,
        SeamOrder::SeamIncident {
            first: true,
            second: false
        },
        "θ = 0 must come back by name; θ = π is an ordinary class"
    );
}

/// **The seam point ranks first in the cyclic order** — before θ = π, after nothing, and equal to
/// itself; an ordered pair keeps its order.
#[test]
fn the_seam_point_ranks_first_in_the_cyclic_order() {
    use core::cmp::Ordering;
    let (o, m, radius) = zcyl();
    let ref_dir = [ri(1), ri(0), ri(0)];
    let meet = plane_plane_cylinder(&plane(0, 1, 0, 0), &plane(0, 0, 1, 0), &o, &m, &radius)
        .expect("fits");
    let CylinderMeet::Pair { line, s } = meet else {
        panic!("expected Pair, got {meet:?}");
    };
    let (seam_s, pi_s) = if line.point_approx(&s[0])[0] > 0.0 {
        (&s[0], &s[1])
    } else {
        (&s[1], &s[0])
    };
    let order = |a: &QuadVal, b: &QuadVal| {
        circular_order_about_seam(&o, &m, &ref_dir, (&line, a), (&line, b))
            .expect("no overflow")
            .seam_first()
    };
    assert_eq!(order(seam_s, pi_s), Ordering::Less, "the seam before θ = π");
    assert_eq!(
        order(pi_s, seam_s),
        Ordering::Greater,
        "θ = π after the seam"
    );
    assert_eq!(
        order(seam_s, seam_s),
        Ordering::Equal,
        "the seam is one place"
    );
    assert_eq!(
        order(pi_s, pi_s),
        Ordering::Equal,
        "an ordinary point is itself"
    );
    assert_eq!(
        SeamOrder::Ordered(Ordering::Less).seam_first(),
        Ordering::Less,
        "an ordered pair keeps its order"
    );
}

/// **`seam_ranked` lists a pair seam-first, a tangency once, a miss not at all** — and the rank
/// follows `ref_dir`: the diameter `y = 0, z = 0` crosses the unit z-cylinder at `(±1, 0, 0)`,
/// and which comes first is the one the seam ray reaches first turning counter-clockwise.
#[test]
fn seam_ranked_lists_a_pair_seam_first_and_a_tangency_once() {
    let (o, m, radius) = zcyl();
    let meet =
        |p: [Rat; 4]| plane_plane_cylinder(&p, &plane(0, 0, 1, 0), &o, &m, &radius).expect("fits");
    let first_x = |ref_dir: [Rat; 3]| {
        let ranked = seam_ranked(meet(plane(0, 1, 0, 0)), &o, &m, &ref_dir).expect("no overflow");
        assert_eq!(ranked.len(), 2);
        ranked
            .iter()
            .map(|(line, s)| line.point_approx(s)[0].round() as i32)
            .collect::<Vec<_>>()
    };
    // From +x the seam point (+1, 0, 0) is first; from −x it is θ = π; from +y, (−1, 0, 0) sits
    // at θ = π/2 and (+1, 0, 0) at 3π/2.
    assert_eq!(first_x([ri(1), ri(0), ri(0)]), [1, -1]);
    assert_eq!(first_x([ri(-1), ri(0), ri(0)]), [-1, 1]);
    assert_eq!(first_x([ri(0), ri(1), ri(0)]), [-1, 1]);
    let x = [ri(1), ri(0), ri(0)];
    let tangent = seam_ranked(meet(plane(0, 1, 0, -1)), &o, &m, &x).expect("no overflow");
    assert_eq!(tangent.len(), 1, "the line y = 1 touches the cylinder once");
    let miss = seam_ranked(meet(plane(0, 1, 0, -2)), &o, &m, &x).expect("no overflow");
    assert!(miss.is_empty(), "the line y = 2 misses it");
}

/// Two cuts 1e−18 apart: their upper roots realize to the **same** f64 angle (the instrument
/// f64 is blind), and the exact comparator still gives the strict order — the reason this
/// tower exists.
#[test]
fn the_exact_order_outresolves_f64() {
    let (o, m, radius) = zcyl();
    let ref_dir = [ri(1), ri(0), ri(0)];
    let z0 = plane(0, 0, 1, 0);
    let c1 = r(1, 2);
    let c2 = r(500_000_000_000_000_001, 1_000_000_000_000_000_000); // 1/2 + 1e−18
    let upper = |c: Rat| -> (MeetLine, QuadVal) {
        let cut = [ri(1), ri(0), ri(0), ri(0).checked_sub(c).unwrap()];
        match plane_plane_cylinder(&cut, &z0, &o, &m, &radius).expect("fits") {
            CylinderMeet::Pair { line, s } => {
                let sv = if line.point_approx(&s[0])[1] > 0.0 {
                    s[0]
                } else {
                    s[1]
                };
                (line, sv)
            }
            other => panic!("expected Pair, got {other:?}"),
        }
    };
    let (l1, s1) = upper(c1);
    let (l2, s2) = upper(c2);
    // f64 is blind: both x-coordinates realize to the same float.
    assert_eq!(
        l1.point_approx(&s1)[0].to_bits(),
        l2.point_approx(&s2)[0].to_bits(),
        "the fixture must sit below f64 resolution"
    );
    // Exact is not: larger x ⇒ smaller θ on the upper half, strictly.
    let got =
        circular_order_about_seam(&o, &m, &ref_dir, (&l1, &s1), (&l2, &s2)).expect("no overflow");
    assert_eq!(got, SeamOrder::Ordered(std::cmp::Ordering::Greater));
}

/// The radial-side sign agrees with the f64 distance oracle across the surface — including the
/// exact-zero shell, which only rational points on radius-r circles can witness.
#[test]
fn the_radial_side_knows_its_shell() {
    let (o, m, radius) = zcyl();
    // (3,4)/5-scaled points: exactly on the unit circle, inside, outside — rational witnesses.
    let cases: [([Rat; 3], Orient); 5] = [
        ([r(3, 5), r(4, 5), ri(7)], Orient::Zero),
        ([r(3, 5), r(4, 5), ri(-2)], Orient::Zero), // z is radially irrelevant
        ([r(1, 2), ri(0), ri(0)], Orient::Negative),
        ([ri(2), ri(0), ri(3)], Orient::Positive),
        ([ri(0), ri(0), ri(5)], Orient::Negative), // the axis itself
    ];
    for (p, want) in cases {
        assert_eq!(
            cylinder_radial_side(&p, &o, &m, &radius),
            want,
            "point {p:?}"
        );
    }
    // A tilted rational axis: cross-check against the f64 realization.
    let o2 = [ri(1), r(-1, 2), ri(2)];
    let m2 = [ri(1), ri(2), ri(2)];
    let r2 = crate::BigRat::from(r(9, 4)); // r = 3/2, stated as r²
    for p in [
        [ri(1), ri(1), ri(1)],
        [ri(3), ri(3), ri(3)],
        [ri(1), r(-1, 2), ri(2)],
        [r(5, 2), r(5, 2), ri(5)],
    ] {
        let got = cylinder_radial_side(&p, &o2, &m2, &r2);
        let pf: Vec<f64> = p.iter().map(|x| x.to_f64()).collect();
        let w = [pf[0] - 1.0, pf[1] + 0.5, pf[2] - 2.0];
        let mf = [1.0, 2.0, 2.0];
        let dot = |x: &[f64; 3], y: &[f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        let val = dot(&w, &w) * dot(&mf, &mf) - dot(&w, &mf).powi(2) - 2.25 * dot(&mf, &mf);
        let want = if val.abs() < 1e-9 {
            Orient::Zero
        } else if val < 0.0 {
            Orient::Negative
        } else {
            Orient::Positive
        };
        assert_eq!(got, want, "point {pf:?}");
    }
}

/// **The radial side answers where a checked spelling has to give up.** A point and an axis
/// whose coordinates carry ~10²³ denominators: `|w|²|m|²` alone leaves `i128`, so a checked
/// `Option` spelling returns `None` and its callers reject for the arithmetic. The total one
/// answers, and the answer is checked against the geometry by hand — the point sits `2·r` from
/// the axis, so it is outside; one fifth of that puts it inside. The radius itself is a short
/// decimal (the truth holds it squared, which a 16-digit decimal this small could not fit into
/// `Rat`); the width is the **points'** own — each is a full-digit literal whose difference from
/// the axis point carries the 10²³ denominator, so `|w|²` leaves `i128`.
#[test]
fn the_radial_side_answers_where_the_checked_one_cannot() {
    let wide = |x: f64| Rat::from_decimal(x).expect("in the decimal window");
    // A sub-micron cylinder on ẑ: radius 5e-8, axis through (1e-7, 1e-7).
    let o = [
        wide(1.0000000000000002e-7),
        wide(1.0000000000000002e-7),
        ri(0),
    ];
    let m = [ri(0), ri(0), ri(1)];
    let radius = wide(5e-8);
    let r2 = crate::BigRat::square_of(radius);
    // The checked spelling, verbatim — it cannot even form `|w|²`.
    let checked = |p: &[Rat; 3]| -> Option<Orient> {
        let w = [
            p[0].checked_sub(o[0])?,
            p[1].checked_sub(o[1])?,
            p[2].checked_sub(o[2])?,
        ];
        let dot = |x: &[Rat; 3], y: &[Rat; 3]| {
            x[0].checked_mul(y[0])?
                .checked_add(x[1].checked_mul(y[1])?)?
                .checked_add(x[2].checked_mul(y[2])?)
        };
        let mm = dot(&m, &m)?;
        let wm = dot(&w, &m)?;
        let val = dot(&w, &w)?
            .checked_mul(mm)?
            .checked_sub(wm.checked_mul(wm)?)?
            .checked_sub(radius.checked_mul(radius)?.checked_mul(mm)?)?;
        Some(match val.cmp(&Rat::from_int(0)) {
            core::cmp::Ordering::Less => Orient::Negative,
            core::cmp::Ordering::Equal => Orient::Zero,
            core::cmp::Ordering::Greater => Orient::Positive,
        })
    };
    // `2.0000000000000004e-7 − o[0]` is `1.0000000000000002e-7`, exactly `2·r` and wide;
    // `1.1000000000000003e-7 − o[0]` is `1.000000000000001e-8`, a fifth of `r` and wide.
    let outside = [wide(2.0000000000000004e-7), o[1], ri(3)];
    let inside = [wide(1.1000000000000003e-7), o[1], ri(-4)];
    assert_eq!(
        checked(&outside),
        None,
        "the fixture must actually overflow the checked road"
    );
    assert_eq!(checked(&inside), None, "…on both witnesses");
    assert_eq!(
        cylinder_radial_side(&outside, &o, &m, &r2),
        Orient::Positive
    );
    assert_eq!(cylinder_radial_side(&inside, &o, &m, &r2), Orient::Negative);
    // And exactly on the shell — the case only exact arithmetic can witness.
    let on = [o[0].checked_add(radius).expect("small sum"), o[1], ri(9)];
    assert_eq!(cylinder_radial_side(&on, &o, &m, &r2), Orient::Zero);
}

/// Two **parallel** axes: clear when their distance exceeds `r₁ + r₂`, tangent at equality, and
/// overlapping below it — **with the sum never formed**: the radii arrive as squares and the
/// comparison is the root-sum identity in integers. The far origin is a wide point (a 10²³
/// denominator, where `|w|²` alone leaves `i128`); the radii are short decimals, since the truth
/// holds them squared and a 16-digit decimal this small has no square in `Rat`.
#[test]
fn parallel_axes_clear_compares_against_the_radius_sum() {
    let wide = |x: f64| Rat::from_decimal(x).expect("in the decimal window");
    let m = [ri(0), ri(0), ri(1)];
    let (ra, rb) = (wide(5e-8), wide(3e-8));
    let (ra2, rb2) = (crate::BigRat::square_of(ra), crate::BigRat::square_of(rb));
    let o_a = [ri(0), ri(0), ri(0)];
    let far = [wide(1.0000000000000002e-7), ri(0), ri(5)];
    // Short on purpose: `near` only has to sit inside the radius sum — the width that matters
    // is in `ra`, `rb` and `far`, which is where checked arithmetic gives out.
    let near = [wide(7e-8), ri(0), ri(5)];
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &ra2, &far, &m, &rb2),
        Orient::Positive,
        "1e-7 apart, radii summing to 8e-8: clear"
    );
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &ra2, &near, &m, &rb2),
        Orient::Negative,
        "7e-8 apart, radii summing to 8e-8: overlapping"
    );
    let touching = [ra.checked_add(rb).expect("small sum"), ri(0), ri(5)];
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &ra2, &touching, &m, &rb2),
        Orient::Zero,
        "exactly tangent"
    );
}

/// **Radii with no rational root** — the population the squared truth opens. `r² = 2` beside
/// `r² = 3`: `√2 + √3 ≈ 3.146`, so parallel axes `3` apart overlap and `4` apart clear; and the
/// same pair nests when the axes stand closer than `√3 − √2 ≈ 0.318`. An `r: Rat` door cannot
/// state either cylinder.
#[test]
fn non_square_radii_are_compared_without_a_root_being_formed() {
    let m = [ri(0), ri(0), ri(1)];
    let o_a = [ri(0), ri(0), ri(0)];
    let (two, three) = (big(2), big(3));
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &two, &[ri(3), ri(0), ri(0)], &m, &three),
        Orient::Negative,
        "3 < √2 + √3"
    );
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &two, &[ri(4), ri(0), ri(0)], &m, &three),
        Orient::Positive,
        "4 > √2 + √3"
    );
    assert_eq!(
        crate::cylinders_nested(&o_a, &m, &two, &[r(3, 10), ri(0), ri(0)], &three),
        Orient::Negative,
        "0.3 < √3 − √2: nested"
    );
    assert_eq!(
        crate::cylinders_nested(&o_a, &m, &two, &[r(1, 3), ri(0), ri(0)], &three),
        Orient::Positive,
        "1/3 > √3 − √2: not nested"
    );
    // And a square pair answers as checked arithmetic does — tangent at exactly r₁ + r₂.
    assert_eq!(
        crate::cylinders_clear(&o_a, &m, &big(9), &[ri(4), ri(0), ri(0)], &m, &big(1)),
        Orient::Zero
    );
    assert_eq!(
        crate::cylinders_nested(&o_a, &m, &big(9), &[ri(2), ri(0), ri(0)], &big(1)),
        Orient::Zero,
        "internally tangent at exactly r₁ − r₂"
    );
}

/// **Axes that are not parallel are the case a parallel-only check refuses outright.** The
/// distance between two skew lines is their common perpendicular, and the same comparison
/// against `r₁ + r₂` decides the pair — a drill crossing a bore six apart with radii summing to
/// four does not touch it, whatever the angle between them.
///
/// Tangency is here because it is the boundary a `≥` would swallow: at exactly `r₁ + r₂` the two
/// surfaces meet along a line, which is contact, not clearance.
#[test]
fn skew_axes_are_compared_by_their_common_perpendicular() {
    let z = [ri(0), ri(0), ri(1)];
    let y = [ri(0), ri(1), ri(0)];
    let o_a = [ri(0), ri(0), ri(0)]; // the vertical bore
    let (ra, rb) = (big(9), big(1)); // radii 3 and 1, stated as squares
    // The user's own model: a horizontal tunnel six away from a vertical bore.
    assert_eq!(
        crate::cylinders_clear(&o_a, &z, &ra, &[ri(-6), ri(0), ri(0)], &y, &rb),
        Orient::Positive,
        "six apart, radii summing to four: clear"
    );
    assert_eq!(
        crate::cylinders_clear(&o_a, &z, &ra, &[ri(-4), ri(0), ri(0)], &y, &rb),
        Orient::Zero,
        "exactly four apart: tangent, which is contact"
    );
    assert_eq!(
        crate::cylinders_clear(&o_a, &z, &ra, &[ri(-2), ri(0), ri(0)], &y, &rb),
        Orient::Negative,
        "two apart: the surfaces cut through each other"
    );
    // Axes that actually meet are distance zero, whatever the radii.
    assert_eq!(
        crate::cylinders_clear(&o_a, &z, &ra, &[ri(0), ri(0), ri(0)], &y, &rb),
        Orient::Negative,
        "crossing axes cannot be clear"
    );
    // The answer does not depend on how long the direction vectors are, nor on where along its
    // own axis each cylinder is measured from.
    let long_y = [ri(0), ri(17), ri(0)];
    assert_eq!(
        crate::cylinders_clear(&o_a, &z, &ra, &[ri(-6), ri(40), ri(0)], &long_y, &rb),
        Orient::Positive,
        "scale and axial offset change nothing"
    );
}

// ---- a segment against a cylinder's axis ----
//
// The running fixture: the axis is the vertical line through the origin with `r = 3`, and every
// segment below lies in the plane `z = 0`, which is perpendicular to it.

fn seg_meets(p0: [i128; 3], p1: [i128; 3], radius: i128) -> bool {
    crate::segment_meets_cylinder(
        &p0.map(ri),
        &p1.map(ri),
        &[ri(0), ri(0), ri(0)],
        &[ri(0), ri(0), ri(1)],
        &big(radius * radius),
    )
}

#[test]
fn an_endpoint_inside_the_cylinder_meets_it() {
    assert!(seg_meets([0, 0, 0], [10, 0, 0], 3), "starts on the axis");
    assert!(seg_meets([2, 0, 0], [10, 0, 0], 3), "starts inside");
    assert!(
        !seg_meets([4, 0, 0], [10, 0, 0], 3),
        "starts outside, runs away"
    );
}

/// A **chord**: both ends outside, the middle through the disk.
#[test]
fn a_chord_meets_though_both_ends_are_outside() {
    assert!(seg_meets([-10, 1, 0], [10, 1, 0], 3));
}

/// **The case the whole check turns on.** The line passes within `r`, but the segment stops before
/// it gets there — the perpendicular foot lies outside `[0,1]`. This shape occurs in the corpus —
/// the edges of a boss standing far away whose wall plane, extended, crosses a bore — and answering
/// "meets" here would close the family opened for those edges.
#[test]
fn a_near_line_whose_foot_is_off_the_segment_does_not_meet() {
    // The line y = 1 passes 1 from the axis; this piece of it lives at x ∈ [20, 30].
    assert!(!seg_meets([20, 1, 0], [30, 1, 0], 3));
    // …and the piece that does reach the foot meets it.
    assert!(seg_meets([-1, 1, 0], [30, 1, 0], 3));
}

/// Exact tangency: the closest approach is `r` itself, and the closed disk includes it.
#[test]
fn a_segment_grazing_at_exactly_r_meets_it() {
    assert!(seg_meets([-10, 3, 0], [10, 3, 0], 3));
    assert!(!seg_meets([-10, 4, 0], [10, 4, 0], 3));
}

/// The axis' direction magnitude and the points' denominators are not part of the question.
#[test]
fn the_answer_does_not_depend_on_scale() {
    let long_axis = [ri(0), ri(0), ri(7)];
    let plain = crate::segment_meets_cylinder(
        &[r(-10, 1), r(1, 1), ri(0)],
        &[r(10, 1), r(1, 1), ri(0)],
        &[ri(0), ri(0), ri(0)],
        &[ri(0), ri(0), ri(1)],
        &big(9),
    );
    let scaled = crate::segment_meets_cylinder(
        &[r(-20, 2), r(2, 2), ri(0)],
        &[r(20, 2), r(2, 2), ri(0)],
        &[ri(0), ri(0), ri(0)],
        &long_axis,
        &big(9),
    );
    assert_eq!(plain, scaled);
}

/// **The negative control.** The same segment, the same radius — move the axis and the answer
/// must change. Without it every assertion above could be passing for a reason that has nothing
/// to do with the cylinder.
#[test]
fn moving_the_axis_moves_the_answer() {
    let seg = ([ri(-10), ri(1), ri(0)], [ri(10), ri(1), ri(0)]);
    let z = [ri(0), ri(0), ri(1)];
    assert!(crate::segment_meets_cylinder(
        &seg.0,
        &seg.1,
        &[ri(0), ri(0), ri(0)],
        &z,
        &big(9)
    ));
    assert!(!crate::segment_meets_cylinder(
        &seg.0,
        &seg.1,
        &[ri(0), ri(40), ri(0)],
        &z,
        &big(9)
    ));
}

// ---- One ruler for two kinds of point ----
//
// An arrangement that carries arcs holds vertices of two shapes: a three-plane node, whose
// coordinate is rational, and a plane·plane·cylinder node, whose coordinate is `a + b√c`. The
// winding is read at the ring's lexicographically least node, so the two must be comparable —
// and the comparison must never decline, because a "cannot order" would leave a valid solid
// unbuilt for a reason about arithmetic rather than about shape.

/// The unit z-cylinder cut by `x = 0` gives `(0, ±1, z)` — **rational** roots, so the same two
/// points can be named the other way too, by three planes. That is the only place the
/// `a + b√c` road and the three-plane road answer about the *same value*, which makes it the one
/// independent oracle
/// available: everything else about `a + b√c` has no three-plane spelling at all.
#[test]
fn the_two_roads_agree_where_a_crossing_is_rational() {
    let (o, m, radius) = zcyl();
    let cut = plane(1, 0, 0, 0); // x = 0
    let lid = plane(0, 0, 1, -3); // z = 3
    let CylinderMeet::Pair { line, s } =
        plane_plane_cylinder(&cut, &lid, &o, &m, &radius).expect("fits")
    else {
        panic!("x = 0 crosses the unit cylinder twice");
    };
    // Which root is which is **derived, not read back**: `plane_plane_cylinder` orders along
    // `d = n_cut × n_lid = (1,0,0) × (0,0,1) = (0,-1,0)`, so ascending `s` runs toward −y and
    // `s[0]` is the `+y` end.
    for (sv, want_y) in s.iter().zip([1.0, -1.0]) {
        let p = branch_point_approx(&line, sv);
        assert!(
            (p[0]).abs() < 1e-12 && (p[1] - want_y).abs() < 1e-12 && (p[2] - 3.0).abs() < 1e-12,
            "{p:?}"
        );
    }
    // The same point, named by three planes: x = 0, z = 3, y = ±1.
    for (sv, y) in s.iter().zip([1i128, -1]) {
        let meet = crate::three_planes_big([
            &crate::PlaneName::Narrow(cut),
            &crate::PlaneName::Narrow(lid),
            &crate::PlaneName::Narrow(plane(0, 1, 0, -y)),
        ])
        .expect("three independent planes");
        for axis in 0..3 {
            assert_eq!(
                cmp_coord_meet_branch(&meet, &line, sv, axis),
                Orient::Zero,
                "the two roads name one point (axis {axis})"
            );
        }
    }
    // **Coincidence alone cannot see a reversed subtraction** — `Zero` is symmetric. So the
    // same cross-road fixture also asserts a *direction*: the `y = +1` three-plane point against
    // the `y = −1` root, where the answer has a sign to get wrong.
    let top = crate::three_planes_big([
        &crate::PlaneName::Narrow(cut),
        &crate::PlaneName::Narrow(lid),
        &crate::PlaneName::Narrow(plane(0, 1, 0, -1)),
    ])
    .expect("independent");
    assert_eq!(
        cmp_coord_meet_branch(&top, &line, &s[1], 1),
        Orient::Positive,
        "+1 lies above the −1 root"
    );
}

/// **Hand-derived, from the geometry and not from the engine.** `x = 1/2` cuts the unit circle at
/// `y = ±√3/2`, so on the `y` axis the second root is above the first and both straddle any
/// rational between them. The three-plane point `(1/2, 0, 0)` sits between them.
#[test]
fn a_rational_point_is_placed_between_two_irrational_ones() {
    let (o, m, radius) = zcyl();
    let cut = plane(2, 0, 0, -1); // x = 1/2
    let CylinderMeet::Pair { line, s } =
        plane_plane_cylinder(&cut, &plane(0, 0, 1, 0), &o, &m, &radius).expect("fits")
    else {
        panic!("x = 1/2 crosses twice");
    };
    let mid = crate::three_planes_big([
        &crate::PlaneName::Narrow(cut),
        &crate::PlaneName::Narrow(plane(0, 0, 1, 0)),
        &crate::PlaneName::Narrow(plane(0, 1, 0, 0)), // y = 0
    ])
    .expect("independent");
    // Which root is which is **derived from the two normals**, not read back: the roots ascend
    // along `d = n_cut × n_lid = (2,0,0) × (0,0,1) = (0,−2,0)`, so `s[0]` is the `+√3/2` end.
    // Hence `y`: `s[1] = −√3/2  <  mid = 0  <  s[0] = +√3/2`.
    assert_eq!(
        cmp_coord_meet_branch(&mid, &line, &s[0], 1),
        Orient::Negative
    );
    assert_eq!(
        cmp_coord_meet_branch(&mid, &line, &s[1], 1),
        Orient::Positive
    );
    // The two roots against each other, on the same radical — first storey.
    assert_eq!(
        cmp_coord_branch((&line, &s[0]), (&line, &s[1]), 1),
        Orient::Positive
    );
    assert_eq!(
        cmp_coord_branch((&line, &s[1]), (&line, &s[0]), 1),
        Orient::Negative
    );
    // x is the same for both — the cut plane pins it.
    assert_eq!(
        cmp_coord_branch((&line, &s[0]), (&line, &s[1]), 0),
        Orient::Zero
    );
    assert_eq!(cmp_coord_meet_branch(&mid, &line, &s[0], 0), Orient::Zero);
}

/// **Two different radicands — the second storey.** `x = 1/2` gives `y = ±√3/2`; `x = 3/5` gives
/// `y = ±4/5`… so pick `x = 1/3`, whose `y = ±√8/3` shares no radicand with `√3/2`. The exact
/// order must match the realized one, and the realization is only the *witness* here: the
/// assertion is the hand-derived inequality `√8/3 > √3/2` (`8/9 > 3/4`).
#[test]
fn two_points_from_different_cuts_order_on_the_second_storey() {
    let (o, m, radius) = zcyl();
    let lid = plane(0, 0, 1, 0);
    let roots = |a: i128, b: i128| {
        let cut = plane(b, 0, 0, -a); // x = a/b
        let CylinderMeet::Pair { line, s } =
            plane_plane_cylinder(&cut, &lid, &o, &m, &radius).expect("fits")
        else {
            panic!("crosses twice");
        };
        (line, s)
    };
    let (l_half, s_half) = roots(1, 2); // y = ±√3/2 ≈ ±0.8660
    let (l_third, s_third) = roots(1, 3); // y = ±√8/3 ≈ ±0.9428
    assert_ne!(
        s_half[1].c(),
        s_third[1].c(),
        "the fixture must really reach the second storey"
    );
    // Both lines order toward −y (`d = (b,0,0) × (0,0,1) = (0,−b,0)`), so `s[0]` is the upper
    // root. √8/3 > √3/2 because 8/9 > 3/4 — derived from the radii, not read back.
    assert_eq!(
        cmp_coord_branch((&l_third, &s_third[0]), (&l_half, &s_half[0]), 1),
        Orient::Positive
    );
    assert_eq!(
        cmp_coord_branch((&l_half, &s_half[1]), (&l_third, &s_third[1]), 1),
        Orient::Positive,
        "mirrored below the axis, −√3/2 is the larger of the two"
    );
}

/// **A point too wide for `Rat` still answers.** Three planes whose meet needs a numerator past
/// `i128` give a [`MeetPoint::Wide`]; the road that narrows to `Rat` would have declined here, and
/// declining is what this whole design exists to avoid.
#[test]
fn a_wide_three_plane_point_is_still_placed() {
    use num_bigint::BigInt;
    let (o, m, radius) = zcyl();
    let cut = plane(1, 0, 0, 0);
    let lid = plane(0, 0, 1, 0);
    let CylinderMeet::Pair { line, s } =
        plane_plane_cylinder(&cut, &lid, &o, &m, &radius).expect("fits")
    else {
        panic!("crosses twice");
    };
    // x = 10^40 · t / 10^40 — a wide name for the plane x = 7, so the meet is wide by carrier.
    let huge: BigInt = BigInt::from(10u8).pow(40);
    let wide_x = crate::PlaneName::Wide([
        huge.clone(),
        BigInt::from(0),
        BigInt::from(0),
        -(&huge * BigInt::from(7)),
    ]);
    let meet = crate::three_planes_big([
        &wide_x,
        &crate::PlaneName::Narrow(lid),
        &crate::PlaneName::Narrow(plane(0, 1, 0, 0)),
    ])
    .expect("independent");
    // The three-plane point is `(7, 0, 0)`; the branch points are `(0, +1, 0)` and `(0, −1, 0)`
    // (ascending `s` runs toward −y, as derived above).
    assert_eq!(
        cmp_coord_meet_branch(&meet, &line, &s[0], 0),
        Orient::Positive
    );
    assert_eq!(
        cmp_coord_meet_branch(&meet, &line, &s[0], 1),
        Orient::Negative
    );
    assert_eq!(
        cmp_coord_meet_branch(&meet, &line, &s[1], 1),
        Orient::Positive
    );
}

/// The degenerate rung: an axis the line does not move along (`dir_k = 0`) makes the coordinate
/// rational, so `b` vanishes and the comparison drops to a plain integer sign.
#[test]
fn an_axis_the_line_does_not_move_along_is_rational() {
    let (o, m, radius) = zcyl();
    let cut = plane(2, 0, 0, -1); // x = 1/2 — the line runs in y, not x or z
    let lid = plane(0, 0, 1, -5); // z = 5
    let CylinderMeet::Pair { line, s } =
        plane_plane_cylinder(&cut, &lid, &o, &m, &radius).expect("fits")
    else {
        panic!("crosses twice");
    };
    for sv in &s {
        let p = branch_point_approx(&line, sv);
        assert!(
            (p[0] - 0.5).abs() < 1e-12 && (p[2] - 5.0).abs() < 1e-12,
            "{p:?}"
        );
    }
    // Both roots share x and z exactly, whatever the radical does to y.
    assert_eq!(
        cmp_coord_branch((&line, &s[0]), (&line, &s[1]), 0),
        Orient::Zero
    );
    assert_eq!(
        cmp_coord_branch((&line, &s[0]), (&line, &s[1]), 2),
        Orient::Zero
    );
}

/// **The footprint predicates asked of a branch point — the same questions, a wider
/// vocabulary for the point.**
///
/// The gate's clearance test walks a face's corners and asks each one two things: which side of a
/// cylinder's strip it stands on, and where it stands along that cylinder's axis. A corner a
/// cylinder made has **no rational coordinates** (`Vertex::Pierce` is quadratic-irrational), so
/// the rational spellings decline it — and the whole face with it.
///
/// The first instrument is **inclusion**: a rational point, handed in as a degenerate branch
/// (`s` rational, so `base + s·dir` is rational), must get the same answer from both spellings.
/// A wider road that did not reproduce the narrow one on the narrow road's own inputs would be a
/// second rule, not a wider one.
#[test]
fn the_branch_footprint_predicates_include_the_rational_ones() {
    let (o, m, _) = zcyl();
    let radius = crate::BigRat::from(r(9, 4)); // r = 3/2, stated as r²
    // A line whose points stay rational: `base + s·dir` with `s` rational.
    let line = MeetLine {
        base: [ri(0), ri(0), ri(0)],
        dir: [ri(1), ri(0), ri(1)],
    };
    // The plane the strip lives on has to hold the point and be parallel to the axis, so the
    // sweep rides `y = 0` and moves the point along `x` (across the strip) and `z` (along it).
    let coeffs = plane(0, 1, 0, 0);
    let (mut sides, mut orients) = (Vec::new(), Vec::new());
    for k in [-7, -3, -1, 0, 1, 3, 7] {
        let s = QuadVal::from_rat(r(k, 4));
        let p = crate::MeetPoint::Narrow([r(k, 4), ri(0), r(k, 4)]);
        let got = crate::cylinder_strip_side_branch(&coeffs, &line, &s, &o, &m, &radius);
        assert_eq!(
            got,
            crate::cylinder_strip_side(&coeffs, &p, &o, &m, &radius),
            "strip side at k = {k}"
        );
        sides.push(got);
        for t in [ri(-2), r(k, 4), ri(2)] {
            let got = crate::point_axis_side_branch(&line, &s, &o, &m, t);
            assert_eq!(
                got,
                crate::point_axis_side(&p, &o, &m, t),
                "axis side at k = {k}, t = {t:?}"
            );
            orients.push(got);
        }
    }
    // A sweep that only ever produced one answer would agree with anything.
    for want in [
        crate::StripSide::Inside,
        crate::StripSide::Plus,
        crate::StripSide::Minus,
    ] {
        assert!(
            sides.contains(&want),
            "the sweep reaches {want:?}: {sides:?}"
        );
    }
    for want in [Orient::Positive, Orient::Negative, Orient::Zero] {
        assert!(orients.contains(&want), "the sweep reaches {want:?}");
    }
}

/// **And on a point that is genuinely irrational** — where the rational spelling has nothing
/// to say at all.
///
/// Cylinder `A` (`z` axis, radius 1) cut by `y = 1/2` gives the two branch points
/// `(±√3/2, 1/2, 3)`, and the question is asked about a **second** cylinder `B` whose axis runs
/// through `x = 1`. Its strip on that plane is `|x − 1| ≤ √3/2`, so the two roots — born of one
/// line, differing only in the radical — land on **opposite verdicts**: `+√3/2` inside it,
/// `−√3/2` clear of it on the minus side. An answer that ignored the radical could not tell them
/// apart, which is what makes this the negative control the inclusion sweep cannot be.
#[test]
fn a_branch_points_two_roots_can_straddle_a_strip() {
    let (o, m, radius) = zcyl();
    let cut = [ri(0), ri(1), ri(0), ri(0).checked_sub(r(1, 2)).unwrap()];
    let cap = plane(0, 0, 1, -3);
    let CylinderMeet::Pair { line, s } = plane_plane_cylinder(&cut, &cap, &o, &m, &radius).unwrap()
    else {
        panic!("a plane through the interior meets the cylinder twice")
    };
    // `s[0]`/`s[1]` are the roots in the line's own order; name them by the coordinate that
    // separates them rather than by index.
    let (pos, neg) = if line.point_approx(&s[0])[0] > 0.0 {
        (s[0], s[1])
    } else {
        (s[1], s[0])
    };
    let b_axis = [ri(1), ri(0), ri(0)];
    assert_eq!(
        crate::cylinder_strip_side_branch(&cut, &line, &pos, &b_axis, &m, &radius),
        crate::StripSide::Inside,
        "+√3/2 sits inside the second cylinder's strip"
    );
    assert_eq!(
        crate::cylinder_strip_side_branch(&cut, &line, &neg, &b_axis, &m, &radius),
        crate::StripSide::Minus,
        "−√3/2 clears it"
    );
    // Along the axis both roots share `z = 3`, so the second axis separates neither — which is
    // the rectangle's other side answering honestly rather than the same fact twice.
    for sv in [pos, neg] {
        assert_eq!(
            crate::point_axis_side_branch(&line, &sv, &b_axis, &m, ri(2)),
            Orient::Positive
        );
        assert_eq!(
            crate::point_axis_side_branch(&line, &sv, &b_axis, &m, ri(3)),
            Orient::Zero
        );
        assert_eq!(
            crate::point_axis_side_branch(&line, &sv, &b_axis, &m, ri(4)),
            Orient::Negative
        );
    }
}

// ──────────────────── g > √p + √q ────────────────────

/// The gap against **two** roots, by hand — the shape a cylinder pair's two reaches ask.
#[test]
fn a_gap_beyond_two_roots() {
    // √2 + √3 ≈ 3.146.
    assert_eq!(exceeds_root_sum(ri(4), ri(2), ri(3)), Some(true));
    assert_eq!(exceeds_root_sum(ri(3), ri(2), ri(3)), Some(false));
    // One root: the question a rational interval asks, and the same door answers it.
    assert_eq!(exceeds_root_sum(ri(2), ri(3), ri(0)), Some(true));
    assert_eq!(exceeds_root_sum(ri(1), ri(3), ri(0)), Some(false));
    assert_eq!(exceeds_root_sum(ri(0), ri(0), ri(0)), Some(false));
    assert_eq!(exceeds_root_sum(ri(1), ri(0), ri(0)), Some(true));
    // **Exactly on the boundary is not beyond it** — a touch is not a clearance. `4 = √4 + √4`.
    assert_eq!(exceeds_root_sum(ri(4), ri(4), ri(4)), Some(false));
    // A negative gap never clears, whatever the roots.
    assert_eq!(exceeds_root_sum(ri(-1), ri(0), ri(0)), Some(false));
    // The two calls the cylinder pair's own shape makes, and they are not the same door: a fillet whose
    // reach is `5 + √25` against a drill's `0 ± √(49/4)`. One way round the gap is `5` against
    // the drill's root alone (the fillet's near end carries none) — one radical; the other way
    // it is `−5` against both — two, and negative, so it never had a chance.
    assert_eq!(exceeds_root_sum(ri(5), ri(0), r(49, 4)), Some(true));
    assert_eq!(exceeds_root_sum(ri(-5), ri(25), r(49, 4)), Some(false));
    // Two live radicals that do clear: `5 > √(1/25) + √(1/25)`.
    assert_eq!(exceeds_root_sum(ri(5), r(1, 25), r(1, 25)), Some(true));
    // Radicands must be real.
    assert_eq!(exceeds_root_sum(ri(1), ri(-1), ri(0)), None);
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// Against the 512-bit oracle, over both roots — including the degenerate `q = 0`.
    #[test]
    fn root_sum_matches_the_oracle(
        gn in -60i128..60, gd in 1i128..12, p in 0i128..60, q in 0i128..60,
    ) {
        let (g, p, q) = (r(gn, gd), ri(p), ri(q));
        let want = oracle_biquad(g, ri(-1), ri(-1), ri(0), p, q) == Orient::Positive;
        proptest::prop_assert_eq!(exceeds_root_sum(g, p, q), Some(want));
    }
}

/// `F(p) = |p − o|²(m·m) − ((p − o)·m)² − r²(m·m)`: zero exactly on the cylinder.
fn cylinder_form(p: &V3, o: &V3, m: &V3, r2: Rat) -> Rat {
    let w = vec_sub_rat(p, o).unwrap();
    let mm = dot3_rat(m, m).unwrap();
    let wm = dot3_rat(&w, m).unwrap();
    dot3_rat(&w, &w)
        .unwrap()
        .checked_mul(mm)
        .unwrap()
        .checked_sub(wm.checked_mul(wm).unwrap())
        .unwrap()
        .checked_sub(r2.checked_mul(mm).unwrap())
        .unwrap()
}

/// **The leaf's two circles.** Centres `(5, 0)` and `(0, 5)`, radius 5, axes along `z`: the
/// radical plane is `x = y`, and the cap `z = 0` meets it on the first cylinder at the two
/// corners `(0, 0)` and `(5, 5)`.
#[test]
fn the_radical_plane_of_two_circles_holds_their_two_points() {
    let z = [ri(0), ri(0), ri(1)];
    let RadicalPlane::Plane(p) = radical_plane(
        &[ri(5), ri(0), ri(0)],
        &z,
        &big(25),
        &[ri(0), ri(5), ri(0)],
        &z,
        &big(25),
    )
    .unwrap() else {
        panic!("parallel axes apart have a radical plane")
    };
    assert_eq!(p, [ri(5), ri(-5), ri(0), ri(0)]);
    let cap = [ri(0), ri(0), ri(1), ri(0)];
    let Some(CylinderMeet::Pair { line, s }) =
        plane_plane_cylinder(&cap, &p, &[ri(5), ri(0), ri(0)], &z, &big(25))
    else {
        panic!("two points")
    };
    let at = |q: &QuadVal| -> V3 {
        let t = q.as_rat().expect("both corners are rational");
        line.point_at(t).expect("no overflow")
    };
    let mut got = [at(&s[0]), at(&s[1])];
    got.sort();
    assert_eq!(got, [[ri(0); 3], [ri(5), ri(5), ri(0)]]);
}

/// **Every outcome by its own name.** Crossing axes keep the quadratic; axes on one line —
/// whatever the radii and however the second direction is scaled — have no plane.
#[test]
fn a_radical_plane_needs_parallel_axes_apart() {
    let z = [ri(0), ri(0), ri(1)];
    let x = [ri(1), ri(0), ri(0)];
    let o = [ri(1), ri(2), ri(3)];
    assert_eq!(
        radical_plane(&o, &z, &big(4), &[ri(0); 3], &x, &big(4)),
        Some(RadicalPlane::NotParallel)
    );
    assert_eq!(
        radical_plane(
            &o,
            &z,
            &big(4),
            &[ri(1), ri(2), ri(-7)],
            &[ri(0), ri(0), ri(-3)],
            &big(9)
        ),
        Some(RadicalPlane::Coaxial)
    );
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// **The plane is the difference of the two cylinders' forms**, as an identity at any point:
    /// `F₁(p) − F₂(p) = −2·(plane at p)`, so a point on both cylinders is on the plane. The second
    /// axis is the first scaled by `k` (either sign), which names the same cylinder.
    #[test]
    fn the_radical_plane_is_the_difference_of_the_forms(
        o1 in proptest::array::uniform3(-20i128..20),
        o2 in proptest::array::uniform3(-20i128..20),
        m in proptest::array::uniform3(-4i128..5),
        k in proptest::sample::select(vec![-3i128, -1, 1, 2]),
        r1 in 1i128..60, r2 in 1i128..60,
        p in proptest::array::uniform3(-30i128..30),
        den in 1i128..7,
    ) {
        proptest::prop_assume!(m != [0, 0, 0]);
        let v = |a: [i128; 3]| a.map(|c| r(c, den));
        let (o1, o2, mv, p) = (v(o1), v(o2), m.map(ri), v(p));
        let m2 = m.map(|c| ri(c * k));
        match radical_plane(&o1, &mv, &big(r1), &o2, &m2, &big(r2)).unwrap() {
            RadicalPlane::Plane(pl) => {
                let at = dot3_rat(&[pl[0], pl[1], pl[2]], &p).unwrap().checked_add(pl[3]).unwrap();
                let diff = cylinder_form(&p, &o1, &mv, ri(r1))
                    .checked_sub(cylinder_form(&p, &o2, &mv, ri(r2)))
                    .unwrap();
                proptest::prop_assert_eq!(diff, ri(-2).checked_mul(at).unwrap());
            }
            RadicalPlane::Coaxial => {
                let d = vec_sub_rat(&o1, &o2).unwrap();
                proptest::prop_assert!(is_zero3(&cross3_rat(&d, &mv).unwrap()));
            }
            RadicalPlane::NotParallel => proptest::prop_assert!(false, "the axes are parallel"),
        }
    }
}

/// **A plane section's radial and counter-clockwise tangent, read at its points** — hand-derived.
/// The cylinder stands on the `z` axis, radius 2. The plane `z = y/4 + 5/2` cuts it in an ellipse;
/// its meet with `y = 0` is `(±2, 0, 5/2)`. At `(2, 0, 5/2)` the radial is `(2, 0, 0)` and the
/// tangent along `n × g` is `(0, 2, 1/2)` — counter-clockwise about `+z` (`+y` at angle 0) and
/// climbing, because the plane rises with `y`; at `(−2, 0, 5/2)` both are negated. So against
/// `d = +z` the tangent reads `+1` at the first and `−1` at the second, against `d = +y` it reads
/// `+1` at the first; the plane's other facing reads the same. Against a vector along the axis the
/// radial reads `0` (nothing off the axis), and `(1, 0, 1)` reads as `+x`. A plane across the axis
/// is the circle's case — at `(2, 0, 5)` its tangent is `+y`, with no climb. A plane along the
/// axis has no section.
#[test]
fn a_sections_radial_and_tangent_are_read_off_the_axis() {
    let (o, m) = ([ri(0); 3], [ri(0), ri(0), ri(1)]);
    let radius = BigRat::from(ri(4));
    let at = |p1: [Rat; 4], x_positive: bool| -> (MeetLine, QuadVal) {
        let CylinderMeet::Pair { line, s } =
            plane_plane_cylinder(&p1, &[ri(0), ri(1), ri(0), ri(0)], &o, &m, &radius)
                .expect("fits")
        else {
            panic!("the plane y = 0 meets the section twice")
        };
        let pick = s
            .into_iter()
            .find(|v| (line.point_approx(v)[0] > 0.0) == x_positive)
            .expect("one root on each side of x = 0");
        (line, pick)
    };
    let slant = [ri(0), r(-1, 4), ri(1), r(-5, 2)];
    let n = [ri(0), r(-1, 4), ri(1)];
    let flipped = [ri(0), r(1, 4), ri(-1)];
    let (z, y, x) = (
        [ri(0), ri(0), ri(1)],
        [ri(0), ri(1), ri(0)],
        [ri(1), ri(0), ri(0)],
    );
    let (east, west) = (at(slant, true), at(slant, false));
    let read = |n: &[Rat; 3], d: &[Rat; 3], p: &(MeetLine, QuadVal)| {
        ccw_tangent_side(n, d, &o, &m, (&p.0, &p.1)).expect("no overflow")
    };
    assert_eq!(read(&n, &z, &east), 1, "climbing at angle 0");
    assert_eq!(read(&n, &z, &west), -1, "falling at angle π");
    assert_eq!(read(&n, &y, &east), 1, "counter-clockwise at angle 0 is +y");
    assert_eq!(read(&n, &y, &west), -1);
    assert_eq!(read(&flipped, &z, &east), 1, "either facing");
    assert_eq!(read(&flipped, &y, &west), -1, "either facing");
    let side = |v: &[Rat; 3], p: &(MeetLine, QuadVal)| {
        axial_side(v, &o, &m, (&p.0, &p.1)).expect("no overflow")
    };
    assert_eq!(
        side(&z, &east),
        0,
        "a vector along the axis has no radial part"
    );
    assert_eq!(side(&[ri(1), ri(0), ri(1)], &east), 1);
    assert_eq!(side(&[ri(1), ri(0), ri(1)], &west), -1);
    assert_eq!(side(&x, &east), 1);
    let across = [ri(0), ri(0), ri(1), ri(-5)];
    let circle = at(across, true);
    assert_eq!(read(&[ri(0), ri(0), ri(1)], &y, &circle), 1);
    assert_eq!(
        read(&[ri(0), ri(0), ri(1)], &z, &circle),
        0,
        "a circle does not climb"
    );
    assert_eq!(
        ccw_tangent_side(&x, &y, &o, &m, (&circle.0, &circle.1)),
        None,
        "a plane along the axis has no section"
    );
}

/// The `z`-axis cylinder of radius 2 the section-order fixtures stand on.
fn z_cylinder_r2() -> crate::CylinderDef {
    crate::CylinderDef::new(
        [ri(0); 3],
        [ri(0), ri(0), ri(1)],
        [ri(1), ri(0), ri(0)],
        BigRat::from(ri(4)),
    )
    .expect("a cylinder")
}

/// **Every arm of the section-height ladder, hand-derived** on the `z`-axis cylinder of radius 2,
/// angle 0 along `+x`. `P: z = y/4 + 5/2` climbs with `y` over `z ∈ [2, 3]`.
/// - `Q: z = 5` lies above it everywhere: asked at no generator, `P` is lower, and `Q` higher.
/// - `C: z = 5/2` crosses it where `y = 0`: at `(2, 0)` (angle 0) `P` rises past `C` — lower just
///   before, higher just after; at `(−2, 0)` (angle π) the other way round. Asked at no generator,
///   the two cross: no one answer.
/// - `T: z = −y/4 + 7/2` touches `P` at `(0, 2)` (angle π/2), where both are 3, and lies above it
///   on both sides; asked at no generator they do not cross.
/// - `P' : z = y/4 + 7/2` is `P` slid up — parallel normals, lower everywhere; `P` against itself,
///   or against its other facing, is one plane.
#[test]
fn a_section_height_order_is_read_arm_by_arm() {
    use core::cmp::Ordering::{Equal, Greater, Less};
    let def = z_cylinder_r2();
    let p = [ri(0), r(-1, 4), ri(1), r(-5, 2)];
    let q = [ri(0), ri(0), ri(1), ri(-5)];
    let c = [ri(0), ri(0), ri(1), r(-5, 2)];
    let t = [ri(0), r(1, 4), ri(1), r(-7, 2)];
    let p_up = [ri(0), r(-1, 4), ri(1), r(-7, 2)];
    let p_flipped = [ri(0), r(1, 4), ri(-1), r(5, 2)];
    let ord = |a: &[Rat; 4], b: &[Rat; 4], at: Option<&(MeetLine, QuadVal)>, toward| {
        section_height_order(a, b, &def, at.map(|x| (&x.0, &x.1)), toward).expect("no overflow")
    };
    let of = SectionOrder::Ordered;
    assert_eq!(ord(&p, &q, None, Toward::After), of(Less));
    assert_eq!(ord(&q, &p, None, Toward::After), of(Greater));
    assert_eq!(ord(&p, &c, None, Toward::After), SectionOrder::Crosses);
    assert_eq!(
        ord(&p, &t, None, Toward::After),
        of(Less),
        "a touch is no crossing"
    );
    assert_eq!(ord(&p, &p_up, None, Toward::After), of(Less));
    assert_eq!(ord(&p, &p, None, Toward::After), of(Equal));
    assert_eq!(ord(&p, &p_flipped, None, Toward::Before), of(Equal));
    assert_eq!(
        ord(&p_flipped, &q, None, Toward::After),
        of(Less),
        "either facing"
    );

    let (o, m) = (def.origin(), def.dir());
    let CylinderMeet::Pair { line, s } =
        plane_plane_cylinder(&p, &c, &o, &m, def.r2()).expect("fits")
    else {
        panic!("P and C cross the cylinder twice")
    };
    let east = s
        .iter()
        .find(|v| line.point_approx(v)[0] > 0.0)
        .cloned()
        .expect("one crossing at angle 0");
    let west = s
        .iter()
        .find(|v| line.point_approx(v)[0] < 0.0)
        .cloned()
        .expect("one crossing at angle π");
    let (east, west) = ((line.clone(), east), (line, west));
    assert_eq!(
        ord(&p, &c, Some(&east), Toward::At),
        of(Equal),
        "they meet there"
    );
    assert_eq!(ord(&p, &q, Some(&east), Toward::At), of(Less));
    assert_eq!(ord(&p, &c, Some(&east), Toward::After), of(Greater));
    assert_eq!(ord(&p, &c, Some(&east), Toward::Before), of(Less));
    assert_eq!(ord(&p, &c, Some(&west), Toward::After), of(Less));
    assert_eq!(ord(&p, &c, Some(&west), Toward::Before), of(Greater));
    assert_eq!(
        ord(&c, &p, Some(&east), Toward::After),
        of(Less),
        "antisymmetric"
    );
    // Apart at the generator, the answer is the same on both sides of it.
    assert_eq!(ord(&p, &q, Some(&east), Toward::Before), of(Less));

    let CylinderMeet::Tangent { line, s } =
        plane_plane_cylinder(&p, &t, &o, &m, def.r2()).expect("fits")
    else {
        panic!("P and T touch on the cylinder")
    };
    let touch = (line, QuadVal::from_rat(s));
    assert_eq!(ord(&p, &t, Some(&touch), Toward::After), of(Less));
    assert_eq!(ord(&p, &t, Some(&touch), Toward::Before), of(Less));
    assert_eq!(ord(&t, &p, Some(&touch), Toward::Before), of(Greater));

    let along = [ri(1), ri(0), ri(0), ri(0)];
    assert_eq!(
        section_height_order(&p, &along, &def, None, Toward::After),
        None,
        "a plane along the axis has no section"
    );
    // Where they meet: `Q` nowhere, `C` twice, `T` once, `P` against its other facing is itself.
    let meet = |a: &[Rat; 4], b: &[Rat; 4]| section_meet(a, b, &def);
    assert_eq!(meet(&p, &q), Some(SectionMeet::Apart));
    assert_eq!(meet(&p, &p_up), Some(SectionMeet::Apart));
    assert_eq!(meet(&p, &c), Some(SectionMeet::Cross));
    assert_eq!(meet(&p, &t), Some(SectionMeet::Touch));
    assert_eq!(meet(&p, &p_flipped), Some(SectionMeet::Same));
    assert_eq!(meet(&p, &along), None);
}

/// The `f64` picture of a section's height above the generator at angle `θ` on the `z`-axis
/// cylinder of radius 2 — the oracle the property tests read the exact ladder against.
fn section_height_f64(l: &[Rat; 4], theta: f64) -> f64 {
    let (x, y) = (2.0 * theta.cos(), 2.0 * theta.sin());
    -(l[0].to_f64() * x + l[1].to_f64() * y + l[3].to_f64()) / l[2].to_f64()
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// **At a generator two sections cross on, the ladder agrees with the heights a little way
    /// to either side** — the tie the value arm alone cannot answer, built on purpose (a random
    /// generator meets a crossing with probability zero). The generator is a crossing of `P` and
    /// `Q` themselves; where their line only touches the cylinder the touch is the generator.
    /// Asked at no generator, the answer is `Crosses` exactly when the planes' line crosses the
    /// cylinder twice, and otherwise the one sign the heights keep all the way round.
    #[test]
    fn a_section_order_agrees_with_the_heights_beside_its_generator(
        p in proptest::array::uniform4(-6i128..7),
        q in proptest::array::uniform4(-6i128..7),
    ) {
        use core::cmp::Ordering::{Greater, Less};
        proptest::prop_assume!(p[2] != 0 && q[2] != 0);
        let def = z_cylinder_r2();
        let (p, q) = (p.map(ri), q.map(ri));
        let (o, m) = (def.origin(), def.dir());
        let diff = |th: f64| section_height_f64(&p, th) - section_height_f64(&q, th);
        let theta_of = |line: &MeetLine, s: &QuadVal| {
            let x = line.point_approx(s);
            x[1].atan2(x[0])
        };
        // A little way to either side, but nearer than the other crossing.
        let check = |line: &MeetLine, s: &QuadVal, near: f64| -> Result<(), proptest::test_runner::TestCaseError> {
            let th = theta_of(line, s);
            for (toward, d) in [(Toward::After, near), (Toward::Before, -near)] {
                let got = section_height_order(&p, &q, &def, Some((line, s)), toward).expect("fits");
                let h = diff(th + d);
                if h.abs() > 1e-12 {
                    let want = SectionOrder::Ordered(if h > 0.0 { Greater } else { Less });
                    proptest::prop_assert_eq!(got, want, "θ = {}, {:?}", th, toward);
                }
            }
            Ok(())
        };
        let got = section_height_order(&p, &q, &def, None, Toward::After).expect("fits");
        // Where they meet is where the line of their planes pierces the cylinder.
        let meet = section_meet(&p, &q, &def).expect("neither plane runs along the axis");
        let want = match plane_plane_cylinder(&p, &q, &o, &m, def.r2()).expect("fits") {
            CylinderMeet::Pair { .. } => SectionMeet::Cross,
            CylinderMeet::Tangent { .. } => SectionMeet::Touch,
            CylinderMeet::CoincidentPlanes => SectionMeet::Same,
            _ => SectionMeet::Apart,
        };
        proptest::prop_assert_eq!(meet, want);
        match plane_plane_cylinder(&p, &q, &o, &m, def.r2()).expect("fits") {
            CylinderMeet::Pair { line, s } => {
                let gap = (theta_of(&line, &s[0]) - theta_of(&line, &s[1])).abs();
                let gap = gap.min(core::f64::consts::TAU - gap);
                let near = (gap / 4.0).min(1e-4);
                for v in &s {
                    check(&line, v, near)?;
                }
                proptest::prop_assert_eq!(got, SectionOrder::Crosses);
            }
            meet => {
                if let CylinderMeet::Tangent { line, s } = meet {
                    check(&line, &QuadVal::from_rat(s), 1e-4)?;
                }
                // No crossing: the heights keep one order all the way round.
                let h = (0..720)
                    .map(|i| diff(f64::from(i) * core::f64::consts::TAU / 720.0))
                    .fold(0.0f64, |a, h| if h.abs() > a.abs() { h } else { a });
                if h.abs() > 1e-9 {
                    let want = SectionOrder::Ordered(if h > 0.0 { Greater } else { Less });
                    proptest::prop_assert_eq!(got, want);
                }
            }
        }
    }
}

/// **One surface, however it is stated** — [`crate::CylinderDef::same_surface`] holds through the
/// origin slid along the axis, the axis scaled (and reversed), the seam turned; a step off the
/// axis, a tilt or another radius is another surface. The last pair is one whose origins differ
/// by more than `Rat` can state — a checked subtraction would have run out — and it is answered.
#[test]
fn two_statements_of_one_cylinder_are_one_surface() {
    let def = |o: [Rat; 3], m: [Rat; 3], e: [Rat; 3], r2: i128| {
        crate::CylinderDef::new(o, m, e, big(r2)).expect("a cylinder")
    };
    let (o, m, e) = (
        [ri(1), ri(2), ri(3)],
        [ri(1), ri(2), ri(2)],
        [ri(0), ri(1), ri(0)],
    );
    let base = def(o, m, e, 2);
    let along = |t: Rat| -> [Rat; 3] {
        core::array::from_fn(|k| o[k].checked_add(t.checked_mul(m[k]).unwrap()).unwrap())
    };
    let scaled = |k: Rat| m.map(|c| c.checked_mul(k).unwrap());
    for (twin, what) in [
        (
            def(along(r(7, 3)), m, e, 2),
            "the origin slid along the axis",
        ),
        (def(o, scaled(r(5, 2)), e, 2), "the axis scaled"),
        (def(o, scaled(ri(-1)), e, 2), "the axis reversed"),
        (def(o, m, [ri(1), ri(0), ri(0)], 2), "another seam"),
        (
            def(along(ri(-4)), scaled(r(-1, 3)), [ri(3), ri(1), ri(1)], 2),
            "all three",
        ),
    ] {
        assert!(base.same_surface(&twin), "{what}");
        assert!(twin.same_surface(&base), "{what}, asked the other way");
    }
    for (other, what) in [
        (
            def([ri(1), ri(2), r(7, 2)], m, e, 2),
            "an origin off the axis",
        ),
        (def(o, [ri(1), ri(2), ri(3)], e, 2), "another direction"),
        (def(o, m, e, 3), "another radius"),
    ] {
        assert!(!base.same_surface(&other), "{what}");
        assert!(!other.same_surface(&base), "{what}, asked the other way");
    }
    // Origins `2¹²⁶` either side of zero on the axis: their difference is past `i128`.
    let far = Rat::from_int(1i128 << 126);
    let z = [ri(0), ri(0), ri(1)];
    let (lo, hi) = (
        def([ri(0), ri(0), Rat::from_int(-(1i128 << 126))], z, e, 2),
        def([ri(0), ri(0), far], z, e, 2),
    );
    assert!(
        lo.same_surface(&hi),
        "one axis, origins too far apart to subtract"
    );
    let off = def([ri(1), ri(0), far], z, e, 2);
    assert!(
        !lo.same_surface(&off),
        "a parallel axis one off, as far along"
    );
}

/// **The shape of a meet is one answer on both roads.** Over a grid of cylinders (axes along `z`,
/// `(1, 1, 0)` and `(1, 2, 2)`, radii² 4, 2 and 25, origins at two lattice points) and every pair of
/// planes from normals off, across and along each axis at offsets −3 to 3, the checked meet's arm
/// ([`plane_plane_cylinder`]) and the exact shape ([`line_meet_shape`]) agree — and every shape
/// occurs, the two along-the-axis ones (a ruling, a line off the surface) and the one-plane-along
/// ones among them.
#[test]
fn the_shape_of_a_meet_is_one_answer_on_both_roads() {
    use std::collections::HashSet;
    let normals: [[i128; 3]; 10] = [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [1, -1, 0],
        [1, 0, 1],
        [0, 1, 1],
        [1, 1, 1],
        [2, -2, 1],
        [3, 4, 0],
    ];
    let planes: Vec<[Rat; 4]> = normals
        .iter()
        .flat_map(|n| (-3..=3).map(move |d| [ri(n[0]), ri(n[1]), ri(n[2]), ri(d)]))
        .collect();
    let mut seen = HashSet::new();
    for (m, e) in [
        ([0, 0, 1], [1, 0, 0]),
        ([1, 1, 0], [0, 0, 1]),
        ([1, 2, 2], [0, 1, -1]),
    ] {
        for r2 in [4, 2, 25] {
            for o in [[0, 0, 0], [1, -1, 2]] {
                let def = crate::CylinderDef::new(o.map(ri), m.map(ri), e.map(ri), big(r2))
                    .expect("a cylinder");
                for p in &planes {
                    for q in &planes {
                        let meet = plane_plane_cylinder(p, q, &def.origin(), &def.dir(), def.r2())
                            .expect("small integers fit");
                        let shape = line_meet_shape(p, q, &def);
                        assert_eq!(LineShape::of(&meet), shape, "{p:?} ∩ {q:?} on {def:?}");
                        seen.insert(format!("{shape:?}"));
                    }
                }
            }
        }
    }
    assert_eq!(seen.len(), 7, "every shape occurs: {seen:?}");
}

/// **A meet past `Rat` keeps its shape.** A cube of side `2.0000000000000003e-7` bored by a cylinder
/// of radius `5e-8` about `(h, h)`, `h` half the side, all full-digit decimals: the checked meet of
/// its faces' planes runs out of `Rat`, and the shape is still answered — a vertical edge's line
/// misses along the axis, a top edge's line misses, a line over the bore crosses it, the plane
/// `h + r` touches it and its line through `y = h` is a ruling. Two opposite faces are parallel on
/// either road: the checked road asks no more than one product of them.
#[test]
fn a_meet_past_rat_keeps_its_shape() {
    let d = |x: f64| Rat::from_decimal(x).expect("a decimal");
    let s = 2.0000000000000003e-7;
    let h = s / 2.0;
    let rr = d(5e-8);
    let def = crate::CylinderDef::new(
        [d(h), d(h), d(-h)],
        [ri(0), ri(0), ri(1)],
        [ri(0), ri(-1), ri(0)],
        crate::BigRat::from(rr.checked_mul(rr).expect("fits")),
    )
    .expect("a cylinder");
    let neg = |x: Rat| ri(0).checked_sub(x).expect("fits");
    let x_at = |x: Rat| [ri(1), ri(0), ri(0), neg(x)];
    let y_at = |y: Rat| [ri(0), ri(1), ri(0), neg(y)];
    let z_at = |z: Rat| [ri(0), ri(0), ri(1), neg(z)];
    let rim = d(h).checked_add(rr).expect("fits");
    for (what, p, q, want) in [
        (
            "a vertical edge",
            x_at(ri(0)),
            y_at(ri(0)),
            LineShape::AxisParallelMiss,
        ),
        ("a top edge", y_at(ri(0)), z_at(d(s)), LineShape::Miss),
        ("over the bore", y_at(d(h)), z_at(d(s)), LineShape::Pair),
        (
            "touching the bore",
            x_at(rim),
            z_at(d(s)),
            LineShape::Tangent,
        ),
        ("on the bore", x_at(rim), y_at(d(h)), LineShape::OnRuling),
    ] {
        assert!(
            plane_plane_cylinder(&p, &q, &def.origin(), &def.dir(), def.r2()).is_none(),
            "{what}: the checked meet runs out"
        );
        assert_eq!(line_meet_shape(&p, &q, &def), want, "{what}");
        assert_eq!(line_meet_exact(&p, &q, &def).err(), Some(want), "{what}");
    }
    let (p, q) = (x_at(ri(0)), x_at(d(s)));
    assert_eq!(line_meet_shape(&p, &q, &def), LineShape::ParallelPlanes);
    assert!(matches!(
        line_meet_exact(&p, &q, &def),
        Ok(CylinderMeet::ParallelPlanes)
    ));
}
