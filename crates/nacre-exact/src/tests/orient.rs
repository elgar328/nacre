//! Unit tests of the orientation sign past `i128` — the wide arm (`residual_sign_big`) against
//! the narrow one.

use super::*;
use proptest::prelude::*;

/// **The population the narrow route cannot reach — and the reason the sign is total.**
///
/// Two decimal-window denominators of `10^22` put the determinant's product denominator at
/// `10^44`, past `i128` — precisely what `from_decimal`'d profile coordinates produce. The
/// answers are hand-computable: `(0,0) → (1/d,0) → (0,1/d)` turns counter-clockwise, its
/// mirror clockwise, and a doubled point on the same ray is collinear.
#[test]
fn an_orientation_past_i128_still_gets_its_sign() {
    let d = 10i128.pow(22);
    let r = |n: i128, den: i128| Rat::new(n, den).unwrap();
    let (o, x, y) = (
        [r(0, 1), r(0, 1)],
        [r(1, d), r(0, 1)],
        [r(0, 1), r(1, d + 1)],
    );
    // The narrow route must actually be dead here, or this pins nothing (self-qualification).
    assert!(
        r(1, d).checked_mul(r(1, d + 1)).is_none(),
        "the product denominator was expected to overflow i128"
    );
    assert_eq!(orient2d_rat(o, x, y), 1, "counter-clockwise");
    assert_eq!(orient2d_rat(o, y, x), -1, "clockwise");
    let far = [r(2, d), r(2, d)];
    let near = [r(1, d + 1), r(1, d + 1)];
    assert_eq!(orient2d_rat(o, near, far), 0, "one ray, three points");
}

proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// **The residual's two arms must be the same function** — `plane_residual_sign` runs the
    /// `Rat` substitution first, so wherever it answers the `BigInt` arm is never consulted
    /// (the `orient2d` arrangement, one dimension up).
    #[test]
    fn the_big_residual_answers_what_the_narrow_one_does(
        // Small enough that the canonical name always fits i128 (the lifted integers stay
        // near 2^40 and the derivation's peak near 2^122), so `narrow()` below cannot shrug.
        xs in prop::array::uniform9(-(1i64 << 10)..(1i64 << 10)),
        ds in prop::array::uniform9(1i64..(1i64 << 10)),
    ) {
        let r = |i: usize| Rat::new(xs[i] as i128, ds[i] as i128).unwrap();
        let (a, b, c) = ([r(0), r(1), r(2)], [r(3), r(4), r(5)], [r(6), r(7), r(8)]);
        if let Some(name) = plane_name_exact(a, b, c) {
            let coeffs = name.narrow().expect("small operands stay narrow");
            let ci = coeffs.map(|x| num_bigint::BigInt::from(x.numer()));
            // The naming points themselves: both arms must call them on-plane...
            for p in [a, b, c] {
                prop_assert_eq!(plane_residual_sign(&name, p), 0);
                prop_assert_eq!(residual_sign_big(&ci, p), 0);
            }
            // ...and an off-plane probe (a naming point pushed along the normal) must get
            // the same nonzero sign from both.
            let n = [coeffs[0], coeffs[1], coeffs[2]];
            if let Some(q) = (|| -> Option<[Rat; 3]> {
                Some([
                    a[0].checked_add(n[0])?,
                    a[1].checked_add(n[1])?,
                    a[2].checked_add(n[2])?,
                ])
            })() {
                let s = plane_residual_sign(&name, q);
                prop_assert_eq!(s, 1, "n·n > 0: the push is to the positive side");
                prop_assert_eq!(residual_sign_big(&ci, q), s);
            }
        }
    }
}

/// **The plane–axis relation answers from the statements, not from a tolerance** — a normal a
/// hair off either relation (`1e-10` in a full-width decimal) is `Oblique`, and neither a
/// positive scale nor a sign of either vector moves the answer.
#[test]
fn an_axis_relation_is_exact_and_scale_free() {
    let r = Rat::from_int;
    let hair = Rat::from_decimal(1e-10).expect("a short decimal");
    let z = [r(0), r(0), r(1)];
    for (n, want) in [
        ([r(0), r(0), r(3)], AxisRelation::Across),
        ([r(0), r(0), r(-1)], AxisRelation::Across),
        ([r(2), r(-5), r(0)], AxisRelation::Along),
        ([hair, r(0), r(1)], AxisRelation::Oblique),
        ([r(1), r(0), hair], AxisRelation::Oblique),
    ] {
        assert_eq!(axis_relation(&n, &z), want, "{n:?}");
        let scaled = n.map(|x| {
            x.checked_mul(Rat::new(-7, 3).expect("a ratio"))
                .expect("small")
        });
        assert_eq!(axis_relation(&scaled, &z), want, "scaled {n:?}");
    }
}

fn rat(n: i128) -> Rat {
    Rat::from_int(n)
}

/// `[1, 2, …, N]`, then the same with component `at` replaced by `v`.
fn ramp<const N: usize>() -> [Rat; N] {
    core::array::from_fn(|k| rat(k as i128 + 1))
}

fn with<const N: usize>(at: usize, v: Rat) -> [Rat; N] {
    let mut out = ramp::<N>();
    out[at] = v;
    out
}

/// **Every component is computed, and an overflow in any one of them is `None`** — checked at each
/// position, the last included, for each length: a body that stopped one short of `N` (or ran a
/// fixed `0..3`) is green on the values and red here.
fn every_position_overflows<const N: usize>() {
    let max = rat(i128::MAX);
    let min = rat(i128::MIN);
    for at in 0..N {
        assert_eq!(
            vec_add_rat(&with::<N>(at, max), &ramp::<N>()),
            None,
            "add, N = {N}, at {at}"
        );
        assert_eq!(
            vec_sub_rat(&with::<N>(at, min), &ramp::<N>()),
            None,
            "sub, N = {N}, at {at}"
        );
        assert_eq!(
            vec_scale_rat(&with::<N>(at, max), rat(2)),
            None,
            "scale, N = {N}, at {at}"
        );
        assert_eq!(
            vec_neg_rat(&with::<N>(at, min)),
            None,
            "neg, N = {N}, at {at}"
        );
    }
}

#[test]
fn a_vector_operation_overflows_in_any_component() {
    every_position_overflows::<2>();
    every_position_overflows::<3>();
    every_position_overflows::<4>();
}

#[test]
fn vector_operations_compute_each_component() {
    let a = [rat(5), Rat::new(-1, 3).unwrap(), rat(7), rat(6)];
    let b = [rat(2), Rat::new(1, 2).unwrap(), rat(-4), rat(9)];
    assert_eq!(
        vec_add_rat(&a, &b),
        Some([rat(7), Rat::new(1, 6).unwrap(), rat(3), rat(15)])
    );
    // No component is zero, so a body that skips one is red; the operand order is `a − b`, which
    // differs from `b − a` in every component here.
    assert_eq!(
        vec_sub_rat(&a, &b),
        Some([rat(3), Rat::new(-5, 6).unwrap(), rat(11), rat(-3)])
    );
    assert_eq!(
        vec_scale_rat(&a, Rat::new(-3, 2).unwrap()),
        Some([
            Rat::new(-15, 2).unwrap(),
            Rat::new(1, 2).unwrap(),
            Rat::new(-21, 2).unwrap(),
            rat(-9)
        ])
    );
    assert_eq!(
        vec_neg_rat(&a),
        Some([rat(-5), Rat::new(1, 3).unwrap(), rat(-7), rat(-6)])
    );
    let p = [rat(1), rat(-2)];
    assert_eq!(vec_sub_rat(&p, &[rat(4), rat(1)]), Some([rat(-3), rat(-3)]));
    assert_eq!(vec_add_rat(&p, &[rat(4), rat(1)]), Some([rat(5), rat(-1)]));
}

/// The two spellings of a negation the kernel used, `0 − x` and `x·(−1)`, fail on the same inputs:
/// a numerator of `i128::MIN` and nothing else — a denominator of `i128::MIN` cannot occur, since
/// `Rat` keeps the sign on the numerator.
#[test]
fn a_negation_is_a_scale_by_minus_one() {
    let minus_one = rat(-1);
    for v in [
        [rat(i128::MIN), rat(1), rat(0)],
        [rat(i128::MAX), Rat::new(i128::MIN + 1, 3).unwrap(), rat(-1)],
        [
            Rat::new(1, i128::MAX).unwrap(),
            rat(0),
            Rat::new(-7, 9).unwrap(),
        ],
    ] {
        assert_eq!(vec_neg_rat(&v), vec_scale_rat(&v, minus_one), "{v:?}");
    }
}

/// **The dot product reads every term, and an overflow in any one of them is `None`** — a product
/// past `i128` (`MAX·2`) at each position, the last included, and a sum past it (`MAX` then a
/// positive term), for each length: a body that stopped one term short is green on a value that
/// happens to fit and red here.
fn every_dot_term_overflows<const N: usize>() {
    let max = rat(i128::MAX);
    let twos = [rat(2); N];
    let ones = [rat(1); N];
    for at in 0..N {
        assert_eq!(
            dot_rat(&with::<N>(at, max), &twos),
            None,
            "product, N = {N}, at {at}"
        );
        assert_eq!(
            dot_rat(&with::<N>(at, max), &ones),
            None,
            "sum, N = {N}, at {at}"
        );
    }
}

#[test]
fn a_dot_product_overflows_in_any_term() {
    every_dot_term_overflows::<2>();
    every_dot_term_overflows::<3>();
    every_dot_term_overflows::<4>();
}

#[test]
fn a_dot_product_sums_every_term() {
    let a = [rat(5), Rat::new(-1, 3).unwrap(), rat(7), rat(6)];
    let b = [rat(2), Rat::new(1, 2).unwrap(), rat(-4), rat(9)];
    // 10 − 1/6 − 28 + 54: no term is zero and the terms have both signs, so a body that skips a
    // term or subtracts one is red.
    assert_eq!(dot_rat(&a, &b), Rat::new(215, 6));
    assert_eq!(
        dot_rat(&[a[0], a[1], a[2]], &[b[0], b[1], b[2]]),
        Rat::new(-109, 6)
    );
    assert_eq!(dot_rat(&[a[0], a[1]], &[b[0], b[1]]), Rat::new(59, 6));
    assert_eq!(dot_rat::<0>(&[], &[]), Some(rat(0)));
}

/// **The terms are added left to right** — the order every caller's overflow set was measured in.
/// `MAX + 1 − 1` leaves `i128` after the second term though the whole is `MAX`; `MAX − 1 + 1`
/// never does.
#[test]
fn a_dot_product_adds_its_terms_left_to_right() {
    let ones = [rat(1); 3];
    assert_eq!(dot_rat(&[rat(i128::MAX), rat(1), rat(-1)], &ones), None);
    assert_eq!(
        dot_rat(&[rat(i128::MAX), rat(-1), rat(1)], &ones),
        Some(rat(i128::MAX))
    );
}
