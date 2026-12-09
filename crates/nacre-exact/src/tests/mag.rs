use super::*;

/// The reason this type exists: a radius the ladder actually produces must not become zero.
/// An `f64` cannot hold `2^-2048`; this must, and must still compare as positive.
#[test]
fn a_deep_ladder_radius_does_not_underflow_to_zero() {
    let r = Mag::pow2(-2048);
    assert!(!r.is_zero(), "a 2048-bit rung's radius vanished");
    assert!(2f64.powi(-2048) == 0.0, "an f64 radius would underflow");
    // …and it still orders correctly against an even smaller one.
    assert!(Mag::pow2(-4096).lt(r));
    assert!(!r.lt(Mag::pow2(-4096)));
}

/// Products and sums stay bounds — never below the exact answer — across the whole exponent
/// range the ladder uses, where the `f64` arithmetic they are made of has long since flushed
/// to zero.
#[test]
fn arithmetic_stays_above_the_exact_value() {
    // (3/4)·2^-1000 × (5/8)·2^-1000 = (15/32)·2^-2000
    let a = Mag::scaled(0.75, -1000);
    let b = Mag::scaled(0.625, -1000);
    let p = a.times(b);
    // The exact product, one relative step below, must be strictly under the bound.
    let exact_lo = Mag::scaled(0.46875 * (1.0 - 4.0 * f64::EPSILON), -2000);
    assert!(exact_lo.lt(p), "product bound fell below the exact value");
    // Adding a far smaller term never shrinks the sum.
    let s = p.plus(Mag::pow2(-9000));
    assert!(!s.lt(p));
}

/// Addition across a small exponent gap is a real sum, not a shortcut to the larger term.
#[test]
fn addition_across_a_small_gap_sums_both_terms() {
    let s = Mag::pow2(-100).plus(Mag::pow2(-101)); // = 0.75 · 2^-99
    assert!(Mag::scaled(0.7, -99).lt(s), "the smaller term was dropped");
    assert!(s.lt(Mag::scaled(0.8, -99)), "the sum overshot");
}

/// `pow2_f64` stands in for `2f64.powi`, so what matters is that it agrees exactly — every
/// exponent a caller can reach must give the bit-identical `powi` value.
#[test]
fn the_power_of_two_shortcut_is_bit_identical() {
    for k in -GAP..=GAP {
        assert_eq!(
            pow2_f64(k).to_bits(),
            2f64.powi(k as i32).to_bits(),
            "2^{k}"
        );
    }
}

/// `upper_f64` answers `2^e` itself over the normal range and floors at the smallest normal
/// below it. `black_box` keeps `e` a runtime value: folded as a constant, `2f64.powi` is right
/// and its runtime zero does not show. The oracle doubles or halves `1.0`, exact for every
/// power of two an `f64` holds.
#[test]
fn an_upper_bound_below_the_normal_range_floors_at_the_smallest_normal() {
    for e in [1023i64, 0, -1021, -1022] {
        let bound = std::hint::black_box(Mag::pow2(e - 1)); // exp2() == e
        let step = if e >= 0 { 2.0 } else { 0.5 };
        let want = (0..e.abs()).fold(1.0f64, |x, _| x * step);
        assert_eq!(bound.upper_f64().to_bits(), want.to_bits(), "2^{e}");
    }
    for e in [-1023i64, -1050, -1074, -1075, -4000] {
        let bound = std::hint::black_box(Mag::pow2(e - 1));
        assert_eq!(bound.upper_f64(), f64::MIN_POSITIVE, "2^{e}");
    }
}

/// A `BigFloat`'s size reads the same way: its octave's top `2^exponent` (so a power of two
/// reads one octave high), the smallest normal below the normal range, and infinity for a
/// value with no exponent. `2^-1050` is the case `2f64.powi` gets wrong: its octave's
/// top `2^-1049` is an `f64` (a subnormal), yet `2f64.powi(-1049)` with a runtime exponent reads
/// `0.0`. `2^-1100` is past every `f64`, so there any `f64` reading of `2^e` is `0.0`.
#[test]
fn a_bigfloats_size_floors_at_the_smallest_normal_and_never_reads_zero() {
    let p = 64;
    let big = |x: f64| BigFloat::from_f64(x, p);
    assert_eq!(bigfloat_upper_f64(&big(0.0)), 0.0);
    assert_eq!(bigfloat_upper_f64(&big(0.75)), 1.0);
    assert_eq!(bigfloat_upper_f64(&big(-0.75)), 1.0);
    assert_eq!(bigfloat_upper_f64(&big(1.0)), 2.0);
    for k in [28, 78] {
        // 2^-1022 · 2^-k, exact in a BigFloat and below the normal range.
        let tiny = big(f64::MIN_POSITIVE).mul(&big(2f64.powi(-k)), p, crate::HP_RM);
        let e = std::hint::black_box(tiny.exponent().expect("finite"));
        if k == 28 {
            let top = f64::MIN_POSITIVE * 2f64.powi(e + 1022); // 2^-1049, exactly
            assert!(top > 0.0, "the octave's top is an f64");
            assert_eq!(2f64.powi(e), 0.0, "runtime 2f64.powi reads it as zero");
        }
        assert_eq!(
            bigfloat_upper_f64(&tiny),
            f64::MIN_POSITIVE,
            "2^-(1022 + {k})"
        );
    }
    assert_eq!(bigfloat_upper_f64(&big(f64::INFINITY)), f64::INFINITY);
}

/// A lower bound's value as an `f64` — exact over the normal range these tests stay in.
fn value(b: MagLo) -> f64 {
    b.0.m * 2f64.powi(b.0.e as i32)
}

/// `MagLo` rounds toward zero, and only by the step the arithmetic took upward: a product or
/// a quotient is the largest `f64` at or below the exact one. Some of these pairs round to
/// nearest *above* the exact value, so the step down is what keeps them bounds.
#[test]
fn a_lower_bound_is_the_largest_f64_at_or_below_the_exact_value() {
    let xs = [
        1.0 / 3.0,
        0.1,
        0.7,
        0.3,
        std::f64::consts::FRAC_PI_4,
        0.9,
        0.55,
    ];
    let (mut up_p, mut up_q) = (0, 0);
    for &x in &xs {
        for &y in &xs {
            let p = value(MagLo::of(x).times(MagLo::of(y)));
            assert!(x.mul_add(y, -p) >= 0.0, "{x}·{y}: {p} is above the product");
            assert!(
                x.mul_add(y, -p.next_up()) < 0.0,
                "{x}·{y}: {p} is not the tightest"
            );
            up_p += usize::from(x * y > p);
            let d = Mag::of(y); // a divisor's upper bound
            let dv = d.m * 2f64.powi(d.e as i32);
            let q = value(MagLo::of(x).over(d).expect("nonzero divisor"));
            assert!(
                q.mul_add(dv, -x) <= 0.0,
                "{x}/{dv}: {q} is above the quotient"
            );
            assert!(
                q.next_up().mul_add(dv, -x) > 0.0,
                "{x}/{dv}: {q} is not the tightest"
            );
            up_q += usize::from(x / dv > q);
        }
    }
    assert!(
        up_p > 0 && up_q > 0,
        "no pair rounded up — the step down went untested"
    );
}

/// An exact result takes no step: a power-of-two part of a size, a quotient of equals, a
/// product the `f64` holds.
#[test]
fn an_exact_lower_bound_stays_exact() {
    let s = Mag::of(3.0);
    let c = MagLo::fraction_of(s, -180);
    assert_eq!(
        c.0,
        Mag {
            m: s.m,
            e: s.e - 180
        }
    );
    assert_eq!(c.over(s), Some(MagLo::pow2(-180)));
    assert_eq!(MagLo::of(0.75).times(MagLo::of(4.0)), MagLo::of(3.0));
}

/// `minus` bounds the difference from below and refuses one that may not be positive;
/// `exceeds` is strict where `covers` is not.
#[test]
fn a_difference_and_a_comparison_keep_their_direction() {
    let d = value(MagLo::of(1.0).minus(Mag::of(0.25)).expect("positive"));
    assert!(d < 0.75 && d > 0.75 - 1e-15, "{d}");
    assert!(
        MagLo::of(1.0).minus(Mag::of(1.0)).is_none(),
        "1 − (≥ 1) may be zero"
    );
    let (lo, hi) = (MagLo::pow2(-3), Mag::pow2(-3));
    assert!(lo.covers(hi) && !lo.exceeds(hi));
    assert!(MagLo::pow2(-2).exceeds(hi) && !MagLo::pow2(-4).covers(hi));
}

/// `minus` rounds by `MagLo`'s rule: a difference the `f64` holds stays exact, one that rounded
/// up steps down to the largest `f64` at or below the exact value, and an `upper` past the
/// exponent gap takes the minuend one step down — every result a normalized mantissa. Against the
/// exact rational difference, with `upper` built exactly (`Mag::of` would inflate it a step, and
/// the test above subtracts such a bound, so it cannot see an exact difference).
#[test]
fn a_difference_is_the_largest_f64_at_or_below_the_exact_value() {
    use num_bigint::BigInt;
    use num_rational::BigRational;
    assert_eq!(MagLo::pow2(0).minus(Mag::pow2(-2)), Some(MagLo::of(0.75)));
    let rat = |b: Mag| {
        let r = BigRational::from_float(b.m).expect("finite");
        let two = BigRational::from_integer(BigInt::from(2));
        match b.e {
            e if e >= 0 => r * num_traits::pow(two, e as usize),
            e => r / num_traits::pow(two, (-e) as usize),
        }
    };
    let ms = [
        0.5,
        0.5 + f64::EPSILON / 2.0,
        2.0 / 3.0,
        0.7,
        0.9,
        1.0 - f64::EPSILON / 2.0,
    ];
    let (mut stepped, mut gapped) = (0, 0);
    for &am in &ms {
        for &bm in &ms {
            for de in [0, 1, 2, 10, 52, 53, 54, 55, 60, 61, 80] {
                let (a, b) = (Mag { m: am, e: 0 }, Mag { m: bm, e: -de });
                if !b.lt(a) {
                    continue;
                }
                let got = MagLo(a).minus(b).expect("a positive difference").0;
                assert!(
                    (0.5..1.0).contains(&got.m),
                    "{am} − {bm}·2^-{de}: mantissa {} out of range",
                    got.m
                );
                let exact = rat(a) - rat(b);
                assert!(rat(got) <= exact, "{am} − {bm}·2^-{de}: above the exact");
                let next = Mag {
                    m: got.m.next_up(),
                    e: got.e,
                };
                assert!(rat(next) > exact, "{am} − {bm}·2^-{de}: not the tightest");
                if de > GAP {
                    gapped += 1;
                } else if rat(Mag {
                    m: am - bm * pow2_f64(-de),
                    e: 0,
                }) > exact
                {
                    stepped += 1;
                }
            }
        }
    }
    assert!(
        stepped > 0 && gapped > 0,
        "no difference rounded up ({stepped}) or crossed the gap ({gapped})"
    );
}

/// `Mag::of` round-trips ordinary magnitudes without collapsing them.
#[test]
fn ordinary_magnitudes_survive_the_split_representation() {
    // Including the smallest subnormal, where `f64` has no room left below.
    for x in [1.0, 0.5, 1e-300, 5e-324, 1e300] {
        let b = Mag::of(x);
        assert!(!b.is_zero(), "{x} became a zero bound");
        // Halve via the exponent, so the comparison stays meaningful where `x · 0.9` would
        // round back onto `x`.
        assert!(Mag::scaled(x, -1).lt(b), "{x} lost its ordering");
    }
    assert!(Mag::of(0.0).is_zero());
}

/// **What has no bound is not bounded by zero.** An infinite or NaN `f64`, and a `BigFloat` with
/// no exponent, read past every `f64` — never [`Mag::ZERO`], which says the quantity is exact —
/// and what they enter stays there, but for a product with an exact zero, which is zero.
#[test]
fn a_reading_that_is_not_a_number_is_unbounded() {
    let p = 64;
    for b in [
        Mag::of(f64::INFINITY),
        Mag::of(f64::NEG_INFINITY),
        Mag::of(f64::NAN),
        Mag::scaled(f64::INFINITY, -2000),
        Mag::above(&BigFloat::from_f64(f64::INFINITY, p)),
        Mag::above(&BigFloat::from_f64(f64::NAN, p)),
        half_ulp(f64::NAN),
    ] {
        assert!(!b.is_zero(), "{b:?}");
        assert_eq!(b.upper_f64(), f64::INFINITY, "{b:?}");
        assert!(Mag::of(f64::MAX).lt(b));
        assert_eq!(Mag::of(1.0).plus(b).upper_f64(), f64::INFINITY);
        assert_eq!(b.times(Mag::pow2(-2000)).upper_f64(), f64::INFINITY);
        assert!(Mag::ZERO.times(b).is_zero());
        // It absorbs at any distance: a product or a quotient could carry it back into range.
        assert_eq!(b.plus(b).upper_f64(), f64::INFINITY);
        assert_eq!(b.times(Mag::pow2(-(1 << 40))).upper_f64(), f64::INFINITY);
        assert_eq!(
            b.over(MagLo::pow2(1 << 40)).map(Mag::upper_f64),
            Some(f64::INFINITY)
        );
        // A lower bound read from it is zero, so it clears nothing and covers nothing — read
        // from a sum too, which renormalizes past its exponent.
        assert!(MagLo::fraction_of(b, -180).is_zero(), "{b:?}");
        assert!(MagLo::fraction_of(b.plus(b), -180).is_zero(), "{b:?}");
        assert_eq!(MagLo::of(1.0).over(b), Some(MagLo::ZERO));
        assert_eq!(MagLo::pow2(0).minus(b), None);
        assert!(!MagLo::pow2(0).exceeds(b));
        assert!(!MagLo::pow2(1 << 39).covers(b));
    }
    assert!(Mag::above(&BigFloat::from_f64(0.0, p)).is_zero());
}
