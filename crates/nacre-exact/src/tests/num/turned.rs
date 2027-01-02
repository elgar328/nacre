//! Statements that hold the cosine of an angle: the leaf, the door, and the ways a sign is
//! answered.

use super::compile::{Compiler, WAYS, exact_sign};
use super::realize::near_sign;
use super::*;
use crate::turn::Int;
use core::cmp::Ordering;
use num_bigint::BigInt;
use proptest::prelude::*;

fn int(v: i128) -> NumDef {
    NumDef::from(Rat::from_int(v))
}

fn frac(n: i128, d: i128) -> NumDef {
    NumDef::from(Rat::new(n, d).expect("a fraction"))
}

fn degrees(n: i128, d: i128) -> Angle {
    Angle::from_deg(Rat::new(n, d).expect("a fraction")).expect("an angle")
}

fn cos(n: i128, d: i128) -> NumDef {
    NumDef::cos_sin(degrees(n, d))
        .expect("an angle the door takes")
        .0
}

fn sin(n: i128, d: i128) -> NumDef {
    NumDef::cos_sin(degrees(n, d))
        .expect("an angle the door takes")
        .1
}

fn root(x: &NumDef) -> NumDef {
    x.sqrt().expect("not negative")
}

fn over(x: &NumDef, y: &NumDef) -> NumDef {
    x.div(y).expect("not zero")
}

/// `10^-k`.
fn tiny(k: u32) -> NumDef {
    NumDef::rat(BigRat(num_rational::Ratio::new(
        1.into(),
        BigInt::from(10).pow(k),
    )))
}

/// `2cos(α/3)`, the greatest root of `y³ − 3y − 2cos α` for `α` in `(0°, 180°)`.
fn third(two_cos: &NumDef) -> NumDef {
    NumDef::root_of(&[two_cos.neg(), int(-3), int(0), int(1)], 2).expect("three real roots")
}

fn answered_by(ask: impl FnOnce()) -> [usize; 4] {
    ANSWERED.set([0; 4]);
    ask();
    ANSWERED.get()
}

#[test]
fn a_cosine_and_its_radicals_are_one_value() {
    let two = |x: NumDef| int(2).mul(&x);
    let pairs = [
        (two(cos(30, 1)), root(&int(3))),
        (two(cos(45, 1)), root(&int(2))),
        (two(cos(36, 1)), over(&int(1).add(&root(&int(5))), &int(2))),
        (two(cos(15, 1)), root(&int(2).add(&root(&int(3))))),
        (two(sin(200, 1)), two(cos(70, 1)).neg()),
        // Under a radical, and as the coefficient of a polynomial.
        (root(&int(2).add(&two(cos(40, 1)))), two(cos(20, 1))),
        (third(&two(cos(30, 1))), two(cos(10, 1))),
        (third(&two(cos(1234, 100))), two(cos(1234, 300))),
    ];
    for (a, b) in pairs {
        assert_eq!(a.cmp_value(&b), Ordering::Equal, "{a:?} and {b:?}");
        for gap in [tiny(30), tiny(200)] {
            assert_eq!(a.add(&gap).cmp_value(&b), Ordering::Greater, "{a:?}");
            assert_eq!(a.sub(&gap).cmp_value(&b), Ordering::Less, "{a:?}");
        }
    }
}

#[test]
fn an_angle_has_one_statement_of_its_cosine() {
    let c = cos(30, 1);
    for same in [cos(330, 1), cos(-390, 1), sin(120, 1), sin(60, 1)] {
        assert!(same.same_statement(&c));
        assert_eq!(same.0.digest, c.0.digest);
    }
    for (other, at) in [
        (cos(31, 1), "31°"),
        (cos(150, 1), "150°"),
        (cos(3, 1), "3°"),
    ] {
        assert!(!other.same_statement(&c), "{at}");
        assert_ne!(other.0.digest, c.0.digest, "{at}");
    }
    // The rational cosines are the rationals.
    for (deg, n, d) in [
        (0, 1, 1),
        (60, 1, 2),
        (90, 0, 1),
        (120, -1, 2),
        (180, -1, 1),
    ] {
        let want = Rat::new(n, d);
        assert_eq!(cos(deg, 1).as_rat().and_then(|r| r.narrow()), want);
        assert_eq!(cos(-deg, 1).as_rat().and_then(|r| r.narrow()), want);
        assert_eq!(sin(deg + 90, 1).as_rat().and_then(|r| r.narrow()), want);
    }
    assert_eq!(
        sin(210, 1).as_rat().and_then(|r| r.narrow()),
        Rat::new(-1, 2)
    );
    // One that is written out in too many terms is not taken, and says so.
    assert!(NumDef::cos_sin(degrees(1, 1009)).is_none());
}

#[test]
fn proportional_denominators_are_one_factor() {
    // u = 2 − 2cos 45° and 2u, as 1/u + 1/2u.
    let u = int(2).sub(&int(2).mul(&cos(45, 1)));
    let sum = over(&int(1), &u).add(&over(&int(1), &int(2).mul(&u)));
    assert_eq!(sum.cmp_value(&over(&frac(3, 2), &u)), Ordering::Equal);
    let mut c = Compiler::<Int>::default();
    let d = c.frac(&sum).1;
    // 2cos 45° is stated over 2, so u is (4 − 2·2cos 45°)/2 and 2u twice that.
    assert_eq!((d.whole, d.of.as_slice()), (4.into(), &[(0, 1)][..]));
    // One denominator's terms begin the other's: 1/a + 1/b = (a + b)/ab.
    let (a, b) = (cos(4, 1), cos(4, 1).add(&cos(3, 2)));
    let sum = over(&int(1), &a).add(&over(&int(1), &b));
    assert_eq!(
        sum.cmp_value(&over(&a.add(&b), &a.mul(&b))),
        Ordering::Equal
    );
    let mut c = Compiler::<Int>::default();
    assert_eq!(c.frac(&sum).1.of, [(0, 1), (1, 1)]);
    // A denominator whose first integer is negative, and one whose last coefficient is; the sums
    // are positive.
    let u = int(4).mul(&cos(30, 1)).sub(&int(1));
    let sum = over(&int(1), &u).add(&over(&int(1), &int(2).mul(&u)));
    assert_eq!(exact_sign::<Int>(&sum), Some(Orient::Positive));
    assert_eq!(sum.cmp_value(&over(&frac(3, 2), &u)), Ordering::Equal);
    let v = int(2).sub(&root(&int(2)));
    let twice = int(4).sub(&int(2).mul(&root(&int(2))));
    let sum = over(&int(1), &v).add(&over(&int(1), &twice));
    assert_eq!(sum.sign(), Orient::Positive);
    assert_eq!(sum.cmp_value(&over(&frac(3, 2), &v)), Ordering::Equal);
}

/// **A zero of an arrangement is small to write out.** A point a turned plane and two cylinders
/// share is on both cylinders, one of them turned: the statement that says so divides by a length
/// and by a leading coefficient many times over, and what it is written out in is the size of what
/// is divided by, not of that to the power of the sums.
#[test]
fn a_zero_of_an_arrangement_is_small_to_write_out() {
    use crate::cylinder_pair::{PairMeet, plane_cylinder_pair};
    use crate::scalar::turned::{Turn, about, cylinder, stated};
    let ri = Rat::from_int;
    let turn = Turn::new(
        vec![about(1, &(cos(123, 10), sin(123, 10)))],
        [int(1), int(-2), int(3)],
    );
    let of = |o: [i128; 3], m, e, r2| stated(&cylinder(o.map(ri), m, e, r2).expect("a cylinder"));
    let still = of([0, 0, 0], [1, 2, 5], [1, 0, 0], 25);
    let turned = turn.cylinder(&of([1, 0, 1], [3, -1, 1], [0, 1, 0], 16));
    let plane = turn.plane(&[int(2), int(1), int(-3), int(1)]);
    let PairMeet::Points(points) = plane_cylinder_pair(&plane, &still, &turned) else {
        panic!("points");
    };
    assert!(!points.is_empty());
    let dot = |a: &[NumDef; 3], b: &[NumDef; 3]| {
        let [x, y, z] = [0, 1, 2].map(|k| a[k].mul(&b[k]));
        x.add(&y).add(&z)
    };
    for p in &points {
        let (o, m) = (turned.origin(), turned.dir());
        let w = [0, 1, 2].map(|k| p[k].sub(&o[k]));
        let (mm, wm) = (dot(&m, &m), dot(&w, &m));
        let e = dot(&w, &w).sub(turned.r2()).mul(&mm).sub(&wm.mul(&wm));
        let mut c = Compiler::<Int>::default();
        let n = c.frac(&e).0;
        assert_eq!(c.tower.sign(&n), Orient::Zero);
        let bits = |x: &Int| x.terms() as u64 * x.bits();
        let most = (c.memo.values()).map(|(n, _)| n.iter().map(bits).sum::<u64>());
        let most = most.max().expect("a numerator");
        // 149,629 here; where a sum multiplies the two denominators it is 3,524,312.
        assert!(most < 500_000, "{most} bits");
    }
}

/// Statements that are zero whatever the angles are, over cosines, radicals and roots.
fn zeros(a: Angle, b: Angle, k: &NumDef) -> Vec<NumDef> {
    let of = |x: Angle| NumDef::cos_sin(x).expect("a decimal angle");
    let two = int(2);
    let ((ca, sa), (cb, _)) = (of(a), of(b));
    let (sum, apart) = (
        a.checked_add(b.deg()).expect("in range"),
        a.checked_add(Rat::from_int(0).checked_sub(b.deg()).expect("in range")),
    );
    let apart = apart.expect("in range");
    let product = two.mul(&ca).mul(&cb).sub(&of(sum).0).sub(&of(apart).0);
    let square = ca.mul(&ca).add(&sa.mul(&sa)).sub(&int(1));
    // √(2 + 2cos 2b)·k = 2k·|cos b|, two generators where `k` is a radical.
    let double = of(b.checked_add(b.deg()).expect("in range")).0;
    let bent = root(&two.add(&two.mul(&double)));
    let size = if cb.sign() == Orient::Negative {
        cb.neg()
    } else {
        cb
    };
    let radical = bent.mul(k).sub(&two.mul(&size).mul(k));
    // 2cos(a/6) is a root of a polynomial over cos(a/2), and ∛2 one over the rationals.
    let part = |n, d| {
        let deg = a.deg().checked_mul(Rat::new(n, d).expect("a fraction"));
        two.mul(&of(Angle::from_deg(deg.expect("in range")).expect("an angle")).0)
    };
    let cubic = third(&part(1, 2)).sub(&part(1, 6));
    // cos(a/6) itself is one of 4x³ − 3x − cos(a/2), whose leading coefficient is not one.
    let half = |n, d| part(n, d).mul(&frac(1, 2));
    let coeffs = [half(1, 2).neg(), int(-3), int(0), int(4)];
    let led = NumDef::root_of(&coeffs, 2).expect("three real roots");
    let led = led.sub(&half(1, 6));
    let cube = NumDef::root_of(&[int(-2), int(0), int(0), int(1)], 0).expect("a root");
    let both = cube.add(&ca);
    let mixed = both.mul(&both).sub(&cube.mul(&cube)).sub(&ca.mul(&ca));
    let mixed = mixed.sub(&two.mul(&ca).mul(&cube));
    vec![product, square, radical, cubic, led, mixed]
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 30,
        failure_persistence: Some(Box::new(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions"),
        )),
        ..ProptestConfig::default()
    })]

    /// A statement that is zero but for a known gap has the gap's sign, at every size of the gap.
    #[test]
    fn a_sign_next_to_zero_is_the_gaps(a in 1i128..3600, b in 1i128..3600, k in 2i128..30) {
        let (a, b) = (degrees(a, 10), degrees(b, 10));
        for zero in zeros(a, b, &root(&int(k))) {
            prop_assert_eq!(zero.sign(), Orient::Zero, "{:?}", zero);
            for at in [0, 40, 80, 130, 200] {
                prop_assert_eq!(zero.add(&tiny(at)).sign(), Orient::Positive, "{:?}", zero);
                prop_assert_eq!(zero.sub(&tiny(at)).sign(), Orient::Negative, "{:?}", zero);
            }
        }
    }
}

#[test]
fn every_way_to_a_sign_answers_some() {
    // Over a radical and over a root, at the gaps each way is the first to see.
    let two = |x: NumDef| int(2).mul(&x);
    let radical = root(&int(2).add(&two(cos(40, 1)))).sub(&two(cos(20, 1)));
    let cubic = third(&two(cos(30, 1))).sub(&two(cos(10, 1)));
    for zero in [radical, cubic] {
        let ways = |gap: &NumDef| {
            answered_by(|| {
                assert_eq!(zero.add(gap).sign(), Orient::Positive);
                assert_eq!(zero.sub(gap).sign(), Orient::Negative);
            })
        };
        assert_eq!(ways(&tiny(40)), [2, 0, 0, 0]);
        for (gap, first) in [(80, 2), (130, 2), (200, 3)] {
            let by = ways(&tiny(gap));
            assert!(by[0] == 0 && by[first] >= 2, "10⁻{gap}: {by:?}");
            assert_eq!(by[3] > 0, first == 3, "10⁻{gap}: {by:?}");
        }
    }
    // A divisor is not small: the first of an element's precisions tells its sign.
    let divisor = root(&int(2).add(&two(cos(40, 1)))).sub(&int(3));
    let zero = over(&two(cos(20, 1)), &divisor).sub(&over(&two(cos(20, 1)), &divisor));
    let by = answered_by(|| {
        assert_eq!(
            over(&zero.add(&tiny(200)), &divisor).sign(),
            Orient::Negative
        )
    });
    assert!(by[0] == 0 && by[1] > 0, "{by:?}");
}

/// A number with no turn is asked of its interval first too, and an element of it of its own where a
/// polynomial's root is under it: as the top generator or below the top.
#[test]
fn a_sign_with_no_turn_is_told_by_an_interval_first() {
    let cube = |c: i128| NumDef::root_of(&[int(-c), int(0), int(0), int(1)], 0).expect("a root");
    let by = answered_by(|| {
        assert_eq!(cube(2).sub(&frac(5, 4)).sign(), Orient::Positive);
        assert_eq!(
            cube(2).add(&cube(3)).sub(&frac(5, 2)).sign(),
            Orient::Positive
        );
        assert_eq!(root(&int(8)).sub(&int(3)).sign(), Orient::Negative);
    });
    assert_eq!(by, [3, 0, 0, 0]);
    // A number less its first eighty decimals, over `∛2` alone and over a radical of it: the element
    // is asked once and none it is made of, and the radicand once.
    let under = root(&int(1).add(&cube(2)));
    for (x, signs_below, digits) in [
        (
            cube(2),
            0,
            "1.2599210498948731647672106072782283505702514647015079800819751121552996765139594",
        ),
        (
            cube(2).add(&cube(2).mul(&under)),
            1,
            "3.1539646217189744370057262682168351734625402541023418684405163646105259706947320",
        ),
    ] {
        let (whole, decimals) = digits.split_once('.').expect("decimals");
        let cut: BigInt = format!("{whole}{decimals}").parse().expect("an integer");
        let scale = BigInt::from(10).pow(decimals.len() as u32);
        let cut = NumDef::rat(BigRat(num_rational::Ratio::new(cut, scale)));
        let by = answered_by(|| assert_eq!(x.sub(&cut).sign(), Orient::Positive));
        assert_eq!(by, [0, signs_below, 1, 0]);
    }
    // The square of `∛4` is `2∛2`.
    let two = cube(4).mul(&cube(4)).sub(&int(2).mul(&cube(2)));
    for zero in [
        two.clone(),
        root(&cube(4).mul(&cube(4))).sub(&root(&int(2).mul(&cube(2)))),
    ] {
        for gap in [70, 130] {
            let by = answered_by(|| assert_eq!(zero.add(&tiny(gap)).sign(), Orient::Positive));
            assert!(by[0] == 0 && by[2] > 0 && by[3] == 0, "{gap}: {by:?}");
        }
        let by = answered_by(|| assert_eq!(zero.sign(), Orient::Zero));
        assert!(by[0] == 0 && by[3] > 0, "{by:?}");
    }
}

/// Each way a sign is asked is the first to tell some, and every way that tells one tells the same.
#[test]
fn every_way_a_sign_is_asked_is_for_something() {
    let two = |x: NumDef| int(2).mul(&x);
    let (x, y) = (two(cos(1234, 100)), two(sin(371, 10)));
    // A fourth power two ways, over three angles.
    let sum = x.add(&y).add(&two(cos(1, 7)));
    let square = sum.mul(&sum);
    let long = square.mul(&square).sub(&square.mul(&sum).mul(&sum));
    let cubic = third(&x).sub(&two(cos(1234, 300)));
    for (e, first) in [
        (x.sub(&y), 0),
        (x.mul(&x).sub(&int(2)).sub(&two(cos(2468, 100))), 1),
        (long.clone(), 2),
        (cubic.add(&long).add(&tiny(200)), 3),
    ] {
        let told = WAYS.map(|way| way(&e));
        assert_eq!(
            told.iter().position(Option::is_some),
            Some(first),
            "{told:?}"
        );
        assert!(told.iter().flatten().all(|s| *s == e.sign()), "{told:?}");
    }
}

#[test]
fn the_two_integers_answer_alike() {
    // Statements with no turn, asked over both.
    let (s2, s3) = (root(&int(2)), root(&int(3)));
    let cube = NumDef::root_of(&[int(-2), int(0), int(0), int(1)], 0).expect("a root");
    let quartic = NumDef::root_of(&[int(1), int(-4), int(0), int(-3), int(1)], 1).expect("a root");
    let both = [&s2, &s3, &cube, &quartic];
    for x in both {
        for y in both {
            for k in [-3, 1, 4] {
                let e = over(&x.mul(y).add(&int(k)), &y.add(&int(5))).sub(&x.mul(x));
                for e in [e.clone(), e.sub(&e.mul(&int(1)))] {
                    let whole = exact_sign::<BigInt>(&e);
                    assert_eq!(whole, exact_sign::<Int>(&e), "{e:?}");
                    assert_eq!(whole, Some(e.sign()), "{e:?}");
                }
            }
        }
    }
}

#[test]
fn the_roots_of_one_polynomial_are_told_apart() {
    // y³ − 3y − 2cos α has the roots 2cos((α + 360°k)/3); all three are asked in one thread.
    let two_cos = |n, d| int(2).mul(&cos(n, d));
    let coeffs = [two_cos(50, 1).neg(), int(-3), int(0), int(1)];
    let want = [two_cos(410, 3), two_cos(770, 3), two_cos(50, 3)];
    for (i, w) in want.iter().enumerate() {
        let y = NumDef::root_of(&coeffs, i).expect("three real roots");
        assert_eq!(y.cmp_value(w), Ordering::Equal, "root {i}");
        assert_eq!(y.nearest_f64(), w.nearest_f64(), "root {i}");
    }
}

#[test]
fn a_value_under_the_least_exponent_tells_no_sign() {
    // p·w = 1 with p = 2^-(1.5·2^30) and w = 1/p: p·p leaves the interval machine's range.
    let two_90 = NumDef::from(Rat::from_int(1 << 90));
    let mut p = over(&cos(30, 1), &two_90);
    let mut w = over(&two_90, &cos(30, 1));
    for _ in 0..24 {
        (p, w) = (p.mul(&p), w.mul(&w));
    }
    let one = p.mul(&p).mul(&w).mul(&w);
    assert_ne!(
        near_sign(&one.mul(&int(2)).sub(&int(1))),
        Some(Orient::Negative)
    );
}
