//! What a proof by points may not get wrong, each on a number made for it: one that is zero
//! everywhere a shorter proof would look and is not zero. The plan is given, so that it is this
//! proof that answers and not one of the ways before it.

use super::plan::{classes, freeing};
use super::*;
use crate::{BigRat, Rat};
use num_rational::Ratio;
use std::collections::BTreeMap;

fn frac(n: i128, d: i128) -> NumDef {
    Rat::new(n, d).expect("a fraction").into()
}

fn int(v: impl Into<BigInt>) -> NumDef {
    NumDef::rat(BigRat(Ratio::from_integer(v.into())))
}

fn degrees(n: i128, d: i128) -> Angle {
    Angle::from_deg(Rat::new(n, d).expect("a fraction")).expect("an angle")
}

fn two_cos(n: i128, d: i128) -> NumDef {
    int(2).mul(
        &NumDef::cos_sin(degrees(n, d))
            .expect("an angle the door takes")
            .0,
    )
}

fn two_sin(n: i128, d: i128) -> NumDef {
    int(2).mul(
        &NumDef::cos_sin(degrees(n, d))
            .expect("an angle the door takes")
            .1,
    )
}

fn root(v: i128) -> NumDef {
    int(v).sqrt().expect("not negative")
}

fn over(x: &NumDef, y: &NumDef) -> NumDef {
    x.div(y).expect("not zero")
}

fn tiny(k: u32) -> NumDef {
    over(&int(1), &int(BigInt::from(10).pow(k)))
}

/// Every conjugate of a statement's angles.
fn every(e: &NumDef) -> Plan {
    freeing(&parts(e).expect("angles").0, [].into_iter()).expect("a short circle")
}

/// The plan that leaves every class of a statement's angles free.
fn all_free(e: &NumDef) -> Plan {
    let turns = parts(e).expect("angles").0;
    freeing(&turns, classes(&turns).iter()).expect("a short circle")
}

/// The sign as a plan's points tell it, and nothing else.
fn by_points(e: &NumDef, plan: &Plan) -> Option<Orient> {
    ask(e, plan, MOST, TOGETHER.0, |_| None)
}

/// The sign as every conjugate's points tell it.
pub(in crate::num) fn by_every_conjugate(e: &NumDef) -> Option<Orient> {
    by_points(e, &every(e))
}

fn written(e: &NumDef) -> Orient {
    exact_sign::<Int>(e).expect("nothing stops it")
}

/// The plan does not say of a number that is not zero that it is.
fn is_not_told(e: &NumDef, plan: &Plan) {
    assert_ne!(written(e), Orient::Zero, "{e:?}");
    assert_eq!(by_points(e, plan), None, "{e:?}");
}

/// The first primes a plan asks.
fn first_primes(plan: &Plan, many: usize) -> Vec<Field> {
    plan.circle.splits().take(many).map(|s| s.field).collect()
}

/// The number a field's number stands for.
fn plain(field: &Field, a: u64) -> i128 {
    (field.mul(a, 1) % field.prime()).into()
}

/// A lattice's vectors made short: each is taken off the others while that makes them shorter.
fn short<const N: usize>(mut of: Vec<[i128; N]>) -> Vec<[i128; N]> {
    let dot = |a: &[i128; N], b: &[i128; N]| (0..N).map(|i| a[i] * b[i]).sum::<i128>();
    loop {
        let mut moved = false;
        for i in 0..of.len() {
            for j in 0..of.len() {
                let (a, b) = (of[i], of[j]);
                let size = dot(&b, &b);
                let k = (2 * dot(&a, &b) + size).div_euclid(2 * size);
                let less = std::array::from_fn(|n| a[n] - k * b[n]);
                if i != j && dot(&less, &less) < dot(&a, &a) {
                    (of[i], moved) = (less, true);
                }
            }
        }
        if !moved {
            return of;
        }
    }
}

#[test]
fn as_many_primes_are_asked_as_the_number_is_large() {
    let angles = [two_cos(30, 1), two_cos(26_565_051_177, 1_000_000_000)];
    for (x, plan) in angles.iter().zip([every(&angles[0]), all_free(&angles[1])]) {
        // Zero modulo each of the first primes, and no more of them than its size asks for.
        for many in 1..=6 {
            let primes = first_primes(&plan, many);
            let e = (primes.iter()).fold(x.clone(), |e, f| e.mul(&int(f.prime())));
            is_not_told(&e, &plan);
        }
    }
    // So too where the number that holds the primes is past every `f64`.
    let past =
        (first_primes(&every(&angles[0]), 18).iter()).fold(BigInt::one(), |k, f| k * f.prime());
    assert!(past.to_f64().is_none_or(f64::is_infinite));
    is_not_told(&angles[0].mul(&int(past)), &every(&angles[0]));
}

#[test]
fn every_conjugate_is_asked() {
    // The circle of 30° has the places 1 and 5 in the near half. A number a + b·2cos 30° that is
    // zero at place 1 modulo the first prime, and small enough for one prime to be all that is
    // asked.
    let x = two_cos(30, 1);
    let plan = every(&x);
    assert_eq!(plan.circle.places().collect::<Vec<_>>(), [1, 5]);
    let split = plan.circle.splits().next().expect("a prime");
    let field = split.field;
    let at = field.add(split.step, field.inverse(split.step));
    let (p, at) = (field.prime().into(), plain(&field, at));
    for [a, b] in short(vec![[p, 0], [-at, 1]]) {
        assert!(a.abs() + 2 * b.abs() < 1 << 60, "one prime is enough");
        let e = int(a).add(&int(b).mul(&x));
        // Both places are in one pass, which sees that it is not zero and tells its sign.
        assert_eq!(by_points(&e, &plan), Some(written(&e)));
        // The same with a first pass that has the first place alone.
        let sheet = Sheet::new(&plan, split, [1; FREE]);
        let points: Vec<Point> = points(&plan, [1; FREE]).take(1).collect();
        let (sign, pass) = over_points(&plan, &sheet, &points, None, || exact_sign::<Image>(&e));
        assert_eq!(sign, Some(Orient::Zero), "a supposition");
        assert!(pass.tape.bits <= BITS);
    }
}

#[test]
fn a_free_turn_is_asked_at_one_more_value_than_its_powers_span() {
    // a + b·2cos θ + c·2sin θ has the powers −1, 0 and 1 of the turn of θ: three values. This one is zero at the
    // first two modulo the first prime, and one prime is enough for its size. Cosines alone would
    // not do: what is zero at z is then zero at 1/z.
    let (n, d) = (26_565_051_177, 1_000_000_000);
    let (c, s) = (two_cos(n, d), two_sin(n, d));
    let plan = all_free(&c.add(&s));
    assert_eq!((plan.free, plan.circle.n), (1, 4));
    let split = plan.circle.splits().next().expect("a prime");
    let sheet = Sheet::new(&plan, split, [3, 1]);
    let field = split.field;
    let p: i128 = field.prime().into();
    let of: Vec<[i128; 2]> = (sheet.free[0].iter())
        .map(|&(z, inverse)| {
            let places: Vec<Point> = vec![(1, [0; FREE])];
            let one = Sheet {
                split,
                free: [vec![(z, inverse)], vec![]],
            };
            let seen = |angle| {
                let (x, _) = over_points(&plan, &one, &places, None, || Image::two_cos(angle));
                let Image::Turned(x) = x else {
                    panic!("a turn")
                };
                plain(&field, x.at[0])
            };
            [seen(degrees(n, d)), seen(degrees(90 * d - n, d))]
        })
        .collect();
    let rest = |a: i128| a.rem_euclid(p);
    let apart = [0, 1].map(|k| rest(of[0][k] - of[1][k]));
    // (b, c) with b·apart₀ + c·apart₁ = 0, and the a that goes with it.
    let back = plain(&field, field.inverse(field.of(&apart[1].into())));
    let times = |a: i128, b: i128| -> i128 {
        plain(&field, field.mul(field.of(&a.into()), field.of(&b.into())))
    };
    let slope = rest(-times(apart[0], back));
    let with = |b: i128, c: i128| [rest(-times(b, of[0][0]) - times(c, of[0][1])), b, c];
    let basis = short(vec![[p, 0], [slope, 1]])
        .into_iter()
        .map(|[c, b]| with(b, c));
    let found = short(std::iter::once([p, 0, 0]).chain(basis).collect());
    let mut some = 0;
    for [a, b, k] in found {
        let zero = |of: &[i128; 2]| rest(a + times(b, of[0]) + times(k, of[1])) == 0;
        assert!(zero(&of[0]) && zero(&of[1]));
        if !zero(&of[2]) && a.abs() + 2 * b.abs() + 2 * k.abs() < 1 << 60 {
            is_not_told(&int(a).add(&int(b).mul(&c)).add(&int(k).mul(&s)), &plan);
            some += 1;
        }
    }
    assert!(some > 0, "a number to ask of");
}

/// A polynomial in two free turns over the integers.
type Poly = BTreeMap<[i32; FREE], BigInt>;

#[test]
fn a_size_bounds_every_conjugate_and_a_degree_every_power() {
    // Sums and products of cosines over two free angles and their multiples, each followed as what it is.
    let (a, b) = (26_565_051_177, 11_309_932_474);
    let d = 1_000_000_000;
    let leaves = [(a, 0, 1), (2 * a, 0, 2), (b, 1, 1), (3 * b, 1, 3)];
    let sum = leaves.iter().map(|x| two_cos(x.0, d));
    let plan = all_free(&sum.reduce(|a, b| a.add(&b)).expect("a sum"));
    assert_eq!((plan.free, plan.circle.n), (2, 1));
    let split = plan.circle.splits().next().expect("a prime");
    let sheet = Sheet::new(&plan, split, [1; FREE]);
    let largest = |p: &Poly| {
        let at = |x: f64, y: f64| {
            let each = |(k, c): (&[i32; FREE], &BigInt)| {
                let turn = std::f64::consts::TAU * (f64::from(k[0]) * x + f64::from(k[1]) * y);
                c.to_f64().expect("a number") * turn.cos()
            };
            p.iter().map(each).sum::<f64>().abs()
        };
        let steps = || (0..12).map(|i| f64::from(i) / 12.0);
        steps()
            .flat_map(|x| steps().map(move |y| (x, y)))
            .map(|(x, y)| at(x, y))
            .fold(0.0, f64::max)
    };
    let check = |x: &Image, p: &Poly| {
        let (size, most) = (x.size(), largest(p));
        assert!(
            size.bound.upper_f64() >= most * (1.0 - 1e-9),
            "{most}: {p:?}"
        );
        for (k, degree) in size.degrees.iter().enumerate() {
            let power = p.keys().map(|e| e[k].unsigned_abs()).max().unwrap_or(0);
            assert!(*degree >= power, "{degree} and {power}: {p:?}");
        }
    };
    let add = |p: &Poly, q: &Poly, sign: i32| {
        let mut out = p.clone();
        for (k, c) in q {
            *out.entry(*k).or_default() += c * sign;
        }
        out.retain(|_, c| !c.is_zero());
        out
    };
    let work = || {
        let mut have: Vec<(Image, Poly)> =
            vec![(Image::Whole(3.into()), Poly::from([([0; FREE], 3.into())]))];
        for &(n, generator, power) in &leaves {
            let mut there = [0; FREE];
            there[generator] = power;
            let p = [(there, 1.into()), (there.map(|k| -k), 1.into())];
            have.push((Image::two_cos(degrees(n, d)), p.into()));
        }
        // Each of a few hundred numbers is made of two before it, in an order no rule of theirs.
        let mut seed = 7usize;
        for i in 0..300 {
            let mut next = || {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040);
                (seed >> 33) % have.len()
            };
            let (j, k) = (next(), next());
            let ((x, p), (y, q)) = (have[j].clone(), have[k].clone());
            let (mut z, r) = (
                x.clone(),
                match i % 3 {
                    0 => add(&p, &q, 1),
                    1 => add(&p, &q, -1),
                    _ => {
                        let mut out = Poly::new();
                        for (a, c) in &p {
                            for (b, e) in &q {
                                *out.entry([a[0] + b[0], a[1] + b[1]]).or_default() += c * e;
                            }
                        }
                        out.retain(|_, c| !c.is_zero());
                        out
                    }
                },
            );
            match i % 3 {
                0 => z.gain(&y),
                1 => z.lose(&y),
                _ => z = x.times(&y),
            }
            check(&z, &r);
            check(&z.negated(), &r);
            check(&z.scaled(&BigInt::from(-5)), &add(&Poly::new(), &r, -5));
            if r.len() < 60 {
                have.push((z, r));
            }
        }
        have.len()
    };
    let places: Vec<Point> = vec![(1, [0; FREE])];
    let (made, _) = over_points(&plan, &sheet, &places, None, work);
    assert!(made > 50, "{made} numbers");
}

#[test]
fn the_largest_zero_says_how_many_primes() {
    // p·2cos 30° is zero modulo the first prime p. Supposed so, 2 − √5·p·2cos 30° is two, which is
    // positive, and what comes after is a small zero and a sign that is not this number's.
    let x = two_cos(30, 1);
    let plan = every(&x);
    let [p] = first_primes(&plan, 1)[..] else {
        panic!("a prime")
    };
    let large = root(5).mul(&int(p.prime())).mul(&x);
    let small = int(4).sub(&x.mul(&x)).sub(&int(1));
    let e = over(&int(1), &int(2).sub(&large)).mul(&int(1).add(&root(7).mul(&small)));
    assert_eq!(written(&e), Orient::Negative);
    is_not_told(&e, &plan);
}

/// A supposed zero may leave a shape no number has. Each of these is a number, and the proof says
/// nothing of it and does not break.
#[test]
fn the_zero_of_the_highest_degree_says_how_many_values() {
    // a + b·2cos θ, zero at the first value of the free turn and no number, is what a divisor holds:
    // the last zero has no free turn in it.
    let (x, c) = (two_cos(30, 1), two_cos(26_565_051_177, 1_000_000_000));
    let plan = all_free(&c.add(&x));
    let split = plan.circle.splits().next().expect("a prime");
    let (field, sheet) = (split.field, Sheet::new(&plan, split, [1; FREE]));
    let (z, back) = sheet.free[0][0];
    let (p, at) = (field.prime().into(), plain(&field, field.add(z, back)));
    let mut below = 0;
    for [a, b] in short(vec![[p, 0], [-at, 1]]) {
        for sign in [1, -1] {
            let middle = int(sign * a).add(&int(sign * b).mul(&c));
            let last = int(3).sub(&x.mul(&x));
            let e = over(&int(1), &int(2).sub(&root(5).mul(&middle)))
                .mul(&int(1).add(&root(7).mul(&last)));
            // Above zero where the supposition is right.
            if written(&e) == Orient::Negative {
                is_not_told(&e, &plan);
                below += 1;
            }
        }
    }
    assert!(below > 0);
}

#[test]
fn what_a_supposed_zero_makes_impossible_is_left_alone() {
    let x = two_cos(30, 1);
    let plan = every(&x);
    let [p] = first_primes(&plan, 1)[..] else {
        panic!("a prime")
    };
    let nothing = int(p.prime()).mul(&x);

    // A polynomial whose two leading coefficients are gone.
    let coeffs = [int(-1), int(1), nothing.clone(), nothing.clone()];
    let y = NumDef::root_of(&coeffs, 0).expect("a root");
    let at = coeffs.iter().rfold(int(0), |acc, c| acc.mul(&y).add(c));
    assert_eq!(by_points(&at, &plan), None);

    // A divisor that is zero in every coefficient.
    let gone = root(5).mul(&nothing).mul(&root(3));
    let e = over(&int(1), &gone).mul(&gone).sub(&int(1));
    assert_eq!(by_points(&e, &plan), None);
    assert_eq!(e.sign(), Orient::Zero);

    // A radicand that is negative without what is gone.
    let under = root(5).mul(&nothing).sub(&int(1));
    let length = under.sqrt().expect("a positive number");
    let e = length.mul(&length).sub(&under);
    assert_eq!(by_points(&e, &plan), None);
    assert_eq!(e.sign(), Orient::Zero);
}

#[test]
fn a_zero_that_is_no_identity_is_left_to_every_conjugate() {
    // 8cos⁴ − 8cos² + 1 is cos 4θ, zero at 22.5° and not whatever θ is.
    let x = two_cos(45, 2);
    let square = x.mul(&x);
    let e = square.mul(&square).sub(&int(4).mul(&square)).add(&int(2));
    assert_eq!(by_points(&e, &all_free(&e)), None);
    assert_eq!(by_points(&e, &every(&e)), Some(Orient::Zero));
    // Two classes, for 17 is past the multiples that are looked for: both are left free first.
    let (x, far) = (two_cos(12_347, 1000), two_cos(17 * 12_347, 1000));
    let (_, seventeen) = (1..17).fold((int(2), x.clone()), |(a, b), _| {
        let next = x.mul(&b).sub(&a);
        (b, next)
    });
    let e = seventeen.sub(&far);
    let plans = plans(&parts(&e).expect("angles").0);
    let told: Vec<_> = plans.iter().map(|p| (p.free, by_points(&e, p))).collect();
    assert_eq!(told, [(2, None), (0, Some(Orient::Zero))]);
    assert_eq!(sign(&e), Some(Orient::Zero));
}

#[test]
fn angles_that_go_together_are_free_together() {
    let (n, d) = (26_565_051_177, 1_000_000_000);
    let first = |e: &NumDef| {
        let plan = plans(&parts(e).expect("angles").0).remove(0);
        (plan.free, plan.circle.n, by_points(e, &plan))
    };
    // 2θ and 3θ, θ past a quarter turn, and half of θ where θ came first.
    let c = two_cos(n, d);
    let cube = c.mul(&c).mul(&c);
    for (e, circle) in [
        (c.mul(&c).sub(&int(2)).sub(&two_cos(2 * n, d)), 1),
        (cube.sub(&int(3).mul(&c)).sub(&two_cos(3 * n, d)), 1),
        (two_sin(n, d).mul(&c).sub(&two_sin(2 * n, d)), 4),
        (
            c.add(&int(2))
                .sub(&two_cos(n, 2 * d).mul(&two_cos(n, 2 * d))),
            1,
        ),
        (
            two_cos(n + 45 * d, d)
                .add(&two_cos(n - 45 * d, d))
                .sub(&root(2).mul(&c)),
            8,
        ),
    ] {
        assert_eq!(first(&e), (1, circle, Some(Orient::Zero)), "{e:?}");
    }
    // Two angles that do not: sin(θ − φ), which is no zero, is divided by.
    let m = 11_309_932_474;
    let (s, t, k) = (two_sin(n, d), two_sin(m, d), two_cos(m, d));
    let (apart, near) = (s.mul(&k).sub(&c.mul(&t)), [c.mul(&k), s.mul(&t)]);
    let [a, b] = near.each_ref().map(|x| over(x, &apart));
    let one = a.add(&b).sub(&over(&near[0].add(&near[1]), &apart));
    assert_eq!(first(&one), (2, 4, Some(Orient::Zero)));
}

#[test]
fn an_angle_too_fine_for_every_conjugate_is_answered() {
    let (n, d) = (26_565_051_177, 1_000_000_000);
    let (c, s) = (two_cos(n, d), two_sin(n, d));
    let one = c.mul(&c).add(&s.mul(&s)).sub(&int(4));
    let plans = plans(&parts(&one).expect("angles").0);
    assert!(
        plans.iter().all(|p| p.free > 0),
        "no plan for every conjugate"
    );
    assert_eq!(sign(&one), Some(Orient::Zero));
    for gap in [tiny(20), tiny(200)] {
        assert_eq!(one.add(&gap).sign(), Orient::Positive);
        assert_eq!(one.sub(&gap).sign(), Orient::Negative);
    }
}

/// Wherever a statement written out is stopped, it says nothing or the sign.
#[test]
fn a_statement_stopped_anywhere_says_nothing_wrong() {
    let (x, y) = (two_cos(123, 10), two_sin(37, 1));
    let length = x.mul(&x).add(&y.mul(&y)).add(&int(3));
    let r = length.sqrt().expect("a length");
    let part = over(&x.add(&int(3)), &r);
    let back = part
        .mul(&part)
        .mul(&length)
        .sub(&x.add(&int(3)).mul(&x.add(&int(3))));
    let third = NumDef::root_of(&[two_cos(30, 1).neg(), int(-3), int(0), int(1)], 2);
    let third = third.expect("three real roots").sub(&two_cos(10, 1));
    let ended = over(&int(1), &r.sub(&int(1))).sub(&over(&r.add(&int(1)), &length.sub(&int(1))));
    // A divisor that is one product, and zero where that is the product it stops at.
    let product = x.mul(&y);
    let single = over(&int(1), &product).mul(&product).sub(&int(1));
    let (mut stopped, mut told) = (0, 0);
    for zero in [back, third, ended, single] {
        for e in [zero.clone(), zero.add(&tiny(200)), zero.sub(&tiny(200))] {
            let want = written(&e);
            let mut most = 1;
            loop {
                match turn::within(most, || exact_sign::<Int>(&e)) {
                    None => stopped += 1,
                    Some(sign) => {
                        assert_eq!(sign, want, "{most} products: {e:?}");
                        told += 1;
                        break;
                    }
                }
                most += 1 + most / 20;
            }
        }
    }
    assert!(stopped > 300 && told == 12, "{stopped} and {told}");
}

/// Two angles over circles so fine that the circle of both is past two thirds of `i128`, each just
/// under half a turn: telling whether they go together does not overflow.
#[test]
fn angles_of_the_finest_circles_are_told_apart() {
    let under_half = |steps: i128| {
        let at = (steps - 1) / 2 - (steps + 1) % 2;
        let turn = Rat::new(at, steps).and_then(|t| t.checked_mul(Rat::from_int(360)));
        let angle = Angle::from_deg(turn.expect("a rational")).expect("in range");
        NumDef::cos_sin(angle).expect("over 2, 3 and 5 alone").0
    };
    let (a, b) = (1i128 << 37, 5i128.pow(27));
    let a = a * 3i128.pow(17);
    assert!(a < 1 << 64 && a.checked_mul(b).is_some_and(|l| l > i128::MAX / 3 * 2));
    let (a, b) = (under_half(a), under_half(b));
    let zero = (a.add(&b).mul(&a.sub(&b)).add(&b.mul(&b))).sub(&a.mul(&a));
    assert_eq!(sign(&zero), Some(Orient::Zero));
    assert_eq!(sign(&zero.add(&int(1))), Some(Orient::Positive));
}

/// The points each pass had since this was last asked.
fn passes() -> Vec<usize> {
    PASSES.take()
}

/// `a`, `b` and `a + b` are three angles to a plan, and two may be free: it is every conjugate that
/// would be asked. The statement is short written out, and that is tried before the conjugates.
#[test]
fn what_is_soon_written_out_is_not_looked_at_point_by_point() {
    let (a, b) = ((1_234_567, 100_000), (1_011_112, 100_000));
    let both = (a.0 + b.0, 100_000);
    let of = |x: (i128, i128)| (two_cos(x.0, x.1), two_sin(x.0, x.1));
    let ((ca, sa), (cb, sb), (c, _)) = (of(a), of(b), of(both));
    // 2cos(a + b), and a power of it with more products in it than are tried at first.
    let apart = (ca.mul(&cb).sub(&sa.mul(&sb))).mul(&frac(1, 2));
    let power = |x: &NumDef| (0..19).fold(x.clone(), |y, _| y.mul(&x.add(&int(1))));
    let zero = power(&apart).sub(&power(&c));
    assert_eq!(turn::within(SHORT, || exact_sign::<Int>(&zero)), None);
    passes();
    assert_eq!(sign(&zero), Some(Orient::Zero));
    // The first pass of each plan, and no other.
    let looked = passes();
    assert!(looked.len() <= 2, "{} passes", looked.len());
}

/// A statement of many nodes has few points a pass: each node holds a word for each.
#[test]
fn a_long_statement_has_few_points_together() {
    let (a, b) = (two_cos(1234, 100), two_cos(4711, 100));
    // Σ (a + k)(b + k), halved down, and the same multiplied out.
    fn sum(of: &dyn Fn(i128) -> NumDef, from: i128, to: i128) -> NumDef {
        if to - from == 1 {
            return of(from);
        }
        let middle = (from + to) / 2;
        sum(of, from, middle).add(&sum(of, middle, to))
    }
    let long = |n: i128| {
        let apart = sum(&|k| a.add(&int(k)).mul(&b.add(&int(k))), 0, n);
        let (ones, squares) = (n * (n - 1) / 2, (n - 1) * n * (2 * n - 1) / 6);
        let whole = (int(n).mul(&a).mul(&b)).add(&int(ones).mul(&a.add(&b)));
        apart.sub(&whole.add(&int(squares)))
    };
    for (n, most) in [(8, TOGETHER.0), (8192, TOGETHER.1)] {
        let (zero, _) = (long(n), passes());
        assert_eq!(sign(&zero), Some(Orient::Zero));
        let looked = passes();
        assert!(looked.iter().all(|x| *x <= most), "{n}: {looked:?}");
        assert!(looked.iter().any(|x| *x > TOGETHER.1) == (n == 8), "{n}");
    }
}
