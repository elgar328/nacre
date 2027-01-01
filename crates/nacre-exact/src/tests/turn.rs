use super::*;
use crate::Rat;

/// The parts the tests draw from are over the divisors of this number.
const WHOLE_TURN: u64 = 8 * 27 * 25 * 49 * 31;

/// A fixed sequence of numbers (SplitMix64).
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    /// `Σ c·e(t)` of a few terms over the divisors of `whole`, as written.
    fn sum(&mut self, whole: u64) -> Vec<(Part, BigInt)> {
        (0..=self.below(4))
            .map(|_| {
                let t = part(self.below(whole), whole);
                (t, BigInt::from(self.below(19) as i64 - 9))
            })
            .collect()
    }
}

fn part(n: u64, d: u64) -> Part {
    Part::new(n.into(), d.into())
}

fn int(v: i64) -> Int {
    BigInt::from(v).into()
}

fn plus(a: &Int, b: &Int) -> Int {
    let mut out = a.clone();
    out.add_assign(b);
    out
}

fn minus(a: &Int, b: &Int) -> Int {
    let mut out = a.clone();
    out.sub_assign(b);
    out
}

fn degrees(n: i128, d: i128) -> Angle {
    Angle::from_deg(Rat::new(n, d).expect("a fraction")).expect("an angle")
}

fn cos_sin(n: i128, d: i128) -> (Int, Int) {
    let angle = degrees(n, d);
    // sin θ = cos(θ − 90°).
    let back = angle.checked_add(Rat::from_int(-90)).expect("an angle");
    [angle, back]
        .map(|a| Int::two_cos(a).expect("an angle the door takes"))
        .into()
}

/// Twice the cosine of `360·t` degrees, for any `t`.
fn two_cos(t: Part) -> Int {
    let back = t.undone();
    spread([(t, BigInt::one()), (back, BigInt::one())])
}

/// `F_k·2cos 36° − F_{k+1}`, which is `−(−1/φ)ᵏ`.
fn golden(k: u32) -> Int {
    let (mut f, mut next) = (BigInt::zero(), BigInt::one());
    for _ in 0..k {
        let sum = &f + &next;
        (f, next) = (next, sum);
    }
    minus(&cos_sin(36, 1).0.scaled(&f), &next.into())
}

/// The integers modulo a prime that holds a primitive root of unity of order [`WHOLE_TURN`].
struct Field {
    p: u64,
    root: u64,
}

impl Field {
    fn new() -> Field {
        let prime = |n: u64| {
            (2..)
                .take_while(|d| d * d <= n)
                .all(|d| !n.is_multiple_of(d))
        };
        let p = (1..)
            .map(|k| k * WHOLE_TURN + 1)
            .find(|&p| prime(p))
            .expect("Dirichlet");
        let mut f = Field { p, root: 1 };
        f.root = (2..p)
            .map(|h| f.pow(h, (p - 1) / WHOLE_TURN))
            .find(|&w| {
                [2, 3, 5, 7, 31]
                    .iter()
                    .all(|q| f.pow(w, WHOLE_TURN / q) != 1)
            })
            .expect("a primitive root of unity");
        f
    }

    fn mul(&self, a: u64, b: u64) -> u64 {
        (u128::from(a) * u128::from(b) % u128::from(self.p)) as u64
    }

    fn pow(&self, mut b: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e > 0 {
            if e % 2 == 1 {
                out = self.mul(out, b);
            }
            (b, e) = (self.mul(b, b), e / 2);
        }
        out
    }

    /// The image of `Σ c·e(t)`.
    fn image<'a>(&self, sum: impl IntoIterator<Item = (&'a Part, &'a BigInt)>) -> u64 {
        sum.into_iter().fold(0, |acc, (t, c)| {
            let Part::Fit(n, d) = t else {
                unreachable!("the parts are narrow")
            };
            let e = (n * (u128::from(WHOLE_TURN) / d)) as u64;
            let c = c.mod_floor(&self.p.into()).to_u64().expect("below p");
            (acc + self.mul(c, self.pow(self.root, e))) % self.p
        })
    }

    fn of(&self, x: &Int) -> u64 {
        self.image(&x.clone().into_terms())
    }
}

#[test]
fn sums_and_products_keep_their_value() {
    let f = Field::new();
    let mut draw = Draw(1);
    for _ in 0..1500 {
        let (a, b) = (draw.sum(WHOLE_TURN), draw.sum(WHOLE_TURN));
        let written = |s: &[(Part, BigInt)]| f.image(s.iter().map(|(t, c)| (t, c)));
        let (x, y) = (written(&a), written(&b));
        let (a, b) = (spread(a), spread(b));
        assert_eq!(f.of(&a), x, "{a:?}");
        assert_eq!(f.of(&plus(&a, &b)), (x + y) % f.p);
        assert_eq!(f.of(&minus(&a, &b)), (x + f.p - y) % f.p);
        assert_eq!(f.of(&a.mul(&b)), f.mul(x, y), "{a:?} × {b:?}");
        assert_eq!(f.of(&a.neg()), (f.p - x) % f.p);
    }
}

#[test]
fn one_value_has_one_spelling() {
    let mut draw = Draw(2);
    // The `p` parts of a turn a `p`th apart add up to nothing, from any start and times anything.
    for d in [2u64, 3, 5, 7, 31, 4, 8, 9, 25, 27, 49] {
        let p = PRIMES
            .iter()
            .map(|&p| u64::from(p))
            .find(|p| d.is_multiple_of(*p));
        let p = p.expect("a prime of the list");
        // Over a power of `p` that no machine word holds, too.
        let far = Part::new(7u8.into(), BigUint::from(p).pow(90));
        let near = [part(0, 1), part(1, d), part(d - 1, d), part(5, 8 * 27 * 25)];
        for start in near.into_iter().chain([far]) {
            let round = || (0..p).map(|i| (start.plus(&part(i, p)), BigInt::one()));
            assert_eq!(spread(round()), int(0), "p = {p} from {start:?}");
            for _ in 0..20 {
                let by = spread(draw.sum(WHOLE_TURN));
                let gone = (round()).fold(int(0), |acc, one| plus(&acc, &spread([one]).mul(&by)));
                assert_eq!(gone, int(0), "p = {p} from {start:?} times {by:?}");
            }
        }
    }
    // The order of a sum is not in the number.
    for _ in 0..300 {
        let mut s = draw.sum(WHOLE_TURN);
        let there = spread(s.clone());
        s.reverse();
        let back = (s.into_iter()).fold(int(0), |acc, term| plus(&acc, &spread([term])));
        assert_eq!(there, back);
    }
    // 2cos(k+1)θ = 2cos θ · 2cos kθ − 2cos(k−1)θ.
    for (n, d) in [(1, 1), (123, 10), (360, 7), (360, 31), (45, 4)] {
        let step = cos_sin(n, d).0;
        let (mut before, mut now) = (int(2), step.clone());
        for k in 2..40 {
            (before, now) = (now.clone(), minus(&step.mul(&now), &before));
            assert_eq!(now, cos_sin(n * k, d).0, "2cos of {k} times {n}/{d}°");
        }
    }
}

#[test]
fn a_rational_value_is_an_integer() {
    for (deg, two_cos, two_sin) in [(0, 2, 0), (90, 0, 2), (180, -2, 0), (270, 0, -2)] {
        assert_eq!(cos_sin(deg, 1), (int(two_cos), int(two_sin)), "{deg}°");
    }
    assert_eq!(cos_sin(60, 1).0, int(1));
    assert_eq!(cos_sin(30, 1).1, int(1));
    assert_eq!(cos_sin(210, 1).1, int(-1));
    for (n, d) in [(30, 1), (123, 10), (371_234, 10_000), (360, 7), (1, 3)] {
        let (c, s) = cos_sin(n, d);
        assert_eq!(plus(&c.mul(&c), &s.mul(&s)), int(4), "{n}/{d}°");
        // Turned by the angle and back: (x + iy)(c + is)(c − is) = 4(x + iy).
        let turn = |x: &Int, y: &Int, s: &Int| {
            let (cx, sy) = (c.mul(x), s.mul(y));
            let (sx, cy) = (s.mul(x), c.mul(y));
            (minus(&cx, &sy), plus(&sx, &cy))
        };
        let (x, y) = turn(&int(7), &int(-3), &s);
        assert_eq!(turn(&x, &y, &s.neg()), (int(28), int(-12)), "{n}/{d}°");
    }
    // 4·sin 90° out of 30° and 60°: the sign of the sine is in it.
    let ((c30, s30), (c60, s60)) = (cos_sin(30, 1), cos_sin(60, 1));
    assert_eq!(plus(&c30.mul(&s60), &s30.mul(&c60)), int(4));
}

#[test]
fn the_door_gives_the_angles_cosine_and_sine() {
    let angles = [(1, 1), (100, 1), (200, 1), (300, 1), (123, 10), (360, 31)];
    for (n, d) in angles.into_iter().chain([(-1, 7), (1_234_567, 10_000)]) {
        let (c, s) = cos_sin(n, d);
        let (hc, hs) = degrees(n, d).cos_sin_hp(256);
        for (ours, theirs) in [(c, hc), (s, hs)] {
            let gap = ours.hp(256).sub(&theirs, 256).sub(&theirs, 256);
            assert_eq!(gap.sign(), None, "{n}/{d}°");
            assert!(gap.error.lt(Mag::pow2(-240)));
        }
    }
}

#[test]
fn a_value_next_to_zero_has_its_sign() {
    // At 400 the terms cancel to 10⁻⁸⁴; at 1,700 the coefficients are past the range of `f64`.
    for k in [400, 401, 1700, 1701] {
        let want = if k % 2 == 0 {
            Orient::Negative
        } else {
            Orient::Positive
        };
        let x = golden(k);
        assert_eq!(x.sign(), want, "k = {k}");
        assert_eq!(x.neg().sign(), -want, "k = {k}");
    }
}

#[test]
fn the_sign_is_a_deep_realizations() {
    let mut draw = Draw(3);
    let mut deep = 0;
    for round in 0..800 {
        let whole = [360, 3600, 7 * 360, 31 * 12, 25 * 49][round % 5];
        let mut x = int(0);
        for _ in 0..=draw.below(4) {
            let c = BigInt::from(draw.below(19) as i64 - 9);
            x.add_assign(&two_cos(part(draw.below(whole), whole)).scaled(&c));
        }
        if round % 2 == 0 {
            // A factor that is nearly zero, so the product cancels too.
            x = x.mul(&golden(20 + draw.below(181) as u32));
        }
        // The narrowest value here is about 2⁻¹⁴⁰ of coefficients of 140 bits.
        let sign = match x.hp(800).sign() {
            Some(true) => Orient::Positive,
            Some(false) => Orient::Negative,
            None => Orient::Zero,
        };
        assert_eq!(x.sign(), sign, "{x:?}");
        assert_eq!(x.is_zero(), sign == Orient::Zero, "{x:?}");
        let first = x.hp(x.bits() as usize + 64).sign();
        deep += usize::from(!x.is_zero() && first.is_none());
    }
    assert!(deep > 40, "the first precision decided all but {deep}");
}

#[test]
fn the_door_refuses_only_what_would_spread_too_far() {
    let door = |n, d| Int::two_cos(degrees(n, d));
    for (n, d) in [(1, 1009), (1, 101), (360, 37), (360, 77)] {
        assert!(door(n, d).is_none(), "{n}/{d}°");
    }
    let decimal = degrees(12_345_678_901_234_567, 1_000_000_000_000_000);
    let c = Int::two_cos(decimal).expect("a decimal angle");
    assert!(c.terms() <= 16);
    for n in [7, 11, 13, 17, 19, 23, 29, 31, 49, 60, 62, 93, 155] {
        assert!(door(360, n).is_some(), "360/{n}°");
    }
    assert!(door(1, 1 << 100).is_some());
}

#[test]
fn a_part_of_a_turn_may_be_past_any_width() {
    let (a, b) = (
        cos_sin(1, 1 << 60).0,
        cos_sin(1, 5i128.pow(25)).0, // over 2⁶³·3²·5²⁶, past what an `Angle` holds
    );
    let x = a.mul(&b);
    assert_eq!(x.sign(), Orient::Positive);
    // 2cos α·2cos β < 4 by about α² + β².
    assert_eq!(minus(&x, &int(4)).sign(), Orient::Negative);
    // Past `u128` as well, and back: 2cos α·2cos β = 2cos(α+β) + 2cos(α−β).
    let (n, d) = (1i128 << 110, 5i128.pow(49));
    let (t, u) = (
        Part::new(1u8.into(), BigUint::from(n.unsigned_abs())),
        Part::new(1u8.into(), BigUint::from(d.unsigned_abs())),
    );
    let sum = plus(&two_cos(t.plus(&u)), &two_cos(t.plus(&u.undone())));
    assert_eq!(two_cos(t.clone()).mul(&two_cos(u.clone())), sum);
    assert!(matches!(t.plus(&u), Part::Wide(_)));
    assert_eq!(t.plus(&u).plus(&u.undone()), t);
    let close = minus(&sum, &int(4));
    assert_eq!(close.sign(), Orient::Negative);
    let whole = two_cos(t.plus(&u)).mul(&two_cos(t.plus(&u)));
    assert_eq!(plus(&two_cos(t.plus(&u).plus(&t.plus(&u))), &int(2)), whole);
}

#[test]
fn a_content_divides_every_coefficient() {
    let c = cos_sin(123, 10).0;
    let six = c.scaled(&6.into());
    assert_eq!(six.content(), 6.into());
    assert_eq!(six.over(&6.into()), c);
}

/// Every way a product is gathered gives the one spelling of it: on a row of places and in a map,
/// with sums that fit in a machine integer and sums that do not.
#[test]
fn a_product_is_one_number_whichever_way_it_is_gathered() {
    let mut draw = Draw(4);
    // (long row, wide coefficients)
    let mut met = [[0; 2]; 2];
    for round in 0..600 {
        let whole = [360, 3600, 3_600_000, WHOLE_TURN, 7 * 11 * 360][round % 5];
        let mut number = |n: u64| -> Terms {
            let wide = BigInt::from(draw.next()).pow(1 + 4 * (round % 2) as u32);
            (0..n)
                .fold(int(0), |acc, _| {
                    let turn = two_cos(part(draw.below(whole), whole));
                    let c = BigInt::from(draw.below(19) as i64 - 9) * &wide + draw.below(3);
                    plus(&acc, &turn.scaled(&c))
                })
                .into_terms()
        };
        let (a, b) = (number(1 + round as u64 % 7), number(3));
        if a.is_empty() || b.is_empty() {
            continue;
        }
        let circle = Circle::of(&a, &b).expect("narrow parts");
        let sparse = circle.l > 16 * (a.len() * b.len()) as u64;
        met[usize::from(sparse)][round % 2] += 1;
        assert_eq!(circle.times(&a, &b), times_wide(&a, &b), "{a:?} × {b:?}");
    }
    assert!(met.iter().flatten().all(|&n| n > 20), "{met:?}");
    // 32 products gathered at one place: under 2¹²⁷ in all, and past it.
    for (bits, signed) in [(60u32, 1), (60, -1), (62, 1), (62, -1)] {
        let wide: BigInt = (BigInt::one() << bits) - 1;
        let full: Terms = (0..32).map(|i| (part(i, 64), wide.clone())).collect();
        let other = full.iter().map(|(t, c)| (t.clone(), c * signed)).collect();
        let circle = Circle::of(&full, &other).expect("narrow parts");
        assert_eq!(circle.times(&full, &other), times_wide(&full, &other));
    }
}
