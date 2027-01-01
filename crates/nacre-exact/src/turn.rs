//! **The integers with turns in them** — sums `Σ cₜ·e(t)` of integers `cₜ` times
//! `e(t) = exp(2πi·t)`, `t` a rational part of a full turn. `2cos θ = e(t) + e(−t)` is one for
//! every rational number of degrees, and sums and products of such numbers stay of this kind, so
//! the cosine of a rational angle is an exact number here and not an approximation.
//!
//! **One value has one spelling.** The `e(t)` are not independent: for a prime `p` the `p` parts
//! `t, t + 1/p, …, t + (p−1)/p` add up to zero. For each prime `p` of `t`'s denominator, let `a/q`
//! be the part of `t` over the power `q` of `p`. Where the top base-`p` digit of `a` is `p − 1`,
//! `e(t)` is written out by that relation as `−Σ e(t + i/p)`, `i = 1 … p−1`, whose top digits are
//! `0 … p−2`. What is left is a basis of the field the parts generate (the canonical basis of
//! Bosma, *Canonical bases for cyclotomic fields*, 1990), and `t` written over a larger
//! denominator keeps its digits, so no common denominator is ever chosen. So a number is zero
//! exactly where it has no term, an integer exactly where its one term is at `t = 0`, and two
//! numbers are equal exactly where their terms are.
//!
//! **The sign.** Integers alone say whether the value is zero. Only a value proved not to be zero
//! is approximated: an `f64` interval, and where that does not decide, intervals of doubled
//! precision, which end because the value is not zero. No interval ever answers "zero".
//!
//! **Every element is real.** The door gives `2cos θ`, and the operations keep a real
//! number real; the sum of the cosines is then the value.

use crate::bounded::Bounded;
use crate::memo::{Memo, recall};
use crate::{Angle, HP_CONSTS, HP_RM, HpBounded, Mag, Orient, big_orient};
use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cell::{Cell, RefCell};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::ops::{AddAssign, Mul};

/// The primes a denominator may hold ([`takes`]).
const PRIMES: [u8; 11] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31];

/// **How many terms the primes from 7 up may spread one part of a turn into.** A part over a
/// prime `p` is up to `p − 1` terms, and the counts of different primes multiply. The primes 2, 3
/// and 5, which every decimal angle is over, make eight at most. A decision about cost.
const SPREAD: u64 = 30;

/// A rational part of a turn in `[0, 1)`, in lowest terms: the numerator and the denominator.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Part {
    Fit(u128, u128),
    /// The denominator does not fit in a `u128`.
    Wide(Box<(BigUint, BigUint)>),
}

impl Part {
    const ZERO: Part = Part::Fit(0, 1);

    fn new(n: BigUint, d: BigUint) -> Part {
        let n = n % &d;
        let g = n.gcd(&d);
        let (n, d) = (n / &g, d / g);
        match (n.to_u128(), d.to_u128()) {
            (Some(n), Some(d)) => Part::Fit(n, d),
            _ => Part::Wide(Box::new((n, d))),
        }
    }

    fn of(angle: Angle) -> Part {
        let deg = angle.deg();
        Part::new(
            deg.numer().unsigned_abs().into(),
            BigUint::from(deg.denom().unsigned_abs()) * 360u32,
        )
    }

    fn wide(&self) -> (BigUint, BigUint) {
        match self {
            Part::Fit(n, d) => ((*n).into(), (*d).into()),
            Part::Wide(t) => (**t).clone(),
        }
    }

    fn plus(&self, o: &Part) -> Part {
        if let (Part::Fit(n, d), Part::Fit(m, e)) = (self, o)
            && let Some(t) = Part::fit_plus((*n, *d), (*m, *e))
        {
            return t;
        }
        let ((n, d), (m, e)) = (self.wide(), o.wide());
        Part::new(n * &e + m * &d, d * e)
    }

    /// The sum where every step of it fits.
    fn fit_plus((n, d): (u128, u128), (m, e): (u128, u128)) -> Option<Part> {
        let g = d.gcd(&e);
        let l = (d / g).checked_mul(e)?;
        let sum = (n.checked_mul(e / g)?).checked_add(m.checked_mul(d / g)?)? % l;
        let g = sum.gcd(&l);
        Some(Part::Fit(sum / g, l / g))
    }

    /// The turn that undoes this one.
    fn undone(&self) -> Part {
        match self {
            Part::Fit(0, _) => Part::ZERO,
            Part::Fit(n, d) => Part::Fit(d - n, *d),
            Part::Wide(t) => Part::Wide(Box::new((&t.1 - &t.0, t.1.clone()))),
        }
    }

    fn same_denominator(&self, o: &Part) -> bool {
        match (self, o) {
            (Part::Fit(_, d), Part::Fit(_, e)) => d == e,
            (Part::Wide(t), Part::Wide(u)) => t.1 == u.1,
            _ => false,
        }
    }

    /// `cos(2πt)` at `prec` bits with the error it carries.
    fn cos(&self, prec: usize) -> HpBounded {
        thread_local! {
            static COS: RefCell<Memo<(Part, usize), HpBounded>> = RefCell::default();
        }
        recall(&COS, (self.clone(), prec), |(t, prec)| {
            let prec = *prec;
            let (n, d) = t.wide();
            let [n, d] = [n, d].map(|x| crate::bigint_to_bigfloat(&x.into(), prec));
            HP_CONSTS.with_borrow_mut(|cc| {
                let pi = cc.pi(prec, HP_RM);
                let half = n.div(&d, prec, HP_RM).mul(&pi, prec, HP_RM);
                let rad = half.add(&half, prec, HP_RM);
                // The integers enter exactly, and doubling is exact: the division, π and the
                // product are the three that round. Four covers them.
                let rel = Mag::pow2(-(prec as i64)).times(Mag::of(4.0));
                crate::angle::cos_sin_of_radians(&rad, rel, prec, cc).0
            })
        })
    }

    /// [`Part::cos`] in `f64`, and an error that is infinite where no normal `f64` is near it.
    fn cos_f64(&self) -> Bounded {
        thread_local! {
            static COS: RefCell<Memo<Part, Bounded>> = RefCell::default();
        }
        recall(&COS, self.clone(), |t| {
            let c = t.cos(128);
            match crate::realize::bigfloat_to_f64(&c.value) {
                Some(v) => Bounded::new(v, f64::EPSILON * v.abs() + c.error.upper_f64()),
                None => Bounded::new(0.0, f64::INFINITY),
            }
        })
    }
}

/// One prime `p` of a denominator `d`: the power `q` of it in `d`, and the inverse of `d/q`
/// modulo `q`.
struct Prime {
    p: u8,
    q: BigUint,
    inverse: BigUint,
    /// `q` and the inverse where a product of two numbers below `q` fits in a `u128`.
    fit: Option<(u128, u128)>,
}

impl Prime {
    fn of(t: &Part) -> Vec<Prime> {
        let (_, d) = t.wide();
        let mut rest = d.clone();
        let mut primes = Vec::new();
        for p in PRIMES {
            let mut q = BigUint::one();
            loop {
                let (next, r) = rest.div_rem(&p.into());
                if !r.is_zero() {
                    break;
                }
                (rest, q) = (next, q * p);
            }
            if q.is_one() {
                continue;
            }
            let inverse = (&d / &q)
                .modinv(&q)
                .expect("the rest of the denominator is prime to it");
            let fit = |x: &BigUint| x.to_u64().map(u128::from);
            primes.push(Prime {
                p,
                fit: fit(&q).zip(fit(&inverse)),
                q,
                inverse,
            });
        }
        assert!(
            rest.is_one(),
            "a part of a turn over a prime no door lets in"
        );
        primes
    }

    /// Is the top base-`p` digit of `t`'s share over `q` the last one, `p − 1`?
    fn last_digit(&self, t: &Part) -> bool {
        if let (Part::Fit(n, _), Some((q, inverse))) = (t, self.fit) {
            return (n % q) * inverse % q >= q - q / u128::from(self.p);
        }
        let share = t.wide().0 * &self.inverse % &self.q;
        share >= &self.q - &self.q / self.p
    }
}

thread_local! {
    /// The products of two terms this thread may still work out, where it is held to a number.
    static LEFT: Cell<Option<u64>> = const { Cell::new(None) };
}

/// **`work` with fewer than `most` products of terms worked out in it.** From there a product is
/// zero and [`spent`] says so: the work is to be thrown away, and it is let end rather than broken
/// off.
pub(crate) fn within<T>(most: u64, work: impl FnOnce() -> T) -> T {
    /// However the work ends, the thread is held no longer.
    struct Ends;
    impl Drop for Ends {
        fn drop(&mut self) {
            LEFT.set(None);
        }
    }
    assert!(LEFT.get().is_none(), "work is held to one number");
    LEFT.set(Some(most));
    let _ends = Ends;
    work()
}

/// Has the work asked for more products than it is held to ([`within`])?
pub(crate) fn spent() -> bool {
    LEFT.get() == Some(0)
}

type Terms = BTreeMap<Part, BigInt>;

/// **Is the angle taken?** Not where the primes from 7 up of its part of a turn would spread it into
/// more than [`SPREAD`] terms, nor where one is past the last of [`PRIMES`]: a decision about cost, never about the value. Every decimal number of degrees
/// is taken, and so is `360/n` where 2, 3, 5 and at most one prime from 7 to 31 are the primes of
/// `n`. An angle a quarter turn away is taken with it.
pub fn takes(angle: Angle) -> bool {
    let (mut rest, mut terms) = (Part::of(angle).wide().1, 1);
    for p in PRIMES {
        let divides = |rest: &BigUint| (rest % p).is_zero();
        if divides(&rest) && p >= 7 {
            terms *= u64::from(p) - 1;
        }
        while divides(&rest) {
            rest /= p;
        }
    }
    rest.is_one() && terms <= SPREAD
}

/// `terms += c·e(t)`, `t` one of the basis.
fn put(terms: &mut Terms, t: Part, c: BigInt) {
    match terms.entry(t) {
        Entry::Vacant(e) => {
            if !c.is_zero() {
                e.insert(c);
            }
        }
        Entry::Occupied(mut e) => {
            *e.get_mut() += c;
            if e.get().is_zero() {
                e.remove();
            }
        }
    }
}

/// `Σ c·e(t)` for any `t`, written over the basis.
fn spread(sum: impl IntoIterator<Item = (Part, BigInt)>) -> Int {
    let mut terms = Terms::new();
    // The primes of each denominator met; a product meets few.
    let mut met: Vec<(Part, Vec<Prime>)> = Vec::new();
    for (t, mut c) in sum {
        if c.is_zero() {
            continue;
        }
        let k = met.iter().position(|(of, _)| of.same_denominator(&t));
        let k = k.unwrap_or_else(|| {
            met.push((t.clone(), Prime::of(&t)));
            met.len() - 1
        });
        let mut parts = vec![t.clone()];
        for prime in met[k].1.iter().filter(|prime| prime.last_digit(&t)) {
            c = -c;
            let p = u128::from(prime.p);
            parts = (parts.iter())
                .flat_map(|t| (1..p).map(move |i| t.plus(&Part::Fit(i, p))))
                .collect();
        }
        for t in parts {
            put(&mut terms, t, c.clone());
        }
    }
    Int::of(terms)
}

/// The parts of two numbers as places on one circle: `t` is the `t·l`-th of `l` even steps, so a
/// sum of two parts is a sum of integers, where a sum of fractions reduces each one.
struct Circle {
    l: u64,
    primes: Vec<Prime>,
}

impl Circle {
    /// The least circle that holds every part of both, where a sum of two places fits in a `u64`.
    fn of(a: &Terms, b: &Terms) -> Option<Circle> {
        let l = a.keys().chain(b.keys()).try_fold(1u64, |l, t| {
            let Part::Fit(_, d) = t else { return None };
            let d = u64::try_from(*d).ok()?;
            (l / l.gcd(&d)).checked_mul(d).filter(|l| *l <= 1 << 62)
        })?;
        let primes = Prime::of(&Part::Fit(1, l.into()));
        Some(Circle { l, primes })
    }

    fn places<C>(&self, terms: &Terms, c: impl Fn(&BigInt) -> C) -> Vec<(u64, C)> {
        let place = |t: &Part| match t {
            Part::Fit(n, d) => (n * (u128::from(self.l) / d)) as u64,
            Part::Wide(_) => unreachable!("a circle is of narrow parts"),
        };
        terms.iter().map(|(t, x)| (place(t), c(x))).collect()
    }

    /// The product with alike places gathered, not yet over the basis. `C` holds every sum of
    /// products.
    fn product<C>(&self, xs: &[(u64, C)], ys: &[(u64, C)]) -> HashMap<u64, BigInt>
    where
        C: Zero + Clone + AddAssign + Into<BigInt>,
        for<'x> &'x C: Mul<&'x C, Output = C>,
    {
        let all =
            (xs.iter()).flat_map(|(i, x)| ys.iter().map(move |(j, y)| ((i + j) % self.l, x * y)));
        let met = |(i, c): (u64, C)| (!c.is_zero()).then(|| (i, c.into()));
        // A row of every place where it is not much longer than the sum is.
        if self.l <= 16 * (xs.len() * ys.len()) as u64 {
            let mut row = vec![C::zero(); self.l as usize];
            all.for_each(|(i, c)| row[i as usize] += c);
            return (0..).zip(row).filter_map(met).collect();
        }
        let mut sum: HashMap<u64, C> = HashMap::new();
        all.for_each(|(i, c)| *sum.entry(i).or_insert_with(C::zero) += c);
        sum.into_iter().filter_map(met).collect()
    }

    /// The sum over the basis: each prime in turn writes its last digits out.
    fn number(&self, mut sum: HashMap<u64, BigInt>) -> Int {
        for prime in &self.primes {
            let step = self.l / u64::from(prime.p);
            let last = |i: &u64| prime.last_digit(&Part::Fit((*i).into(), self.l.into()));
            let out: Vec<u64> = sum.keys().copied().filter(last).collect();
            for i in out {
                let Some(c) = sum.remove(&i) else { continue };
                for k in 1..u64::from(prime.p) {
                    *sum.entry((i + k * step) % self.l).or_default() -= &c;
                }
            }
        }
        let part = |i: u64| {
            let g = i.gcd(&self.l);
            Part::Fit((i / g).into(), (self.l / g).into())
        };
        let met = sum.into_iter().filter(|(_, c)| !c.is_zero());
        Int::of(met.map(|(i, c)| (part(i), c)).collect())
    }

    fn times(&self, a: &Terms, b: &Terms) -> Int {
        let bits = |t: &Terms| t.values().map(BigInt::bits).max().unwrap_or(0);
        // A place gathers one product of each term of the shorter at most.
        let many = a.len().min(b.len()).ilog2() as u64 + 1;
        self.number(if bits(a) + bits(b) + many <= 127 {
            let narrow = |t| self.places(t, |c| c.to_i128().expect("as few bits as counted"));
            self.product(&narrow(a), &narrow(b))
        } else {
            self.product(
                &self.places(a, BigInt::clone),
                &self.places(b, BigInt::clone),
            )
        })
    }
}

/// The product where no [`Circle`] holds the parts.
fn times_wide(a: &Terms, b: &Terms) -> Int {
    // Alike parts are gathered before they are written over the basis.
    let mut sum: HashMap<Part, BigInt> = HashMap::new();
    for (t, x) in a {
        for (u, y) in b {
            *sum.entry(t.plus(u)).or_default() += x * y;
        }
    }
    spread(sum)
}

/// **An integer, or a sum of integer multiples of turns** — see the module.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Int(Form);

#[derive(Clone, Debug, PartialEq, Eq)]
enum Form {
    Whole(BigInt),
    /// Terms over the basis, no coefficient zero, and not an integer.
    Turned(Terms),
}

impl From<BigInt> for Int {
    fn from(v: BigInt) -> Int {
        Int(Form::Whole(v))
    }
}

impl Int {
    fn of(mut terms: Terms) -> Int {
        match terms.len() {
            0 => BigInt::zero().into(),
            1 if terms.contains_key(&Part::ZERO) => {
                terms.remove(&Part::ZERO).unwrap_or_default().into()
            }
            _ => Int(Form::Turned(terms)),
        }
    }

    /// **`2cos θ`** — `None` where the door does not take the angle ([`takes`]).
    pub fn two_cos(angle: Angle) -> Option<Int> {
        takes(angle).then(|| {
            let t = Part::of(angle);
            let back = t.undone();
            spread([(t, BigInt::one()), (back, BigInt::one())])
        })
    }

    /// The integer this is, where it is one.
    pub fn as_whole(&self) -> Option<&BigInt> {
        match &self.0 {
            Form::Whole(v) => Some(v),
            Form::Turned(_) => None,
        }
    }

    pub fn is_zero(&self) -> bool {
        self.as_whole().is_some_and(Zero::is_zero)
    }

    /// How many terms the number is written in.
    pub fn terms(&self) -> usize {
        match &self.0 {
            Form::Whole(v) => usize::from(!v.is_zero()),
            Form::Turned(terms) => terms.len(),
        }
    }

    /// The bits of the widest coefficient.
    pub fn bits(&self) -> u64 {
        match &self.0 {
            Form::Whole(v) => v.bits(),
            Form::Turned(terms) => terms.values().map(BigInt::bits).max().unwrap_or(0),
        }
    }

    fn each(&self, f: impl Fn(&BigInt) -> BigInt) -> Int {
        Int(match &self.0 {
            Form::Whole(v) => Form::Whole(f(v)),
            Form::Turned(terms) => {
                Form::Turned(terms.iter().map(|(t, c)| (t.clone(), f(c))).collect())
            }
        })
    }

    pub fn neg(&self) -> Int {
        self.each(|c| -c)
    }

    /// `self · k`.
    pub fn scaled(&self, k: &BigInt) -> Int {
        if k.is_zero() {
            return BigInt::zero().into();
        }
        self.each(|c| c * k)
    }

    /// `self / k` for a `k` that divides every coefficient ([`Int::content`]).
    pub fn over(&self, k: &BigInt) -> Int {
        self.each(|c| c / k)
    }

    /// The greatest integer that divides every coefficient; zero for zero.
    pub fn content(&self) -> BigInt {
        match &self.0 {
            Form::Whole(v) => v.abs(),
            Form::Turned(terms) => {
                let mut g = BigInt::zero();
                for c in terms.values() {
                    g = g.gcd(c);
                    if g.is_one() {
                        break;
                    }
                }
                g
            }
        }
    }

    fn into_terms(self) -> Terms {
        match self.0 {
            Form::Whole(v) if v.is_zero() => Terms::new(),
            Form::Whole(v) => Terms::from([(Part::ZERO, v)]),
            Form::Turned(terms) => terms,
        }
    }

    pub fn add_assign(&mut self, o: &Int) {
        self.join(o, |a, b| *a += b, Clone::clone);
    }

    pub fn sub_assign(&mut self, o: &Int) {
        self.join(o, |a, b| *a -= b, |b| -b);
    }

    fn join(&mut self, o: &Int, whole: fn(&mut BigInt, &BigInt), signed: fn(&BigInt) -> BigInt) {
        if let (Form::Whole(a), Form::Whole(b)) = (&mut self.0, &o.0) {
            return whole(a, b);
        }
        let mut terms = std::mem::replace(self, BigInt::zero().into()).into_terms();
        match &o.0 {
            Form::Whole(b) => put(&mut terms, Part::ZERO, signed(b)),
            Form::Turned(more) => {
                for (t, c) in more {
                    put(&mut terms, t.clone(), signed(c));
                }
            }
        }
        *self = Int::of(terms);
    }

    pub fn mul(&self, o: &Int) -> Int {
        let (a, b) = match (&self.0, &o.0) {
            (Form::Whole(k), _) => return o.scaled(k),
            (_, Form::Whole(k)) => return self.scaled(k),
            (Form::Turned(a), Form::Turned(b)) => (a, b),
        };
        if let Some(left) = LEFT.get() {
            let left = left.saturating_sub((a.len() * b.len()) as u64);
            LEFT.set(Some(left));
            if left == 0 {
                return BigInt::zero().into();
            }
        }
        match Circle::of(a, b) {
            Some(circle) => circle.times(a, b),
            None => times_wide(a, b),
        }
    }

    /// The value at `prec` bits with the error it carries. The error is relative to the terms and
    /// not to their sum.
    pub fn hp(&self, prec: usize) -> HpBounded {
        let whole = |c: &BigInt| HpBounded::of_bigint(c, prec);
        match &self.0 {
            Form::Whole(v) => whole(v),
            Form::Turned(terms) => (terms.iter())
                .map(|(t, c)| t.cos(prec).mul(&whole(c), prec))
                .reduce(|a, b| a.add(&b, prec))
                .unwrap_or_else(|| whole(&BigInt::zero())),
        }
    }

    /// The value in `f64` arithmetic. A coefficient past the range of `f64` leaves an interval
    /// that decides nothing.
    fn rough(terms: &Terms) -> Bounded {
        (terms.iter())
            .map(|(t, c)| {
                let c = c.to_f64().unwrap_or(f64::INFINITY);
                Bounded::new(c, f64::EPSILON * c.abs()).mul(t.cos_f64())
            })
            .fold(Bounded::new(0.0, 0.0), Bounded::add)
    }

    /// The sign of the value, exactly.
    pub fn sign(&self) -> Orient {
        let terms = match &self.0 {
            Form::Whole(v) => return big_orient(v),
            Form::Turned(terms) => terms,
        };
        // Not zero from here on: the terms are over a basis.
        if let Some(positive) = Int::rough(terms).sign() {
            return Orient::from_positive(positive);
        }
        let mut prec = self.bits() as usize + 64;
        loop {
            if let Some(positive) = self.hp(prec).sign() {
                return Orient::from_positive(positive);
            }
            prec *= 2;
        }
    }
}

#[cfg(test)]
#[path = "tests/turn.rs"]
mod tests;
