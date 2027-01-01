//! **A zero proved without writing the statement out.**
//!
//! Over the integers with turns ([`crate::turn`]) a statement is multiplied out, and a zero is the sum in
//! which every term is gone: between angles that have little to do with each other that is most of
//! what a sign costs. Here nothing is multiplied out. What a statement is made of is read at points,
//! modulo a prime, as one word a point.
//!
//! **Why that proves it.** An element of the tower's integers is an algebraic integer `x` of the
//! field of the turns of a circle of `n` steps. In that field a prime `p` one past a multiple of `n`
//! splits all the way, and the ideals over it are the maps that send the turn of one step to a number
//! of order `n` modulo `p`. So where `x` is zero under each of those maps, `p` divides `x`; and where
//! that is so for primes whose product `P` is more than any conjugate of `x` is large, the norm of
//! `x/P` is an integer less than one, and `x` is zero. Two maps that send a turn to a number and to
//! its inverse read a real number alike, so half of them are asked. Where an angle is free
//! ([`plan`]) the same is said of each coefficient of a polynomial in its turn: the polynomial is no
//! larger on the circle than the bound, so no coefficient is, and it is read at one more point than
//! its powers span, `2D + 1` where they go from `−D` to `D`. The points of one place's other half
//! are the inverses of this half's.
//!
//! **One pass is the compiler and the tower over [`Image`]**, a ring like the others: a number is its
//! words at some points, how large any conjugate of it may be, its degree in the free turns and,
//! the first time, an interval of its value. The first pass has the points of one prime that fit in
//! it, and what is zero at all of them it calls zero: a supposition. It writes down what it called
//! zero and what it did not, and the later passes, over the points and primes left, are told those
//! answers and look at each zero again. One that is not zero at some point ends the whole, without
//! an answer. When all are done every zero the sign stands on has been seen at every point.
//!
//! **A sign other than zero is an interval's**, in the first pass, and nothing else's. What no
//! interval tells is not answered here; nor is a statement whose supposed zeros give it a shape it
//! cannot have (a zero divisor, [`Ring::halt`]).
//!
//! The constants are decisions about cost. None changes an answer: where the work would be past
//! them, there is none.

mod field;
mod plan;

use super::compile::{SHORT, exact_sign};
use super::ring::Ring;
use super::roots::GUARD;
use super::tower::RUNGS;
use super::{Held, Node, NumDef};
use crate::turn::{self, Int};
use crate::{Angle, HpBounded, Mag, Orient, big_orient};
use field::{BITS, Field, Split};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};
use plan::{FREE, Part, Plan, part, plans};
use std::cell::RefCell;
use std::collections::HashSet;
use std::rc::Rc;

/// The points of one pass, at most and at least.
const TOGETHER: (usize, usize) = (4096, 256);

/// The words a pass may hold where it has more than the fewest points: each node of a statement has
/// one or a few a point.
const ROOM: usize = 1 << 22;

/// The most points a zero is looked at, each prime's counted apart.
const MOST: u128 = 1 << 25;

/// The bits of the largest number that is followed. Two heights over two quartic roots come to 2,250
/// where lengths have two decimals, and to 4,465 where they have thirteen.
const LARGEST: i64 = 8192;

/// The precisions of the intervals, those the tower asks for.
const PRECISIONS: [usize; RUNGS.len()] = [RUNGS[0] + GUARD, RUNGS[1] + GUARD];

/// What bounds a number at every point.
#[derive(Clone, Copy)]
struct Size {
    /// No conjugate is larger.
    bound: Mag,
    /// The degree in each free turn. It grows only where the bound does, by a doubling for each
    /// turn multiplied in, so what holds the one holds the other.
    degrees: [u32; FREE],
}

impl Size {
    fn of(v: &BigInt) -> Size {
        // What an `f64` rounds is under the step a bound of one is above it.
        let bound = match v.to_f64() {
            Some(x) if x.is_finite() => Mag::of(x),
            _ => Mag::pow2(v.bits() as i64),
        };
        Size {
            bound,
            degrees: [0; FREE],
        }
    }

    fn plus(self, o: Size) -> Size {
        Size {
            bound: self.bound.plus(o.bound),
            degrees: wider(self.degrees, o.degrees),
        }
    }

    fn times(self, o: Size) -> Size {
        Size {
            bound: self.bound.times(o.bound),
            degrees: std::array::from_fn(|i| self.degrees[i] + o.degrees[i]),
        }
    }
}

fn wider(a: [u32; FREE], b: [u32; FREE]) -> [u32; FREE] {
    std::array::from_fn(|i| a[i].max(b[i]))
}

/// What the first pass answered.
#[derive(Clone, Copy)]
enum Answer {
    /// Is the number zero?
    Nought(bool),
    /// The sign an interval told, if it told one.
    Told(Option<bool>),
}

/// The answers of the first pass in the order they were asked for, and what its zeros are bounded
/// by.
#[derive(Default)]
struct Tape {
    answers: Vec<Answer>,
    bits: i64,
    degrees: [u32; FREE],
}

/// A place on the circle, and which value each free turn has.
type Point = (u64, [u64; FREE]);

/// What the numbers of one pass are read by.
struct Pass {
    split: Split,
    n: u64,
    turns: Rc<[(Part, plan::Turn)]>,
    places: Vec<u64>,
    /// Each free turn at each point, and its inverse.
    free: [Vec<(u64, u64)>; FREE],
    tape: Tape,
    /// The answer that is next, where this is not the first pass.
    next: Option<usize>,
    stopped: bool,
}

thread_local! {
    static PASS: RefCell<Option<Pass>> = const { RefCell::new(None) };
}

fn pass<R>(f: impl FnOnce(&mut Pass) -> R) -> R {
    PASS.with_borrow_mut(|p| f(p.as_mut().expect("an image is of a pass")))
}

impl Pass {
    /// The first pass's answer to what is asked now.
    fn told(&mut self) -> Option<Answer> {
        let at = self.next.as_mut()?;
        *at += 1;
        self.tape.answers.get(*at - 1).copied()
    }

    /// Passes ask one thing after another alike: each answer is the first pass's.
    fn astray(&mut self) {
        debug_assert!(false, "a pass asks what the first one asked");
        self.stopped = true;
    }

    fn is_nought(&mut self, x: &Turned) -> bool {
        if self.stopped {
            return true;
        }
        let field = self.split.field;
        let seen = || x.at.iter().all(|&a| field.is_zero(a));
        if self.next.is_none() {
            let zero = seen();
            self.tape.answers.push(Answer::Nought(zero));
            if zero {
                self.tape.bits = self.tape.bits.max(x.size.bound.exponent());
                self.tape.degrees = wider(self.tape.degrees, x.size.degrees);
            }
            return zero;
        }
        let Some(Answer::Nought(zero)) = self.told() else {
            self.astray();
            return true;
        };
        self.stopped = zero && !seen();
        zero
    }
}

/// **An integer with turns as it is seen in one pass.**
#[derive(Clone)]
pub(super) enum Image {
    Whole(BigInt),
    Turned(Turned),
}

#[derive(Clone)]
pub(super) struct Turned {
    /// The number at each point.
    at: Rc<Vec<u64>>,
    size: Size,
    /// The value at each of [`PRECISIONS`], in the first pass.
    near: Option<Rc<[HpBounded; RUNGS.len()]>>,
}

fn near_whole(v: &BigInt) -> [HpBounded; RUNGS.len()] {
    PRECISIONS.map(|prec| HpBounded::of_bigint(v, prec))
}

impl Turned {
    /// The intervals of this and another number taken together.
    fn nears(
        &self,
        o: &Image,
        f: fn(&HpBounded, &HpBounded, usize) -> HpBounded,
    ) -> Option<Rc<[HpBounded; RUNGS.len()]>> {
        let x = self.near.as_ref()?;
        let of = |y: &[HpBounded; RUNGS.len()]| {
            std::array::from_fn(|i| f(&x[i], &y[i], PRECISIONS[i])).into()
        };
        match o {
            Image::Whole(v) => Some(of(&near_whole(v))),
            Image::Turned(y) => y.near.as_deref().map(of),
        }
    }

    /// With `o` put to it, a word at a time.
    fn with(
        &self,
        o: &Image,
        size: Size,
        word: impl Fn(&Field, u64, u64) -> u64,
        near: fn(&HpBounded, &HpBounded, usize) -> HpBounded,
    ) -> Image {
        let Some(field) = pass(|p| (!p.stopped).then_some(p.split.field)) else {
            return Image::nought();
        };
        let at = match o {
            Image::Whole(v) => {
                let b = field.of(v);
                self.at.iter().map(|&a| word(&field, a, b)).collect()
            }
            Image::Turned(y) => {
                let both = self.at.iter().zip(y.at.iter());
                both.map(|(&a, &b)| word(&field, a, b)).collect()
            }
        };
        Image::turned(at, size, self.nears(o, near))
    }
}

impl Image {
    fn turned(at: Vec<u64>, size: Size, near: Option<Rc<[HpBounded; RUNGS.len()]>>) -> Image {
        if size.bound.exponent() > LARGEST {
            Image::halt();
        }
        Image::Turned(Turned {
            at: Rc::new(at),
            size,
            near,
        })
    }

    fn size(&self) -> Size {
        match self {
            Image::Whole(v) => Size::of(v),
            Image::Turned(x) => x.size,
        }
    }
}

impl PartialEq for Image {
    fn eq(&self, o: &Image) -> bool {
        if let (Image::Whole(a), Image::Whole(b)) = (self, o) {
            return a == b;
        }
        let mut apart = self.clone();
        apart.lose(o);
        apart.is_nought()
    }
}

impl Ring for Image {
    const TURNS: bool = true;
    const SUPPOSES: bool = true;

    fn stopped() -> bool {
        pass(|p| p.stopped)
    }

    fn halt() -> bool {
        pass(|p| p.stopped = true);
        true
    }

    fn told(ask: impl FnOnce() -> Option<bool>) -> Option<bool> {
        if Image::stopped() {
            return None;
        }
        if pass(|p| p.next.is_none()) {
            let told = ask();
            pass(|p| p.tape.answers.push(Answer::Told(told)));
            return told;
        }
        pass(|p| match p.told() {
            Some(Answer::Told(told)) => told,
            _ => {
                p.astray();
                None
            }
        })
    }

    fn of(v: &BigInt) -> Self {
        Image::Whole(v.clone())
    }

    fn nought() -> Self {
        Image::Whole(BigInt::zero())
    }

    fn unit() -> Self {
        Image::Whole(BigInt::one())
    }

    fn two_cos(angle: Angle) -> Self {
        let (at, degrees, first) = pass(|p| {
            let field = p.split.field;
            let of = part(angle);
            let turn = (p.turns.iter()).find_map(|(t, turn)| (Some(*t) == of).then_some(*turn));
            let turn = turn.expect("the plan has every angle of the statement");
            let steps = |k| field.powers(field.pow(p.split.step, k), &p.places);
            let (mut there, mut back) = (steps(turn.at), steps(p.n - turn.at));
            let mut degrees = [0; FREE];
            if let Some((generator, power)) = turn.free {
                let times = power.unsigned_abs();
                degrees[generator] = times;
                let mut last = None;
                for (i, &of) in p.free[generator].iter().enumerate() {
                    // A value is the same at every place of the circle, which is a run.
                    let (z, inverse) = match last {
                        Some((same, raised)) if same == of => raised,
                        _ => {
                            let (z, inverse) = if power < 0 { (of.1, of.0) } else { of };
                            [z, inverse].map(|x| field.pow(x, times.into())).into()
                        }
                    };
                    last = Some((of, (z, inverse)));
                    there[i] = field.mul(there[i], z);
                    back[i] = field.mul(back[i], inverse);
                }
            }
            let at = there.iter().zip(&back).map(|(&a, &b)| field.add(a, b));
            (at.collect(), degrees, p.next.is_none())
        });
        let twice = |prec| {
            let cos = angle.cos_sin_hp(prec).0;
            cos.add(&cos, prec)
        };
        let size = Size {
            bound: Mag::pow2(1),
            degrees,
        };
        Image::turned(at, size, first.then(|| PRECISIONS.map(twice).into()))
    }

    fn whole(&self) -> Option<&BigInt> {
        match self {
            Image::Whole(v) => Some(v),
            Image::Turned(_) => None,
        }
    }

    fn is_nought(&self) -> bool {
        match self {
            Image::Whole(v) => v.is_zero(),
            Image::Turned(x) => pass(|p| p.is_nought(x)),
        }
    }

    fn orient(&self) -> Orient {
        let x = match self {
            Image::Whole(v) => return big_orient(v),
            Image::Turned(x) => x,
        };
        if pass(|p| p.is_nought(x)) {
            return Orient::Zero;
        }
        let near = || x.near.as_ref()?.iter().find_map(HpBounded::sign);
        match Image::told(near) {
            Some(positive) => Orient::from_positive(positive),
            None => {
                Image::halt();
                Orient::Zero
            }
        }
    }

    fn gain(&mut self, o: &Self) {
        match (&mut *self, o) {
            (Image::Whole(a), Image::Whole(b)) => *a += b,
            (_, Image::Whole(b)) if b.is_zero() => {}
            (Image::Whole(_), Image::Turned(_)) => {
                let mut sum = o.clone();
                sum.gain(self);
                *self = sum;
            }
            (Image::Turned(x), _) => {
                *self = x.with(o, x.size.plus(o.size()), Field::add, HpBounded::add);
            }
        }
    }

    fn lose(&mut self, o: &Self) {
        match (&mut *self, o) {
            (Image::Whole(a), Image::Whole(b)) => *a -= b,
            (_, Image::Whole(b)) if b.is_zero() => {}
            (Image::Whole(_), Image::Turned(_)) => {
                let mut sum = o.negated();
                sum.gain(self);
                *self = sum;
            }
            (Image::Turned(x), _) => {
                *self = x.with(o, x.size.plus(o.size()), Field::sub, HpBounded::sub);
            }
        }
    }

    fn times(&self, o: &Self) -> Self {
        match (self, o) {
            (Image::Whole(a), Image::Whole(b)) => Image::Whole(a * b),
            (Image::Whole(k), x) | (x, Image::Whole(k)) if k.is_zero() || k.is_one() => {
                if k.is_zero() {
                    Image::nought()
                } else {
                    x.clone()
                }
            }
            (Image::Turned(x), y) | (y, Image::Turned(x)) => {
                x.with(y, x.size.times(y.size()), Field::mul, HpBounded::mul)
            }
        }
    }

    fn negated(&self) -> Self {
        match self {
            Image::Whole(v) => Image::Whole(-v),
            Image::Turned(x) => x.with(
                &Image::nought(),
                x.size,
                |field, a, zero| field.sub(zero, a),
                |a, zero, prec| zero.sub(a, prec),
            ),
        }
    }

    fn scaled(&self, k: &BigInt) -> Self {
        self.times(&Image::Whole(k.clone()))
    }

    fn common(&self, g: &BigInt) -> BigInt {
        match self {
            Image::Whole(v) => g.gcd(v),
            // What divides it is not seen here; one does.
            Image::Turned(_) => BigInt::one(),
        }
    }

    fn shrink(&mut self, k: &BigInt) {
        match self {
            Image::Whole(v) => *v /= k,
            Image::Turned(_) => debug_assert!(k.is_one(), "only one is known to divide it"),
        }
    }

    fn hp(&self, prec: usize) -> HpBounded {
        match self {
            Image::Whole(v) => HpBounded::of_bigint(v, prec),
            Image::Turned(x) => {
                let near = (x.near.as_ref())
                    .zip(PRECISIONS.iter().position(|p| *p == prec))
                    .map(|(near, i)| near[i].clone());
                near.expect("an interval is asked for in the first pass, at the tower's precisions")
            }
        }
    }
}

/// The angles a statement holds, as parts of a turn, and how many of its nodes hold one. `None` where
/// an angle is not a fraction of words.
fn parts(e: &NumDef) -> Option<(Vec<Part>, usize)> {
    fn walk(e: &NumDef, seen: &mut HashSet<*const Held>, out: &mut Vec<Part>) -> Option<()> {
        if !e.0.turned || !seen.insert(std::sync::Arc::as_ptr(&e.0)) {
            return Some(());
        }
        let under: &[&NumDef] = match &e.0.node {
            Node::Rat(_) => &[],
            Node::Cos(angle) => {
                let t = part(*angle)?;
                if !out.contains(&t) {
                    out.push(t);
                }
                &[]
            }
            Node::Add(a, b) | Node::Sub(a, b) | Node::Mul(a, b) | Node::Div(a, b) => &[a, b],
            Node::Sqrt(a) => &[a],
            Node::Root { coeffs, .. } => &coeffs.iter().collect::<Vec<_>>(),
        };
        under.iter().try_for_each(|e| walk(e, seen, out))
    }
    let (mut out, mut seen) = (vec![], HashSet::new());
    walk(e, &mut seen, &mut out)?;
    Some((out, seen.len()))
}

/// **The sign of a statement that holds an angle**, or `None` where it is not told here.
pub(super) fn sign(e: &NumDef) -> Option<Orient> {
    let (turns, nodes) = parts(e)?;
    let plans = plans(&turns);
    let together = (ROOM / nodes).clamp(TOGETHER.1, TOGETHER.0);
    let (first, other) = (plans.first()?, plans.get(1));
    // Where the first has more points than the other after all, or its angles do not cancel
    // whatever they are, the other is asked.
    let than = other.map_or(MOST, |p| p.circle.half().into());
    // What many points are to prove may be written out in no time: sums of angles that are not free
    // together cancel like any other. As many products as there are points cost about what the
    // points do where the statement is no longer than most; a point of a long one costs more.
    let written = |points: u64| {
        let long = points > SHORT;
        long.then(|| turn::within(points, || exact_sign::<Int>(e)))?
    };
    let ask = |plan, than| ask(e, plan, than, together, written);
    ask(first, than).or_else(|| ask(other?, MOST))
}

/// The sign as one plan tells it, by fewer points of a prime than `than` and so many `together` —
/// or as `sooner` does, which is told how many points are to be looked at in all.
fn ask(
    e: &NumDef,
    plan: &Plan,
    than: u128,
    together: usize,
    sooner: impl FnOnce(u64) -> Option<Orient>,
) -> Option<Orient> {
    let half = u128::from(plan.circle.half());
    if half > MOST {
        return None;
    }
    let look = |sheet: &Sheet, points: &[Point], tape: Option<Tape>| {
        let (sign, pass) = over_points(plan, sheet, points, tape, || exact_sign::<Image>(e));
        let sign = sign?;
        let all = pass.next.is_none_or(|next| next == pass.tape.answers.len());
        assert!(all, "a pass asks for every answer of the first one");
        Some((sign, pass.tape))
    };
    let once = [1; FREE];
    let first = Sheet::new(plan, plan.circle.splits().next()?, once);
    let some: Vec<Point> = points(plan, once).take(together).collect();
    let (sign, mut tape) = look(&first, &some, None)?;

    let values = Plan::values(tape.degrees);
    let each = values.iter().fold(half, |n, v| n * u128::from(*v));
    let primes = (tape.bits as u64).div_ceil(BITS as u64);
    let all = each * u128::from(primes);
    if each > than || all > MOST {
        return None;
    }
    if let Some(sign) = sooner(all as u64) {
        return Some(sign);
    }
    // The first pass was the start of the first prime's.
    let mut seen = some.len();
    for split in plan.circle.splits().take(primes as usize) {
        let sheet = Sheet::new(plan, split, values);
        let mut left = points(plan, values).skip(std::mem::take(&mut seen));
        loop {
            let some: Vec<Point> = left.by_ref().take(together).collect();
            if some.is_empty() {
                break;
            }
            let (again, after) = look(&sheet, &some, Some(tape))?;
            assert_eq!(again, sign, "the answers are the first pass's");
            tape = after;
        }
    }
    Some(sign)
}

/// Every place of the circle with every value of the free turns.
fn points(plan: &Plan, values: [u64; FREE]) -> impl Iterator<Item = Point> {
    let all = (0..values[1]).flat_map(move |b| (0..values[0]).map(move |a| [a, b]));
    all.flat_map(|free| plan.circle.places().map(move |j| (j, free)))
}

/// `work` over the images of one pass, at some points of a prime, and the pass as it is after. It is
/// the first where it is given no answers.
fn over_points<T>(
    plan: &Plan,
    sheet: &Sheet,
    points: &[Point],
    tape: Option<Tape>,
    work: impl FnOnce() -> T,
) -> (T, Pass) {
    /// However the pass ends, the thread is rid of it.
    struct Ends;
    impl Drop for Ends {
        fn drop(&mut self) {
            PASS.take();
        }
    }
    #[cfg(test)]
    PASSES.with_borrow_mut(|all| all.push(points.len()));
    let was = PASS.replace(Some(Pass {
        split: sheet.split,
        n: plan.circle.n,
        turns: plan.turns.clone(),
        places: points.iter().map(|p| p.0).collect(),
        free: std::array::from_fn(|generator| {
            let of = points
                .iter()
                .map(|p| sheet.free[generator].get(p.1[generator] as usize));
            of.flatten().copied().collect()
        }),
        next: tape.is_some().then_some(0),
        tape: tape.unwrap_or_default(),
        stopped: false,
    }));
    let ends = Ends;
    assert!(was.is_none(), "a pass asks for no other");
    let out = work();
    let pass = PASS.take().expect("the pass is this one");
    drop(ends);
    (out, pass)
}

/// A prime, and at each value of each free turn the number the turn is there, with its inverse.
struct Sheet {
    split: Split,
    free: [Vec<(u64, u64)>; FREE],
}

impl Sheet {
    /// The values of one turn are not those of another, which would make `sin(θ − φ)` zero at every
    /// point; and none is a small fraction, which would give `2cos θ` the value of a number that a
    /// statement may well hold.
    fn new(plan: &Plan, split: Split, values: [u64; FREE]) -> Sheet {
        /// Twice this and the few millions counted from there are below every prime.
        const FAR: u64 = 0x0E37_79B9_7F4A_7C15;
        let field = split.field;
        let value = |from: u64| {
            let z = field.small(from);
            (z, field.inverse(z))
        };
        let free = std::array::from_fn(|generator| {
            let many = if generator < plan.free {
                values[generator]
            } else {
                0
            };
            (0..many)
                .map(|i| value((generator as u64 + 1) * FAR + i))
                .collect()
        });
        Sheet { split, free }
    }
}

#[cfg(test)]
thread_local! {
    /// The points of each pass on this thread.
    static PASSES: RefCell<Vec<usize>> = const { RefCell::new(vec![]) };
}

#[cfg(test)]
#[path = "../tests/num/modular.rs"]
pub(super) mod tests;
