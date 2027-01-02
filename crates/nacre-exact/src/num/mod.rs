//! **A number that is stated, not computed** — [`NumDef`], an expression over rationals and the
//! cosines of rational angles with `+ − × ÷ √` and «the j-th real root of a polynomial», and the
//! one question asked of it: its sign.
//!
//! A value with a radical in it has no finite spelling in a rational, so a type that stores the
//! *value* has to refuse somewhere — a coefficient outgrows its width, or a root is rounded and
//! the rounding is then somebody's problem. `NumDef` stores the *definition* instead, the way
//! [`crate::CylinderRat`] stores an axis and a radius rather than a mesh: forming one cannot
//! overflow, and what a reader needs is derived from it when the reader asks — an exact sign
//! ([`NumDef::sign`], by the [`tower`] of its generators), an order ([`NumDef::cmp_value`]), an interval
//! at any precision ([`NumDef::hp`]), an `f64` on a named side of it ([`NumDef::lower_f64`],
//! [`NumDef::upper_f64`]) or the `f64` nearest it ([`NumDef::nearest_f64`]).
//!
//! **Which root.** `√` is the non-negative root; which of two solutions a number is, is the `+`
//! or `−` written in front of it. A root of a polynomial ([`NumDef::root_of`]) is named by its
//! place among the distinct real roots in ascending order. Either is part of the definition.
//!
//! **No `PartialEq`.** Two expressions can spell one value (`√8` and `2√2`), so `==` would have
//! to choose between two equalities and each has a name instead: the equality of values is
//! [`NumDef::cmp_value`], which asks the tower, and the equality of statements is
//! [`NumDef::same_statement`], which reads the spelling.
//!
//! **What a constructor guarantees.** [`NumDef::sqrt`] refuses a negative radicand,
//! [`NumDef::div`] a zero divisor and [`NumDef::root_of`] a root that is not there, each decided
//! exactly, so every `NumDef` is one real number. Operands that are all rational give a rational
//! leaf (a root, when the radicand is a square or the polynomial's root is rational), a radicand
//! that is zero gives the leaf zero, and a polynomial root that shows itself rational is that
//! leaf. An operation whose answer one rational leaf decides as the other operand or as zero is
//! not stated: `x + 0`, `x − 0`, `1·x` and `x/1` are `x`, `0·x` and `0/x` the leaf zero. Nothing
//! else is normalized — `x − x` stands as written, and whether an expression with radicals or
//! roots happens to be rational is the tower's question, not the spelling's.
//!
//! **Cost.** A sign compiles the expression to a fraction of two tower elements; with `k`
//! distinct radicals under it an element is `2ᵏ` integers, and a polynomial root of degree `d`
//! multiplies that by `d`. The number of generators is set by how deep the modelling operations
//! nest them, not by how much arithmetic is piled on them. A radical's sign step is a few
//! products; a root's is a remainder sequence, and one that mixes two independent roots of high
//! degree is slow. So an interval is asked first ([`realize::near_sign`]): it tells most of what is
//! not zero, each part of a statement holds its own once it is read, and what it does not tell is
//! the tower's to answer. A statement that holds the cosine of an angle ([`NumDef::cos_sin`]) is
//! asked over larger integers ([`ring`]), so after the interval it is asked in several ways, the
//! cheap ones first ([`compile::WAYS`]): most of what is zero is proved without writing the
//! statement out ([`modular`]) and without a sequence ([`conjugates`]). A thread remembers the signs
//! and the roots it worked out last by the statement they were asked of (`memo.rs`), so the price is
//! paid for a statement and not for each time it is asked.

mod compile;
mod conjugates;
mod descartes;
mod modular;
mod realize;
mod ring;
mod roots;
mod shared;
pub(crate) mod tower;

use crate::memo::{Memo, recall};
use crate::{Angle, BigRat, Orient, QuadVal, Rat};
use num_traits::{One, Signed};
use std::cell::RefCell;
use std::collections::HashSet;
use std::sync::Arc;

/// **A real number as its definition** — an expression over rationals and the cosines and sines of
/// rational angles ([`NumDef::cos_sin`]) with `+ − × ÷ √` and «the j-th real root of a polynomial»
/// ([`NumDef::root_of`]), stated and not computed.
///
/// A value with a radical in it has no finite spelling as a rational, so this stores the
/// *definition*: forming one never overflows and never rounds, and a reader derives what it
/// needs — the exact sign ([`NumDef::sign`]), the exact order of two values
/// ([`NumDef::cmp_value`]), or an `f64` ([`NumDef::nearest_f64`], [`NumDef::lower_f64`],
/// [`NumDef::upper_f64`]). `√` is the non-negative root; which of two solutions a number is, is
/// the sign written in front of it.
///
/// There is no `==`: two expressions can spell one value (`√8` and `2√2`). The equality of
/// values is [`NumDef::cmp_value`]; the equality of spellings is [`NumDef::same_statement`].
///
/// ```
/// use nacre_exact::{NumDef, Rat};
/// let two = NumDef::from(Rat::from_int(2));
/// let root = two.sqrt().expect("2 is not negative");
/// assert_eq!(root.mul(&root).cmp_value(&two), core::cmp::Ordering::Equal);
/// ```
#[derive(Clone, Debug)]
pub struct NumDef(Arc<Held>);

/// A node, and the digest of the statement it is the head of.
struct Held {
    digest: u64,
    /// Does the statement hold the cosine of an angle? It chooses the integers its sign is asked
    /// over, which is a matter of cost and not of the answer.
    turned: bool,
    /// Its interval as its sign is first asked of one (`realize::near`), read when it is first asked
    /// for: many questions are put to statements made of the same parts.
    near: std::sync::OnceLock<Option<crate::HpBounded>>,
    node: Node,
}

impl Held {
    fn of(n: Node) -> Held {
        let turned = match &n {
            Node::Rat(_) => false,
            Node::Cos(_) => true,
            Node::Add(a, b) | Node::Sub(a, b) | Node::Mul(a, b) | Node::Div(a, b) => {
                a.0.turned || b.0.turned
            }
            Node::Sqrt(a) => a.0.turned,
            Node::Root { coeffs, .. } => NumDef::any_turned(coeffs),
        };
        Held {
            digest: digest_of(&n),
            turned,
            near: std::sync::OnceLock::new(),
            node: n,
        }
    }
}

impl std::fmt::Debug for Held {
    /// The statement: the digest is read off it.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.node.fmt(f)
    }
}

/// **The digest of a statement**, from its operation and its operands' digests: two statements that
/// are the same have one digest. The converse does not hold, so equality is asked of
/// [`NumDef::same_statement`]. A root's interval is not in the statement and not in its digest.
///
/// One multiplication a word: a digest is made for every node, which is looked for by it
/// ([`shared`]).
fn digest_of(node: &Node) -> u64 {
    fn over(tag: u64, words: impl IntoIterator<Item = u64>) -> u64 {
        words.into_iter().fold(tag, |h, word| {
            (h.rotate_left(5) ^ word).wrapping_mul(0x9e37_79b9_7f4a_7c15)
        })
    }
    let two = |tag, a: &NumDef, b: &NumDef| over(tag, [a.0.digest, b.0.digest]);
    match node {
        // A leaf is in lowest terms, so one value has one spelling.
        Node::Rat(r) => {
            let (n, d) = (r.numer(), r.denom());
            let negative = u64::from(n.sign() == num_bigint::Sign::Minus);
            // Where the numerator ends is one more word: the digits alone run together.
            let ends = n.iter_u64_digits().len() as u64;
            let digits = n.iter_u64_digits().chain(d.iter_u64_digits());
            over(1, [negative, ends].into_iter().chain(digits))
        }
        Node::Cos(angle) => {
            let deg = angle.deg();
            let halves = |v: i128| [v as u64, (v >> 64) as u64];
            over(8, [deg.numer(), deg.denom()].into_iter().flat_map(halves))
        }
        Node::Add(a, b) => two(2, a, b),
        Node::Sub(a, b) => two(3, a, b),
        Node::Mul(a, b) => two(4, a, b),
        Node::Div(a, b) => two(5, a, b),
        Node::Sqrt(a) => over(6, [a.0.digest]),
        Node::Root { coeffs, index, .. } => over(
            7,
            [*index as u64]
                .into_iter()
                .chain(coeffs.iter().map(|c| c.0.digest)),
        ),
    }
}

/// **A statement as a question's key**: equal where [`NumDef::same_statement`] says so.
#[derive(Clone)]
pub(crate) struct Statement(pub(crate) NumDef);

impl std::hash::Hash for Statement {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.0.hash_statement(state);
    }
}

impl PartialEq for Statement {
    fn eq(&self, o: &Statement) -> bool {
        self.0.same_statement(&o.0)
    }
}

impl Eq for Statement {}

thread_local! {
    static SIGNS: RefCell<Memo<Statement, Orient>> = RefCell::default();
}

#[cfg(test)]
thread_local! {
    /// How many signs each way answered on this thread: the statement's interval, an element's
    /// interval at each of [`tower::RUNGS`], and the tower's recursion on an element whose intervals
    /// were asked.
    static ANSWERED: std::cell::Cell<[usize; 4]> = const { std::cell::Cell::new([0; 4]) };
}

#[cfg(test)]
thread_local! {
    /// How many values this thread has asked of polynomials read as intervals to narrow roots by.
    static ASKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Do intervals tell this thread no sign ([`untold`])?
    static UNTOLD: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// What `ask` answers where no interval tells a sign. A build of this crate's own tests asks every
/// sign an interval told of a number with no turn so too, and the two are one answer: what the tests
/// know of the integers' way is not lost to the interval that comes before it.
#[cfg(test)]
fn untold<R>(ask: impl FnOnce() -> R) -> R {
    struct Before(bool);
    impl Drop for Before {
        fn drop(&mut self) {
            UNTOLD.set(self.0);
        }
    }
    let _before = Before(UNTOLD.replace(true));
    ask()
}

#[cfg(test)]
fn answered(by: usize) {
    if UNTOLD.get() {
        return;
    }
    ANSWERED.with(|n| {
        let mut to = n.get();
        to[by] += 1;
        n.set(to);
    });
}

#[derive(Debug)]
enum Node {
    Rat(BigRat),
    /// The cosine of an angle in `(0°, 180°)` whose cosine is not rational, one a door has let in
    /// ([`NumDef::cos_sin`]).
    Cos(Angle),
    Add(NumDef, NumDef),
    Sub(NumDef, NumDef),
    Mul(NumDef, NumDef),
    Div(NumDef, NumDef),
    Sqrt(NumDef),
    /// The `index`-th distinct real root, ascending from 0, of `Σ coeffs[i]·xⁱ` — a polynomial of
    /// degree three at least in value as the constructors state one, and a root that is not zero.
    /// A root of a polynomial of degree two is a radical, and of degree one a quotient.
    ///
    /// `coeffs` and `index` are the statement. `at` is a cache of it: an open interval with
    /// rational ends, neither a root, that holds this root and no other.
    Root {
        coeffs: Box<[NumDef]>,
        index: usize,
        at: (BigRat, BigRat),
    },
}

impl From<Rat> for NumDef {
    fn from(r: Rat) -> NumDef {
        NumDef::rat(BigRat::from_rat(r))
    }
}

/// `a + b·√c`, the value a [`QuadVal`] spells.
#[doc(hidden)]
impl<N: crate::Num> From<&QuadVal<N>> for NumDef {
    fn from(q: &QuadVal<N>) -> NumDef {
        let root = (q.c().stated())
            .sqrt()
            .expect("`QuadVal::new` holds `c ≥ 0`");
        q.a().stated().add(&q.b().stated().mul(&root))
    }
}

impl NumDef {
    /// The statement whose head is `n`.
    fn node(n: Node) -> NumDef {
        shared::one_node(Held::of(n))
    }

    fn any_turned(xs: &[NumDef]) -> bool {
        xs.iter().any(|x| x.0.turned)
    }

    /// **`(cos θ, sin θ)`, exactly.** The angle is a rational number of degrees, so both are
    /// algebraic numbers, and what is built from them has an exact sign like any other statement.
    ///
    /// The angle is what is stated: `cos 30°`, `cos 330°` and `sin 120°` are one statement, and the
    /// cosines that are rational (`cos 60°`) are the rational.
    ///
    /// `None` for an angle that has a cosine and a sine but is not taken here: written out, its
    /// cosine alone would have too many terms. That is an angle whose part of a full turn
    /// is over a prime past 31, or over two different primes past 5. Every decimal number of
    /// degrees is taken, and so is `360/7`.
    ///
    /// **Cost.** Most signs are read off intervals, and most of those that are zero are proved so
    /// without writing the number out. One nearer zero than the intervals tell is written out in
    /// full, and there angles over different primes multiply: a product of the cosines of `360/7`,
    /// `360/11`, `360/13`, … degrees is quick up to five such primes and takes seconds and a
    /// gigabyte at six. Where it is zero it is quick at six too, and takes gigabytes at seven.
    /// Decimal numbers of degrees have no such prime; there it is two long angles with nothing to do
    /// with each other, `12.34569°` and `47.11117°`, that take seconds.
    ///
    /// ```
    /// use nacre_exact::{Angle, NumDef, Rat};
    /// let thirty = Angle::from_deg(Rat::from_int(30)).expect("in range");
    /// let (cos, sin) = NumDef::cos_sin(thirty).expect("a decimal angle");
    /// let int = |v| NumDef::from(Rat::from_int(v));
    /// // 2cos 30° is √3, and sin 30° is one half.
    /// let root = int(3).sqrt().expect("3 is not negative");
    /// assert_eq!(cos.mul(&int(2)).cmp_value(&root), core::cmp::Ordering::Equal);
    /// assert_eq!(sin.as_rat().and_then(|r| r.narrow()), Rat::new(1, 2));
    /// ```
    pub fn cos_sin(angle: Angle) -> Option<(NumDef, NumDef)> {
        if !crate::turn::takes(angle) {
            return None;
        }
        // sin θ = cos(θ − 90°).
        let back = angle.checked_add(Rat::from_int(-90))?;
        Some((NumDef::cos(angle)?, NumDef::cos(back)?))
    }

    /// The cosine of an angle a door lets in, as the one statement of it.
    fn cos(angle: Angle) -> Option<NumDef> {
        let half_turn = Rat::from_int(180);
        let deg = angle.deg();
        let deg = if deg > half_turn {
            Rat::from_int(360).checked_sub(deg)?
        } else {
            deg
        };
        // The rational cosines, of 0°, 60°, 90°, 120° and 180° (Niven).
        for (at, twice) in [(0, 2), (60, 1), (90, 0), (120, -1), (180, -2)] {
            if deg == Rat::from_int(at) {
                return Rat::new(twice, 2).map(NumDef::from);
            }
        }
        Some(NumDef::node(Node::Cos(Angle::from_deg(deg)?)))
    }

    /// The rational `r`.
    pub fn rat(r: BigRat) -> NumDef {
        debug_assert!(
            r.denom().is_positive() && num_integer::Integer::gcd(r.numer(), r.denom()).is_one(),
            "a leaf is in lowest terms"
        );
        NumDef::node(Node::Rat(r))
    }

    /// The rational this is, when it is stated as one — a rational leaf. A radical that an operation
    /// leaves out (`0·√2`) is not in the statement; an expression with a radical, a polynomial's
    /// root or an angle's cosine still in it answers `None` even where its value is rational
    /// (`√2·√2`).
    pub fn as_rat(&self) -> Option<&BigRat> {
        match &self.0.node {
            Node::Rat(r) => Some(r),
            _ => None,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn add(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            // A term that is nought leaves the other as it stands: no fraction is worked out.
            (Some(a), _) if a.is_zero() => o.clone(),
            (_, Some(b)) if b.is_zero() => self.clone(),
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 + &b.0)),
            _ => NumDef::node(Node::Add(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            (_, Some(b)) if b.is_zero() => self.clone(),
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 - &b.0)),
            _ => NumDef::node(Node::Sub(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            // Nought or one times a number is one of the two as it stands.
            (Some(a), _) if a.is_zero() => self.clone(),
            (_, Some(b)) if b.is_zero() => o.clone(),
            (Some(a), _) if a.0.is_one() => o.clone(),
            (_, Some(b)) if b.0.is_one() => self.clone(),
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 * &b.0)),
            _ => NumDef::node(Node::Mul(self.clone(), o.clone())),
        }
    }

    /// `−self`.
    #[allow(clippy::should_implement_trait)]
    pub fn neg(&self) -> NumDef {
        NumDef::rat(BigRat::zero()).sub(self)
    }

    /// A rational strictly between two values, the first the lower: halved down to from whole
    /// numbers past both. `None` where none on the way down fits.
    #[doc(hidden)]
    pub fn rational_between(lo: &NumDef, hi: &NumDef) -> Option<Rat> {
        use core::cmp::Ordering::{Greater, Less};
        assert!(
            lo.cmp_value(hi) == Less,
            "halving an empty interval would not end"
        );
        let against = |r: Rat, v: &NumDef| NumDef::from(r).cmp_value(v);
        let mut reach = Rat::from_int(1);
        let (mut below, mut above) = loop {
            let under = Rat::from_int(0).checked_sub(reach)?;
            if against(under, lo) == Less && against(reach, hi) == Greater {
                break (under, reach);
            }
            reach = reach.checked_add(reach)?;
        };
        loop {
            let mid = below.checked_add(above)?.checked_mul(Rat::new(1, 2)?)?;
            if against(mid, lo) != Greater {
                below = mid;
            } else if against(mid, hi) != Less {
                above = mid;
            } else {
                return Some(mid);
            }
        }
    }

    /// `self / o` — `None` when `o` is zero, decided exactly.
    #[allow(clippy::should_implement_trait)]
    pub fn div(&self, o: &NumDef) -> Option<NumDef> {
        if o.sign() == Orient::Zero {
            return None;
        }
        Some(match (self.as_rat(), o.as_rat()) {
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 / &b.0)),
            (Some(a), None) if a.is_zero() => self.clone(),
            (None, Some(b)) if b.0.is_one() => self.clone(),
            _ => NumDef::node(Node::Div(self.clone(), o.clone())),
        })
    }

    /// The non-negative root of `self` — `None` when `self` is negative, decided exactly.
    pub fn sqrt(&self) -> Option<NumDef> {
        match self.sign() {
            Orient::Negative => return None,
            Orient::Zero => return Some(NumDef::rat(BigRat::zero())),
            Orient::Positive => {}
        }
        let exact = self.as_rat().and_then(|r| crate::sqrt::exact_root(&r.0));
        Some(match exact {
            Some((n, d)) => NumDef::rat(BigRat(num_rational::Ratio::new_raw(n, d))),
            None => NumDef::node(Node::Sqrt(self.clone())),
        })
    }

    /// The sign of the value, exactly — total, whatever the expression's shape or width.
    pub fn sign(&self) -> Orient {
        match self.as_rat() {
            Some(r) => crate::big_orient(r.numer()),
            None => recall(&SIGNS, Statement(self.clone()), |s| compile::sign(&s.0)),
        }
    }

    /// `Σ aᵢ·bᵢ`.
    pub fn dot(a: &[NumDef; 3], b: &[NumDef; 3]) -> NumDef {
        a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
    }

    /// The order of two values, exactly: `Equal` is the same real number, however each is spelled.
    pub fn cmp_value(&self, o: &NumDef) -> core::cmp::Ordering {
        self.sub(o).sign().into()
    }

    /// **Are the two the same statement** — the same operations on the same operands in the same
    /// order, down to the same rationals and angles (for a root of a polynomial of degree three or more:
    /// the same coefficients as written and the same index)? This is the equality of *definitions*: `√8` and
    /// `2√2` are two statements of one value, and [`NumDef::cmp_value`] is what says so. An
    /// operation that changes nothing is in no statement, so `√2 + 0` is `√2`. A
    /// container that stores statements (a cylinder's, a sketch's) keys and compares itself by
    /// this, so two things are merged only where they are written alike.
    pub fn same_statement(&self, o: &NumDef) -> bool {
        type Seen = HashSet<(*const Held, *const Held)>;
        fn walk(a: &NumDef, b: &NumDef, seen: &mut Seen) -> bool {
            let key = (Arc::as_ptr(&a.0), Arc::as_ptr(&b.0));
            // A shared operand is met once per pair, so a statement that reuses its parts costs
            // its size and not its unfolding. A digest only turns away what differs.
            key.0 == key.1
                || a.0.digest == b.0.digest
                    && (!seen.insert(key)
                        || (a.0.node).same_operation(&b.0.node, &mut |x, y| walk(x, y, seen)))
        }
        Arc::ptr_eq(&self.0, &o.0) || walk(self, o, &mut HashSet::new())
    }

    /// The hash [`NumDef::same_statement`] agrees with: two statements that are the same feed
    /// `state` the same.
    #[doc(hidden)]
    pub fn hash_statement<H: std::hash::Hasher>(&self, state: &mut H) {
        state.write_u64(self.0.digest);
    }
}

/// **Which side of a cylinder's surface a stated point is on** — [`crate::cylinder_radial_side`]
/// for a point whose coordinates are [`NumDef`]s: negative inside the radius, zero on the
/// surface, positive outside. It is the sign of `|w|²|m|² − (w·m)² − r²|m|²` for `w = p − origin`
/// and the axis `m`, exactly.
#[doc(hidden)]
pub fn cylinder_radial_side<N: crate::Num>(
    p: &[NumDef; 3],
    origin: &[N; 3],
    dir: &[N; 3],
    r2: &N::Square,
) -> Orient {
    crate::quad::cylinder_radial_side(
        p,
        &origin.each_ref().map(N::stated),
        &dir.each_ref().map(N::stated),
        &crate::scalar::Field::stated(r2),
    )
}

/// **Which side of a plane a stated point is on**: the sign of `n·p + d` for `plane = [n, d]`,
/// exactly — [`crate::quad::plane_side`] for a point whose coordinates are [`NumDef`]s.
#[doc(hidden)]
pub fn plane_side<N: crate::Num>(plane: &[N; 4], p: &[NumDef; 3]) -> Orient {
    crate::scalar::point_side(&plane.each_ref().map(N::stated), p)
}

/// **Which of `wall`'s rulings of a cylinder a stated point is on**: the sign of
/// `(m × n)·(p − o)` — [`crate::quad::ruling_side_signed`] for a point whose coordinates are
/// [`NumDef`]s.
#[doc(hidden)]
pub fn ruling_side<N: crate::Num>(
    wall: &[N; 4],
    c: &crate::Cylinder<N>,
    p: &[NumDef; 3],
) -> Orient {
    let [n0, n1, n2, _] = wall.each_ref().map(N::stated);
    let (m, o) = (
        c.dir().each_ref().map(N::stated),
        c.origin().each_ref().map(N::stated),
    );
    let w = core::array::from_fn(|k| p[k].sub(&o[k]));
    crate::scalar::turn_sign(&m, &[n0, n1, n2], &w)
}

#[cfg(test)]
#[path = "../tests/num/def.rs"]
mod tests;

#[cfg(test)]
#[path = "../tests/num/shared.rs"]
mod shared_tests;

#[cfg(test)]
#[path = "../tests/num/turned.rs"]
mod turned_tests;
