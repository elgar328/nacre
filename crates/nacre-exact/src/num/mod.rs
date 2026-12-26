//! **A number that is stated, not computed** — [`NumDef`], an expression over rationals with
//! `+ − × ÷ √` and «the j-th real root of a polynomial», and the one question asked of it: its
//! sign.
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
//! products; a root's is a remainder sequence, and a sign that mixes two independent roots of
//! high degree is slow — the answer stays exact.

mod compile;
mod realize;
mod roots;
pub(crate) mod tower;

use crate::{BigRat, Orient, QuadVal, Rat};
use num_traits::One;
use std::sync::Arc;

/// **A real number as its definition** — an expression over rationals with `+ − × ÷ √` and
/// «the j-th real root of a polynomial» ([`NumDef::root_of`]), stated and not computed.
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
pub struct NumDef(Arc<Node>);

#[derive(Debug)]
enum Node {
    Rat(BigRat),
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
impl From<&QuadVal> for NumDef {
    fn from(q: &QuadVal) -> NumDef {
        let root = NumDef::from(q.c())
            .sqrt()
            .expect("`QuadVal::new` holds `c ≥ 0`");
        NumDef::from(q.a()).add(&NumDef::from(q.b()).mul(&root))
    }
}

impl NumDef {
    fn node(n: Node) -> NumDef {
        NumDef(Arc::new(n))
    }

    /// The rational `r`.
    pub fn rat(r: BigRat) -> NumDef {
        NumDef::node(Node::Rat(r))
    }

    /// The rational this is, when it is stated as one — a leaf. A radical that an operation leaves
    /// out (`0·√2`) is not in the statement; an expression with one still in it answers `None` even
    /// where its value is rational (`√2·√2`).
    pub fn as_rat(&self) -> Option<&BigRat> {
        match &*self.0 {
            Node::Rat(r) => Some(r),
            _ => None,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn add(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 + &b.0)),
            (Some(a), None) if a.is_zero() => o.clone(),
            (None, Some(b)) if b.is_zero() => self.clone(),
            _ => NumDef::node(Node::Add(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 - &b.0)),
            (None, Some(b)) if b.is_zero() => self.clone(),
            _ => NumDef::node(Node::Sub(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(&self, o: &NumDef) -> NumDef {
        match (self.as_rat(), o.as_rat()) {
            (Some(a), Some(b)) => NumDef::rat(BigRat(&a.0 * &b.0)),
            (Some(a), None) if a.is_zero() => self.clone(),
            (None, Some(b)) if b.is_zero() => o.clone(),
            (Some(a), None) if a.0.is_one() => o.clone(),
            (None, Some(b)) if b.0.is_one() => self.clone(),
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
            None => compile::sign(self),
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
    /// order, down to the same rational leaves (for a root of a polynomial of degree three or more:
    /// the same coefficients as written and the same index)? This is the equality of *definitions*: `√8` and
    /// `2√2` are two statements of one value, and [`NumDef::cmp_value`] is what says so. An
    /// operation that changes nothing is in no statement, so `√2 + 0` is `√2`. A
    /// container that stores statements (a cylinder's, a sketch's) keys and compares itself by
    /// this, so two things are merged only where they are written alike.
    pub fn same_statement(&self, o: &NumDef) -> bool {
        fn walk(
            a: &NumDef,
            b: &NumDef,
            seen: &mut std::collections::HashSet<(*const Node, *const Node)>,
        ) -> bool {
            let key = (Arc::as_ptr(&a.0), Arc::as_ptr(&b.0));
            // A shared operand is met once per pair, so a statement that reuses its parts costs
            // its size and not its unfolding.
            if key.0 == key.1 || !seen.insert(key) {
                return true;
            }
            match (&*a.0, &*b.0) {
                (Node::Rat(x), Node::Rat(y)) => x == y,
                (Node::Add(a0, a1), Node::Add(b0, b1))
                | (Node::Sub(a0, a1), Node::Sub(b0, b1))
                | (Node::Mul(a0, a1), Node::Mul(b0, b1))
                | (Node::Div(a0, a1), Node::Div(b0, b1)) => {
                    walk(a0, b0, seen) && walk(a1, b1, seen)
                }
                (Node::Sqrt(a0), Node::Sqrt(b0)) => walk(a0, b0, seen),
                (
                    Node::Root {
                        coeffs: ac,
                        index: ai,
                        ..
                    },
                    Node::Root {
                        coeffs: bc,
                        index: bi,
                        ..
                    },
                ) => {
                    ai == bi
                        && ac.len() == bc.len()
                        && ac.iter().zip(bc.iter()).all(|(x, y)| walk(x, y, seen))
                }
                _ => false,
            }
        }
        walk(self, o, &mut std::collections::HashSet::new())
    }

    /// The hash [`NumDef::same_statement`] agrees with: two statements that are the same feed
    /// `state` the same.
    #[doc(hidden)]
    pub fn hash_statement<H: std::hash::Hasher>(&self, state: &mut H) {
        use std::hash::{Hash, Hasher};
        fn digest(e: &NumDef, memo: &mut std::collections::HashMap<*const Node, u64>) -> u64 {
            let key = Arc::as_ptr(&e.0);
            if let Some(&d) = memo.get(&key) {
                return d;
            }
            let mut h = std::collections::hash_map::DefaultHasher::new();
            let mut two =
                |tag: u8,
                 a: &NumDef,
                 b: &NumDef,
                 h: &mut std::collections::hash_map::DefaultHasher| {
                    tag.hash(h);
                    digest(a, memo).hash(h);
                    digest(b, memo).hash(h);
                };
            match &*e.0 {
                Node::Rat(r) => {
                    0u8.hash(&mut h);
                    r.hash(&mut h);
                }
                Node::Add(a, b) => two(1, a, b, &mut h),
                Node::Sub(a, b) => two(2, a, b, &mut h),
                Node::Mul(a, b) => two(3, a, b, &mut h),
                Node::Div(a, b) => two(4, a, b, &mut h),
                Node::Sqrt(a) => {
                    5u8.hash(&mut h);
                    digest(a, memo).hash(&mut h);
                }
                Node::Root { coeffs, index, .. } => {
                    6u8.hash(&mut h);
                    index.hash(&mut h);
                    coeffs.len().hash(&mut h);
                    for c in coeffs.iter() {
                        digest(c, memo).hash(&mut h);
                    }
                }
            }
            let d = h.finish();
            memo.insert(key, d);
            d
        }
        digest(self, &mut std::collections::HashMap::new()).hash(state);
    }
}

/// **Which side of a cylinder's surface a stated point is on** — [`crate::cylinder_radial_side`]
/// for a point whose coordinates are [`NumDef`]s: negative inside the radius, zero on the
/// surface, positive outside. It is the sign of `|w|²|m|² − (w·m)² − r²|m|²` for `w = p − origin`
/// and the axis `m`, exactly.
#[doc(hidden)]
pub fn cylinder_radial_side(
    p: &[NumDef; 3],
    origin: &[Rat; 3],
    dir: &[Rat; 3],
    r2: &BigRat,
) -> Orient {
    let m = dir.map(NumDef::from);
    let w: [NumDef; 3] = core::array::from_fn(|k| p[k].sub(&NumDef::from(origin[k])));
    let (ww, mm, wm) = (
        NumDef::dot(&w, &w),
        NumDef::dot(&m, &m),
        NumDef::dot(&w, &m),
    );
    ww.mul(&mm)
        .sub(&wm.mul(&wm))
        .sub(&NumDef::rat(r2.clone()).mul(&mm))
        .sign()
}

/// **Which side of a plane a stated point is on**: the sign of `n·p + d` for `plane = [n, d]`,
/// exactly — [`crate::quad::plane_side`] for a point whose coordinates are [`NumDef`]s.
#[doc(hidden)]
pub fn plane_side(plane: &[Rat; 4], p: &[NumDef; 3]) -> Orient {
    let [a, b, c, d] = plane.map(NumDef::from);
    NumDef::dot(&[a, b, c], p).add(&d).sign()
}

/// **Which of `wall`'s rulings of a cylinder a stated point is on**: the sign of
/// `(m × n)·(p − o)` — [`crate::quad::ruling_side_signed`] for a point whose coordinates are
/// [`NumDef`]s.
#[doc(hidden)]
pub fn ruling_side(wall: &[Rat; 4], c: &crate::CylinderRat, p: &[NumDef; 3]) -> Orient {
    let [n0, n1, n2, _] = wall.map(NumDef::from);
    let ([m0, m1, m2], o) = (c.dir().map(NumDef::from), c.origin());
    let minor = |a: &NumDef, b: &NumDef, c: &NumDef, d: &NumDef| a.mul(b).sub(&c.mul(d));
    let across = [
        minor(&m1, &n2, &m2, &n1),
        minor(&m2, &n0, &m0, &n2),
        minor(&m0, &n1, &m1, &n0),
    ];
    let w: [NumDef; 3] = core::array::from_fn(|k| p[k].sub(&NumDef::from(o[k])));
    NumDef::dot(&across, &w).sign()
}

#[cfg(test)]
#[path = "../tests/num/def.rs"]
mod tests;
