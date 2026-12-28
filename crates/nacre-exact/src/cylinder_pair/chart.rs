//! **The first cylinder's chart**: its frame ([`Frame`]), its rulings ([`Ruling`]) in the order
//! they stand about the axis, and the ruling a point is on.
//!
//! **A ruling carries the interval it was read to.** Two points of different planes state their
//! rulings over different roots, and the exact sign of a difference of the two is a sign over
//! both; nearly every such sign is decided by 32 bits. The reading belongs to the ruling and not
//! to the comparison: it is most of the cost, and a sweep about the axis asks one ruling many
//! times.

use super::{Q, V3, comb, cross, dot, q, rat_leaf};
use crate::memo::{Memo, recall};
use crate::num::Statement;
use crate::quad::{SeamClass, seam_class};
use crate::{CylinderRat, HpBounded, NumDef, Orient, Rat};
use core::cmp::Ordering;
use num_bigint::BigInt;
use num_traits::{One, Zero};
use std::cell::RefCell;
use std::sync::{Arc, OnceLock};

/// The bits a ruling's place is read to before a sign is asked exactly.
const NEAR_BITS: usize = 32;

/// The bits the arithmetic over two readings is done at.
pub(super) const NEAR_WORK_BITS: usize = 64;

/// **A ruling of the first cylinder**, by the place it crosses the frame's `z = 0`: the point
/// `O + a·e₁ + b·e₂`, with `E₁a² + E₂b² = r²`.
#[derive(Clone, Debug)]
pub struct Ruling {
    a: NumDef,
    b: NumDef,
    /// `a` and `b` as intervals, read when a sign is first asked and shared by the clones;
    /// `None` where they cannot be read, and every sign is then asked exactly.
    near: Arc<OnceLock<Option<[HpBounded; 2]>>>,
}

impl Ruling {
    pub(super) fn new(a: NumDef, b: NumDef) -> Ruling {
        Ruling {
            a,
            b,
            near: Arc::default(),
        }
    }

    pub(super) fn a(&self) -> &NumDef {
        &self.a
    }

    pub(super) fn b(&self) -> &NumDef {
        &self.b
    }

    /// Read rulings and a height on each in one walk, and give the heights' readings — `None`
    /// where the list cannot be read. The points of one plane are stated over the roots of one
    /// polynomial, narrowed once here and once a ruling by [`Ruling::near`].
    pub(super) fn read_together(points: &[(Ruling, NumDef)]) -> Option<Vec<HpBounded>> {
        let places: Vec<NumDef> = points
            .iter()
            .flat_map(|(ruling, z)| [ruling.a.clone(), ruling.b.clone(), z.clone()])
            .collect();
        let read = NumDef::hp_all(&places, NEAR_BITS)?;
        let mut heights = Vec::with_capacity(points.len());
        for ((ruling, _), near) in points.iter().zip(read.as_chunks::<3>().0) {
            // A ruling already read keeps its reading.
            let _ = ruling.near.set(Some([near[0].clone(), near[1].clone()]));
            heights.push(near[2].clone());
        }
        Some(heights)
    }

    pub(super) fn near(&self) -> Option<&[HpBounded; 2]> {
        self.near
            .get_or_init(|| {
                NumDef::hp_all(&[self.a.clone(), self.b.clone()], NEAR_BITS)?
                    .try_into()
                    .ok()
            })
            .as_ref()
    }

    /// The same ruling with nothing read, so that every sign is asked exactly.
    #[cfg(test)]
    pub(super) fn unread(&self) -> Ruling {
        Ruling {
            a: self.a.clone(),
            b: self.b.clone(),
            near: Arc::new(OnceLock::from(None)),
        }
    }

    /// Where about the axis it is: the seam, one of the two open halves, or the ruling opposite.
    fn class(&self) -> SeamClass {
        let sign = |k: usize, x: &NumDef| {
            let read = self.near().and_then(|near| near[k].sign());
            read.map_or_else(|| x.sign(), Orient::from_positive)
        };
        seam_class(sign(1, &self.b), sign(0, &self.a)).expect("a ruling is off the axis")
    }

    /// Is this ruling's `a` above the other's — `None` where the two readings do not say.
    pub(super) fn apart(&self, other: &Ruling) -> Option<bool> {
        let (p, q) = self.near().zip(other.near())?;
        p[0].sub(&q[0], NEAR_WORK_BITS).sign()
    }

    fn cmp_a(&self, other: &Ruling) -> Ordering {
        self.apart(other).map_or_else(
            || self.a.cmp_value(&other.a),
            |above| Orient::from_positive(above).into(),
        )
    }

    /// **The order of two rulings of one cylinder about its axis**, the seam first, right-handed
    /// about the stated axis direction. `Equal` is one ruling, however each is spelled. Exact and
    /// total, whatever states the two.
    ///
    /// The angle is asked of nothing but the class and `a`: from the seam round to the ruling
    /// opposite `a` falls, and from there back to the seam it rises.
    pub fn about_seam(&self, other: &Ruling) -> Ordering {
        let (class, class_o) = (self.class(), other.class());
        class.cmp(&class_o).then_with(|| match class {
            SeamClass::Upper => other.cmp_a(self),
            SeamClass::Lower => self.cmp_a(other),
            SeamClass::Seam | SeamClass::Pi => Ordering::Equal,
        })
    }
}

/// **The frame of a cylinder**: its origin `o` and axis `m`, `e₁` the part of its `ref_dir` across
/// the axis and `e₂ = m × e₁`, as the module doc has them. All of it is rational.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Frame {
    pub(super) o: V3,
    pub(super) m: V3,
    pub(super) e1: V3,
    pub(super) e2: V3,
    /// `E₁` and `E₂`.
    pub(super) ee1: Q,
    pub(super) ee2: Q,
    /// The squared radius.
    pub(super) r2: Q,
}

/// A stated point of a frame's cylinder — what [`Frame::ruling_of`] is asked of.
#[derive(PartialEq, Eq)]
struct PointOn {
    frame: Frame,
    at: [Statement; 3],
}

impl core::hash::Hash for PointOn {
    /// Of the point alone: one boolean has few cylinders and many points. The equality reads the
    /// frame too.
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.at.hash(state);
    }
}

impl Frame {
    pub fn new(c: &CylinderRat) -> Frame {
        let (o, m, f) = (c.origin().map(q), c.dir().map(q), c.ref_dir().map(q));
        let e1 = comb(&dot(&m, &m), &f, &dot(&f, &m), &m);
        let e2 = cross(&m, &e1);
        Frame {
            ee1: dot(&e1, &e1),
            ee2: dot(&e2, &e2),
            r2: c.r2().0.clone(),
            o,
            m,
            e1,
            e2,
        }
    }

    /// The point `O + a·e₁ + b·e₂ + z·m`.
    pub fn point(&self, at: &Ruling, z: &NumDef) -> [NumDef; 3] {
        core::array::from_fn(|i| {
            rat_leaf(&self.o[i])
                .add(&rat_leaf(&self.e1[i]).mul(&at.a))
                .add(&rat_leaf(&self.e2[i]).mul(&at.b))
                .add(&rat_leaf(&self.m[i]).mul(z))
        })
    }

    /// `plane` over the frame: `p₀ + p₁a + p₂b + p₃z = 0`.
    pub(super) fn plane(&self, plane: &[Rat; 4]) -> [Q; 4] {
        let [n0, n1, n2, d] = plane.map(q);
        let n = [n0, n1, n2];
        [
            dot(&n, &self.o) + d,
            dot(&n, &self.e1),
            dot(&n, &self.e2),
            dot(&n, &self.m),
        ]
    }

    /// **The ruling a stated point of the cylinder is on, and the point's height along the axis**
    /// — `z` of the frame, in lengths of the stated axis direction. The point is on the cylinder.
    pub fn ruling_of(&self, p: &[NumDef; 3]) -> (Ruling, NumDef) {
        thread_local! {
            static RULINGS: RefCell<Memo<PointOn, (Ruling, NumDef)>> = RefCell::default();
        }
        let question = PointOn {
            frame: self.clone(),
            at: p.clone().map(Statement),
        };
        recall(&RULINGS, question, |PointOn { frame, at }| {
            frame.ruling_of_uncached(&at.each_ref().map(|x| &x.0))
        })
    }

    fn ruling_of_uncached(&self, p: &[&NumDef; 3]) -> (Ruling, NumDef) {
        let w: [NumDef; 3] = core::array::from_fn(|k| p[k].sub(&rat_leaf(&self.o[k])));
        let along = |v: &V3, square: &Q| {
            (0..3).fold(rat_leaf(&Q::zero()), |sum, k| {
                sum.add(&rat_leaf(&(&v[k] / square)).mul(&w[k]))
            })
        };
        (
            Ruling::new(along(&self.e1, &self.ee1), along(&self.e2, &self.ee2)),
            along(&self.m, &dot(&self.m, &self.m)),
        )
    }

    /// `a` of the seam ruling; the ruling opposite has its negative.
    fn rim(&self) -> NumDef {
        rat_leaf(&(&self.r2 / &self.ee1))
            .sqrt()
            .expect("a positive rational has a root")
    }

    pub(super) fn seam(&self) -> Ruling {
        Ruling::new(self.rim(), rat_leaf(&Q::zero()))
    }

    /// The plane along the axis that holds `at`, square to the first of the frame's axes — so it
    /// holds the ruling's mirror in that axis too. `None` where `a` is not stated as a rational
    /// ([`Frame::ruling_between`] states it so) or a coefficient does not fit.
    pub fn wall_of(&self, at: &Ruling) -> Option<[Rat; 4]> {
        let d = -(dot(&self.e1, &self.o) + &at.a.as_rat()?.0 * &self.ee1);
        let [x, y, z] = &self.e1;
        let fit = |v: &Q| crate::BigRat(v.clone()).narrow();
        Some([fit(x)?, fit(y)?, fit(z)?, fit(&d)?])
    }

    /// The height at which `plane` cuts the ruling, along the axis from its origin in lengths of its
    /// stated direction. `None` for a plane along the axis.
    pub fn height_of(&self, plane: &[Rat; 4], at: &Ruling) -> Option<NumDef> {
        let [p0, pa, pb, pz] = self.plane(plane);
        if pz.is_zero() {
            return None;
        }
        let over = |p: Q| rat_leaf(&(-p / &pz));
        Some(over(p0).add(&over(pa).mul(&at.a)).add(&over(pb).mul(&at.b)))
    }

    /// **A ruling strictly between two**, going about the axis from the first to the second —
    /// all the way round but for the one ruling where the two are one, and any ruling at all
    /// where `ends` is `None`. Its `a` is rational and its `b` one radical, whatever the ends
    /// are stated over: a cylinder need not have a ruling rational in both.
    ///
    /// Just past the first end is an open half, and the first end is where that half starts or a
    /// ruling in it. So the search is on that half alone, for `a` from there to the second end
    /// where that is further on in the same half, else to the end of the half.
    pub fn ruling_between(&self, ends: Option<[&Ruling; 2]>) -> Ruling {
        let rim = self.rim();
        let (upper, from, to) = match ends {
            None => (true, rim.clone(), rim.neg()),
            Some([from, to]) => {
                let upper = matches!(from.class(), SeamClass::Seam | SeamClass::Upper);
                let half = if upper {
                    SeamClass::Upper
                } else {
                    SeamClass::Lower
                };
                let end = if to.class() == half && from.about_seam(to) == Ordering::Less {
                    to.a.clone()
                } else if upper {
                    rim.neg()
                } else {
                    rim
                };
                (upper, from.a.clone(), end)
            }
        };
        let (floor, ceiling) = if upper { (to, from) } else { (from, to) };
        debug_assert!(
            floor.cmp_value(&ceiling) == Ordering::Less,
            "halving an empty interval would not end"
        );
        // Past the rim: `x ≤ 1 + x²`.
        let reach = Q::one() + &self.r2 / &self.ee1;
        let (mut low, mut high) = (-&reach, reach);
        let two = Q::from_integer(BigInt::from(2));
        loop {
            let middle = (&low + &high) / &two;
            let a = rat_leaf(&middle);
            if a.cmp_value(&floor) != Ordering::Greater {
                low = middle;
            } else if a.cmp_value(&ceiling) != Ordering::Less {
                high = middle;
            } else {
                let b = rat_leaf(&((&self.r2 - &self.ee1 * &middle * &middle) / &self.ee2))
                    .sqrt()
                    .expect("inside the rim");
                return Ruling::new(a, if upper { b } else { b.neg() });
            }
        }
    }
}
