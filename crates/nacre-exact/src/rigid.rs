//! **A rigid map in stated numbers** — what a chain of motions does to space, written down whether
//! or not it is rational.

use super::*;
use crate::scalar::{Num, cross3};

/// **`x ↦ M·x + t` with `M` orthogonal**, every entry a [`NumDef`].
///
/// [`ChainFold`] answers in rationals or says why it cannot; this always answers, at the price that
/// what it answers with may hold cosines and lengths. Both carry the same statements to the same
/// places.
///
/// Nothing is asked of an entry: that `M` is orthogonal is known from how the map is made, so the
/// inverse is the transpose and a carried statement keeps its lengths and angles unproved.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct Rigid {
    m: [[NumDef; 3]; 3],
    t: [NumDef; 3],
    det: i8,
}

fn int(v: i128) -> NumDef {
    Num::int(v)
}

/// The matrix whose columns are `c`.
fn of_columns(c: &[[NumDef; 3]; 3]) -> [[NumDef; 3]; 3] {
    core::array::from_fn(|i| core::array::from_fn(|j| c[j][i].clone()))
}

fn unit(k: usize) -> [NumDef; 3] {
    core::array::from_fn(|i| int(i128::from(i == k)))
}

impl Rigid {
    /// A turn about an axis line — `None` where its angle has no statement ([`NumDef::cos_sin`]).
    pub fn turn(r: Rotation) -> Option<Rigid> {
        let (c, s) = NumDef::cos_sin(r.angle)?;
        let (i, j) = r.axis.plane();
        let mut m = of_columns(&core::array::from_fn(unit));
        m[i][i] = c.clone();
        m[i][j] = s.neg();
        m[j][i] = s;
        m[j][j] = c;
        let zero = core::array::from_fn(|_| int(0));
        let mut out = Rigid { m, t: zero, det: 1 };
        // p + R·(x − p)
        let p = r.pivot.map(NumDef::from);
        let turned = out.dir(&p);
        out.t = core::array::from_fn(|k| p[k].sub(&turned[k]));
        Some(out)
    }

    /// The map of a run of exact motions — `None` where its offset was lost to an overflow.
    pub fn exact(a: &AxisAffine) -> Option<Rigid> {
        let t = a.offset_q()?.map(|x| NumDef::rat(BigRat(x)));
        Some(Rigid {
            m: a.signs().map(|row| row.map(|e| int(e.into()))),
            t,
            det: a.det(),
        })
    }

    /// The map a frame states: coordinates read in it, carried to where its plane is written.
    ///
    /// Each axis is written along its primitive vector, so a frame whose directions `Rat` holds has
    /// the one statement however it was derived.
    pub fn frame(f: &WideFrame) -> Rigid {
        use num_bigint::BigInt;
        use num_integer::Integer;
        let whole = |x: BigInt| NumDef::rat(BigRat(Ratio::from_integer(x)));
        let unit = |v: &[BigInt; 3]| {
            let content = v.iter().fold(BigInt::from(0), |g, x| g.gcd(x));
            let v = v.each_ref().map(|x| whole(x / &content));
            let length = NumDef::dot(&v, &v).sqrt().expect("a sum of squares");
            v.map(|x| x.div(&length).expect("a frame's axis is not zero"))
        };
        let (u, w) = (unit(&f.u_raw), unit(&f.n));
        // The product of the two, not a third root: two lengths are all a frame is written with.
        let v = cross3(&w, &u).expect("a stated number has no width");
        let at = |x: &BigInt| NumDef::rat(BigRat(Ratio::new(x.clone(), f.origin_den.clone())));
        Rigid {
            m: of_columns(&[u, v, w]),
            t: f.origin_num.each_ref().map(at),
            det: 1,
        }
    }

    /// `outer ∘ self` — this map, then `outer`.
    pub fn then(&self, outer: &Rigid) -> Rigid {
        let column = |k: usize| core::array::from_fn(|i| self.m[i][k].clone());
        Rigid {
            m: of_columns(&core::array::from_fn(|k| outer.dir(&column(k)))),
            t: outer.point(&self.t),
            det: self.det * outer.det,
        }
    }

    /// The map undone.
    pub fn inverse(&self) -> Rigid {
        let zero = core::array::from_fn(|_| int(0));
        let mut out = Rigid {
            m: of_columns(&self.m),
            t: zero,
            det: self.det,
        };
        out.t = out.dir(&self.t).map(|x| x.neg());
        out
    }

    /// `+1` for a proper map, `−1` for one that turns the hand.
    pub fn det(&self) -> i8 {
        self.det
    }

    /// `M·d`.
    pub fn dir(&self, d: &[NumDef; 3]) -> [NumDef; 3] {
        self.m.each_ref().map(|row| NumDef::dot(row, d))
    }

    /// `M·p + t`.
    pub fn point(&self, p: &[NumDef; 3]) -> [NumDef; 3] {
        let moved = self.dir(p);
        core::array::from_fn(|i| moved[i].add(&self.t[i]))
    }

    /// **The image of the plane `c`, as its name in stated numbers** ([`stated_plane`]), and whether
    /// naming it turned it about: `−1` where the name's normal points against the carried one. `nn`
    /// is the square of `c`'s normal, which the map keeps.
    pub fn plane(&self, c: &[NumDef; 4], nn: &NumDef) -> ([NumDef; 4], i8) {
        let [a, b, e, d] = c.clone();
        let n = self.dir(&[a, b, e]);
        let d = d.sub(&NumDef::dot(&n, &self.t));
        let [a, b, e] = n;
        stated_plane([a, b, e, d], nn)
    }
}

/// **A plane's name in stated numbers** — `n·x + d = 0` times `n_f/|n|²`, `n_f` the first component
/// of the normal that is not zero, and the sign of `n_f`: `−1` where the name's normal points against
/// `n`. `nn` is `|n|²`.
///
/// Every multiple of `(n, d)` has this one name, as a value: a rational plane's is a multiple of its
/// [`PlaneName`]. Two names are compared by value, never as they are spelled. The scale is chosen for
/// what it costs: a rigid map keeps `|n|²`, so a rational plane turned any way is divided by a
/// rational, where a name led by one would divide by a number with the turn in it.
#[doc(hidden)]
pub fn stated_plane(c: [NumDef; 4], nn: &NumDef) -> ([NumDef; 4], i8) {
    let lead = c[..3].iter().find(|x| x.sign() != Orient::Zero);
    let lead = lead.expect("a plane's normal is not zero").clone();
    let scale = lead.div(nn).expect("a plane's normal is not zero");
    let turn = lead.sign().signum();
    (c.map(|x| x.mul(&scale)), turn)
}

/// The square of a [`stated_plane`]'s normal: `|n·n_f/|n|²|² = n_f²/|n|²`, which is the first component
/// of the name that is not zero.
#[doc(hidden)]
pub fn stated_plane_square(name: &[NumDef; 4]) -> &NumDef {
    let lead = name[..3].iter().find(|x| x.sign() != Orient::Zero);
    lead.expect("a plane's normal is not zero")
}

impl PlaneName {
    /// The name's coefficients as stated numbers, and the square of its normal.
    #[doc(hidden)]
    pub fn stated(&self) -> ([NumDef; 4], NumDef) {
        let c = self.coeff_ints();
        let nn = &c[0] * &c[0] + &c[1] * &c[1] + &c[2] * &c[2];
        let whole = |x: num_bigint::BigInt| NumDef::rat(BigRat(Ratio::from_integer(x)));
        (c.map(whole), whole(nn))
    }
}

#[cfg(test)]
#[path = "tests/rigid.rs"]
mod tests;
