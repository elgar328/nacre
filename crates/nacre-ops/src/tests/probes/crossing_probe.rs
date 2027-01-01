//! **Where a crossing on a ruling actually landed, realized** — the f64 twin of the name the
//! tracer minted for it.
//!
//! **It checks a name against coordinates, which is the one thing the namer cannot do.**
//! `crossing_on_ruling` builds a [`NodeId`] from exact predicates and never evaluates it; this
//! realizes the point afterwards and records its distance to all three surfaces it is supposed to
//! lie on, plus the ruling side read in f64 against the side the ring's edge carried. A fixture
//! then asserts the offsets are zero and the two sides agree.
//!
//! **It does not decide anything, and it must not.** Nothing downstream reads [`HITS`]; the
//! engine's answer is the same with this module compiled out, which is what `cfg(test)` at the
//! mount states. What it cannot see is a name that is wrong *and* whose realization is wrong the
//! same way — the twin check is independent only where the f64 road is.
//!
//! **An instrument, so the file lives in the test tree and the module does not.**
//! [`crate::arrangement`] mounts it with `#[path]` as `crossing_probe`, which is what keeps
//! `super::` here meaning that module — the file's place in the tree does not change what it
//! belongs to.

use super::{Judge, NodeId, WorkingPlane, combinatorics};
use crate::ledger::Ledger;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Hit {
    pub point: [f64; 3],
    /// Distances to the class plane, the face plane, and the cylinder's surface.
    pub off: [f64; 3],
    /// `sign((x − o) · (m̂ × n_fc))` of the realized point — the f64 twin of
    /// [`crate::combinatorics::ruling_side_signed`].
    pub side_f64: i8,
    /// The side the ring's edge carried.
    pub side: i8,
}

pub(crate) static HITS: Ledger<Hit> = Ledger::new();

pub(crate) fn record<N: crate::planes::WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    cyl: usize,
    wc: usize,
    fc: usize,
    side: i8,
    id: NodeId,
) {
    let Some(p) = combinatorics::pierce_point(jd, cyl, def, id) else {
        return;
    };
    let coeffs = |c: usize| -> Option<[f64; 4]> { jd.world_rat(c).map(|w| w.map(|x| x.to_f64())) };
    let (Some(w), Some(v)) = (coeffs(wc), coeffs(fc)) else {
        return;
    };
    let plane_off = |w: [f64; 4]| -> f64 {
        let n = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        (w[0] * p[0] + w[1] * p[1] + w[2] * p[2] + w[3]).abs() / n
    };
    let o = def.origin().map(|x| x.to_f64());
    let raw = def.dir().map(|x| x.to_f64());
    let ml = (raw[0] * raw[0] + raw[1] * raw[1] + raw[2] * raw[2]).sqrt();
    let m: [f64; 3] = core::array::from_fn(|i| raw[i] / ml);
    let d: [f64; 3] = core::array::from_fn(|i| p[i] - o[i]);
    let h = d[0] * m[0] + d[1] * m[1] + d[2] * m[2];
    let perp: [f64; 3] = core::array::from_fn(|i| d[i] - h * m[i]);
    let rho = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
    let cyl_off = (rho
        - nacre_exact::Field::stated(def.r2())
            .sqrt()
            .and_then(|r| r.nearest_f64())
            .expect("a radius an f64 says"))
    .abs();
    let c = [
        m[1] * v[2] - m[2] * v[1],
        m[2] * v[0] - m[0] * v[2],
        m[0] * v[1] - m[1] * v[0],
    ];
    let dot = c[0] * d[0] + c[1] * d[1] + c[2] * d[2];
    let side_f64 = if dot > 0.0 {
        1
    } else if dot < 0.0 {
        -1
    } else {
        0
    };
    HITS.push(Hit {
        point: p,
        off: [plane_off(w), plane_off(v), cyl_off],
        side_f64,
        side,
    });
}
