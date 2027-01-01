//! **A point of a cylinder held as three stated coordinates** — what [`loop_parity`] asks of a
//! point two cylinders and a plane share, which no meet line of two planes carries.

use super::*;
use crate::planes::WorldNum;
use nacre_exact::cylinder_pair::{Frame, Ruling};
use nacre_exact::{Num, NumDef, Orient};

/// A point of the cylinder `def`, with the ruling it is on. Every answer is the sign of a stated
/// number, so none runs out of width.
pub(crate) struct StatedPoint<'a, N: Num = nacre_exact::Rat> {
    def: &'a nacre_exact::Cylinder<N>,
    frame: &'a Frame<N>,
    at: &'a [NumDef; 3],
    ruling: Ruling,
    height: NumDef,
}

impl<'a, N: WorldNum> StatedPoint<'a, N> {
    /// The point `at` of the cylinder `def`, whose frame is `frame`.
    pub(crate) fn new(
        def: &'a nacre_exact::Cylinder<N>,
        frame: &'a Frame<N>,
        at: &'a [NumDef; 3],
    ) -> Self {
        debug_assert_eq!(*frame, Frame::new(def), "another cylinder's frame");
        debug_assert_eq!(
            nacre_exact::cylinder_radial_side_stated(at, &def.origin(), &def.dir(), def.r2()),
            Orient::Zero,
            "the point is not on the cylinder"
        );
        let (ruling, height) = frame.ruling_of(at);
        Self {
            def,
            frame,
            at,
            ruling,
            height,
        }
    }
}

impl<N: WorldNum> OnLateral<N> for StatedPoint<'_, N> {
    /// The side of `w` the point is on, read along the axis: `sign(n·p + d) · sign(n·m)`.
    fn height(
        &self,
        def: &nacre_exact::Cylinder<N>,
        w: &[N; 4],
    ) -> Result<core::cmp::Ordering, RejectReason> {
        debug_assert!(def.same_numbers(self.def), "asked on another cylinder");
        let side = nacre_exact::plane_side_stated(w, self.at);
        match nacre_exact::dot_sign(&[w[0].clone(), w[1].clone(), w[2].clone()], &def.dir()) {
            Orient::Positive => Ok(side.into()),
            Orient::Negative => Ok((-side).into()),
            Orient::Zero => Err(RejectReason::CylinderStagesDisagree),
        }
    }

    fn along(
        &self,
        _def: &nacre_exact::Cylinder<N>,
        at: &[NumDef; 3],
    ) -> Result<core::cmp::Ordering, RejectReason> {
        Ok(self.height.cmp_value(&self.frame.ruling_of(at).1))
    }

    fn about_arc(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        arc: &ArcCarrier<N>,
        lo: NodeId,
        hi: NodeId,
    ) -> Result<ArcSpan, RejectReason> {
        debug_assert!(arc.def.same_numbers(self.def), "an arc of another cylinder");
        let ruling = |n: NodeId| -> Result<Ruling, RejectReason> {
            if let Some(at) = pair_point_at(jd, n) {
                return Ok(self.frame.ruling_of(at).0);
            }
            let (line, s) = arc_end(jd, arc, n)?;
            Ok(self.frame.ruling_of(&line.stated_at(&s)).0)
        };
        let (e_lo, e_hi) = (ruling(lo)?, ruling(hi)?);
        let ends = if lo == hi {
            ArcEnds::Closed(&e_lo)
        } else {
            ArcEnds::Open(&e_lo, &e_hi)
        };
        // The order always answers, so a missing span is an arc of none, which nothing builds.
        span_about_seam(ends, &self.ruling, |p, q| Some(p.about_seam(q)))
            .ok_or(RejectReason::CylinderStagesDisagree)
    }

    fn on_ruling_line(
        &self,
        _jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        rl: &RulingCarrier<N>,
        w: &[N; 4],
    ) -> Result<bool, RejectReason> {
        debug_assert!(def.same_numbers(self.def), "asked on another cylinder");
        Ok(nacre_exact::plane_side_stated(w, self.at) == Orient::Zero
            && nacre_exact::ruling_side_stated(w, def, self.at).signum() == rl.side)
    }

    fn about_branch(
        &self,
        _def: &nacre_exact::Cylinder<N>,
        pair: &nacre_exact::cylinder_pair::Pair<N>,
        branch: &PieceBranch,
    ) -> Result<Option<(ArcSpan, core::cmp::Ordering)>, RejectReason> {
        let span = branch.over(&self.ruling)?;
        if span == ArcSpan::Outside {
            return Ok(None);
        }
        let side = pair
            .height_beside_branch(&self.height, branch.upper, &self.ruling)
            .ok_or(RejectReason::CylinderStagesDisagree)?;
        Ok(Some((span, side)))
    }

    fn on_upright(
        &self,
        _def: &nacre_exact::Cylinder<N>,
        up: &crate::planes::Upright,
    ) -> Result<bool, RejectReason> {
        Ok(super::in_faces::upright_holds(
            up,
            &self.ruling,
            &self.height,
        ))
    }
}
