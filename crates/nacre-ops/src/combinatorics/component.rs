use super::*;
use crate::planes::WorldNum;
use nacre_exact::Num;
use nacre_geom::intersect::RingSide;
/// Whether the point named by plane triple `query` lies inside a connected component — the exact
/// 3D lift of [`point_in_ring`]. A winding-parity ray whose line `L = a ∩ b` is built from two of
/// the query's own planes (never an arbitrary direction): each crossing with a face on plane `q`
/// is the exact three-plane point `{a,b,q}`, so the whole test is on the index-plane substrate —
/// no coordinate read, no f64. Non-convex is native (parity, not a convex test).
///
/// `faces` is the component as `(plane, rings)` per face — `rings[0]` = outer, `rings[1..]` = holes.
/// Only this component's faces are summed, so testing a void's vertex against a material component
/// reads `true` iff that material's outer shell nests the void.
///
/// A ray grazing a face boundary, or an undecidable in-face containment, is abandoned for the
/// query's next plane pair. **[`Said::Abstain`], [`Said::Unformed`] or [`Said::Silent`] means every
/// pair of this query's planes was blocked**, by the strongest cause any pair met ([`WitnessTally`])
/// — `Silent` the gate's undecidedness, `Unformed` a value past the rational vessel — and this *node*
/// cannot decide the question, which is a fact about the node, not an error: the
/// callers hold other nodes to try, and "every node abstained" is *their* proposition to reject
/// (by [`WitnessTally`]'s name, raised where the retries actually run out). `Err` is reserved for the
/// judgement itself failing (`JudgeExhausted`, a ring that cannot be named, …) — those must
/// propagate, never be traded for the next node: an abstention has other nodes as its remedy,
/// a failed judgement does not, and retrying it would let a real cause masquerade as
/// "no clear ray" once every node hit it.
/// One boundary of a component's face, with a polygon's edges already derived.
///
/// **It mirrors [`crate::draft::Bound`] on purpose.** A flattened projection —
/// `Vec<Vec<RingEdge>>`, which can only spell a polygon — drops every circular and banded boundary
/// on the way in (`LocalFace::poly_rings`), and the component a ray counts is then not the
/// component. Reading the engine's own boundary vocabulary is what lets the ray count what is
/// actually there.
#[derive(Clone, Debug)]
pub(crate) enum BoundEdges<N: Num = nacre_exact::Rat> {
    /// A polygon, its edges carrying their walls (the only shape the ray counts today).
    Ring(Vec<RingEdge<N>>),
    /// A whole circle, by the cylinder whose surface it rides — a disk face's outer bound, or a
    /// bored face's hole. Boxed for the same reason [`CompSurf::Cylinder`] is.
    Circle(Box<nacre_exact::Cylinder<N>>),
    /// A lateral face's **whole** boundary as loops on the cylinder's chart — a band's two rims,
    /// a panel's ring, a chain rim, the holes — outer and holes alike in one list.
    ///
    /// One list and not «outer, then holes» because the chart is an annulus: a loop that
    /// wraps the cylinder has no inside, and a face between two chain rims is emitted as
    /// `Ring(outer)` + `inner = [the other chain]` by the region walk. What is true for every
    /// shape is the parity: a point of the cylinder is on the face iff the ray up the axis from
    /// it crosses the loops an odd number of times ([`loop_parity`]).
    Lateral(Vec<LateralLoop<N>>),
}

/// A piece of the curve the face's cylinder shares with another, as the face's cylinder reads
/// it: a closed one, which is a loop, or one between two named points of the curve, which is a
/// part of one — the parity counts crossings, and does not ask which parts are one loop.
#[derive(Clone, Debug)]
pub(crate) struct PieceLoop<N: Num = nacre_exact::Rat> {
    /// The two cylinders, the face's own first.
    pub(crate) pair: nacre_exact::cylinder_pair::Pair<N>,
    /// The branches it runs through; none where the axes are parallel.
    pub(crate) branches: Vec<PieceBranch>,
    /// Where they are, the part of a ruling it is. The parity's rays run along the axis, so none
    /// crosses it: a point is on it or it says nothing.
    pub(crate) upright: Option<crate::planes::Upright>,
}

/// One branch of a [`PieceLoop`]: over the rulings of `ends`, both included, the upper crossing with
/// the other cylinder or the lower; over every ruling where `ends` is `None`, and once round from the
/// ruling to itself where its two ends are one — no branch is over nothing.
#[derive(Clone, Debug)]
pub(crate) struct PieceBranch {
    pub(crate) upper: bool,
    pub(crate) ends: Option<[nacre_exact::cylinder_pair::Ruling; 2]>,
}

impl<N: WorldNum> PieceLoop<N> {
    pub(crate) fn of(
        crossing: &crate::planes::LateralCrossing<N>,
        piece: &crate::planes::CrossingPiece,
    ) -> Self {
        PieceLoop {
            pair: crossing.pair.clone(),
            branches: piece
                .run
                .legs()
                .iter()
                .map(|leg| PieceBranch {
                    upper: leg.branch.upper,
                    ends: leg.ends.clone(),
                })
                .collect(),
            upright: piece.run.upright().cloned(),
        }
    }
}

impl PieceBranch {
    /// Where the ruling `at` is about the branch: at most once over it, so what counts crossings counts
    /// an end the way an arc's is counted ([`ArcSpan::counts`]).
    pub(crate) fn over(
        &self,
        at: &nacre_exact::cylinder_pair::Ruling,
    ) -> Result<ArcSpan, RejectReason> {
        // The order always answers, so a missing span is an arc of none, which no branch is over.
        crate::planes::over_rulings(self.ends.as_ref(), at)
            .ok_or(RejectReason::CylinderStagesDisagree)
    }
}

/// One boundary loop of a lateral face on the cylinder's chart `(θ, z)`.
#[derive(Clone, Debug)]
pub(crate) enum LateralLoop<N: Num = nacre_exact::Rat> {
    /// A whole rim: the plane class whose section it is, a circle or an ellipse —
    /// `draft::Bound::Rim`'s plane.
    Rim(usize),
    /// A ring of arcs (on ⊥ classes) and rulings (on ∥ classes), its corners pierce names.
    Ring(Vec<RingEdge<N>>),
    /// A piece of the curve shared with another cylinder ([`crate::draft::Bound::Piece`], or a
    /// ring's [`Wall::Piece`]).
    Piece(Box<PieceLoop<N>>),
}

/// A component face's surface, as the ray needs it.
///
/// A cylinder carries its **truth**, not its class index: the crossings are solved against
/// `origin/dir/radius`, and the producer (`boolean`) is the one holding the class table. The
/// consumer should not have to look anything up — the same rule `RingEdge` states about walls.
#[derive(Clone, Debug)]
pub(crate) enum CompSurf<N: Num = nacre_exact::Rat> {
    Plane(usize),
    /// Boxed because a `CylinderRat` is four rationals wide and every *planar* face would
    /// otherwise carry that much dead space — and planar faces are nearly all of them.
    Cylinder(Box<nacre_exact::Cylinder<N>>),
}

/// One face of a component — its surface, and its boundaries.
#[derive(Clone, Debug)]
pub(crate) struct CompFace<N: Num = nacre_exact::Rat> {
    pub(crate) surf: CompSurf<N>,
    pub(crate) outer: BoundEdges<N>,
    pub(crate) inner: Vec<BoundEdges<N>>,
}

/// How a ray met one cylindrical face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CurvedHit {
    /// This many crossings lie on the **counted half** of the ray. Which half that is belongs to
    /// the caller, not here: it hands in the plane, and this counts that plane's negative side.
    /// The two roads pick opposite halves — the named one counts behind its query, the coordinate
    /// one ahead of its origin — and the parity is the same either way, so a name that said
    /// "behind" would be false for one of them.
    Counted(usize),
    /// The ray touched a boundary — tangent, on a ruling, or exactly through the query. Abandon
    /// this ray and let the caller try the next plane pair.
    Graze,
}

/// **Is a face's material there**, given a way to ask one of its bounds — inside the outer bound
/// and outside every hole.
///
/// **The combination is one rule; only the *asking* is two.** A named point answers a polygon
/// by a ring walk and a circle by its radial side; a rational one projects through a chart. Those
/// genuinely differ — the point arrives differently. But "outer and not any hole, and stop the
/// moment a bound says *on me*" is the same sentence for both roads, and a sentence written twice
/// is one that drifts (this repository's most-repeated defect).
///
/// **The hole clause is locked.** Stubbing the loop turns five tests red (measured) — among them
/// the pin standing flush in a blind round hole (`a_pin_flush_in_a_round_hole_is_one_body`), whose
/// top corners lie on the plate's top plane inside the hole: read without the hole they are inside
/// the plate's face, and the body would be refused as touching itself.
///
/// The answer is where the point is — inside the face, outside it, or **on** its boundary (on the
/// outer bound, or on a hole's) — and `None` where a bound could not tell. On the outer bound or
/// outside it the holes are not asked: they cannot change that answer, and asking one can fail.
pub(super) fn material_of<N: WorldNum>(
    f: &CompFace<N>,
    mut ask: impl FnMut(&BoundEdges<N>) -> Result<Option<RingSide>, BoolError>,
) -> Result<Option<RingSide>, BoolError> {
    match ask(&f.outer)? {
        Some(RingSide::Inside) => {}
        other => return Ok(other),
    }
    for hole in &f.inner {
        match ask(hole)? {
            Some(RingSide::Inside) => return Ok(Some(RingSide::Outside)),
            Some(RingSide::Outside) => {}
            other => return Ok(other),
        }
    }
    Ok(Some(RingSide::Inside))
}

/// **Inside or outside, and nothing else** — what the component's probes count by: a point on a
/// face's boundary is no answer to «how deep is this nested», and neither is a bound that could
/// not tell.
pub(super) fn decided(side: Option<RingSide>) -> Option<bool> {
    match side? {
        RingSide::Inside => Some(true),
        RingSide::Outside => Some(false),
        RingSide::OnBoundary => None,
    }
}

/// **A component's probe** — a point to ask "how deep is this component nested" from.
///
/// The variants are *descriptions of a point*, not policies: a three-plane name is
/// exact without coordinates at all (so it survives a rotated class, where no rational coordinate
/// exists), rational coordinates are what a component describes when **none of its faces
/// carries a vertex** — a lone cylinder's boundary is two disks and a band — and a crossing of a
/// line with a cylinder is what a side face describes, where there is no disk either
/// ([`lateral_probes`]).
///
/// **Each is a point *on* the component's boundary**, which is what makes their depths
/// comparable: a named probe is a face vertex, [`coord_probes`] takes a cap disk's
/// **centre**, which lies on that face, and [`lateral_probes`] a point inside a side face. An *interior* witness — the axis midpoint, say — would
/// also answer containment, but it is a different kind of point and could be separated from the
/// boundary by another component's wall.
pub(crate) enum Probe<N: Num = nacre_exact::Rat> {
    Named([usize; 3]),
    Coord { p: [N; 3], dir: [N; 3] },
    Root(Box<RootRay<N>>),
}

/// A point of a cylinder and the ray it is asked along: the line two rational planes share, from
/// one of the line's two crossings with the cylinder on. The point has no rational coordinates in
/// general; its place on the line is one radical.
#[derive(Clone, Debug)]
pub(crate) struct RootRay<N: Num = nacre_exact::Rat> {
    pub(crate) walls: [[N; 4]; 2],
    /// The meet of `walls`, and where on it the ray starts.
    pub(crate) line: nacre_exact::quad::MeetLine<N>,
    pub(crate) from: nacre_exact::quad::QuadVal<N>,
}

/// **Is this probe inside the component?** — the one door in front of the roads.
/// [`Said::In`]/[`Said::Out`] decide; [`Said::Abstain`], [`Said::Unformed`] and [`Said::Silent`]
/// are this probe's circumstance, and the next probe is their remedy.
pub(crate) fn probe_in_component<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    probe: &Probe<N>,
    faces: &[CompFace<N>],
) -> Result<Said, BoolError> {
    match probe {
        Probe::Named(x) => point_in_component(jd, cyls, *x, faces),
        Probe::Coord { p, dir } => point_in_faces_rat(jd, cyls, p, dir, faces),
        Probe::Root(ray) => root_in_faces(jd, cyls, ray, faces),
    }
}
