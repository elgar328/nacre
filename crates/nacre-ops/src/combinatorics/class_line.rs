use super::*;
use crate::planes::WorldNum;
use nacre_exact::Num;

/// **What carries a ring edge, as reading a planar face's ring against a class line needs it** —
/// one view of the two ring forms the engine holds: the tracer's [`Wall`]s and a [`RingEdge`]'s
/// [`Carrier`]. A carrier cannot become a wall (an [`ArcCarrier`] keeps no plane), so the view is
/// its own type and each form converts into it here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LineCarrier {
    /// A straight edge on the face's plane and this wall class.
    Plane(usize),
    /// An arc of cylinder `cyl`, travelled counter-clockwise about its axis when `ccw`.
    Arc { cyl: usize, ccw: bool },
    /// A ruling of cylinder `cyl`: `side` names which of `plane`'s two, measured against `plane`.
    Ruling { cyl: usize, side: i8, plane: usize },
}

impl From<Wall> for LineCarrier {
    #[inline]
    fn from(w: Wall) -> Self {
        match w {
            Wall::Plane(p) => LineCarrier::Plane(p),
            Wall::Arc { cyl, ccw, .. } => LineCarrier::Arc { cyl, ccw },
            Wall::Ruling {
                cyl, side, plane, ..
            } => LineCarrier::Ruling { cyl, side, plane },
            Wall::Piece { .. } => unreachable!("a plane face's ring has no edge on two cylinders"),
        }
    }
}

impl<N: WorldNum> From<&Carrier<N>> for LineCarrier {
    #[inline]
    fn from(c: &Carrier<N>) -> Self {
        match c {
            Carrier::Plane { wall, .. } => LineCarrier::Plane(*wall),
            Carrier::Arc(a) => LineCarrier::Arc {
                cyl: a.cyl,
                ccw: a.ccw,
            },
            Carrier::Ruling(r) => LineCarrier::Ruling {
                cyl: r.cyl,
                side: r.side,
                plane: r.plane,
            },
        }
    }
}

/// **Why a crossing the walk counted has no point** — [`ClassLine::crossing`]'s refusal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CrossingUnread {
    /// The line could not reckon it: an arc's roots past the exact solve or the intervals, a
    /// ruling's crossing too wide or undecided, a cylinder missing from the table — the failures
    /// the walk answers [`RingWalk::Unnameable`] for when it is a count it cannot read.
    Unread,
    /// The ring contradicts the walk or its producer: a root the walk counted that the arc's list
    /// does not hold, a ruling crossing the classes prove absent, a ruling on a plane face measured
    /// against another plane than the face's.
    Mismatch,
}

impl CrossingUnread {
    /// The refusal a road that names crossings raises: what the line could not reckon under the
    /// walk's own name for it (`PierceVertexUnnamed`), a contradiction as names that do not chain
    /// (`RingNaming`).
    pub(crate) fn reason(self) -> RejectReason {
        match self {
            CrossingUnread::Unread => RejectReason::PierceVertexUnnamed,
            CrossingUnread::Mismatch => RejectReason::RingNaming,
        }
    }
}

/// **A planar face's ring read against the class line `face ∩ cut`** — the one rule for where
/// that line meets the ring and what it meets there, read by every road that walks a plane face's
/// ring along a line: the tracer (`trace_transversal_face`), the ray caster ([`every_ray`]) and the
/// self-touch chord test ([`segment_meets_face`]). Each brings the whole cylinder table: on a class
/// with a world statement a pierce corner is sided and an arc's crossings and departure are solved
/// exactly, on one the gate passed silent they come from its record ([`side_of`],
/// [`arc_crossings_of`]). What a road does with a feature stays its own: the order it handles runs
/// and crossings in, the names it records, the words it refuses in.
///
/// The meet is a **line**, so a straight edge between two nodes on it lies on it, and an arc leaves
/// it to the side its tangent points, or along it to its centre's side ([`arc_departure`]). An arc
/// whose ends cannot say how
/// often it crosses is asked ([`arc_crossings_of`]), and the same list names the crossings the walk
/// counted. A crossing is named by what carries its edge: a plane wall pins it on the line; on an
/// arc it is the `nth` root the arc strictly contains, on a ruling the root that ruling is
/// ([`crossing_on_ruling`]) — pierce points of the line's own pair either way.
///
/// **Read lazily.** A road walks the ring first and names a crossing only when it reaches it,
/// after the runs it handles before (a ray skips itself on an unnameable run end; the tracer records
/// a fourth plane through a run's node). Naming every crossing up front would change which refusal
/// comes first.
///
/// An arc's crossings are solved once per edge ([`ArcRootsOnce`]).
pub(crate) struct ClassLine<'a, C, N: Num = nacre_exact::Rat> {
    jd: &'a Judge<'a, WorkingPlane<N>>,
    cyls: &'a [crate::planes::WorkingCyl<N>],
    /// The face's own plane class.
    face: usize,
    /// The class that cuts it along the line. Named apart from `face` because the primitives
    /// take the pair as `(cut, face)` and a swap would be silent.
    cut: usize,
    nodes: &'a [NodeId],
    carrier: C,
    arcs: ArcRootsOnce,
}

/// **Where a ring's arcs cross a line, solved once per edge**, so the count a ring walk read and the
/// point a road then names cannot disagree. The walk asks an edge only where its ends cannot say,
/// with the end on the line where there is one (that end's own root is not counted), and every later
/// ask takes that answer; an edge the walk did not ask (ends on opposite sides) is solved on naming,
/// with no end on the line. Nothing is allocated until an edge is asked — most rings a ray walks
/// carry no arc, and a ray builds one reading per line it casts.
#[derive(Default)]
pub(crate) struct ArcRootsOnce(std::cell::RefCell<Vec<Option<Option<Vec<NodeId>>>>>);

impl ArcRootsOnce {
    /// Edge `i` of a ring of `n`: the first answer, or `solve`'s if this is the first ask.
    #[inline]
    pub(crate) fn of(
        &self,
        i: usize,
        n: usize,
        solve: impl FnOnce() -> Option<Vec<NodeId>>,
    ) -> Option<Vec<NodeId>> {
        if let Some(Some(got)) = self.0.borrow().get(i) {
            return got.clone();
        }
        let got = solve();
        let mut asked = self.0.borrow_mut();
        if asked.is_empty() {
            asked.resize(n, None);
        }
        asked[i] = Some(got.clone());
        got
    }
}

impl<'a, C: Fn(usize) -> LineCarrier, N: WorldNum> ClassLine<'a, C, N> {
    /// The ring `nodes` (edge `i` from node `i` to node `i + 1`, carried by `carrier(i)`) on plane
    /// `face`, against the line `face ∩ cut`, with the cylinder table `cyls`.
    pub(crate) fn new(
        jd: &'a Judge<'a, WorkingPlane<N>>,
        cyls: &'a [crate::planes::WorkingCyl<N>],
        face: usize,
        cut: usize,
        nodes: &'a [NodeId],
        carrier: C,
    ) -> Self {
        ClassLine {
            jd,
            cyls,
            face,
            cut,
            nodes,
            carrier,
            arcs: ArcRootsOnce::default(),
        }
    }

    /// Where the ring meets the line — [`ring_against_plane`] with this reading's two answers.
    #[inline]
    pub(crate) fn walk(&self) -> RingWalk {
        ring_against_plane(
            self.jd,
            self.cyls,
            self.nodes,
            self.cut,
            |i| match (self.carrier)(i) {
                LineCarrier::Arc { cyl, ccw } => arc_departure(
                    self.jd,
                    self.cyls,
                    self.nodes[i],
                    self.face,
                    self.cut,
                    cyl,
                    ccw,
                ),
                LineCarrier::Plane(_) | LineCarrier::Ruling { .. } => Some(EdgeMeet::On),
            },
            |i, on_end| {
                self.arc_roots(i, on_end)
                    .and_then(|roots| u8::try_from(roots.len()).ok())
            },
        )
    }

    /// The point where the walk's `Crossing { edge, nth }` lies on the line, or why it has no exact
    /// name ([`CrossingUnread`]).
    #[inline]
    pub(crate) fn crossing(&self, edge: usize, nth: u8) -> Result<PointOn, CrossingUnread> {
        match (self.carrier)(edge) {
            LineCarrier::Plane(wall) => Ok(PointOn::Class(wall)),
            LineCarrier::Arc { .. } => self
                .arc_roots(edge, None)
                .ok_or(CrossingUnread::Unread)?
                .get(usize::from(nth))
                .copied()
                .map(PointOn::Pierce)
                .ok_or(CrossingUnread::Mismatch),
            // `side` reads only against the plane it was measured on — on a plane face's ring,
            // the face's own.
            LineCarrier::Ruling { cyl, side, plane } if plane == self.face => crossing_on_ruling(
                self.jd,
                &self.cyls.get(cyl).ok_or(CrossingUnread::Unread)?.def,
                self.cut,
                self.face,
                cyl,
                side,
            )
            .map(PointOn::Pierce)
            .map_err(|e| match e {
                RulingNameFail::NoCrossing => CrossingUnread::Mismatch,
                RulingNameFail::Width | RulingNameFail::Undecided => CrossingUnread::Unread,
            }),
            LineCarrier::Ruling { .. } => Err(CrossingUnread::Mismatch),
        }
    }

    /// Where edge `i` crosses the line strictly inside it — the first ask's answer, whatever end a
    /// later ask passes.
    #[inline]
    fn arc_roots(&self, i: usize, on_end: Option<usize>) -> Option<Vec<NodeId>> {
        let n = self.nodes.len();
        self.arcs.of(i, n, || match (self.carrier)(i) {
            LineCarrier::Arc { cyl, ccw } => arc_crossings_of(
                self.jd,
                self.cyls,
                self.cut,
                self.face,
                cyl,
                ccw,
                [self.nodes[i], self.nodes[(i + 1) % n]],
                on_end.map(|k| self.nodes[k]),
            ),
            LineCarrier::Plane(_) | LineCarrier::Ruling { .. } => Some(Vec::new()),
        })
    }
}
