//! **A curve of two cylinders read with one of them first**, and an edge of the model on it as its
//! branches over the rulings of that cylinder.

use super::*;
use crate::planes::WorldNum;
use nacre_exact::cylinder_pair::{Pair, PieceEnds, Ruling, restate};
use nacre_exact::{Num, NumDef};
use nacre_topo::{EdgePiece, PairPoint};

/// Where a point of an arc's circle sits against the arc's CCW span `lo → hi`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ArcSpan {
    Inside,
    Outside,
    /// Exactly at the `lo` end — the end the arc leaves counter-clockwise.
    AtLo,
    /// Exactly at the `hi` end — the end the arc leaves clockwise.
    AtHi,
    /// At the one node of a **closed** arc ([`ArcEnds::Closed`]), which is both its ends: the arc
    /// leaves it counter-clockwise and arrives back at it. Its own answer, not `AtLo`: a reader
    /// that counts an end by the way the arc leaves it (the planar ring parity) has to count both
    /// here, and one folded into `AtLo` would count half and answer wrong without a refusal.
    AtBothEnds,
}

impl ArcSpan {
    /// Whether a ray up the axis from below crosses the arc there: half-open `[lo, hi)`, so that
    /// where arcs follow one another a ruling at a shared end crosses once.
    pub(crate) fn counts(self) -> bool {
        self.beside(true)
    }

    /// Whether the arc holds the directions just counter-clockwise of the point asked of, or just
    /// clockwise of it.
    pub(crate) fn beside(self, ccw: bool) -> bool {
        match self {
            ArcSpan::Inside | ArcSpan::AtBothEnds => true,
            ArcSpan::Outside => false,
            ArcSpan::AtLo => ccw,
            ArcSpan::AtHi => !ccw,
        }
    }
}

/// The ends of an arc as [`span_about_seam`] reads them — by **topology**, which the caller knows: an
/// arc whose two ends are one node is the circle that node cuts, its whole turn, while two ends
/// that merely stand at one place under two names are a zero-span arc. Coordinates alone cannot
/// tell the two apart.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ArcEnds<P> {
    /// Two nodes, `lo` then `hi` counter-clockwise.
    Open(P, P),
    /// One node, the arc running its whole turn from it back to it.
    Closed(P),
}

/// **Where `root` sits against an arc**, for points held any way: `ord` is their order about the axis,
/// counter-clockwise, the seam first. `None` for a zero-span arc and where `ord` has no answer.
pub(crate) fn span_about_seam<P: Copy>(
    ends: ArcEnds<P>,
    root: P,
    ord: impl Fn(P, P) -> Option<core::cmp::Ordering>,
) -> Option<ArcSpan> {
    use core::cmp::Ordering;
    let (e_lo, e_hi) = match ends {
        ArcEnds::Closed(node) => {
            return Some(if ord(root, node)? == Ordering::Equal {
                ArcSpan::AtBothEnds
            } else {
                ArcSpan::Inside
            });
        }
        ArcEnds::Open(e_lo, e_hi) => (e_lo, e_hi),
    };
    let x0 = ord(root, e_lo)?;
    let x1 = ord(root, e_hi)?;
    Some(match (x0 == Ordering::Equal, x1 == Ordering::Equal) {
        (true, true) => {
            // zero-span arc cannot stand
            return None;
        }
        (true, false) => ArcSpan::AtLo,
        (false, true) => ArcSpan::AtHi,
        (false, false) => {
            let inside = match ord(e_lo, e_hi)? {
                Ordering::Less => x0 == Ordering::Greater && x1 == Ordering::Less,
                Ordering::Greater => x0 == Ordering::Greater || x1 == Ordering::Less,
                Ordering::Equal => {
                    // zero-span arc cannot stand
                    return None;
                }
            };
            if inside {
                ArcSpan::Inside
            } else {
                ArcSpan::Outside
            }
        }
    })
}

/// One curve, read with one cylinder first.
#[derive(Clone)]
pub(crate) struct Reading<N: Num = nacre_exact::Rat> {
    pub(crate) pair: Pair<N>,
    pub(crate) curve: PairCurve,
}

impl<N: WorldNum> Reading<N> {
    pub(crate) fn of(a: &nacre_exact::Cylinder<N>, b: &nacre_exact::Cylinder<N>) -> Reading<N> {
        let pair = Pair::new(a, b);
        let curve = pair.curve();
        Reading { pair, curve }
    }

    /// The curve of the two, read with each first.
    pub(crate) fn both([a, b]: [&nacre_exact::Cylinder<N>; 2]) -> [Reading<N>; 2] {
        [Reading::of(a, b), Reading::of(b, a)]
    }

    /// The part between two points of one ruling, `from` the lower of them on this cylinder's axis.
    pub(crate) fn upright(&self, [from, to]: [&[NumDef; 3]; 2]) -> Upright {
        let frame = self.pair.frame();
        let (at, lo) = frame.ruling_of(from);
        Upright {
            at,
            heights: [lo, frame.ruling_of(to).1],
        }
    }

    /// The legs of piece `i` from the point `ends[0]` to `ends[1]`, the way this reading runs it; the
    /// whole of it with no ends.
    pub(crate) fn legs(&self, i: usize, ends: Option<[&[NumDef; 3]; 2]>) -> Option<Vec<Leg>> {
        let PairCurve::Curve {
            points,
            arcs,
            pieces,
        } = &self.curve
        else {
            return None;
        };
        let run = &pieces[i].branches;
        let over = |b: usize| arcs[run[b].0.arc].ends(points).map(|e| e.map(Clone::clone));
        let Some([from, to]) = ends else {
            return Some(
                (0..run.len())
                    .map(|b| Leg {
                        branch: run[b].0,
                        ends: over(b),
                        along: run[b].1,
                    })
                    .collect(),
            );
        };
        let places = [
            self.curve.place_on_curve(&self.pair, i, from)?,
            self.curve.place_on_curve(&self.pair, i, to)?,
        ];
        let through = self.curve.stretch(&places[0], &places[1])?.branches;
        let last = through.len() - 1;
        through
            .iter()
            .enumerate()
            .map(|(k, &b)| {
                let (branch, along) = run[b];
                let mut ends = over(b);
                // The ends of the first and the last leg are the stretch's.
                if k == 0 || k == last {
                    let frame = self.pair.frame();
                    let [f, t] = [from, to].map(|p| frame.ruling_of(p).0);
                    let [mut lo, mut hi] = match ends {
                        Some(e) => e,
                        None => [f.clone(), t.clone()],
                    };
                    if k == 0 {
                        *(if along { &mut lo } else { &mut hi }) = f;
                    }
                    if k == last {
                        *(if along { &mut hi } else { &mut lo }) = t;
                    }
                    ends = Some([lo, hi]);
                }
                Some(Leg {
                    branch,
                    ends,
                    along,
                })
            })
            .collect()
    }
}

impl Leg {
    /// Where the ruling `at` is about the branch: at most once over it. `None` for a branch over no
    /// ruling, which no curve has.
    pub(crate) fn over(&self, at: &Ruling) -> Option<ArcSpan> {
        over_rulings(self.ends.as_ref(), at)
    }
}

/// [`span_about_seam`] of the rulings between two, every ruling where there are none.
pub(crate) fn over_rulings(ends: Option<&[Ruling; 2]>, at: &Ruling) -> Option<ArcSpan> {
    let ends = match ends {
        None => return Some(ArcSpan::Inside),
        Some([lo, hi]) if lo.about_seam(hi).is_eq() => ArcEnds::Closed(lo),
        Some([lo, hi]) => ArcEnds::Open(lo, hi),
    };
    span_about_seam(ends, at, |p, q| Some(p.about_seam(q)))
}

/// **The piece of the curve of `to` an edge of two cylinders states**, and whether the edge runs from
/// its first vertex to its second as that curve's reading does. `stated` is a handle's cylinder in the
/// statement `to` has. `None` for an edge that names no piece of a curve, or one `to` does not have.
pub(crate) fn edge_piece<N: WorldNum>(
    edge: &Edge,
    to: [&nacre_exact::Cylinder<N>; 2],
    stated: impl Fn(Handle<Surface>) -> Option<nacre_exact::Cylinder<N>>,
) -> Option<(usize, bool)> {
    let EdgePiece::Of {
        about_second,
        place,
    } = edge.piece
    else {
        return None;
    };
    let [a, b] = edge.surfaces;
    let [first, second] = if about_second { [b, a] } else { [a, b] }.map(stated);
    restate([&first?, &second?], to)?
        .pieces
        .get(usize::from(place))
        .copied()
}

/// A point in the world, or why it has none.
type WorldPoint = Result<[NumDef; 3], CornerFail>;

/// The cylinders a vertex of two cylinders names, and its point in the world
/// ([`pair_point_in_world`]); `None` for any other vertex.
pub(crate) fn pair_vertex(
    model: &Model,
    v: Handle<Vertex>,
) -> Option<([Handle<Surface>; 2], WorldPoint)> {
    let (cylinders, point) = match *model.vertex(v) {
        Vertex::CylinderPair {
            plane,
            cylinders,
            rank,
        } => (cylinders, model.cylinder_pair_point(plane, cylinders, rank)),
        Vertex::PairCurve { cylinders, rank } => {
            (cylinders, model.pair_curve_point(cylinders, rank))
        }
        _ => return None,
    };
    Some((cylinders, pair_point_in_world(model, point)))
}

/// **The world point a name on two cylinders gives** — every reader of such a point comes here, so
/// one read in the frame the two share is carried out of it by that frame's chain. `Unstated` where
/// the pair is not read, or its chain has no map; a name past the curve's points is a defect.
pub(super) fn pair_point_in_world(model: &Model, point: Option<PairPoint>) -> WorldPoint {
    match point {
        Some(PairPoint::Point(p, None)) => Ok(p),
        Some(PairPoint::Point(p, Some(leaf))) => {
            (model.chain_map(leaf).map(|m| m.point(&p))).ok_or(CornerFail::Unstated)
        }
        Some(PairPoint::NoPoint) => Err(CornerFail::Inconsistent),
        None => Err(CornerFail::Unstated),
    }
}

impl<N: WorldNum> Reading<N> {
    /// Is `edge`, on piece `local`, the whole of a closed piece? A closed piece no plane cuts has the
    /// one vertex, a point of the curve's own.
    pub(crate) fn whole(&self, model: &Model, edge: &Edge, local: usize) -> bool {
        matches!(&self.curve, PairCurve::Curve { pieces, .. }
            if matches!(pieces[local].ends, PieceEnds::Closed { .. }))
            && edge.vertices[0] == edge.vertices[1]
            && matches!(model.vertex(edge.vertices[0]), Vertex::PairCurve { .. })
    }

    /// The legs of an edge of the model on this curve, by [`edge_piece`]'s answer for it.
    pub(crate) fn edge_legs(
        &self,
        model: &Model,
        edge: &Edge,
        (local, same): (usize, bool),
    ) -> Result<Vec<Leg>, RejectReason> {
        let stages = RejectReason::CylinderStagesDisagree;
        if self.whole(model, edge, local) {
            return self.legs(local, None).ok_or(stages);
        }
        let mut ends = Vec::with_capacity(2);
        for v in edge.vertices {
            let (_, point) = pair_vertex(model, v).ok_or(stages)?;
            ends.push(point.map_err(|_| RejectReason::WitnessNotRational)?);
        }
        let ends = if same {
            [&ends[0], &ends[1]]
        } else {
            [&ends[1], &ends[0]]
        };
        self.legs(local, Some(ends)).ok_or(stages)
    }
}
