//! **What do two lateral faces share?** — asked of the pairs of cylinder classes the gate's
//! footprints could not part ([`cylinder_gate`]), over the faces of different solids, and answered
//! on the curve the two cylinders share. Nothing, and the pair is clear; stretches of the curve — a
//! closed piece, or a part from one named point to the next — and each class records them as lines of
//! its chart ([`WorkingCyl::crossings`]); named points alone, and there is no line to record, only
//! the points; anything else is refused ([`RejectReason::CylinderPairContact`]).
//! Where it cannot be read whether they share a point, the refusal is the reading's own cause
//! ([`faces_share_a_point`]).
//!
//! **What everything after this leans on: a point of a plane class on two such faces is a named point
//! of their curve** ([`NamedPoint`]), stated on the class ([`state_pair_points`]). A class may carry
//! the traces of two cylinders at once, circles, ellipses and rulings, and an edge of a class lies on
//! a lateral face: where two traces of two cylinders meet, two lateral faces share a point of the
//! class's plane. So the two traces, the curve and the lines of the two charts all end there, by one
//! name, and no two edges of two cylinders meet but at their ends.

use super::*;
use crate::combinatorics::{Carrier, LateralLoop, NamedRing, StatedPoint};
use crate::planes::{
    CrossingPiece, LateralCrossing, Leg, NamedPoint, PairPointName, Run, Sheets, Upright,
};
use nacre_exact::cylinder_pair::{
    CurvePoint, Frame, Pair, PairCurve, PairMeet, PieceEnds, PointKind, exchanged, pair_curve,
    plane_cylinder_pair,
};
use nacre_exact::{NumDef, Rat};
use nacre_geom::intersect::RingSide;
use nacre_judge::predicate::PairPoints;
use nacre_topo::CylinderRat;
use std::collections::hash_map::Entry;

/// A lateral face as the question reads it: its cylinder and the loops that bound it.
pub(super) struct LateralFace<'a> {
    pub(super) def: &'a CylinderRat,
    pub(super) loops: Vec<LateralLoop>,
}

impl LateralFace<'_> {
    /// The plane classes the face's boundary lies on: a rim's, an arc's, and the wall a ruling was
    /// measured against. `Err` for an edge that is none of the three, which no lateral has.
    pub(super) fn planes(&self) -> Result<Vec<usize>, RejectReason> {
        let mut out = Vec::new();
        for lp in &self.loops {
            match lp {
                LateralLoop::Rim(c) => out.push(*c),
                // An operand with an edge on two cylinders is refused at the door.
                LateralLoop::Piece(_) => return Err(RejectReason::CylinderStagesDisagree),
                LateralLoop::Ring(edges) => {
                    for e in edges {
                        out.push(match &e.carrier {
                            Carrier::Arc(arc) => arc.plane,
                            Carrier::Ruling(rl) => rl.plane,
                            Carrier::Plane { .. } => {
                                return Err(RejectReason::CylinderStagesDisagree);
                            }
                        });
                    }
                }
            }
        }
        Ok(out)
    }
}

/// Two lateral faces a point is asked of, each read on its own cylinder's frame.
struct Both<'a> {
    jd: &'a Judge<'a, WorkingPlane>,
    faces: [(&'a LateralFace<'a>, Frame); 2],
}

impl<'a> Both<'a> {
    fn new(
        jd: &'a Judge<'a, WorkingPlane>,
        a: &'a LateralFace<'a>,
        b: &'a LateralFace<'a>,
    ) -> Both<'a> {
        Both {
            jd,
            faces: [a, b].map(|f| (f, Frame::new(f.def))),
        }
    }

    /// Whether both closed faces hold `p`. A point off one is not common, whether or not the other
    /// can be read.
    fn hold(&self, p: &[NumDef; 3]) -> Result<bool, RejectReason> {
        let [a, b] = [0, 1].map(|i| {
            let (face, frame) = &self.faces[i];
            let x = StatedPoint::new(face.def, frame, p);
            combinatorics::loop_parity(self.jd, face.def, &face.loops, &x)
                .map(|side| side != RingSide::Outside)
        });
        match (a, b) {
            (Ok(false), _) | (_, Ok(false)) => Ok(false),
            (a, b) => Ok(a? && b?),
        }
    }
}

/// **Do the closed faces `a` and `b`, on two cylinders, share a point?**
///
/// The points asked are the ones a plane of either boundary shares with the two cylinders, and the
/// vertices of the curve the two share ([`PairCurve::Curve`]'s `points`). **The faces share a
/// point exactly where one of these is on both.** What the two share is a closed part of the
/// curve. Where that part ends, a face ends: the end is on its boundary, and so on a plane of it.
/// A part that ends nowhere is a whole component of the curve, and every component has a vertex —
/// but a ruling of parallel axes, which leaves both faces.
///
/// A point is on a face by [`combinatorics::loop_parity`], its boundary included.
///
/// `Ok(true)` as soon as one point is on both: a point proved common is common whatever else could
/// not be read. Otherwise `Err` where something could not: the reading's own cause, or
/// `CylinderPairContact` for a plane of a boundary that holds a whole curve of the pair, which
/// names no point ([`PairMeet::Curve`]).
pub(super) fn faces_share_a_point(
    jd: &Judge<'_, WorkingPlane>,
    a: &LateralFace<'_>,
    b: &LateralFace<'_>,
) -> Result<bool, RejectReason> {
    let both = Both::new(jd, a, b);
    let mut unread: Option<RejectReason> = None;
    let common = |points: &[[NumDef; 3]], unread: &mut Option<RejectReason>| {
        points.iter().any(|p| {
            both.hold(p).unwrap_or_else(|e| {
                unread.get_or_insert(e);
                false
            })
        })
    };

    let mut planes = a.planes()?;
    planes.extend(b.planes()?);
    planes.sort_unstable();
    planes.dedup();
    for c in planes {
        let Some(w) = jd.world_rat(c) else {
            unread.get_or_insert(jd.planes[c].world_absent());
            continue;
        };
        match plane_cylinder_pair(&w, a.def, b.def) {
            PairMeet::Points(points) => {
                if common(&points, &mut unread) {
                    return Ok(true);
                }
            }
            PairMeet::Curve => {
                unread.get_or_insert(RejectReason::CylinderPairContact);
            }
        }
    }
    match pair_curve(a.def, b.def) {
        PairCurve::Curve { points, .. } => {
            let vertices: Vec<[NumDef; 3]> = points.into_iter().map(|v| v.at).collect();
            if common(&vertices, &mut unread) {
                return Ok(true);
            }
        }
        PairCurve::Lines(_) => {}
        // Two classes on one cylinder: a class is a surface.
        PairCurve::OneSurface => return Err(RejectReason::CylinderStagesDisagree),
    }
    unread.map_or(Ok(false), Err)
}

/// **Record on each class where faces of the other solid cross it, or refuse** — every pair of
/// `pairs` (two cylinder classes whose footprints did not part), over the faces of different solids.
/// Two faces of one solid meet only at their edges and vertices, and an operand holds none of two
/// cylinders ([`RejectReason::CylinderPairEdge`]): asking them too would change no answer, only cost.
pub(super) fn record_crossings(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &mut [WorkingCyl],
    pairs: &[(usize, usize)],
) -> Result<(), BoolError> {
    for (k, x) in crossings(model, setup, cyls, pairs)? {
        cyls[k].crossings.push(x);
    }
    Ok(())
}

/// The table of the points of the crossings of `cyls`, each named on the plane classes through it
/// ([`WorkingPlane::pair_points`]). Two curves through one point of a class — three side faces and a
/// plane at one point — would name it twice, and are refused (`CylinderPairContact`).
pub(super) fn state_pair_points(
    cyls: &[WorkingCyl],
    planes: &mut [WorkingPlane],
) -> Result<PairPoints, BoolError> {
    let mut points = PairPoints::new();
    for (k, cyl) in cyls.iter().enumerate() {
        for x in cyl.crossings.iter().filter(|x| k < x.other) {
            let cyls = [k, x.other];
            for (rank, n) in x.named.iter().enumerate() {
                points.insert((cyls, rank), n.at.clone());
                for &c in &n.planes {
                    planes[c].pair_points.push(PairPointName { cyls, rank });
                }
            }
        }
    }
    let at = |p: &PairPointName| &points[&(p.cyls, p.rank)];
    for on in planes.iter().map(|p| &p.pair_points) {
        for (i, a) in on.iter().enumerate() {
            if on[..i]
                .iter()
                .any(|b| a.cyls != b.cyls && combinatorics::same_place(at(a), at(b)))
            {
                return Err(reject(RejectReason::CylinderPairContact));
            }
        }
    }
    Ok(points)
}

/// **The planes a point on both cylinders' side faces can be on**: every plane class but one the gate
/// proved a cylinder beside. `None` where one of them has no world statement to ask by.
fn planes_near(
    jd: &Judge<'_, WorkingPlane>,
    pair: [&WorkingCyl; 2],
) -> Option<Vec<(usize, [Rat; 4])>> {
    (0..jd.planes.len())
        .filter(|&c| pair.iter().all(|cyl| cyl.beside(c).is_none()))
        .map(|c| Some((c, jd.world_rat(c)?)))
        .collect()
}

/// One curve, read with one cylinder first.
struct Reading {
    pair: Pair,
    curve: PairCurve,
}

impl Reading {
    fn of(a: &CylinderRat, b: &CylinderRat) -> Reading {
        let pair = Pair::new(a, b);
        let curve = pair.curve();
        Reading { pair, curve }
    }

    /// The part between two points of one ruling, `from` the lower of them on this cylinder's axis.
    fn upright(&self, [from, to]: [&[NumDef; 3]; 2]) -> Upright {
        let frame = self.pair.frame();
        let (at, lo) = frame.ruling_of(from);
        Upright {
            at,
            heights: [lo, frame.ruling_of(to).1],
        }
    }

    /// The legs of piece `i` from the point `ends[0]` to `ends[1]`, the way this reading runs it; the
    /// whole of it with no ends.
    fn legs(&self, i: usize, ends: Option<[&[NumDef; 3]; 2]>) -> Option<Vec<Leg>> {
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
            self.curve.place(&self.pair, i, from)?,
            self.curve.place(&self.pair, i, to)?,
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

/// Piece `local` of a curve whole, read by the class that names it.
#[cfg(test)]
pub(crate) fn whole_piece(pair: &Pair, curve: &PairCurve, local: usize) -> CrossingPiece {
    let PairCurve::Curve { pieces, .. } = curve else {
        panic!("a curve")
    };
    let reading = Reading {
        pair: pair.clone(),
        curve: curve.clone(),
    };
    CrossingPiece {
        local,
        place: local,
        same: true,
        ends: match pieces[local].ends {
            PieceEnds::Closed { .. } => None,
            PieceEnds::Open { from, to } => Some([from, to]),
            PieceEnds::Returns(at) => Some([at, at]),
        },
        run: Run::Legs(reading.legs(local, None).expect("a whole piece")),
    }
}

/// **The named points of the curve of a pair of classes**: its own vertices, then every point a plane
/// class shares with it on both faces of one of `faces`.
fn named_points(
    faces: &[Both<'_>],
    curve: &PairCurve,
    planes: &[(usize, [Rat; 4])],
    [a, b]: [&CylinderRat; 2],
) -> Option<Vec<NamedPoint>> {
    let vertices: &[CurvePoint] = match curve {
        PairCurve::Curve { points, .. } => points,
        // A ruling has no vertex of its own, and only a plane cuts it.
        PairCurve::Lines(_) => &[],
        PairCurve::OneSurface => return None,
    };
    let mut named: Vec<NamedPoint> = vertices
        .iter()
        .map(|p| NamedPoint {
            at: p.at.clone(),
            planes: Vec::new(),
        })
        .collect();
    for (c, w) in planes {
        let PairMeet::Points(at) = plane_cylinder_pair(w, a, b) else {
            return None;
        };
        for p in at {
            let mut on = false;
            for both in faces {
                on |= both.hold(&p).ok()?;
            }
            if !on {
                continue;
            }
            match named
                .iter_mut()
                .find(|n| combinatorics::same_place(&n.at, &p))
            {
                Some(n) => n.planes.push(*c),
                None => named.push(NamedPoint {
                    at: p,
                    planes: vec![*c],
                }),
            }
        }
    }
    Some(named)
}

/// A stretch of the curve between two named points next to each other on it, or a closed piece no
/// plane cuts, and a point of it that is no end of it. A face's boundary meets the curve at named
/// points alone, so a face has the whole stretch inside it, or bounded by it, or none of it: the
/// point says which.
struct Stretch {
    piece: CrossingPiece,
    inside: [NumDef; 3],
}

/// Every stretch of the curve: `low` is the lower class's reading, which names them. `None` for what
/// cannot be read.
fn stretches(low: &Reading, named: &[NamedPoint]) -> Option<Vec<Stretch>> {
    let pieces = match &low.curve {
        PairCurve::Lines(feet) => return Some(parts_of_rulings(low, feet, named)),
        PairCurve::Curve { pieces, .. } => pieces,
        PairCurve::OneSurface => return None,
    };
    let mut out = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        let mut cuts = Vec::new();
        for (r, n) in named.iter().enumerate() {
            let ends = match piece.ends {
                PieceEnds::Open { from, to } => r == from || r == to,
                PieceEnds::Returns(at) => r == at,
                PieceEnds::Closed { .. } => false,
            };
            if (ends || !n.planes.is_empty())
                && let Some(place) = low.curve.place(&low.pair, i, &n.at)
            {
                cuts.push((place, r));
            }
        }
        cuts.sort_by(|x, y| x.0.order(&y.0).expect("one piece"));
        let runs: Vec<Option<[usize; 2]>> = match (&cuts[..], piece.ends) {
            ([], PieceEnds::Closed { .. }) => vec![None],
            ([], _) => return None,
            (_, PieceEnds::Open { .. }) => {
                cuts.windows(2).map(|w| Some([w[0].1, w[1].1])).collect()
            }
            _ => (0..cuts.len())
                .map(|k| Some([cuts[k].1, cuts[(k + 1) % cuts.len()].1]))
                .collect(),
        };
        for ends in runs {
            let legs = low.legs(i, ends.map(|e| e.map(|r| &named[r].at)))?;
            let inside = match (ends, piece.ends) {
                // The point a closed piece is given is stated already.
                (None, PieceEnds::Closed { anchor, .. }) => named[anchor].at.clone(),
                _ => {
                    let leg = &legs[0];
                    let at = low
                        .pair
                        .frame()
                        .ruling_between(leg.ends.as_ref().map(|[a, b]| [a, b]));
                    low.pair.point_on(leg.branch.upper, &at)?
                }
            };
            out.push(Stretch {
                piece: CrossingPiece {
                    local: i,
                    place: i,
                    same: true,
                    ends,
                    run: Run::Legs(legs),
                },
                inside,
            });
        }
    }
    Some(out)
}

/// [`stretches`] of two cylinders on parallel axes, whose curve is the rulings through `feet`: the
/// parts of each ruling between two named points next to each other on it. Past the first and the last
/// no face has a part of it: a face ends on a ruling where a plane of its boundary meets it, at a
/// named point. (A plane that holds the ruling names none and is refused before: [`named_points`].)
fn parts_of_rulings(low: &Reading, feet: &[[NumDef; 3]], named: &[NamedPoint]) -> Vec<Stretch> {
    let frame = low.pair.frame();
    let half = NumDef::from(Rat::new(1, 2).expect("a half"));
    let stands: Vec<_> = named.iter().map(|n| frame.ruling_of(&n.at)).collect();
    let mut out = Vec::new();
    for (i, foot) in feet.iter().enumerate() {
        let at = frame.ruling_of(foot).0;
        let mut on: Vec<usize> = (0..named.len())
            .filter(|&r| stands[r].0.about_seam(&at).is_eq())
            .collect();
        on.sort_by(|&a, &b| stands[a].1.cmp_value(&stands[b].1));
        for w in on.windows(2) {
            let up = low.upright([&named[w[0]].at, &named[w[1]].at]);
            let middle = up.heights[0].add(&up.heights[1]).mul(&half);
            out.push(Stretch {
                inside: frame.point(&up.at, &middle),
                piece: CrossingPiece {
                    local: i,
                    place: i,
                    same: true,
                    ends: Some([w[0], w[1]]),
                    run: Run::Upright(up),
                },
            });
        }
    }
    out
}

/// **The faces of `both` on the stretches `all`** — whether each runs through the two. None of them
/// where the faces share named points alone. `None` where the two cylinders only touch at what the
/// faces share — a point, which no plane names, or a part of the one ruling two parallel cylinders
/// have — or what cannot be read.
fn on_stretches(both: &Both<'_>, low: &Reading, all: &[Stretch]) -> Option<Vec<bool>> {
    if let PairCurve::Curve { points, .. } = &low.curve
        && points
            .iter()
            .any(|p| p.kind == PointKind::Isolated && both.hold(&p.at) != Ok(false))
    {
        return None;
    }
    let touch = matches!(&low.curve, PairCurve::Lines(feet) if feet.len() == 1);
    all.iter()
        .map(|s| both.hold(&s.inside).ok().filter(|on| !(*on && touch)))
        .collect()
}

/// `pieces` of the reading `low` as the reading `high` has them. `None` where the two readings are not
/// of one curve.
fn mirrored(
    low: &Reading,
    high: &Reading,
    named: &[NamedPoint],
    pieces: &[CrossingPiece],
) -> Option<Vec<CrossingPiece>> {
    let there = exchanged((&low.pair, &low.curve), (&high.pair, &high.curve))?;
    pieces
        .iter()
        .map(|p| {
            let &(local, same) = there.pieces.get(p.local)?;
            let ends = p
                .ends
                .map(|[a, b]| (if same { [a, b] } else { [b, a] }).map(|r| &named[r].at));
            let run = match &p.run {
                Run::Legs(_) => Run::Legs(high.legs(local, ends)?),
                Run::Upright(_) => Run::Upright(high.upright(ends?)),
            };
            Some(CrossingPiece {
                local,
                same,
                run,
                ..*p
            })
        })
        .collect()
}

/// **Whether the `f64` numbers of two cylinders on parallel axes are one cylinder's**: one radius, and
/// the axes no distance apart as those numbers compute it. What stands between two such side faces has
/// no width in any number the result is drawn from.
///
/// It is asked of the pair and not of what an operation leaves, so a result with nothing of no width in
/// it is refused with the rest: twins stacked end on end, less one another or in common, and two of one
/// height, joined or in common. And it is no bound on how near two cylinders may be: twins a rounding
/// apart on a leaning axis are told apart by the rounding of the distance, and radii one last place
/// apart are two; those are read as any pair is, and the mesh may refuse what is left between them.
fn one_in_f64(model: &Model, on: [Handle<nacre_topo::Surface>; 2]) -> bool {
    let [Some(a), Some(b)] = on.map(|h| model.surface_cache(h).cylinder()) else {
        return false;
    };
    let m = a.axis().direction();
    let w = b.axis().origin() - a.axis().origin();
    a.radius() == b.radius() && (w - m * w.dot(m)).norm() == 0.0
}

/// The crossings of `pairs`, each by the class it is recorded on: a crossing is read once, on the
/// class with the lower index, and stated on the other by the same pieces.
fn crossings(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &[WorkingCyl],
    pairs: &[(usize, usize)],
) -> Result<Vec<(usize, LateralCrossing)>, BoolError> {
    let contact = || reject(RejectReason::CylinderPairContact);
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let mut out = Vec::new();
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let mut faces: HashMap<usize, Vec<(SolidSide, LateralFace<'_>)>> = HashMap::new();
    for &(i, j) in pairs {
        debug_assert!(i < j, "the lower class first");
        for k in [i, j] {
            if let Entry::Vacant(row) = faces.entry(k) {
                row.insert(lateral_faces_of(model, setup, &jd, cyls, k)?);
            }
        }
        let mut meeting = Vec::new();
        let mut asked = Vec::new();
        for (side_a, a) in &faces[&i] {
            for (side_b, b) in &faces[&j] {
                if side_a == side_b || !faces_share_a_point(&jd, a, b).or_reject()? {
                    continue;
                }
                meeting.push([*side_a, *side_b]);
                asked.push(Both::new(&jd, a, b));
            }
        }
        if asked.is_empty() {
            continue;
        }
        let near = planes_near(&jd, [&cyls[i], &cyls[j]]).ok_or_else(contact)?;
        let defs = [&cyls[i].def, &cyls[j].def];
        let (low, high) = (Reading::of(defs[0], defs[1]), Reading::of(defs[1], defs[0]));
        if matches!(low.curve, PairCurve::Lines(_))
            && one_in_f64(model, [cyls[i].surf, cyls[j].surf])
        {
            return Err(contact());
        }
        let named =
            std::sync::Arc::new(named_points(&asked, &low.curve, &near, defs).ok_or_else(contact)?);
        // A point of two plane classes is on their line too, by a name of its own.
        if named.iter().any(|n| n.planes.len() > 1) {
            return Err(contact());
        }
        let all = stretches(&low, &named).ok_or_else(contact)?;
        let mut sheets = vec![[Sheets::default(); 2]; all.len()];
        for (both, [side_a, side_b]) in asked.iter().zip(meeting) {
            let on = on_stretches(both, &low, &all).ok_or_else(contact)?;
            for (about, _) in sheets.iter_mut().zip(on).filter(|(_, on)| *on) {
                about[side_a.ix()].here = [true; 2];
                about[side_b.ix()].there = [true; 2];
            }
        }
        // None where the faces share named points alone: the faces' other edges end there, and
        // whether the result touches itself at one is `assembly::self_touch_reject`'s question.
        let (pieces, sheets): (Vec<CrossingPiece>, Vec<[Sheets; 2]>) = all
            .into_iter()
            .map(|s| s.piece)
            .zip(sheets)
            .filter(|(_, about)| *about != [Sheets::default(); 2])
            .unzip();
        let back = mirrored(&low, &high, &named, &pieces).ok_or_else(stages)?;
        let of = |r: Reading, other, pieces, sheets| LateralCrossing {
            other,
            pair: r.pair,
            curve: r.curve,
            pieces,
            sheets,
            named: named.clone(),
        };
        let there = sheets.iter().map(|s| s.map(Sheets::exchanged)).collect();
        out.push((i, of(low, j, pieces, sheets)));
        out.push((j, of(high, i, back, there)));
    }
    Ok(out)
}

/// Every lateral face of cylinder class `k`, with whose it is, its loops read as the tracer reads
/// them ([`lateral_shape`], [`lateral_loops`]) and refused by the tracer's names.
pub(super) fn lateral_faces_of<'c>(
    model: &Model,
    setup: &PlaneSetup,
    jd: &Judge<'_, WorkingPlane>,
    cyls: &'c [WorkingCyl],
    k: usize,
) -> Result<Vec<(SolidSide, LateralFace<'c>)>, BoolError> {
    let def = &cyls[k].def;
    let mut out = Vec::new();
    for (fp, row) in setup.planes.iter().enumerate() {
        if setup.plane_ix[fp] != ClassIx::Cyl(k) {
            continue;
        }
        let fh = row.face().expect("collect_planes yields real faces");
        let (side, inc) = if fp < setup.n_a {
            (SolidSide::A, &setup.inc_a)
        } else {
            (SolidSide::B, &setup.inc_b)
        };
        let cycles = combinatorics::lateral_cycles(model, fh, fp, inc, jd, &setup.plane_ix, cyls)?;
        let fl = combinatorics::FaceLoops {
            cycles: Some(cycles),
            ..Default::default()
        };
        let loops = (|| {
            let shape = lateral_shape(jd, &fl, def, k)?;
            let rings = shape
                .cycles
                .iter()
                .map(|(inner, ring)| Ok((*inner, ring.poly().ok_or(DeclineKind::CylFaceHole)?)))
                .collect::<Result<Vec<(bool, &NamedRing)>, DeclineKind>>()?;
            lateral_loops(jd, cyls, &shape, &rings)
        })()
        .map_err(|kind| reject(decline_to_reject(kind, Some(fh))))?;
        out.push((side, LateralFace { def, loops }));
    }
    Ok(out)
}

#[cfg(test)]
#[path = "../tests/pair_stretches.rs"]
mod tests;
