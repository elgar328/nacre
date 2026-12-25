//! **What do two lateral faces share?** — asked of the pairs of cylinder classes the gate's
//! footprints could not part ([`cylinder_gate`]), over the faces of different solids, and answered
//! on the curve the two cylinders share. Nothing, and the pair is clear; whole pieces of the curve —
//! closed, or from one point it crosses itself at to the next — that no plane class meets on both
//! faces, and each class records them as lines of its chart ([`WorkingCyl::crossings`]); anything
//! else is refused ([`RejectReason::CylinderPairContact`]).
//! Where it cannot be read whether they share a point, the refusal is the reading's own cause
//! ([`faces_share_a_point`]).
//!
//! **What everything after this leans on: no plane class holds a point of two such faces.** A class
//! may carry a circle or an ellipse of one cylinder and rulings of another at once, and no split
//! cuts one kind at the other: a crossing of two such **edges** would be a node no road mints. An
//! edge of a class lies on a lateral face, so two that cross are two lateral faces sharing a point
//! of the class's plane.

use super::*;
use crate::combinatorics::{Carrier, LateralLoop, NamedRing, StatedPoint};
use crate::planes::{CrossingPiece, LateralCrossing};
use nacre_exact::cylinder_pair::{
    Frame, Pair, PairCurve, PairMeet, PieceEnds, PointKind, exchanged, pair_curve,
    plane_cylinder_pair,
};
use nacre_exact::{NumDef, Rat};
use nacre_geom::intersect::RingSide;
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
/// Two faces of one solid meet only along their edges, and an operand holds no edge of two cylinders
/// ([`RejectReason::CylinderPairEdge`]): asking them too would change no answer, only cost.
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

/// **The planes a point on both cylinders' side faces can be on**: every plane class but one the gate
/// proved a cylinder beside. `None` where one of them has no world statement to ask by.
fn planes_near(jd: &Judge<'_, WorkingPlane>, pair: [&WorkingCyl; 2]) -> Option<Vec<[Rat; 4]>> {
    (0..jd.planes.len())
        .filter(|&c| pair.iter().all(|cyl| cyl.beside(c).is_none()))
        .map(|c| jd.world_rat(c))
        .collect()
}

/// The crossing of two faces that share a point, as `a`'s class states it: its own cylinder first,
/// so that a branch is a graph over its own rulings. `a`'s is the class with the lower index, whose
/// reading names the pieces.
///
/// `None` unless what they share is whole pieces of the curve and nothing else. It is, where none of
/// `planes` puts a point of the curve on both faces and no isolated point is on both: a part of the
/// curve that ends inside a piece ends on a boundary, and so on a plane of one. Each piece is then
/// decided by its ends, or its anchor where it is closed. Both ends are asked, though they answer
/// alike by that argument: a face that has one and not the other, or an end that cannot be read, is
/// not a whole piece. What cannot be read is refused: that the faces meet is known.
fn crossing(
    jd: &Judge<'_, WorkingPlane>,
    a: &LateralFace<'_>,
    b: &LateralFace<'_>,
    other: usize,
    by: SolidSide,
    planes: &[[Rat; 4]],
) -> Option<LateralCrossing> {
    let both = Both::new(jd, a, b);
    let off = |p: &[NumDef; 3]| both.hold(p) == Ok(false);
    for w in planes {
        match plane_cylinder_pair(w, a.def, b.def) {
            PairMeet::Points(points) if points.iter().all(off) => {}
            _ => return None,
        }
    }
    let pair = Pair::new(a.def, b.def);
    let curve = pair.curve();
    let PairCurve::Curve { points, pieces, .. } = &curve else {
        return None;
    };
    if !points
        .iter()
        .all(|p| p.kind != PointKind::Isolated || off(&p.at))
    {
        return None;
    }
    let mut on_both = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        let (one, two) = match piece.ends {
            PieceEnds::Closed { anchor, .. } => (anchor, anchor),
            PieceEnds::Open { from, to } => (from, to),
            PieceEnds::Returns(at) => (at, at),
        };
        let on = both.hold(&points[one].at).ok()?;
        if two != one && both.hold(&points[two].at).ok()? != on {
            return None;
        }
        if on {
            on_both.push(CrossingPiece {
                local: i,
                place: i,
                same: true,
            });
        }
    }
    let names = points
        .iter()
        .enumerate()
        .map(|(i, p)| (p.kind == PointKind::Singular).then_some(i))
        .collect();
    Some(LateralCrossing {
        other,
        by,
        pair,
        curve,
        names,
        pieces: on_both,
    })
}

/// The crossing `x` of the class `at` as the other class reads it, the pieces carried over rather
/// than decided again. `None` where the two readings are not of one curve.
fn mirrored(
    x: &LateralCrossing,
    at: usize,
    by: SolidSide,
    a: &CylinderRat,
    b: &CylinderRat,
) -> Option<LateralCrossing> {
    let pair = Pair::new(b, a);
    let curve = pair.curve();
    let there = exchanged((&x.pair, &x.curve), (&pair, &curve))?;
    let pieces = x
        .pieces
        .iter()
        .map(|p| {
            let &(local, same) = there.pieces.get(p.local)?;
            Some(CrossingPiece { local, same, ..*p })
        })
        .collect::<Option<_>>()?;
    let PairCurve::Curve { points, .. } = &curve else {
        return None;
    };
    let mut names = vec![None; points.len()];
    for (i, to) in there.points.iter().enumerate() {
        if let &Some(j) = to {
            names[j] = x.names[i];
        }
    }
    Some(LateralCrossing {
        other: at,
        by,
        pair,
        curve,
        pieces,
        names,
    })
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
    let mut out = Vec::new();
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let mut faces: HashMap<usize, Vec<(SolidSide, LateralFace<'_>)>> = HashMap::new();
    for &(i, j) in pairs {
        debug_assert!(i < j, "the lower class first");
        let mut planes = None;
        for k in [i, j] {
            if let Entry::Vacant(row) = faces.entry(k) {
                row.insert(lateral_faces_of(model, setup, &jd, cyls, k)?);
            }
        }
        for (side_a, a) in &faces[&i] {
            for (side_b, b) in &faces[&j] {
                if side_a == side_b || !faces_share_a_point(&jd, a, b).or_reject()? {
                    continue;
                }
                let planes = match &planes {
                    Some(near) => near,
                    None => {
                        planes.insert(planes_near(&jd, [&cyls[i], &cyls[j]]).ok_or_else(contact)?)
                    }
                };
                let x = crossing(&jd, a, b, j, *side_b, planes).ok_or_else(contact)?;
                let stages = || reject(RejectReason::CylinderStagesDisagree);
                if x.pieces.is_empty() {
                    return Err(stages());
                }
                let y = mirrored(&x, i, *side_a, a.def, b.def).ok_or_else(stages)?;
                out.extend([(i, x), (j, y)]);
            }
        }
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
