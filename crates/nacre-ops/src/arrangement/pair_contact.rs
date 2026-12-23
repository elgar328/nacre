//! **Do two lateral faces share a point?** — asked of the pairs of cylinder classes the gate's
//! footprints could not part ([`cylinder_gate`]), and answered on the curve the two cylinders
//! share. A pair of faces of different solids that share one is refused
//! ([`RejectReason::CylinderPairContact`]): the curve is an edge of the result, which the
//! arrangement does not draw.
//!
//! **What everything after this leans on.** A plane class may carry a circle or an ellipse of one
//! cylinder and rulings of another at once, and no split cuts one kind at the other: a crossing of
//! two such **edges** would be a node no road mints. An edge of a class lies on a lateral face, so
//! two that cross are two lateral faces sharing a point — which is what this denies.

use super::*;
use crate::combinatorics::{Carrier, LateralLoop, NamedRing, StatedPoint};
use nacre_exact::NumDef;
use nacre_exact::cylinder_pair::{Frame, PairCurve, PairMeet, pair_curve, plane_cylinder_pair};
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
    let frames = [Frame::new(a.def), Frame::new(b.def)];
    let mut unread: Option<RejectReason> = None;
    let on = |face: &LateralFace<'_>, frame: &Frame, p: &[NumDef; 3]| {
        let x = StatedPoint::new(face.def, frame, p);
        combinatorics::loop_parity(jd, face.def, &face.loops, &x)
            .map(|side| side != RingSide::Outside)
    };
    let common = |points: &[[NumDef; 3]], unread: &mut Option<RejectReason>| {
        points.iter().any(|p| {
            // A point off one face is not common, whether or not the other can be read.
            match (on(a, &frames[0], p), on(b, &frames[1], p)) {
                (Ok(true), Ok(true)) => true,
                (Ok(false), _) | (_, Ok(false)) => false,
                (Err(e), _) | (_, Err(e)) => {
                    unread.get_or_insert(e);
                    false
                }
            }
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

/// **Refuse the recorded pairs whose faces meet** — every pair of `pairs` (two cylinder classes
/// whose footprints did not part), over the faces of different solids. Two faces of one solid meet
/// only along their edges, and an operand holds no edge of two cylinders
/// ([`RejectReason::CylinderPairEdge`]): asking them too would change no answer, only cost.
pub(super) fn refuse_faces_that_meet(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &[WorkingCyl],
    pairs: &[(usize, usize)],
) -> Result<(), BoolError> {
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let mut faces: HashMap<usize, Vec<(SolidSide, LateralFace<'_>)>> = HashMap::new();
    for &(i, j) in pairs {
        for k in [i, j] {
            if let Entry::Vacant(row) = faces.entry(k) {
                row.insert(lateral_faces_of(model, setup, &jd, cyls, k)?);
            }
        }
        for (side_a, a) in &faces[&i] {
            for (side_b, b) in &faces[&j] {
                if side_a != side_b && faces_share_a_point(&jd, a, b).or_reject()? {
                    return Err(reject(RejectReason::CylinderPairContact));
                }
            }
        }
    }
    Ok(())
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
