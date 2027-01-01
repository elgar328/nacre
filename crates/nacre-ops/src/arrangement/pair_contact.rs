//! **What do two lateral faces share?** — asked of the pairs of cylinder classes the gate's
//! footprints could not part ([`cylinder_gate`]), over the faces of different solids, and answered
//! on the curve the two cylinders share. Nothing, and the pair is clear; stretches of the curve — a
//! closed piece, or a part from one named point to the next — and each class records them as lines of
//! its chart ([`WorkingCyl::crossings`]); named points alone, and there is no line to record, only
//! the points; anything else is refused ([`RejectReason::CylinderPairContact`]). Two faces of one
//! solid meet at its edges, and an edge of two cylinders says itself what is about it
//! ([`super::own_pairs`]): the record holds both.
//! Where it cannot be read whether they share a point, the refusal is the reading's own cause
//! ([`faces_share_a_point`]).
//!
//! **What everything after this leans on: a point of a plane class on two such faces is a named point
//! of their curve** ([`NamedPoint`]), stated on the class ([`state_pair_points`]). A class may carry
//! the traces of two cylinders at once, circles, ellipses and rulings, and an edge of a class lies on
//! a lateral face: where two traces of two cylinders meet, two lateral faces share a point of the
//! class's plane. So the two traces, the curve and the lines of the two charts all end there, by one
//! name, and no two edges of two cylinders meet but at their ends.
//!
//! **A point on two or more cylinders' surfaces is one point**, whether or not a side face is there and
//! whatever the number of cylinders and planes through it: a row of one table for the operation
//! ([`state_pair_points`]), of the points above and of the operands' own corners ([`operand_points`]).
//! Left out, a corner would go by the pierce name of whichever cylinder was read first, and the operands'
//! order would decide which. The line of two classes through it is an edge's line, and crosses a cylinder
//! there by a pierce name of its own, or is a ruling of each; each class states which
//! ([`state_pair_lines`]), so what is asked of the point on a line is asked of what the line calls it,
//! and the alias table folds every name onto the row's.

use super::own_pairs::Own;
use super::*;
use crate::combinatorics::{Carrier, LateralLoop, NamedRing, StatedPoint};
use crate::planes::{
    CrossingPiece, LateralCrossing, NamedPoint, OwnRun, OwnRuns, PairLineName, PieceName, Reading,
    Run, Sheets, WorldNum,
};
use nacre_exact::cylinder_pair::{
    CurvePoint, Frame, PairCurve, PairMeet, PieceEnds, PointKind, exchanged, pair_curve,
    plane_cylinder_pair,
};
use nacre_exact::{Bounded, Field as _, Num, NumDef, Orient, Rat};
use nacre_geom::intersect::RingSide;
use nacre_judge::predicate::SharedPoint;
use std::cmp::Ordering;
use std::collections::{BTreeSet, hash_map::Entry};
use std::sync::Arc;

/// A lateral face as the question reads it: its cylinder and the loops that bound it.
pub(super) struct LateralFace<'a, N: Num = nacre_exact::Rat> {
    pub(super) def: &'a nacre_exact::Cylinder<N>,
    pub(super) loops: Vec<LateralLoop<N>>,
}

impl<N: WorldNum> LateralFace<'_, N> {
    /// The plane classes the face's boundary lies on: a rim's, an arc's, and the wall a ruling was
    /// measured against. An edge of two cylinders lies on none. `Err` for an edge that is none of
    /// these, which no lateral has.
    pub(super) fn planes(&self) -> Result<Vec<usize>, RejectReason> {
        let mut out = Vec::new();
        for lp in &self.loops {
            match lp {
                LateralLoop::Rim(c) => out.push(*c),
                LateralLoop::Piece(_) => {}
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
struct Both<'a, N: Num = nacre_exact::Rat> {
    jd: &'a Judge<'a, WorkingPlane<N>>,
    faces: [(&'a LateralFace<'a, N>, Frame<N>); 2],
}

impl<'a, N: WorldNum> Both<'a, N> {
    fn new(
        jd: &'a Judge<'a, WorkingPlane<N>>,
        a: &'a LateralFace<'a, N>,
        b: &'a LateralFace<'a, N>,
    ) -> Both<'a, N> {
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
/// curve. Where that part ends, a face ends: the end is on its boundary, and so on a plane of it —
/// or on an edge of two cylinders, the face's and another of its solid: the end is then a point of
/// three cylinders on three faces, refused before this is asked ([`super::own_pairs::no_three`]) — three
/// parallel ones share a line, and the edge along it ends no part of it — or
/// the other cylinder is `b`'s own, and the edge ends the part where it ends itself, at a vertex of
/// the curve or on a plane that bounds the face too. A part that ends nowhere is a whole component of the curve, and every component has a vertex —
/// but a ruling of parallel axes, which leaves both faces.
///
/// A point is on a face by [`combinatorics::loop_parity`], its boundary included.
///
/// `Ok(true)` as soon as one point is on both: a point proved common is common whatever else could
/// not be read. Otherwise `Err` where something could not: the reading's own cause, or
/// `CylinderPairContact` for a plane of a boundary that holds a whole curve of the pair, which
/// names no point ([`PairMeet::Curve`]).
pub(super) fn faces_share_a_point<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    a: &LateralFace<'_, N>,
    b: &LateralFace<'_, N>,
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

/// **Which solids (`[A, B]`) have `p` on one of `faces`**, the lateral faces of one class, their
/// boundary included.
pub(super) fn faces_hold<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    faces: &[(SolidSide, LateralFace<'_, N>)],
    p: &[NumDef; 3],
) -> Result<[bool; 2], BoolError> {
    let mut on = [false; 2];
    for (side, f) in faces {
        let frame = Frame::new(f.def);
        let x = StatedPoint::new(f.def, &frame, p);
        on[side.ix()] |=
            combinatorics::loop_parity(jd, f.def, &f.loops, &x).or_reject()? != RingSide::Outside;
    }
    Ok(on)
}

/// **Record on each class what it shares with another, or refuse** — every pair of `pairs` (two
/// cylinder classes whose footprints did not part) over the faces of different solids, and every pair
/// of `own` over the operands' own edges. A pair recorded before is recorded anew, and its points may
/// be of other ranks: nothing read of the faces by the names of the record before is kept past this one.
pub(super) fn record_crossings<N: WorldNum>(
    model: &Model,
    setup: &PlaneSetup<N>,
    cyls: &mut [WorkingCyl<N>],
    pairs: &[(usize, usize)],
    own: &[Own<N>],
) -> Result<(), BoolError> {
    for (k, x) in crossings(model, setup, cyls, pairs, own)? {
        cyls[k].crossings.retain(|y| y.other != x.other);
        cyls[k].crossings.push(x);
    }
    Ok(())
}

/// **The surfaces of an operation, and which of them hold a stated point**: each by its own exact sign,
/// asked where an `f64` interval does not already part the two.
pub(super) struct Surfaces<N: Num = nacre_exact::Rat> {
    /// By plane class; `None` where the class has no narrow world statement.
    planes: Vec<Option<([N; 4], [Bounded; 4])>>,
    cyls: Vec<CylinderNear<N>>,
}

/// A cylinder with an interval about each number the radial sign reads.
struct CylinderNear<N: Num = nacre_exact::Rat> {
    def: nacre_exact::Cylinder<N>,
    foot: [Bounded; 3],
    axis: [Bounded; 3],
    r2: Bounded,
}

impl<N: WorldNum> Surfaces<N> {
    pub(super) fn of(setup: &PlaneSetup<N>, cyls: &[WorkingCyl<N>]) -> Surfaces<N> {
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
        let plane = |c| {
            jd.world_rat(c).map(|w| {
                let near = w.each_ref().map(N::bounded);
                (w, near)
            })
        };
        let cyl = |c: &WorkingCyl<N>| CylinderNear {
            foot: c.def.origin().map(|x| x.bounded()),
            axis: c.def.dir().map(|x| x.bounded()),
            r2: c.def.r2().stated().bounded(),
            def: c.def.clone(),
        };
        Surfaces {
            planes: (0..setup.geom.len()).map(plane).collect(),
            cyls: cyls.iter().map(cyl).collect(),
        }
    }

    /// Every cylinder class whose surface holds the point, ascending. `known` are classes that
    /// hold it by what the point is, and they are not asked.
    pub(super) fn cylinders(&self, Place { at, near }: &Place, known: &[usize]) -> Vec<usize> {
        let holds = |c: &CylinderNear<N>| {
            let w: [Bounded; 3] = std::array::from_fn(|k| near[k].sub(c.foot[k]));
            let (along, mm) = (dot(&w, &c.axis), dot(&c.axis, &c.axis));
            let off = dot(&w, &w).sub(c.r2).mul(mm).sub(along.mul(along));
            off.sign().is_none()
                && nacre_exact::cylinder_radial_side_stated(
                    at,
                    &c.def.origin(),
                    &c.def.dir(),
                    c.def.r2(),
                ) == Orient::Zero
        };
        (0..self.cyls.len())
            .filter(|&k| known.contains(&k) || holds(&self.cyls[k]))
            .collect()
    }

    /// Every plane class through the point, ascending; one with no narrow world statement is not told
    /// of.
    fn planes(&self, Place { at, near }: &Place) -> Vec<usize> {
        let holds = |(w, [a, b, c, d]): &([N; 4], [Bounded; 4])| {
            dot(&[*a, *b, *c], near).add(*d).sign().is_none()
                && nacre_exact::plane_side_stated(w, at) == Orient::Zero
        };
        (0..self.planes.len())
            .filter(|&c| self.planes[c].as_ref().is_some_and(holds))
            .collect()
    }
}

fn dot(a: &[Bounded; 3], b: &[Bounded; 3]) -> Bounded {
    (a[0].mul(b[0]).add(a[1].mul(b[1]))).add(a[2].mul(b[2]))
}

/// A stated point with an interval about each coordinate, which is read once.
#[derive(Clone)]
pub(super) struct Place {
    at: [NumDef; 3],
    near: [Bounded; 3],
}

impl Place {
    fn of(at: [NumDef; 3]) -> Place {
        let near = at.each_ref().map(Num::bounded);
        Place { at, near }
    }

    /// By `x`, then `y`, then `z`: exactly, where the intervals do not part the two.
    fn order(&self, other: &Place) -> Ordering {
        let by = |k: usize| match self.near[k].sub(other.near[k]).sign() {
            Some(positive) => Ordering::from(Orient::from_positive(positive)),
            None => self.at[k].cmp_value(&other.at[k]),
        };
        by(0).then_with(|| by(1)).then_with(|| by(2))
    }
}

/// A row of the table, with its place as it is searched by.
pub(super) type Row = (Place, SharedPoint);

/// **The operation's table of the points on two or more cylinders' surfaces**: `corners`
/// ([`operand_points`]) and the points of the crossings of `cyls`, one row for a place, in the order of
/// their places — so the operands' order does not number them.
///
/// A row says every cylinder through its place, whichever road it came by. Its planes are the classes
/// that have something there, by either road: a corner is a point of all it lies on, and a point of a
/// curve is one of the classes that named it ([`NamedPoint::planes`]). Each plane class is given its
/// rows ([`WorkingPlane::pair_points`]) and each crossing its points' ([`LateralCrossing::points`]).
pub(super) fn state_pair_points<N: WorldNum>(
    cyls: &mut [WorkingCyl<N>],
    planes: &mut [WorkingPlane<N>],
    surfaces: &Surfaces<N>,
    corners: &[Row],
) -> Vec<SharedPoint> {
    let mut rows: Vec<Row> = corners.to_vec();
    let find = |rows: &[Row], at: &Place| rows.binary_search_by(|r| r.0.order(at));
    let mut named: Vec<([usize; 2], Vec<Place>)> = Vec::new();
    for (k, cyl) in cyls.iter().enumerate() {
        for x in cyl.crossings.iter().filter(|x| k < x.other) {
            let places: Vec<Place> = x.named.iter().map(|n| Place::of(n.at.clone())).collect();
            for (n, place) in x.named.iter().zip(&places) {
                let i = find(&rows, place).unwrap_or_else(|i| {
                    let point = SharedPoint {
                        at: n.at.clone(),
                        on: surfaces.cylinders(place, &[k, x.other]),
                        planes: Vec::new(),
                    };
                    rows.insert(i, (place.clone(), point));
                    i
                });
                let there = &mut rows[i].1.planes;
                there.extend(&n.planes);
                there.sort_unstable();
                there.dedup();
            }
            named.push(([k, x.other], places));
        }
    }
    for ([a, b], places) in named {
        let row = |at: &Place| find(&rows, at).expect("a row for every named point");
        let points: Vec<usize> = places.iter().map(row).collect();
        for (k, other) in [(a, b), (b, a)] {
            for x in cyls[k].crossings.iter_mut().filter(|x| x.other == other) {
                x.points.clone_from(&points);
            }
        }
    }
    let points: Vec<SharedPoint> = rows.into_iter().map(|(_, p)| p).collect();
    for (c, plane) in planes.iter_mut().enumerate() {
        plane.pair_points = (0..points.len())
            .filter(|&p| points[p].planes.contains(&c))
            .collect();
    }
    points
}

/// The points the operands' own statements name on two or more cylinders' surfaces, whether or not a
/// lateral face is there, in the order of their places: their vertices, and where a plane class cuts a
/// ruling two classes share with a cylinder ([`WorkingCyl::shared`]). A vertex no stated numbers
/// place is not told of.
pub(super) fn operand_points<N: WorldNum>(
    model: &Model,
    setup: &PlaneSetup<N>,
    cyls: &[WorkingCyl<N>],
    surfaces: &Surfaces<N>,
) -> Vec<Row> {
    if cyls.len() < 2 {
        return Vec::new();
    }
    let row = |at: [NumDef; 3]| {
        let place = Place::of(at);
        let on = surfaces.cylinders(&place, &[]);
        (on.len() > 1).then(|| {
            let (at, planes) = (place.at.clone(), surfaces.planes(&place));
            (place, SharedPoint { at, on, planes })
        })
    };
    let edges = setup.inc_a.iter().chain(setup.inc_b.iter());
    let mut vertices: Vec<Handle<nacre_topo::Vertex>> =
        edges.flat_map(|(_, (ends, _))| *ends).collect();
    vertices.sort_unstable_by_key(|v| v.index());
    vertices.dedup();
    let mut out: Vec<Row> = (vertices.into_iter())
        .filter_map(|v| row(crate::planes::point_of::<N>(model, v).ok()?))
        .collect();
    let world = |c: usize| surfaces.planes[c].as_ref().map(|(w, _)| w);
    for (t1, t2) in cyls.iter().flat_map(|c| c.shared.iter().map(|r| r.line)) {
        let (Some(w1), Some(w2)) = (world(t1), world(t2)) else {
            continue;
        };
        for w in (0..surfaces.planes.len()).filter_map(world) {
            let at = N::meet([w1.clone(), w2.clone(), w.clone()]);
            out.extend(at.and_then(|p| row(p.map(|x| x.stated()))));
        }
    }
    out.sort_by(|p, q| p.0.order(&q.0));
    out.dedup_by(|p, q| p.0.order(&q.0).is_eq());
    out
}

/// States on each plane class the names its lines with the other classes give the points of the
/// table ([`WorkingPlane::pair_lines`]).
pub(super) fn state_pair_lines<N: WorldNum>(cyls: &[WorkingCyl<N>], setup: &mut PlaneSetup<N>) {
    let mut lines = vec![Vec::new(); setup.geom.len()];
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    for (point, p) in setup.points.iter().enumerate() {
        let n = NodeId::pair_point(point);
        for (i, &a) in p.planes.iter().enumerate() {
            for &b in &p.planes[i + 1..] {
                let pierce = (p.on.iter())
                    .find_map(|&c| combinatorics::pierce_of_pair(&jd, cyls, c, n, a, b))
                    .and_then(combinatorics::pierce_name)
                    .map(|(_, cyl, root)| (cyl, root));
                for (on, other) in [(a, b), (b, a)] {
                    lines[on].push(PairLineName {
                        other,
                        point,
                        pierce,
                    });
                }
            }
        }
    }
    drop(jd);
    for (p, l) in setup.geom.iter_mut().zip(lines) {
        p.pair_lines = l;
    }
}

/// **The planes a point on both cylinders' side faces can be on, with something of the class at it**:
/// every plane class but one the gate proved a cylinder beside, and one that draws nothing of either
/// ([`WorkingCyl::undrawn`]) — its own faces reach neither lateral, so no edge of the class ends at such
/// a point and none is named there. `None` where one of the others has no world statement to ask by.
fn planes_near<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    pair: [&WorkingCyl<N>; 2],
) -> Option<Vec<(usize, [N; 4])>> {
    (0..jd.planes.len())
        .filter(|&c| pair.iter().all(|cyl| cyl.beside(c).is_none()))
        .filter(|&c| !pair.iter().all(|cyl| cyl.undrawn(c)))
        .map(|c| Some((c, jd.world_rat(c)?)))
        .collect()
}

/// Piece `local` of a curve whole, read by the class that names it.
#[cfg(test)]
pub(crate) fn whole_piece<N: WorldNum>(
    pair: &nacre_exact::cylinder_pair::Pair<N>,
    curve: &PairCurve,
    local: usize,
) -> CrossingPiece {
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

/// **The named points of the curve of a pair of classes**: its own vertices, the vertices of `own`,
/// then every point a plane class shares with it on an edge of `own` or on both faces of one of
/// `faces`. A plane class names its point on an operand's own edge whether or not a face of it reaches
/// there: so no edge of two cylinders runs through a plane of the operation without a name for it.
fn named_points<N: WorldNum>(
    faces: &[Both<'_, N>],
    own: Option<&Own<N>>,
    curve: &PairCurve,
    planes: &[(usize, [N; 4])],
    [a, b]: [&nacre_exact::Cylinder<N>; 2],
) -> Option<Vec<NamedPoint>> {
    let vertices: &[CurvePoint] = match curve {
        PairCurve::Curve { points, .. } => points,
        // A ruling has no vertex of its own, and only a plane cuts it.
        PairCurve::Lines(_) => &[],
        PairCurve::OneSurface => return None,
    };
    let free = |at: &[NumDef; 3]| NamedPoint {
        at: at.clone(),
        planes: Vec::new(),
    };
    let mut named: Vec<NamedPoint> = vertices.iter().map(|p| free(&p.at)).collect();
    for (_, p) in own.iter().flat_map(|o| &o.verts) {
        if !named.iter().any(|n| combinatorics::same_place(&n.at, p)) {
            named.push(free(p));
        }
    }
    for (c, w) in planes {
        let PairMeet::Points(at) = plane_cylinder_pair(w, a, b) else {
            return None;
        };
        for p in at {
            let mut on = own.is_some_and(|o| o.holds(&p));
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
fn stretches<N: WorldNum>(low: &Reading<N>, named: &[NamedPoint]) -> Option<Vec<Stretch>> {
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
                && let Some(place) = low.curve.place_on_curve(&low.pair, i, &n.at)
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
fn parts_of_rulings<N: WorldNum>(
    low: &Reading<N>,
    feet: &[[NumDef; 3]],
    named: &[NamedPoint],
) -> Vec<Stretch> {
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
/// where the faces share named points alone. `None` where the two cylinders only touch at a point the
/// faces share, which no plane names, or what cannot be read.
fn on_stretches<N: WorldNum>(
    both: &Both<'_, N>,
    low: &Reading<N>,
    all: &[Stretch],
) -> Option<Vec<bool>> {
    if let PairCurve::Curve { points, .. } = &low.curve
        && points
            .iter()
            .any(|p| p.kind == PointKind::Isolated && both.hold(&p.at) != Ok(false))
    {
        return None;
    }
    all.iter().map(|s| both.hold(&s.inside).ok()).collect()
}

/// `pieces` of the reading `low` as the reading `high` has them. `None` where the two readings are not
/// of one curve.
fn mirrored<N: WorldNum>(
    low: &Reading<N>,
    high: &Reading<N>,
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

/// **The sheets the operands' own edges of the pair say**, by stretch of `all` and solid, and what
/// those edges and their vertices are named.
///
/// An edge runs from one of its vertices to the other, over every stretch between them; a closed
/// piece's one edge, over all of the piece. `None` where a vertex ends no stretch.
fn sheets_of_edges<N: WorldNum>(
    own: &Own<N>,
    all: &[Stretch],
    named: &[NamedPoint],
) -> Option<(Vec<[Sheets; 2]>, OwnRuns)> {
    let ranks: Vec<usize> = own
        .verts
        .iter()
        .map(|(_, p)| {
            named
                .iter()
                .position(|n| combinatorics::same_place(&n.at, p))
        })
        .collect::<Option<_>>()?;
    let mut runs = OwnRuns {
        verts: own
            .verts
            .iter()
            .map(|x| x.0)
            .zip(ranks.iter().copied())
            .collect(),
        ..OwnRuns::default()
    };
    let mut sheets = vec![[Sheets::default(); 2]; all.len()];
    for e in &own.edges {
        let of_piece: Vec<usize> = (0..all.len())
            .filter(|&s| all[s].piece.local == e.local)
            .collect();
        let over = match e.ends.map(|e| e.map(|v| ranks[v])) {
            None => of_piece,
            Some([from, to]) => {
                let ends = |s: usize| all[s].piece.ends;
                let start = of_piece
                    .iter()
                    .position(|&s| ends(s).is_some_and(|[a, _]| a == from))?;
                let mut round = of_piece.clone();
                round.rotate_left(start);
                let last = round
                    .iter()
                    .position(|&s| ends(s).is_some_and(|[_, b]| b == to))?;
                round.truncate(last + 1);
                round
            }
        };
        for &s in &over {
            sheets[s][e.side.ix()].add(e.sheets);
        }
        let (i, j) = own.pair;
        let names = over
            .iter()
            .map(|&s| PieceName::new([i, j], e.local, all[s].piece.ends))
            .collect();
        runs.edges.insert(
            e.edge,
            OwnRun {
                names,
                same: e.same,
            },
        );
    }
    Some((sheets, runs))
}

/// The crossings of `pairs` and of `own`, each by the class it is recorded on: a crossing is read
/// once, on the class with the lower index, and stated on the other by the same pieces.
fn crossings<N: WorldNum>(
    model: &Model,
    setup: &PlaneSetup<N>,
    cyls: &[WorkingCyl<N>],
    pairs: &[(usize, usize)],
    own: &[Own<N>],
) -> Result<Vec<(usize, LateralCrossing<N>)>, BoolError> {
    let contact = || reject(RejectReason::CylinderPairContact);
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let mut out = Vec::new();
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let mut faces: HashMap<usize, Vec<(SolidSide, LateralFace<'_, N>)>> = HashMap::new();
    let recorded: BTreeSet<(usize, usize)> = (pairs.iter().copied())
        .chain(own.iter().map(|o| o.pair))
        .collect();
    for (i, j) in recorded {
        debug_assert!(i < j, "the lower class first");
        let own = own.iter().find(|o| o.pair == (i, j));
        let mut meeting = Vec::new();
        let mut asked = Vec::new();
        if pairs.contains(&(i, j)) {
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
                    meeting.push([*side_a, *side_b]);
                    asked.push(Both::new(&jd, a, b));
                }
            }
        }
        if asked.is_empty() && own.is_none() {
            continue;
        }
        let near = planes_near(&jd, [&cyls[i], &cyls[j]]).ok_or_else(contact)?;
        let defs = [&cyls[i].def, &cyls[j].def];
        let [low, high] = own.map_or_else(|| Reading::both(defs), |o| o.readings.clone());
        if matches!(low.curve, PairCurve::Lines(_))
            && !asked.is_empty()
            && one_in_f64(model, [cyls[i].surf, cyls[j].surf])
        {
            return Err(contact());
        }
        let named = named_points(&asked, own, &low.curve, &near, defs).ok_or_else(contact)?;
        let named = Arc::new(named);
        let all = stretches(&low, &named).ok_or_else(contact)?;
        let (mut sheets, runs) = match own {
            Some(own) => sheets_of_edges(own, &all, &named).ok_or_else(stages)?,
            None => (vec![[Sheets::default(); 2]; all.len()], OwnRuns::default()),
        };
        // **Where a solid has an edge, the edge says its sheets**, and a face of it is not asked to: a
        // face that ends there is on the stretch by its boundary, and has not both sheets of its
        // cylinder.
        let edged: Vec<[bool; 2]> = sheets.iter().map(|s| s.map(Sheets::any)).collect();
        for (both, [side_a, side_b]) in asked.iter().zip(meeting) {
            let on = on_stretches(both, &low, &all).ok_or_else(contact)?;
            for (s, _) in on.iter().enumerate().filter(|(_, on)| **on) {
                if !edged[s][side_a.ix()] {
                    sheets[s][side_a.ix()].here = [true; 2];
                }
                if !edged[s][side_b.ix()] {
                    sheets[s][side_b.ix()].there = [true; 2];
                }
            }
        }
        // None where the faces share named points alone: the faces' other edges end there, and
        // whether the result touches itself at one is `assembly::self_touch_reject`'s question.
        let (pieces, sheets): (Vec<CrossingPiece>, Vec<[Sheets; 2]>) = all
            .into_iter()
            .map(|s| s.piece)
            .zip(sheets)
            .filter(|(_, about)| about.iter().any(|s| s.any()))
            .unzip();
        let back = mirrored(&low, &high, &named, &pieces).ok_or_else(stages)?;
        let runs = Arc::new(runs);
        let of = |r: Reading<N>, other, pieces, sheets| LateralCrossing {
            other,
            own: runs.clone(),
            pair: r.pair,
            curve: r.curve,
            pieces,
            sheets,
            named: named.clone(),
            points: Vec::new(),
        };
        let there = sheets.iter().map(|s| s.map(Sheets::exchanged)).collect();
        out.push((i, of(low, j, pieces, sheets)));
        out.push((j, of(high, i, back, there)));
    }
    Ok(out)
}

/// Every lateral face of cylinder class `k`, with whose it is, its loops read as the tracer reads
/// them ([`lateral_shape`], [`lateral_loops`]) and refused by the tracer's names.
pub(super) fn lateral_faces_of<'c, N: WorldNum>(
    model: &Model,
    setup: &PlaneSetup<N>,
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &'c [WorkingCyl<N>],
    k: usize,
) -> Result<Vec<(SolidSide, LateralFace<'c, N>)>, BoolError> {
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
            let shape = lateral_shape(jd, cyls, &fl, def, k)?;
            let rings = shape
                .cycles
                .iter()
                .filter(|(_, ring)| !matches!(ring, combinatorics::LoopRing::Piece { .. }))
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
