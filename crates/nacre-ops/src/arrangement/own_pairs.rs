//! **An operand's own edges of two cylinders** — read off the model, before any face is asked.
//!
//! Where two side faces of one solid meet, the solid says so: the edge names its two cylinders and
//! which piece of their curve it is on, its vertices name points of the curve, and the ways the two
//! faces walk it say on which side of it each lies. So [`own_of`] reads the four sheets about the edge
//! off the edge, and the record of the pair ([`super::pair_contact`]) starts from them. Asking the two
//! faces whether they share a point there — what is asked of two solids — would need the names the
//! faces' loops are read by, and the names come from this record.
//!
//! **A point three cylinders share on the faces of both solids is refused** ([`no_three`]): the names
//! of a vertex state it on two cylinders at most.

use super::pair_contact::{Reading, faces_hold, lateral_faces_of};
use super::*;
use crate::planes::{Sheets, stated_in_class};
use nacre_exact::cylinder_pair::{PairCurve, PieceEnds, exchanged, restate, triple_points};
use nacre_exact::{NumDef, Orient};
use nacre_topo::{Edge, EdgePiece, PairPoint, Surface, Vertex};

/// An operand's own edges and vertices on one pair of cylinder classes.
pub(super) struct Own {
    /// The two classes, the lower first.
    pub(super) pair: (usize, usize),
    /// Their curve, read with the lower class first, and with the higher.
    pub(super) readings: [Reading; 2],
    pub(super) edges: Vec<OwnEdge>,
    pub(super) verts: Vec<(Handle<Vertex>, [NumDef; 3])>,
}

pub(super) struct OwnEdge {
    pub(super) edge: Handle<Edge>,
    pub(super) side: SolidSide,
    /// The piece of the lower reading it is on.
    pub(super) local: usize,
    /// Whether the edge runs from its first vertex to its second as the lower reading does.
    pub(super) same: bool,
    /// Its vertices the way the lower reading runs them, by their index in [`Own::verts`]; `None` for
    /// a closed piece whole.
    pub(super) ends: Option<[usize; 2]>,
    /// The sheets its solid has about it, in the lower reading.
    pub(super) sheets: Sheets,
}

impl Own {
    fn at(&self, v: Handle<Vertex>) -> Option<usize> {
        self.verts.iter().position(|(x, _)| *x == v)
    }

    /// **Is `p`, a point of the two cylinders, on one of the operands' own edges of the pair, or at
    /// one of their vertices?**
    pub(super) fn holds(&self, p: &[NumDef; 3]) -> bool {
        self.verts
            .iter()
            .any(|(_, q)| combinatorics::same_place(p, q))
            || self.edges.iter().any(|e| self.on_edge(e, p))
    }

    fn on_edge(&self, e: &OwnEdge, p: &[NumDef; 3]) -> bool {
        let low = &self.readings[0];
        let ends = e.ends.map(|e| e.map(|v| &self.verts[v].1));
        if let (PairCurve::Lines(feet), Some(ends)) = (&low.curve, ends) {
            let frame = low.pair.frame();
            let (at, z) = frame.ruling_of(p);
            let [from, to] = ends.map(|q| frame.ruling_of(q).1.cmp_value(&z));
            return frame.ruling_of(&feet[e.local]).0.about_seam(&at).is_eq()
                && from.is_le()
                && to.is_ge();
        }
        let place = |p| low.curve.place(&low.pair, e.local, p);
        let Some(at) = place(p) else { return false };
        let Some([Some(a), Some(b)]) = ends.map(|e| e.map(place)) else {
            return ends.is_none();
        };
        let le = |x: &nacre_exact::cylinder_pair::PiecePlace, y| {
            x.order(y).expect("places of one piece").is_le()
        };
        // From `a` on to `b`: round the piece's start where `b` comes before `a`, and round the whole
        // of it where the two are one point.
        match (le(&a, &b), le(&b, &a)) {
            (true, true) => true,
            (true, false) => le(&a, &at) && le(&at, &b),
            _ => le(&a, &at) || le(&at, &b),
        }
    }
}

/// **The operands' own edges and vertices of two cylinders**, by the pair of classes.
///
/// A vertex whose place is stated in a frame, and not in the world, is refused
/// (`WitnessNotRational`).
pub(super) fn own_of(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &[WorkingCyl],
) -> Result<Vec<Own>, BoolError> {
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let class = |h: Handle<Surface>| {
        cyls.iter()
            .position(|c| stated_in_class(model, c, h).is_some())
    };
    let mut out: Vec<Own> = Vec::new();
    for (side, inc) in [(SolidSide::A, &setup.inc_a), (SolidSide::B, &setup.inc_b)] {
        let mut edges: Vec<_> = inc.iter().collect();
        edges.sort_unstable_by_key(|(e, _)| e.index());
        for (&e, (vs, fs)) in edges {
            for &v in vs {
                let (cylinders, point) = match *model.vertex(v) {
                    Vertex::CylinderPair {
                        plane,
                        cylinders,
                        rank,
                    } => (cylinders, model.cylinder_pair_point(plane, cylinders, rank)),
                    Vertex::PairCurve { cylinders, rank } => {
                        (cylinders, model.pair_curve_point(cylinders, rank))
                    }
                    _ => continue,
                };
                let [Some(i), Some(j)] = cylinders.map(class) else {
                    return Err(stages());
                };
                let own = of_pair(&mut out, cyls, (i, j));
                if own.at(v).is_some() {
                    continue;
                }
                let Some(PairPoint::Point(p, None)) = point else {
                    return Err(reject(RejectReason::WitnessNotRational));
                };
                own.verts.push((v, p));
            }
            let (ClassIx::Cyl(x), ClassIx::Cyl(y)) = (setup.plane_ix[fs[0]], setup.plane_ix[fs[1]])
            else {
                continue;
            };
            if x == y {
                continue;
            }
            // The two faces, the lower class's first.
            let faces = if x < y {
                [fs[0], fs[1]]
            } else {
                [fs[1], fs[0]]
            };
            let own = of_pair(&mut out, cyls, (x, y));
            let edge =
                read_edge(model, setup, cyls, own, e, side, faces, &class).ok_or_else(stages)?;
            own.edges.push(edge);
        }
    }
    Ok(out)
}

/// The entry of the pair `(i, j)`, made where there is none.
fn of_pair<'o>(out: &'o mut Vec<Own>, cyls: &[WorkingCyl], (i, j): (usize, usize)) -> &'o mut Own {
    let pair = (i.min(j), i.max(j));
    let at = out.iter().position(|o| o.pair == pair).unwrap_or_else(|| {
        out.push(Own {
            pair,
            readings: Reading::both([&cyls[pair.0].def, &cyls[pair.1].def]),
            edges: Vec::new(),
            verts: Vec::new(),
        });
        out.len() - 1
    });
    &mut out[at]
}

/// The edge `e` between the faces `faces`, the lower class's first. `None` where the model does not
/// state it on the curve of the two classes.
#[allow(clippy::too_many_arguments)]
fn read_edge(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &[WorkingCyl],
    own: &Own,
    e: Handle<Edge>,
    side: SolidSide,
    faces: [usize; 2],
    class: &impl Fn(Handle<Surface>) -> Option<usize>,
) -> Option<OwnEdge> {
    let edge = model.edge(e);
    let [low, high] = &own.readings;
    let ends = [own.at(edge.vertices[0])?, own.at(edge.vertices[1])?];
    let (local, same) = match edge.piece {
        EdgePiece::Of {
            about_second,
            place,
        } => {
            let [a, b] = edge.surfaces;
            // The two handles the piece is read by, each in its class's statement of it.
            let from = if about_second { [b, a] } else { [a, b] };
            let stated = |h| stated_in_class(model, &cyls[class(h)?], h);
            let (first, second) = (stated(from[0])?, stated(from[1])?);
            let defs = [&cyls[own.pair.0].def, &cyls[own.pair.1].def];
            let there = restate([&first, &second], defs)?;
            *there.pieces.get(usize::from(place))?
        }
        // A ruling of two parallel cylinders: its vertices say which, and which way it goes up.
        EdgePiece::Only => {
            let PairCurve::Lines(feet) = &low.curve else {
                return None;
            };
            let frame = low.pair.frame();
            let [(at, from), (_, to)] = ends.map(|v| frame.ruling_of(&own.verts[v].1));
            let on = |foot| frame.ruling_of(foot).0.about_seam(&at).is_eq();
            (feet.iter().position(on)?, from.cmp_value(&to).is_lt())
        }
    };
    let closed = matches!(&low.curve, PairCurve::Curve { pieces, .. }
        if matches!(pieces[local].ends, PieceEnds::Closed { .. }));
    // A closed piece no plane cuts has the one vertex, a point of the curve's own.
    let whole = closed
        && ends[0] == ends[1]
        && matches!(model.vertex(edge.vertices[0]), Vertex::PairCurve { .. });

    // Whether each face is its cylinder's sheet `inside` the other cylinder. A face lies to the left of
    // its walk, seen from its outward; seen from outside the cylinder, a piece that runs along `n × n′`
    // (this normal crossed with the other) has the other's inside to its left:
    // `n × (n × n′) = n (n·n′) − n′ |n|²`. Two cylinders that touch along the ruling part no sheet, and
    // the bit is which half of its own the face is: on `+θ` ([`Sheets`]), the left of a walk down
    // the axis seen from outside.
    let inside = |reading: &Reading, local: usize, same: bool, f: usize| -> Option<bool> {
        let row = &setup.planes[f];
        let FaceRow::Cylinder(cyl) = row else {
            return None;
        };
        let face = model.face(row.face()?);
        let walk = std::iter::once(&face.outer)
            .chain(&face.inner)
            .flat_map(|l| &l.half_edges)
            .find(|h| h.edge == e)?;
        let up = walk.forward == same;
        let left_seen_from_outside = match reading.pair.runs(&reading.curve, local)? {
            Orient::Positive => up,
            Orient::Negative | Orient::Zero => !up,
        };
        Some(left_seen_from_outside == (cyl.orient_sign > 0))
    };
    let there = exchanged((&low.pair, &low.curve), (&high.pair, &high.curve))?;
    let &(across, alike) = there.pieces.get(local)?;
    let here = inside(low, local, same, faces[0])?;
    let other = inside(high, across, same == alike, faces[1])?;
    Some(OwnEdge {
        edge: e,
        side,
        local,
        same,
        ends: (!whole).then_some(if same { ends } else { [ends[1], ends[0]] }),
        sheets: Sheets {
            here: [here, !here],
            there: [other, !other],
        },
    })
}

/// **Refuse a point of three cylinders on two faces of one solid and a third of the other**
/// (`CylinderPairEdge`) — the other solid's side face through this one's edge or vertex of two
/// cylinders.
///
/// Every reader after this leans on it: what two side faces share ends on a plane of a boundary or at
/// a named point ([`super::pair_contact::faces_share_a_point`]), and it could end at such a point
/// too, which no plane need hold. `pairs` are the pairs of classes the gate could not part: a point
/// of a third face is on both of the pairs it makes with the two. Where the three axes are parallel
/// they share points only where the pair's ruling is on the third: a vertex of the edge says it, and a
/// third face that ends inside the edge's span is refused where its plane names one point on two pairs
/// ([`super::pair_contact::state_pair_points`]).
pub(super) fn no_three(
    model: &Model,
    setup: &PlaneSetup,
    cyls: &[WorkingCyl],
    pairs: &[(usize, usize)],
    own: &[Own],
) -> Result<(), BoolError> {
    let three = || reject(RejectReason::CylinderPairEdge);
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let near = |a: usize, b: usize| pairs.contains(&(a.min(b), a.max(b)));
    let mut faces = HashMap::new();
    for o in own {
        let (i, j) = o.pair;
        for m in (0..cyls.len()).filter(|&m| m != i && m != j && near(i, m) && near(j, m)) {
            let def = &cyls[m].def;
            let points = match triple_points(&cyls[i].def, &cyls[j].def, def) {
                Some(points) => points,
                None if matches!(o.readings[0].curve, PairCurve::Lines(_))
                    && nacre_exact::parallel_rat(&cyls[i].def.dir(), &def.dir()) =>
                {
                    o.verts
                        .iter()
                        .map(|(_, p)| p)
                        .filter(|p| {
                            nacre_exact::cylinder_radial_side_stated(
                                p,
                                &def.origin(),
                                &def.dir(),
                                def.r2(),
                            ) == Orient::Zero
                        })
                        .cloned()
                        .collect()
                }
                None => return Err(three()),
            };
            if points.is_empty() {
                continue;
            }
            for k in [i, j, m] {
                if let std::collections::hash_map::Entry::Vacant(row) = faces.entry(k) {
                    row.insert(lateral_faces_of(model, setup, &jd, cyls, k)?);
                }
            }
            for p in &points {
                let mut on = [[false; 2]; 3];
                for (on, k) in on.iter_mut().zip([i, j, m]) {
                    *on = faces_hold(&jd, &faces[&k], p)?;
                }
                if (0..2).any(|s| on[0][s] && on[1][s] && on[2][1 - s]) {
                    return Err(three());
                }
            }
        }
    }
    Ok(())
}
