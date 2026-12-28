//! Edges on the curve two cylinders share ([`Curve::PairArc`]) — where they are sampled, and what a
//! lateral they bound asks for when it is drawn.
//!
//! **Such an edge bounds two laterals**, and every sample of a lateral's boundary stands on a column
//! of that face's θ set ([`FaceThetas`]) — here of both faces' at once. No finite set is closed under
//! asking that of every column: a column of one face meets the curve at a point that is a column of
//! the other, whose generator meets another curve at a new column again, and where a face meets two
//! cylinders the two turns together come back to no column they left. So the samples a pair's own
//! curve needs are laid together, before anything is drawn ([`lay_pairs`]), and what else a face
//! turns out to need it asks for when it is drawn ([`ThetaSets::sample`]).

use crate::{
    BUDGET_SLACK, FINEST_CIRCLE, FaceThetas, LiveFaces, ON_RULING, TessConfig, TessError,
    TessOrigin, TessVertex, Tessellation, ThetaSets, Traced, angle_about, asked, loops_of,
    turn_between, twins, vertex_of, widest_turn,
};
use nacre_geom::{Curve, Cylinder, PairArc};
use nacre_math::Point3;
use nacre_store::Handle;
use nacre_topo::{Edge, Face, Model, Reachable, Solid, Vertex};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::{PI, TAU};

/// The curve of edge `e`, where it is one two cylinders share.
pub(crate) fn pair_arc_of(model: &Model, e: Handle<Edge>) -> Option<PairArc> {
    match model.edge_curve(e) {
        Curve::PairArc(c) => Some(*c),
        Curve::Line(_) | Curve::Ellipse(_) => None,
    }
}

/// A lateral a pair arc bounds, and which of the arc's two cylinders is that face's.
type Side = (Handle<Face>, usize);

/// **Where one pair arc is sampled**, and the two laterals that hold its samples.
pub(crate) struct ArcSet {
    curve: PairArc,
    /// The parameters of its samples between its two ends, ascending ([`PairArc::point_at`]).
    places: Vec<f64>,
    /// How many of them were asked for after the arc was laid ([`ThetaSets::sample`]).
    asked: usize,
    /// How near two places are one: [`ON_RULING`] of the narrowest step its pair was walked at.
    near: f64,
    sides: Vec<Side>,
}

/// Put `x` into the ascending `at`, unless one there is within `near` of it.
fn insert_apart(at: &mut Vec<f64>, x: f64, near: f64) -> bool {
    let k = at.partition_point(|&y| y < x);
    let beside = &at[k.saturating_sub(1)..(k + 1).min(at.len())];
    let apart = beside.iter().all(|y| (y - x).abs() > near);
    if apart {
        at.insert(k, x);
    }
    apart
}

/// **Lay every pair arc's samples, and their columns on both faces' θ sets.**
///
/// The curve two cylinders share has up to four runs, one for each pair of signs of the two sines,
/// and all of them go over one parameter, the depth ([`PairArc::depth_span`]). The points at one
/// depth stand on the same two generators of either cylinder. So the edges of a pair are sampled at
/// one set of depths, and the two rims a drill leaves, or the parts of one, stand on common
/// generators of both faces — what a band between two curves needs ([`FaceThetas`]).
///
/// **One set per solid and pair of surfaces**, never per surface alone: a boolean reuses its
/// operands' surfaces, and a face's samples may not change with what is meshed beside its solid
/// ([`crate::tessellate_solids`]). It is counted from one end of the pair: an edge that names the
/// two cylinders the other way round counts from the other, and its depths are turned.
///
/// The set is the depth of every vertex the pair's edges end at, and the walked depths
/// ([`walk_depths`]) that stand apart from those. Of the edges joining the same two vertices an arc
/// has a sample between its ends, as a circle's does (`theta_sets`).
///
/// [`TessError::OverBudget`] where the budget asks more depths than [`FINEST_CIRCLE`].
pub(crate) fn lay_pairs(
    model: &Model,
    cfg: &TessConfig,
    solids: &[Handle<Solid>],
    reach: &Reachable,
    live: &LiveFaces<'_>,
    sets: &mut ThetaSets,
) -> Result<(), TessError> {
    if !reach.edges.iter().any(|&e| pair_arc_of(model, e).is_some()) {
        return Ok(());
    }
    let mut sides: HashMap<Handle<Edge>, Vec<Side>> = HashMap::new();
    for &(fh, face) in live {
        let Some(cyl) = model.surface_cache(face.surface).cylinder() else {
            continue;
        };
        for he in loops_of(face).flat_map(|lp| &lp.half_edges) {
            if let Some(c) = pair_arc_of(model, he.edge) {
                let side = (fh, usize::from(*cyl != c.cylinders()[0]));
                let held = sides.entry(he.edge).or_default();
                if !held.contains(&side) {
                    held.push(side);
                }
            }
        }
    }
    // Once a solid, however often the caller lists it: laid again its arcs would have no sides left
    // to take, and a sample asked for later would stand on no face's column.
    let mut laid = HashSet::new();
    for &solid in solids.iter().filter(|&&s| laid.insert(s)) {
        let edges = model.reachable_from(&[solid]).edges;
        let twins = twins(model, &edges);
        let mut in_order: Vec<Handle<Edge>> = edges.into_iter().collect();
        in_order.sort_unstable_by_key(|e| e.index());
        let mut pairs: BTreeMap<[u32; 2], Vec<PairEdge>> = BTreeMap::new();
        for edge in in_order {
            let Some(curve) = pair_arc_of(model, edge) else {
                continue;
            };
            let [a, b] = model.edge(edge).surfaces.map(|s| s.index());
            let own = pairs.entry([a.min(b), a.max(b)]).or_default();
            own.push(PairEdge {
                edge,
                curve,
                sides: sides.remove(&edge).unwrap_or_default(),
                twin: twins.contains(&edge),
            });
        }
        for own in pairs.into_values() {
            lay_pair(model, cfg, sets, own)?;
        }
    }
    Ok(())
}

/// One edge of a pair, as [`lay_pair`] reads it.
struct PairEdge {
    edge: Handle<Edge>,
    curve: PairArc,
    sides: Vec<Side>,
    /// Another edge of the solid joins the same two vertices.
    twin: bool,
}

/// [`lay_pairs`] for the edges of one solid on one pair of surfaces.
fn lay_pair(
    model: &Model,
    cfg: &TessConfig,
    sets: &mut ThetaSets,
    own: Vec<PairEdge>,
) -> Result<(), TessError> {
    let pair = own[0].curve;
    let span = pair.depth_span();
    let turned = |c: &PairArc| c.cylinders()[0] != pair.cylinders()[0];
    // A depth of `c`'s in the pair's count, and back.
    let count = |c: &PairArc, u: f64| if turned(c) { span - u } else { u };
    let walked = walk_depths(cfg, &pair).ok_or(TessError::OverBudget)?;
    let narrowest = walked
        .windows(2)
        .map(|w| w[1] - w[0])
        .fold(f64::INFINITY, f64::min);
    let near = ON_RULING * narrowest;

    // A vertex's depth is read once, whichever edge comes to it first.
    let mut depths: Vec<f64> = Vec::new();
    let mut read: HashSet<Handle<Vertex>> = HashSet::new();
    for PairEdge { edge, curve, .. } in &own {
        let ends = [0.0, curve.length()];
        for (v, t) in model.edge(*edge).vertices.into_iter().zip(ends) {
            if read.insert(v) {
                insert_apart(&mut depths, count(curve, curve.depth_at(t)), near);
            }
        }
    }
    for u in walked {
        insert_apart(&mut depths, u, near);
    }
    let places = |depths: &[f64], c: &PairArc| -> Vec<f64> {
        let length = c.length();
        let mut at = Vec::new();
        for s in depths.iter().flat_map(|&u| c.places_at_depth(count(c, u))) {
            if s > near && s < length - near {
                insert_apart(&mut at, s, near);
            }
        }
        // No place between the ends of so short an arc is apart from both.
        if at.is_empty() && length <= 2.0 * near {
            at.push(length / 2.0);
        }
        at
    };
    for PairEdge { curve, twin, .. } in &own {
        if *twin && places(&depths, curve).is_empty() {
            let middle = curve.depth_at(curve.length() / 2.0);
            insert_apart(&mut depths, count(curve, middle), 0.0);
        }
    }

    // Every depth stands on both faces, on each side of the common perpendicular.
    let mut faces: Vec<Side> = Vec::new();
    for PairEdge { curve, sides, .. } in &own {
        for &(fh, i) in sides {
            let side = (fh, if turned(curve) { 1 - i } else { i });
            if !faces.contains(&side) {
                faces.push(side);
            }
        }
    }
    for &(fh, i) in &faces {
        let set = sets.face_mut(fh);
        for &u in &depths {
            for theta in pair.angles_at_depth(u)[i] {
                set.hold(theta);
            }
        }
    }
    for PairEdge {
        edge, curve, sides, ..
    } in own
    {
        let arc = ArcSet {
            places: places(&depths, &curve),
            asked: 0,
            curve,
            near,
            sides,
        };
        for &s in &arc.places {
            sets.hold_sides(&arc.curve, &arc.sides, s);
        }
        sets.arcs.insert(edge, arc);
    }
    Ok(())
}

/// **The depths one pair's curve is sampled at**, ascending from `0` to [`PairArc::depth_span`], or
/// `None` where there would be more than [`FINEST_CIRCLE`] of them.
///
/// Each step holds the budget on every run the curve can have over it, whichever of them an edge
/// has: the two laterals' normals part by no more than the angular budget; the chord parts from the
/// curve's direction at either end by no more than half of it, so two chords in a row turn by no
/// more than the whole; and the curve stands off the chord by no more than the chord budget. The
/// angular budget here is [`widest_turn`].
///
/// **The step is tested where it is read, not bounded**: the curve's points at a quarter, a half and
/// three quarters of it, and its directions at the ends. What is laid is measured from outside
/// (`kinked_edges`, `sagging_edges`).
fn walk_depths(cfg: &TessConfig, c: &PairArc) -> Option<Vec<f64>> {
    const RUNS: [[bool; 2]; 4] = [[false, false], [false, true], [true, false], [true, true]];
    let angle = widest_turn(cfg);
    let tol = asked(cfg.tol).unwrap_or(f64::INFINITY);
    let fits = |u: f64, v: f64| {
        let (a, b) = (c.angles_at_depth(u), c.angles_at_depth(v));
        (0..2).all(|i| (a[i][0] - b[i][0]).abs() <= angle)
            && RUNS.iter().all(|&run| {
                let ((p, from), (q, to)) = (c.run_at_depth(u, run), c.run_at_depth(v, run));
                let chord = q - p;
                let length = chord.norm();
                let off = |part: f64| {
                    let d = c.run_at_depth(u + (v - u) * part, run).0 - p;
                    if length == 0.0 {
                        d.norm()
                    } else {
                        d.cross(chord).norm() / length
                    }
                };
                turn_between(from, chord).max(turn_between(chord, to)) <= angle / 2.0 * BUDGET_SLACK
                    && [0.25, 0.5, 0.75].into_iter().all(|part| off(part) <= tol)
            })
    };
    let span = c.depth_span();
    let mut out = vec![0.0];
    let mut u = 0.0;
    while u < span {
        let left = span - u;
        let mut step = left.min(angle);
        while !fits(u, u + step) {
            step *= 0.8;
            if u + step == u {
                return None;
            }
        }
        // The end is reached by one step, or by two alike rather than one and its crumb.
        u = if step >= left {
            span
        } else if left - step < step / 2.0 {
            u + left / 2.0
        } else {
            u + step
        };
        out.push(u);
        if out.len() > FINEST_CIRCLE {
            return None;
        }
    }
    Some(out)
}

impl ThetaSets {
    /// The set of a live lateral.
    fn face_mut(&mut self, fh: Handle<Face>) -> &mut FaceThetas {
        let set = self.faces.get_mut(&fh);
        set.expect("every live cylindrical face has a set")
    }

    /// Hold a column on each of `sides` where the arc stands at `s`.
    fn hold_sides(&mut self, curve: &PairArc, sides: &[Side], s: f64) -> bool {
        let theta = curve.angles_at(s);
        let mut grew = false;
        for &(fh, i) in sides {
            grew |= self.face_mut(fh).hold(theta[i]);
        }
        grew
    }

    /// Hold the column of a sample a band's cut put on pair arc `e` at `s`, on the lateral across
    /// the arc from `cut` — whether the set grew. The cut's own face does not take it: its lattice
    /// is withheld along the cut, which is boundary.
    pub(crate) fn hold_across(&mut self, e: Handle<Edge>, s: f64, cut: Handle<Face>) -> bool {
        let arc = &self.arcs[&e];
        let across: Vec<Side> = arc
            .sides
            .iter()
            .copied()
            .filter(|side| side.0 != cut)
            .collect();
        let curve = arc.curve;
        self.hold_sides(&curve, &across, s)
    }

    /// **Sample pair arc `e` at `s` too**, and hold the columns there on both its faces — `false`,
    /// and nothing changed, where a sample or an end stands within the arc's nearness of it, or the
    /// arc was given as many as [`FINEST_CIRCLE`] this way.
    ///
    /// The samples the arc was laid with are not counted: they are as many for each run it goes over,
    /// so an arc over two runs can start past that number, and would be refused its first asking.
    pub(crate) fn sample(&mut self, e: Handle<Edge>, s: f64) -> bool {
        let arc = self.arcs.get_mut(&e).expect("the caller's arc is laid");
        let near = arc.near;
        if arc.asked >= FINEST_CIRCLE
            || s <= near
            || s >= arc.curve.length() - near
            || !insert_apart(&mut arc.places, s, near)
        {
            return false;
        }
        arc.asked += 1;
        let (curve, sides) = (arc.curve, arc.sides.clone());
        self.hold_sides(&curve, &sides, s);
        true
    }
}

/// A pair arc's polyline: its two vertices and its samples, a closed one's vertex once
/// (`sample_edges`). A sample's `t` is the arc's own parameter.
pub(crate) fn sample_arc(
    t: &mut Tessellation,
    vmap: &mut HashMap<Handle<Vertex>, Handle<TessVertex>>,
    model: &Model,
    edge: Handle<Edge>,
    arc: &ArcSet,
) -> Vec<Handle<TessVertex>> {
    let [v0, v1] = model.edge(edge).vertices;
    let mut poly = vec![vertex_of(t, vmap, model, v0)];
    for &s in &arc.places {
        poly.push(t.vertices.push(TessVertex {
            pos: arc.curve.point_at(s),
            origin: TessOrigin::OnEdge { edge, t: s },
        }));
    }
    if v1 != v0 {
        poly.push(vertex_of(t, vmap, model, v1));
    }
    poly
}

/// The parameter at place `at` of a pair arc's polyline — its sample's, or an end's
/// (`Traced::at` counts a closed arc's vertex at both).
pub(crate) fn place_on(
    t: &Tessellation,
    curve: &PairArc,
    poly: &[Handle<TessVertex>],
    at: usize,
) -> f64 {
    match poly.get(at).map(|&h| t.vertices.get(h).origin) {
        Some(TessOrigin::OnEdge { t, .. }) => t,
        Some(_) if at == 0 => 0.0,
        _ => curve.length(),
    }
}

/// The parameter between `a` and `b` where `past` turns true, `a` being before it and `b` past it.
fn bisect(mut a: f64, mut b: f64, past: impl Fn(f64) -> bool) -> f64 {
    // Past the last bit of any step a sample leaves.
    for _ in 0..80 {
        let m = (a + b) / 2.0;
        if past(m) {
            b = m;
        } else {
            a = m;
        }
    }
    (a + b) / 2.0
}

/// Where `curve` crosses `cyl`'s generator at angle `number`, between the parameters `a` and `b`,
/// which stand at the angles it gives them there — `None` where both are on one side of it, or
/// either is within `near` of it.
fn on_generator(
    cyl: &Cylinder,
    curve: &PairArc,
    number: f64,
    [a, b]: [f64; 2],
    near: f64,
) -> Option<f64> {
    let off = |s: f64| {
        let d = (angle_about(cyl, curve.point_at(s)) - number).rem_euclid(TAU);
        if d > PI { d - TAU } else { d }
    };
    let (fa, fb) = (off(a), off(b));
    // Opposite signs half a turn away are the generator across the axis.
    if fa * fb > 0.0 || fa.abs().min(fb.abs()) < near || (fa - fb).abs() > PI {
        return None;
    }
    Some(bisect(a, b, |s| (off(s) > 0.0) != (fa > 0.0)))
}

/// Where a band's cut at `number` crosses the step arriving at `step` of a pair arc: the parameter
/// and the point ([`crate::band_cut`]).
pub(crate) fn arc_on_cut(
    t: &Tessellation,
    cyl: &Cylinder,
    curve: &PairArc,
    step: Traced,
    number: f64,
) -> Option<(f64, Point3)> {
    let poly = &t.by_edge[&step.edge];
    let before = if step.forward {
        step.at - 1
    } else {
        step.at + 1
    };
    let ends = [before, step.at].map(|at| place_on(t, curve, poly, at));
    let s = on_generator(cyl, curve, number, ends, 0.0)?;
    Some((s, curve.point_at(s)))
}

/// One chord of a pair arc on a face's boundary: its edge, its curve, and its two samples with their
/// parameters, along the arc.
pub(crate) struct ArcChord {
    edge: Handle<Edge>,
    curve: PairArc,
    ends: [(Handle<TessVertex>, f64); 2],
}

impl ArcChord {
    /// The parameter halfway along.
    fn middle(&self) -> f64 {
        (self.ends[0].1 + self.ends[1].1) / 2.0
    }
}

/// Every chord of `face`'s pair arcs.
pub(crate) fn arc_chords(t: &Tessellation, model: &Model, face: &Face) -> Vec<ArcChord> {
    let mut out = Vec::new();
    for he in loops_of(face).flat_map(|lp| &lp.half_edges) {
        let Some(curve) = pair_arc_of(model, he.edge) else {
            continue;
        };
        let poly = &t.by_edge[&he.edge];
        let [v0, v1] = model.edge(he.edge).vertices;
        let steps = poly.len() - usize::from(v0 != v1);
        out.extend((0..steps).map(|k| ArcChord {
            edge: he.edge,
            curve,
            ends: [k, k + 1].map(|at| (crate::walked(poly, at), place_on(t, &curve, poly, at))),
        }));
    }
    out
}

/// **Every arc chord of a lateral with a vertex of the face behind it — between the arc and its
/// chord — and the parameter at the arc's middle**, for the arc to be sampled at.
///
/// [`crate::samples_behind_chords`]' question on a lateral, of the vertices alone: there every circle
/// and ellipse stands at each vertex's column, so no vertex is between one and its chord; a pair arc
/// doubles back in θ, and a corner two flat faces leave beside it can be. What is drawn then is a
/// face of another shape, or one inside out, so a face with such a chord is not drawn in this round.
/// The boundary through any other sample behind one goes back out through the chord, where the two
/// do not touch at the chord's own end: chords that cross, and asked for as that ([`middles_of`]).
///
/// Read on the cylinder unrolled, the height along the axis and the length around it from the
/// chord's first end: the vertex's place along the chord, and the arc's own point at that place.
pub(crate) fn vertices_behind_arcs(
    t: &Tessellation,
    cyl: &Cylinder,
    chords: &[ArcChord],
    boundary: &[Handle<TessVertex>],
) -> Vec<(Handle<Edge>, f64)> {
    let corners: Vec<Handle<TessVertex>> = boundary
        .iter()
        .copied()
        .filter(|&h| matches!(t.vertices.get(h).origin, TessOrigin::OnVertex(_)))
        .collect();
    let behind = |chord: &ArcChord| {
        let [(first, s0), (last, s1)] = chord.ends;
        let from = angle_about(cyl, t.vertices.get(first).pos);
        let unrolled = |p: Point3| {
            let d = (angle_about(cyl, p) - from).rem_euclid(TAU);
            let around = if d > PI { d - TAU } else { d };
            let height = (p - cyl.axis().origin()).dot(cyl.axis().direction());
            [height, cyl.radius() * around]
        };
        let [a, b] = [first, last].map(|h| unrolled(t.vertices.get(h).pos));
        let d = [b[0] - a[0], b[1] - a[1]];
        // A point's share of the way along the chord, and which side of it, scaled by its length.
        let split = |p: Point3| {
            let q = unrolled(p);
            let e = [q[0] - a[0], q[1] - a[1]];
            (
                (e[0] * d[0] + e[1] * d[1]) / (d[0] * d[0] + d[1] * d[1]),
                d[0] * e[1] - d[1] * e[0],
            )
        };
        corners.iter().any(|&h| {
            if h == first || h == last {
                return false;
            }
            let (along, off) = split(t.vertices.get(h).pos);
            along > 0.0 && along < 1.0 && {
                let s = bisect(s0, s1, |s| split(chord.curve.point_at(s)).0 >= along);
                let arc = split(chord.curve.point_at(s)).1;
                off * arc > 0.0 && off.abs() < arc.abs()
            }
        })
    };
    let asking = chords.iter().filter(|c| behind(c));
    asking.map(|c| (c.edge, c.middle())).collect()
}

/// The parameter at the middle of the arc chord joining two samples, for each of `segments` that is
/// one — what two chords passing through each other in a lateral's chart ask for. A circle, a ruling
/// and an ellipse are level, upright and single-valued there and cannot cross; a pair arc can, so
/// the ask is its own.
pub(crate) fn middles_of(
    chords: &[ArcChord],
    segments: impl Iterator<Item = [Handle<TessVertex>; 2]>,
) -> Vec<(Handle<Edge>, f64)> {
    let joins = |c: &ArcChord, [a, b]: [Handle<TessVertex>; 2]| {
        let [(p, _), (q, _)] = c.ends;
        (p, q) == (a, b) || (p, q) == (b, a)
    };
    segments
        .flat_map(|s| chords.iter().filter(move |c| joins(c, s)))
        .map(|c| (c.edge, c.middle()))
        .collect()
}

/// **What a triangle outside the budget asks for**: where the generator through one corner crosses
/// an arc chord that ends at another, a sample there.
///
/// Such a triangle spans two curves sampled at different θs: the generator of one curve's sample
/// meets the other curve between two of its samples, and the band leans between them. The sample
/// that puts both on one generator is already on one of them; only a generator of a vertex the mesh
/// has is asked for, so nothing is halved without end (`docs/design.md`, the rejected rules). A
/// crossing within `near` of a chord's end stands on that end's column already.
pub(crate) fn columns_across(
    t: &Tessellation,
    cyl: &Cylinder,
    chords: &[ArcChord],
    near: f64,
    corners: [Handle<TessVertex>; 3],
) -> Vec<(Handle<Edge>, f64)> {
    let mut wanted = Vec::new();
    for x in corners {
        let number = angle_about(cyl, t.vertices.get(x).pos);
        for c in chords {
            let [(p, s0), (q, s1)] = c.ends;
            if corners.iter().any(|&y| y != x && (y == p || y == q)) {
                let s = on_generator(cyl, &c.curve, number, [s0, s1], near);
                wanted.extend(s.map(|s| (c.edge, s)));
            }
        }
    }
    wanted
}
