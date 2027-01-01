use super::*;
use crate::planes::WorldNum;
/// The parity every clear ray reports. The ring is simple, so they must all agree; a golden
/// says so, which is a second machine for free.
///
/// `v` is a named point on plane `p`, either kind of name, and it casts along `p ∩ q` for each plane
/// `q` of its name other than `p` — one rule for both kinds. A pierce name whose pair holds `p`
/// casts along its own pair's line; one whose pair does not lies on `p ∩ q` for each plane `q` of
/// the pair, and is placed there as every ray places its origin ([`pin_for`]): another plane of the
/// pair that cuts the line pins it at a three-plane point, and where the pair's planes and `p`
/// hold one line (a pencil) the cylinder does. Which pair names the point is the alias table's
/// choice, so a rule that cast only along the pair's own line would read the point or not by the
/// operands' order.
pub(crate) fn every_ray<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    v: NodeId,
    ring: &[RingEdge<N>],
) -> Result<Vec<bool>, BoolError> {
    let rays: Vec<usize> = name_planes(jd, v).into_iter().filter(|&x| x != p).collect();
    if ring_below_floor(ring) {
        return Err(reject(RejectReason::DegenerateRing));
    }
    // **The unnameable check is the walk's, so it is asked per `qa` rather than once up
    // front**: a ring carrying a node the walk cannot read is refused by the first ray that
    // actually asks, not before any ray is cast. The two readings differ only when *every* `qa`
    // answers `AllOn` — a ring lying in every cut plane, which for a pierce name's one ray is a
    // ring lying on that line's other plane.
    //
    // A **ring**, not a probe list: `ring_against_plane` reads it as a cyclic sign sequence, so
    // a dropped member would be a different polygon answered about confidently — which is why the
    // walk is handed the ring **whole** and answers `Unnameable` for the ring rather than letting
    // a caller drop a node (see [`three_plane_probes`], where dropping *is* honest).
    let nodes: Vec<NodeId> = ring.iter().map(|e| e.node).collect();
    let mut out = Vec::new();
    'rays: for qa in rays {
        // Where the ring meets the line — the reading every road that walks a plane face's ring
        // along a line shares, with the whole cylinder table ([`ClassLine`]).
        //
        // **A straight edge's `Crossing` needs no per-edge derivation.** "Is `X = {P, Q_a, R}` strictly inside
        // the edge", asked with two `order_along`s — `a` the sign of `X − From` along `P ∩ R` and
        // `b` that of `X − To`, both normalized to the same direction on the same line — holds iff
        // `a·b < 0` iff `From` and `To` lie on opposite sides of `Q_a`, which the walk already
        // knows from their sides. The parallel guard goes with it: an edge
        // whose line is parallel to `P ∩ Q_a` has both endpoints on one side and is not a crossing.
        let line = ClassLine::new(jd, cyls, p, qa, &nodes, |i| (&ring[i].carrier).into());
        let features = match line.walk() {
            RingWalk::Met(f) => f,
            RingWalk::Unnameable => return Err(reject(RejectReason::PierceVertexUnnamed)),
            RingWalk::AllOn => continue, // the whole ring lies on `Q_a`
        };
        // Where `v` sits on the line, by the rule every handle on a line takes ([`pin_for`]): a
        // three-plane name by one of its own planes that cuts `p ∩ qa` — when `p` is not among
        // them one of the other two can hold the line (a pencil), and read there it orders nothing
        // — and a pierce name by its cylinder where both its planes hold this line.
        let v_at = end_on_line(jd, p, qa, v).ok_or_else(|| reject(RejectReason::RingNaming))?;
        // A pierce `v` is placed once per ray; a point the table cannot place casts no ray.
        let v_line = match v_at {
            PointOn::Class(_) => None,
            PointOn::Pierce(_) => match on_line(jd, cyls, p, qa, v_at) {
                Some(l) => Some(l),
                None => continue,
            },
        };
        // Where a point on the line lies against `v` along `n_P × n_Qa` ([`order_on`]). Runs and
        // crossings both ask it.
        let against_v = |at: PointOn| -> Result<i8, BoolError> {
            match &v_line {
                None => order_on(jd, cyls, p, qa, at, v_at),
                Some(vl) => {
                    locate(jd, cyls, p, qa, at).and_then(|a| order_located(jd, p, qa, &a, vl))
                }
            }
            .ok_or_else(|| reject(RejectReason::WitnessNotRational))
        };
        // **A ray grazing an arc at `v` is on the ring.** The walk counts a tangent as no crossing,
        // and runs and crossings are the only other places `v` can meet the ring, so the touch
        // strictly inside an arc is read as the chord test reads it ([`arc_touch`]); one at `v` is
        // the boundary. A ray whose touch cannot be read is not cast, as one whose origin or run end
        // cannot be placed: were `v` on the arc, another ray through it crosses the circle there
        // (only one line through a point of a circle is tangent to it) and meets `v` as a crossing.
        for i in 0..nodes.len() {
            if let LineCarrier::Arc { cyl, ccw } = (&ring[i].carrier).into() {
                let ends = [nodes[i], nodes[(i + 1) % nodes.len()]];
                match arc_touch(jd, cyls, qa, p, cyl, ccw, ends) {
                    Some(Some(at)) if against_v(PointOn::Pierce(at))? == 0 => {
                        return Err(reject(RejectReason::PointOnRing));
                    }
                    Some(_) => {}
                    None => continue 'rays,
                }
            }
        }
        // Which side of `v` each run sits on, and whether the ring crossed the line there at all.
        // A run is one interval of the line and the ring is simple, so it cannot double back
        // inside itself: its two ends bracket it, and ends that disagree mean `v` is *between*
        // them — on the ring.
        let mut run_hits: Vec<i8> = Vec::new();
        let mut unnameable = false;
        for f in &features {
            let Feature::Run {
                first,
                len,
                flanks_differ,
                ..
            } = *f
            else {
                continue;
            };
            let ends = [first, (first + len - 1) % nodes.len()];
            // A node on the line is a crossing point in its own right, pinned there by the one
            // rule ([`pin_for`]): a plane of its own that cuts the line, or — for a pierce name both
            // of whose planes hold the line — its cylinder. A three-plane name nothing of its own
            // pins here (every plane of it holds the line) leaves this ray uncast.
            let pin = |i: usize| end_on_line(jd, p, qa, nodes[i]);
            let (Some(lo), Some(hi)) = (pin(ends[0]), pin(ends[1])) else {
                unnameable = true;
                break;
            };
            let o = [against_v(lo)?, against_v(hi)?];
            if o[0] != o[1] || o[0] == 0 {
                return Err(reject(RejectReason::PointOnRing)); // `v` inside the run, or one of it
            }
            run_hits.push(if flanks_differ { o[0] } else { 0 });
        }
        if unnameable {
            continue;
        }
        // Where each crossing lies against `v`, once, in ring order — so the first refusal is the
        // one met first along the ring, as a pass per direction met it. A plane wall's crossing is
        // the point `{P, Q_a, wall}`; an arc's is the pierce point the walk counted.
        // Crossings strictly ahead of `v` along `+d` and along `−d`.
        let mut ahead = [0usize; 2];
        for f in &features {
            let Feature::Crossing { edge, nth, .. } = *f else {
                continue; // runs are counted above
            };
            let at = line.crossing(edge, nth).map_err(|c| reject(c.reason()))?;
            let o = against_v(at)?;
            if o == 0 {
                return Err(reject(RejectReason::PointOnRing)); // `X == v`, inside an edge
            }
            ahead[usize::from(o < 0)] += 1;
        }
        for (k, dir) in [1i8, -1].into_iter().enumerate() {
            let crossings = run_hits.iter().filter(|&&o| o == dir).count() + ahead[k];
            out.push(crossings % 2 == 1);
        }
    }
    Ok(out)
}

/// What a refusal of [`every_ray`] says of the point it was asked about — [`ray_refusal`]'s answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RayRefusal {
    /// A ray's origin lies on the ring (`PointOnRing`): the point is on the boundary.
    OnRing,
    /// Every ray grazed (`NoClearRay`), or a ray's line could not reckon a node, an arc or a
    /// crossing's name off that ray's plane (`PierceVertexUnnamed` — a plane with no narrow world
    /// statement, an exact solve past `Rat`). Another point, casting along other planes, may answer.
    NoRay,
    /// A point on a ray's line could not be ordered against the origin exactly
    /// (`WitnessNotRational`) — a value that ray needs could not be formed. Another point may
    /// answer; if none does, the arithmetic is the honest name.
    Unformed,
}

impl RayRefusal {
    /// The refusal as a reading of the point: on the ring is the boundary, the other two are why
    /// the rays could not say.
    pub(crate) fn read(self) -> RingRead {
        match self {
            RayRefusal::OnRing => RingRead::At(nacre_geom::intersect::RingSide::OnBoundary),
            RayRefusal::NoRay => RingRead::Cannot(Said::Abstain),
            RayRefusal::Unformed => RingRead::Cannot(Said::Unformed),
        }
    }
}

/// **What [`every_ray`]'s refusal means** — the one reading of it, shared by every road that asks a
/// point against a ring: a point on the ring, one whose rays could not be cast or walked, and one
/// whose ray needed a value that could not be formed are that point's circumstance; a ring that
/// bounds nothing or whose names do not chain (`DegenerateRing`, `RingNaming`) is the ring's, and is
/// raised.
pub(crate) fn ray_refusal(e: BoolError) -> Result<RayRefusal, BoolError> {
    match &e {
        BoolError::Rejected {
            reason: RejectReason::PointOnRing,
            ..
        } => Ok(RayRefusal::OnRing),
        BoolError::Rejected {
            reason: RejectReason::NoClearRay | RejectReason::PierceVertexUnnamed,
            ..
        } => Ok(RayRefusal::NoRay),
        BoolError::Rejected {
            reason: RejectReason::WitnessNotRational,
            ..
        } => Ok(RayRefusal::Unformed),
        _ => Err(e),
    }
}

/// **Does the open segment between two named points on `P ∩ w` meet this face's material?**
///
/// [`every_ray`]'s sibling, and not its copy. That one asks about a **point** and may bail with
/// `PointOnRing` when the point lands on the boundary — here the two endpoints are *expected* to,
/// because the defect this answers is an edge whose ends sit on a face's ring while its middle
/// crosses the interior. An interval query has no candidate to fall back to, so every case that one
/// declines has to become a value.
///
/// **One algorithm, no special cases.** The rings meet the line `P ∩ w` at a set of places; the
/// two unbounded ends of the line are outside the face and each genuine crossing flips that, so the
/// line reads **outside / inside / outside / …**. The answer is whether any *inside* stretch
/// overlaps the open `(u, v)`. Written as branches — "is there a crossing between them", "is it in
/// a hole" — each branch re-derives a piece of that structure and loses another. Read as one
/// alternation it also subsumes the endpoint test: an endpoint strictly inside puts `u` in an
/// inside stretch.
///
/// **A touch is the closed region's, and it does not flip.** Where the line is tangent to a curved
/// bound — a circle, or an arc at a point strictly inside it ([`arc_touch`]) — it meets the face's
/// closed region at a point and leaves on the side it came from. A touch strictly inside `(u, v)`
/// is a point of the edge on the face that no vertex names, and answers `true` whatever the
/// alternation says; a touch at `u` or `v` is that vertex's, and the self-touch point arm asks it
/// (`named_point_in_face` — on a circle, its name is a pierce name, read by what it carries).
///
/// **Holes come along for free.** All bounds go into one bag: the bounds of a face are disjoint, so
/// even-odd over the union *is* the material region (a point inside a hole has crossed twice) — the
/// rule `design.md` states one dimension down for 2D sketches. A circle meets the line at the
/// two points where it crosses the circle's cylinder ([`class_line_meets_cylinder`] — a tangent line
/// touches without crossing), and they toggle like any crossing — a hole's and a cap disk's outer
/// circle alike, the line's two unbounded ends outside either way. On a face bounded outside by
/// polygons, hole circles are read only when the polygon bounds alone leave an inside stretch
/// overlapping the segment: a hole only takes material away, so a «no» needs no hole, and asking
/// one can fail where the answer needed none. On a face bounded outside by a circle every circle
/// is read. A circle of a cylinder the gate passed `w` silent about is not read at all: the line
/// misses it where the whole cylinder lies beside `w`'s plane, and on the other silences `w`'s
/// faces stand apart from every lateral box, one of which holds the circle.
///
/// **A `Run` is a stretch, not a place.** `Run { len >= 2 }` means the boundary *lies along* the
/// line, so it occupies an interval where the segment would be **on** the face rather than inside
/// it — two faces sharing an edge, which is ordinary adjacency. Those stretches are boundary and
/// are not counted as inside; `flanks_differ` still says whether crossing the run flips the side,
/// which is the rule the tracer and the ray caster already read a ring with.
///
/// **A ring a cylinder trimmed is read as the tracer reads it** — through [`ClassLine`] with the
/// whole cylinder table, so a pierce corner is sided by [`side_of`]'s pierce arm and an arc's and
/// a ruling's crossings are counted and named; a run's ends are pinned by [`pin_for`], a pierce
/// corner by the plane of its own pair that cuts the line. No part of that reading sits
/// behind the gate: one of the edge's own faces may lie on `P` facing the other way (a box's
/// bottom over a bore, beside the plate's top), the other may then stand parallel to the
/// cylinder's axis, which the gate passes, and the line crosses the ring's arc.
///
/// **The segment's own two ends are pinned by the same rule** ([`pin_for`]), so an end a cylinder
/// made is asked like a three-plane one: a lateral's own ruling edge, its ends pierce points of the
/// flat face it bounds and a cap, is pinned by the cap. An end the rule does not pin is
/// `RingNaming`. A pencil — planes beyond `P` and `w` holding the edge's line — names a pierce end
/// by whichever pair of them the faces' order gave it, and both planes of that pair hold the line:
/// its cylinder pins it there, and the end is placed by solving its own pair, which reads the
/// point's coordinates along the line rather than the root's label.
pub(crate) fn segment_meets_face<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    p: usize,
    w: usize,
    u: NodeId,
    v: NodeId,
    face: &CompFace<N>,
) -> Result<bool, BoolError> {
    let (Some(hu), Some(hv)) = (end_on_line(jd, p, w, u), end_on_line(jd, p, w, v)) else {
        return Err(reject(RejectReason::RingNaming));
    };
    // Two places on the line, ordered ([`order_on`]).
    let order = |a: PointOn, b: PointOn| -> Result<i8, BoolError> {
        order_on(jd, cyls, p, w, a, b).ok_or_else(|| reject(RejectReason::WitnessNotRational))
    };
    // Every place a bound meets the line: `[lo, hi]` (equal for a crossing at a point) and whether
    // passing it flips inside/outside.
    let mut events: Vec<([PointOn; 2], bool)> = Vec::new();
    // Every place the line touches a curved bound without crossing it — a point of the face's
    // closed region that no vertex names.
    let mut touches: Vec<PointOn> = Vec::new();
    let mut circles: Vec<&nacre_exact::Cylinder<N>> = Vec::new();
    for bound in core::iter::once(&face.outer).chain(&face.inner) {
        let ring = match bound {
            BoundEdges::Ring(ring) => ring,
            BoundEdges::Circle(def) => {
                circles.push(def);
                continue;
            }
            // Loops bound a cylinder, never a plane — a producer error, not an input.
            BoundEdges::Lateral(_) => return Err(reject(RejectReason::RingNaming)),
        };
        // A ring, whole: the walk reads it as a cyclic sign sequence — see [`three_plane_probes`]
        // for where dropping a node *is* honest.
        let nodes: Vec<NodeId> = ring.iter().map(|e| e.node).collect();
        let line = ClassLine::new(jd, cyls, p, w, &nodes, |i| (&ring[i].carrier).into());
        for i in 0..nodes.len() {
            if let LineCarrier::Arc { cyl, ccw } = (&ring[i].carrier).into() {
                // A class the gate passed silent about the cylinder is not asked: where the whole
                // cylinder lies beside its plane the line misses the arc, and on the other silences
                // every face on it stands apart from every lateral face's box — the class's plane
                // may cut the cylinder, but this segment lies on such a face, outside the box that
                // holds the arc.
                if cyls.get(cyl).is_some_and(|c| c.is_silent(w)) {
                    continue;
                }
                let ends = [nodes[i], nodes[(i + 1) % nodes.len()]];
                match arc_touch(jd, cyls, w, p, cyl, ccw, ends) {
                    Some(Some(at)) => touches.push(PointOn::Pierce(at)),
                    Some(None) => {}
                    None => return Err(reject(RejectReason::WitnessNotRational)),
                }
            }
        }
        let features = match line.walk() {
            RingWalk::Met(f) => f,
            RingWalk::Unnameable => return Err(reject(RejectReason::PierceVertexUnnamed)),
            // The whole ring lies on `w`: this face's boundary is the line itself, and the
            // alternation has no crossings to read. Refusing to guess.
            RingWalk::AllOn => return Err(reject(RejectReason::PointOnRing)),
        };
        for f in &features {
            match *f {
                Feature::Crossing { edge, nth, .. } => {
                    let at = line.crossing(edge, nth).map_err(|c| reject(c.reason()))?;
                    events.push(([at; 2], true));
                }
                Feature::Run {
                    first,
                    len,
                    flanks_differ,
                    ..
                } => {
                    let ends = [first, (first + len - 1) % nodes.len()];
                    // A run's end is pinned on the line by the one rule ([`pin_for`]): a pierce
                    // corner — the end of a ruling the line runs along, when the line is parallel
                    // to the axis — by the plane of its own pair that cuts the line.
                    let pin = |i: usize| end_on_line(jd, p, w, nodes[i]);
                    let (Some(a), Some(b)) = (pin(ends[0]), pin(ends[1])) else {
                        return Err(reject(RejectReason::RingNaming));
                    };
                    let lo_first = order(a, b)? <= 0;
                    events.push((if lo_first { [a, b] } else { [b, a] }, flanks_differ));
                }
            }
        }
    }
    let (lo, hi) = if order(hu, hv)? <= 0 {
        (hu, hv)
    } else {
        (hv, hu)
    };
    let by_place = |x: &([PointOn; 2], bool), y: &([PointOn; 2], bool)| {
        order(x.0[0], y.0[0]).map(|o| o.cmp(&0))
    };
    // **A touch strictly inside the segment is a point of the face's closed region on the edge**,
    // and not one of its ends: the edge meets the face there whatever the alternation says.
    let strictly_inside =
        |t: PointOn| -> Result<bool, BoolError> { Ok(order(lo, t)? < 0 && order(t, hi)? < 0) };
    for &t in &touches {
        if strictly_inside(t)? {
            return Ok(true);
        }
    }
    try_sort_by(&mut events, by_place)?;
    // A hole only takes material away, so where the polygons leave no inside stretch over the
    // segment no hole circle can add one; an outer circle is the face's whole extent and is read
    // always.
    let outer_circle = matches!(face.outer, BoundEdges::Circle(_));
    if !outer_circle {
        let polygons = inside_overlaps(&events, lo, hi, &order)?;
        if !polygons || circles.is_empty() {
            return Ok(polygons);
        }
    }
    for def in circles {
        let cyl = cyls
            .iter()
            .position(|c| c.def.same_numbers(def))
            .ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
        // A class the gate passed silent about this cylinder. Beside: the whole cylinder lies on
        // one side of `w`'s plane, and the line, in it, misses the circle. The other silences:
        // every face on `w` stands apart from every lateral face's box, and a lateral box holds
        // the circle — so the segment, an edge of a face on `w`, lies outside a box the line
        // crosses the circle within, and the crossings toggle twice on one side of it. Not read: a
        // class with no world statement has no crossing to name.
        if cyls[cyl].is_silent(w) {
            continue;
        }
        use nacre_exact::quad::CylinderMeet;
        match class_line_meets_cylinder(jd, p, w, def) {
            Some(CylinderMeet::Pair { .. }) => {
                for root in [QuadRoot::Lo, QuadRoot::Hi] {
                    let at = PointOn::Pierce(NodeId::pierce(p, w, cyl, root));
                    events.push(([at; 2], true));
                }
            }
            // A tangent line touches the circle without crossing it — a touch, not a toggle.
            Some(CylinderMeet::Tangent { .. }) => {
                let at = PointOn::Pierce(NodeId::pierce(p, w, cyl, QuadRoot::Double));
                if strictly_inside(at)? {
                    return Ok(true);
                }
            }
            // A missing line meets nothing.
            Some(CylinderMeet::Miss(_) | CylinderMeet::AxisParallelMiss(_)) => {}
            _ => return Err(reject(RejectReason::WitnessNotRational)),
        }
    }
    try_sort_by(&mut events, by_place)?;
    inside_overlaps(&events, lo, hi, &order)
}

/// **Walk the line** over `events` sorted along it: outside before the first event, flipping as
/// each genuine crossing is passed. The stretch between two events is a cell; an inside cell that
/// overlaps the open `(lo, hi)` is the surface meeting itself.
fn inside_overlaps(
    events: &[([PointOn; 2], bool)],
    lo: PointOn,
    hi: PointOn,
    order: &impl Fn(PointOn, PointOn) -> Result<i8, BoolError>,
) -> Result<bool, BoolError> {
    let mut inside = false;
    for i in 0..events.len() {
        if events[i].1 {
            inside = !inside;
        }
        if !inside {
            continue;
        }
        // The cell runs from this event's far end to the next event's near end.
        let cell_start = events[i].0[1];
        let Some(next) = events.get(i + 1) else {
            // Reaching the unbounded tail while *inside* means the bounds crossed the line an
            // odd number of times, which a closed curve cannot do. Reading it as "outside" would
            // let a real contact past in silence, so it is named instead — the same rule the rest
            // of this engine follows for an invariant it cannot verify.
            return Err(reject(RejectReason::RingParity));
        };
        let cell_end = next.0[0];
        // Overlap with the **open** interval: strictly, so touching at `lo` or `hi` is not inside.
        if order(cell_start, hi)? < 0 && order(cell_end, lo)? > 0 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Every **face** incident to `vh`, as `planes`-table slots. (It returns `inc`'s pairs verbatim,
/// and those are faces. Its one caller maps them through `plane_ix`.)
pub(crate) fn vertex_face_indices(vh: Handle<Vertex>, inc: &EdgeFaces) -> Vec<usize> {
    // A lookup — the incidence table carries the vertex → faces map (built once per
    // operand), rather than a scan of every edge for every vertex asked.
    inc.faces_at(vh).to_vec()
}
