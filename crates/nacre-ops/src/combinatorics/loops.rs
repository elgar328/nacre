use super::*;
use crate::planes::WorldNum;
/// Face `f`'s outer-loop vertices as three-plane triples: `f`'s own plane, and the
/// neighbouring planes of the two edges meeting there.
///
/// An original vertex is as implicit a point as a seam node, so a cycle's ring — which mixes
/// them — is one uniform list and [`point_in_ring`] need not know the difference. Two
/// adjacent edges on one neighbour plane make a straight run, and the corner is named as any
/// other: by its definition when a cylinder made it, else by its incident faces' classes —
/// refused when fewer than three of them, or three sharing a line, meet it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn face_vertex_triples<N: WorldNum>(
    model: &Model,
    f: Handle<Face>,
    p: usize,
    inc: &EdgeFaces,
    jd: &Judge<'_, WorkingPlane<N>>,
    plane_ix: &[ClassIx],
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<LoopRing, BoolError> {
    loop_triples(
        model,
        &model.face(f).outer.half_edges,
        p,
        inc,
        jd,
        plane_ix,
        cyls,
    )
}

/// **A lateral face's boundary cycles**: every loop, outer first, each named by
/// [`loop_triples`] like every other loop. A lateral is bounded by its loops alone — a face that
/// wraps the axis by its two rims (each one closed rim edge, a [`LoopRing::Rim`]; arcs alone on
/// one class, where corners split a rim; or a chain of arcs and rulings) and its holes, one that
/// does not by its outer loop and its holes — so no loop is cut or joined to be read.
#[allow(clippy::too_many_arguments)]
pub(crate) fn lateral_cycles<N: WorldNum>(
    model: &Model,
    f: Handle<Face>,
    p: usize,
    inc: &EdgeFaces,
    jd: &Judge<'_, WorkingPlane<N>>,
    plane_ix: &[ClassIx],
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<Vec<LoopRing>, BoolError> {
    let face = model.face(f);
    std::iter::once(&face.outer)
        .chain(face.inner.iter())
        .map(|l| loop_triples(model, &l.half_edges, p, inc, jd, plane_ix, cyls))
        .collect()
}

/// One loop in class form with each edge's **carried wall** beside it: `walls[i]` is the carrier
/// of the edge `triples[i] → triples[i+1]` — read off `inc` and the edge where the triples are
/// produced ([`loop_triples`]), never re-derived from the endpoint names: the far face's plane
/// class for a straight edge between two planes, and the curved wall [`curved_wall`] states for an
/// edge on a cylinder — an arc as `Wall::Arc` and a ruling as `Wall::Ruling`, on a plane face and
/// a lateral alike, each with its direction and the plane it was measured against. The
/// same trust model as the merge's `Ring { nodes, walls }`: deriving a wall from two names is
/// sound only while every vertex lies on exactly three planes, and the carried value is total
/// even where the *names* degenerate (the fallback-named vertices still know their edges).
///
/// **A wall is a *carrier*, not a plane index** — the same [`crate::combinatorics::Wall`] the
/// result side's `Ring` uses, and deliberately not a second vocabulary. An operand can be a
/// previous boolean's result, and then a face's ring runs along a cylinder: a boss on a wall bites
/// an arc out of the plate's caps and splits the wall with its rulings. `usize` has nowhere to
/// write that, so a plane-index vocabulary would decline such a ring rather than describe it.
#[derive(Clone, Debug)]
pub(crate) struct NamedRing {
    pub triples: Vec<NodeId>,
    pub walls: Vec<crate::combinatorics::Wall>,
    /// Every **concurrency** this loop's corners revealed — a corner with four or more
    /// plane classes incident that no cylinder made, as the full sorted class set (a pierce
    /// corner names itself and hands none on). Its name in `triples` is [`canonical_triple`] of
    /// that set; the set itself goes to the arrangement's alias table
    /// (`arrangement::Aliases`) before any class is traced, so the arrangement's own discoveries
    /// fold onto the same representative.
    pub concurrencies: Vec<Vec<usize>>,
}

/// One loop of a face, in the vocabulary the tracer speaks: a polygon of three-plane
/// triples, a **full circle** — one rim edge whose far face is a cylinder, named by that
/// cylinder's class — or, on a lateral face, a **rim** — one closed rim edge whose far face is
/// a cap plane, named by that plane's class — or a **piece**, one closed edge on another cylinder too,
/// named as a piece of the two's curve. No closed loop has triples, walls or endpoints.
#[derive(Clone, Debug)]
pub(crate) enum LoopRing {
    Poly(NamedRing),
    Circle { cyl: usize },
    Rim { plane: usize },
    Piece { name: crate::planes::PieceName },
}

impl LoopRing {
    /// The polygon ring, `None` for a closed circle or rim — the poly-only consumers' filter.
    pub(crate) fn poly(&self) -> Option<&NamedRing> {
        match self {
            LoopRing::Poly(nr) => Some(nr),
            LoopRing::Circle { .. } | LoopRing::Rim { .. } | LoopRing::Piece { .. } => None,
        }
    }
}

/// Every loop of one face in class form — **the only thing the tracer needs from `Model`**.
///
/// A loop that could not be named is `None` rather than an error, because the two failures have
/// *different names at the call site* (`OuterRing` vs `HoleRing`) and which one applies is the
/// tracer's to say, not this table's.
#[derive(Clone, Debug, Default)]
pub(crate) struct FaceLoops {
    /// The outer loop, or `None` if [`face_vertex_triples`] declined — and always `None` for a
    /// **lateral** face, whose loops `cycles` carries.
    pub outer: Option<LoopRing>,
    /// One entry per hole ring, or `None` if [`hole_rings`] declined for **any** of them — a hole
    /// that cannot be named is not "no hole". Not filled for a **lateral** face (always `None`
    /// there): its holes are among its `cycles`, and the lateral roads read only those.
    pub holes: Option<Vec<LoopRing>>,
    /// A **lateral** face's every loop ([`lateral_cycles`]), outer first — or `None` when a loop
    /// could not be named. `None` on a plane row. The two lateral roads read these
    /// (`arrangement::lateral_shape`) and nothing else of a lateral's loops; the arrangement's
    /// alias seed (`arrangement::seed_from_operands`) reads their names.
    pub cycles: Option<Vec<LoopRing>>,
}

/// What one boolean's tracer reads instead of the `Model`: every face's loops, plus which slots
/// belong to which operand.
///
/// **The table is independent of the plane being traced onto**, and re-deriving it once per
/// plane class costs, measured on an 80-fin fold, **2,280,285** calls (one per face per class) for
/// **13,492** distinct answers, 3.3% of the boolean. Hoisting them is what
/// makes the tracer a function of a face table rather than of a topology store, and the 169×
/// reduction comes along for free.
pub(crate) struct TraceInput {
    /// Each operand's faces: the `planes`-table slot and that face's loops, in the order the
    /// shells list them.
    ///
    /// **Compact on purpose.** Pairing the slot with its loops makes the length the number of faces
    /// actually traced — a full-length `Vec<FaceLoops>` beside a list of slots would carry a row
    /// per table slot whether or not its face is in the input — which is what lets a caller hand
    /// the tracer a *subset* without the table's size leaking into the cost.
    pub faces: [Vec<(usize, FaceLoops)>; 2],
}

/// Derive [`TraceInput`] for one boolean, once.
///
/// Walked exactly as the tracer walked: shell by shell, `surf_ix` naming each face's slot. That is
/// what keeps the table's index space the `planes` one — a face missing from `surf_ix` cannot
/// happen, since `surf_ix` was built from the same two solids.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_input<N: WorldNum>(
    model: &Model,
    operands: [(Handle<Solid>, &EdgeFaces); 2],
    surf_ix: &HashMap<Handle<Face>, usize>,
    n_faces: usize,
    jd: &Judge<'_, WorkingPlane<N>>,
    plane_ix: &[ClassIx],
    cyls: &[crate::planes::WorkingCyl<N>],
) -> TraceInput {
    let _ = n_faces;
    let mut faces = [Vec::new(), Vec::new()];
    for (side, (solid, inc)) in operands.into_iter().enumerate() {
        for sh in crate::planes::solid_shell_handles(model, solid) {
            for &fh in &model.shell(sh).faces {
                let fp = surf_ix[&fh];
                // A **lateral face's loops** are its `cycles` — its rims (each a whole rim, a
                // rim split into arcs, or a chain) and holes, every one named like any ring — and
                // the tracer's cylinder roads read those. So `outer` stays `None` here; it is a
                // skip, not a decline.
                //
                // **Its holes are named like every other face's.** A fuse can burn a hole
                // into a band (a boss straddling a plate's wall), and that loop is an ordinary
                // closed ring whose corners are `plane ∩ plane ∩ cylinder` — the shape
                // [`pierce_name_from_def`] restates. The tracer needs it to answer *per angle*
                // instead of claiming the whole circle, and naming it here is what puts the lateral
                // on the same road as everything else: one walk ([`ring_against_plane`]), not a
                // second description of the same loop.
                let loops = if matches!(plane_ix[fp], ClassIx::Cyl(_)) {
                    // A lateral's holes are among its cycles; naming them twice would ring
                    // every reject twice and read the same loop by two spellings.
                    FaceLoops {
                        outer: None,
                        holes: None,
                        cycles: lateral_cycles(model, fh, fp, inc, jd, plane_ix, cyls).ok(),
                    }
                } else {
                    FaceLoops {
                        outer: face_vertex_triples(model, fh, fp, inc, jd, plane_ix, cyls).ok(),
                        holes: hole_rings(model, fh, fp, inc, jd, plane_ix, cyls).ok(),
                        cycles: None,
                    }
                };
                faces[side].push((fp, loops));
            }
        }
    }
    TraceInput { faces }
}

/// Each hole ring of face `f`, as three-plane triples.
///
/// A rim edge's incidence is `[p, wall]`, so the neighbour plane is the wall on the other
/// side of the rim — the same construction as an outer vertex, straight angles included. The ring
/// keeps its stored direction: clockwise about `f`'s outward normal, which is what makes it a
/// hole.
#[allow(clippy::too_many_arguments)]
pub(crate) fn hole_rings<N: WorldNum>(
    model: &Model,
    f: Handle<Face>,
    p: usize,
    inc: &EdgeFaces,
    jd: &Judge<'_, WorkingPlane<N>>,
    plane_ix: &[ClassIx],
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<Vec<LoopRing>, BoolError> {
    model
        .face(f)
        .inner
        .iter()
        .map(|l| loop_triples(model, &l.half_edges, p, inc, jd, plane_ix, cyls))
        .collect()
}

/// A loop's vertices as names — a three-plane triple, or a pierce point where a cylinder is one of
/// the three surfaces (the face's own, or a neighbour's).
///
/// **A vertex names itself, not the loop.** A plane corner's name is [`canonical_triple`] of the
/// plane classes of its incident faces — the set the incidence table carries ([`EdgeFaces`]) — so
/// every loop that visits the vertex hands the tracer the same name. Three classes is the ordinary
/// corner and its name is the face's own plane with the two neighbours', when they meet in a point.
/// Four or more is a concurrency: one name, and the
/// class set travels in [`NamedRing::concurrencies`] to the arrangement's alias table. A corner a
/// cylinder made restates its own definition ([`pierce_name_from_def`]) against that same set, on
/// every visit, so a loop passing it twice names it once; the further classes through it reach
/// the alias table by the arrangement's seed (`arrangement::seed_from_operands`, a pierce corner
/// on a further class).
///
/// Naming from the loop instead — the face's own plane and the two neighbours the
/// meeting edges carry, with a fallback to every plane touching the vertex only when both
/// neighbours lie on one plane (a loop running straight through a shared line) — gives a
/// four-plane vertex
/// whose neighbours differ a name per face, and from the face whose two edges ride
/// the planes that share a line with its own, a triple that names no point: the judge reads that
/// «point» as lying on every class and the alias table folds everything onto a corner elsewhere.
/// The straight-through case is the one place a three-class corner is asked about
/// independence ([`Judge::plane_pair_dir_sign`]).
#[allow(clippy::too_many_arguments)]
fn loop_triples<N: WorldNum>(
    model: &Model,
    hes: &[nacre_topo::HalfEdge],
    p: usize,
    inc: &EdgeFaces,
    jd: &Judge<'_, WorkingPlane<N>>,
    plane_ix: &[ClassIx],
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<LoopRing, BoolError> {
    let edge = |he: &nacre_topo::HalfEdge| -> Result<([Handle<Vertex>; 2], [usize; 2]), BoolError> {
        inc.get(&he.edge)
            .copied()
            .ok_or_else(|| reject(RejectReason::MissingSeam))
    };
    let other = |pair: [usize; 2]| if pair[0] == p { pair[1] } else { pair[0] };
    let n = hes.len();
    // A **full-circle loop**: one rim edge whose far face is a cylinder — no triples,
    // no walls, no endpoints; it is named by the cylinder's class. Detected structurally
    // (`[v, v]` rims are the only single-edge loops a producer makes), so no curve is read.
    // A closed piece of two cylinders' curve is one too, unless a plane cuts it: then it has corners.
    let run = |e: Handle<Edge>| crate::planes::own_run(cyls, e);
    if n == 1 {
        if let Some(run) = run(hes[0].edge) {
            if let [name] = run.names[..]
                && name.ends().is_none()
            {
                return Ok(LoopRing::Piece { name });
            }
        } else {
            let (_, pair) = edge(&hes[0])?;
            match (plane_ix[p], plane_ix[other(pair)]) {
                (_, ClassIx::Cyl(k)) => return Ok(LoopRing::Circle { cyl: k }),
                // A lateral face's own whole rim: one closed edge whose far face is a cap plane —
                // one of its loops, named by the plane it rides.
                (ClassIx::Cyl(_), ClassIx::Plane(w)) => return Ok(LoopRing::Rim { plane: w }),
                _ => {}
            }
        }
    }
    let mut out = Vec::with_capacity(n);
    let mut walls = Vec::with_capacity(n);
    let mut concurrencies: Vec<Vec<usize>> = Vec::new();
    for i in 0..n {
        // Vertex `i` starts edge `i` and ends edge `i - 1`.
        let (_, in_pair) = edge(&hes[(i + n - 1) % n])?;
        let (_, out_pair) = edge(&hes[i])?;
        let (a, b) = (other(in_pair), other(out_pair));
        // **The filter [`crate::planes::ClassIx::plane`] asks its callers for.** That
        // accessor panics on a cylinder — "a loud panic beats a silently wrong plane" — and it is
        // right to, for the forty-odd callers whose upstream really does filter. This is the one
        // that has to *do* the filtering, because its input is an **operand**, and an operand can
        // be a previous boolean's result: a boss on a wall leaves the plate's caps bitten by an arc
        // and the wall split by two rulings, so those rings run along a cylinder.
        //
        // **A curved neighbour is described, not declined.** The two questions are **independent**:
        // edge `i`'s carrier is `b`'s business, and the corner's name is both neighbours' — a
        // ruling can arrive at this corner and a plane leave it. What this road needs is the
        // vertex's restatement into class space ([`pierce_name_from_def`] — the vertex already
        // carries its own name) and somewhere to write a curved carrier ([`NamedRing`]'s `Wall`).
        // The curved loops answered before this point are the full circle and the lateral's rim,
        // handled above.
        //
        // **And the face itself may be the cylinder.** A lateral face's *hole* is a loop
        // like any other — a rectangle of two arcs and two rulings in the chart — and its corners
        // are `plane ∩ plane ∩ cylinder`, the very shape [`pierce_name_from_def`] restates — and
        // so is a chain rim's.
        // **The corner is where half-edge `i` starts** — not "the one vertex the two edges
        // share", which is the same vertex wherever that is unique (a loop's edge `i` starts where
        // edge `i − 1` ends, validate's `OpenLoop`) and no vertex at all for a two-gon (an arc and
        // its chord share both ends). The half-edge already knows. `boolean` does not validate its
        // inputs, so the invariant this leans on is restated here, where it is leaned on.
        let corner = model.he_start(hes[i]);
        debug_assert_eq!(
            model.he_ends(hes[(i + n - 1) % n])[1],
            corner,
            "a loop's edge starts where the previous one ends (OpenLoop)"
        );
        // **A corner a cylinder made names itself** — by its own definition, matched against
        // **its incident faces'** plane classes, on every visit: the definition picks the road,
        // not this visit's face and neighbours. A loop may pass the corner twice (a cap pinched
        // where a wedge's apex touches its rim); a corner may lie on three planes and the
        // cylinder, where one visit's neighbours are not the pair its definition chose; and a
        // corner may lie on two planes only — a pin over a plate's edge, whose corner on the
        // wall's loop sits between the plate's top and the overhang's underside, one class — where
        // a visit between two plane faces has no three-plane name at all. Every visit names the
        // point once and by the same name, the one the result side keeps for a pierce vertex
        // whose planes and lateral meet it (`assembly::naming::name_result_vertices`). The lateral
        // is there on valid input — a definition naming a surface no face at the vertex lies on
        // is `VertexNamesAbsentSurface`.
        let classes = incident_plane_classes(corner, inc, plane_ix);
        // The laterals among this visit's face and neighbours. A corner of two cylinders has a name of
        // the pair's (`Vertex::CylinderPair`, `Vertex::PairCurve`), so beside a corner that names one
        // cylinder a lateral of another is refused below. A plane face may pass between two laterals
        // of the corner's own cylinder: along a ruling where the lateral across it changes face, as
        // where a rod fills part of the notch its cylinder cut, and on the rod cap's rim there.
        let [lp, la, lb] = [p, a, b].map(|x| match plane_ix[x] {
            ClassIx::Cyl(k) => Some(k),
            ClassIx::Plane(_) => None,
        });
        let laterals = [lp, la, lb].into_iter().flatten();
        let pierce = match *model.vertex(corner) {
            Vertex::Pierce { cylinder, .. } => {
                let k = cyls
                    .iter()
                    .position(|c| crate::planes::stated_in_class(model, c, cylinder).is_some())
                    .ok_or_else(|| reject(RejectReason::CurvedOperandBoundary))?;
                if laterals.clone().any(|j| j != k) {
                    return Err(reject(RejectReason::CurvedOperandBoundary));
                }
                Some(
                    pierce_name_from_def(model, jd, corner, k, &cyls[k], &classes)
                        .ok_or_else(|| reject(RejectReason::CurvedOperandBoundary))?,
                )
            }
            Vertex::CylinderPair { .. } | Vertex::PairCurve { .. } => {
                let at = crate::planes::own_point(cyls, corner)
                    .ok_or_else(|| reject(RejectReason::CurvedOperandBoundary))?;
                Some(NodeId::pair_point(at))
            }
            // A corner a cylinder did not make, on a lateral or beside one, is not this road's.
            _ if laterals.clone().next().is_some() => {
                return Err(reject(RejectReason::CurvedOperandBoundary));
            }
            _ => None,
        };
        // Edge `i`'s carried wall, read off `inc` and the edge — total even where the vertex
        // *names* below have to fall back or decline (see [`NamedRing`]).
        // An edge of two cylinders is a wall for each stretch of it, and a corner where each starts.
        if let Some(run) = run(hes[i].edge) {
            let forward = run.same == hes[i].forward;
            let mut names = run.names.clone();
            if !forward {
                names.reverse();
            }
            for name in names {
                let [lo, _] = name.cyls();
                let [a, _] = piece_nodes(&cyls[lo].crossings, name, forward)
                    .ok_or_else(|| reject(RejectReason::CurvedOperandBoundary))?;
                out.push(a);
                walls.push(crate::combinatorics::Wall::Piece { name, forward });
            }
            continue;
        }
        walls.push(match (plane_ix[b], plane_ix[p]) {
            // A lateral's own edge: the curved wall a plane face's curved edge gets, with the
            // plane across it as `near` — an arc with its direction about the axis (`he.forward`,
            // the producer's convention) and its rim's plane, a ruling with its side and travel
            // measured against the plane that holds it. Ahead of the plane arm, which would take
            // either as a straight edge between two planes.
            (ClassIx::Plane(far), ClassIx::Cyl(k)) => {
                let end = pierce.expect("a lateral's corner is a pierce point");
                curved_wall(model, jd, cyls, &hes[i], k, far, end)?
            }
            (ClassIx::Plane(w), _) => crate::combinatorics::Wall::Plane(w),
            (ClassIx::Cyl(k), ClassIx::Plane(near)) => {
                let end = pierce.expect("a curved edge's corner is a pierce point");
                curved_wall(model, jd, cyls, &hes[i], k, near, end)?
            }
            // A lateral's edge whose far face is another lateral of its cylinder — an arc the two
            // share, which validate accepts — has no plane to write its wall against. No input of
            // the suite, the census, the ignored sweep or the kit reaches this arm.
            (ClassIx::Cyl(_), ClassIx::Cyl(_)) => {
                return Err(reject(RejectReason::CurvedOperandBoundary));
            }
        });
        // A pierce name is the corner's whole name: independence, the straight run through a
        // shared line and the concurrency, below, are the three-plane name's. Handing a pierce
        // corner's class set on as a concurrency refuses the crossing box at a fillet's tangent
        // point under a prism (`CoincidentNodes` — the scoreboard's
        // `four_planes_at_a_fillets_tangent_point_take_a_second_boolean`); without it the
        // three-plane names through that point fold into the pierce name (the seed's pierce
        // corner on each further class, and the gate's shared-ruling record).
        if let Some(n) = pierce {
            out.push(n);
            continue;
        }
        let (ClassIx::Plane(near), ClassIx::Plane(wall), ClassIx::Plane(far)) =
            (plane_ix[p], plane_ix[b], plane_ix[a])
        else {
            unreachable!("the curved arms are handled above")
        };
        // **The vertex names itself, not the face loop.** The classes through this
        // corner are the classes of its incident faces, which the incidence table knows, and the
        // name is [`canonical_triple`] of that set. Three classes is the ordinary corner, and its
        // name is the face's own plane and both neighbours', once the judge says they meet in a
        // point.
        // Four or more is a concurrency: **one** name for every loop that visits the vertex, and
        // the set is handed on (`concurrencies`) so the arrangement's alias table starts from it.
        //
        // Building `[near, far, wall]` per face — falling back to the incident set only when the
        // two neighbours are one plane — gives a four-plane vertex whose neighbours differ a name
        // per face: four names, and from the face whose two edges ride the planes sharing a line
        // with its own, a triple that names no point. The judge reads that «point» as lying on
        // every class, and the alias table folds everything onto a corner elsewhere.
        let Some(t) = canonical_triple(jd, &classes) else {
            // Fewer than three classes: the vertex lies on fewer than three planes, so no triple
            // names it — a straight angle no cylinder made (a cylinder's corner took its pierce
            // name above), or a coplanar seam, which no producer makes. Three or more with no
            // independent triple: every plane through the vertex holds one line — a loop running
            // straight through a corner whose third plane holds that line too — so the planes name
            // no point there.
            return Err(reject(if classes.len() >= 3 {
                RejectReason::ThreePlanes
            } else {
                RejectReason::RingNaming
            }));
        };
        if classes.len() == 3 {
            debug_assert!(
                far == wall || {
                    let mut u = [near, far, wall];
                    u.sort_unstable();
                    u == t.planes()
                },
                "a three-class corner keeps the loop's own name: {t:?} vs {near} {far} {wall}"
            );
        } else {
            concurrencies.push(classes);
        }
        out.push(NodeId::three_planes(t));
    }
    Ok(LoopRing::Poly(NamedRing {
        triples: out,
        walls,
        concurrencies,
    }))
}

/// **The plane classes of a vertex's incident faces**, sorted and without repeats — the set a
/// vertex names itself by, whichever loop visits it: [`canonical_triple`] of it for a plane
/// corner, the candidates [`pierce_name_from_def`] matches a corner a cylinder made against.
fn incident_plane_classes(
    corner: Handle<Vertex>,
    inc: &EdgeFaces,
    plane_ix: &[ClassIx],
) -> Vec<usize> {
    let mut classes: Vec<usize> = vertex_face_indices(corner, inc)
        .into_iter()
        .filter_map(|k| match plane_ix[k] {
            ClassIx::Plane(c) => Some(c),
            ClassIx::Cyl(_) => None,
        })
        .collect();
    classes.sort_unstable();
    classes.dedup();
    classes
}

/// **How an arc leaves the line `q` cuts**: the arc lies on class `p` — the cylinder's section by
/// `p`'s plane, a circle across the axis or an ellipse oblique to it — starts at `node`, a point of
/// cylinder `cyl` on that line (its pierce name, or a point of two cylinders' curve, read by the name
/// the line gives it on this one), and travels counter-clockwise about the axis when `ccw`.
/// The answer is [`EdgeMeet::Departs`]: the side of `q` the whole excursion lies on (a plane section
/// of the cylinder meets a second plane in at most two points), and whether the arc leaves along
/// `q` — [`arc_leaving_side`] of the two classes' world statements, then the same canonical →
/// outward bridge as [`side_of`] ([`Judge::outward_fix`]), so the answer sits in the walk's frame.
/// `None` when a description is missing or [`arc_leaving_side`] cannot say; the walk answers
/// `Unnameable`.
///
/// Not `direction::arc_side`, which is the *turn* of an arc against a segment in the face's own
/// plane (the winding walk's question, in the stored frame); this is a half-space of `q`.
pub(crate) fn arc_departure<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    node: NodeId,
    p: usize,
    q: usize,
    cyl: usize,
    ccw: bool,
) -> Option<EdgeMeet> {
    let def = &cyls.get(cyl)?.def;
    // A class with no world statement carries no oblique section — the gate records one only on
    // a named class (`planes::CylRecord::Sections`) — so an arc on it is a circle and its normal is
    // the axis: the answer the circle's own formula gives. It reaches its end only for an arc that
    // leaves across the line (leaving along it needs the centre, which needs the class's plane);
    // over the suite, the census, the ignored sweep and nacre-kit no call with an exact meet in hand
    // comes here on such a class.
    let wp = jd.world_rat(p);
    let nq = jd.world_rat(q)?;
    let node = match node.kind() {
        NodeKind::PairPoint(_) => pierce_of_pair(jd, cyls, cyl, node, p, q)?,
        _ => node,
    };
    let (line, sv) = pierce_meet(jd, cyl, def, node)?.into_exact()?;
    let (side, along) = arc_leaving_side(wp.as_ref(), &nq, def, (&line, &sv), ccw)?;
    Some(EdgeMeet::Departs {
        side: jd.outward_fix(q)? * side,
        tangent: along,
    })
}

/// **Which side of the plane `q` an arc lies on as it leaves the point `at`** — the arc of the
/// section of the cylinder `def` by the plane `p`, travelling counter-clockwise about the axis when
/// `ccw` — and whether it leaves along `q`. Planes are coefficients, not classes, so a plane no
/// class states — a ray's — asks it as a class does.
///
/// **The side is the first term of the arc's way out that is not zero.** Its counter-clockwise
/// tangent's component along `n_q` is [`nacre_exact::quad::ccw_tangent_side`] — across the axis that
/// is minus [`ruling_side_signed`] at the point, `(a − o) · (m × n_q) = −n_q · (m̂ × (a − c))`, the
/// very predicate that names which ruling a lateral point lies on — and a clockwise arc's is its
/// negation. Where that component is zero, `q` touches the section at the point, and the section —
/// convex — lies on the side of `q` its centre does, the axis's meet with `p`: the curvature's term,
/// whichever way the arc runs (`along` is then `true`). The planar sibling over rational 2-D data
/// reads the same two terms (`nacre_geom::mixed`, `Arc::departs_up`).
///
/// `p` is `None` for a section whose plane has no world statement — a circle across the axis, whose
/// normal is the axis; its centre term cannot be formed. `None` when a term cannot be formed or
/// overflows, or when the tangent reads zero with the centre on `q` (a plane through the centre
/// crosses the section, it does not touch it — a contradiction, refused rather than guessed). The
/// side is in `q`'s own sense, the sign of its equation.
pub(crate) fn arc_leaving_side<N: WorldNum>(
    p: Option<&[N; 4]>,
    q: &[N; 4],
    def: &nacre_exact::Cylinder<N>,
    at: (&nacre_exact::quad::MeetLine<N>, &nacre_exact::QuadVal<N>),
    ccw: bool,
) -> Option<(i8, bool)> {
    let np = p.map_or_else(|| def.dir(), |w| [w[0].clone(), w[1].clone(), w[2].clone()]);
    let ts = nacre_exact::quad::ccw_tangent_side(
        &np,
        &[q[0].clone(), q[1].clone(), q[2].clone()],
        &def.origin(),
        &def.dir(),
        at,
    )?;
    if ts != 0 {
        return Some((if ccw { ts } else { -ts }, false));
    }
    let centre = nacre_exact::axis_plane_meet(p?, &def.origin(), &def.dir())?;
    match nacre_exact::point_side(q, &centre) {
        nacre_exact::Orient::Zero => None,
        o => Some((o.signum(), true)),
    }
}

// ---------------------------------------------------------------------------
// The **rational road**: the same containment questions as above, asked about a
// point that has coordinates instead of a name.
//
// Everything else in this module names a point by three planes, which is what makes it exact.
// A cylinder's band has no such name to offer — its witness is a rational point on the axis —
// so the uniform-slab theorem needs a road that starts from coordinates and stays exact anyway.
// It does: a rational point, a rational direction, plane classes with narrow rational
// descriptions, and `point_in_ring_2d_rat` for the in-face parity. No `f64` decides anything
// here either.
// ---------------------------------------------------------------------------

/// **The carrier of a ring edge that rides a cylinder** — an arc or a ruling, filled or refused.
///
/// **The direction bits do not come from `edge_at`.** That convention ("even half-edge = CCW /
/// up") is the *arrangement's* edge indexing, and an operand's face loop has no such index. What is
/// true here is the model's own:
///
/// * an **arc** has a stated convention — `derive_edge_curve`'s (Plane, Cylinder) arm: "on a circle
///   carrier the vertex *order* says which arc; `[A, B]` is A to B **counter-clockwise about the
///   axis**" — the axis as the edge's own cylinder handle states it. So walking the edge `forward`
///   is walking it CCW about that statement's axis, and about the class's unless the two are
///   written opposite ways ([`crate::planes::axes_oppose`]). Its `plane` is `near`: on a cap
///   the cap's own class, on a lateral the cap across the edge — the class the lateral roads
///   read the arc's station from.
/// * a **ruling** has none — the same arm says a plane parallel to the axis meets the lateral along
///   rulings and "the endpoints decide". a ruling `arrangement::Piece`'s `end` ascending the axis
///   is the *arrangement's* convention, so `up` is **derived** here from the two endpoints' axial
///   coordinate rather than read off a rule.
///
/// `side` is [`ruling_side_signed`]'s one spelling, and it needs a point on the ruling
/// *exactly* — which is why the pierce name comes in: [`pierce_meet`] realizes it as the `(line, s)`
/// that function takes. A ruling with an end on another cylinder is read off that end's coordinates; one
/// whose end is neither has no such point and is refused rather than guessed.
fn curved_wall<N: WorldNum>(
    model: &Model,
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    he: &nacre_topo::HalfEdge,
    cyl: usize,
    near: usize,
    end: NodeId,
) -> Result<crate::combinatorics::Wall, BoolError> {
    let curved = || reject(RejectReason::CurvedOperandBoundary);
    match &model.edge_curve(he.edge) {
        nacre_geom::Curve::Ellipse(_) => {
            // `forward` is counter-clockwise about the axis of the handle the edge rides; the wall
            // says which way round the class's.
            let class = cyls.get(cyl).ok_or_else(curved)?;
            let own = model
                .edge(he.edge)
                .surfaces
                .iter()
                .find_map(|&s| crate::planes::stated_in_class(model, class, s))
                .ok_or_else(curved)?;
            Ok(crate::combinatorics::Wall::Arc {
                cyl,
                ccw: he.forward != crate::planes::axes_oppose(&own.dir(), &class.def.dir()),
                plane: near,
            })
        }
        nacre_geom::Curve::PairArc(_) => Err(curved()),
        nacre_geom::Curve::Line(_) => {
            let def = cyls.get(cyl).ok_or_else(curved)?.def.clone();
            let edge = model.edge(he.edge);
            // The plane of the end's name that places it along the generator.
            let section = |v: Handle<Vertex>| -> Option<[N; 4]> {
                let nacre_topo::Vertex::Pierce { planes, .. } = *model.vertex(v) else {
                    return None;
                };
                crate::planes::section_plane(
                    planes
                        .iter()
                        .filter_map(|&h| crate::planes::world_narrow(model, h).ok()),
                    &def,
                )
            };
            // **An end on another cylinder has coordinates and no radical**: the side and the two
            // heights are read off them, the other end's off its section on that end's generator.
            let pair = edge.vertices.map(|v| {
                let at = crate::planes::own_point(cyls, v)?;
                Some(&jd.pair_point(at)?.at)
            });
            if let Some(p) = pair.iter().flatten().next() {
                let frame = nacre_exact::cylinder_pair::Frame::new(&def);
                let ruling = frame.ruling_of(p).0;
                let [from, to] = [0, 1].map(|i| match pair[i] {
                    Some(p) => Some(frame.ruling_of(p).1),
                    None => frame.height_of(&section(edge.vertices[i])?, &ruling),
                });
                let ascends = to
                    .ok_or_else(curved)?
                    .cmp_value(&from.ok_or_else(curved)?)
                    .is_gt();
                return Ok(crate::combinatorics::Wall::Ruling {
                    cyl,
                    side: node_ruling_side(jd, &def, near, end).ok_or_else(curved)?,
                    up: ascends == he.forward,
                    plane: near,
                });
            }
            let at = pierce_meet(jd, cyl, &def, end)
                .and_then(PiercePoint::into_exact)
                .ok_or_else(curved)?;
            let w = jd.world_rat(near).ok_or_else(curved)?;
            // **A tangent wall has one ruling, and its side is `0`.** A fillet's
            // or a slot's own walls are tangent to their cylinder, so without this every such
            // operand falls here as `CurvedOperandBoundary`.
            // The reading is the **point**'s, not the corner's **root**'s
            // ([`ruling_side_signed`], which answers `0` on the axis plane): the root says `0`
            // only when `near` is the very wall the name pairs, and `near` may be a plane through
            // the axis carrying that same corner on one of its two rulings.
            let side = ruling_side_signed(&w, &def, (&at.0, &at.1)).ok_or_else(curved)?;
            // Which way travel runs along the axis: the stored edge ascends when its second
            // endpoint does, and `forward` says whether this half-edge walks it that way.
            //
            // **There is nothing to read, so it is derived — from the two ends' definitions,
            // never from their realizations.** A ruling edge's stored pair carries no order:
            // the welding keys it by its unordered ends (`assembly::NodeEdge::Line`), unlike an arc, whose `[A, B]` *is* the CCW convention. So the two
            // ends have to be compared — each end is a pierce point of two planes and the
            // cylinder, and stands on the section of the plane of its name not along the axis
            // (`crate::planes::section_plane`); on the ruling's generator the two ends stand as
            // their sections do ([`nacre_exact::quad::section_height_order`], the one spelling).
            // Which plane of the pair holds the ruling — `near`, or another plane through the same
            // line where the end is a corner on three planes, named by the pair its definition
            // chose — does not enter.
            //
            // Two sections that cross somewhere stand in one order on this ruling, whose generator the
            // corner gives. An end with no section, or two that stand level (two ends of an edge are
            // two points), reads the boundary as curved (`curved`).
            let [v0, v1] = edge.vertices;
            let (w0, w1) = (
                section(v0).ok_or_else(curved)?,
                section(v1).ok_or_else(curved)?,
            );
            let ascends = match nacre_exact::quad::section_height_order(
                &w1,
                &w0,
                &def,
                Some((&at.0, &at.1)),
                nacre_exact::quad::Toward::At,
            ) {
                Some(nacre_exact::quad::SectionOrder::Ordered(core::cmp::Ordering::Greater)) => {
                    true
                }
                Some(nacre_exact::quad::SectionOrder::Ordered(core::cmp::Ordering::Less)) => false,
                _ => return Err(curved()),
            };
            Ok(crate::combinatorics::Wall::Ruling {
                cyl,
                side,
                up: ascends == he.forward,
                plane: near,
            })
        }
    }
}
