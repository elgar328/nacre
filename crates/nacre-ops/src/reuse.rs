//! **A plane the other operand cannot reach carries no news.**
//!
//! A boolean asks "what is the arrangement of all these planes?" when the question it is really
//! answering is "how does `b` change `a`?". Those differ by everything the second operand cannot
//! touch — and in an incremental fold that is nearly all of it: folding eighty fins onto a hub,
//! the eightieth boolean arranges 169 plane classes of which the incoming fin reaches 27.
//! Arranged anyway ([`ClassReuse::Off`]), the 142 it does not reach are 59% of that boolean's
//! time (measured).
//!
//! So this module answers the other 142 without arranging them. A class whose plane is **proved**
//! disjoint from the other solid contributes exactly the faces its own solid already has there,
//! and those faces are restated in the arrangement's own vocabulary — plane-class triples — so
//! nothing downstream can tell which route a face came by.
//!
//! **The proof is the whole design.** Separation is established with [`WorkingPlane::misses`] —
//! `nacre_judge::orient3d_filter`, which returns a sign only when its error bound clears zero and
//! `None` otherwise; `None` means "arrange it after all" — the ordinary path. **So a missed proof
//! costs time and nothing else, and no tolerance enters** — the same reason the kernel is allowed
//! to have a fast path at all.

use crate::combinatorics::{Canon3, NodeId};
// `NodeKind` is read by `CanonNode::of` alone, and that impl is `cfg(any(debug_assertions,
// test))` — so the import carries the same condition rather than going unused in a release
// build.
use crate::BoolKind;
#[cfg(any(debug_assertions, test))]
use crate::combinatorics::NodeKind;
use crate::draft::LocalFace;
use crate::planes::{ClassIx, FaceRow, SolidSide, WorkingPlane, WorldNum};
use nacre_judge::WitnessPoint;
use nacre_store::Handle;
use nacre_topo::{Model, Solid, Vertex};
use std::collections::HashMap;

/// Whether a boolean may take the shortcut this module exists for.
///
/// **`Off` is not a fallback, it is the reference.** Where `Proved` planned any class otherwise
/// than [`ClassPlan::Arrange`], a debug build runs the boolean both ways and requires the same
/// plane faces. Both routes trace every class, so what the comparison sees is
/// exactly what the shortcut changes: the faces of a class it restates or empties instead of
/// arranging. Keeping the switch permanent means the shortcut stays falsifiable after the engine
/// around it moves on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ClassReuse {
    Off,
    Proved,
}

/// What a plane class contributes to the result, once its relation to the other operand is known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ClassPlan {
    /// Arrange it — the ordinary path, and the answer whenever nothing was proved.
    Arrange,
    /// The other solid cannot reach this plane, so `side`'s faces here survive unchanged.
    PassThrough(SolidSide),
    /// The other solid cannot reach this plane, and the operation keeps nothing without it.
    Empty,
}

/// Every vertex of a solid as an exact [`WitnessPoint`], from its **definition** — or `None` when one
/// declines, and the class falls back to [`ClassPlan::Arrange`] (slower, never wrong).
///
/// One road for every vertex: its base is **solved from its definition** — the three carriers'
/// narrow names, in the frame the planes are stated in ([`nacre_exact::three_planes_rat`]) —
/// and the coordinate handed to the predicates is that base's own nearest `f64` with the
/// rounding it carries ([`WitnessPoint::at`]; on the motion arm the replay transports it). Two
/// arms after that:
/// * all three carriers world-stated (`motion: None`) — the base is the world point, done;
/// * the moved carriers sharing one motion, any world-stated carrier **fixed by that
///   chain** — the base is the pre-motion point; replay the chain (measured bit-identical to
///   the stored base-and-replay road, 8/8). (A fixed plane's world equation *is* its
///   pre-motion equation, which is what admits a restated cap.)
///
/// **The cache is never read here.** The rounded `f64` of `vertex_point`, lifted back to a
/// rational with tol 0, names a different point for every coordinate `f64` cannot hold (measured:
/// at most 316 of a census corpus's 6,988 operand vertices, `0.3` among them). A boolean's own
/// result vertices take the road too: their definition has a rational base.
///
/// **Mixed frames decline — unless the odd carrier is provably fixed.** A turned block's corner is
/// a restated world cap × two chained walls (the invariant-plane restatement); the cap's world
/// equation is *also* its equation in the walls' pre-motion frame precisely when the chain fixes
/// the plane ([`nacre_topo::Model::chain_fixes_plane`] — the consumer-side twin of the producer's
/// own gate), so the triple solves in that frame and the chain replays. A mixed corner the chain
/// does **not** fix — a prism's base ring under a caller-stated world plane, the frame realization
/// being irrational — still has no rational pullback and declines honestly (Arrange — slower, never
/// wrong).
fn solid_points(model: &Model, s: Handle<Solid>) -> Option<Vec<WitnessPoint>> {
    use nacre_topo::Vertex;

    let sol = model.solid(s);
    let mut seen: std::collections::HashSet<Handle<Vertex>> = std::collections::HashSet::new();
    let mut out = Vec::new();
    for &sh in std::iter::once(&sol.outer).chain(sol.cavities.iter()) {
        for &fh in &model.shell(sh).faces {
            let f = model.face(fh);
            for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
                for &he in &lp.half_edges {
                    let vh = model.he_start(he);
                    if !seen.insert(vh) {
                        continue;
                    }
                    let tri = match *model.vertex(vh) {
                        Vertex::ThreePlane(tri) => tri,
                        // No three-plane base point: OnSeam and Pierce coordinates are not
                        // rational and a CylinderPair or PairCurve point is met on cylinders, so
                        // reuse declines and the boolean takes the slower road.
                        Vertex::OnSeam(_)
                        | Vertex::Pierce { .. }
                        | Vertex::CylinderPair { .. }
                        | Vertex::PairCurve { .. } => {
                            return None;
                        }
                    };
                    // The base is the definition's: the three narrow names, solved in the frame
                    // the planes are stated in. A wide or missing name declines.
                    let mut coeffs = [[nacre_exact::Rat::from_int(0); 4]; 3];
                    for (o, h) in coeffs.iter_mut().zip(tri) {
                        *o = *model.surface_name(h)?.narrow()?;
                    }
                    let motions = tri.map(|h| model.surface_motion(h));
                    // One shared leaf among the moved carriers, or a decline.
                    let mut leaf = None;
                    for m in motions.iter().flatten() {
                        match leaf {
                            None => leaf = Some(*m),
                            Some(l) if l == *m => {}
                            Some(_) => return None, // two histories — no shared frame
                        }
                    }
                    let Some(leaf) = leaf else {
                        // World-stated throughout: the base is the world point itself.
                        out.push(WitnessPoint::at(nacre_exact::three_planes_rat(coeffs)?));
                        continue;
                    };
                    // A world-stated carrier among chained ones is admissible iff the
                    // chain fixes it — then its equation holds in the pre-motion frame
                    // too. Otherwise: mixed frames, decline (see the doc).
                    for (c, m) in coeffs.iter().zip(&motions) {
                        if m.is_none() && !model.chain_fixes_plane(leaf, c) {
                            return None;
                        }
                    }
                    let base = nacre_exact::three_planes_rat(coeffs)?;
                    let chain = crate::rotated_vertex::motion_chain(model, leaf)?;
                    out.push(crate::rotated_vertex::replay(
                        WitnessPoint::at(base),
                        &chain,
                    )?);
                }
            }
        }
    }
    Some(out)
}

/// The per-class plan for one boolean.
///
/// The rule table has no geometry left in it, because a plane the other solid misses is a plane
/// every point of which is *outside* that solid — so `keep` collapses:
///
/// | kind     | class is `a`'s | class is `b`'s |
/// |----------|----------------|----------------|
/// | `Fuse`   | pass through   | pass through   |
/// | `Cut`    | pass through   | empty          |
/// | `Common` | empty          | empty          |
///
/// A class both operands bound (`class_owner == None`) is a coplanar contact and is always
/// arranged: the two solids meet there by definition.
pub(crate) fn class_plans<N: WorldNum>(
    model: &Model,
    reuse: ClassReuse,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
    geom: &[WorkingPlane<N>],
    class_owner: &[Option<SolidSide>],
) -> Vec<ClassPlan> {
    let mut plans = vec![ClassPlan::Arrange; geom.len()];
    if reuse == ClassReuse::Off || !class_owner.iter().any(|o| o.is_some()) {
        return plans;
    }
    // Built lazily and once: the query set is the *other* operand's, so each is needed only if
    // some class belongs to the one it is not.
    let mut q: [Option<Option<Vec<WitnessPoint>>>; 2] = [None, None];
    for (wc, plan) in plans.iter_mut().enumerate() {
        let Some(side) = class_owner[wc] else {
            continue;
        };
        let other = match side {
            SolidSide::A => 1,
            SolidSide::B => 0,
        };
        let pts =
            q[other].get_or_insert_with(|| solid_points(model, if other == 0 { a } else { b }));
        let Some(pts) = pts.as_deref() else { continue };
        // A plane that misses every vertex of a solid misses the solid — **while every face is
        // planar**: a planar polygon lies inside the hull of its own vertices even when it is not
        // convex. It is: `collect_planes` rejects a non-planar face before any of this runs, and a
        // curved face would bulge outside its vertices' hull, so curved surfaces arriving here
        // would have to be asked by their bounds, not their corners.
        if geom[wc].misses(pts).is_none() {
            continue;
        }
        *plan = match (kind, side) {
            (BoolKind::Fuse, s) => ClassPlan::PassThrough(s),
            (BoolKind::Cut, SolidSide::A) => ClassPlan::PassThrough(SolidSide::A),
            (BoolKind::Cut, SolidSide::B) | (BoolKind::Common, _) => ClassPlan::Empty,
        };
    }
    plans
}

/// Every plane class incident to each vertex of one operand — the name an arrangement vertex
/// carries, read off the solid that already has it.
///
/// The arrangement names a vertex by the three plane classes that meet there, canonically ordered
/// (`Canon3::three`). A vertex of a solid meets exactly the classes of the faces around it, so the
/// same name is available without arranging anything.
///
/// That is *a* name, not the only one — the arrangement also names pierce points
/// ([`crate::combinatorics::NodeKind::Pierce`]). This table stays three-plane by construction: its
/// population is the vertices a **solid already has**, and a solid gains a pierce vertex only when
/// the arc split starts building them.
pub(crate) struct VertexClasses {
    vertices: HashMap<Handle<Vertex>, Vec<usize>>,
    /// Each edge's two plane classes — **the wall a ring edge rides**, from the incidence rather
    /// than from the endpoint names (see `draft::Ring`). Built in the same walk.
    edges: HashMap<Handle<nacre_topo::Edge>, Vec<usize>>,
}

impl VertexClasses {
    /// Over the faces of one operand — `faces[range]` — collect each vertex's plane classes.
    pub(crate) fn of<N: WorldNum>(
        model: &Model,
        faces: &[FaceRow<N>],
        plane_ix: &[ClassIx],
        range: std::ops::Range<usize>,
    ) -> VertexClasses {
        let mut vertices: HashMap<Handle<Vertex>, Vec<usize>> = HashMap::new();
        let mut edges: HashMap<Handle<nacre_topo::Edge>, Vec<usize>> = HashMap::new();
        for fi in range {
            let wc = plane_ix[fi].plane();
            let f = model.face(faces[fi].plane().face.expect("reuse only sees real faces"));
            for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
                for &he in &lp.half_edges {
                    let e = vertices.entry(model.he_start(he)).or_default();
                    if !e.contains(&wc) {
                        e.push(wc);
                    }
                    let e = edges.entry(he.edge).or_default();
                    if !e.contains(&wc) {
                        e.push(wc);
                    }
                }
            }
        }
        VertexClasses { vertices, edges }
    }

    /// The class on the other side of `e` from `wc` — the wall a ring edge on `wc` rides.
    fn wall(&self, e: Handle<nacre_topo::Edge>, wc: usize) -> Option<usize> {
        let cs = self.edges.get(&e)?;
        let [a, b] = cs[..] else { return None };
        Some(if a == wc { b } else { a })
    }

    /// The vertex's triple, or `None` when it is not three planes.
    ///
    /// **Four or more is not a failure, it is a different question.** That is a concurrency.
    /// Its name *is* reproducible from the solid alone — `canonical_triple` of the incident
    /// classes, the rule the ring road and the alias table share — but this pass has no judge to
    /// ask (`class_plans` runs before one is made), and passing a class through around such a
    /// vertex also has to weld its faces to arranged ones by that name, which is unmeasured. So
    /// the class is arranged instead, which is always right and merely slower; how many classes
    /// that costs is a number to read off the corpus before deciding otherwise.
    fn triple(&self, v: Handle<Vertex>) -> Option<NodeId> {
        let c = self.vertices.get(&v)?;
        let [a, b, d] = c[..] else { return None };
        Some(NodeId::three_planes(Canon3::three([a, b, d])))
    }
}

/// A face set as something two routes to it can be compared by.
///
/// **Neither the ring's starting vertex nor the order of the faces is part of the answer.** The
/// arrangement's rings start wherever its DCEL traversal did and a solid's start where the loop
/// was stored, so comparing them literally would report a difference that is not one — and the
/// first instinct on seeing that would be to "fix" an engine that is right. So each ring is
/// rotated to begin at its least node and the faces are sorted.
///
/// One element of a canonicalized bound: a node's name, or the class a curved bound is.
///
/// **The vessel is wide rather than refusing.** The differential's job is to *separate*
/// faces the two routes could disagree about, so a pierce node has a spelling here even though no
/// input with a cylinder is reused — declining would leave such a face silently uncovered if one
/// were.
/// Being an enum also means **no `usize::MAX` sentinels** for a circle and a rim:
/// those exist only when the vessel is a triple, which is the same
/// defect one layer down.
#[cfg(any(debug_assertions, test))]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(crate) enum CanonNode {
    /// A three-plane vertex, by its sorted classes.
    Three([usize; 3]),
    /// A `plane ∩ plane ∩ cylinder` vertex, by everything that names it.
    Pierce {
        planes: [usize; 2],
        cyl: usize,
        root: crate::combinatorics::QuadRoot,
    },
    /// A named point of the curve two cylinders share.
    PairPoint(usize),
    /// A whole circle, by its cylinder class.
    Circle(usize),
    /// A lateral's whole rim, by its plane class and the way it is walked.
    Rim(usize, bool),
    /// A closed piece of two cylinders' curve, by its name and the way it is walked.
    Piece(crate::planes::PieceName, bool),
}

/// `(plane, flip, outer ring, hole rings)` — every field of a [`LocalFace`] but those freedoms.
#[cfg(any(debug_assertions, test))]
impl CanonNode {
    /// A node's spelling. It reads the identity directly rather than through
    /// `three_plane_name`: this caller's answer for a pierce node is not "refused" but "the key
    /// says which one it is", so the door's single answer is the wrong one here.
    fn of(n: NodeId) -> CanonNode {
        match n.kind() {
            NodeKind::ThreePlane(t) => CanonNode::Three(t),
            NodeKind::Pierce { planes, cyl, root } => CanonNode::Pierce { planes, cyl, root },
            NodeKind::PairPoint(p) => CanonNode::PairPoint(p),
        }
    }
}

#[cfg(any(debug_assertions, test))]
pub(crate) type CanonFace = (usize, bool, Vec<CanonNode>, Vec<Vec<CanonNode>>);

/// A ring's spelling: its nodes from the rotation that reads lexicographically smallest.
///
/// Not «from its smallest node»: a ring may pass one node twice (a face pinched there), and when
/// that node is the smallest, starting at its first visit depends on where the ring happened to
/// start — two routes holding one face would spell it two ways.
#[cfg(any(debug_assertions, test))]
fn canonical_ring(r: &[NodeId]) -> Vec<CanonNode> {
    let t: Vec<CanonNode> = r.iter().map(|&n| CanonNode::of(n)).collect();
    let rotation = |i: usize| t[i..].iter().chain(&t[..i]);
    match (0..t.len()).min_by(|&i, &j| rotation(i).cmp(rotation(j))) {
        Some(i) => rotation(i).copied().collect(),
        None => t,
    }
}

#[cfg(any(debug_assertions, test))]
pub(crate) fn canonical(faces: &[LocalFace]) -> Vec<CanonFace> {
    let ring = canonical_ring;
    let mut out: Vec<_> = faces
        .iter()
        .map(|f| {
            // A **curved** bound canonicalizes by its classes rather than by nodes, because it
            // has none. The key still has to *separate* faces the two routes could disagree
            // about, so a circle contributes its cylinder class, a rim its plane class and sense,
            // and a closed piece its name and sense — spelled as one-element lists so they share the vessel
            // with the node lists.
            let ring_b = |b: &crate::draft::Bound| match b {
                crate::draft::Bound::Ring(r) => ring(r),
                crate::draft::Bound::Circle { cyl } => vec![CanonNode::Circle(*cyl)],
                crate::draft::Bound::Rim { plane, ccw } => vec![CanonNode::Rim(*plane, *ccw)],
                crate::draft::Bound::Piece { name, forward } => {
                    vec![CanonNode::Piece(*name, *forward)]
                }
            };
            let mut inner: Vec<Vec<CanonNode>> = f.inner.iter().map(ring_b).collect();
            inner.sort();
            // A cylinder face has no plane class; `usize::MAX − k` keeps the key total and keeps
            // the two kinds apart (a plane index can never reach it).
            let cls = match f.surf {
                crate::planes::ClassIx::Plane(c) => c,
                crate::planes::ClassIx::Cyl(k) => usize::MAX - k,
            };
            (cls, f.flip, ring_b(&f.outer), inner)
        })
        .collect();
    out.sort();
    out
}

/// The faces `side` already has on class `wc`, restated as arrangement output.
///
/// `None` when any vertex cannot be named — the class is then arranged: the ordinary path, and
/// never wrong.
#[allow(clippy::too_many_arguments)]
pub(crate) fn pass_through<N: WorldNum>(
    model: &Model,
    jd: &nacre_judge::predicate::Judge<'_, WorkingPlane<N>>,
    wc: usize,
    faces: &[FaceRow<N>],
    plane_ix: &[ClassIx],
    range: std::ops::Range<usize>,
    vc: &VertexClasses,
    canon: impl Fn(NodeId) -> NodeId,
) -> Option<Vec<LocalFace>> {
    let mut out = Vec::new();
    for fi in range {
        if plane_ix[fi].plane() != wc {
            continue;
        }
        let fa = &faces[fi];
        // **Which way this face faces, in the class's frame** — the truth's answer
        // ([`crate::planes::face_facing`]), never a dot of two rounded normals. An undecided one
        // arranges the class instead: slower, never wrong.
        let same = crate::planes::face_facing(jd, faces, fi, wc).ok()? > 0;
        let ring = |lp: &nacre_topo::Loop| -> Option<crate::draft::Ring> {
            let mut r: Vec<NodeId> = lp
                .half_edges
                .iter()
                .map(|&he| Some(canon(vc.triple(model.he_start(he))?)))
                .collect::<Option<_>>()?;
            // The wall of the edge leaving vertex `i` is the plane of the face on the other side
            // of that edge — carried, not derived (see `draft::Ring`).
            let mut walls: Vec<crate::combinatorics::Wall> = lp
                .half_edges
                .iter()
                .map(|he| Some(crate::combinatorics::Wall::Plane(vc.wall(he.edge, wc)?)))
                .collect::<Option<_>>()?;
            // Rings are emitted CCW about the *class*'s outward normal (`emit_faces`), and `flip`
            // alone carries which chamber is material. A face wound against the class frame is
            // therefore reversed here rather than signalled downstream.
            if !same {
                r.reverse();
                // Edge `i` leaves node `i`; reversing the nodes re-pairs them, so the walls follow
                // the same permutation shifted by one.
                walls.reverse();
                walls.rotate_left(1);
            }
            Some(crate::draft::Ring::new(r, walls))
        };
        let f = model.face(fa.face().expect("reuse only sees real faces"));
        out.push(LocalFace {
            surf: crate::planes::ClassIx::Plane(wc),
            outer: crate::draft::Bound::Ring(ring(&f.outer)?),
            inner: f
                .inner
                .iter()
                .map(|l| Some(crate::draft::Bound::Ring(ring(l)?)))
                .collect::<Option<_>>()?,
            flip: !same,
        });
    }
    Some(out)
}

#[cfg(test)]
#[path = "tests/reuse.rs"]
mod tests;
