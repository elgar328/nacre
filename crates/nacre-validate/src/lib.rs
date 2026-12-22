//! b-rep invariant checker for the nacre kernel.
//!
//! [`validate`] runs every check over a [`Model`] and returns all [`Violation`]s it
//! finds (an empty `Vec` means the model is valid). The checks are the [`Violation`]
//! variants, one invariant each: the model's references, its topology (closure,
//! manifoldness, orientation, Euler–Poincaré), and its geometry (every vertex on its curves,
//! surfaces and definition; a cylinder's cache and a plane's stored name against its exact
//! statement).

#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]
// Test fixtures build models through the cache write doors directly; product code is linted
// without this (see clippy.toml).
#![cfg_attr(test, allow(clippy::disallowed_methods))]
use nacre_math::{Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::{
    Adjacency, Edge, Face, Loop, Model, PointCache, Reachable, Shell, Solid, Surface, SurfaceKey,
    Vertex,
};

/// Which reference edge in the topology graph a dangling handle sits on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefKind {
    EdgeBoundVertex,
    FaceSurface,
    HalfEdgeEdge,
    ShellFace,
    SolidShell,
    /// A vertex definition's surface handle.
    VertexSurface,
}

/// Which loop of a face a defect was found in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoopKind {
    Outer,
    Inner(usize),
}

/// Which role a shell plays in its solid — the sign its signed volume must have.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShellRole {
    /// The solid's outer shell: its faces point out of the material, so it encloses
    /// positive volume.
    Outer,
    /// A cavity (inner void): its faces point into the void, so it encloses negative
    /// volume.
    Cavity,
}

/// A single broken invariant. [`validate`] returns every one it finds.
///
/// The f64 residual/tolerance and `Point3` fields mean this is `PartialEq` but
/// not `Eq`/`Hash` — identity of the offending element is carried by
/// `Handle`/index, not by value.
#[derive(Clone, Debug, PartialEq)]
pub enum Violation {
    /// A handle indexes at or past the end of its target store
    /// (`target_index >= target_len`). Guards hand-built models; a model built by operations can
    /// never produce one. Type-erased to `u32` because the six [`RefKind`]s point at six different
    /// `Handle<T>` types.
    // A deserialized model would need the same guard.
    DanglingReference {
        kind: RefKind,
        owner_index: u32,
        target_index: u32,
        target_len: u32,
    },

    /// A loop's half-edge chain does not close: `end(he[at]) != start(he[at+1])`
    /// (indices mod loop length).
    OpenLoop {
        face: Handle<Face>,
        loop_kind: LoopKind,
        at: usize,
    },

    /// An edge is used by a number of half-edges other than two. A closed
    /// 2-manifold uses every edge exactly twice. `use_count == 0` = orphan;
    /// `1` = boundary/open surface; `>= 3` = non-manifold.
    NonManifoldEdge {
        edge: Handle<Edge>,
        use_count: usize,
    },

    /// An edge is used exactly twice but with the *same* `forward` flag — the
    /// two faces traverse it in the same direction (inconsistent orientation).
    NonOpposedEdge {
        edge: Handle<Edge>,
        faces: [Handle<Face>; 2],
    },

    /// An edge whose uses lie in **two shells** of one solid. A shell is one closed boundary,
    /// so each of its edges is used twice within it; an edge shared across shells means one
    /// closed boundary was split between them (each piece open, though the solid's edge counts
    /// are whole). `shells` are the first two the edge was found in, in the solid's order (outer
    /// first, then the cavities).
    EdgeAcrossShells {
        edge: Handle<Edge>,
        shells: [Handle<Shell>; 2],
    },

    /// A vertex whose surface link is not a single circle — a non-manifold "pinch" where two or
    /// more face-fans meet at one point (two solids touching only at a corner), even though every
    /// edge is manifold. Read from the faces' loops: at a vertex a face meets with two separate
    /// loops the answer is not to be trusted either way.
    NonManifoldVertex { vertex: Handle<Vertex> },

    /// A vertex definition whose carrier kinds contradict its variant: a `ThreePlane`
    /// naming a cylinder (three *planes* is the claim), or an `OnSeam` naming two planes
    /// (two planes meet in a line — a line's point IS a three-plane intersection, so the
    /// seam spelling would be hiding an expressible truth). The variants' invariants are
    /// per-variant, and this is the checker that keeps them so. It asks the carriers' **kinds**;
    /// whether they are the surfaces of the faces at the vertex is
    /// [`Self::VertexNamesAbsentSurface`].
    VertexCarrierMismatch { vertex: Handle<Vertex> },

    /// A vertex whose definition names **no point**, decided exactly: a `ThreePlane` whose three
    /// planes are parallel or share a line (from their names), or a `PairCurve` whose two
    /// cylinders' curve has no vertex at its rank. A vertex is a point, so such a definition is a
    /// producer bug however close its cached figure sits to its carriers; the realization refuses
    /// it by the same rule (`nacre::ops::RealizeError::NoPoint`).
    VertexNoPoint { vertex: Handle<Vertex> },

    /// An edge's stated carriers disagree with adjacency: the multiset of the two face
    /// surfaces using the edge is not the stored `Edge::surfaces` pair — or the pair is
    /// self-adjacent (`[s, s]`): no edge separates a surface from itself. The
    /// carriers are stated, never derived, so a mismatch is a producer bug, and the curve
    /// cache derived from wrong carriers would be silently wrong geometry.
    EdgeCarrierMismatch {
        edge: Handle<Edge>,
        stated: [u32; 2],
        observed: [u32; 2],
    },

    /// A vertex's definition names a `surface` none of the faces using the vertex lies on — the
    /// vertex sibling of [`Self::EdgeCarrierMismatch`]. A vertex is where its faces meet, and its
    /// definition is how the point is solved again (after a transform, on replay), so it is
    /// spelled by those faces' surfaces: a corner that merely lies on another surface — the
    /// unbounded cylinder of a lateral that ends below it — is not named by it. The first such
    /// surface of each vertex is reported.
    ///
    /// Stricter than the edge rule: an edge between two faces on one plane may state the
    /// cylinder its arc lies on, but a vertex is held to the faces that meet it.
    VertexNamesAbsentSurface {
        vertex: Handle<Vertex>,
        surface: Handle<Surface>,
    },

    /// **An edge's piece does not name a stretch of its carriers' curve between its ends**
    /// (its `piece`), decided exactly: a piece named where the two surfaces' curve
    /// has none or none named where it has several, a place past the last, or an end that is not on
    /// that piece or that the piece does not run to. The pushing door refuses such an edge by the
    /// same rule. Not asked of two cylinders, or an end, that are not read in one frame.
    EdgePieceMismatch { edge: Handle<Edge> },

    /// A bound vertex is proven off its edge's curve: of the loci the curve's cache is read as (a
    /// line; a rim's round surface and its plane; the two cylinders of a curve they share), the one whose distance (`residual`) is furthest
    /// past `tol`, what the two caches' proven bounds allow plus the rounding of the distance
    /// itself. Asked only where both caches are realized from their truth, as
    /// [`Self::VertexOffSurface`] is.
    VertexOffCurve {
        edge: Handle<Edge>,
        vertex: Handle<Vertex>,
        point: Point3,
        residual: f64,
        tol: f64,
    },

    /// A loop vertex is proven off its face's surface: the distance between the two cached
    /// descriptions (`residual`) is past `tol`, what their proven bounds allow plus the rounding of
    /// the distance itself — so a correct model passes at any size. Asked only where both caches
    /// are realized from their truth; a cache that is not states no bound to hold it to.
    VertexOffSurface {
        face: Handle<Face>,
        vertex: Handle<Vertex>,
        point: Point3,
        residual: f64,
        tol: f64,
    },

    /// A vertex is proven off one of its definition's surfaces — the definition is the truth, so
    /// the cached point must sit on every surface it is defined as meeting, within `tol` as in
    /// [`Self::VertexOffSurface`]. Asked of every live vertex whose cache is realized, against
    /// every realized surface of its definition. `surface_index` is the surface handle's index (like
    /// [`Self::DanglingReference`]).
    // Type-erased so the checker never names geom's `Surface`.
    VertexOffDefinition {
        vertex: Handle<Vertex>,
        surface_index: u32,
        point: Point3,
        residual: f64,
        tol: f64,
    },

    /// `chi = V - E + F - L_i` is odd, so `2(S - G) = chi` has no integer
    /// solution: the boundary cannot be a valid closed 2-manifold.
    EulerParity {
        v: usize,
        e: usize,
        f: usize,
        s: usize,
        inner_loops: usize,
    },

    /// `chi` is even but the implied genus `G = S - chi/2` is negative — more
    /// handles than topologically possible (e.g. disjoint closed surfaces
    /// grouped under a single shell).
    NegativeGenus {
        v: usize,
        e: usize,
        f: usize,
        s: usize,
        inner_loops: usize,
        genus: i64,
    },

    /// A shell's signed self-volume does not have its role's sign: an outer
    /// shell must enclose positive volume, a cavity negative ([`ShellRole`]).
    /// A cavity that points out would *add* to its solid's volume; an outer
    /// shell that points in is a void standing as a solid of its own. The other
    /// checks miss both — a globally-reversed shell keeps edge opposition (so
    /// the manifold check passes) and the same V/E/F/S (so Euler passes). Planar
    /// shells only; a shell with a curved face is not checked here.
    ShellMisoriented {
        solid: Handle<Solid>,
        shell: Handle<Shell>,
        role: ShellRole,
        signed_volume: f64,
    },

    /// A planar face's **loop winding disagrees with its stated orientation**: the
    /// loop's own witness (a polygon's Newell area vector, or a closed rim's
    /// circle) and the outward normal the face states (`plane.normal()` ×
    /// `orientation`, the same normal [`Self::ShellMisoriented`]'s volume integrates) do not
    /// stand as they must. `cos` is their unit dot, and it says which loop spoke:
    ///
    /// * an **outer** loop must *agree* — healthy is `cos ≈ +1`, so `≈ −1` is a
    ///   flipped orientation flag and `≈ 0` a loop that does not span its plane;
    /// * an **inner** loop must *oppose* (a hole winds the other way round) — healthy is
    ///   `cos ≈ −1`, so a reported `≈ +1` is a hole wound like an outer loop.
    ///
    /// All of them are one defect ("the face lies about which way it faces"), so
    /// one variant carries the measurement.
    ///
    /// A wrong flag or winding survives every other check here (edge opposition and Euler are blind
    /// to it) and walks straight into "which side is material".
    // This is the release-side net for an invariant every boolean guards with debug assertions.
    // The volume is `shell_signed_volume`'s; the hole rule is `build_prism`'s, stated once for
    // every producer; the debug net is `collect_planes`'.
    FaceMisoriented { face: Handle<Face>, cos: f64 },

    /// A cylinder's exact truth (`CylinderDef`) and its f64 cache describe **different
    /// cylinders**. `field` names the disagreeing quantity (`"radius"`, `"origin"`, `"dir"`,
    /// `"ref_dir"`), the two values are the def's realization and the cache's, one component at a
    /// time.
    ///
    /// The defects it is there for are large, not subtle — a `ref_dir` turned ~90° (a component moves
    /// by ~1), a `dir` off by its own length (raw where a unit vector was meant) — while a healthy
    /// model sits within a few machine epsilons; the threshold sits between at [`CYL_TRUTH_EPS`].
    // The two-descriptions net: coefficients-beside-witness shows that two exact-looking descriptions
    // of one surface can drift apart, and the cure is a consumer-side postcondition, not trust in the
    // producer. The ~90° turn is what a wrong seam tie-break makes.
    CylinderTruthCacheMismatch {
        surface_index: u32,
        field: &'static str,
        def_value: f64,
        cache_value: f64,
    },
    /// **Two handles of one surface** — `twin` derives the same interning key as the earlier
    /// `kept` (a plane's canonical name, a nameless `Through` statement, a cylinder's whole
    /// statement — each with its motion). The kernel interns every surface it builds, so a model
    /// built by operations never holds one. A later handle sharing the key reports against the first.
    // Every door interns; what this nets is a road to the arena that skipped the table, which compiles
    // and leaves every other check green but `Violation::SurfaceNameMismatch` (that road stores no
    // name).
    DuplicateSurface {
        kept: Handle<Surface>,
        twin: Handle<Surface>,
    },
    /// **A plane's stored name is not the one its truth derives** ([`Model::surface_name`] against
    /// the name its interning key derives, `None` where the key is not a name — a cylinder, a
    /// nameless `Through` statement, collinear points). Three shapes: a name missing
    /// where the points derive one, a name where they derive none, a different name.
    ///
    /// A plane's name is what its exact questions and the realization of its cache read, so a
    /// missing or wrong one changes how the plane is judged and realized while the geometry the
    /// other checks measure can stay as it was. A model built through the kernel's doors never
    /// holds one.
    SurfaceNameMismatch {
        // Boxed: the variant is rare and a name is large — unboxed, every violation would be sized
        // for two of them.
        surface: Handle<Surface>,
        stored: Option<Box<nacre_exact::PlaneName>>,
        derived: Option<Box<nacre_exact::PlaneName>>,
    },
}

/// How far a cylinder def's realization may sit from the cache, per component, before
/// [`Violation::CylinderTruthCacheMismatch`] fires — `|def − cache| ≤ CYL_TRUTH_EPS ·
/// max(1, |def|, |cache|)`, a mixed absolute/relative bound. Not an ulp count: a healthy cache can
/// carry ~1e−17 in a component the exact statement holds at exactly `0.0`, and ulps are
/// meaningless across zero. A healthy model sits within ~1e−17 absolute; the defects the check
/// exists for move a component by ~10¹⁵·ε.
// The ~1e−17 is the cache's Gram–Schmidt smearing into a slot the def's shuffle keeps at `0.0`.
// Measured on a full-width random axis; `nacre-topo/tests/cylinder_truth.rs` sees 0–1 ulp on the
// nonzero components.
pub const CYL_TRUTH_EPS: f64 = 8.0 * f64::EPSILON;

/// Check `model`'s invariants, returning all violations (empty = valid).
///
/// Reference integrity runs first and short-circuits: a model with a dangling handle reports only
/// those violations, and the later checks — which would panic on one — do not run. The adjacency
/// index is built here; the model holds none.
// Reference integrity uses only `.index()` / `.len()` (never `Store::get`), so it is safe on a
// corrupt model; the later checks dereference handles via `get`.
pub fn validate(model: &Model) -> Vec<Violation> {
    let mut out = Vec::new();

    check_reference_integrity(model, &mut out);
    if !out.is_empty() {
        return out;
    }

    // The live model, not the whole append-only arena: superseded
    // cells stay in the store but drop out here, so they neither break Euler nor
    // pollute manifold use-counts. Reference integrity ran first (and would have
    // short-circuited on a dangling handle), so this traversal is in-bounds.
    let reach = model.reachable();
    let adj = Adjacency::rebuild(model);
    check_vertex_def_carriers(model, &mut out);
    check_vertex_carriers_at_its_faces(model, &adj, &reach, &mut out);
    check_vertex_names_a_point(model, &mut out);
    check_edge_pieces(model, &reach, &mut out);
    check_surface_keys(model, &mut out);
    check_loop_closure(model, &reach, &mut out);
    check_manifold(model, &adj, &reach, &mut out);
    check_shell_closure(model, &mut out);
    check_shell_orientation(model, &mut out);
    check_face_orientation(model, &reach, &mut out);
    check_cylinder_truth(model, &reach, &mut out);
    check_geometric_incidence(model, &reach, &mut out);
    check_euler_poincare(model, &reach, &mut out);
    out
}

// **No vertex carries a measured tolerance — a vertex on a surface or a curve is held to what its
// caches prove.** The cache stores no residual: what it knows is *whether it was realized* and, if
// so, a proven bound on each of its numbers — a vertex's coordinate (`PointCache::Realized`), a
// surface's (`PlaneBound`, `CylinderBound`) and a curve's (`LineBound`, `EllipseBound`). Those
// bounds say how far each cache is from the truth, and the truth's point lies on the truth's
// surface and curve, so together they bound how far the cached point can sit from the cached
// surface or curve (`SurfaceCache::distance_and_allowance`, `EdgeCache::distance_and_allowance`) —
// at any size, with no constant. A cache that is not realized states no bound and is not held.

/// **This check walks the whole arena on purpose — superseded cells included.**
///
/// Every other check in this file filters by [`Reachable`], and this one deliberately does not:
/// a torn page is torn whether or not anything still points at it. An editing op supersedes old
/// cells rather than removing them, so the dead share grows with history — measured
/// at 0% for a fresh solid, ~50% after a boolean, and **99%** at depth 120 (960 of 968 vertices).
/// Filtering here would make the check quieter, not cleaner.
///
/// **The premise is not privacy, it is `Store` being append-only** — its public surface is
/// `new·push·get·handle_at·len·is_empty·iter`, with no removal at all. So an index that was once
/// valid stays valid forever and a bounds check cannot fire on a dead cell; the violations this
/// finds are real dangling references, never arena residue.
///
/// **Do not "optimize" this by adding a `reach` filter.** Four tests plant corruption in cells
/// that are *unreachable by construction* and go red the moment this stops looking:
/// `dangling_reference_solid_shell`, `dangling_reference_vertex_definition`,
/// `a_contradictory_pierce_def_is_flagged`, `a_contradictory_vertex_def_is_flagged`.
fn check_reference_integrity(m: &Model, out: &mut Vec<Violation>) {
    let mut i = 0u32;
    while let Some(eh) = m.edge_handle_at(i) {
        i += 1;
        let edge = m.edge(eh);
        // (There is no curve handle to check: the curve is a cache beside the store, not a
        // reference an edge can dangle.)
        {
            for v in edge.vertices {
                if v.index() as usize >= m.vertex_count() {
                    out.push(Violation::DanglingReference {
                        kind: RefKind::EdgeBoundVertex,
                        owner_index: eh.index(),
                        target_index: v.index(),
                        target_len: m.vertex_count() as u32,
                    });
                }
            }
        }
    }

    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        // The surfaces store is private — bounds-check against its count.
        if face.surface.index() as usize >= m.surface_count() {
            out.push(Violation::DanglingReference {
                kind: RefKind::FaceSurface,
                owner_index: fh.index(),
                target_index: face.surface.index(),
                target_len: m.surface_count() as u32,
            });
        }
        for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
            for he in &lp.half_edges {
                if he.edge.index() as usize >= m.edge_count() {
                    out.push(Violation::DanglingReference {
                        kind: RefKind::HalfEdgeEdge,
                        owner_index: fh.index(),
                        target_index: he.edge.index(),
                        target_len: m.edge_count() as u32,
                    });
                }
            }
        }
    }

    let mut i = 0u32;
    while let Some(sh) = m.shell_handle_at(i) {
        i += 1;
        let shell = m.shell(sh);
        for f in &shell.faces {
            if f.index() as usize >= m.face_count() {
                out.push(Violation::DanglingReference {
                    kind: RefKind::ShellFace,
                    owner_index: sh.index(),
                    target_index: f.index(),
                    target_len: m.face_count() as u32,
                });
            }
        }
    }

    let mut i = 0u32;
    while let Some(soh) = m.solid_handle_at(i) {
        i += 1;
        let solid = m.solid(soh);
        for sh in std::iter::once(&solid.outer).chain(solid.cavities.iter()) {
            if sh.index() as usize >= m.shell_count() {
                out.push(Violation::DanglingReference {
                    kind: RefKind::SolidShell,
                    owner_index: soh.index(),
                    target_index: sh.index(),
                    target_len: m.shell_count() as u32,
                });
            }
        }
    }

    // Every vertex's definition references surfaces by handle (the definition is the
    // vertex, so this covers all of them, not just the discovered population).
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        let vertex = m.vertex(vh);
        for s in vertex.carriers() {
            if s.index() as usize >= m.surface_count() {
                out.push(Violation::DanglingReference {
                    kind: RefKind::VertexSurface,
                    owner_index: vh.index(),
                    target_index: s.index(),
                    target_len: m.surface_count() as u32,
                });
            }
        }
    }
}

fn check_euler_poincare(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    // Count the live model only, not the append-only store lengths.
    let v = reach.vertices.len();
    let e = reach.edges.len();
    let f = reach.faces.len();
    let s = reach.shells.len();
    let inner_loops: usize = reach.faces.iter().map(|fh| m.face(*fh).inner.len()).sum();

    // i64: E can exceed V + F. V - E + F - L_i = 2(S - G) for a closed 2-manifold.
    let chi = v as i64 - e as i64 + f as i64 - inner_loops as i64;
    if chi % 2 != 0 {
        out.push(Violation::EulerParity {
            v,
            e,
            f,
            s,
            inner_loops,
        });
    } else {
        let genus = s as i64 - chi / 2;
        if genus < 0 {
            out.push(Violation::NegativeGenus {
                v,
                e,
                f,
                s,
                inner_loops,
                genus,
            });
        }
    }
}

/// **«One surface, one handle», and each plane's stored name** — no two handles of the arena
/// derive one interning key ([`Violation::DuplicateSurface`]), and every surface's stored name is
/// the one in its key ([`Violation::SurfaceNameMismatch`]). The key is re-derived from each
/// surface's truth, never read from the tables it would be checking, so a surface that reached
/// the arena past the table is seen. Runs after reference integrity (it dereferences surface
/// handles). One key per surface serves both: deriving it is most of this function's cost.
///
/// **The name check is the discard-and-regenerate lock.** A `Through` statement's key reads its
/// carriers' *stored* names, so this compares each name against its truth and the names stored
/// below it — and a carrier is always a lower handle (its vertex existed before the statement).
/// Every name agreeing here is therefore the same as every name rebuilt from the truth in handle
/// order coming out equal; and where some disagree, the lowest of them is wrong in itself, every
/// name below it agreeing.
///
/// **Full-arena, like [`check_reference_integrity`]** — surfaces are shared definitions that
/// nothing supersedes, so a duplicate is one whether or not a live face still cites it.
///
/// **Its cost grows with the arena, not the live model.** Measured on a model of 2,000 recorded
/// quarter turns (12,022 surfaces, a dozen live faces): 16 ms of `validate`'s 19 ms; on an 80-fin
/// rotated fold (325 surfaces) 4%. The suite's wall clock did not move, and no application calls
/// `validate`.
fn check_surface_keys(m: &Model, out: &mut Vec<Violation>) {
    let mut first: std::collections::HashMap<SurfaceKey, Handle<Surface>> =
        std::collections::HashMap::new();
    let mut i = 0u32;
    while let Some(h) = m.surface_handle_at(i) {
        i += 1;
        let key = m.surface_key(m.surface(h));
        let derived = match &key {
            Some(SurfaceKey::Name(n, _)) => Some(n),
            _ => None,
        };
        let stored = m.surface_name(h);
        if stored != derived {
            out.push(Violation::SurfaceNameMismatch {
                surface: h,
                stored: stored.cloned().map(Box::new),
                derived: derived.cloned().map(Box::new),
            });
        }
        let Some(key) = key else {
            continue; // collinear points: no name, nothing to collide with
        };
        match first.entry(key) {
            std::collections::hash_map::Entry::Occupied(e) => {
                out.push(Violation::DuplicateSurface {
                    kept: *e.get(),
                    twin: h,
                });
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert(h);
            }
        }
    }
}

/// Structural check: each vertex definition's carrier kinds must match its variant —
/// `ThreePlane` names planes only, `OnSeam` includes a non-plane. Runs after reference
/// integrity (it dereferences surface handles).
///
/// **Full-arena, like [`check_reference_integrity`] and for the same reason** — a definition
/// that contradicts its own carriers is wrong whether or not a live solid still names that
/// vertex. Two of the four planted-corruption tests land here.
fn check_vertex_def_carriers(m: &Model, out: &mut Vec<Violation>) {
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        let vertex = m.vertex(vh);
        let bad = match vertex {
            Vertex::ThreePlane(planes) => planes
                .iter()
                .any(|&s| !matches!(m.surface(s), Surface::Plane { .. })),
            Vertex::OnSeam(pair) => pair
                .iter()
                .all(|&s| matches!(m.surface(s), Surface::Plane { .. })),
            // The structure says the kinds: two planes and one cylinder, positionally.
            Vertex::Pierce {
                planes, cylinder, ..
            } => {
                planes
                    .iter()
                    .any(|&s| !matches!(m.surface(s), Surface::Plane { .. }))
                    || !matches!(m.surface(*cylinder), Surface::Cylinder { .. })
            }
            // One plane and two cylinders, positionally. Which of the points `rank` names is not
            // checked: every one of them lies on all three carriers.
            Vertex::CylinderPair {
                plane, cylinders, ..
            } => {
                !matches!(m.surface(*plane), Surface::Plane { .. })
                    || cylinders
                        .iter()
                        .any(|&s| !matches!(m.surface(s), Surface::Cylinder { .. }))
            }
            // Two cylinders. Whether `rank` names a point is `check_vertex_names_a_point`'s.
            Vertex::PairCurve { cylinders, .. } => cylinders
                .iter()
                .any(|&s| !matches!(m.surface(s), Surface::Cylinder { .. })),
        };
        if bad {
            out.push(Violation::VertexCarrierMismatch { vertex: vh });
        }
    }
}

/// Each live vertex's definition names only surfaces of the faces that use it
/// ([`Violation::VertexNamesAbsentSurface`]). Live cells only, like every check but the arena
/// walks beside it: a cell nothing reaches has no faces to be named by.
fn check_vertex_carriers_at_its_faces(
    m: &Model,
    adj: &Adjacency,
    reach: &Reachable,
    out: &mut Vec<Violation>,
) {
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        if !reach.vertices.contains(&vh) {
            continue;
        }
        let at: Vec<Handle<Surface>> = adj
            .vertex_edges
            .get(&vh)
            .into_iter()
            .flatten()
            .flat_map(|e| adj.edge_uses.get(e).into_iter().flatten())
            .map(|&(fh, _)| m.face(fh).surface)
            .collect();
        if let Some(surface) = m.vertex(vh).carriers().find(|c| !at.contains(c)) {
            out.push(Violation::VertexNamesAbsentSurface {
                vertex: vh,
                surface,
            });
        }
    }
}

/// Each three-plane definition must name a point: its planes' names, read in the one frame they
/// speak, have a nonzero determinant. Each pair-curve definition too: its two cylinders, read in
/// the frame they are read in together, have a curve with a vertex at its rank. Full-arena, like
/// [`check_vertex_def_carriers`] and for the same reason.
///
/// **Asked only where the carriers answer.** A three-plane definition whose carriers share no
/// frame the names speak — a mixed-frame `Through` carrier, or histories that part with no world
/// name to meet in — is not asked: no exact question here tells its "no point" from "not yet", and
/// the judgement that could (`nacre-judge`) is above this crate. Nor is a pair of cylinders read in
/// no frame.
fn check_vertex_names_a_point(m: &Model, out: &mut Vec<Violation>) {
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        let no_point = match *m.vertex(vh) {
            Vertex::PairCurve { cylinders, rank } => matches!(
                m.pair_curve_point(cylinders, rank),
                Some(nacre_topo::PairPoint::NoPoint)
            ),
            ref def => m.vertex_named_meet(def) == Some(nacre_topo::NamedMeet::NoPoint),
        };
        if no_point {
            out.push(Violation::VertexNoPoint { vertex: vh });
        }
    }
}

/// Each live edge's piece names a stretch of its carriers' curve between its ends
/// ([`Violation::EdgePieceMismatch`]). One cylinder stated twice is [`Violation::EdgeCarrierMismatch`]'s
/// alone.
fn check_edge_pieces(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    let mut i = 0u32;
    while let Some(eh) = m.edge_handle_at(i) {
        i += 1;
        let [a, b] = m.edge(eh).surfaces;
        if a == b || !reach.edges.contains(&eh) {
            continue;
        }
        if m.edge_piece_stands(eh) == Some(false) {
            out.push(Violation::EdgePieceMismatch { edge: eh });
        }
    }
}

fn check_loop_closure(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    // Store order (deterministic), filtered to the live faces.
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        if !reach.faces.contains(&fh) {
            continue;
        }
        check_loop(m, fh, LoopKind::Outer, &face.outer, out);
        for (i, lp) in face.inner.iter().enumerate() {
            check_loop(m, fh, LoopKind::Inner(i), lp, out);
        }
    }
}

fn check_loop(m: &Model, fh: Handle<Face>, kind: LoopKind, lp: &Loop, out: &mut Vec<Violation>) {
    let hes = &lp.half_edges;
    let n = hes.len();
    if n == 0 {
        out.push(Violation::OpenLoop {
            face: fh,
            loop_kind: kind,
            at: 0,
        });
        return;
    }
    let ends: Vec<[Handle<Vertex>; 2]> = hes.iter().map(|&he| m.he_ends(he)).collect();
    for i in 0..n {
        if ends[i][1] != ends[(i + 1) % n][0] {
            out.push(Violation::OpenLoop {
                face: fh,
                loop_kind: kind,
                at: i,
            });
        }
    }
}

fn check_manifold(m: &Model, adj: &Adjacency, reach: &Reachable, out: &mut Vec<Violation>) {
    // Live edges only: a superseded edge left in the store has 0 uses
    // in the live adjacency but is not a defect — skip it. Every reachable edge
    // is referenced by a live face, so it must be used exactly twice.
    let mut i = 0u32;
    while let Some(eh) = m.edge_handle_at(i) {
        i += 1;
        let _edge = m.edge(eh);
        if !reach.edges.contains(&eh) {
            continue;
        }
        let uses = adj.edge_uses.get(&eh).map(Vec::as_slice).unwrap_or(&[]);
        if uses.len() != 2 {
            out.push(Violation::NonManifoldEdge {
                edge: eh,
                use_count: uses.len(),
            });
        } else {
            if uses[0].1 == uses[1].1 {
                out.push(Violation::NonOpposedEdge {
                    edge: eh,
                    faces: [uses[0].0, uses[1].0],
                });
            }
            // The stated carriers must agree with adjacency. Two different using
            // surfaces must *be* the stated pair (as a multiset). Two
            // using faces on **one** surface (a cylinder panel and its neighbouring band
            // sharing an arc) cannot spell the
            // carrier pair between them: the shared surface must be one of the stated two,
            // and the *other* stated carrier is what the curve derivation crosses it with —
            // which is the whole purpose of the check (wrong carriers ⇒ a silently wrong
            // curve cache). And no edge separates a surface from itself: `[s, s]` is never a
            // carrier pair, on a plane or a cylinder (a lateral is bounded by its rims).
            let stated = _edge.surfaces;
            let mut observed = [m.face(uses[0].0).surface, m.face(uses[1].0).surface];
            if observed[1].index() < observed[0].index() {
                observed.swap(0, 1);
            }
            let self_pair = stated[0] == stated[1];
            let agrees = if observed[0] == observed[1] {
                stated.contains(&observed[0])
            } else {
                stated == observed
            };
            if !agrees || self_pair {
                out.push(Violation::EdgeCarrierMismatch {
                    edge: eh,
                    stated: [stated[0].index(), stated[1].index()],
                    observed: [observed[0].index(), observed[1].index()],
                });
            }
        }
    }
    // Non-manifold *vertices* (pinch points) — every edge can be manifold yet two fans of faces
    // meet at one vertex. Read off the live faces' loops, so every returned vertex is live.
    let mut faces: Vec<_> = reach.faces.iter().copied().collect();
    faces.sort_unstable_by_key(|h| h.index());
    for vertex in nacre_topo::nonmanifold_vertices(m, faces) {
        out.push(Violation::NonManifoldVertex { vertex });
    }
}

/// Each edge a live solid uses lies in one of its shells — a shell is one closed boundary
/// ([`Violation::EdgeAcrossShells`]). A face listed in two shells counts in the first, as the
/// reachability walk counts it once. Runs after the reference-integrity short-circuit, so every
/// dereferenced handle is in bounds.
fn check_shell_closure(m: &Model, out: &mut Vec<Violation>) {
    for &sh in m.live_solids() {
        if sh.index() as usize >= m.solid_count() {
            continue;
        }
        let solid = m.solid(sh);
        let mut seen_faces: std::collections::HashSet<Handle<Face>> =
            std::collections::HashSet::new();
        let mut edge_shell: std::collections::HashMap<Handle<Edge>, Handle<Shell>> =
            std::collections::HashMap::new();
        let mut across: Vec<(Handle<Edge>, [Handle<Shell>; 2])> = Vec::new();
        for shell in std::iter::once(solid.outer).chain(solid.cavities.iter().copied()) {
            for &fh in &m.shell(shell).faces {
                if !seen_faces.insert(fh) {
                    continue;
                }
                let face = m.face(fh);
                for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
                    for he in &lp.half_edges {
                        let first = *edge_shell.entry(he.edge).or_insert(shell);
                        if first != shell && !across.iter().any(|(e, _)| *e == he.edge) {
                            across.push((he.edge, [first, shell]));
                        }
                    }
                }
            }
        }
        across.sort_by_key(|(e, _)| e.index());
        for (edge, shells) in across {
            out.push(Violation::EdgeAcrossShells { edge, shells });
        }
    }
}

/// Each live solid's shells must enclose volume of their role's sign: the
/// shell's signed self-volume (via each face's `plane.normal() × orientation`,
/// the same normal `nacre-props` integrates) is positive for the outer shell and
/// negative for a cavity. Zero is neither. Runs after the reference-integrity
/// short-circuit, so every dereferenced handle is in bounds.
fn check_shell_orientation(m: &Model, out: &mut Vec<Violation>) {
    for &sh in m.live_solids() {
        if sh.index() as usize >= m.solid_count() {
            continue;
        }
        let solid = m.solid(sh);
        let shells = std::iter::once((solid.outer, ShellRole::Outer))
            .chain(solid.cavities.iter().map(|&c| (c, ShellRole::Cavity)));
        for (shell, role) in shells {
            let Some(v) = shell_signed_volume(m, shell) else {
                continue;
            };
            let right = match role {
                ShellRole::Outer => v > 0.0,
                ShellRole::Cavity => v < 0.0,
            };
            if !right {
                out.push(Violation::ShellMisoriented {
                    solid: sh,
                    shell,
                    role,
                    signed_volume: v,
                });
            }
        }
    }
}

/// Signed volume of a planar shell via the divergence theorem, about a
/// shell-local reference `R` (the closed-surface identity `∮ n̂ dA = 0` makes it
/// `R`-independent; a local `R` avoids the cancellation an origin-far shell
/// would suffer). Outward-oriented shell ⇒ `+V`; a correct inward cavity ⇒ `−V`.
/// `None` if the shell is empty, a face is non-planar (only a planar shell is
/// checked; a curved one is not), or a loop has fewer than three half-edges or
/// encloses no area. Mirrors the plane arm of `nacre-props`' `face_integrals`,
/// duplicated to keep validate off the props layer.
fn shell_signed_volume(m: &Model, shell: Handle<Shell>) -> Option<f64> {
    let faces = &m.shell(shell).faces;
    let first = m.face(*faces.first()?);
    let reference = m.vertex_point(loop_start(m, &first.outer)?);

    let mut flux = 0.0;
    for &fh in faces {
        let face = m.face(fh);
        let plane = match m.surface_cache(face.surface) {
            nacre_topo::SurfaceCache::Plane { cache: plane, .. } => plane.value(),
            // Only a planar shell is checked; a curved one is not. An arm rather than an
            // `else`, so a third surface kind is a compile error here and its author decides
            // whether its flux can be summed.
            nacre_topo::SurfaceCache::Cylinder { .. } => return None,
        };
        let sign = f64::from(face.orientation.sign());
        let normal = plane.normal() * sign;
        let (area, centroid) = loop_area_centroid(m, &face.outer)?;
        flux += normal.dot(centroid - reference) * area;
        for hole in &face.inner {
            let (a_in, c_in) = loop_area_centroid(m, hole)?;
            flux -= normal.dot(c_in - reference) * a_in;
        }
    }
    Some(flux / 3.0)
}

/// **A loop's own witness of which way its face points**, unit — the normal the
/// loop winds CCW about.
///
/// Two shapes answer, and neither reads the face's own plane, which is what
/// makes the witness independent of the thing it checks:
///
/// * a **polygon**: the Newell area vector, which no single collinear corner can
///   fool;
/// * a **closed rim**: one half-edge whose curve is a full circle — a cylinder
///   cap's loop, where there is no polygon at all. Its direction comes from the
///   *cylinder's* axis ([`nacre_topo::Model::derive_edge_curve`] builds the
///   circle from `axis.direction()`; the plane only says where the centre sits),
///   so comparing it against the cap plane's normal compares two surfaces, not a
///   value with itself. `forward` reads as it must for a rim whose start is its
///   end: along the circle's own parameterization.
///
/// `None` where the loop witnesses nothing: an unclosed chain (`OpenLoop`
/// already names that face's defect, and measuring a broken chain would only add
/// noise beside it — the more-specific-defect-first rule), fewer than three
/// points with no circle to fall back on, or a Newell sum of exactly zero.
///
/// A loop mixing **arcs** with straight edges adds each arc's witness the same way a
/// full rim is one: the chord Newell sum alone reads an arc-dominated loop **backwards** (the
/// turned boss's crescent — the region between chord and long arc lies on the chord's other
/// side), so every circle half-edge contributes its **circular segment**'s area vector —
/// `Ellipse::segment_area` about its plane's normal, signed by traversal, with Δθ read from
/// the edge's stored `[from, to]` order (CCW about the axis, the arc convention;
/// `Ellipse::angle_of` is the one spelling) — and a closed edge `[v, v]` in a loop of several, the
/// circle a groove's tip touches, is the whole turn. A digon (chord + arc, two points) has an empty
/// Newell sum and one segment — which is why the too-few-points refusal only applies to
/// all-line loops.
fn loop_winding(m: &Model, lp: &Loop) -> Option<Vector3> {
    let mut arcs: Vec<(&nacre_topo::HalfEdge, nacre_geom::Ellipse)> = Vec::new();
    for he in &lp.half_edges {
        match m.edge_curve(he.edge) {
            nacre_geom::Curve::Line(_) => {}
            nacre_geom::Curve::Ellipse(c) => arcs.push((he, c)),
            // It lies in no plane, so a loop it is in winds about none.
            nacre_geom::Curve::PairArc(_) => return None,
        }
    }
    if let ([_], [(he, c)]) = (&lp.half_edges[..], &arcs[..]) {
        return Some(c.plane_normal() * if he.forward { 1.0 } else { -1.0 });
    }
    let pts = loop_points(m, lp);
    let n = pts.len();
    if n < 3 && arcs.is_empty() {
        return None;
    }
    let hes = &lp.half_edges;
    if (0..n).any(|i| m.he_ends(hes[i])[1] != m.he_ends(hes[(i + 1) % n])[0]) {
        return None;
    }
    let chords = (0..n).fold(Vector3::zero(), |acc, i| {
        acc + (pts[i] - pts[0]).cross(pts[(i + 1) % n] - pts[0])
    });
    let sum = arcs.iter().fold(chords, |acc, (he, c)| {
        let [va, vb] = m.edge(he.edge).vertices;
        // A closed edge `[v, v]` is the whole turn — its ends cannot say so.
        let dt = if va == vb {
            std::f64::consts::TAU
        } else {
            (c.angle_of(m.vertex_point(vb)) - c.angle_of(m.vertex_point(va)))
                .rem_euclid(std::f64::consts::TAU)
        };
        let sign = if he.forward { 1.0 } else { -1.0 };
        // The Newell fold above is twice the area vector; scale the segment to match.
        acc + c.plane_normal() * (2.0 * sign * c.segment_area(dt))
    });
    sum.normalize()
}

/// Each live planar face's loops must stand the way the face says it faces: the
/// **outer** loop winds CCW about the stated outward normal, and every **inner**
/// loop the other way round (the rule `build_prism` states once, for every
/// producer). The loops are the one independent witness of "which way is out",
/// so [`loop_winding`] is compared against `plane.normal()` × `orientation`.
///
/// Skipped where a face cannot be asked: **non-planar** ones — a cylinder's
/// lateral normal changes from point to point, so "the face's normal" is not a
/// question — and loops that witness nothing ([`loop_winding`] returns `None`).
fn check_face_orientation(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        if !reach.faces.contains(&fh) {
            continue;
        }
        let plane = match m.surface_cache(face.surface) {
            nacre_topo::SurfaceCache::Plane { cache: plane, .. } => plane.value(),
            // A cylinder's lateral normal changes from point to point, so "the face's normal" is
            // not a question. An arm rather than an `else`, so a third surface kind is a compile
            // error here and its author decides whether it can be asked.
            nacre_topo::SurfaceCache::Cylinder { .. } => continue,
        };
        let stated = plane.normal() * f64::from(face.orientation.sign());
        // Two aligned unit vectors sit at ±1; 0.5 is the same "a full unit from
        // the sign boundary" margin the boolean's own asserts use. A middling
        // `cos` is reported rather than skipped — for a rim it means the circle
        // does not lie in this face's plane, which is as much a defect as a
        // flipped flag, and one more silent skip is what let a cylinder ship
        // with both caps facing the same way.
        if let Some(dir) = loop_winding(m, &face.outer) {
            let cos = dir.dot(stated);
            if cos <= 0.5 {
                out.push(Violation::FaceMisoriented { face: fh, cos });
            }
        }
        for hole in &face.inner {
            if let Some(dir) = loop_winding(m, hole) {
                let cos = dir.dot(stated);
                if cos >= -0.5 {
                    out.push(Violation::FaceMisoriented { face: fh, cos });
                }
            }
        }
    }
}

/// The start vertex of a loop's first half-edge (`None` for an empty loop).
fn loop_start(m: &Model, lp: &Loop) -> Option<Handle<Vertex>> {
    lp.half_edges.first().map(|&he| m.he_start(he))
}

/// A loop's traversal-order start points, one per half-edge.
fn loop_points(m: &Model, lp: &Loop) -> Vec<Point3> {
    lp.half_edges
        .iter()
        .map(|&he| m.vertex_point(m.he_start(he)))
        .collect()
}

/// `(unsigned area, area-weighted centroid)` of a planar polygon loop, via a
/// signed triangle fan from the first vertex (exact for concave loops). `None`
/// if the loop has fewer than three half-edges or encloses no area.
fn loop_area_centroid(m: &Model, lp: &Loop) -> Option<(f64, Point3)> {
    let pts = loop_points(m, lp);
    if pts.len() < 3 {
        return None;
    }
    let base = pts[0];
    let mut area_vec = Vector3::zero();
    for w in pts[1..].windows(2) {
        area_vec += (w[0] - base).cross(w[1] - base);
    }
    let unit = area_vec.normalize()?;
    let mut weighted = Vector3::zero();
    let mut weight = 0.0;
    for w in pts[1..].windows(2) {
        let signed = (w[0] - base).cross(w[1] - base).dot(unit);
        let centroid_rel = ((w[0] - base) + (w[1] - base)) * (1.0 / 3.0);
        weighted += centroid_rel * signed;
        weight += signed;
    }
    Some((0.5 * area_vec.norm(), base + weighted * (1.0 / weight)))
}

/// **The def and the cache must describe one cylinder** — see
/// [`Violation::CylinderTruthCacheMismatch`]. The radius is compared on every cylinder (it is
/// invariant under every rigid motion, and a mirrored cylinder cannot exist); the frame —
/// origin, axis direction, seam direction — only where the statement is world-spoken
/// (`motion: None`): a recorded chain states the def *before* the motion, and realizing a
/// statement through its chain is machinery this net deliberately does not build.
fn check_cylinder_truth(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    let mut seen: std::collections::HashSet<Handle<Surface>> = std::collections::HashSet::new();
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        if !reach.faces.contains(&fh) || !seen.insert(face.surface) {
            continue;
        }
        let cy = match m.surface_cache(face.surface) {
            nacre_topo::SurfaceCache::Cylinder { cache: cy } => cy.value(),
            // A plane has no truth-versus-cache residual to check here: its truth is exact
            // points, and its orientation is `check_face_orientation`'s question. An arm
            // rather than an `else`, so a third surface kind is a compile error here and its
            // author decides what its truth check is.
            nacre_topo::SurfaceCache::Plane { .. } => continue,
        };
        let (def, motion) = match m.surface(face.surface) {
            nacre_topo::Surface::Cylinder { def, motion } => (def, motion),
            // The stores are index-parallel with one entry door, so a kind mismatch cannot
            // arise; it is transform's `unreachable!`, not this check's proposition.
            nacre_topo::Surface::Plane { .. } => continue,
        };
        let surface_index = face.surface.index();
        let mut flag = |field: &'static str, dv: f64, cv: f64| {
            let scale = 1f64.max(dv.abs()).max(cv.abs());
            if (dv - cv).abs() > CYL_TRUTH_EPS * scale {
                out.push(Violation::CylinderTruthCacheMismatch {
                    surface_index,
                    field,
                    def_value: dv,
                    cache_value: cv,
                });
            }
        };
        if let Some(r) = def.radius_f64() {
            flag("radius", r, cy.radius());
        }
        if motion.is_some() {
            continue;
        }
        let co = cy.axis().origin().as_array();
        // Each stated number's nearest `f64`; one no normal `f64` says is not compared.
        for (k, o) in def.origin().iter().enumerate() {
            if let Some(o) = o.nearest_f64() {
                flag("origin", o, co[k]);
            }
        }
        // The raw exact directions are positively parallel to the cache's unit ones, so their
        // own realizations, normalized, must land beside them. (No `Rat` in a signature here —
        // scalar types flow through topo's API, and this crate deliberately never names them.)
        let seam = def.ref_dir().each_ref().map(|c| c.nearest_f64());
        for (raw, cache_v, name) in [
            (
                Some(def.dir().map(|c| c.to_f64())),
                cy.axis().direction(),
                "dir",
            ),
            (
                seam[0]
                    .zip(seam[1])
                    .zip(seam[2])
                    .map(|((x, y), z)| [x, y, z]),
                cy.ref_dir(),
                "ref_dir",
            ),
        ] {
            if let Some(u) = raw.and_then(|v| Vector3::from_array(v).normalize()) {
                for k in 0..3 {
                    flag(name, u[k], cache_v[k]);
                }
            }
        }
    }
}

fn check_geometric_incidence(m: &Model, reach: &Reachable, out: &mut Vec<Violation>) {
    // Each live edge's bound vertices must lie on the edge's curve.
    let mut i = 0u32;
    while let Some(eh) = m.edge_handle_at(i) {
        i += 1;
        let edge = m.edge(eh);
        if !reach.edges.contains(&eh) {
            continue;
        }
        for vh in edge.vertices {
            if let Some((residual, tol)) = off_curve(m, vh, eh) {
                out.push(Violation::VertexOffCurve {
                    edge: eh,
                    vertex: vh,
                    point: m.vertex_point(vh),
                    residual,
                    tol,
                });
            }
        }
    }
    // Each loop vertex must lie on its face's surface cache.
    //
    // The **cache** is the proposition here, not a shortcut: this asks how far a cached vertex
    // coordinate sits from its cached carrier — one rounded description against another. The
    // truth-side question (does the definition match its carriers' kinds) is
    // `check_vertex_def_carriers`, and it asks the truth.
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        if !reach.faces.contains(&fh) {
            continue;
        }
        for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
            for &he in &lp.half_edges {
                let vh = m.he_start(he);
                if let Some((residual, tol)) = off_surface(m, vh, face.surface) {
                    out.push(Violation::VertexOffSurface {
                        face: fh,
                        vertex: vh,
                        point: m.vertex_point(vh),
                        residual,
                        tol,
                    });
                }
            }
        }
    }
    // **Every** live vertex must lie on every surface its definition claims it meets (the
    // definition is the truth, the point is a cache of it). Reference integrity ran first, so the
    // definition's surface handles are in bounds.
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        if !reach.vertices.contains(&vh) {
            continue;
        }
        for sh in m.vertex(vh).carriers() {
            if let Some((residual, tol)) = off_surface(m, vh, sh) {
                out.push(Violation::VertexOffDefinition {
                    vertex: vh,
                    surface_index: sh.index(),
                    point: m.vertex_point(vh),
                    residual,
                    tol,
                });
            }
        }
    }
}

/// **A vertex's cache proven off a surface's cache** — `(residual, tol)` where the distance
/// between the two is past what their caches allow
/// ([`nacre_topo::SurfaceCache::distance_and_allowance`]); `None` where it is not, and where either
/// cache claims no realization (`Ceiling`, `Unrealized`): such a cache states no bound to derive an
/// allowance from. One-sided: a violation is proven, never the absence of one.
fn off_surface(m: &Model, vh: Handle<Vertex>, sh: Handle<Surface>) -> Option<(f64, f64)> {
    let PointCache::Realized {
        value: coord,
        bound,
    } = *m.vertex_cache(vh)
    else {
        return None;
    };
    let (residual, tol) = m.surface_cache(sh).distance_and_allowance(coord, &bound)?;
    (residual > tol).then_some((residual, tol))
}

/// **A vertex's cache proven off a curve's cache** — [`off_surface`]'s twin for an edge's curve
/// ([`nacre_topo::EdgeCache::distance_and_allowance`]).
fn off_curve(m: &Model, vh: Handle<Vertex>, eh: Handle<Edge>) -> Option<(f64, f64)> {
    let PointCache::Realized {
        value: coord,
        bound,
    } = *m.vertex_cache(vh)
    else {
        return None;
    };
    let (residual, tol) = m.edge_cache(eh).distance_and_allowance(coord, &bound)?;
    (residual > tol).then_some((residual, tol))
}

#[cfg(test)]
#[path = "tests/lib.rs"]
mod tests;
