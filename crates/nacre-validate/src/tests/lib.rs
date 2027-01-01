use super::*;
use nacre_geom::Plane;
use nacre_math::Vector3;
use nacre_store::Store;
use nacre_topo::PointCache;
use nacre_topo::{HalfEdge, Orientation, Shell, Solid};
use proptest::prelude::*;

fn cuboid(min: [f64; 3], max: [f64; 3]) -> Model {
    let mut m = Model::new();
    nacre_ops::fixtures::cuboid(&mut m, min, max);
    m
}

fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Model {
    let mut m = Model::new();
    nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array(base),
        Vector3::from_array(axis),
        r,
        h,
    );
    m
}

/// A `Handle<Shell>` for `index` (minted from a throwaway store; reference
/// integrity reads only `.index()`, so the debug store-id guard is untouched).
fn shell_handle_at(index: u32) -> Handle<Shell> {
    let mut s: Store<Shell> = Store::new();
    let mut h = s.push(Shell { faces: vec![] });
    for _ in 0..index {
        h = s.push(Shell { faces: vec![] });
    }
    h
}

/// A `Handle<Surface>` for `index` (same throwaway-store trick). The store holds the
/// **truth**, as the model's does — only `.index()` is read, so any statement will do.
fn surface_handle_at(index: u32) -> Handle<Surface> {
    let plane = || Surface::Plane {
        points: nacre_topo::PlanePoints::Known(
            [[0, 0, 0], [1, 0, 0], [0, 1, 0]].map(|p| p.map(nacre_exact::Rat::from_int)),
        ),
        motion: None,
        sense: nacre_topo::Orientation::Forward,
    };
    let mut s: Store<Surface> = Store::new();
    let mut h = s.push(plane());
    for _ in 0..index {
        h = s.push(plane());
    }
    h
}

#[test]
fn cube_is_clean() {
    assert!(validate(&cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])).is_empty());
}

#[test]
fn asymmetric_cuboid_is_clean() {
    assert!(validate(&cuboid([-2.0, 1.0, 0.0], [3.0, 4.0, 10.0])).is_empty());
}

#[test]
fn cylinder_is_clean() {
    // The whole cylinder (V2/E2/F3, a lateral bounded by its two rims as outer and inner loop,
    // single-half-edge cap loops, and start==end circle edges) validates clean unmodified.
    let v = validate(&cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0));
    assert!(v.is_empty(), "{v:?}");
}

#[test]
fn slanted_offset_cylinder_is_clean() {
    let v = validate(&cylinder([3.0, -1.0, 2.0], [1.0, 2.0, 3.0], 0.7, 4.0));
    assert!(v.is_empty(), "{v:?}");
}

#[test]
fn dangling_reference_solid_shell() {
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    // shells.len() == 1; add a solid (index 1) pointing at shell index 5.
    m.push_solid_unlisted(Solid {
        outer: shell_handle_at(5),
        cavities: vec![],
    });
    assert_eq!(
        validate(&m),
        vec![Violation::DanglingReference {
            kind: RefKind::SolidShell,
            owner_index: 1,
            target_index: 5,
            target_len: 1,
        }]
    );
}

#[test]
fn dangling_reference_vertex_definition() {
    // A discovered vertex whose definition points past the surface store.
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]); // 6 surfaces, 8 vertices
    let vh = m.push_vertex(
        Vertex::ThreePlane([
            surface_handle_at(0),
            surface_handle_at(1),
            surface_handle_at(9), // out of bounds — only 6 surfaces
        ]),
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    assert_eq!(
        validate(&m),
        vec![Violation::DanglingReference {
            kind: RefKind::VertexSurface,
            owner_index: vh.index(),
            target_index: 9,
            target_len: 6,
        }]
    );
}

/// **A surface that reached the arena past the table is two handles of one surface.** The seeded
/// world plane stated again through the door that skips interning (test-only) — the one road a
/// duplicate has — is reported against the seed. That door stores no name, so the twin is also a
/// plane whose points derive a name it does not hold — the missing-name shape of
/// [`Violation::SurfaceNameMismatch`]; and a duplicate check that read the stored names instead of
/// re-deriving the key from the points would not see the twin at all.
#[test]
fn a_plane_pushed_past_the_table_is_a_duplicate_surface() {
    let mut m = Model::new();
    let seed = m
        .surface_handle_at(0)
        .expect("a model starts with its seeded planes");
    let Surface::Plane {
        points: nacre_topo::PlanePoints::Known(points),
        sense,
        ..
    } = m.surface(seed).clone()
    else {
        panic!("the first seed is a plane stated by its points");
    };
    let Some(&cache) = m.surface_cache(seed).plane() else {
        panic!("a plane's cache is a plane");
    };
    let twin = m.push_plane_unregistered(cache, points, sense);
    assert_eq!(
        validate(&m),
        vec![
            Violation::SurfaceNameMismatch {
                surface: twin,
                stored: None,
                derived: m.surface_name(seed).cloned().map(Box::new),
            },
            Violation::DuplicateSurface { kept: seed, twin },
        ]
    );
}

/// **A plane holding another plane's name is reported.** The plane is a seed no vertex cites (the
/// box stands clear of the world planes), so the name check is the only one that sees it — a wrong
/// name on a plane a corner cites also moves what that corner's definition says (`VertexNoPoint`).
#[test]
fn a_plane_holding_another_planes_name_is_reported() {
    let mut m = cuboid([5.0, 5.0, 5.0], [6.0, 7.0, 8.0]);
    assert!(validate(&m).is_empty(), "the control is clean");
    let (xy, yz) = (
        m.surface_handle_at(0).expect("the XY seed"),
        m.surface_handle_at(1).expect("the YZ seed"),
    );
    let (own, other) = (m.surface_name(xy).cloned(), m.surface_name(yz).cloned());
    assert!(own.is_some() && own != other, "two different named planes");
    m.plant_surface_name(xy, other.clone());
    assert_eq!(
        validate(&m),
        vec![Violation::SurfaceNameMismatch {
            surface: xy,
            stored: other.map(Box::new),
            derived: own.map(Box::new),
        }]
    );
}

/// **A name where the truth derives none is reported.** Three collinear points name no plane, so
/// the key the truth derives is not a name (a cylinder's is not either, but a cylinder's cache has
/// no name to hold); a name planted on such a plane is the extra-name shape. The plane bounds no
/// face, so the name check is the only one that sees it.
#[test]
fn a_name_where_none_derives_is_reported() {
    let mut m = Model::new();
    let seed = m.surface_handle_at(0).expect("a seed");
    let Some(&figure) = m.surface_cache(seed).plane() else {
        panic!("a seed's cache is a plane");
    };
    let collinear = [[0, 0, 0], [1, 0, 0], [2, 0, 0]].map(|p| p.map(nacre_exact::Rat::from_int));
    let h = m.push_plane_unregistered(figure, collinear, Orientation::Forward);
    assert!(validate(&m).is_empty(), "the control is clean");
    let name = m.surface_name(seed).cloned();
    m.plant_surface_name(h, name.clone());
    assert_eq!(
        validate(&m),
        vec![Violation::SurfaceNameMismatch {
            surface: h,
            stored: name.map(Box::new),
            derived: None,
        }]
    );
}

#[test]
fn vertex_def_is_copy() {
    let d = Vertex::ThreePlane([surface_handle_at(0); 3]);
    let copy = d; // move-or-copy
    let _again = d; // still usable ⇒ Copy, not moved
    assert_eq!(d, copy);
}

#[test]
fn stray_vertex_ignored() {
    // A vertex referenced by nothing is a dead arena item, not a defect: it
    // is unreachable from the live cube, so validate ignores it.
    // (A whole-store count would raise EulerParity{v:9}.)
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    m.push_vertex(
        Vertex::ThreePlane([
            m.seeded_plane(nacre_exact::Axis::Z),
            m.seeded_plane(nacre_exact::Axis::X),
            m.seeded_plane(nacre_exact::Axis::Y),
        ]),
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    assert!(validate(&m).is_empty());
}

#[test]
fn supersede_solid_reuses_cells() {
    // What an editing op does: build a new solid that *reuses*
    // the old solid's cells, then drop the old solid from `live_solids`. The
    // old cells linger in the arena but, unreferenced by any live solid, fall
    // out of the reachable closure — so each shared edge is counted twice
    // (once per live face), not four times, and validate stays clean.
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let old = m.live_solids()[0];
    let old_shell = m.solid(old).outer;
    let faces = m.shell(old_shell).faces.clone();
    let new_shell = m.push_shell(Shell { faces });
    let new_solid = m.push_solid(Solid {
        outer: new_shell,
        cavities: vec![],
    });
    m.supersede_live(&[old]); // supersede: only the new one is live
    assert_eq!(m.live_solids().to_vec(), vec![new_solid]);
    let v = validate(&m);
    assert!(v.is_empty(), "{v:?}");
}

#[test]
fn orphaned_face_is_ignored() {
    // A face pushed into the store but not part of any live solid is
    // unreachable, so it adds nothing to Euler and does not pollute manifold
    // use-counts. It duplicates a cube face (reusing that face's surface and
    // edges), so reference integrity stays clean; were it counted, those
    // edges would be over-used (non-manifold) and F would rise by one.
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let dup = {
        let f0 = m.face(m.face_handle_at(0).expect("a face"));
        Face {
            surface: f0.surface,
            outer: f0.outer.clone(),
            inner: vec![],
            orientation: f0.orientation,
        }
    };
    m.push_face(dup);
    let v = validate(&m);
    assert!(v.is_empty(), "{v:?}");
}

// --- hand-built tetrahedron (smallest closed 2-manifold), verified winding ---

const TETRA_BASE: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];
const TETRA_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
/// (plane-defining vertex triple, half-edges as (edge index, forward)).
type TetraFace = ([usize; 3], [(usize, bool); 3]);
const TETRA_FACES: [TetraFace; 4] = [
    ([0, 2, 1], [(1, true), (3, false), (0, false)]),
    ([0, 1, 3], [(0, true), (4, true), (2, false)]),
    ([0, 3, 2], [(2, true), (5, false), (1, false)]),
    ([1, 2, 3], [(3, true), (5, true), (4, false)]),
];

#[derive(Default)]
struct TetraOpts {
    /// (vertex index, coordinate delta) — moves a vertex off its (un-moved) surfaces.
    ///
    /// No third element (a per-vertex tolerance): nothing stores one — a vertex is held to what its
    /// realized cache and its surfaces' prove — so a per-vertex knob would drive nothing.
    nudge: Option<(usize, [f64; 3])>,
    /// The tetra's edge length (`1` when `None`).
    scale: Option<f64>,
    drop_face: Option<usize>,
    flip_he: Option<(usize, usize)>, // (face, half-edge position)
    swap_he: Option<(usize, usize, usize)>, // (face, position a, position b)
    /// A vertex whose definition swaps its third incident plane for one through the same corner
    /// that no face lies on — normal `(1, 1, 1)`; with the two kept planes it still names the
    /// corner, so only the adjacency of the definition is wrong.
    foreign_plane: Option<usize>,
}

/// Push a standard tetra translated by `t` (with `opts` defects) into `m`;
/// return its face handles. Curves/planes go through the *un-nudged* corners.
/// A vertex cache that claims to be its definition's correct rounding — half an ulp on each axis.
/// The surface checks hold only realized caches, so a fixture whose coordinate is to be held to its
/// surfaces states one; a nudged coordinate under this claim is the lie the checks catch.
fn realized(coord: Point3) -> PointCache {
    PointCache::Realized {
        value: coord,
        bound: coord.as_array().map(nacre_exact::half_ulp),
    }
}

fn push_tetra(m: &mut Model, t: [f64; 3], opts: &TetraOpts) -> Vec<Handle<Face>> {
    let s = opts.scale.unwrap_or(1.0);
    let corner = |i: usize| {
        Point3::from_array([
            TETRA_BASE[i][0] * s + t[0],
            TETRA_BASE[i][1] * s + t[1],
            TETRA_BASE[i][2] * s + t[2],
        ])
    };
    // Surfaces first (they need only corners), so a discovered vertex's
    // definition can reference their handles. Built for all four faces even
    // if one is dropped — an orphan surface is outside the reachable set, so
    // it does not perturb Euler counts or reference checks.
    let sh: Vec<Handle<Surface>> = TETRA_FACES
        .iter()
        .map(|(tri, _)| {
            let lift = |p: Point3| {
                p.as_array()
                    .map(|x| nacre_exact::Rat::from_decimal(x).expect("tetra corners"))
            };
            let (h, _) = m.push_plane(
                Plane::through_points(corner(tri[0]), corner(tri[1]), corner(tri[2])).unwrap(),
                [
                    lift(corner(tri[0])),
                    lift(corner(tri[1])),
                    lift(corner(tri[2])),
                ],
                None,
                nacre_topo::Orientation::Forward,
            );
            h
        })
        .collect();
    let vh: Vec<Handle<Vertex>> = (0..4)
        .map(|i| {
            let mut p = corner(i).as_array();
            if let Some((vi, d)) = opts.nudge
                && vi == i
            {
                p = [p[0] + d[0], p[1] + d[1], p[2] + d[2]];
            }
            // Every vertex names the three tetra faces incident to it (the
            // definition is the vertex).
            let mut incident: Vec<Handle<Surface>> = TETRA_FACES
                .iter()
                .enumerate()
                .filter(|(_, (tri, _))| tri.contains(&i))
                .map(|(fi, _)| sh[fi])
                .collect();
            if opts.foreign_plane == Some(i) {
                let c = corner(i).as_array();
                let pts = [
                    c,
                    [c[0] + 1.0, c[1] - 1.0, c[2]],
                    [c[0], c[1] + 1.0, c[2] - 1.0],
                ]
                .map(|p| p.map(|x| nacre_exact::Rat::from_decimal(x).expect("tetra corners")));
                let (foreign, _) = m.push_plane(
                    Plane::from_point_normal(corner(i), Vector3::from_array([1.0, 1.0, 1.0]))
                        .unwrap(),
                    pts,
                    None,
                    nacre_topo::Orientation::Forward,
                );
                incident[2] = foreign;
            }
            let coord = Point3::from_array(p);
            m.push_vertex(
                Vertex::ThreePlane(incident.try_into().expect("a tetra vertex is on 3 faces")),
                realized(coord),
            )
        })
        .collect();
    let eh: Vec<Handle<Edge>> = (0..6)
        .map(|i| {
            let (a, b) = TETRA_EDGES[i];
            // The two faces whose loops use edge `i` — its carriers, read off the same
            // table the loops are built from. `push_edge` derives the line through the
            // (possibly nudged) start vertex, along the direction the two carriers' names
            // meet in — so a nudged far vertex sits off it (`vertex_off_surface_when_nudged`).
            let carriers: Vec<Handle<Surface>> = TETRA_FACES
                .iter()
                .enumerate()
                .filter(|(_, (_, hes))| hes.iter().any(|&(e, _)| e == i))
                .map(|(fi, _)| sh[fi])
                .collect();
            let [ca, cb] = carriers[..] else {
                panic!("a tetra edge is on exactly 2 faces")
            };
            m.push_edge(
                [ca, cb],
                [vh[a], vh[b]],
                nacre_topo::EdgePiece::Only,
                |_| nacre_topo::EdgeGiven::NONE,
            )
            .expect("distinct tetra corners")
        })
        .collect();
    let mut faces = Vec::new();
    for (fi, (_tri, hes)) in TETRA_FACES.iter().enumerate() {
        if opts.drop_face == Some(fi) {
            continue;
        }
        let surface = sh[fi];
        let mut half_edges: Vec<HalfEdge> = hes
            .iter()
            .map(|&(e, forward)| HalfEdge {
                edge: eh[e],
                forward,
            })
            .collect();
        if let Some((face_i, pos)) = opts.flip_he
            && face_i == fi
        {
            half_edges[pos].forward = !half_edges[pos].forward;
        }
        if let Some((face_i, a, b)) = opts.swap_he
            && face_i == fi
        {
            half_edges.swap(a, b);
        }
        faces.push(m.push_face_unchecked(Face {
            surface,
            outer: Loop { half_edges },
            inner: vec![],
            orientation: Orientation::Forward,
        }));
    }
    faces
}

fn tetra_with(opts: TetraOpts) -> Model {
    let mut m = Model::new();
    let faces = push_tetra(&mut m, [0.0; 3], &opts);
    let sh = m.push_shell_unchecked(Shell { faces });
    m.push_solid(Solid {
        outer: sh,
        cavities: vec![],
    });
    m
}

fn tetra() -> Model {
    tetra_with(TetraOpts::default())
}

/// **A vertex is named by the faces that meet it** — the tetra's origin corner defined by two of
/// its faces' planes and a third plane through the corner that no face lies on: exactly one
/// [`Violation::VertexNamesAbsentSurface`], naming that plane.
#[test]
fn a_vertex_named_by_a_plane_no_face_at_it_lies_on_is_reported() {
    let m = tetra_with(TetraOpts {
        foreign_plane: Some(0),
        ..Default::default()
    });
    let vs = validate(&m);
    let [Violation::VertexNamesAbsentSurface { vertex, surface }] = vs[..] else {
        panic!("one absent surface: {vs:?}")
    };
    assert_eq!(
        m.vertex_point(vertex),
        Point3::origin(),
        "the origin corner"
    );
    let used: Vec<Handle<Surface>> = (0..)
        .map_while(|i| m.face_handle_at(i))
        .map(|f| m.face(f).surface)
        .collect();
    assert!(!used.contains(&surface), "a plane no face lies on");
}

#[test]
fn tetra_is_clean() {
    assert!(validate(&tetra()).is_empty());
}

#[test]
fn open_loop_from_swapped_half_edges() {
    let vs = validate(&tetra_with(TetraOpts {
        swap_he: Some((0, 0, 2)),
        ..Default::default()
    }));
    assert!(!vs.is_empty());
    assert!(vs.iter().all(|v| matches!(
        v,
        Violation::OpenLoop {
            loop_kind: LoopKind::Outer,
            ..
        }
    )));
}

#[test]
fn non_manifold_edge_from_dropped_face() {
    let vs = validate(&tetra_with(TetraOpts {
        drop_face: Some(0),
        ..Default::default()
    }));
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::NonManifoldEdge { use_count: 1, .. }))
    );
}

#[test]
fn non_opposed_edge_from_flipped_half_edge() {
    let vs = validate(&tetra_with(TetraOpts {
        flip_he: Some((0, 0)),
        ..Default::default()
    }));
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::NonOpposedEdge { .. }))
    );
}

#[test]
fn negative_genus_two_tetra_one_shell() {
    let mut m = Model::new();
    let mut faces = push_tetra(&mut m, [0.0; 3], &TetraOpts::default());
    faces.extend(push_tetra(&mut m, [5.0, 0.0, 0.0], &TetraOpts::default()));
    let sh = m.push_shell(Shell { faces });
    m.push_solid(Solid {
        outer: sh,
        cavities: vec![],
    });
    assert_eq!(
        validate(&m),
        vec![Violation::NegativeGenus {
            v: 8,
            e: 12,
            f: 8,
            s: 1,
            inner_loops: 0,
            genus: -1,
        }]
    );
}

/// Positive control for the **all-vertex** definition check: a vertex with *no* measured
/// tolerance — the constructed population — is caught when its
/// coordinate drifts off the surfaces its definition names. Without this, "the check
/// fired zero times across the suite" could equally mean "the check sees nothing there".
#[test]
fn a_built_vertex_off_its_definition_is_caught() {
    let m = tetra_with(TetraOpts {
        // Claimed as a correct rounding, nudged far past what that claim allows.
        nudge: Some((0, [0.0, 0.0, 1e-6])),
        ..Default::default()
    });
    let vs = validate(&m);
    assert!(
        vs.iter().any(|v| matches!(
            v,
            Violation::VertexOffDefinition { residual, tol, .. } if residual > tol && *tol < 1e-12
        )),
        "a built vertex off its own definition must be caught: {vs:?}"
    );
}

#[test]
fn vertex_off_surface_when_nudged() {
    // Vertex 0 moved by 2·10⁻⁹; the planes stay on the un-moved corners, so
    // the vertex is off them. It is off its lines too: a line edge runs through its start
    // vertex along the direction its two named planes meet in, not through both endpoints,
    // so a vertex that left its planes leaves the line of every edge it does not start.
    let vs = validate(&tetra_with(TetraOpts {
        nudge: Some((0, [0.0, 0.0, 2e-9])),
        ..Default::default()
    }));
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::VertexOffSurface { .. }))
    );
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::VertexOffCurve { .. })),
        "a vertex off its planes is off the lines they meet in"
    );
}

/// Negative control: an edge whose stated carriers disagree with the two faces
/// actually using it is flagged — and so is a self-adjacent pair (no edge separates a surface
/// from itself). Hand-built open surface: other violations fire too; the
/// assertion is only that the carrier one is among them.
#[test]
fn edge_carrier_mismatch_is_flagged() {
    let mut m = nacre_topo::Model::new();
    let r = nacre_exact::Rat::from_int;
    let plane = |m: &mut nacre_topo::Model,
                 n: [f64; 3],
                 pts: [[i128; 3]; 3],
                 sense: nacre_topo::Orientation| {
        m.push_plane(
            Plane::from_point_normal(Point3::origin(), Vector3::from_array(n)).unwrap(),
            pts.map(|p| p.map(r)),
            None,
            sense,
        )
        .0
    };
    let sa = plane(
        &mut m,
        [0.0, 0.0, 1.0],
        [[0, 0, 0], [1, 0, 0], [0, 1, 0]],
        nacre_topo::Orientation::Forward,
    );
    let sb = plane(
        &mut m,
        [0.0, 1.0, 1.0],
        [[0, 0, 0], [1, 0, 0], [0, 1, -1]],
        nacre_topo::Orientation::Forward,
    );
    let sc = plane(
        &mut m,
        [1.0, 0.0, 1.0],
        [[0, 0, 0], [0, 1, 0], [1, 0, -1]],
        nacre_topo::Orientation::Reversed,
    );
    let v = |m: &mut nacre_topo::Model, p: [f64; 3]| {
        m.push_vertex(
            Vertex::ThreePlane([sa, sb, sc]),
            PointCache::Unrealized {
                value: Point3::from_array(p),
            },
        )
    };
    let v0 = v(&mut m, [0.0, 0.0, 0.0]);
    let v1 = v(&mut m, [1.0, 0.0, 0.0]);
    let v2 = v(&mut m, [0.0, 1.0, 0.0]);
    let v3 = v(&mut m, [0.0, -1.0, 0.0]);
    // The shared edge states carriers [sa, sc] — but the faces using it are on sa and sb.
    let e_shared = m
        .push_edge([sa, sc], [v0, v1], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ea1 = m
        .push_edge([sa, sb], [v1, v2], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ea2 = m
        .push_edge([sa, sb], [v2, v0], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let eb1 = m
        .push_edge([sa, sb], [v1, v3], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let eb2 = m
        .push_edge([sa, sb], [v3, v0], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let he = |edge, forward| HalfEdge { edge, forward };
    let face = |m: &mut nacre_topo::Model, surface, hes: Vec<HalfEdge>| {
        m.push_face(Face {
            surface,
            outer: Loop { half_edges: hes },
            inner: vec![],
            orientation: Orientation::Forward,
        })
    };
    let fa = face(
        &mut m,
        sa,
        vec![he(e_shared, true), he(ea1, true), he(ea2, true)],
    );
    let fb = face(
        &mut m,
        sb,
        vec![he(e_shared, false), he(eb2, false), he(eb1, false)],
    );
    // A self-pair: two faces on `sa` share an edge stated `[sa, sa]`. Membership agrees — `sa`
    // is among the stated — so only the self-pair rule flags it.
    let v4 = v(&mut m, [2.0, 0.0, 0.0]);
    let v5 = v(&mut m, [2.0, 1.0, 0.0]);
    let v6 = v(&mut m, [2.0, -1.0, 0.0]);
    let e_self = m
        .push_edge([sa, sa], [v1, v4], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ec1 = m
        .push_edge([sa, sb], [v4, v5], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ec2 = m
        .push_edge([sa, sb], [v5, v1], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ed1 = m
        .push_edge([sa, sb], [v4, v6], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let ed2 = m
        .push_edge([sa, sb], [v6, v1], nacre_topo::EdgePiece::Only, |_| {
            nacre_topo::EdgeGiven::NONE
        })
        .unwrap();
    let fc = face(
        &mut m,
        sa,
        vec![he(e_self, true), he(ec1, true), he(ec2, true)],
    );
    let fd = face(
        &mut m,
        sa,
        vec![he(e_self, false), he(ed2, false), he(ed1, false)],
    );
    let shell = m.push_shell(Shell {
        faces: vec![fa, fb, fc, fd],
    });
    m.push_solid(Solid {
        outer: shell,
        cavities: vec![],
    });
    let vs = validate(&m);
    assert!(
        vs.iter()
            .any(|x| matches!(x, Violation::EdgeCarrierMismatch { edge, .. } if *edge == e_shared)),
        "stated [sa, sc] vs observed [sa, sb] must be flagged: {vs:?}"
    );
    assert!(
        vs.iter()
            .any(|x| matches!(x, Violation::EdgeCarrierMismatch { edge, .. } if *edge == e_self)),
        "a stated [sa, sa] must be flagged: {vs:?}"
    );
    // The other shared-plane edges (1 use each) are non-manifold, not carrier mismatches.
    assert!(
        vs.iter()
            .any(|x| matches!(x, Violation::NonManifoldEdge { .. }))
    );
}

/// The same-surface arm (the cylinder panel population): two faces on **one**
/// surface sharing an edge cannot spell the carrier pair between them, so the rule there is
/// membership — the shared surface must be one of the stated two (the *other* stated
/// carrier is what the curve derivation crosses it with). Both directions: membership
/// passes, non-membership is still flagged.
#[test]
fn same_surface_users_check_membership_not_equality() {
    // The arena is append-only, so each direction builds its own model.
    let build = |stated_second_is_sc: bool| {
        let mut m = nacre_topo::Model::new();
        let r = nacre_exact::Rat::from_int;
        let plane = |m: &mut nacre_topo::Model,
                     n: [f64; 3],
                     pts: [[i128; 3]; 3],
                     sense: nacre_topo::Orientation| {
            m.push_plane(
                Plane::from_point_normal(Point3::origin(), Vector3::from_array(n)).unwrap(),
                pts.map(|p| p.map(r)),
                None,
                sense,
            )
            .0
        };
        let sa = plane(
            &mut m,
            [0.0, 0.0, 1.0],
            [[0, 0, 0], [1, 0, 0], [0, 1, 0]],
            nacre_topo::Orientation::Forward,
        );
        let sb = plane(
            &mut m,
            [0.0, 1.0, 1.0],
            [[0, 0, 0], [1, 0, 0], [0, 1, -1]],
            nacre_topo::Orientation::Forward,
        );
        let sc = plane(
            &mut m,
            [1.0, 0.0, 1.0],
            [[0, 0, 0], [0, 1, 0], [1, 0, -1]],
            nacre_topo::Orientation::Reversed,
        );
        let v = |m: &mut nacre_topo::Model, p: [f64; 3]| {
            m.push_vertex(
                Vertex::ThreePlane([sa, sb, sc]),
                PointCache::Unrealized {
                    value: Point3::from_array(p),
                },
            )
        };
        let v0 = v(&mut m, [0.0, 0.0, 0.0]);
        let v1 = v(&mut m, [1.0, 0.0, 0.0]);
        let v2 = v(&mut m, [0.0, 1.0, 0.0]);
        let v3 = v(&mut m, [0.0, -1.0, 0.0]);
        // Both users of the shared edge sit on `sa`; the stated pair either contains it
        // ([sa, sc] — legal) or does not ([sb, sc] — a mismatch).
        let stated = if stated_second_is_sc {
            [sa, sc]
        } else {
            [sb, sc]
        };
        let e_shared = m
            .push_edge(stated, [v0, v1], nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .unwrap();
        let ea1 = m
            .push_edge([sa, sb], [v1, v2], nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .unwrap();
        let ea2 = m
            .push_edge([sa, sb], [v2, v0], nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .unwrap();
        let eb1 = m
            .push_edge([sa, sb], [v1, v3], nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .unwrap();
        let eb2 = m
            .push_edge([sa, sb], [v3, v0], nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .unwrap();
        let he = |edge, forward| HalfEdge { edge, forward };
        let face = |m: &mut nacre_topo::Model, surface, hes: Vec<HalfEdge>| {
            m.push_face(Face {
                surface,
                outer: Loop { half_edges: hes },
                inner: vec![],
                orientation: Orientation::Forward,
            })
        };
        let fa = face(
            &mut m,
            sa,
            vec![he(e_shared, true), he(ea1, true), he(ea2, true)],
        );
        let fb = face(
            &mut m,
            sa,
            vec![he(e_shared, false), he(eb2, false), he(eb1, false)],
        );
        let shell = m.push_shell(Shell {
            faces: vec![fa, fb],
        });
        m.push_solid(Solid {
            outer: shell,
            cavities: vec![],
        });
        (m, e_shared)
    };
    let (m, e_shared) = build(true);
    let vs = validate(&m);
    assert!(
        !vs.iter()
            .any(|x| matches!(x, Violation::EdgeCarrierMismatch { edge, .. } if *edge == e_shared)),
        "same-surface users on a stated carrier are legal: {vs:?}"
    );
    let (m, e_shared) = build(false);
    let vs = validate(&m);
    assert!(
        vs.iter()
            .any(|x| matches!(x, Violation::EdgeCarrierMismatch { edge, .. } if *edge == e_shared)),
        "same-surface users off both stated carriers must be flagged: {vs:?}"
    );
}

/// Negative controls: a definition variant whose carrier kinds contradict it is
/// flagged — `ThreePlane` naming a cylinder, and `OnSeam` naming two planes.
#[test]
fn a_contradictory_vertex_def_is_flagged() {
    let mut m = nacre_topo::Model::new();
    nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        2.0,
        5.0,
    );
    let cyl = (0..m.face_count() as u32)
        .filter_map(|i| m.face_handle_at(i))
        .map(|h| (h, m.face(h)))
        .map(|(_, f)| f.surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("the lateral cylinder");
    let (z0, x0) = (
        m.seeded_plane(nacre_exact::Axis::Z),
        m.seeded_plane(nacre_exact::Axis::X),
    );
    let bad_three = m.push_vertex(
        Vertex::ThreePlane([z0, x0, cyl]),
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    let bad_seam = m.push_vertex(
        Vertex::OnSeam([z0, x0]),
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    let vs = validate(&m);
    for bad in [bad_three, bad_seam] {
        assert!(
            vs.iter().any(
                |v| matches!(v, Violation::VertexCarrierMismatch { vertex } if *vertex == bad)
            ),
            "a contradictory def must be flagged: {vs:?}"
        );
    }
}

/// **A three-plane definition that names no point is flagged** — three planes sharing a line
/// (`x = 0`, `y = 0`, `x + y = 0`) and two parallel planes with a third (`z = 0`, `z = 1`,
/// `x = 0`), each pushed with a figure at the origin, which lies on every plane of the first. The
/// box's own corners, which do name their points, are not.
#[test]
fn a_vertex_whose_planes_meet_in_no_point_is_flagged() {
    use nacre_exact::Rat;
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let r = Rat::from_int;
    let plane = |m: &mut Model, pts: [[Rat; 3]; 3], n: [f64; 3]| {
        m.push_plane(
            Plane::from_point_normal(Point3::origin(), Vector3::from_array(n)).unwrap(),
            pts,
            None,
            Orientation::Forward,
        )
        .0
    };
    let diagonal = plane(
        &mut m,
        [[r(0), r(0), r(0)], [r(1), r(-1), r(0)], [r(0), r(0), r(1)]],
        [-1.0, -1.0, 0.0],
    );
    let lid = plane(
        &mut m,
        [[r(0), r(0), r(1)], [r(1), r(0), r(1)], [r(0), r(1), r(1)]],
        [0.0, 0.0, 1.0],
    );
    let w = |a| m.seeded_plane(a);
    let (x0, y0, z0) = (
        w(nacre_exact::Axis::X),
        w(nacre_exact::Axis::Y),
        w(nacre_exact::Axis::Z),
    );
    let figure = PointCache::Unrealized {
        value: Point3::origin(),
    };
    let pencil = m.push_vertex(Vertex::ThreePlane([x0, y0, diagonal]), figure);
    let parallel = m.push_vertex(Vertex::ThreePlane([z0, lid, x0]), figure);
    let flagged: Vec<_> = validate(&m)
        .into_iter()
        .filter_map(|v| match v {
            Violation::VertexNoPoint { vertex } => Some(vertex),
            _ => None,
        })
        .collect();
    assert_eq!(
        flagged,
        vec![pencil, parallel],
        "exactly the two definitions that name no point"
    );
}

/// **The positive control for a cap** — the loop with no polygon in it.
///
/// A cylinder cap's boundary is one closed rim, so the Newell path above has
/// nothing to wind. Skipping it would let a cylinder ship with
/// **both caps facing the same way** (a cap plane that interns with an
/// existing, oppositely-stated plane), a solid no other check here can see —
/// edge opposition, Euler and the signed volume are all blind to it (the
/// broken cylinder's signed volume stays positive, just wrong).
///
/// The witness the rim does have is its circle, and its direction comes from
/// the *cylinder's* axis rather than from this plane — which is what makes it
/// evidence rather than an echo.
#[test]
fn a_cap_whose_flag_lies_is_caught_by_its_rim() {
    let mut m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    let solid = m.live_solids()[0];
    let shell = m.solid(solid).outer;
    let faces = m.shell(shell).faces.clone();
    // The bottom cap: a planar face whose outer loop is a single half-edge.
    let victim = *faces
        .iter()
        .find(|&&fh| {
            let f = m.face(fh);
            matches!(m.surface(f.surface), Surface::Plane { .. }) && f.outer.half_edges.len() == 1
        })
        .expect("a cylinder has two disk caps");
    let twin = {
        let f = m.face(victim).clone();
        m.push_face(Face {
            orientation: f.orientation.flipped(),
            ..f
        })
    };
    let sh = m.push_shell(Shell {
        faces: faces
            .iter()
            .map(|&h| if h == victim { twin } else { h })
            .collect(),
    });
    let replaced = m.push_solid(Solid {
        outer: sh,
        cavities: vec![],
    });
    m.restore_live(vec![replaced]);
    let vs = validate(&m);
    assert_eq!(vs.len(), 1, "only the flag lie should fire: {vs:?}");
    assert!(
        matches!(vs[0], Violation::FaceMisoriented { face, cos } if face == twin && cos < -0.5),
        "{vs:?}"
    );
}

/// The other half of the pair: the same cylinder, untouched, is clean — so the
/// check above is measuring the lie and not the shape.
#[test]
fn an_honest_cylinder_passes_the_rim_check() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    assert!(validate(&m).is_empty(), "{:?}", validate(&m));
}

/// The positive control for `FaceMisoriented`. The stores are sealed against
/// mutation, so the defect is *built*: a twin of one cuboid wall pushed with its
/// orientation flag flipped, seated in a hand-made shell that supersedes the
/// original solid. Every other cell is shared and the twin traverses the same
/// half-edges, so edge opposition, Euler and incidence all still hold — this
/// check is the only one that can see the lie.
#[test]
fn a_flipped_orientation_flag_is_caught() {
    let mut m = cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let solid = m.live_solids()[0];
    let shell = m.solid(solid).outer;
    let faces = m.shell(shell).faces.clone();
    let victim = faces[0];
    let twin = {
        let f = m.face(victim).clone();
        m.push_face(Face {
            orientation: f.orientation.flipped(),
            ..f
        })
    };
    let sh = m.push_shell(Shell {
        faces: faces
            .iter()
            .map(|&h| if h == victim { twin } else { h })
            .collect(),
    });
    let replaced = m.push_solid(Solid {
        outer: sh,
        cavities: vec![],
    });
    m.restore_live(vec![replaced]);
    let vs = validate(&m);
    assert_eq!(vs.len(), 1, "only the flag lie should fire: {vs:?}");
    assert!(
        matches!(vs[0], Violation::FaceMisoriented { face, cos } if face == twin && cos < -0.5),
        "{vs:?}"
    );
}

/// Positive control: the def–cache net (`CylinderTruthCacheMismatch`) actually
/// bites. The stores are sealed, so the defect is *built* the `FaceMisoriented` way: a twin
/// of the lateral face whose surface is the same cache pushed under a **lying def** (radius
/// 2 where the cache says 1). Every geometric check still passes — the loop's vertices sit
/// on the same cache — so a def that lies about the radius is visible to this net alone.
/// (The twin's edges still name the original lateral as carrier, so `EdgeCarrierMismatch`
/// fires too; the assertion is that the truth net is among the findings, per-field.)
#[test]
fn a_lying_cylinder_def_is_caught() {
    let mut m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    let solid = m.live_solids()[0];
    let shell = m.solid(solid).outer;
    let faces = m.shell(shell).faces.clone();
    let victim = *faces
        .iter()
        .find(|&&fh| matches!(m.surface(m.face(fh).surface), Surface::Cylinder { .. }))
        .expect("the lateral face");
    let cache = match m.surface_cache(m.face(victim).surface) {
        nacre_topo::SurfaceCache::Cylinder { cache: c } => *c.value(),
        _ => unreachable!(),
    };
    let r = |x: f64| nacre_exact::Rat::from_decimal(x).expect("decimal");
    let lying = nacre_topo::CylinderRat::new(
        [r(0.0), r(0.0), r(0.0)],
        [r(0.0), r(0.0), r(1.0)],
        [r(0.0), r(-1.0), r(0.0)],
        nacre_exact::BigRat::from(r(4.0)), // the lie: r² = 4, where the cache's radius is 1
    )
    .expect("well-formed statement");
    let liar = m.push_cylinder_unregistered(cache, lying, None);
    let twin = {
        let f = m.face(victim).clone();
        m.push_face(Face { surface: liar, ..f })
    };
    let sh = m.push_shell(Shell {
        faces: faces
            .iter()
            .map(|&h| if h == victim { twin } else { h })
            .collect(),
    });
    let replaced = m.push_solid(Solid {
        outer: sh,
        cavities: vec![],
    });
    m.restore_live(vec![replaced]);
    let vs = validate(&m);
    assert!(
        vs.iter().any(|v| matches!(
            v,
            Violation::CylinderTruthCacheMismatch { field: "radius", def_value, cache_value, .. }
                if *def_value == 2.0 && *cache_value == 1.0
        )),
        "the lying radius must be caught: {vs:?}"
    );
}

/// A well-formed `Pierce` vertex passes every check, and its coordinate is held
/// to **all three** carriers — the cylinder included, which is the carrier the variant
/// adds. The pierce points of {z = 0} ∧ {x = 0} against the r = 2 z-cylinder are
/// (0, ∓2, 0); the good one is clean, the one 1e−3 off the cylinder is flagged by
/// `VertexOffDefinition` through the cylinder carrier while both plane residuals stay 0
/// (the fixture is deliberately open — other violations may fire; the assertions are
/// per-proposition).
#[test]
fn a_pierce_vertex_is_held_to_its_cylinder() {
    let mut m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0);
    let lateral = (0..m.face_count() as u32)
        .filter_map(|i| m.face_handle_at(i))
        .map(|h| (h, m.face(h)))
        .map(|(_, f)| f.surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("lateral");
    let bottom = m.seeded_plane(nacre_exact::Axis::Z);
    let x0 = m.seeded_plane(nacre_exact::Axis::X);
    // The good statement, free-floating: reference integrity and the carrier-kind check
    // run over every vertex, and neither may fire.
    let _good = m.push_vertex(
        Vertex::Pierce {
            planes: [bottom, x0],
            cylinder: lateral,
            rank: 0,
        },
        realized(Point3::from_array([0.0, -2.0, 0.0])),
    );
    assert_eq!(validate(&m), vec![], "a sound pierce statement is clean");
    // The lying coordinate, wired into a reachable face so the off-definition check
    // sees it.
    let bad = m.push_vertex(
        Vertex::Pierce {
            planes: [bottom, x0],
            cylinder: lateral,
            rank: 1,
        },
        realized(Point3::from_array([0.0, 2.001, 0.0])),
    );
    let anchor = m.push_vertex(
        Vertex::Pierce {
            planes: [bottom, x0],
            cylinder: lateral,
            rank: 0,
        },
        realized(Point3::from_array([0.0, -2.0, 0.0])),
    );
    let edge = m
        .push_edge(
            [bottom, x0],
            [anchor, bad],
            nacre_topo::EdgePiece::Only,
            |_| nacre_topo::EdgeGiven::NONE,
        )
        .expect("a line");
    let face = m.push_face_unchecked(Face {
        surface: x0,
        outer: Loop {
            half_edges: vec![HalfEdge {
                edge,
                forward: true,
            }],
        },
        inner: vec![],
        orientation: Orientation::Forward,
    });
    let shell = m.push_shell_unchecked(Shell { faces: vec![face] });
    m.push_solid(Solid {
        outer: shell,
        cavities: vec![],
    });
    let vs = validate(&m);
    assert!(
        vs.iter().any(|v| matches!(
            v,
            Violation::VertexOffDefinition { vertex, surface_index, .. }
                if *vertex == bad && *surface_index == lateral.index()
        )),
        "the cylinder carrier must catch the lying coordinate: {vs:?}"
    );
    assert!(
        !vs.iter().any(|v| matches!(
            v,
            Violation::VertexOffDefinition { vertex, .. } if *vertex == anchor
        )),
        "the honest coordinate stays clean: {vs:?}"
    );
}

/// Negative controls: a `Pierce` whose carrier kinds contradict the structure is
/// flagged — a cylinder in a plane slot, and a plane in the cylinder slot.
#[test]
fn a_contradictory_pierce_def_is_flagged() {
    let mut m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0);
    let lateral = (0..m.face_count() as u32)
        .filter_map(|i| m.face_handle_at(i))
        .map(|h| (h, m.face(h)))
        .map(|(_, f)| f.surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("lateral");
    let bottom = m.seeded_plane(nacre_exact::Axis::Z);
    let x0 = m.seeded_plane(nacre_exact::Axis::X);
    let cyl_in_plane_slot = m.push_vertex(
        Vertex::Pierce {
            planes: [bottom, lateral],
            cylinder: x0,
            rank: 0,
        },
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    let plane_in_cyl_slot = m.push_vertex(
        Vertex::Pierce {
            planes: [bottom, x0],
            cylinder: m.seeded_plane(nacre_exact::Axis::Y),
            rank: 0,
        },
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    let vs = validate(&m);
    for bad in [cyl_in_plane_slot, plane_in_cyl_slot] {
        assert!(
            vs.iter().any(
                |v| matches!(v, Violation::VertexCarrierMismatch { vertex } if *vertex == bad)
            ),
            "a contradictory pierce def must be flagged: {vs:?}"
        );
    }
}

/// The population that refutes an ulp-based metric for the net, pinned. A
/// full-width random axis makes the cache's Gram–Schmidt smear ~1e−17 into the component
/// the def's shuffle keeps at exactly `0.0` — ulps are meaningless across zero, so the
/// bound is mixed absolute/relative ([`CYL_TRUTH_EPS`]). This exact axis is a proptest
/// minimal failing input under the ulp metric; it must stay clean.
#[test]
fn a_full_width_axis_survives_the_truth_net() {
    let m = cylinder(
        [0.0, 0.0, 0.0],
        [
            0.1181674690543037,
            -0.11258144547841069,
            -0.033712610662548576,
        ],
        0.5,
        0.1,
    );
    assert_eq!(validate(&m), vec![]);
}

/// The check `VertexOffCurve` has teeth where the curve does NOT derive from
/// the vertex — a rim circle comes from the carriers (cylinder axis × cap), so a seam
/// vertex off the rim is caught (a line's far vertex likewise, its direction being the
/// carriers' — `vertex_off_surface_when_nudged`). The stores are sealed against mutation, so the defect is
/// *built*: a disk face whose rim edge carries a seam vertex at the wrong radius. (The
/// fixture is deliberately not a closed solid — other violations fire too; the assertion
/// is only that this one is among them.)
#[test]
fn vertex_off_its_rim_circle() {
    let mut m = nacre_topo::Model::new();
    nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        2.0,
        5.0,
    );
    let lateral = (0..m.face_count() as u32)
        .filter_map(|i| m.face_handle_at(i))
        .map(|h| (h, m.face(h)))
        .map(|(_, f)| f.surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("the cylinder's lateral surface");
    let cap = (0..m.face_count() as u32)
        .filter_map(|i| m.face_handle_at(i))
        .map(|h| (h, m.face(h)))
        .map(|(_, f)| f.surface)
        .find(|&h| h != lateral && !matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("a cap plane");
    // A seam vertex at radius 2 + 1e-3 — off the derived radius-2 rim circle. Its
    // definition is `OnSeam` (the lateral cylinder and its cap), which is what a rim's
    // endpoint always is; the coordinate is the part that lies.
    // Claimed as a correct rounding: an unrealized coordinate states no bound to hold it to.
    let bad = m.push_vertex(
        Vertex::OnSeam([lateral, cap]),
        realized(Point3::from_array([2.001, 0.0, 0.0])),
    );
    let rim = m
        .push_edge(
            [lateral, cap],
            [bad, bad],
            nacre_topo::EdgePiece::Only,
            |_| nacre_topo::EdgeGiven::NONE,
        )
        .expect("a rim derives from its carriers, not its vertices");
    let face = m.push_face(Face {
        surface: cap,
        outer: Loop {
            half_edges: vec![HalfEdge {
                edge: rim,
                forward: true,
            }],
        },
        inner: vec![],
        orientation: Orientation::Forward,
    });
    let shell = m.push_shell(Shell { faces: vec![face] });
    m.push_solid(Solid {
        outer: shell,
        cavities: vec![],
    });
    let vs = validate(&m);
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::VertexOffCurve { vertex, .. } if *vertex == bad)),
        "a seam vertex off its rim circle must be caught: {vs:?}"
    );
}

/// **A seam vertex off its tilted rim is caught at every size, and on it is not** — a rod of radius
/// `s` about `z` (seam `+x`) and the plane `z = s + x/2` across it, for `s` from `5·10⁻⁸` to `10⁸`:
/// the rim is the ellipse `z(θ) = s + (s/2) cos θ`, its seam point `(s, 0, 3s/2)`. A seam vertex
/// claimed there as a correct rounding is clean; moved `REL·s` along `z` it is off the rim's plane
/// at every size. The rim's numbers are the truth's (its tilt `[s/2, 0]` from the statements), so
/// the allowance follows `s`, not a constant.
#[test]
fn a_vertex_off_its_tilted_rim_is_caught_at_every_size() {
    use nacre_exact::Rat;
    const REL: f64 = 1e-13;
    let rim_check = |s: f64, nudge: f64| -> Vec<Violation> {
        let mut m = nacre_topo::Model::new();
        nacre_ops::fixtures::cylinder_with_seam(
            &mut m,
            Point3::from_array([0.0, 0.0, 0.0]),
            Vector3::from_array([0.0, 0.0, 1.0]),
            Vector3::from_array([1.0, 0.0, 0.0]),
            s,
            4.0 * s,
        );
        let lateral = (0..m.face_count() as u32)
            .filter_map(|i| m.face_handle_at(i))
            .map(|h| m.face(h).surface)
            .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
            .expect("the rod's lateral surface");
        let d = |x: f64| Rat::from_decimal(x).expect("a decimal");
        let (plane, _) = m.push_plane(
            Plane::from_point_normal(
                Point3::from_array([0.0, 0.0, s]),
                Vector3::from_array([-0.5, 0.0, 1.0]),
            )
            .unwrap(),
            [
                [d(0.0), d(0.0), d(s)],
                [d(2.0 * s), d(0.0), d(2.0 * s)],
                [d(0.0), d(s), d(s)],
            ],
            None,
            Orientation::Forward,
        );
        let seam = m.push_vertex(
            Vertex::OnSeam([lateral, plane]),
            realized(Point3::from_array([s, 0.0, 1.5 * s + nudge])),
        );
        let rim = m
            .push_edge(
                [lateral, plane],
                [seam, seam],
                nacre_topo::EdgePiece::Only,
                |_| nacre_topo::EdgeGiven::NONE,
            )
            .expect("a tilted rim derives from its carriers");
        assert!(
            m.edge_cache(rim).ellipse().and_then(|e| e.tilt()) == Some([0.5 * s, 0.0]),
            "s = {s:e}: the rim's tilt is the truth's"
        );
        assert_eq!(
            m.edge_cache(rim).standing(),
            nacre_topo::CacheStanding::Realized,
            "s = {s:e}"
        );
        let face = m.push_face(Face {
            surface: plane,
            outer: Loop {
                half_edges: vec![HalfEdge {
                    edge: rim,
                    forward: true,
                }],
            },
            inner: vec![],
            orientation: Orientation::Forward,
        });
        let shell = m.push_shell(Shell { faces: vec![face] });
        m.push_solid(Solid {
            outer: shell,
            cavities: vec![],
        });
        validate(&m)
            .into_iter()
            .filter(|v| matches!(v, Violation::VertexOffCurve { vertex, .. } if *vertex == seam))
            .collect()
    };
    for s in [5e-8, 1.0, 1e8] {
        assert_eq!(rim_check(s, 0.0), vec![], "s = {s:e}: on its rim");
        assert!(
            !rim_check(s, REL * s).is_empty(),
            "s = {s:e}: moved {:e} off its rim",
            REL * s
        );
    }
}

#[test]
fn a_vertex_nudged_off_its_surfaces_flags() {
    let vs = validate(&tetra_with(TetraOpts {
        nudge: Some((0, [0.0, 0.0, 2e-6])),
        ..Default::default()
    }));
    assert!(vs.iter().any(|v| matches!(
        v,
        Violation::VertexOffSurface { .. } | Violation::VertexOffCurve { .. }
    )));
}

/// **A vertex off a model by the same fraction of its size is caught at every size** — a tetra
/// of edge `s` from `5·10⁻⁸` to `10⁸`, corner 1 (`(s, 0, 0)`, on the tilted face) nudged `REL·s`
/// off its planes, and so off the lines they meet in: what the caches allow scales with their
/// numbers, so the one fraction is past it at every size, where a constant `10⁻⁹` is blind below
/// and false above. Corner 1, not the
/// origin's corner 0: the origin's planes are the coordinate planes anchored at the origin, where
/// every term of the allowance scales with the nudge itself and none with `s`.
#[test]
fn a_vertex_off_its_surfaces_is_caught_at_every_size() {
    const REL: f64 = 1e-14;
    let surface_checks = |vs: Vec<Violation>| -> Vec<Violation> {
        vs.into_iter()
            .filter(|v| {
                matches!(
                    v,
                    Violation::VertexOffSurface { .. }
                        | Violation::VertexOffDefinition { .. }
                        | Violation::VertexOffCurve { .. }
                )
            })
            .collect()
    };
    for s in [5e-8, 1.0, 1e8] {
        let vs = surface_checks(validate(&tetra_with(TetraOpts {
            scale: Some(s),
            nudge: Some((1, [0.0, 0.0, REL * s])),
            ..Default::default()
        })));
        for (name, caught) in [
            (
                "definition",
                vs.iter()
                    .any(|v| matches!(v, Violation::VertexOffDefinition { .. })),
            ),
            (
                "face",
                vs.iter()
                    .any(|v| matches!(v, Violation::VertexOffSurface { .. })),
            ),
            (
                "edges",
                vs.iter()
                    .any(|v| matches!(v, Violation::VertexOffCurve { .. })),
            ),
        ] {
            assert!(caught, "s = {s:e}: off its {name}: {vs:?}");
        }
        let clean = surface_checks(validate(&tetra_with(TetraOpts {
            scale: Some(s),
            ..Default::default()
        })));
        assert_eq!(clean, vec![], "s = {s:e}: the same tetra, unnudged");
    }
}

/// **A correct model far from the origin is not flagged** — an oblique prism fused with a box,
/// both built at `1.23·10^k` for `k` from 5 to 8: the vertices sit a few ulps of those coordinates
/// off their planes and lines, past a constant `10⁻⁹` from `k = 7` on, and within what their caches
/// prove.
#[test]
fn a_correct_model_far_from_the_origin_is_not_flagged() {
    use nacre_math::Point2;
    use nacre_ops::{BoolKind, OpOutput, Operation, Profile2d, SketchFrame, apply, boolean};
    let round = |x: f64| -> f64 { format!("{x:.6}").parse().expect("a decimal") };
    for k in 5..=8 {
        let o = round(1.234567 * 10f64.powi(k));
        let mut m = Model::new();
        let profile = Profile2d::polygon(
            [[0.0, 0.0], [3.0, 0.4], [2.6, 2.9], [0.3, 1.7]]
                .iter()
                .map(|p| Point2::from_array([round(o + p[0]), round(o + p[1])]))
                .collect(),
        )
        .expect("a profile");
        let frame = SketchFrame::world(&m, nacre_exact::Axis::Z);
        let Ok(OpOutput::Extrude { solid: prism, .. }) = apply(
            &mut m,
            &Operation::Extrude {
                frame,
                profile,
                dist: 1.0,
            },
        ) else {
            panic!("the prism at {o}")
        };
        let block = nacre_ops::fixtures::cuboid(
            &mut m,
            [round(o + 1.0), round(o + 0.7), 0.5],
            [round(o + 4.0), round(o + 2.2), 2.0],
        );
        boolean(&mut m, BoolKind::Fuse, prism, block).expect("the fuse builds");
        let off: Vec<_> = validate(&m)
            .into_iter()
            .filter(|v| {
                matches!(
                    v,
                    Violation::VertexOffSurface { .. }
                        | Violation::VertexOffDefinition { .. }
                        | Violation::VertexOffCurve { .. }
                )
            })
            .collect();
        assert_eq!(off, vec![], "at {o}");
    }
}

#[test]
fn a_vertex_nudged_off_its_definition_flags() {
    // Nudged past the epsilon, the vertex is off its three definition planes (its incident
    // faces). Assert the *definition* check fires specifically — not merely "some violation",
    // which `VertexOffSurface` alone would satisfy.
    let vs = validate(&tetra_with(TetraOpts {
        nudge: Some((0, [0.0, 0.0, 2e-6])),
        ..Default::default()
    }));
    assert!(
        vs.iter()
            .any(|v| matches!(v, Violation::VertexOffDefinition { .. })),
        "{vs:?}"
    );
}

// --- shell orientation ---

/// A hollow `outer`-cube with a concentric `inner`-cube void. `reverse`
/// selects a correct inward cavity (`reversed_shell`) or a mis-oriented one
/// (the inner shell used as-is, normals still pointing outward). Supersedes
/// the two source cubes so only the hollow solid is live.
fn hollow_cube(outer: f64, inner: f64, reverse: bool) -> Model {
    let mut m = Model::new();
    let ext = |s: f64| Vector3::from_array([s, s, s]);
    let a =
        nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], (Point3::origin() + ext(outer)).as_array());
    let inner_min = Point3::origin() + ext(0.5 * (outer - inner));
    let b = nacre_ops::fixtures::cuboid(
        &mut m,
        inner_min.as_array(),
        (inner_min + ext(inner)).as_array(),
    );
    let b_outer = m.solid(b).outer;
    let void = if reverse {
        m.reversed_shell(b_outer)
    } else {
        b_outer
    };
    let a_outer = m.solid(a).outer;
    let hollow = m.push_solid(Solid {
        outer: a_outer,
        cavities: vec![void],
    });
    m.restore_live(vec![hollow]);
    m
}

#[test]
fn correctly_oriented_cavity_is_clean() {
    let v = validate(&hollow_cube(4.0, 2.0, true));
    assert!(v.is_empty(), "{v:?}");
}

#[test]
fn misoriented_cavity_is_flagged() {
    // The un-reversed inner shell as a cavity: manifold and Euler still pass
    // (V16/E24/F12/S2), so the *only* violation is the orientation one.
    let v = validate(&hollow_cube(4.0, 2.0, false));
    assert_eq!(v.len(), 1, "{v:?}");
    assert!(
        matches!(
            v[0],
            Violation::ShellMisoriented { role: ShellRole::Cavity, signed_volume, .. }
                if signed_volume > 0.0
        ),
        "{v:?}"
    );
}

#[test]
fn an_inverted_outer_shell_is_flagged() {
    // A cube whose outer shell points into its material — the shape a void takes
    // when it stands as a solid of its own. Manifold and Euler pass, every face's
    // winding agrees with its flag, so the only violation is the shell's sign.
    let mut m = Model::new();
    let c = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 2.0, 2.0]);
    let inverted = m.reversed_shell(m.solid(c).outer);
    let s = m.push_solid(Solid {
        outer: inverted,
        cavities: Vec::new(),
    });
    m.restore_live(vec![s]);
    let v = validate(&m);
    assert_eq!(v.len(), 1, "{v:?}");
    assert!(
        matches!(
            v[0],
            Violation::ShellMisoriented { role: ShellRole::Outer, signed_volume, .. }
                if signed_volume < 0.0
        ),
        "{v:?}"
    );
}

proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    #[test]
    fn prop_random_box_is_clean(
        min in prop::array::uniform3(-1e3f64..1e3),
        ext in prop::array::uniform3(1e-2f64..1e3),
    ) {
        // Floor and height, as drawn: two random corners differ by no decimal an f64 carries.
        let mut m = Model::new();
        nacre_ops::fixtures::cuboid_on(&mut m, [min[0], min[1]], [min[0] + ext[0], min[1] + ext[1]], min[2], ext[2]);
        prop_assert!(validate(&m).is_empty());
    }

    #[test]
    fn prop_random_cylinder_is_clean(
        base in prop::array::uniform3(-1e3f64..1e3),
        axis in prop::array::uniform3(-1.0f64..1.0),
        r in 0.5f64..10.0,
        h in 0.1f64..10.0,
    ) {
        let axis = Vector3::from_array(axis);
        prop_assume!(axis.norm() > 0.1); // skip near-zero axes
        let mut m = Model::new();
        nacre_ops::fixtures::cylinder(&mut m, Point3::from_array(base), axis, r, h);
        prop_assert!(validate(&m).is_empty());
    }
}

#[test]
fn a_boundary_split_between_two_shells_is_flagged() {
    // A cube whose faces are listed as two shells — one face alone and the other five: the solid
    // still uses every edge twice, but the lone face's four edges cross the two shells.
    let mut m = Model::new();
    let c = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 2.0, 2.0]);
    let faces = m.shell(m.solid(c).outer).faces.clone();
    let alone = m.push_shell(Shell {
        faces: vec![faces[0]],
    });
    let rest = m.push_shell(Shell {
        faces: faces[1..].to_vec(),
    });
    let s = m.push_solid(Solid {
        outer: rest,
        cavities: vec![alone],
    });
    m.restore_live(vec![s]);
    let v = validate(&m);
    let across: Vec<_> = v
        .iter()
        .filter(|x| matches!(x, Violation::EdgeAcrossShells { .. }))
        .collect();
    assert_eq!(across.len(), 4, "{v:?}");
}

/// The lateral of a fixture cylinder of radius `r` from `base` along `axis`, pushed into `m`.
fn lateral_in(m: &mut Model, base: [f64; 3], axis: [f64; 3], r: f64) -> Handle<Surface> {
    let c = nacre_ops::fixtures::cylinder(
        m,
        Point3::from_array(base),
        Vector3::from_array(axis),
        r,
        3.0,
    );
    m.face(c.lateral).surface
}

/// The violations `validate` reports about `vh`.
fn about(m: &Model, vh: Handle<Vertex>) -> Vec<Violation> {
    validate(m)
        .into_iter()
        .filter(|v| match *v {
            Violation::VertexNoPoint { vertex } | Violation::VertexCarrierMismatch { vertex } => {
                vertex == vh
            }
            _ => false,
        })
        .collect()
}

/// **A pair-curve vertex names a point on its curve, or `validate` says it names none.** Two
/// cylinders of radius 2 about `z` and `x` cross at two points: ranks 0 and 1 name them, rank 2
/// nothing. Radius 2 about `z` and 1 about `y = 3` only touch: the touching point is no vertex.
/// Parallel axes share rulings, no curve. A plane among the carriers is the wrong kind; a pair no
/// frame reads is not asked.
#[test]
fn a_pair_curve_vertex_names_a_point_on_its_curve() {
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let figure = PointCache::Unrealized {
        value: Point3::origin(),
    };
    let no_point = |vh| vec![Violation::VertexNoPoint { vertex: vh }];

    let mut m = Model::new();
    let crossing = [
        lateral_in(&mut m, [0.0; 3], z, 2.0),
        lateral_in(&mut m, [0.0; 3], x, 2.0),
    ];
    let touching = [
        lateral_in(&mut m, [0.0; 3], z, 2.0),
        lateral_in(&mut m, [0.0, 3.0, 0.0], x, 1.0),
    ];
    let parallel = [
        lateral_in(&mut m, [0.0; 3], z, 2.0),
        lateral_in(&mut m, [3.0, 0.0, 0.0], z, 2.0),
    ];
    let at = |m: &mut Model, cylinders, rank| {
        m.push_vertex(Vertex::PairCurve { cylinders, rank }, figure)
    };
    let named: Vec<_> = (0..2).map(|rank| at(&mut m, crossing, rank)).collect();
    let past = at(&mut m, crossing, 2);
    let touch = at(&mut m, touching, 0);
    let rulings = at(&mut m, parallel, 0);
    for vh in named {
        assert_eq!(about(&m, vh), vec![], "a point on the curve");
    }
    assert_eq!(about(&m, past), no_point(past), "past the last point");
    assert_eq!(about(&m, touch), no_point(touch), "a touching point");
    assert_eq!(about(&m, rulings), no_point(rulings), "parallel axes");

    let cap = {
        let c = nacre_ops::fixtures::cylinder(
            &mut m,
            Point3::origin(),
            Vector3::from_array(z),
            1.0,
            1.0,
        );
        m.face(c.base).surface
    };
    let planar = at(&mut m, [cap, crossing[1]], 0);
    assert_eq!(
        about(&m, planar),
        vec![Violation::VertexCarrierMismatch { vertex: planar }],
        "a plane is not a cylinder, and is not asked for a point"
    );

    // Turned 30° against the other; by an angle a number states, and by the same one past statement.
    let origin = [nacre_exact::Rat::from_int(0); 3];
    let turned = |m: &mut Model, stated| {
        let up = Vector3::from_array(z);
        let s = nacre_ops::fixtures::cylinder(m, Point3::origin(), up, 2.0, 3.0).solid;
        let axis = nacre_exact::Axis::Y;
        let moved = if stated {
            let angle = nacre_exact::Angle::from_deg(nacre_exact::Rat::from_int(30));
            let turn = nacre_exact::Isometry::rotation(nacre_exact::Rotation {
                axis,
                pivot: origin,
                angle: angle.expect("an angle"),
            });
            let turn = nacre_ops::Operation::Transform {
                solid: s,
                isometry: turn,
            };
            match nacre_ops::apply(m, &turn) {
                Ok(nacre_ops::OpOutput::Transform { solid }) => solid,
                other => panic!("a turn: {other:?}"),
            }
        } else {
            nacre_ops::fixtures::turned_past_statement(m, s, axis, 30, origin)
        };
        let faces = m.shell(m.solid(moved).outer).faces.iter();
        (faces.map(|&f| m.face(f).surface))
            .find(|&s| matches!(m.surface(s), Surface::Cylinder { .. }))
            .expect("the lateral")
    };
    let mut m = Model::new();
    let world = lateral_in(&mut m, [0.0; 3], x, 2.0);
    let stated = [turned(&mut m, true), world];
    let (named, past) = (at(&mut m, stated, 0), at(&mut m, stated, 9));
    assert_eq!(about(&m, named), vec![], "a point on a turned pair");
    assert_eq!(about(&m, past), no_point(past), "past its last point");
    let unread = [turned(&mut m, false), world];
    assert!(m.pair_curve_point(unread, 9).is_none(), "no frame");
    let unread = at(&mut m, unread, 9);
    assert_eq!(
        about(&m, unread),
        vec![],
        "a pair no frame reads is not asked"
    );
}

/// **A planted lie in a cylinder's cache reaches `validate` past a pair-curve vertex.** The pair's
/// frame reads the world statements without their debug check against the caches, so `validate`
/// walks a model with a lying cylinder and a pair-curve vertex on it, and still answers the
/// vertex.
#[test]
fn a_planted_cylinder_cache_reaches_validate_past_a_pair_curve_vertex() {
    use nacre_exact::{BigRat, Rat};
    let mut m = Model::new();
    let shift = m.push_motion(
        nacre_topo::Motion::Translate {
            offset: [Rat::from_int(0), Rat::from_int(0), Rat::from_int(1)],
        },
        None,
    );
    let cache = nacre_geom::Cylinder::from_axis(
        Point3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        1.0,
    )
    .expect("a cylinder");
    let lying = nacre_topo::CylinderRat::new(
        [Rat::from_int(0); 3],
        [Rat::from_int(0), Rat::from_int(0), Rat::from_int(1)],
        [Rat::from_int(1), Rat::from_int(0), Rat::from_int(0)],
        BigRat::square_of(Rat::from_int(2)), // the lie: radius 2, where the cache's is 1
    )
    .expect("a statement");
    let liar = m.push_cylinder_unregistered(cache, lying, Some(shift));
    let world = lateral_in(&mut m, [0.0; 3], [1.0, 0.0, 0.0], 2.0);
    let figure = PointCache::Unrealized {
        value: Point3::origin(),
    };
    let past = m.push_vertex(
        Vertex::PairCurve {
            cylinders: [liar, world],
            rank: 9,
        },
        figure,
    );
    assert_eq!(
        about(&m, past),
        vec![Violation::VertexNoPoint { vertex: past }],
        "read through the lying cylinder's statement"
    );
}
