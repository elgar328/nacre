//! Tests for the boolean assembly — what it builds from the engine's draft faces.

/// **The half-height boss's lateral is one face** — a band with one whole rim and one
/// chain rim (the boss's cap sits inside the plate, so the lateral ends on a chain of arcs and
/// rulings). The region emitter builds it whole, and this locks the model.
mod region_tests {
    use crate::BoolKind;
    use nacre_math::{Point3, Vector3};
    use nacre_topo::Model;

    #[test]
    fn the_half_height_boss_lateral_is_one_face() {
        let mut m = Model::new();
        let plate = crate::fixtures::cuboid(&mut m, [0.0; 3], [40.0, 40.0, 20.0]);
        let boss = crate::fixtures::cylinder_with_seam(
            &mut m,
            Point3::from_array([40.0, 20.0, -10.0]),
            Vector3::from_array([0.0, 0.0, 1.0]),
            Vector3::from_array([0.0, -1.0, 0.0]),
            5.0,
            20.0,
        )
        .solid;
        crate::boolean(&mut m, BoolKind::Fuse, plate, boss).expect("the half-height boss builds");
        let laterals: Vec<_> = m
            .reachable()
            .faces
            .iter()
            .copied()
            .filter(|&f| {
                matches!(
                    m.surface(m.face(f).surface),
                    nacre_topo::Surface::Cylinder { .. }
                )
            })
            .collect();
        assert_eq!(
            laterals.len(),
            1,
            "one lateral face for the half-height boss"
        );
        let face = m.face(laterals[0]);
        assert_eq!(face.inner.len(), 1, "two loops: one rim each");
        let (mut closed, mut arcs) = (0usize, 0usize);
        for he in std::iter::once(&face.outer)
            .chain(&face.inner)
            .flat_map(|l| &l.half_edges)
        {
            let e = m.edge(he.edge);
            assert_ne!(e.surfaces[0], e.surfaces[1], "no seam edge");
            let circular = matches!(&m.edge_curve(he.edge), nacre_geom::Curve::Ellipse(_));
            match (circular, e.vertices[0] == e.vertices[1]) {
                (true, true) => closed += 1,
                (true, false) => arcs += 1,
                _ => {}
            }
        }
        assert_eq!(closed, 1, "one whole rim");
        assert!(arcs >= 1, "a chain rim of arcs");
    }
}

/// **The result guard's carrier half** (`check_result_topology`, `EdgeCarrierMismatch`): a closed
/// cube, every count clean, but one edge stated on a pair its two faces do not lie on — Bottom ·
/// Front restated as Bottom · Right. No boolean in the suite produces this, so the guard is
/// planted: the untouched cube passes, the restated one is refused with the edge's end.
#[test]
fn an_edge_stated_on_a_pair_its_faces_do_not_keep_is_refused() {
    use crate::RejectReason;
    use nacre_topo::{HalfEdge, Model, Shell, Solid};
    let mut m = Model::new();
    let cube = crate::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    assert_eq!(
        super::check_result_topology(&m, &[cube]),
        None,
        "the cube itself"
    );
    let faces = m.shell(m.solid(cube).outer).faces.clone();
    // The extrude's face order: the floor, the top, then the walls from the rectangle's first
    // edge — `y = 0` first, `x = 0` last. The last wall's plane does not hold the floor–front edge.
    let (bottom, front, side) = (faces[0], faces[2], faces[5]);
    let edges_of = |m: &Model, f| -> Vec<_> {
        m.face(f)
            .outer
            .half_edges
            .iter()
            .map(|he| he.edge)
            .collect()
    };
    let shared = *edges_of(&m, bottom)
        .iter()
        .find(|e| edges_of(&m, front).contains(e))
        .expect("Bottom and Front share an edge");
    let wrong = m
        .push_edge(
            [m.face(bottom).surface, m.face(side).surface],
            m.edge(shared).vertices,
            nacre_topo::EdgePiece::Only,
            |_| nacre_topo::EdgeGiven::NONE,
        )
        .expect("a line of two planes");
    let restated = |m: &mut Model, f| {
        let mut face = m.face(f).clone();
        for he in &mut face.outer.half_edges {
            if he.edge == shared {
                *he = HalfEdge {
                    edge: wrong,
                    forward: he.forward,
                };
            }
        }
        m.push_face(face)
    };
    let (b2, f2) = (restated(&mut m, bottom), restated(&mut m, front));
    let shell = m.push_shell(Shell {
        faces: faces
            .iter()
            .map(|&f| match f {
                f if f == bottom => b2,
                f if f == front => f2,
                f => f,
            })
            .collect(),
    });
    let solid = m.push_solid(Solid {
        outer: shell,
        cavities: vec![],
    });
    let got = super::check_result_topology(&m, &[solid]);
    assert!(
        matches!(got, Some((RejectReason::EdgeCarrierMismatch, Some(_)))),
        "{got:?}"
    );
    // Both halves of the guard state a rule the assembly keeps, so both are defects: the carrier
    // half, and the plane-self half — the merge that should have folded the edge away.
    for reason in [
        RejectReason::EdgeCarrierMismatch,
        RejectReason::CoplanarMerge,
    ] {
        assert_eq!(
            reason.class(),
            crate::RejectClass::SuspectedDefect,
            "{reason:?}"
        );
    }
}

/// **The closing fence asks the faces at each vertex, not the solid's**
/// (`vertex_named_off_its_faces`, `VertexNamesAbsentSurface`): a closed cube whose origin corner is
/// restated as Bottom · Front · Right — three surfaces the cube keeps, Right on no face at that
/// corner. The solid-wide question (`transform::foreign_named_vertex`) passes it; the fence names
/// the corner. Handle-level, like the edge plant above: where the restated planes meet is not read.
#[test]
fn a_vertex_named_by_a_face_away_from_it_is_refused() {
    use nacre_math::Point3;
    use nacre_store::Handle;
    use nacre_topo::{Edge, HalfEdge, Model, PointCache, Shell, Solid, Vertex};
    use std::collections::HashMap;
    let mut m = Model::new();
    let cube = crate::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    assert_eq!(
        super::vertex_named_off_its_faces(&m, cube),
        None,
        "the cube itself"
    );
    let faces = m.shell(m.solid(cube).outer).faces.clone();
    // The extrude's face order: the floor, the top, then the walls from the rectangle's first
    // edge — `y = 0`, `x = 1`, `y = 1`, `x = 0`.
    let (bottom, front, right) = (faces[0], faces[2], faces[3]);
    let edges: Vec<Handle<Edge>> = faces
        .iter()
        .flat_map(|&f| m.face(f).outer.half_edges.iter().map(|he| he.edge))
        .collect();
    let origin = edges
        .iter()
        .flat_map(|&e| m.edge(e).vertices)
        .find(|&v| m.vertex_point(v) == Point3::origin())
        .expect("the origin corner");
    let restated = m.push_vertex(
        Vertex::ThreePlane([
            m.face(bottom).surface,
            m.face(front).surface,
            m.face(right).surface,
        ]),
        PointCache::Unrealized {
            value: Point3::origin(),
        },
    );
    let mut swapped: HashMap<Handle<Edge>, Handle<Edge>> = HashMap::new();
    for &e in &edges {
        let (surfaces, vertices) = (m.edge(e).surfaces, m.edge(e).vertices);
        if swapped.contains_key(&e) || !vertices.contains(&origin) {
            continue;
        }
        let ends = vertices.map(|v| if v == origin { restated } else { v });
        let new = m
            .push_edge(surfaces, ends, nacre_topo::EdgePiece::Only, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .expect("a line of two planes");
        swapped.insert(e, new);
    }
    assert_eq!(swapped.len(), 3, "a cube corner has three edges");
    let new_faces: Vec<_> = faces
        .iter()
        .map(|&f| {
            let mut face = m.face(f).clone();
            if !face
                .outer
                .half_edges
                .iter()
                .any(|he| swapped.contains_key(&he.edge))
            {
                return f;
            }
            for he in &mut face.outer.half_edges {
                if let Some(&edge) = swapped.get(&he.edge) {
                    *he = HalfEdge {
                        edge,
                        forward: he.forward,
                    };
                }
            }
            m.push_face(face)
        })
        .collect();
    let shell = m.push_shell(Shell { faces: new_faces });
    let solid = m.push_solid(Solid {
        outer: shell,
        cavities: vec![],
    });
    assert_eq!(
        crate::transform::foreign_named_vertex(&m, solid),
        None,
        "every surface the corner names is one the solid keeps"
    );
    assert_eq!(
        super::vertex_named_off_its_faces(&m, solid),
        Some(restated),
        "Right is on no face at the corner"
    );
    // A vertex named off its faces is a result the assembly built against its own rule.
    assert_eq!(
        crate::RejectReason::VertexNamesAbsentSurface.class(),
        crate::RejectClass::SuspectedDefect
    );
}

/// The two pierce nodes where plane classes 4 and 5 meet plane class 3 on cylinder class 0's
/// lateral — a rim `(0, 3)` cut at two points, and a face of either kind walking it as two arcs.
fn two_arc_rim() -> (
    crate::combinatorics::NodeId,
    crate::combinatorics::NodeId,
    impl Fn(crate::planes::ClassIx, crate::combinatorics::Wall) -> crate::draft::LocalFace,
) {
    use crate::combinatorics::NodeId;
    use crate::combinatorics::QuadRoot;
    use crate::draft::{Bound, LocalFace, Ring};
    let n1 = NodeId::pierce(3, 4, 0, QuadRoot::Lo);
    let n2 = NodeId::pierce(3, 5, 0, QuadRoot::Lo);
    let face = move |surf, wall| LocalFace {
        surf,
        outer: Bound::Ring(Ring::new(vec![n1, n2], vec![wall, wall])),
        inner: Vec::new(),
        flip: false,
    };
    (n1, n2, face)
}

/// **A ring that dissolves to its whole circle closes in its face's own spelling**
/// (`dissolve_straight_angles`'s `closed`). The rim `(cylinder 0, plane 3)` is one edge: the cap
/// bounds it as `Circle { cyl: 0 }`, the lateral as `Rim { plane: 3, ccw }` — the cap's spelling
/// on a lateral names no plane and the assembly cannot build it. Both faces together is the
/// per-solid pass's real call; each alone separates "the face kind decides" from "a cap is there
/// too". An arc wall of another cylinder on the lateral closes nothing: the ring stays as its
/// producer wrote it.
#[test]
fn a_dissolved_rim_closes_in_its_faces_spelling() {
    use crate::combinatorics::Wall;
    use crate::draft::{Bound, LocalFace};
    use crate::planes::ClassIx;
    let (n1, n2, face) = two_arc_rim();
    let arc = |cyl, ccw| Wall::Arc { cyl, ccw, plane: 3 };
    let lateral = face(ClassIx::Cyl(0), arc(0, true));
    let cap = face(ClassIx::Plane(3), arc(0, false));
    let run = |mut v: Vec<LocalFace>| -> Vec<LocalFace> {
        let which: Vec<usize> = (0..v.len()).collect();
        super::coplanar::dissolve_straight_angles(&mut v, &which, &Default::default());
        v
    };
    let both = run(vec![lateral.clone(), cap.clone()]);
    assert!(
        matches!(
            both[0].outer,
            Bound::Rim {
                plane: 3,
                ccw: true
            }
        ),
        "the lateral closes as its rim: {:?}",
        both[0].outer
    );
    assert!(
        matches!(both[1].outer, Bound::Circle { cyl: 0 }),
        "the cap closes as its circle: {:?}",
        both[1].outer
    );
    let alone = run(vec![lateral]);
    assert!(
        matches!(
            alone[0].outer,
            Bound::Rim {
                plane: 3,
                ccw: true
            }
        ),
        "{:?}",
        alone[0].outer
    );
    let alone = run(vec![cap]);
    assert!(
        matches!(alone[0].outer, Bound::Circle { cyl: 0 }),
        "{:?}",
        alone[0].outer
    );
    let foreign = run(vec![face(ClassIx::Cyl(0), arc(1, true))]);
    assert!(
        matches!(&foreign[0].outer, Bound::Ring(r) if r.nodes == vec![n1, n2]),
        "another cylinder's arcs keep their nodes: {:?}",
        foreign[0].outer
    );
}

/// **A rim is cut for the solid that holds its node, and only for it**
/// (`HeldRims::cut_per_group`). Two result solids meet the rim `(0, 3)`: solid 0's face on plane 3
/// still holds both nodes, solid 1's per-solid pass dissolved them and closed its cap to the
/// circle. The table the chart reads, blind to solids, calls the rim cut; the assembly asks per
/// solid, so solid 1's whole circle is not refused for solid 0's corners.
#[test]
fn a_rim_is_cut_only_for_the_solid_that_holds_its_node() {
    use crate::combinatorics::Wall;
    use crate::draft::{Bound, CutRim, LocalFace, held_rims};
    use crate::planes::ClassIx;
    let (n1, n2, face) = two_arc_rim();
    let holds = face(ClassIx::Plane(3), Wall::Plane(4));
    let whole = LocalFace {
        surf: ClassIx::Plane(3),
        outer: Bound::Circle { cyl: 0 },
        inner: Vec::new(),
        flip: false,
    };
    let faces = vec![holds, whole];
    let split = std::collections::HashMap::from([(
        (0, 3),
        CutRim {
            nodes: vec![n1, n2],
        },
    )]);
    let held = held_rims(&faces, &split);
    assert!(
        held.get(&(0, 3)).is_some(),
        "premise: blind to solids, the rim is cut"
    );
    let cut = held.cut_per_group(&faces, &[0, 1]);
    assert_eq!(
        cut,
        std::collections::HashSet::from([(0, 0, 3)]),
        "cut for solid 0 only"
    );
}

/// A rim `(0, 3)` cut at three points — planes 4, 5 and 6 meeting plane 3 on cylinder 0 — walked
/// as three arcs of one wall by a face of either kind, and a wall on plane 7 with a corner at the
/// third: the face that keeps that one node where the other two run straight.
fn three_arc_rim() -> (
    [crate::combinatorics::NodeId; 3],
    impl Fn(crate::planes::ClassIx, crate::combinatorics::Wall) -> crate::draft::LocalFace,
    crate::draft::LocalFace,
) {
    use crate::combinatorics::QuadRoot;
    use crate::combinatorics::{Canon3, NodeId, Wall};
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::ClassIx;
    let [n1, n2, n3] = [4, 5, 6].map(|w| NodeId::pierce(3, w, 0, QuadRoot::Lo));
    let face = move |surf, wall| LocalFace {
        surf,
        outer: Bound::Ring(Ring::new(vec![n1, n2, n3], vec![wall, wall, wall])),
        inner: Vec::new(),
        flip: false,
    };
    let a = NodeId::three_planes(Canon3::three([7, 8, 9]));
    let b = NodeId::three_planes(Canon3::three([7, 9, 10]));
    let corner = LocalFace {
        surf: ClassIx::Plane(7),
        outer: Bound::Ring(Ring::new(
            vec![n3, a, b],
            vec![Wall::Plane(8), Wall::Plane(9), Wall::Plane(10)],
        )),
        inner: Vec::new(),
        flip: false,
    };
    ([n1, n2, n3], face, corner)
}

/// **A ring the cleaning leaves one node is the arc from that node back to itself**
/// (`dissolve_straight_angles`). Of the rim's three nodes two run straight on every face that has
/// them and dissolve; the third is a corner of another face and stays. The cap's ring, and the
/// lateral's alike, is that one node and one arc — the spelling a circle the split cut at one point
/// has, which every later stage reads. Run again — the cleaning's second, per-solid pass — the ring
/// holds while the corner is beside it, and closes as its circle where it is alone.
#[test]
fn a_ring_left_one_node_is_its_arc_back_to_it() {
    use crate::combinatorics::Wall;
    use crate::draft::{Bound, LocalFace};
    use crate::planes::ClassIx;
    let ([_, _, n3], face, corner) = three_arc_rim();
    let run = |mut v: Vec<LocalFace>| -> Vec<LocalFace> {
        let which: Vec<usize> = (0..v.len()).collect();
        super::coplanar::dissolve_straight_angles(&mut v, &which, &Default::default());
        v
    };
    let one = |b: &Bound, wall: Wall| matches!(b, Bound::Ring(r) if r.nodes == vec![n3] && r.walls == vec![wall]);
    for (surf, wall) in [
        (
            ClassIx::Plane(3),
            Wall::Arc {
                cyl: 0,
                ccw: false,
                plane: 3,
            },
        ),
        (
            ClassIx::Cyl(0),
            Wall::Arc {
                cyl: 0,
                ccw: true,
                plane: 3,
            },
        ),
    ] {
        let out = run(vec![face(surf, wall), corner.clone()]);
        assert!(one(&out[0].outer, wall), "{surf:?}: {:?}", out[0].outer);
        assert_eq!(
            format!("{:?}", out[1].outer),
            format!("{:?}", corner.outer),
            "the corner's face is untouched"
        );
        let again = run(out.clone());
        assert!(
            one(&again[0].outer, wall),
            "{surf:?}, beside its corner: {:?}",
            again[0].outer
        );
        let alone = run(vec![out[0].clone()]);
        let closed = match surf {
            ClassIx::Plane(_) => matches!(alone[0].outer, Bound::Circle { cyl: 0 }),
            ClassIx::Cyl(_) => matches!(alone[0].outer, Bound::Rim { plane: 3, .. }),
        };
        assert!(closed, "{surf:?}, alone: {:?}", alone[0].outer);
    }
}

/// **…but only a ring of its own circle's arcs.** The same rim spelled by a wall that is not the
/// face's own circle — on a cap an arc lying on another plane, on a lateral an arc of another
/// cylinder (the pair `closed` tells apart by face kind) — has no arc to become: the drops are
/// taken back and the ring keeps its three nodes, as one that cannot close keeps all of them.
#[test]
fn a_ring_not_of_its_own_circle_keeps_its_nodes() {
    use crate::combinatorics::Wall;
    use crate::draft::{Bound, LocalFace};
    use crate::planes::ClassIx;
    let (nodes, face, corner) = three_arc_rim();
    for (surf, wall) in [
        (
            ClassIx::Plane(3),
            Wall::Arc {
                cyl: 0,
                ccw: false,
                plane: 4,
            },
        ),
        (
            ClassIx::Cyl(0),
            Wall::Arc {
                cyl: 1,
                ccw: true,
                plane: 3,
            },
        ),
    ] {
        let mut v: Vec<LocalFace> = vec![face(surf, wall), corner.clone()];
        super::coplanar::dissolve_straight_angles(&mut v, &[0, 1], &Default::default());
        assert!(
            matches!(&v[0].outer, Bound::Ring(r) if r.nodes == nodes.to_vec()),
            "{surf:?}: {:?}",
            v[0].outer
        );
    }
}

/// **One line spelled two ways is a straight run** (`dissolve_straight_angles` with
/// `combinatorics::SharedLines`). A face on class 7 runs from `a` to `x` along a ruling of
/// cylinder 0 (side `+1` of class 7) and on from `x` to `b` as a plane segment on class 9 — the
/// prism's edge below and above a cylinder's rim. Where the gate recorded the line `7 ∩ 9` on that
/// cylinder at that side, `x` dissolves and the merged edge is spelled by the plane pair; with no
/// record, or with the line on the other ruling, the two walls are a bend and `x` stays.
#[test]
fn one_line_spelled_as_a_ruling_and_a_plane_segment_dissolves() {
    use crate::combinatorics::{Canon3, NodeId, SharedLine, SharedLines, Wall};
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::ClassIx;
    let [a, x, b, c] = [[3, 4, 7], [7, 9, 11], [3, 7, 9], [4, 7, 12]]
        .map(|t| NodeId::three_planes(Canon3::three(t)));
    let ruling = Wall::Ruling {
        cyl: 0,
        side: 1,
        up: true,
        plane: 7,
    };
    let face = LocalFace {
        surf: ClassIx::Plane(7),
        outer: Bound::Ring(Ring::new(
            vec![a, x, b, c],
            vec![ruling, Wall::Plane(9), Wall::Plane(3), Wall::Plane(4)],
        )),
        inner: Vec::new(),
        flip: false,
    };
    let run = |shared: &SharedLines| -> Ring {
        let mut v = vec![face.clone()];
        super::coplanar::dissolve_straight_angles(&mut v, &[0], shared);
        match &v[0].outer {
            Bound::Ring(r) => r.clone(),
            other => panic!("still a ring: {other:?}"),
        }
    };
    let line = |side| {
        SharedLines::of_class(
            7,
            vec![SharedLine {
                other: 9,
                cyl: 0,
                side,
            }],
        )
    };
    let merged = run(&line(1));
    assert_eq!(merged.nodes, vec![a, b, c], "the run through x is one edge");
    assert_eq!(
        merged.walls,
        vec![Wall::Plane(9), Wall::Plane(3), Wall::Plane(4)],
        "spelled by the plane pair"
    );
    for (why, shared) in [
        ("no record", SharedLines::default()),
        ("other ruling", line(-1)),
    ] {
        assert_eq!(run(&shared).nodes, vec![a, x, b, c], "{why}: x is a bend");
    }
    // «One line» is not transitive: the plane spelling is one line with the ruling piece walked
    // either way, but the two pieces walked opposite ways are a cusp. A ring through `x` twice that
    // meets all three there keeps `x`, whichever it meets first. (`a` and `b` are corners of a
    // second face, so `x` is the only node the cleaning could drop.)
    let down = Wall::Ruling {
        cyl: 0,
        side: 1,
        up: false,
        plane: 7,
    };
    let twice = LocalFace {
        surf: ClassIx::Plane(7),
        outer: Bound::Ring(Ring::new(
            vec![a, x, b, x],
            vec![Wall::Plane(9), ruling, down, Wall::Plane(9)],
        )),
        inner: Vec::new(),
        flip: false,
    };
    let corners = LocalFace {
        surf: ClassIx::Plane(8),
        outer: Bound::Ring(Ring::new(
            vec![a, b, c],
            vec![Wall::Plane(3), Wall::Plane(4), Wall::Plane(5)],
        )),
        inner: Vec::new(),
        flip: false,
    };
    let mut v = vec![twice, corners];
    super::coplanar::dissolve_straight_angles(&mut v, &[0, 1], &line(1));
    let Bound::Ring(r) = &v[0].outer else {
        panic!("still a ring")
    };
    assert!(
        r.nodes.contains(&x),
        "a cusp through x keeps it: {:?}",
        r.nodes
    );
}

/// **The straight runs of two faces cut at different points are cleaned whole.** The edge from `a` to
/// `b` is cut at `x` and `y` on one face and at `y` alone on the other, so `y` has three neighbours
/// until `x` is gone.
#[test]
fn an_edge_its_two_faces_cut_at_different_points_is_one_edge() {
    use crate::combinatorics::{Canon3, NodeId, Wall};
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::ClassIx;
    let [a, x, y, b, c, d] = [
        [3, 7, 9],
        [5, 7, 9],
        [6, 7, 9],
        [4, 7, 9],
        [3, 4, 7],
        [3, 4, 9],
    ]
    .map(|t| NodeId::three_planes(Canon3::three(t)));
    let face = |on, nodes: Vec<NodeId>, walls: Vec<usize>| LocalFace {
        surf: ClassIx::Plane(on),
        outer: Bound::Ring(Ring::new(
            nodes,
            walls.into_iter().map(Wall::Plane).collect(),
        )),
        inner: Vec::new(),
        flip: false,
    };
    let mut v = vec![
        face(7, vec![a, x, y, b, c], vec![9, 9, 9, 4, 3]),
        face(9, vec![b, y, a, d], vec![7, 7, 3, 4]),
    ];
    super::coplanar::dissolve_straight_angles(&mut v, &[0, 1], &Default::default());
    for (f, want) in v.iter().zip([vec![a, b, c], vec![b, a, d]]) {
        let Bound::Ring(r) = &f.outer else {
            panic!("still a ring")
        };
        assert_eq!(r.nodes, want);
    }
}

/// **A turn back stays one after the edge into it is merged.** On class 7 the ring runs along the
/// line `7 ∩ 9` from `a`, on from `u` up a ruling of the same line to `v`, and back down it. `u`
/// dissolves, and the merged edge, spelled by the planes, no longer says that it runs up; `v` is a
/// turn all the same.
#[test]
fn a_turn_back_is_kept_after_the_edge_into_it_is_merged() {
    use crate::combinatorics::{Canon3, NodeId, SharedLine, SharedLines, Wall};
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::ClassIx;
    let [a, u, v, b] = [[3, 7, 9], [5, 7, 9], [6, 7, 9], [4, 7, 9]]
        .map(|t| NodeId::three_planes(Canon3::three(t)));
    let ruling = |up| Wall::Ruling {
        cyl: 0,
        side: 1,
        up,
        plane: 7,
    };
    let mut faces = vec![LocalFace {
        surf: ClassIx::Plane(7),
        outer: Bound::Ring(Ring::new(
            vec![a, u, v, b],
            vec![Wall::Plane(9), ruling(true), ruling(false), Wall::Plane(3)],
        )),
        inner: Vec::new(),
        flip: false,
    }];
    let line = SharedLine {
        other: 9,
        cyl: 0,
        side: 1,
    };
    let shared = SharedLines::of_class(7, vec![line]);
    super::coplanar::dissolve_straight_angles(&mut faces, &[0], &shared);
    let Bound::Ring(r) = &faces[0].outer else {
        panic!("still a ring")
    };
    assert_eq!(r.nodes, vec![a, v, b]);
}

/// **The rim table holds the nodes the faces hold** (`draft::held_rims`) — one node when one is
/// held, not the split's three: the lateral's edges meet the cap's there, and a cap left one node
/// has the arc from it back to itself.
#[test]
fn a_rim_held_at_one_node_is_cut_there_alone() {
    use crate::combinatorics::Wall;
    use crate::draft::{Bound, CutRim, LocalFace, Ring, held_rims};
    use crate::planes::ClassIx;
    let ([n1, n2, n3], _, _) = three_arc_rim();
    let arc = Wall::Arc {
        cyl: 0,
        ccw: false,
        plane: 3,
    };
    let cap = LocalFace {
        surf: ClassIx::Plane(3),
        outer: Bound::Ring(Ring::new(vec![n3], vec![arc])),
        inner: Vec::new(),
        flip: false,
    };
    let split = std::collections::HashMap::from([(
        (0, 3),
        CutRim {
            nodes: vec![n1, n2, n3],
        },
    )]);
    let held = held_rims(&[cap], &split);
    assert_eq!(
        held.get(&(0, 3)).map(|r| r.nodes.clone()),
        Some(vec![n3]),
        "the rim is cut where the cap holds it"
    );
}

/// **An arch standing on a cylinder's cap, touching its rim at two corners, fused** — two
/// result solids, and the cylinder's per-solid straight-angle pass dissolves both rim nodes:
/// for the cylinder they are straight runs of its rim, for the arch they are corners. The
/// cylinder's cap closes as its circle and its lateral as its rim, and the assembly asks per
/// solid whether that rim is cut, so the cylinder builds. Asked of the whole result, the arch's
/// corners on the cap's plane make the rim cut for the cylinder too, which
/// `CylinderStagesDisagree` refuses; the plant of a group-blind check measures that.
///
/// **The arch's corner is named by the arch's planes.** The rim node is a pierce point — two
/// planes and the cylinder — and the arch has no face on the cylinder, so the naming takes the
/// canonical triple of the arch's own three planes there (`x = 7`, `y = 4`, `z = 0`); kept, the
/// pierce name would name a surface the arch lacks and the shipped fence would refuse the vertex
/// (`VertexNamesAbsentSurface`).
///
/// Two solids, `validate`-clean, every vertex named by the faces that meet it, volumes `1040` and
/// `250π`.
#[test]
fn an_arch_on_a_cylinders_rim_fuses_to_two_solids() {
    use crate::{BoolKind, OpOutput, Operation, Profile2d, SketchFrame, apply};
    use nacre_exact::Axis;
    use nacre_math::{Point2, Point3, Vector3};
    use nacre_topo::Model;
    let mut m = Model::new();
    // Axis `x = 4, y = 0`, radius 5, `z ∈ [−10, 0]`: the top rim passes through `(7, 4)` and
    // `(1, 4)` (`3² + 4² = 5²`).
    let cylinder = crate::fixtures::cylinder(
        &mut m,
        Point3::from_array([4.0, 0.0, -10.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        5.0,
        10.0,
    )
    .solid;
    // `z ∈ [0, 10]` over an arch whose two inner corners are those rim points. Near each, the
    // arch is a quadrant pointing away from the disk (`x ≥ 7, y ≥ 4` and `x ≤ 1, y ≥ 4`), and the
    // notch `[1, 7] × [4, 8]` keeps it off the disk everywhere else: the two solids touch at the
    // two corners only.
    let arch = Profile2d::polygon(
        [
            [7.0, 4.0],
            [12.0, 4.0],
            [12.0, 12.0],
            [-4.0, 12.0],
            [-4.0, 4.0],
            [1.0, 4.0],
            [1.0, 8.0],
            [7.0, 8.0],
        ]
        .iter()
        .map(|&[x, y]| Point2::from_array([x, y]))
        .collect(),
    )
    .expect("the arch");
    let op = Operation::Extrude {
        frame: SketchFrame::world(&m, Axis::Z),
        profile: arch,
        dist: 10.0,
    };
    let Ok(OpOutput::Extrude { solid: arch, .. }) = apply(&mut m, &op) else {
        panic!("the arch extrudes")
    };
    let out = crate::boolean(&mut m, BoolKind::Fuse, cylinder, arch)
        .unwrap_or_else(|e| panic!("the arch and the cylinder fuse: {e:?}"));
    assert_eq!(out.len(), 2, "two solids touching at two points");
    assert_eq!(nacre_validate::validate(&m), vec![], "a valid model");
    let mut volumes: Vec<f64> = out
        .iter()
        .map(|&s| {
            assert_eq!(
                super::vertex_named_off_its_faces(&m, s),
                None,
                "every vertex named by the faces that meet it"
            );
            nacre_props::mass_props(&m, s).expect("mass props").volume
        })
        .collect();
    volumes.sort_by(f64::total_cmp);
    let want = [250.0 * std::f64::consts::PI, 1040.0];
    for (got, want) in volumes.iter().zip(want) {
        assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
    }
}

/// **A piece of two cylinders' curve is one weld where its two faces hold it alike** — both as a
/// closed bound, or both as the one wall of a ring back to the point it starts from. One each way is
/// two edges used once.
#[test]
fn a_piece_held_whole_by_one_face_and_in_a_ring_by_the_other_is_an_open_shell() {
    use crate::combinatorics::{NodeId, Wall};
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::{ClassIx, PieceName};
    let name = PieceName::new([0, 1], 0, None);
    let ringed = |forward| {
        let start = NodeId::pair_point(0);
        Bound::Ring(Ring::new(vec![start], vec![Wall::Piece { name, forward }]))
    };
    let whole = |forward| Bound::Piece { name, forward };
    let said = |a, b| {
        let face = |k, outer| LocalFace {
            surf: ClassIx::Cyl(k),
            outer,
            inner: Vec::new(),
            flip: false,
        };
        let faces = [face(0, a), face(1, b)];
        super::closed_shell::closed_shell_reject(
            &faces,
            &[0, 0],
            &Default::default(),
            &super::NodeReach::default(),
        )
    };
    let open = Err(crate::reject(crate::RejectReason::OpenResultShell));
    assert_eq!(said(ringed(true), ringed(false)), Ok(()));
    assert_eq!(said(whole(true), whole(false)), Ok(()));
    assert_eq!(said(whole(true), ringed(false)), open);
}

/// **On the line two cylinders touch along, a wedge has one face of each** — four faces are paired by the way
/// each walks the line and the side its material is on; two faces of one cylinder on one wedge, and a wedge
/// with one face, are the stages disagreeing.
#[test]
fn a_wedge_on_a_line_of_touch_has_a_face_of_each_cylinder() {
    use crate::RejectReason;
    use crate::draft::{Bound, LocalFace, Ring};
    use crate::planes::ClassIx;
    use nacre_math::{Point3, Vector3};
    let mut m = nacre_topo::Model::new();
    let mut rod = |x: f64| {
        let (foot, up) = ([x, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let (foot, up) = (Point3::from_array(foot), Vector3::from_array(up));
        crate::fixtures::cylinder(&mut m, foot, up, 1.0, 2.0).solid
    };
    let (a, b) = (rod(-1.0), rod(1.0));
    let setup =
        crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b).expect("the setup");
    let [touch] = &setup.cyls[0].crossings[0].pieces[..] else {
        panic!("one stretch")
    };
    let name = touch.name([0, 1]);
    let said = |uses: &[(usize, bool, bool)]| {
        let faces: Vec<LocalFace> = uses
            .iter()
            .map(|&(k, _, flip)| LocalFace {
                surf: ClassIx::Cyl(k),
                outer: Bound::Ring(Ring::new(Vec::new(), Vec::new())),
                inner: Vec::new(),
                flip,
            })
            .collect();
        let on: Vec<(usize, bool)> = uses.iter().enumerate().map(|(i, u)| (i, u.1)).collect();
        super::topology::piece_star(&setup.cyls, &faces, name, &on)
    };
    // The cylinder, the way the face walks, and whether its material is outside the cylinder.
    for flips in [[false; 4], [true; 4], [true, false, true, false]] {
        let ways = [(0, true), (0, false), (1, false), (1, true)];
        let uses: Vec<_> = ways
            .into_iter()
            .zip(flips)
            .map(|((k, way), flip)| (k, way != flip, flip))
            .collect();
        let mut pairs = said(&uses).expect("two wedges");
        pairs.sort_unstable();
        assert_eq!(pairs, [(0, 2), (1, 3)], "{flips:?}");
    }
    let stages = RejectReason::CylinderStagesDisagree;
    for uses in [
        &[(0, true, false), (0, true, false)][..],
        &[(1, true, false), (1, true, false), (0, false, false)],
        &[(0, true, false), (1, true, false)],
        &[(0, true, false)],
    ] {
        let got = said(uses);
        assert!(
            matches!(got, Err(crate::BoolError::Rejected { reason, .. }) if reason == stages),
            "{uses:?}: {got:?}"
        );
    }
}
