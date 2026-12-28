use super::*;
use nacre_math::Vector3;
use proptest::prelude::*;
use std::collections::HashSet;

fn cube(min: [f64; 3], max: [f64; 3]) -> Model {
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

/// The mesh's vertices are the box's eight corners — **as a set**: in what order the
/// mesh holds them is promised nowhere.
#[test]
fn a_boxs_mesh_has_its_corners_for_vertices() {
    let m = cube([-2.0, 1.0, 0.0], [3.0, 4.0, 10.0]);
    let t = tessellate(&m, &TessConfig::default()).unwrap();
    let mut got: Vec<[f64; 3]> = t.vertices.iter().map(|(_, v)| v.pos.as_array()).collect();
    got.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut expected = vec![
        [-2.0, 1.0, 0.0],
        [3.0, 1.0, 0.0],
        [3.0, 4.0, 0.0],
        [-2.0, 4.0, 0.0],
        [-2.0, 1.0, 10.0],
        [3.0, 1.0, 10.0],
        [3.0, 4.0, 10.0],
        [-2.0, 4.0, 10.0],
    ];
    expected.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(got, expected);
}

// --- provenance tessellation ---

#[test]
fn cube_tessellates_watertight() {
    let t = tessellate(
        &cube([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
        &TessConfig::default(),
    )
    .unwrap();
    assert_eq!(t.vertices.len(), 8);
    assert_eq!(t.triangles.len(), 12); // 6 quads × 2
    assert_eq!(crate::non_watertight(&t), 0);
    for (_, v) in t.vertices.iter() {
        assert!(matches!(v.origin, TessOrigin::OnVertex(_)));
    }
}

#[test]
fn cylinder_tessellates_watertight() {
    let cfg = TessConfig::default();
    let n = circle_segments(&cfg, 2.0).expect("within the finest");
    let t = tessellate(&cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0), &cfg).unwrap();
    assert_eq!(t.vertices.len(), 2 * n); // two rim rings, each rim's vertex shared
    assert_eq!(t.triangles.len(), 4 * n - 4); // 2 caps (n−2) + band (2n)
    assert_eq!(crate::non_watertight(&t), 0);
}

#[test]
fn cylinder_provenance_matches_positions() {
    let m = cylinder([1.0, -2.0, 0.5], [0.0, 0.0, 1.0], 2.0, 5.0);
    let t = tessellate(&m, &TessConfig::default()).unwrap();
    for (_, tv) in t.vertices.iter() {
        let expected = match tv.origin {
            TessOrigin::OnVertex(v) => m.vertex_point(v),
            TessOrigin::OnEdge { edge, t: param } => match &m.edge_curve(edge) {
                Curve::Ellipse(c) => c.point_at(param),
                Curve::Line(_) | Curve::PairArc(_) => unreachable!("cylinder rims are circles"),
            },
            TessOrigin::OnFace { .. } => unreachable!("cylinder uses no interior face samples"),
        };
        assert!((tv.pos - expected).norm() <= 1e-9);
    }
}

/// **The radius is 20 so that the sagitta budget is the one being measured.**
/// At `r = 2`, with the angular budget in place, both tolerances answer the same
/// 180 segments — the test would compare a number with itself and pass on any
/// `tol` at all. The angular term leads until
/// `r ≈ 66·(tol/0.01)`, so a radius past that is where "finer tolerance" still
/// means something.
#[test]
fn finer_tolerance_adds_triangles() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 20.0, 5.0);
    let at = |tol| {
        tessellate(
            &m,
            &TessConfig {
                tol,
                ..Default::default()
            },
        )
        .unwrap()
        .triangles
        .len()
    };
    let (coarse, fine) = (at(0.5), at(0.001));
    assert!(fine > coarse, "fine {fine} should exceed coarse {coarse}");
}

/// **The promise, measured on the mesh rather than recomputed from the rule.**
///
/// Every turn between consecutive chords of a rim must be within the angular
/// budget — that is what "the circle does not look polygonal" means, and it is a
/// property of the *output*, so it survives a change of formula.
#[test]
fn no_chord_turns_more_than_the_angular_budget() {
    let cfg = TessConfig::default();
    for r in [0.1, 0.5, 3.0, 20.0] {
        let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], r, 5.0);
        let t = tessellate(&m, &cfg).unwrap();
        for (&eh, ring) in t.by_edge.iter() {
            if ring.len() < 3 || matches!(&m.edge_curve(eh), Curve::Line(_)) {
                continue; // a straight edge has no turn to measure, however many samples
            }
            // Wrapping is right because every multi-point *curved* polyline here is a
            // closed rim; an arc would need the two end turns left out.
            let p: Vec<Point3> = ring.iter().map(|&h| t.vertices.get(h).pos).collect();
            for i in 0..p.len() {
                let (a, b, c) = (p[i], p[(i + 1) % p.len()], p[(i + 2) % p.len()]);
                let (u, v) = ((b - a).normalize(), (c - b).normalize());
                let (Some(u), Some(v)) = (u, v) else { continue };
                let turn = u.dot(v).clamp(-1.0, 1.0).acos().to_degrees();
                assert!(
                    turn <= cfg.max_angle_deg + 1e-9,
                    "r={r}: a chord turned {turn}°, past the {}° budget",
                    cfg.max_angle_deg
                );
            }
        }
    }
}

/// **No triangle may leave the surface it approximates.**
///
/// Watertightness cannot see this: a mesh whose triangles cut *through* the cylinder still
/// uses every edge twice and still counts right. What bounds it is the **sag** — how far a
/// chord spanning `Δθ` falls inside the surface, `r(1 − cos(Δθ/2))` — and the budget is the
/// one the edge sampler already works to, so a face may not undo with a diagonal what the
/// boundary paid for.
///
/// This is the assertion the *chart* road owes. The sweep is free to draw a diagonal
/// between any two boundary vertices, and if the chart were laid out with the sweep running
/// **along the axis** instead of around it (the handedness repair swapping `u` and `v` would
/// do exactly that), the diagonals would span wide arcs and every other check here would
/// still pass.
#[test]
fn no_triangle_leaves_the_cylinder() {
    let cfg = TessConfig::default();
    for r in [0.1, 0.5, 3.0, 20.0] {
        let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], r, 5.0);
        let t = tessellate(&m, &cfg).unwrap();
        let step =
            std::f64::consts::TAU / circle_segments(&cfg, r).expect("within the finest") as f64;
        let budget = r * (1.0 - (step / 2.0).cos());
        for (_, tri) in t.triangles.iter() {
            let f = m.face(tri.face);
            let Some(cy) = m.surface_cache(f.surface).cylinder() else {
                continue;
            };
            let (o, w) = (cy.axis().origin(), cy.axis().direction());
            let x = cy.ref_dir();
            let y = w.cross(x);
            let ang = |h: Handle<TessVertex>| {
                let d = t.vertices.get(h).pos - o;
                d.dot(y).atan2(d.dot(x))
            };
            for k in 0..3 {
                let (a, b) = (ang(tri.vertices[k]), ang(tri.vertices[(k + 1) % 3]));
                let mut d = (a - b).abs();
                if d > std::f64::consts::PI {
                    d = std::f64::consts::TAU - d;
                }
                let sag = r * (1.0 - (d / 2.0).cos());
                assert!(
                    sag <= budget + 1e-12,
                    "r={r}: a chord spanning {}° sags {sag}, past the {budget} the boundary \
                         is sampled to",
                    d.to_degrees()
                );
            }
        }
    }
}

/// Build the chart `triangulate_face` would build, for one face.
fn chart_of(t: &Tessellation, m: &Model, cfg: &TessConfig, fh: Handle<Face>) -> Chart {
    let face = m.face(fh);
    match m.surface_cache(face.surface) {
        nacre_topo::SurfaceCache::Plane { cache: p, .. } => {
            planar_chart(t, m, face, p.value()).unwrap()
        }
        nacre_topo::SurfaceCache::Cylinder { cache: c } => {
            let c = c.value();
            let thetas = FaceThetas::of_face(cfg, m, face, c).expect("within the finest");
            cylinder_chart(
                t,
                m,
                face,
                c,
                whole_rims_cut(t, m, face, c).map(Some),
                &thetas,
            )
            .unwrap()
        }
    }
}

/// **The chart follows the ring's own normal, on every plane — and the triangles follow
/// the ring.**
///
/// Two claims about the projection — *"the projector must follow the ring's own normal, not a
/// coordinate convention"* and *"reversing the ring flips the Newell normal, and the same
/// triangles come out with the opposite winding"* — stated where the projection rule lives
/// once ([`planar_chart`]), on a cube that states them **six times at once**, one per
/// axis-aligned plane, with `drop_axis` returning each of its three answers.
///
/// Not just "a ring and its reversal disagree": this says which way is right — every face's
/// triangles wind about the face's **outward** normal, which is the property the mesh's
/// consumers actually rely on.
#[test]
fn every_planar_face_meshes_about_its_own_normal() {
    let cfg = TessConfig::default();
    let m = cube([-2.0, 1.0, 0.0], [3.0, 4.0, 10.0]);
    let t = tessellate(&m, &cfg).unwrap();
    let reach = m.reachable();
    let mut faces = 0;
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let face = m.face(fh);
        if !reach.faces.contains(&fh) {
            continue;
        }
        let Some(plane) = m.surface_cache(face.surface).plane() else {
            continue;
        };
        let tris = &t.by_face[&fh];
        assert_eq!(tris.len(), 2, "a rectangle is two triangles");
        let sign = match face.orientation {
            nacre_topo::Orientation::Forward => 1.0,
            nacre_topo::Orientation::Reversed => -1.0,
        };
        let mut area = 0.0;
        for &th in tris {
            let [a, b, c] = t.triangles.get(th).vertices.map(|h| t.vertices.get(h).pos);
            let cr = (b - a).cross(c - a);
            assert!(
                cr.dot(plane.normal()) * sign > 0.0,
                "a triangle winds against its face's outward normal"
            );
            area += 0.5 * cr.norm();
        }
        // 5 × 3 × 10: two faces of each of the three rectangle shapes.
        assert!(
            [15.0, 50.0, 30.0].iter().any(|w| (area - w).abs() < 1e-12),
            "face area {area}"
        );
        faces += 1;
    }
    assert_eq!(faces, 6, "all six planes, so all three `drop_axis` answers");
}

/// **A triangle filed under another face, under two, or under none is named**
/// ([`misfiled_triangles`]) — and a mesh as drawn files each triangle once, under its own face.
#[test]
fn a_triangle_filed_off_its_face_is_named() {
    let m = cube([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let cfg = TessConfig::default();
    let drawn = tessellate(&m, &cfg).unwrap();
    let mut faces: Vec<Handle<Face>> = drawn.by_face.keys().copied().collect();
    faces.sort_by_key(|f| f.index());
    let (f, g) = (faces[0], faces[1]);
    let moved = |t: &mut Tessellation| {
        let th = t.by_face.get_mut(&f).unwrap().pop().unwrap();
        t.by_face.get_mut(&g).unwrap().push(th);
        th
    };
    let twice = |t: &mut Tessellation| {
        let th = t.by_face[&f][0];
        t.by_face.get_mut(&g).unwrap().push(th);
        th
    };
    let dropped = |t: &mut Tessellation| t.by_face.get_mut(&f).unwrap().pop().unwrap();
    let mut rows = vec![("as drawn", Vec::new(), misfiled_triangles(&drawn))];
    for (name, plant) in [
        (
            "under another face",
            &moved as &dyn Fn(&mut Tessellation) -> Handle<TessTriangle>,
        ),
        ("under two", &twice),
        ("under none", &dropped),
    ] {
        let mut t = tessellate(&m, &cfg).unwrap();
        let th = plant(&mut t);
        rows.push((name, vec![th], misfiled_triangles(&t)));
    }
    assert!(
        rows.iter().all(|(_, want, got)| want == got),
        "each misfiled triangle is named, and only it: {rows:?}"
    );
}

/// **A lateral triangle wound against its face is named** ([`facing_away`]) — on a rod's wall,
/// whose outward normal leaves the axis, and on a bore's, whose outward normal points at it (the
/// face `Reversed`), so a reading that drops the face's orientation names the bore's wall unplanted.
/// Each lateral's mesh, as drawn, faces its way; with one of its triangles rewound, that face and
/// no other is named.
#[test]
fn a_lateral_triangle_wound_against_its_face_is_named() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0);
    let mut bored = Model::new();
    let disk = fixtures::cylinder(&mut bored, Point3::origin(), z, 10.0, 2.0).solid;
    let bore = fixtures::cylinder(
        &mut bored,
        Point3::from_array([1.0, 0.0, -1.0]),
        z,
        4.0,
        4.0,
    )
    .solid;
    boolean(&mut bored, BoolKind::Cut, disk, bore).expect("the bore cuts");
    let cfg = TessConfig::default();
    let mut rows = Vec::new();
    for (name, m) in [("rod", &rod), ("bored disk", &bored)] {
        let drawn = tessellate(m, &cfg).unwrap();
        let mut laterals: Vec<Handle<Face>> = drawn
            .by_face
            .keys()
            .copied()
            .filter(|&f| m.surface_cache(m.face(f).surface).cylinder().is_some())
            .collect();
        laterals.sort_by_key(|f| f.index());
        let unplanted: Vec<Handle<Face>> = facing_away(m, &drawn).iter().map(|&(f, _)| f).collect();
        rows.push((name, None, m.face(laterals[0]).orientation, unplanted));
        for f in laterals {
            let mut t = tessellate(m, &cfg).unwrap();
            let first = t.by_face[&f][0];
            let [a, b, c] = t.triangles.get(first).vertices;
            let rewound = t.triangles.push(TessTriangle {
                vertices: [a, c, b],
                face: f,
            });
            t.by_face.get_mut(&f).unwrap()[0] = rewound;
            let named: Vec<Handle<Face>> = facing_away(m, &t).iter().map(|&(g, _)| g).collect();
            rows.push((name, Some(f), m.face(f).orientation, named));
        }
    }
    let wrong: Vec<_> = rows
        .iter()
        .filter(|(_, planted, _, named)| *named != planted.iter().copied().collect::<Vec<_>>())
        .collect();
    assert!(
        rows.len() == 5 && wrong.is_empty(),
        "each lateral's rewound triangle names its face, and only it: {wrong:?} of {rows:?}"
    );
    assert!(
        rows.iter()
            .any(|(_, f, o, _)| f.is_some() && *o == nacre_topo::Orientation::Reversed),
        "a bore's wall is among the planted: {rows:?}"
    );
}

/// **A chart is a bijection, and the way back has to be the way back.**
///
/// The chart may invent an interior point, and an invented point's position comes from
/// nowhere else — so [`ChartMap`] is load-bearing. Both arms undo a **handedness repair**, and
/// that is exactly the sort of thing that is silently wrong: a plane swaps its two axes, a
/// cylinder negates its height, and either undone in the wrong direction still produces a
/// plausible mesh in the wrong place. Measured where the answer is independently known — on the
/// boundary, whose points came from the model rather than from this function.
#[test]
fn a_chart_maps_back_to_the_point_it_flattened() {
    let cfg = TessConfig::default();
    for (name, m) in [
        ("cube", cube([-2.0, 1.0, 0.0], [3.0, 4.0, 10.0])),
        (
            "cylinder",
            cylinder([1.0, -2.0, 0.5], [0.0, 0.0, 1.0], 2.0, 5.0),
        ),
        (
            "tilted cylinder",
            cylinder([1.0, -2.0, 0.5], [1.0, 2.0, 3.0], 2.0, 5.0),
        ),
    ] {
        let t = tessellate(&m, &cfg).unwrap();
        let reach = m.reachable();
        let mut i = 0u32;
        while let Some(fh) = m.face_handle_at(i) {
            i += 1;
            if !reach.faces.contains(&fh) {
                continue;
            }
            let chart = chart_of(&t, &m, &cfg, fh);
            for (i, &h) in chart.handles.iter().enumerate() {
                let (params, back) = chart.map.invert(chart.uv[i]);
                let want = t.vertices.get(h).pos;
                assert!(
                    (back - want).norm() <= 1e-9,
                    "{name}: chart {:?} came back {back:?}, not {want:?}",
                    chart.uv[i]
                );
                // And the parameters name the same point through the surface's own evaluator.
                if let Some(c) = m.surface_cache(m.face(fh).surface).cylinder() {
                    assert!((c.point_at(params[0], params[1]) - want).norm() <= 1e-9);
                }
            }
        }
    }
}

/// **A band's rims already sample its curvature, so the chart offers nothing.**
///
/// Which is a claim about *stations*, and stations are where this can go wrong quietly: they
/// are read from each boundary circle's **centre** precisely because one rim's sampled points
/// disagree on that coordinate by ulps, and reading those instead would turn one rim into 181
/// stations and the lattice into 180 × 181 points. The lowest and highest are the face's own
/// rims and are dropped. An ordinary cylinder has exactly those two — so: zero.
#[test]
fn an_ordinary_band_is_offered_no_interior_points() {
    let cfg = TessConfig::default();
    for axis in [[0.0, 0.0, 1.0], [1.0, 2.0, 3.0]] {
        let m = cylinder([1.0, -2.0, 0.5], axis, 2.0, 5.0);
        let t = tessellate(&m, &cfg).unwrap();
        let mut i = 0u32;
        while let Some(fh) = m.face_handle_at(i) {
            i += 1;
            let face = m.face(fh);
            if !matches!(
                m.surface(face.surface),
                nacre_topo::Surface::Cylinder { .. }
            ) {
                continue;
            }
            let chart = chart_of(&t, &m, &cfg, fh);
            assert!(
                chart.interior.is_empty(),
                "axis {axis:?}: a plain band was offered {} points",
                chart.interior.len()
            );
        }
        // …and none was minted, which is the same claim read off the output.
        assert!(
            !t.vertices
                .iter()
                .any(|(_, v)| matches!(v.origin, TessOrigin::OnFace { .. }))
        );
    }
}

/// **Scale invariance**: the angular budget is a *relative* one, so a small
/// circle and a large one are cut into the same number of pieces. Under an
/// absolute-only rule these are 10 and 100 — the asymmetry that makes small holes
/// look like polygons.
#[test]
fn a_small_circle_is_cut_as_finely_as_a_large_one() {
    let cfg = TessConfig::default();
    let n = |r| circle_segments(&cfg, r).expect("within the finest");
    assert_eq!(n(0.2), n(20.0));
    assert_eq!(n(0.2), 180, "360°/2°");
    assert!(n(0.1) > 8, "a small circle is not held to an octagon floor");
    // Past the crossover the sagitta budget leads and asks for more.
    assert!(n(1000.0) > n(20.0));
}

proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    #[test]
    fn an_arbitrary_box_has_eight_vertices_and_twelve_triangles(
        min in prop::array::uniform3(-1e3f64..1e3),
        ext in prop::array::uniform3(1e-2f64..1e3),
    ) {
        // Floor and height, as drawn: two random corners differ by no decimal an f64 carries.
        let mut m = Model::new();
        nacre_ops::fixtures::cuboid_on(&mut m, [min[0], min[1]], [min[0] + ext[0], min[1] + ext[1]], min[2], ext[2]);
        let t = tessellate(&m, &TessConfig::default()).unwrap();
        prop_assert_eq!(t.vertices.len(), 8);
        prop_assert_eq!(t.triangles.len(), 12);
        let used: HashSet<_> = t.triangles.iter().flat_map(|(_, tri)| tri.vertices).collect();
        prop_assert_eq!(used.len(), 8);
        prop_assert_eq!(crate::unopposed_sides(&t), 0);
    }

    #[test]
    fn arbitrary_cylinder_watertight(
        axis in prop::array::uniform3(-1.0f64..1.0),
        r in 0.5f64..10.0,
        h in 0.1f64..10.0,
    ) {
        prop_assume!(Vector3::from_array(axis).norm() > 0.1);
        // A **coarse** angle on purpose: this case is about the mesh's
        // *structure* — the counts and watertightness — which do not depend on how
        // finely the rim is cut. The 2° default puts 180 segments on every radius,
        // which made this property 8.5× slower (0.92s → 7.8s, measured) for no
        // coverage at all. Coarse also lets the sagitta budget lead at the larger
        // radii, so `n` still varies across the cases.
        let cfg = TessConfig {
            max_angle_deg: 20.0,
            ..Default::default()
        };
        let n = circle_segments(&cfg, r).expect("within the finest");
        let t = tessellate(&cylinder([0.0, 0.0, 0.0], axis, r, h), &cfg).unwrap();
        prop_assert_eq!(t.vertices.len(), 2 * n);
        prop_assert_eq!(t.triangles.len(), 4 * n - 4);
        prop_assert_eq!(crate::non_watertight(&t), 0);
    }
}

/// **A band whose rims are both cut meshes, and its mesh is the surface.**
///
/// [`nacre_ops::fixtures::cut_at_both_rims`] builds a lateral that wraps the axis between two cut
/// rims with no seam edge — one rim the outer loop, the other an inner one. Its two rings unroll to
/// two open lines, not a polygon, so the chart cuts the band along one generator
/// ([`cut_seamless_bands`]). Three placements of that generator are asked for: an ordinary one
/// (`y_min = −2`), boxes standing on the plane through the axis (`y_min = 0` — each rim's `θ = 0`
/// point is a box corner's pierce, not a seam vertex), and a band with a hole cut where its seam
/// would be (`θ = 0`), which the generator must step around. Each must mesh watertight with the
/// lateral's mesh area equal to the analytic area (design 「메시로 재기」: `validate`, watertightness
/// and the volume all stay green when a curved face's mesh is wrong — the area is the oracle).
#[test]
fn a_band_cut_at_both_rims_meshes_as_its_surface() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let pi = std::f64::consts::PI;
    for built in [BoolKind::Fuse, BoolKind::Cut] {
        for (y_min, holed) in [(-2.0, false), (0.0, false), (-2.0, true)] {
            let mut m = Model::new();
            let mut band = fixtures::cut_at_both_rims(&mut m, built, y_min);
            // Each bite takes the rim's arc with `x > 0.5` and `y ≥ y_min`, half a unit tall.
            let bite = if y_min < 0.0 {
                2.0 * pi / 3.0
            } else {
                pi / 3.0
            };
            let mut want = 2.0 * pi * 4.0 - 2.0 * bite * 0.5;
            if holed {
                let window = fixtures::cuboid(&mut m, [0.8, -0.2, 1.5], [1.2, 0.2, 2.5]);
                band = boolean(&mut m, BoolKind::Cut, band, window).expect("the window")[0];
                want -= 2.0 * 0.2f64.asin();
            }
            let lateral = m
                .shell(m.solid(band).outer)
                .faces
                .iter()
                .copied()
                .find(|&f| {
                    matches!(
                        m.surface(m.face(f).surface),
                        nacre_topo::Surface::Cylinder { .. }
                    )
                })
                .expect("one lateral face");
            let face = m.face(lateral);
            // The premise: the shape this lock is about — two wrapping rims (and the hole) as
            // loops, no seam edge anywhere on the face.
            assert_eq!(
                face.inner.len(),
                if holed { 2 } else { 1 },
                "{built:?} {y_min} {holed}"
            );
            assert!(
                std::iter::once(&face.outer)
                    .chain(&face.inner)
                    .flat_map(|l| &l.half_edges)
                    .all(|he| {
                        let [a, b] = m.edge(he.edge).surfaces;
                        a != b
                    }),
                "no seam edge"
            );
            // The generator steps around the window rather than through it.
            let mut pre = Tessellation::default();
            let (_, mut sets) =
                sample_live_edges(&mut pre, &m, &TessConfig::default(), &m.reachable());
            let cuts = cut_seamless_bands(&mut pre, &m, &[(lateral, face)], &mut sets);
            let Some(Some(cut)) = cuts.get(&lateral) else {
                panic!("{built:?} {y_min} {holed}: the lateral is cut");
            };
            assert!(
                cut.holes.is_empty(),
                "{built:?} {y_min} {holed}: the cut crosses no hole"
            );
            let t = tessellate(&m, &TessConfig::default())
                .unwrap_or_else(|e| panic!("{built:?} y_min {y_min} holed {holed}: {e:?}"));
            assert_eq!(crate::non_watertight(&t), 0, "{built:?} {y_min} {holed}");
            let area: f64 = t.by_face[&lateral]
                .iter()
                .map(|&th| {
                    let [a, b, c] = t.triangles.get(th).vertices.map(|v| t.vertices.get(v).pos);
                    (b - a).cross(c - a).norm() / 2.0
                })
                .sum();
            assert!(
                (area - want).abs() < 1e-3 * want,
                "{built:?} y_min {y_min} holed {holed}: mesh {area} vs {want}"
            );
        }
    }
}

/// **The band's generator stays out of a hole, and passes each rim once.** Synthetic turns,
/// where the choice is decided by the rule and not by where samples fall: both wrapping rings
/// sampled every 10°, so every candidate (the middle of a step, 5° off the grid) is equally far
/// from every sample; a hole spanning `[−100°, 100°]` with vertices only at its ends. The first
/// candidate (5°) lies inside the hole, and the rule must pass it over — a cut through a hole
/// crosses its boundary. Then a second ring that doubles back over `[40°, 60°]` passes those
/// generators three times, and the rule must skip them too.
#[test]
fn a_band_generator_keeps_out_of_holes_and_passes_each_rim_once() {
    let deg = |d: f64| d.to_radians();
    let up: Vec<f64> = (0..36).map(|k| deg(10.0 * f64::from(k))).collect();
    let down: Vec<f64> = (0..36).map(|k| deg(360.0 - 10.0 * f64::from(k))).collect();
    let hole = vec![deg(-100.0), deg(100.0)];
    let turns = vec![(up.clone(), 1), (down.clone(), -1), (hole, 0)];
    let c = band_generator(&turns, [0, 1], |_| true).expect("a generator outside the hole");
    let c = c.to_degrees().rem_euclid(360.0);
    assert!(
        c > 100.0 && c < 260.0,
        "the generator {c}° lies in the hole"
    );

    // The second ring doubles back: 10° up to 30°, back to 10°, on to 360° — every θ in (10°, 30°)
    // is passed three times. The first ring starts at 10°, so its first candidates (15°, 25°) lie
    // in the fold and the rule must skip them.
    let from_ten: Vec<f64> = (1..=36).map(|k| deg(10.0 * f64::from(k))).collect();
    let mut doubled: Vec<f64> = [10.0, 20.0, 30.0, 20.0, 10.0].map(deg).to_vec();
    doubled.extend((4..=36).map(|k| deg(10.0 * f64::from(k)))); // 40° .. 360°
    let turns = vec![(from_ten, 1), (doubled, 1)];
    let c = band_generator(&turns, [0, 1], |_| true).expect("a generator off the fold");
    let c = c.to_degrees().rem_euclid(360.0);
    assert!(
        !(10.0..=30.0).contains(&c),
        "the generator {c}° is passed three times"
    );
}

/// A solid's cylindrical faces, in shell order.
fn laterals(m: &Model, solid: Handle<nacre_topo::Solid>) -> Vec<Handle<Face>> {
    let s = m.solid(solid);
    std::iter::once(s.outer)
        .chain(s.cavities.iter().copied())
        .flat_map(|sh| m.shell(sh).faces.clone())
        .filter(|&f| {
            matches!(
                m.surface(m.face(f).surface),
                nacre_topo::Surface::Cylinder { .. }
            )
        })
        .collect()
}

/// The mesh area of one face.
fn face_area(t: &Tessellation, fh: Handle<Face>) -> f64 {
    t.by_face[&fh]
        .iter()
        .map(|&th| {
            let [a, b, c] = t.triangles.get(th).vertices.map(|v| t.vertices.get(v).pos);
            (b - a).cross(c - a).norm() / 2.0
        })
        .sum()
}

/// **A lateral bounded by two whole rims and nothing else is cut at their own vertices.**
///
/// A bore through a plate: both rims are one closed edge, so the band is cut at their vertices
/// ([`cut_seamless_bands`]'s first rule) and nothing is inserted — the mesh has exactly the rims'
/// samples, as a plain cylinder's (`cylinder_tessellates_watertight`). Sent to the generator
/// instead, its cut could land on a rim's closing step (a closed edge's polyline does not repeat
/// its first sample) and fail the whole model's mesh. The rule rests on the two vertices standing
/// at one angle — every producer puts a whole rim's vertex at `θ = 0` — so the cut between them is
/// a ruling; asserted here, since a cut across angles would leave the surface.
#[test]
fn a_bore_is_cut_at_its_rims_vertices() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let pi = std::f64::consts::PI;
    let mut m = Model::new();
    let plate = fixtures::cuboid(&mut m, [-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]);
    let pin = fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0, 0.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        3.0,
    )
    .solid;
    let solid = boolean(&mut m, BoolKind::Cut, plate, pin).expect("the bore")[0];
    let [bore] = laterals(&m, solid)[..] else {
        panic!("one lateral");
    };
    let face = m.face(bore);
    assert!(
        face.inner.len() == 1
            && std::iter::once(&face.outer)
                .chain(&face.inner)
                .all(|l| l.half_edges.len() == 1),
        "the premise: two loops, each one closed rim"
    );
    let rim_vertex =
        |l: &nacre_topo::Loop| m.vertex_point(m.edge(l.half_edges[0].edge).vertices[0]);
    let (lo, hi) = (rim_vertex(&face.outer), rim_vertex(&face.inner[0]));
    assert!(
        (lo.as_array()[0] - hi.as_array()[0]).abs() < 1e-12
            && (lo.as_array()[1] - hi.as_array()[1]).abs() < 1e-12,
        "the premise: both rim vertices at one angle, {lo:?} and {hi:?}"
    );
    let cfg = TessConfig::default();
    let t = tessellate(&m, &cfg).unwrap();
    assert_eq!(crate::non_watertight(&t), 0);
    let n = circle_segments(&cfg, 1.0).expect("within the finest");
    let on_lateral: HashSet<_> = t.by_face[&bore]
        .iter()
        .flat_map(|&th| t.triangles.get(th).vertices)
        .collect();
    assert_eq!(
        on_lateral.len(),
        2 * n,
        "the rims' samples and nothing else"
    );
    let want = 2.0 * pi;
    let area = face_area(&t, bore);
    assert!((area - want).abs() < 1e-3 * want, "{area} vs {want}");
}

/// **Two whole rims are cut at their vertices only when the vertices share an angle.** The
/// cut between them is a ruling only then; a vertex turned off `θ = 0` would make it a chord
/// through the solid, and the joined ring's consecutive pairs are where the interior budget does
/// not look. No producer builds that today, so the plain cylinder's sampled rims stand in: one
/// rim's first sample swapped for a point a tenth of a radian round.
#[test]
fn whole_rims_are_cut_at_their_vertices_only_on_one_generator() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 4.0);
    let [fh] = laterals(&m, m.live_solids()[0])[..] else {
        panic!("one lateral");
    };
    let face = m.face(fh);
    let Some(c) = m.surface_cache(face.surface).cylinder() else {
        panic!("a cylinder");
    };
    let mut pre = Tessellation::default();
    sample_live_edges(&mut pre, &m, &TessConfig::default(), &m.reachable());
    assert!(
        whole_rims_cut(&pre, &m, face, c).is_some(),
        "the producer's rims: one generator"
    );
    let rim = face.outer.half_edges[0].edge;
    let first = pre.by_edge[&rim][0];
    let p = pre.vertices.get(first).pos;
    let (s, co) = 0.1f64.sin_cos();
    let turned = pre.vertices.push(TessVertex {
        pos: Point3::from_array([
            p.as_array()[0] * co - p.as_array()[1] * s,
            p.as_array()[0] * s + p.as_array()[1] * co,
            p.as_array()[2],
        ]),
        origin: pre.vertices.get(first).origin,
    });
    pre.by_edge.get_mut(&rim).expect("the rim's polyline")[0] = turned;
    assert!(
        whole_rims_cut(&pre, &m, face, c).is_none(),
        "a vertex turned off the other's angle goes to the generator"
    );
}

/// **With a hole beside them, two whole rims are cut by the generator, not at their vertices.**
///
/// The windowed boss with its window on the rims' vertices and off them: three loops, so
/// [`cut_seamless_bands`]'s first rule does not apply — where the window covers `θ = 0`, a cut at
/// the rims' own vertices would run through it. The generator steps around the window.
#[test]
fn a_seamless_lateral_with_a_window_is_cut_beside_it() {
    use nacre_ops::fixtures;
    let pi = std::f64::consts::PI;
    for seam_x in [1.0, -1.0] {
        let mut m = Model::new();
        let boss = fixtures::windowed_boss(&mut m, 0.6, seam_x);
        let [new] = laterals(&m, boss)[..] else {
            panic!("one lateral");
        };
        assert_eq!(m.face(new).inner.len(), 2, "seam {seam_x}: rim and window");
        // The premise: the rims' vertices stand at `x = seam_x` — inside the window's span
        // (`x ≥ 0.5`, `|y| < 0.6`) for `+1`, opposite it for `−1`.
        for l in std::iter::once(&m.face(new).outer).chain(&m.face(new).inner) {
            if let [he] = l.half_edges[..] {
                let p = m.vertex_point(m.edge(he.edge).vertices[0]);
                assert!(
                    (p.as_array()[0] - seam_x).abs() < 1e-12 && p.as_array()[1].abs() < 1e-12,
                    "seam {seam_x}: a rim's vertex at {p:?}"
                );
            }
        }
        // The generator steps around the window rather than through it.
        let mut pre = Tessellation::default();
        let (_, mut sets) = sample_live_edges(&mut pre, &m, &TessConfig::default(), &m.reachable());
        let face = m.face(new).clone();
        let cuts = cut_seamless_bands(&mut pre, &m, &[(new, &face)], &mut sets);
        let Some(Some(cut)) = cuts.get(&new) else {
            panic!("seam {seam_x}: the lateral is cut");
        };
        assert!(
            cut.holes.is_empty(),
            "seam {seam_x}: the cut crosses no hole"
        );
        let t = tessellate(&m, &TessConfig::default())
            .unwrap_or_else(|e| panic!("seam {seam_x}: {e:?}"));
        assert_eq!(crate::non_watertight(&t), 0, "seam {seam_x}");
        let want = 2.0 * pi * 4.0 - 2.0 * 0.6f64.asin();
        let area = face_area(&t, new);
        assert!(
            (area - want).abs() < 1e-3 * want,
            "seam {seam_x}: {area} vs {want}"
        );
    }
}

/// **A whole rim beside a cut one, with a pierce point on `θ = 0`.** A boss standing on a
/// plate's edge — the cylinder `r = 1` over `z ∈ [0, 4]` fused with the box `y ∈ [0, 2]`,
/// `z ∈ [0, 2]`, whose wall `y = 0` runs through the axis: the lateral below `z = 2` is the `y < 0`
/// half, so its lower rim is a chain with corners at `θ = 0` and `θ = π`, its upper rim whole. A cut
/// that put a sample into the chain at the whole rim's own `θ` would meet that corner.
#[test]
fn a_seamless_lateral_with_a_chain_rim_on_the_seam_is_cut_off_its_corner() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let pi = std::f64::consts::PI;
    let mut m = Model::new();
    let boss = fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        4.0,
    )
    .solid;
    let plate = fixtures::cuboid(&mut m, [-2.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let fused = boolean(&mut m, BoolKind::Fuse, boss, plate).expect("the boss on the edge")[0];
    let [new] = laterals(&m, fused)[..] else {
        panic!("one lateral");
    };
    // The premise: two loops, one a whole rim and the other a chain with a corner at the whole
    // rim's own angle.
    let face = m.face(new);
    assert_eq!(face.inner.len(), 1, "two loops");
    let loops: Vec<_> = std::iter::once(&face.outer).chain(&face.inner).collect();
    let [whole] = loops
        .iter()
        .filter(|l| l.half_edges.len() == 1)
        .collect::<Vec<_>>()[..]
    else {
        panic!("one whole rim");
    };
    let at = m.vertex_point(m.edge(whole.half_edges[0].edge).vertices[0]);
    let chain = loops
        .iter()
        .find(|l| l.half_edges.len() > 1)
        .expect("a chain rim");
    assert!(
        chain.half_edges.iter().any(|he| {
            m.edge(he.edge).vertices.iter().any(|&v| {
                let p = m.vertex_point(v);
                (p.as_array()[0] - at.as_array()[0]).abs() < 1e-12
                    && (p.as_array()[1] - at.as_array()[1]).abs() < 1e-12
            })
        }),
        "a chain corner at the whole rim's angle ({at:?})"
    );
    let t = tessellate(&m, &TessConfig::default()).unwrap();
    assert_eq!(crate::non_watertight(&t), 0);
    let want = 6.0 * pi;
    let area = face_area(&t, new);
    assert!((area - want).abs() < 1e-3 * want, "{area} vs {want}");
}

/// The tube with four windows — `±x`, `±y`, each `|·| < 0.8` across and half a unit tall, at four
/// heights — whose angular spans (`2·asin 0.8` ≈ 106° each, a quarter turn apart) together cover
/// every `θ`, so no generator misses them all.
fn windows_round_a_boss(m: &mut Model) -> Handle<nacre_topo::Solid> {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let mut s = fixtures::cylinder(
        m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        4.0,
    )
    .solid;
    let windows: [([f64; 3], [f64; 3]); 4] = [
        ([0.5, -0.8, 0.5], [2.0, 0.8, 1.0]),
        ([-0.8, 0.5, 1.3], [0.8, 2.0, 1.8]),
        ([-2.0, -0.8, 2.1], [-0.5, 0.8, 2.6]),
        ([-0.8, -2.0, 2.9], [0.8, -0.5, 3.4]),
    ];
    for (lo, hi) in windows {
        let w = fixtures::cuboid(m, lo, hi);
        let out = boolean(m, BoolKind::Cut, s, w).expect("a window");
        assert_eq!(out.len(), 1, "a window leaves one body");
        s = out[0];
    }
    s
}

/// **Windows that cover every angle between them are cut through.** [`windows_round_a_boss`]:
/// every generator crosses a window, so the cut crosses one — twice, its two runs spliced into the
/// outer ring ([`joined_band`]) — rather than refusing the face, which would fail the whole model's
/// mesh.
#[test]
fn a_seamless_lateral_whose_windows_cover_every_angle_is_cut_through_one() {
    let pi = std::f64::consts::PI;
    let mut m = Model::new();
    let boss = windows_round_a_boss(&mut m);
    let cfg = TessConfig::default();
    let [new] = laterals(&m, boss)[..] else {
        panic!("one lateral");
    };
    assert_eq!(m.face(new).inner.len(), 5, "a rim and four windows");
    // The premise, measured on the model: every angle falls inside some window's span. A window
    // is a loop of more than one edge; its span is the arc between its two extreme corners.
    let spans: Vec<(f64, f64)> = std::iter::once(&m.face(new).outer)
        .chain(&m.face(new).inner)
        .filter(|l| l.half_edges.len() > 1)
        .map(|l| {
            let pts: Vec<_> = l
                .half_edges
                .iter()
                .map(|&he| m.vertex_point(m.he_start(he)))
                .collect();
            let (cx, cy) = pts.iter().fold((0.0, 0.0), |(x, y), p| {
                (x + p.as_array()[0], y + p.as_array()[1])
            });
            let mid = f64::atan2(cy, cx);
            let half = pts
                .iter()
                .map(|p| {
                    let d = p.as_array()[1].atan2(p.as_array()[0]) - mid;
                    d.sin().atan2(d.cos()).abs()
                })
                .fold(0.0, f64::max);
            (mid, half)
        })
        .collect();
    assert_eq!(spans.len(), 4, "four windows");
    for k in 0..360 {
        let th = f64::from(k).to_radians();
        assert!(
            spans.iter().any(|&(mid, half)| {
                let d = th - mid;
                d.sin().atan2(d.cos()).abs() < half
            }),
            "{k}° lies in no window"
        );
    }
    let t = tessellate(&m, &cfg).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(crate::non_watertight(&t), 0);
    let want = 2.0 * pi * 4.0 - 4.0 * 2.0 * 0.8f64.asin() * 0.5;
    let area = face_area(&t, new);
    assert!((area - want).abs() < 1e-3 * want, "{area} vs {want}");
}

/// **A cut through two windows splices both, in order up the generator.** A boss `r = 1`
/// over `z ∈ [0, 4]` with four half-cylinder windows, each `0.5` tall at its own height and a
/// quarter turn from the last (`x > 0`, `y > 0`, `x < 0`, `y < 0`): every angle lies in two of
/// them, so every generator crosses two windows and the cut severs both, joining their runs to the
/// outer ring by their height ([`joined_band`]). Area `8π − 4·(π·0.5)`.
#[test]
fn a_seamless_lateral_cut_through_two_windows_splices_both() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let pi = std::f64::consts::PI;
    let mut m = Model::new();
    let mut s = fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        4.0,
    )
    .solid;
    let windows: [([f64; 3], [f64; 3]); 4] = [
        ([0.0, -2.0, 0.5], [2.0, 2.0, 1.0]),
        ([-2.0, 0.0, 1.3], [2.0, 2.0, 1.8]),
        ([-2.0, -2.0, 2.1], [0.0, 2.0, 2.6]),
        ([-2.0, -2.0, 2.9], [2.0, 0.0, 3.4]),
    ];
    for (lo, hi) in windows {
        let w = fixtures::cuboid(&mut m, lo, hi);
        let out = boolean(&mut m, BoolKind::Cut, s, w).expect("a window");
        assert_eq!(out.len(), 1, "a window leaves one body");
        s = out[0];
    }
    let [new] = laterals(&m, s)[..] else {
        panic!("one lateral");
    };
    assert_eq!(m.face(new).inner.len(), 5, "a rim and four windows");
    let cfg = TessConfig::default();
    let mut pre = Tessellation::default();
    let (_, mut sets) = sample_live_edges(&mut pre, &m, &cfg, &m.reachable());
    let face = m.face(new).clone();
    let cuts = cut_seamless_bands(&mut pre, &m, &[(new, &face)], &mut sets);
    let Some(Some(cut)) = cuts.get(&new) else {
        panic!("the lateral is cut");
    };
    assert_eq!(
        cut.holes.len(),
        2,
        "the premise: the cut crosses two windows"
    );
    let t = tessellate(&m, &cfg).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(crate::non_watertight(&t), 0);
    let want = 8.0 * pi - 4.0 * pi * 0.5;
    let area = face_area(&t, new);
    assert!((area - want).abs() < 1e-3 * want, "{area} vs {want}");
}

/// **A reversed lateral is cut and spliced the same way.** A bore `r = 1` through the plate
/// `[−2, 2]² × [0, 4]`, then four slots from the bore out through the plate's sides — `±x`, `±y`,
/// each `|·| < 0.8` across and half a unit tall, at four heights, the windows of
/// [`windows_round_a_boss`] carried through to the outside. The bore's lateral faces the axis
/// (`Reversed`), its four windows cover every angle, so the generator crosses one and splices it
/// ([`joined_band`]) on a face whose loops run the other way round. Area `8π − 4·2·asin 0.8·0.5`.
#[test]
fn a_reversed_lateral_is_cut_through_a_window_and_spliced() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let pi = std::f64::consts::PI;
    let mut m = Model::new();
    let plate = fixtures::cuboid(&mut m, [-2.0, -2.0, 0.0], [2.0, 2.0, 4.0]);
    let pin = fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0, 0.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        6.0,
    )
    .solid;
    let mut s = boolean(&mut m, BoolKind::Cut, plate, pin).expect("the bore")[0];
    let slots: [([f64; 3], [f64; 3]); 4] = [
        ([0.5, -0.8, 0.5], [3.0, 0.8, 1.0]),
        ([-0.8, 0.5, 1.3], [0.8, 3.0, 1.8]),
        ([-3.0, -0.8, 2.1], [-0.5, 0.8, 2.6]),
        ([-0.8, -3.0, 2.9], [0.8, -0.5, 3.4]),
    ];
    for (lo, hi) in slots {
        let w = fixtures::cuboid(&mut m, lo, hi);
        let out = boolean(&mut m, BoolKind::Cut, s, w).expect("a slot");
        assert_eq!(out.len(), 1, "a slot leaves one body");
        s = out[0];
    }
    let [bore] = laterals(&m, s)[..] else {
        panic!("one lateral");
    };
    // The premise: a reversed lateral with a rim and four windows, cut through one of them.
    assert_eq!(
        m.face(bore).orientation,
        nacre_topo::Orientation::Reversed,
        "the bore faces its axis"
    );
    assert_eq!(m.face(bore).inner.len(), 5, "a rim and four windows");
    let cfg = TessConfig::default();
    let mut pre = Tessellation::default();
    let (_, mut sets) = sample_live_edges(&mut pre, &m, &cfg, &m.reachable());
    let face = m.face(bore).clone();
    let cuts = cut_seamless_bands(&mut pre, &m, &[(bore, &face)], &mut sets);
    let Some(Some(cut)) = cuts.get(&bore) else {
        panic!("the lateral is cut");
    };
    assert_eq!(
        cut.holes.len(),
        1,
        "the premise: the cut crosses one window"
    );
    let t = tessellate(&m, &cfg).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(crate::non_watertight(&t), 0);
    let want = 2.0 * pi * 4.0 - 4.0 * 2.0 * 0.8f64.asin() * 0.5;
    let area = face_area(&t, bore);
    assert!((area - want).abs() < 1e-3 * want, "{area} vs {want}");
}

/// **A cut on a whole rim's closing step goes at the end of its polyline.** A closed edge's
/// polyline does not repeat its first sample, so the ring of a loop that is one closed edge closes
/// at the place one past its last. The plain cylinder, cut at the middle of its first rim's closing
/// step — where the generator can land when every candidate is as clear as the next. The other rim, walked against its edge, meets that generator on its
/// polyline's last step back to the first too — the same append, reached from the other side.
#[test]
fn a_band_cut_on_a_closed_rims_closing_step_appends_to_its_polyline() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 4.0);
    let [fh] = laterals(&m, m.live_solids()[0])[..] else {
        panic!("one lateral");
    };
    let cfg = TessConfig::default();
    let mut t = Tessellation::default();
    let reach = m.reachable();
    sample_live_edges(&mut t, &m, &cfg, &reach);
    let face = m.face(fh).clone();
    let Some(cyl) = m.surface_cache(face.surface).cylinder() else {
        panic!("a lateral");
    };
    let traced: Vec<_> = std::iter::once(&face.outer)
        .chain(&face.inner)
        .map(|lp| traced_ring(&t, &m, lp))
        .collect();
    assert_eq!(
        traced[0].1.map(|c| c.at),
        Some(t.by_edge[&face.outer.half_edges[0].edge].len()),
        "the premise: it closes one past its last sample"
    );
    let turns: Vec<_> = traced
        .iter()
        .map(|(r, _)| unwrapped_thetas(&t, cyl, &r.iter().map(|p| p.handle).collect::<Vec<_>>()))
        .collect();
    let (p, q) = *ring_steps(&turns[0]).last().unwrap();
    let rim = face.outer.half_edges[0].edge;
    let other = face.inner[0].half_edges[0].edge;
    assert!(
        !face.inner[0].half_edges[0].forward,
        "the premise: the other rim is walked against its edge"
    );
    let before = [t.by_edge[&rim].len(), t.by_edge[&other].len()];
    let cut = band_cut(&mut t, &m, cyl, &traced, &turns, [0, 1], (p + q) / 2.0)
        .expect("a cut on the closing step");
    assert_eq!(t.by_edge[&rim].len(), before[0] + 1);
    assert_eq!(*t.by_edge[&rim].last().unwrap(), cut.rims[0], "appended");
    assert_eq!(t.by_edge[&other].len(), before[1] + 1);
    assert_eq!(
        *t.by_edge[&other].last().unwrap(),
        cut.rims[1],
        "appended on the other rim"
    );
}

/// **Every step of a loop runs between two consecutive places of the edge it is credited to, and a
/// sample put there stands between its two ends** — a closed edge in a loop with others included,
/// walked with it and against it. The loop is a disk's rim with a wedge through the disk touching
/// it at its one vertex: each cap of the union is bounded so, one walking the rim backward.
#[test]
fn a_closed_edge_in_a_loop_is_walked_back_to_its_vertex() {
    let mut m = Model::new();
    let wedge = [[1.0, 0.0], [0.5, 0.2], [0.5, -0.2]];
    nacre_ops::fixtures::wedge_on_a_rim(&mut m, wedge, -1.0, 4.0);
    let mut t = Tessellation::default();
    let reach = m.reachable();
    sample_live_edges(&mut t, &m, &TessConfig::default(), &reach);
    let mut walks = HashSet::new();
    for &fh in &reach.faces {
        for lp in loops_of(m.face(fh)) {
            let closed = |he: &nacre_topo::HalfEdge| {
                let [a, b] = m.edge(he.edge).vertices;
                a == b
            };
            if lp.half_edges.len() > 1 {
                walks.extend(
                    lp.half_edges
                        .iter()
                        .filter(|h| closed(h))
                        .map(|h| h.forward),
                );
            }
            let (ring, closing) = traced_ring(&t, &m, lp);
            for (k, from) in ring.iter().enumerate() {
                let step = arriving(&ring, closing, k);
                let poly = &t.by_edge[&step.edge];
                assert_eq!(walked(poly, step.at), step.handle);
                let before = if step.forward {
                    step.at - 1
                } else {
                    step.at + 1
                };
                assert_eq!(
                    walked(poly, before),
                    from.handle,
                    "arriving at {} of {poly:?}",
                    step.at
                );
                assert_eq!(between(step), before.max(step.at));
            }
        }
    }
    assert_eq!(walks.len(), 2, "the premise: such a loop, walked both ways");
}

/// **A diagonal another face has drawn is parted, and only that.** A square of two triangles whose
/// diagonal is already drawn becomes four about its middle, wound as they were; a second face over
/// the same corners finds its own diagonal free and records it; and a side of the ring is never
/// parted, drawn or not.
#[test]
fn a_drawn_diagonal_is_parted_at_its_middle() {
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    // Four mesh vertices to name the corners by; where they are is not read.
    let t = tessellate(&cube([0.0; 3], [1.0; 3]), &TessConfig::default()).unwrap();
    let handles: Vec<_> = t.vertices.iter().map(|(h, _)| h).take(4).collect();
    let rings = [vec![0, 1, 2, 3]];
    let sides = (0..4).map(|k| segment(handles[k], handles[(k + 1) % 4]));
    let mut drawn = Drawn(sides.collect());
    let start = vec![[0, 1, 2], [0, 2, 3]];

    let (mut uv, mut tris) = (square.to_vec(), start.clone());
    part_drawn(&mut uv, &handles, &rings, &mut tris, &mut drawn);
    assert_eq!((uv.len(), &tris), (4, &start), "free: recorded, not parted");
    assert!(drawn.0.contains(&segment(handles[2], handles[0])));

    part_drawn(&mut uv, &handles, &rings, &mut tris, &mut drawn);
    assert_eq!(uv[4..], [[0.5, 0.5]]);
    assert_eq!(tris.len(), 4);
    for tri in &tris {
        let [a, b, c] = tri.map(|i| uv[i]);
        let twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        assert_eq!(twice, 0.5, "{tri:?} is a quarter, wound as the square");
        assert!(tri.contains(&4), "{tri:?}");
    }

    let (mut uv, mut tris) = (square.to_vec(), vec![[0, 1, 3], [1, 2, 3]]);
    part_drawn(&mut uv, &handles, &rings, &mut tris, &mut drawn);
    assert_eq!(uv.len(), 4, "the other diagonal is no one's");
}

/// **What stands drawn before any face is an edge of one chord and a band's cut**: the segments from
/// the first rim to each hole, past it and on, and none across a hole.
#[test]
fn a_bands_cut_stands_drawn_before_any_face() {
    let mut t = tessellate(&cube([0.0; 3], [1.0; 3]), &TessConfig::default()).unwrap();
    let h: Vec<_> = t.vertices.iter().map(|(h, _)| h).take(6).collect();
    let face = *t.by_face.keys().next().expect("a face");
    t.by_edge.clear();
    let cut = Cut {
        rims: [h[0], h[5]],
        holes: vec![[h[1], h[2]], [h[3], h[4]]],
        arcs: Vec::new(),
    };
    let along = [[0, 1], [2, 3], [4, 5]].map(|[a, b]| segment(h[a], h[b]));
    let drawn = Drawn::new(&t, &HashMap::from([(face, Some(cut))]));
    assert_eq!(drawn.0, HashSet::from(along));

    let mut edges = tessellate(&cube([0.0; 3], [1.0; 3]), &TessConfig::default())
        .unwrap()
        .by_edge;
    let count = edges.len();
    let first = *edges.keys().next().expect("an edge");
    edges.insert(first, vec![h[0], h[1], h[2]]);
    t.by_edge = edges;
    let drawn = Drawn::new(&t, &HashMap::new());
    assert_eq!(
        drawn.0.len(),
        count - 1,
        "a polyline of two chords is not one"
    );
}

/// **A ruling's step is never a candidate, whatever its ends' angles.** The edge says what a
/// step is: a ruling on a tilted axis can have ends whose `f64` angles differ by an ulp, and its
/// middle would stand as a candidate the cut then refuses (`band_cut` crosses only arcs). Synthetic
/// turns as [`a_band_generator_keeps_out_of_holes_and_passes_each_rim_once`]: with the hole on
/// `[−100°, 100°]` the generator is the middle of the step from 100° — and with that step a ruling,
/// the next one.
#[test]
fn a_band_generator_takes_no_rulings_step() {
    let deg = |d: f64| d.to_radians();
    let up: Vec<f64> = (0..36).map(|k| deg(10.0 * f64::from(k))).collect();
    let down: Vec<f64> = (0..36).map(|k| deg(360.0 - 10.0 * f64::from(k))).collect();
    let turns = vec![(up, 1), (down, -1), (vec![deg(-100.0), deg(100.0)], 0)];
    let at = |arc: &dyn Fn(usize) -> bool| {
        band_generator(&turns, [0, 1], arc)
            .expect("a generator")
            .to_degrees()
            .rem_euclid(360.0)
    };
    assert!(
        (at(&|_| true) - 105.0).abs() < 1e-9,
        "the premise: the step from 100°"
    );
    assert!(
        (at(&|k| k != 10) - 115.0).abs() < 1e-9,
        "the step from 100° is a ruling"
    );
}

/// **The generator crosses the fewest holes it can, and none it cannot splice.** Synthetic
/// turns, as [`a_band_generator_keeps_out_of_holes_and_passes_each_rim_once`]: two holes whose
/// spans overlap and together cover the circle — every generator crosses one, and the cut must
/// cross exactly one, twice, though the first candidate (5°) lies where both overlap and every
/// candidate stands 5° from its nearest sample; and a hole that folds back over the whole circle,
/// which every
/// generator crosses four times — no cut, because severing it so would leave more than one outer
/// polygon.
#[test]
fn a_band_generator_crosses_the_fewest_holes_and_never_one_four_times() {
    let deg = |d: f64| d.to_radians();
    let up: Vec<f64> = (0..36).map(|k| deg(10.0 * f64::from(k))).collect();
    let down: Vec<f64> = (0..36).map(|k| deg(360.0 - 10.0 * f64::from(k))).collect();
    let covering = vec![
        (up.clone(), 1),
        (down.clone(), -1),
        (vec![deg(-100.0), deg(100.0)], 0),
        (vec![deg(-10.0), deg(270.0)], 0),
    ];
    let c = band_generator(&covering, [0, 1], |_| true).expect("a generator through one hole");
    let c = c.to_degrees().rem_euclid(360.0);
    // The holes' spans, read off the fixture: −100°..100° and −10°..270°.
    let in_first = !(100.0..260.0).contains(&c);
    let in_second = !(270.0..350.0).contains(&c);
    assert!(
        in_first != in_second,
        "the generator {c}° crosses both holes or neither"
    );
    let folded = vec![
        (up, 1),
        (down, -1),
        (vec![deg(1.0), deg(359.0), deg(3.0), deg(357.0)], 0),
    ];
    assert_eq!(band_generator(&folded, [0, 1], |_| true), None);
}

/// **`tessellate_solids` meshes the solids given and nothing else — and each of their faces
/// exactly as the whole mesh does.** An application's model holds solids it does not show, and
/// meshing them is paid on every run. A box and a cylinder: meshing the cylinder alone gives
/// the cylinder's faces only, each with the same triangles (count and corner coordinates) as in
/// the mesh of everything, and no vertex of the box; meshing both is the whole mesh.
#[test]
fn a_mesh_of_chosen_solids_holds_theirs_as_the_whole_mesh_does() {
    let mut m = Model::new();
    let boxed = nacre_ops::fixtures::cuboid(&mut m, [5.0; 3], [6.0; 3]);
    let cyl = nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0; 3]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        2.0,
    )
    .solid;
    let cfg = TessConfig::default();
    let whole = tessellate(&m, &cfg).unwrap();
    let alone = tessellate_solids(&m, &[cyl], &cfg).unwrap();

    let faces_of = |s: Handle<Solid>| -> HashSet<Handle<Face>> {
        m.shell(m.solid(s).outer).faces.iter().copied().collect()
    };
    let meshed: HashSet<Handle<Face>> = alone.by_face.keys().copied().collect();
    assert_eq!(
        meshed,
        faces_of(cyl),
        "only the chosen solid's faces are meshed"
    );
    let corners = |t: &Tessellation, f: &Handle<Face>| -> Vec<[u64; 3]> {
        let mut c: Vec<[u64; 3]> = t.by_face[f]
            .iter()
            .flat_map(|&th| t.triangles.get(th).vertices)
            .map(|vh| t.vertices.get(vh).pos.as_array().map(f64::to_bits))
            .collect();
        c.sort();
        c
    };
    for f in &meshed {
        assert_eq!(alone.by_face[f].len(), whole.by_face[f].len(), "{f:?}");
        assert_eq!(corners(&alone, f), corners(&whole, f), "{f:?}");
    }

    let both = tessellate_solids(&m, &[boxed, cyl], &cfg).unwrap();
    assert_eq!(both.triangles.len(), whole.triangles.len());

    assert!(
        (alone.vertices.iter()).all(|(_, v)| v.pos.as_array().iter().all(|&c| c <= 2.0)),
        "a corner of the box is in the mesh"
    );
}

/// **A solid whose cap's chords cross is meshed alone as in the whole mesh**, beside one that needs
/// more rounds ([`finish_polylines`]): the playground's hole fused with a column just above the
/// disk, and far off a bore near-concentric with its disk, `1e-6` from its rim all the way round.
/// The columns each asks for go on its own laterals only, so a round the other needs lays the same
/// samples again — each face has the same triangles, corner for corner, alone and together. And the
/// mesh holds only the last round's samples: every vertex it holds is a triangle's corner.
#[test]
fn a_mesh_of_solids_whose_chords_cross_holds_theirs_as_the_whole_mesh_does() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let mut m = Model::new();
    let disk = fixtures::cylinder(&mut m, Point3::origin(), z, 10.0, 2.0).solid;
    let column = fixtures::cylinder(
        &mut m,
        Point3::from_array([3.0, 4.0, -1.0]),
        z,
        4.9995,
        3.01,
    )
    .solid;
    let [fused] = boolean(&mut m, BoolKind::Fuse, disk, column).expect("the column fuses")[..]
    else {
        panic!("one solid");
    };
    let far = fixtures::cylinder(&mut m, Point3::from_array([100.0, 0.0, 0.0]), z, 1.0, 2.0).solid;
    let bore = fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([100.0000006, 0.0000008, -1.0]),
        z,
        Vector3::from_array([0.6, 0.8, 0.0]),
        0.999998,
        4.0,
    )
    .solid;
    boolean(&mut m, BoolKind::Cut, far, bore).expect("the bore cuts");

    let cfg = TessConfig::default();
    let whole = tessellate(&m, &cfg).unwrap();
    let alone = tessellate_solids(&m, &[fused], &cfg).unwrap();
    let corners = |t: &Tessellation, f: &Handle<Face>| -> Vec<[u64; 3]> {
        let mut c: Vec<[u64; 3]> = t.by_face[f]
            .iter()
            .flat_map(|&th| t.triangles.get(th).vertices)
            .map(|vh| t.vertices.get(vh).pos.as_array().map(f64::to_bits))
            .collect();
        c.sort();
        c
    };
    assert!(!alone.by_face.is_empty());
    for f in alone.by_face.keys() {
        assert_eq!(corners(&alone, f), corners(&whole, f), "{f:?}");
    }
    for t in [&whole, &alone] {
        let used: HashSet<Handle<TessVertex>> = t
            .triangles
            .iter()
            .flat_map(|(_, tri)| tri.vertices)
            .collect();
        assert_eq!(used.len(), t.vertices.len(), "a vertex no triangle uses");
    }
}

/// **A chart is asked once** ([`polygon::Asked`]): a face whose boundary does not move has its
/// boundary scanned once in a whole mesh, however often the mesh is drawn. So a bored disk is
/// asked once a face, alone and beside a model drawn twice: a pipe's piece inside a rod, its bore
/// `1e-3` from its side, whose curves on the rod's lateral come nearer each other than a chord sags
/// and are cut finer once that lateral is drawn.
#[test]
fn a_face_no_round_moves_is_asked_once() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let redrawn = |m: &mut Model| {
        let pipe = fixtures::cylinder(m, Point3::origin(), z, 2.0, 20.0).solid;
        let bore = fixtures::cylinder(m, Point3::from_array([0.999, 0.0, -1.0]), z, 1.0, 22.0);
        let pipe = boolean(m, BoolKind::Cut, pipe, bore.solid).expect("the bore cuts")[0];
        let x = Vector3::from_array([1.0, 0.0, 0.0]);
        let rod = fixtures::cylinder(m, Point3::from_array([-15.0, 0.0, 0.0]), x, 5.0, 30.0).solid;
        boolean(m, BoolKind::Common, pipe, rod).expect("the pipe's piece");
    };
    let bored = |m: &mut Model| {
        let disk = fixtures::cylinder(m, Point3::from_array([100.0, 0.0, 0.0]), z, 10.0, 2.0).solid;
        let bore = fixtures::cylinder(m, Point3::from_array([101.0, 0.0, -1.0]), z, 4.0, 4.0).solid;
        boolean(m, BoolKind::Cut, disk, bore).expect("the bore cuts");
    };
    let cfg = TessConfig::default();
    let asks = |m: &Model| {
        let before = polygon::self_touch_runs();
        tessellate(m, &cfg).expect("it meshes");
        polygon::self_touch_runs() - before
    };
    let faces = |m: &Model| m.reachable().faces.len();

    let mut disk = Model::new();
    bored(&mut disk);
    assert_eq!(asks(&disk), faces(&disk), "the bored disk alone");
    let mut pipe = Model::new();
    redrawn(&mut pipe);
    let theirs = asks(&pipe);
    assert!(
        theirs > faces(&pipe),
        "no face was asked again: {theirs} asks, {} faces",
        faces(&pipe)
    );
    let mut both = Model::new();
    redrawn(&mut both);
    bored(&mut both);
    assert_eq!(asks(&both) - theirs, faces(&disk), "the bored disk beside");
}

/// **Every corner carries its face's outward normal — so a cylinder is round and its rims are
/// sharp** ([`Tessellation::corner_normals`]). Without normals a viewer shades
/// each facet flat (a cylinder reads as bands) or averages a shared vertex's — and the mesh shares
/// every rim point between cap and side, so the rim would be rounded off. Checked at every corner of
/// a boss and of a bored plate, against what the triangle's face says:
///
/// * on the lateral, the radial direction at that point (away from the axis on the boss, toward it
///   in the bore, where the material is outside the wall);
/// * on a plane face, the world axis that leaves the material there (the caps, and the plate's four
///   sides);
/// * some rim vertex is one vertex with two normals — the cap's and the side's.
///
/// A triangle's own plane is not enough: at a vertex it is off the radius by half a segment.
#[test]
fn corner_normals_round_a_cylinder_and_keep_its_rims_sharp() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let boss = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    let mut plate = Model::new();
    let block = fixtures::cuboid(&mut plate, [-2.0, -2.0, 0.0], [2.0, 2.0, 2.0]);
    let pin = fixtures::cylinder(
        &mut plate,
        Point3::from_array([0.0, 0.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        4.0,
    )
    .solid;
    boolean(&mut plate, BoolKind::Cut, block, pin).expect("the bore");

    // The planes a triangle can lie in: the coordinate it holds, its value, the way out.
    let planes = [
        (0, -2.0, -1.0),
        (0, 2.0, 1.0),
        (1, -2.0, -1.0),
        (1, 2.0, 1.0),
        (2, 0.0, -1.0),
        (2, 2.0, 1.0),
    ];
    for (model, outward, plane_faces) in [(&boss, 1.0, 2), (&plate, -1.0, 6)] {
        let t = tessellate(model, &TessConfig::default()).unwrap();
        let mut at_vertex: HashMap<Handle<TessVertex>, Vec<Vector3>> = HashMap::new();
        let (mut laterals, mut flats) = (HashSet::new(), HashSet::new());
        for (th, tri) in t.triangles.iter() {
            let p = tri.vertices.map(|vh| t.vertices.get(vh).pos.as_array());
            let on_lateral = model
                .surface_cache(model.face(tri.face).surface)
                .cylinder()
                .is_some();
            let flat = planes
                .iter()
                .find(|&&(axis, at, _)| p.iter().all(|c| c[axis] == at));
            if on_lateral {
                laterals.insert(tri.face);
            } else {
                flats.insert(tri.face);
            }
            for (k, normal) in t.corner_normals(model, th).into_iter().enumerate() {
                let want = if on_lateral {
                    let r = (p[k][0] * p[k][0] + p[k][1] * p[k][1]).sqrt();
                    [outward * p[k][0] / r, outward * p[k][1] / r, 0.0]
                } else {
                    let &(axis, _, out) = flat.expect("a plane triangle lies in a known plane");
                    let mut want = [0.0; 3];
                    want[axis] = out;
                    want
                };
                let off = (normal - Vector3::from_array(want)).norm();
                assert!(
                    off < 1e-12,
                    "corner {k} at {:?}: {normal:?}, want {want:?}",
                    p[k]
                );
                at_vertex.entry(tri.vertices[k]).or_default().push(normal);
            }
        }
        assert_eq!((laterals.len(), flats.len()), (1, plane_faces));
        // On the circle: a corner of the plate has an upright normal and a level one too.
        let sharp = at_vertex.iter().any(|(&v, normals)| {
            let [x, y, _] = t.vertices.get(v).pos.as_array();
            let upright = |n: &Vector3| n.as_array()[2].abs();
            (x * x + y * y - 1.0).abs() < 1e-9
                && normals.iter().any(|n| upright(n) > 1.0 - 1e-12)
                && normals.iter().any(|n| upright(n) < 1e-9)
        });
        assert!(
            sharp,
            "no rim vertex has both the cap's normal and the side's"
        );
    }
}

/// **A triangle turned over, or missing, leaves its three sides unopposed.** Turned over, they are
/// run twice one way and never the other, and the undirected count stays at two each.
#[test]
fn a_triangle_turned_over_or_missing_leaves_its_sides_unopposed() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    let mesh = || tessellate(&m, &TessConfig::default()).unwrap();
    let with_first = |first: fn(TessTriangle) -> Option<TessTriangle>| {
        let mut t = mesh();
        t.triangles = Store::new();
        for (i, (_, &tri)) in mesh().triangles.iter().enumerate() {
            if let Some(tri) = if i == 0 { first(tri) } else { Some(tri) } {
                t.triangles.push(tri);
            }
        }
        (crate::non_watertight(&t), crate::unopposed_sides(&t))
    };
    let over = |tri: TessTriangle| {
        let [a, b, c] = tri.vertices;
        Some(TessTriangle {
            vertices: [a, c, b],
            ..tri
        })
    };
    assert_eq!(with_first(Some), (0, 0));
    assert_eq!(with_first(over), (0, 3));
    assert_eq!(with_first(|_| None), (3, 3));
}

/// **A corner where its face names no direction takes the triangle's own** — a point on a cylinder's
/// axis, which no mesh here has, so one is planted: two points of the bottom rim and the axis
/// two above it, a triangle whose plane is neither level nor upright. The other two corners keep
/// the radius. A triangle of no area has no plane, and that corner looks along `+z`.
#[test]
fn a_corner_on_the_axis_takes_the_triangles_own_normal() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0, 2.0);
    let mut t = tessellate(&m, &TessConfig::default()).unwrap();
    let lateral = *t
        .by_face
        .keys()
        .find(|&&f| m.surface_cache(m.face(f).surface).cylinder().is_some())
        .expect("a lateral");
    let mut vertex = |p: [f64; 3]| {
        t.vertices.push(TessVertex {
            pos: Point3::from_array(p),
            origin: TessOrigin::OnFace {
                face: lateral,
                uv: [0.0; 2],
            },
        })
    };
    let [x, y, axis] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]].map(&mut vertex);
    let mut normals = |vertices| {
        let th = t.triangles.push(TessTriangle {
            vertices,
            face: lateral,
        });
        t.corner_normals(&m, th).map(|n| n.as_array())
    };
    let [at_x, at_y, on_axis] = normals([x, y, axis]);
    assert_eq!((at_x, at_y), ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    assert!(
        (0..3).all(|i| (on_axis[i] - [2.0, 2.0, 1.0][i] / 3.0).abs() < 1e-15),
        "{on_axis:?}"
    );
    assert_eq!(normals([x, x, axis])[2], [0.0, 0.0, 1.0]);
}

/// `s` turned by `deg` degrees about the world `axis` through the origin.
fn rotate_solid(
    m: &mut Model,
    s: Handle<Solid>,
    axis: nacre_exact::Axis,
    deg: i128,
) -> Handle<Solid> {
    use nacre_exact::{Angle, Isometry, Rat, Rotation};
    use nacre_ops::{OpOutput, Operation, apply};
    let isometry = Isometry::rotation(Rotation {
        axis,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
    });
    match apply(m, &Operation::Transform { solid: s, isometry }).expect("a turn") {
        OpOutput::Transform { solid } => solid,
        other => panic!("{other:?}"),
    }
}

/// **A ruling broken part way lays a lattice row at its break — one row, however many breaks.**
///
/// A D-shaped cylinder (its flat at `x = 0.5`) with a box fused on the flat's plane up to `z = 1`:
/// the lateral's ruling at 60° changes neighbour there, so its boundary has a point on no circle,
/// and its only circles are its two rims — the lattice's lowest and highest stations, which it does
/// not lay. Without a row at the break the chart offers nothing, and an interior edge from the
/// break leaves the angular budget (`OverBudget`). Then the box is widened to break the ruling at
/// −60° too, and a notch is cut whose floor `z = 1` crosses the lateral in an arc: two breaks on one
/// plane, and a break and that plane's arc, are one height, read from that plane
/// ([`ruling_break_place`]) — each break's own axial coordinate is one ulp off the other's at 37°
/// and 23°, two rows.
///
/// Turned, the mesh is given as many lattice points; its triangle count is not compared, because
/// the edge sampler cuts one 240° arc into 121 chords flat and 120 turned.
#[test]
fn a_ruling_broken_part_way_lays_a_row_at_its_vertex() {
    use nacre_exact::Axis;
    use nacre_ops::{BoolKind, boolean, fixtures};
    let cfg = TessConfig::default();
    for (name, y_min, notched) in [
        ("one ruling", 0.0, false),
        ("both rulings", -2.0, false),
        ("a ruling and an arc", 0.0, true),
    ] {
        let mut minted = Vec::new();
        for tilted in [false, true] {
            let mut m = Model::new();
            let z = Vector3::from_array([0.0, 0.0, 1.0]);
            let seam = Vector3::from_array([-1.0, 0.0, 0.0]);
            let c = fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 1.0, 2.0).solid;
            let flat = fixtures::cuboid(&mut m, [0.5, -3.0, -1.0], [3.0, 3.0, 3.0]);
            let mut d = boolean(&mut m, BoolKind::Cut, c, flat).expect("the D")[0];
            if notched {
                let notch = fixtures::cuboid(&mut m, [-3.0, -3.0, 1.0], [-0.5, 3.0, 3.0]);
                d = boolean(&mut m, BoolKind::Cut, d, notch).expect("the notch")[0];
            }
            let b = fixtures::cuboid(&mut m, [0.5, y_min, -1.0], [3.0, 2.0, 1.0]);
            let mut s = boolean(&mut m, BoolKind::Fuse, d, b).expect("the fuse")[0];
            if tilted {
                s = rotate_solid(&mut m, s, Axis::X, 37);
                s = rotate_solid(&mut m, s, Axis::Y, 23);
            }
            let t =
                tessellate(&m, &cfg).unwrap_or_else(|e| panic!("{name} tilted={tilted}: {e:?}"));
            let leaning = leaning_laterals(&m, &t, cfg.max_angle_deg);
            assert!(leaning.is_empty(), "{name} tilted={tilted}: {leaning:?}");
            let lateral = m
                .shell(m.solid(s).outer)
                .faces
                .iter()
                .copied()
                .find(|&f| {
                    matches!(
                        m.surface(m.face(f).surface),
                        nacre_topo::Surface::Cylinder { .. }
                    )
                })
                .expect("one lateral");
            let chart = chart_of(&t, &m, &cfg, lateral);
            // The rims are the extreme `u`; every boundary point between them is a break or on the
            // notch's arc.
            let (lo, hi) = chart.uv.iter().fold((f64::MAX, f64::MIN), |(lo, hi), p| {
                (lo.min(p[0]), hi.max(p[0]))
            });
            let mut breaks: Vec<f64> = chart
                .uv
                .iter()
                .map(|p| p[0])
                .filter(|&u| lo < u && u < hi)
                .collect();
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            assert_eq!(breaks.len(), 1, "{name} tilted={tilted}: breaks {breaks:?}");
            assert!(!chart.interior.is_empty(), "{name} tilted={tilted}");
            assert!(
                chart.interior.iter().all(|p| p[0] == breaks[0]),
                "{name} tilted={tilted}: a lattice point off the break's row"
            );
            minted.push(
                t.vertices
                    .iter()
                    .filter(|(_, v)| matches!(v.origin, TessOrigin::OnFace { .. }))
                    .count(),
            );
        }
        assert_eq!(
            minted[0], minted[1],
            "{name}: turning it changed the lattice"
        );
    }
}

/// **A lattice point on the boundary never enters the mesh — so no lateral triangle leans off
/// its surface.**
///
/// The chart's lattice lays rows at the heights of the circles a lateral crosses, so part of every
/// row lies on the face's own arcs, and the exact predicates drop those points as on the boundary —
/// only if the two agree to the bit. Two shapes are where they can disagree:
///
/// * **A tilted axis**: a circle's place read off the curve and off a point on it differ by ulps.
///   Read off a point, a window through a boss and a lateral cut at both rims, turned 37° and
///   23°, would mesh with 2, 8 and 50 slivers leaning more than 25° — the worst lying in a cap
///   plane, 90° off (none untilted). A circle's points stand at the circle's own place
///   ([`station`]), which shows here as the tilted mesh having exactly the untilted triangle count.
/// * **A ruling on a lattice column**: a box wall at `x = 0.5` against `r = 1` meets the lateral
///   at 30°, the 2° lattice's fifteenth column; without the withholding the census's
///   `bothrims … slab` rows would carry ten slivers each, leaning 30° to 34°. Not one number
///   computed twice, so it cannot be computed once: the chart withholds the column within
///   `ON_RULING` of a rising boundary step. Kept here although the census asserts the same,
///   because the census is a gate-only binary and this runs with every `cargo test`.
#[test]
fn a_lattice_point_on_the_boundary_never_enters_the_mesh() {
    use nacre_exact::Axis;
    use nacre_ops::{BoolKind, boolean, fixtures};
    let cfg = TessConfig::default();
    // (lateral triangles, after checking that none leans)
    let lateral_mesh = |m: &Model, name: &str| -> usize {
        let t = tessellate(m, &cfg).expect("a mesh");
        let leaning = leaning_laterals(m, &t, cfg.max_angle_deg);
        assert!(leaning.is_empty(), "{name}: {leaning:?}");
        t.triangles
            .iter()
            .filter(|(_, tri)| {
                matches!(
                    m.surface(m.face(tri.face).surface),
                    nacre_topo::Surface::Cylinder { .. }
                )
            })
            .count()
    };
    type Build = fn(&mut Model) -> Handle<Solid>;
    let shapes: [(&str, Build); 4] = [
        ("a window on the rims' vertex", |m| {
            fixtures::windowed_boss(m, 0.6, 1.0)
        }),
        ("a window off the rims' vertex", |m| {
            fixtures::windowed_boss(m, 0.6, -1.0)
        }),
        ("both rims cut, fused", |m| {
            fixtures::cut_at_both_rims(m, BoolKind::Fuse, -2.0)
        }),
        ("both rims cut, cut", |m| {
            fixtures::cut_at_both_rims(m, BoolKind::Cut, -2.0)
        }),
    ];
    for (name, build) in shapes {
        let mut m = Model::new();
        build(&mut m);
        let untilted = lateral_mesh(&m, name);
        let mut m = Model::new();
        let s = build(&mut m);
        let s = rotate_solid(&mut m, s, Axis::X, 37);
        rotate_solid(&mut m, s, Axis::Y, 23);
        assert_eq!(
            lateral_mesh(&m, name),
            untilted,
            "{name}: turning it changed the lateral's mesh"
        );
    }
    // The census's `bothrims … slab`: the rims' seam toward −ŷ puts the lateral's lattice columns
    // on the 30° of the boxes' walls at `x = 0.5`.
    for built in [BoolKind::Fuse, BoolKind::Cut] {
        let mut m = Model::new();
        let z = Vector3::from_array([0.0, 0.0, 1.0]);
        let seam = Vector3::from_array([0.0, -1.0, 0.0]);
        let c = fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 1.0, 4.0).solid;
        let mut band = c;
        for (lo, hi) in [
            ([0.5, -2.0, -1.0], [3.0, 2.0, 0.5]),
            ([0.5, -2.0, 3.5], [3.0, 2.0, 5.0]),
        ] {
            let bite = fixtures::cuboid(&mut m, lo, hi);
            band = boolean(&mut m, built, band, bite).expect("a bite")[0];
        }
        let slab = fixtures::cuboid(&mut m, [-0.5, -2.0, 1.5], [3.0, 2.0, 2.5]);
        boolean(&mut m, BoolKind::Fuse, band, slab).expect("the slab fuses");
        lateral_mesh(&m, "the census's bothrims slab");
    }
}

/// A mesh of every live solid in `m` that is drawn right: it exists, it is the drawing of its b-rep
/// ([`crate::drawing_faults`]), and it holds the solids' volume up to what the budget lets sampling
/// cut off a curved face. Returns it.
fn drawn_right(m: &Model, name: &str) -> Tessellation {
    drawn_right_at(m, TessConfig::default(), name)
}

/// [`drawn_right`] at a budget.
fn drawn_right_at(m: &Model, cfg: TessConfig, name: &str) -> Tessellation {
    let t = tessellate(m, &cfg).unwrap_or_else(|e| panic!("{name}: the mesher refuses it: {e:?}"));
    let faults = crate::drawing_faults(m, &t, &cfg);
    assert!(faults.is_empty(), "{name}: {faults:?}");
    let mut slack = 0.0;
    for &fh in t.by_face.keys() {
        if let nacre_topo::SurfaceCache::Cylinder { cache: cyl } =
            m.surface_cache(m.face(fh).surface)
        {
            let area = nacre_props::face_props(m, fh).expect("a face's props").area;
            let turn = (cfg.max_angle_deg.to_radians() / 2.0).cos();
            slack += area.abs() * cfg.tol.min(cyl.value().radius() * (1.0 - turn));
        }
    }
    let solids: f64 = m
        .live_solids()
        .iter()
        .map(|&s| {
            nacre_props::mass_props(m, s)
                .expect("a solid's props")
                .volume
        })
        .sum();
    let mesh: f64 = t
        .triangles
        .iter()
        .map(|(_, tri)| {
            let p = tri
                .vertices
                .map(|h| t.vertices.get(h).pos - Point3::origin());
            p[0].dot(p[1].cross(p[2])) / 6.0
        })
        .sum();
    assert!(
        (mesh - solids).abs() <= slack + 1e-9,
        "{name}: mesh volume {mesh}, solids {solids}, slack {slack}"
    );
    t
}

/// How many samples the edge polylines of `m` hold before any chord is cut apart — sampled, and
/// the bands cut (which puts samples into arcs of its own).
fn before_cutting(m: &Model) -> usize {
    let mut t = Tessellation::default();
    let (live, mut sets) = sample_live_edges(&mut t, m, &TessConfig::default(), &m.reachable());
    cut_seamless_bands(&mut t, m, &live, &mut sets);
    t.by_edge.values().map(Vec::len).sum()
}

/// **A boundary nearer another than a chord sags is drawn** ([`samples_behind_chords`]) — **and the
/// θ an arc is cut at stands on every curve of its lateral.** Each of [`shapes_whose_chords_cross`]
/// is a valid solid whose cap the sweep would refuse with the arcs there left uncut.
///
/// Each finished boundary holds more samples than sampling and the band cut laid: the arcs were
/// cut, not the shape spared. And no curve misses a θ another curve of its lateral stands a sample
/// at ([`unshared_columns`]): a fused column's arc on the disk's top is cut where the crossing is,
/// and its top rim must be cut there too. Cut on that arc alone, the band up to a top `0.01` above
/// leans past the budget and the mesh is refused (`OverBudget`) — the cut hole passes that way only
/// because both caps cross at the same θs.
///
/// The two tilted bores are where the two rims' asks must be one number ([`arc_midpoint`]): read
/// off the samples' positions, the first was refused (`SelfTouchingBoundary`, two columns `1e-16`
/// apart); read off their unwrapped places, the second, its rims' ranges a turn apart.
#[test]
fn a_boundary_nearer_than_a_chord_sags_is_drawn() {
    for (name, m) in shapes_whose_chords_cross() {
        let t = drawn_right(&m, name);
        let finished: usize = t.by_edge.values().map(Vec::len).sum();
        assert!(
            finished > before_cutting(&m),
            "{name}: no arc was cut finer"
        );
    }
}

/// **Valid solids whose cap boundaries come nearer each other than a chord sags**, so their
/// chords pass through each other — `1e-8` to `5e-4` apart:
///
/// * the playground's `d: 9.999` hole at `(3, 4)` in a disk of radius 10, its rim `0.0005` from the
///   disk's — cut; fused with a column standing past both caps; and fused with a column whose top
///   stands only `0.01` above the disk;
/// * a hole of the unit disk at `(0.3, 0.4)`, its rim `1e-8` from the disk's — cut, and fused with
///   a column whose top stands `0.001` above the disk;
/// * a groove's tip `1e-8` inside the rim (`wedge_on_a_rim` with its apex off the circle);
/// * a groove's tip on the rim at `(0.6, 0.8)`, one side leaving it `0.1°` inside the tangent —
///   inside the half segment's turn (1°) the rim's first chord leaves at;
/// * the playground's hole cut on a 3-4-5 axis `(0, 0.6, 0.8)` at the origin, and on `(0.6, 0, 0.8)`
///   toward `(−0.6, 0.8)` of its frame at `(1000, −2000, 3000)` — far enough out that a rim's seam
///   vertex can read a hair below `θ = 0`.
fn shapes_whose_chords_cross() -> Vec<(&'static str, Model)> {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    // The disk stands on `z ∈ [0, 2]`, the column on `[−1, top]`.
    let disk_and_column = |kind: BoolKind, r: f64, centre: [f64; 2], rho: f64, top: f64| -> Model {
        let mut m = Model::new();
        let disk = fixtures::cylinder(&mut m, Point3::origin(), z, r, 2.0).solid;
        let column = fixtures::cylinder(
            &mut m,
            Point3::from_array([centre[0], centre[1], -1.0]),
            z,
            rho,
            top + 1.0,
        )
        .solid;
        boolean(&mut m, kind, disk, column).expect("the column's boolean");
        m
    };
    // The playground's hole in a disk on `axis`, its frame `seam` and `axis × seam`, standing at
    // `base`: the bore's centre `5` from the disk's toward `toward` of that frame.
    let tilted_bore = |base: [f64; 3], axis: [f64; 3], seam: [f64; 3], toward: [f64; 2]| -> Model {
        let (a, s) = (Vector3::from_array(axis), Vector3::from_array(seam));
        let w = a.cross(s);
        let o = Point3::from_array(base);
        let mut m = Model::new();
        let disk = fixtures::cylinder_with_seam(&mut m, o, a, s, 10.0, 2.0).solid;
        let centre = o + s * (5.0 * toward[0]) + w * (5.0 * toward[1]) - a;
        let bore = fixtures::cylinder_with_seam(&mut m, centre, a, s, 4.9995, 4.0).solid;
        boolean(&mut m, BoolKind::Cut, disk, bore).expect("the bore cuts");
        m
    };
    let wedge = |triangle: [[f64; 2]; 3]| -> Model {
        let mut m = Model::new();
        fixtures::wedge_on_a_rim(&mut m, triangle, 1.0, 2.0);
        m
    };
    vec![
        (
            "the playground's hole, cut",
            disk_and_column(BoolKind::Cut, 10.0, [3.0, 4.0], 4.9995, 3.0),
        ),
        (
            "the playground's hole, fused",
            disk_and_column(BoolKind::Fuse, 10.0, [3.0, 4.0], 4.9995, 3.0),
        ),
        (
            "the playground's hole, fused with a column just above the disk",
            disk_and_column(BoolKind::Fuse, 10.0, [3.0, 4.0], 4.9995, 2.01),
        ),
        (
            "a hole 1e-8 from the rim",
            disk_and_column(BoolKind::Cut, 1.0, [0.3, 0.4], 0.49999999, 3.0),
        ),
        (
            "a hole 1e-8 from the rim, fused with a column just above the disk",
            disk_and_column(BoolKind::Fuse, 1.0, [0.3, 0.4], 0.49999999, 2.001),
        ),
        (
            "a groove tip 1e-8 inside the rim",
            wedge([[0.79999999, 0.6], [0.4, 0.5], [0.4, 0.1]]),
        ),
        (
            "a groove side 0.1° off the tangent",
            wedge([[0.6, 0.8], [0.598601912, 0.801044758], [0.2, 0.3]]),
        ),
        (
            "the playground's hole on a tilted axis",
            tilted_bore([0.0; 3], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0], [0.6, 0.8]),
        ),
        (
            "the playground's hole on a tilted axis far from the origin",
            tilted_bore(
                [1000.0, -2000.0, 3000.0],
                [0.6, 0.0, 0.8],
                [0.0, 1.0, 0.0],
                [-0.6, 0.8],
            ),
        ),
    ]
}

/// **Every sample a curve's polyline holds stands at the number of its column** — the set's own,
/// in `[0, τ)` ([`FaceThetas::columns`]): its `t` is a column the set holds or a made column
/// `τu/G` (`u < G`), exactly, and its position is the curve at that `t`, bit for bit. A band's cut
/// puts one number on every ring it passes ([`band_cut`]). Over the crossing shapes, a band cut
/// along a generator, and rods cut obliquely (ellipses), with a column merged across `θ = 0` among
/// them.
///
/// With a sample's `t` its unwrapped place, a column past `τ` — a made column's `u = G` on an arc
/// across `0`, or every column of a curve whose range starts a hair below `0` — is named a turn up;
/// with its position at that place, the `t` is right and the point is not the curve's there. The band clause holds a spelling, not a measured
/// difference: read back off each ring's point (`Ellipse::angle_of`), this band's cut names one
/// number too.
#[test]
fn a_curves_samples_stand_at_their_columns_numbers() {
    use nacre_ops::{BoolKind, fixtures};
    use std::f64::consts::TAU;
    let mut shapes = shapes_whose_chords_cross();
    let mut m = Model::new();
    fixtures::cut_at_both_rims(&mut m, BoolKind::Fuse, -2.0);
    shapes.push(("a band cut at both rims", m));
    for (low, high) in [(-0.046, 0.254), (-1.496, 1.504)] {
        shapes.push(("a rod cut obliquely", rod_cut_obliquely(low, high).0));
    }
    let cfg = TessConfig::default();
    let (mut generators, mut ellipses, mut merged) = (0, 0, 0);
    for (name, m) in &shapes {
        let reach = m.reachable();
        let (live, mut sets) = theta_sets(m, &cfg, &reach).expect("within the finest");
        let (t, cuts) = finish_polylines(&cfg, m, &reach, &live, &mut sets, &mut HashMap::new());
        let mut cut_at: std::collections::HashMap<Handle<TessVertex>, Handle<Face>> =
            std::collections::HashMap::new();
        for (&fh, cut) in &cuts {
            if let Some(cut) = cut {
                for &h in cut.rims.iter().chain(cut.holes.iter().flatten()) {
                    cut_at.insert(h, fh);
                }
            }
        }
        let mut generator: std::collections::HashMap<Handle<Face>, f64> =
            std::collections::HashMap::new();
        for (h, v) in t.vertices.iter() {
            let TessOrigin::OnEdge { edge, t: number } = v.origin else {
                continue;
            };
            let Curve::Ellipse(c) = &m.edge_curve(edge) else {
                panic!("{name}: a sample on a straight edge")
            };
            assert_eq!(
                v.pos.as_array().map(f64::to_bits),
                c.point_at(number).as_array().map(f64::to_bits),
                "{name}: a sample off the curve at its own number {number}"
            );
            if !c.is_circle() {
                ellipses += 1;
            }
            if let Some(&fh) = cut_at.get(&h) {
                generators += 1;
                let one = *generator.entry(fh).or_insert(number);
                assert_eq!(one, number, "{name}: a band's cut at two numbers");
                continue;
            }
            let set = sets.of(edge);
            let g = set.grid as f64;
            let made = set.made.iter().any(|&u| TAU * u as f64 / g == number);
            let held = set.columns.iter().any(|c| c.0 == number);
            assert!(
                made || held,
                "{name}: a sample at {number}, no column's number"
            );
        }
        for set in sets.faces.values() {
            merged += set.columns.first().is_some_and(|c| {
                c.1.iter()
                    .any(|&v| set.angle(m.vertex_point(v)) > std::f64::consts::PI)
            }) as usize;
        }
    }
    assert!(generators > 0, "no band was cut along a generator");
    assert!(ellipses > 0, "no ellipse was sampled");
    assert!(merged > 0, "no column was merged across θ = 0");
}

/// **A hole near-concentric with its disk is drawn down to a few ulps, and past the finest sampling
/// it is refused by name.** The hole's seam is turned off the disk's (`(0.6, 0.8)`) so the two
/// circles' samples do not line up. Down to a gap of `1e-13` on a unit disk the cap is drawn, with
/// fewer columns than [`FINEST_CIRCLE`]: where one circle's sample is behind the other's chord, that
/// chord alone is cut.
///
/// The cap on columns is reached where the budget itself takes them all: a `tol` of `2.942e-7`
/// samples the unit circle at 4,096, and a hole `1e-8` from the rim at one place, which asks for a
/// column more, is refused; at `2.95e-7`, five columns fewer, it is drawn.
#[test]
fn near_contact_past_the_finest_sampling_is_refused_by_name() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let turned = Vector3::from_array([0.6, 0.8, 0.0]);
    let bored = |centre: [f64; 2], rho: f64| -> Model {
        let mut m = Model::new();
        let disk = fixtures::cylinder(&mut m, Point3::origin(), z, 1.0, 2.0).solid;
        let bore = fixtures::cylinder_with_seam(
            &mut m,
            Point3::from_array([centre[0], centre[1], -1.0]),
            z,
            turned,
            rho,
            4.0,
        )
        .solid;
        boolean(&mut m, BoolKind::Cut, disk, bore).expect("the bore cuts");
        m
    };
    drawn_right(&bored([0.0000006, 0.0000008], 0.999998), "a gap of 1e-6");
    for gap in [1e-8, 1e-10, 1e-13] {
        drawn_right(&bored([0.0, 0.0], 1.0 - gap), &format!("a gap of {gap:e}"));
    }
    let near = bored([0.3, 0.4], 0.49999999);
    let at = |tol: f64| TessConfig {
        tol,
        max_angle_deg: 15.0,
    };
    drawn_right_at(&near, at(2.95e-7), "4,091 columns and what the gap asks");
    assert_eq!(
        tessellate(&near, &at(2.942e-7)).map(|_| ()),
        Err(TessError::DegenerateRing),
        "4,096 columns"
    );
}

/// Two rods standing up, the second placed on the first's top or through it, its circle inside the
/// first's cap: `[x, y, z]` of its base, its seam, radius and height.
fn rod_on_rod(
    m: &mut Model,
    big: Handle<Solid>,
    at: [f64; 3],
    seam: [f64; 2],
    r: f64,
    h: f64,
) -> Handle<Solid> {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let seam = Vector3::from_array([seam[0], seam[1], 0.0]);
    let rod = fixtures::cylinder_with_seam(m, Point3::from_array(at), z, seam, r, h).solid;
    boolean(m, BoolKind::Fuse, big, rod).expect("the rods fuse")[0]
}

/// The direction `deg` degrees round from `x`.
fn turned(deg: f64) -> [f64; 2] {
    let (sin, cos) = deg.to_radians().sin_cos();
    [cos, sin]
}

/// **A cap whose circles touch from inside is drawn, wherever the circles' seams stand**
/// ([`samples_behind_chords`]). Beside the touch both circles' first chords leave one point, and
/// the inner one's end stands behind the outer one's chord, or on it, or a rounding off it, by how
/// far each turns.
///
/// * a rod on a rod: the two seams evenly round, both circles' steps alike, so the touch and both
///   first samples are on one line. The touch at the cap's farthest point along an axis has them on
///   a line of the chart exactly, where the chart has no handedness to read;
/// * two rods on a rod, both touching its rim;
/// * a leaning rod, its section an ellipse touching the rim at the end of its short axis.
#[test]
fn a_cap_whose_circles_touch_from_inside_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let rod = |m: &mut Model, r: f64, seam: [f64; 2], h: f64| {
        let seam = Vector3::from_array([seam[0], seam[1], 0.0]);
        fixtures::cylinder_with_seam(m, Point3::origin(), z, seam, r, h).solid
    };
    let ahead = [1.0, 0.0];
    for (big, r) in [(2.0, 1.0), (5.0, 1.0), (5.0, 4.0), (3.0, 2.5)] {
        for d in [ahead, [0.6, 0.8], [0.0, -1.0]] {
            for k in 0..12 {
                let mut m = Model::new();
                let below = rod(&mut m, big, ahead, 2.0);
                let at = [(big - r) * d[0], (big - r) * d[1], 2.0];
                rod_on_rod(&mut m, below, at, turned(30.0 * k as f64 + 10.0), r, 1.0);
                drawn_right(&m, &format!("{r} on {big} toward {d:?}, seam {k}"));
                // How near a chord is too near for a triangle is the budget's to say.
                if (big, k) == (2.0, 1) {
                    drawn_right_at(&m, FINE, &format!("{r} on {big} toward {d:?}, finer"));
                }
            }
        }
    }
    for (big, [(r, d), (r2, d2)], k) in [
        (5.0, [(2.5, [0.6, 0.8]), (2.5, [-0.8, 0.6])], 7.0),
        (5.0, [(2.5, ahead), (2.5, [-0.6, 0.8])], 31.0),
        (5.0, [(2.5, [0.6, 0.8]), (2.5, [-0.8, 0.6])], 32.0),
        (5.0, [(1.0, ahead), (2.0, [-1.0, 0.0])], 0.0),
    ] {
        let mut m = Model::new();
        let mut body = rod(&mut m, big, turned(7.0 * k + 3.0), 2.0);
        for (r, d, seam) in [(r, d, 10.0 * k), (r2, d2, 13.0 * k + 1.0)] {
            let at = [(big - r) * d[0], (big - r) * d[1], 1.0];
            body = rod_on_rod(&mut m, body, at, turned(seam), r, 2.0);
        }
        drawn_right(&m, &format!("{r} toward {d:?} and {r2} toward {d2:?}, {k}"));
    }
    for k in 0..12 {
        let mut m = Model::new();
        let below = rod(&mut m, 5.0, turned(30.0 * k as f64 + 1.7), 4.0);
        let axis = Vector3::from_array([0.0, 0.6, 0.8]);
        let base = Point3::from_array([2.0, -0.6, 3.2]);
        let leaning = fixtures::cylinder_with_seam(
            &mut m,
            base,
            axis,
            Vector3::from_array([1.0, 0.0, 0.0]),
            3.0,
            14.0,
        );
        boolean(&mut m, BoolKind::Fuse, below, leaning.solid).expect("the rods fuse");
        drawn_right(&m, &format!("a leaning rod, seam {k}"));
    }
}

/// A budget finer than the default.
const FINE: TessConfig = TessConfig {
    tol: 1e-3,
    max_angle_deg: 0.5,
};

/// **A chord with a corner of the face on it is cut** ([`samples_behind_chords`]). A slice of a rod
/// thinner than a step, its flat side covered over half its width by a taller box: each cap is a short
/// arc and a line with a corner on it, and while the arc is one chord all the samples stand on that
/// line. They have no normal between them, so the axis dropped is the plane's own ([`dropped`]).
#[test]
fn a_corner_on_the_only_chord_of_an_arc_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let seam = Vector3::from_array([0.6, 0.8, 0.0]);
    for y in [0.0, 0.01, -0.003] {
        let mut m = Model::new();
        let rod = fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 5.0, 2.0).solid;
        let beyond = fixtures::cuboid(&mut m, [4.9999, -6.0, -1.0], [6.0, 6.0, 3.0]);
        let slice = boolean(&mut m, BoolKind::Common, rod, beyond).expect("the slice")[0];
        let half = fixtures::cuboid(&mut m, [2.0, y, -1.0], [4.9999, 6.0, 3.0]);
        boolean(&mut m, BoolKind::Fuse, slice, half).expect("the box fuses");
        drawn_right(&m, &format!("a corner at {y}"));
    }
}

/// The budget at which a chord sags far enough for a hole of `5e-3` to stand behind it.
const COARSE: TessConfig = TessConfig {
    tol: 0.1,
    max_angle_deg: 15.0,
};

/// **A hole's chords are asked as the rim's are.** A post stands in a round pocket of a block,
/// flush with it, a hundredth off the pocket's middle and running into its wall: the pocket is left
/// a crescent, a hole of the top, bounded inside by an arc of the post. At 15° a step a bore of
/// radius `0.005` in the post stands whole between that arc and the middle of one chord of it,
/// crossing nothing.
#[test]
fn a_hole_behind_a_chord_of_a_hole_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let mut m = Model::new();
    let block = fixtures::cuboid(&mut m, [-9.0, -9.0, -3.0], [9.0, 9.0, 0.0]);
    let pocket = fixtures::cylinder(&mut m, Point3::from_array([0.0, 0.0, -1.0]), z, 3.0, 5.0);
    let block = boolean(&mut m, BoolKind::Cut, block, pocket.solid).expect("the pocket cuts")[0];
    let seam = turned(7.5);
    let seam = Vector3::from_array([seam[0], seam[1], 0.0]);
    let at = Point3::from_array([0.01, 0.0, -2.0]);
    let post = fixtures::cylinder_with_seam(&mut m, at, z, seam, 3.0, 2.0).solid;
    let body = boolean(&mut m, BoolKind::Fuse, block, post).expect("the post fuses")[0];
    drawn_right(&m, "a crescent hole");
    let at = Point3::from_array([0.01 - 2.987, 0.0, -0.5]);
    let bore = fixtures::cylinder(&mut m, at, z, 0.005, 1.0).solid;
    boolean(&mut m, BoolKind::Cut, body, bore).expect("the bore cuts");
    drawn_right_at(&m, COARSE, "a bore beside a crescent hole");
}

/// **Curves a rounding apart are drawn** ([`crossed_rims`]): a circle touching a rim from inside but
/// for its centre's rounding, `(R − r)(cos θ, sin θ)` written in `f64`, and a pocket whose corner is
/// `7.6e-17` inside a rim. The sample behind a chord stands on the curve or outside it by its own
/// rounding, so two chords cross with nothing read behind either.
#[test]
fn curves_a_rounding_apart_are_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let ahead = Vector3::from_array([1.0, 0.0, 0.0]);
    let rod = |m: &mut Model, r: f64, seam: [f64; 2]| {
        let seam = Vector3::from_array([seam[0], seam[1], 0.0]);
        fixtures::cylinder_with_seam(m, Point3::origin(), z, seam, r, 2.0).solid
    };
    let (cut, fuse) = (BoolKind::Cut, BoolKind::Fuse);
    let far = [-0.9735820469855047, -0.22833746470414049];
    let third = [0.32456565265800424, 0.9458631703976447];
    for (kind, big, seam, [x, y, low], r, h) in [
        (
            cut,
            25.0,
            [-0.9457230167302078, 0.32497380760103606],
            [-9.375000000000009, -16.237976320958218, -1.0],
            6.25,
            4.0,
        ),
        (
            cut,
            2.0,
            [0.8681954606500175, -0.4962223716306067],
            [1.477211629518312, -0.260472266500396, -1.0],
            0.5,
            4.0,
        ),
        (
            fuse,
            25.0,
            far,
            [-12.05226768162261, 14.36333330848084, -1.0],
            6.25,
            4.0,
        ),
        (
            fuse,
            2.0,
            third,
            [-0.13084083988821374, 1.3938725460447763, 2.0],
            0.6,
            1.0,
        ),
        (
            fuse,
            1.0,
            [1.0, 0.0],
            [0.25651510749425177, -0.7047694655894312, 2.0],
            0.25,
            1.0,
        ),
        (
            fuse,
            25.0,
            [1.0, 0.0],
            [1.6069690242163481, -1.9151111077974452, 2.0],
            22.5,
            1.0,
        ),
    ] {
        let mut m = Model::new();
        let disk = rod(&mut m, big, seam);
        let at = Point3::from_array([x, y, low]);
        let other = fixtures::cylinder_with_seam(&mut m, at, z, ahead, r, h).solid;
        boolean(&mut m, kind, disk, other).expect("the rods");
        drawn_right(&m, &format!("{kind:?} of {r} at ({x}, {y}) in {big}"));
    }
    let mut m = Model::new();
    let disk = rod(&mut m, 5.0, [-0.1856666153855773, -0.9826127965436152]);
    let low = [-1.120800000000001, 3.4856, 1.0];
    let pocket = fixtures::cuboid(&mut m, low, [0.379199999999999, 4.9856, 3.0]);
    boolean(&mut m, cut, disk, pocket).expect("the pocket cuts");
    drawn_right(&m, "a corner on a rim");
}

/// **A crossing no cut undoes is refused, not cut at for ever** ([`RimChord::middle`]): once a chord
/// is the arc, to the nearest `f64`, halving it moves nothing. The bore's circle stands past the rim
/// by its centre's rounding; its four faces are asked a few dozen times in all, where halving on to
/// the finest sampling takes thousands of columns and seconds.
#[test]
fn a_crossing_no_cut_undoes_is_refused_soon() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let ahead = Vector3::from_array([1.0, 0.0, 0.0]);
    let mut m = Model::new();
    let seam = Vector3::from_array([-0.9735820469855047, -0.22833746470414049, 0.0]);
    let disk = fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 25.0, 2.0).solid;
    let at = Point3::from_array([-12.05226768162261, 14.36333330848084, -1.0]);
    let bore = fixtures::cylinder_with_seam(&mut m, at, z, ahead, 6.25, 4.0).solid;
    boolean(&mut m, BoolKind::Cut, disk, bore).expect("the bore cuts");
    let before = polygon::self_touch_runs();
    assert_eq!(
        tessellate(&m, &TessConfig::default()).map(|_| ()),
        Err(TessError::DegenerateRing)
    );
    let asked = polygon::self_touch_runs() - before;
    assert!((30..300).contains(&asked), "asked {asked} times");
}

/// **A face whose samples enclose no area is refused, not drawn by their rounding** ([`planar_chart`]).
/// The rod stands past the rim by its centre's rounding, and what of its foot hangs over is a face
/// `f64` cannot tell from a line: drawn, its triangle faced into the solid.
#[test]
fn a_face_with_no_area_in_f64_is_refused() {
    let mut m = Model::new();
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    let seam = Vector3::from_array([1.0, 0.0, 0.0]);
    let below =
        nacre_ops::fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 5.0, 2.0);
    let at = [-1.228728066433488, -0.860364654526569, 2.0];
    rod_on_rod(&mut m, below.solid, at, [1.0, 0.0], 3.5, 1.0);
    assert_eq!(
        tessellate(&m, &TessConfig::default()).map(|_| ()),
        Err(TessError::DegenerateRing)
    );
}

/// **What stands behind a chord is found however far the arc rises over it** ([`RimChord::reach`]).
/// With no angle asked an ellipse's chord spans 45° of its circle, and at the end of a long axis
/// twenty times the short one its arc rises twice as far as the chord is long. A pocket stands near
/// the top of it, farther from the chord's ends than its length.
#[test]
fn a_hole_far_behind_a_chord_of_a_steep_ellipse_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let (mut m, out) = rod_sliced_from(20.0, turned(22.5));
    let hole = fixtures::cuboid(&mut m, [-1.9975, 2.9, -29.75], [-1.0, 3.1, -29.625]);
    boolean(&mut m, BoolKind::Cut, out[0], hole).expect("the hole cuts");
    let free = TessConfig {
        tol: 0.0,
        max_angle_deg: 0.0,
    };
    let mesh = tessellate(&m, &free).expect("the pocketed end meshes");
    // What holds of a mesh asked nothing: closed, and no triangle facing in.
    assert_eq!(unopposed_sides(&mesh), 0, "it leaks");
    assert_eq!(facing_away(&m, &mesh), [], "a face inside out");
}

/// **What stands behind a chord is found however the chord lies.** At 15° a step a hole of radius
/// `0.005` stands whole between a rim of 3 and the middle of one chord of it, crossing nothing:
/// along the way the chord faces, both its ends stand short of the hole ([`samples_behind_chords`]
/// reads the samples beside a chord along one axis). Toward each axis, so one of the two is that
/// one.
#[test]
fn a_hole_under_the_middle_of_a_chord_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let z = Vector3::from_array([0.0, 0.0, 1.0]);
    for toward in [[1.0, 0.0], [0.0, 1.0]] {
        let half = turned(7.5);
        let seam = Vector3::from_array([half[0], half[1], 0.0]);
        let mut m = Model::new();
        let disk = fixtures::cylinder_with_seam(&mut m, Point3::origin(), z, seam, 3.0, 2.0).solid;
        let centre = Point3::from_array([2.987 * toward[0], 2.987 * toward[1], -1.0]);
        let bore = fixtures::cylinder(&mut m, centre, z, 0.005, 4.0).solid;
        boolean(&mut m, BoolKind::Cut, disk, bore).expect("the bore cuts");
        drawn_right_at(&m, COARSE, &format!("toward {toward:?}"));
    }
}

/// **A thin band between an arc and the rim beside it is drawn**, its facets on the
/// surface — the curves of one lateral stand on one θ set ([`FaceThetas`]). A disk of radius `r`
/// with a box taking `z ≥ h` off its rim beyond `x = 0.3 r`: the rim drops to `h` on an arc from the
/// box's wall. Cut evenly between its own ends, that arc's samples stood on none of the bottom
/// circle's, and every facet across the band tilted by about the offset sag over `h` — past the
/// angular budget at `h = 0.1` for `r = 50`, which the mesh refused. Down to `h = 1e-6` the band
/// is now drawn inside the budget, and no curve misses a θ another stands a sample at.
#[test]
fn a_band_thin_between_an_arc_and_its_rim_is_drawn() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let cfg = TessConfig::default();
    for r in [50.0, 2.0] {
        for h in [0.4, 0.1, 1e-3, 1e-6] {
            let mut m = Model::new();
            let disk = fixtures::cylinder_with_seam(
                &mut m,
                Point3::origin(),
                Vector3::from_array([0.0, 0.0, 1.0]),
                Vector3::from_array([-1.0, 0.0, 0.0]),
                r,
                1.0,
            )
            .solid;
            let block = fixtures::cuboid(&mut m, [0.3 * r, -100.0, h], [100.0, 100.0, 2.0]);
            let out = boolean(&mut m, BoolKind::Cut, disk, block).expect("the box cuts");
            let t = tessellate_solids(&m, &out, &cfg)
                .unwrap_or_else(|e| panic!("r {r}, a band {h} high: {e:?}"));
            let faults = crate::drawing_faults(&m, &t, &cfg);
            assert!(faults.is_empty(), "r {r}, h {h}: {faults:?}");
        }
    }
}

/// **A row of the lattice stands on the face's θ set too**, so a band between a row and a rim is
/// spanned by generators as a band between two rims is. A disk of radius 50 and height 100 with a
/// step taking the top down by `0.02` beyond `x = 15` — a row lies at `99.98` across the uncut
/// side — and a notch at the bottom of that side, whose two rulings put their θs into the top
/// rim's samples. The row has a point on both of those generators. On the lattice's columns alone
/// it had neither, and its facets against the rim leaned up to 1.16° (the budget is 2°).
#[test]
fn a_lattice_row_stands_on_the_faces_vertex_columns() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let mut m = Model::new();
    let disk = fixtures::cylinder_with_seam(
        &mut m,
        Point3::origin(),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([-1.0, 0.0, 0.0]),
        50.0,
        100.0,
    )
    .solid;
    let step = fixtures::cuboid(&mut m, [15.0, -100.0, 99.98], [100.0, 100.0, 101.0]);
    let out = boolean(&mut m, BoolKind::Cut, disk, step).expect("the step cuts");
    let notch = fixtures::cuboid(&mut m, [-100.0, -7.3, -1.0], [-45.0, 11.1, 0.3]);
    let out = boolean(&mut m, BoolKind::Cut, out[0], notch).expect("the notch cuts");
    let t = tessellate_solids(&m, &out, &TessConfig::default()).expect("it meshes");
    // The notch's walls `y = −7.3` and `y = 11.1` meet the circle on its `x < 0` side; θ runs from
    // `ref_dir = −x̂` towards `ẑ × ref_dir = −ŷ`.
    let thetas = [-7.3f64, 11.1].map(|y| (-y).atan2((2500.0 - y * y).sqrt()));
    let row: Vec<f64> = t
        .vertices
        .iter()
        .filter_map(|(_, v)| match v.origin {
            TessOrigin::OnFace { uv: [theta, h], .. } if (h - 99.98).abs() < 1e-9 => Some(theta),
            _ => None,
        })
        .collect();
    let gap = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(std::f64::consts::TAU);
        d.min(std::f64::consts::TAU - d)
    };
    for theta in thetas {
        assert!(
            row.iter().any(|&p| gap(p, theta) < 1e-9),
            "the row has no point on the generator at {theta}"
        );
    }
}

/// **`unshared_columns` names a curve missing a θ its partner stands a sample at** — on a plain
/// cylinder's mesh, whose two rims share every column, one sample taken out of the top rim is
/// named with the bottom rim's angle there, and nothing else is.
#[test]
fn a_rim_missing_its_partners_sample_is_named() {
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 5.0);
    let mut t = tessellate(&m, &TessConfig::default()).expect("a cylinder meshes");
    assert!(
        unshared_columns(&m, &t).is_empty(),
        "the rims share every column"
    );
    let (&rim, poly) = t
        .by_edge
        .iter_mut()
        .filter(|(e, _)| matches!(&m.edge_curve(**e), Curve::Ellipse(_)))
        .max_by_key(|(e, _)| e.index())
        .expect("a rim");
    let gone = poly.remove(7);
    let unshared = unshared_columns(&m, &t);
    assert_eq!(unshared.len(), 1, "{unshared:?}");
    assert_eq!(unshared[0].edge, rim);
    let cyl = m
        .surface_cache(m.face(unshared[0].face).surface)
        .cylinder()
        .expect("a lateral");
    let theta = in_turn(angle_about(cyl, t.vertices.get(gone).pos));
    assert!(
        (unshared[0].theta - theta).abs() < 1e-9,
        "{unshared:?} at {theta}"
    );
}

/// **A pair arc's sample takes the column it stands at**, on whatever turn, **and the columns its
/// samples add are beside the finest sampling**: a face bored by many holes still cuts its rims where
/// their chords cross.
#[test]
fn a_pair_arcs_columns_stand_beside_the_finest_sampling() {
    use std::f64::consts::TAU;
    let axis = Vector3::from_array([0.0, 0.0, 1.0]);
    let ahead = Vector3::from_array([1.0, 0.0, 0.0]);
    let grid = grid_of(COARSEST_CIRCLE);
    let made = COARSEST_CIRCLE as u64;
    let mut set = FaceThetas {
        cyl: nacre_geom::Cylinder::from_axis(Point3::origin(), axis, ahead, 1.0).expect("one"),
        count: COARSEST_CIRCLE,
        grid,
        made: (0..made).map(|k| k * (grid / made)).collect(),
        columns: Vec::new(),
        shared: 0,
    };
    let near = set.near();
    assert!(set.hold(0.3));
    assert!(!set.hold(0.3 + near / 2.0) && !set.hold(0.3 - near / 2.0 + TAU));
    assert!(set.hold(0.3 + 2.0 * near));
    assert!(set.hold(near / 4.0) && !set.hold(-near / 4.0), "across 0");
    assert_eq!(set.columns.len(), 3);

    for k in 0..FINEST_CIRCLE {
        assert!(set.hold(1.0 + k as f64 * 1e-3));
    }
    assert!(!set.full(), "no column but its pair arcs'");
    for k in COARSEST_CIRCLE..FINEST_CIRCLE {
        assert!(!set.full());
        assert!(set.add(1.0005 + k as f64 * 1e-3));
    }
    assert!(set.full());
}

/// **A pair arc is given as many samples as the finest sampling beside the ones it was laid with**,
/// and no more: what ends the rounds of a solid that keeps asking.
#[test]
fn a_pair_arc_is_given_a_finest_circle_of_samples_beside_its_own() {
    use nacre_exact::Rat;
    let int = Rat::from_int;
    let mut m = Model::new();
    let hole = nacre_ops::fixtures::RodOf {
        at: [int(0); 3],
        dir: [1, 0, 0],
        seam: [0, 0, 1],
        radius: int(1),
    };
    let solid = nacre_ops::fixtures::drilled(&mut m, int(3), [int(-3), int(3)], &[hole], false);
    let cfg = TessConfig::default();
    let reach = m.reachable_from(&[solid]);
    let (live, mut sets) = theta_sets(&m, &cfg, &reach).expect("in budget");
    pair::lay_pairs(&m, &cfg, &[solid], &reach, &live, &mut sets).expect("in budget");
    let arc = |e: &Handle<Edge>| pair::pair_arc_of(&m, *e).map(|c| (*e, c.length()));
    let (edge, length) = reach.edges.iter().find_map(arc).expect("a rim");
    let asked = 2 * FINEST_CIRCLE;
    let given = (1..asked)
        .filter(|&k| sets.sample(edge, length * k as f64 / asked as f64))
        .count();
    assert_eq!(given, FINEST_CIRCLE);
}

/// **A face's θ set lays its columns over any range**: every vertex column inside it, whole turns
/// away included, and every made column farther than [`FaceThetas::made_near`] from every vertex
/// column — one just outside the range too. A face with no ellipse: its made columns are the even
/// lattice.
#[test]
fn the_theta_set_lays_vertex_and_lattice_columns() {
    use std::f64::consts::TAU;
    let cyl = nacre_geom::Cylinder::from_axis(
        Point3::origin(),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        1.0,
    )
    .expect("a cylinder");
    let n = 180.0;
    let step = TAU / n;
    let near = step * ON_RULING;
    let grid = grid_of(180);
    let set = |at: &[f64]| FaceThetas {
        cyl,
        count: 180,
        grid,
        made: (0..180).map(|k| k * (grid / 180)).collect(),
        columns: at.iter().map(|&a| (a, Vec::new())).collect(),
        shared: 0,
    };
    let laid = |set: &FaceThetas, lo: f64, hi: f64| -> Vec<f64> {
        set.columns(lo, hi).into_iter().map(|(c, _, _)| c).collect()
    };
    let lattice = |k: f64| TAU * k / n;
    // Vertices a hair either side of `0`: both laid, and the lattice's `0` between them.
    let eps = 1e-3;
    let s = set(&[eps, TAU - eps]);
    assert_eq!(
        laid(&s, -2.0 * eps, 2.0 * eps),
        [TAU - eps - TAU, 0.0, eps],
        "across 0"
    );
    // A span crossing `0`, and the same span whole turns away.
    let s = set(&[]);
    assert_eq!(laid(&s, -0.05, 0.05), [lattice(-1.0), 0.0, lattice(1.0)]);
    assert_eq!(
        laid(&s, 2.0 * TAU - 0.05, 2.0 * TAU + 0.05),
        [lattice(359.0), lattice(360.0), lattice(361.0)],
        "two turns on"
    );
    // A lattice column within `near` of a vertex either side is not laid; one farther is.
    let s = set(&[
        lattice(5.0) + near / 2.0,
        lattice(7.0) - near / 2.0,
        lattice(9.0) + 2.0 * near,
    ]);
    assert_eq!(
        laid(&s, lattice(4.5), lattice(9.5)),
        [
            lattice(5.0) + near / 2.0,
            lattice(6.0),
            lattice(7.0) - near / 2.0,
            lattice(8.0),
            lattice(9.0),
            lattice(9.0) + 2.0 * near
        ],
    );
    // A vertex just outside the range still keeps its lattice neighbour out, and is not laid.
    let s = set(&[lattice(3.0) - near / 2.0]);
    assert_eq!(
        laid(&s, lattice(3.0) - near / 4.0, lattice(4.5)),
        [lattice(4.0)]
    );
}

/// **A crossing chord's middle is a column's number, in `[0, τ)`** ([`ccw_midpoint`]) — the one
/// number the set lays and [`arc_midpoint`]'s `f64`-floor check judges the point at. A chord
/// across `θ = 0` halves to a sum past `τ`, which comes back a turn down; one that does not cross
/// comes back as its plain halfway sum; and a sum that rounds to `τ` itself is the column `0`. No
/// mesh test holds this: a chord across `0` asked for none in the crate's crossing fixtures, nor
/// in 144 bores near a rim placed toward the seam — the lattice's column `0` ends the chords there.
#[test]
fn ccw_midpoint_is_a_columns_number() {
    use std::f64::consts::TAU;
    let unfolded = |early: f64, late: f64| early + (late - early).rem_euclid(TAU) / 2.0;

    let (early, late) = (TAU - 1e-3, 3e-3);
    let past = unfolded(early, late);
    assert!(past >= TAU, "the chord crosses 0: {past}");
    let m = ccw_midpoint(early, late);
    assert!((0.0..TAU).contains(&m), "{m}");
    assert_eq!(m.to_bits(), (past - TAU).to_bits(), "a turn down, exactly");

    assert_eq!(
        ccw_midpoint(1.0, 2.0).to_bits(),
        unfolded(1.0, 2.0).to_bits(),
        "a chord that does not cross 0 is its halfway sum"
    );

    let below = f64::from_bits(TAU.to_bits() - 1);
    assert_eq!(unfolded(below, 1e-300), TAU, "the sum rounds to τ itself");
    assert_eq!(ccw_midpoint(below, 1e-300).to_bits(), 0.0f64.to_bits());
}

/// **A facet whose normal its own points do not determine is outside the budget, asked in any
/// order.** On the plane `z = 0`: three points in a line have no normal; the sliver `b = (1, 0,
/// 0)`, `a = (0, 0, 0)`, `c = (1e-3, 1e-16, 0)` has one only to within the rounding of its cross
/// product, which from `b` (the lowest index) bounds the turn past a right angle (`4ε|d₁||d₂| / |d₁
/// × d₂| ≈ 8.9`) and from `a` or `c` would not (`≈ 8.9e-3`) — so the corners are put in index order
/// first, and every order of the same indexed corners gets one answer. A fat facet is inside. On a
/// cylinder, a facet one 2° step wide and a unit tall leans about a third of a degree and is
/// inside; three points on one ruling are not a facet.
#[test]
fn a_facet_whose_normal_its_points_do_not_determine_is_outside() {
    let cfg = TessConfig::default();
    let p = |x: f64, y: f64, z: f64| Point3::from_array([x, y, z]);
    let plane = Surface::Plane(
        nacre_geom::Plane::from_point_normal(
            Point3::origin(),
            Vector3::from_array([0.0, 0.0, 1.0]),
        )
        .expect("a plane"),
    );
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let every_order = |surface: &Surface, corners: [(usize, Point3); 3]| -> Vec<bool> {
        orders
            .iter()
            .map(|o| facet_in_budget(&cfg, surface, o.map(|k| corners[k])))
            .collect()
    };
    let sliver = [
        (0, p(1.0, 0.0, 0.0)),
        (1, p(0.0, 0.0, 0.0)),
        (2, p(1e-3, 1e-16, 0.0)),
    ];
    assert_eq!(every_order(&plane, sliver), [false; 6], "the sliver");
    let line = [
        (0, p(0.0, 0.0, 0.0)),
        (1, p(1.0, 0.0, 0.0)),
        (2, p(2.0, 0.0, 0.0)),
    ];
    assert_eq!(
        every_order(&plane, line),
        [false; 6],
        "three points in a line"
    );
    let fat = [
        (0, p(0.0, 0.0, 0.0)),
        (1, p(1.0, 0.0, 0.0)),
        (2, p(0.0, 1.0, 0.0)),
    ];
    assert_eq!(every_order(&plane, fat), [true; 6], "a fat facet");

    let cylinder = Surface::Cylinder(
        nacre_geom::Cylinder::from_axis(
            Point3::origin(),
            Vector3::from_array([0.0, 0.0, 1.0]),
            Vector3::from_array([1.0, 0.0, 0.0]),
            1.0,
        )
        .expect("a cylinder"),
    );
    let on = |theta_deg: f64, z: f64| {
        let t = theta_deg.to_radians();
        p(t.cos(), t.sin(), z)
    };
    let step = [(0, on(10.0, 0.0)), (1, on(12.0, 0.0)), (2, on(10.0, 1.0))];
    assert_eq!(
        every_order(&cylinder, step),
        [true; 6],
        "a facet one step wide"
    );
    let ruling = [(0, on(10.0, 0.0)), (1, on(10.0, 0.5)), (2, on(10.0, 1.0))];
    assert_eq!(
        every_order(&cylinder, ruling),
        [false; 6],
        "three points on a ruling"
    );
}

/// **An angular budget that is not a finite positive angle asks nothing of the angle** — of the
/// curves, which fall back on `tol` alone, and of the mesh no more than the coarsest circle's step
/// ([`widest_turn`]): a box and a cylinder of radius 1 mesh
/// at `0`, `−1` and `NaN`, the cylinder's rims cut into the 23 pieces the chord budget alone asks
/// for (`⌈π / acos(1 − 0.01)⌉`).
#[test]
fn a_non_positive_angle_asks_nothing_of_the_angle() {
    for angle in [0.0, -1.0, f64::NAN] {
        let cfg = TessConfig {
            max_angle_deg: angle,
            ..Default::default()
        };
        tessellate(&cube([0.0; 3], [1.0, 2.0, 3.0]), &cfg)
            .unwrap_or_else(|e| panic!("the box at {angle}: {e:?}"));
        let m = cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0);
        let t = tessellate(&m, &cfg).unwrap_or_else(|e| panic!("the cylinder at {angle}: {e:?}"));
        let rims: Vec<usize> = t
            .by_edge
            .iter()
            .filter(|(e, _)| matches!(&m.edge_curve(**e), Curve::Ellipse(_)))
            .map(|(_, poly)| poly.len())
            .collect();
        assert_eq!(rims, [23, 23], "the rims at {angle}");
    }
}

/// **A chord budget that is not a finite positive length asks nothing of the chord** — the twin of
/// the angle's rule ([`asked`]): a box and a cylinder of radius 1 mesh at `0`, `−1`, `NaN` and
/// `+∞`, the cylinder's rims cut into the 180 pieces the angle alone asks for.
#[test]
fn a_non_positive_chord_budget_asks_nothing_of_the_chord() {
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let cfg = TessConfig {
            tol,
            ..Default::default()
        };
        tessellate(&cube([0.0; 3], [1.0, 2.0, 3.0]), &cfg)
            .unwrap_or_else(|e| panic!("the box at {tol}: {e:?}"));
        let m = cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0);
        let t = tessellate(&m, &cfg).unwrap_or_else(|e| panic!("the cylinder at {tol}: {e:?}"));
        let rims: Vec<usize> = t
            .by_edge
            .iter()
            .filter(|(e, _)| matches!(&m.edge_curve(**e), Curve::Ellipse(_)))
            .map(|(_, poly)| poly.len())
            .collect();
        assert_eq!(rims, [180, 180], "the rims at {tol}");
    }
}

/// **A circle's count stops at the finest a set holds; a curve's pace has no ceiling of its own.**
/// At the defaults a circle of radius 30,000 asks 3,848 (its chord budget) and one of 40,000 more
/// than 4,096 — `None`. An ellipse turning 20 times as fast as its circle asks a pace of 3,600 a
/// turn where it does, 23 times 4,140 — a pace read over the chords it bounds ([`walk`]), not a
/// count; the ceiling is the set's.
#[test]
fn a_circle_past_the_finest_sampling_asks_nothing_it_can_get() {
    let cfg = TessConfig::default();
    assert_eq!(circle_segments(&cfg, 30_000.0), Some(3848));
    assert_eq!(circle_segments(&cfg, 40_000.0), None);
    assert_eq!(per_turn(&cfg, 2.0, 20.0), 3600.0);
    assert_eq!(per_turn(&cfg, 2.0, 23.0), 4140.0);
    // A chord budget so small that `1 − tol/r` is `1` asks for infinitely many.
    let fine = TessConfig {
        tol: 1e-300,
        ..Default::default()
    };
    assert_eq!(circle_segments(&fine, 1.0), None);
    assert_eq!(per_turn(&fine, 1.0, 1.0), f64::INFINITY);
}

/// **An ellipse is cut where it turns, not everywhere at the pace of its sharpest turn.** A rod
/// sliced lengthwise by the plane `z = 10 + k·x` has an ellipse turning about `k` times as fast as
/// its circle at its major ends. Cut evenly at that pace, `k = 20` asked 3,605 chords a rim and
/// `k = 23` about 4,140 — past the finest, refused. Walked ([`walk`]), each rim takes 316
/// samples at `k = 20` and 320 at `k = 23`, and every curve keeps both budgets along itself
/// — the angle ([`kinked_edges`]) and the chord ([`sagging_edges`]). At `tol = 1e-4` the chord
/// term leads away from the major ends (the shape of a radius-200 rod at the default `tol`: the
/// angle term does not depend on size): 530 and 538, both budgets kept there too.
#[test]
fn an_ellipse_is_cut_where_it_turns() {
    let fine = TessConfig {
        tol: 1e-4,
        ..Default::default()
    };
    for (cfg, k, samples) in [
        (TessConfig::default(), 20.0, 316),
        (TessConfig::default(), 23.0, 320),
        (fine, 20.0, 530),
        (fine, 23.0, 538),
    ] {
        let (m, out) = rod_sliced_lengthwise(k);
        let t = tessellate_solids(&m, &out, &cfg).unwrap_or_else(|e| panic!("k = {k}: {e:?}"));
        let kinked = kinked_edges(&m, &t, cfg.max_angle_deg);
        assert!(kinked.is_empty(), "k = {k}, tol = {}: {kinked:?}", cfg.tol);
        let sagging = sagging_edges(&m, &t, &cfg);
        assert!(
            sagging.is_empty(),
            "k = {k}, tol = {}: {sagging:?}",
            cfg.tol
        );
        let rims: Vec<usize> = t
            .by_edge
            .iter()
            .filter(|(e, _)| matches!(&m.edge_curve(**e), Curve::Ellipse(_)))
            .map(|(_, poly)| poly.len())
            .collect();
        assert_eq!(rims, [samples, samples], "k = {k}, tol = {}", cfg.tol);
    }
}

/// A rod's circle of `radius` tilted by the plane `z = k·x` — an ellipse turning about `k` times
/// as fast as its circle at its major ends — and the walk's floor and unit for it.
fn steep_ellipse(radius: f64, k: f64) -> (Ellipse, usize, u64) {
    let circle = Ellipse::from_center_normal(
        Point3::origin(),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        radius,
    )
    .expect("a circle");
    let steep = circle
        .tilted_into(Vector3::from_array([k, 0.0, 1.0]))
        .expect("an ellipse");
    let count = circle_segments(&TessConfig::default(), radius).expect("within the finest");
    (steep, count, grid_of(count))
}

/// **Every step of the walk is the widest its own range allows** — it fits ([`step_allowed`] over
/// it is at least it) and one unit more does not — except the last window, which is cut into
/// equal pieces. And no step — the window's pieces and the one closing the turn among them — is
/// wider than the surface's own (`grid / count`), though the curve turns slower than its circle
/// near its minor ends. Over a near-circle, rods of radius 2 cut at slopes 20 and 1,000, and one of
/// radius 20,000 at slope 2 (the chord term leads there).
#[test]
fn every_step_of_the_walk_is_the_widest_that_fits() {
    let cfg = TessConfig::default();
    for (radius, k) in [(2.0, 0.25), (2.0, 20.0), (2.0, 1000.0), (20_000.0, 2.0)] {
        let (e, count, grid) = steep_ellipse(radius, k);
        let curves = [e];
        let made = walk(&cfg, &curves, count, grid).expect("within the finest");
        let allowed = |lo: u64, hi: u64| step_allowed(&cfg, &curves, count, grid, lo, hi);
        // The last two steps are the window cut evenly.
        for pair in made.windows(2).take(made.len().saturating_sub(2)) {
            let (u, w) = (pair[0], pair[1] - pair[0]);
            assert!(
                allowed(u, u + w) >= w,
                "r = {radius}, k = {k}: {w} at {u} does not fit"
            );
            assert!(
                allowed(u, u + w + 1) < w + 1,
                "r = {radius}, k = {k}: {w} at {u} is not the widest"
            );
        }
        let surface = grid / count as u64;
        let closing = grid - made.last().expect("the walk starts at 0");
        let steps = made.windows(2).map(|pair| pair[1] - pair[0]);
        for w in steps.chain([closing]) {
            assert!(
                w <= surface,
                "r = {radius}, k = {k}: a step of {w} past the surface's {surface}"
            );
        }
    }
}

/// **A steep cut asks few more columns of a small rod, and the chord's sag decides a large one.**
/// At the default budget the angle term leads a radius-2 rod's curves: its ellipse's fast turns
/// are short, so a cut `10⁴` times as steep as it is wide lays 376 columns. A radius-20,000
/// rod's are led by the chord term, and its ellipse sags like a circle of radius `a` at its major
/// ends: at slope 2 the walk lays 3,731, at slope 5 more than [`FINEST_CIRCLE`], and the set
/// is `None`.
#[test]
fn a_steep_cut_of_a_large_rod_is_past_the_finest_sampling() {
    let cfg = TessConfig::default();
    let laid = |radius: f64, k: f64| {
        let (e, count, grid) = steep_ellipse(radius, k);
        walk(&cfg, &[e], count, grid).map(|m| m.len())
    };
    assert_eq!(laid(2.0, 1e4), Some(376));
    assert_eq!(laid(20_000.0, 2.0), Some(3731));
    assert_eq!(laid(20_000.0, 5.0), None);
}

/// A rod of radius 2 on the `z` axis at `(0, 3)`, from `z = −50` to `70`, less the wedge above the
/// plane `z = 10 + k·x` — the whole ellipse lies on its side — and the boolean's solids.
fn rod_sliced_lengthwise(k: f64) -> (Model, Vec<Handle<nacre_topo::Solid>>) {
    rod_sliced_from(k, [1.0, 0.0])
}

/// [`rod_sliced_lengthwise`], the rod's seam toward `seam`.
fn rod_sliced_from(k: f64, seam: [f64; 2]) -> (Model, Vec<Handle<nacre_topo::Solid>>) {
    use nacre_exact::Axis;
    use nacre_ops::{
        BoolKind, OpOutput, Operation, Ring2d, SketchFrame, apply, boolean, fixtures, from_paths,
    };
    let mut m = Model::new();
    let rod = fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 3.0, -50.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([seam[0], seam[1], 0.0]),
        2.0,
        120.0,
    )
    .solid;
    // The world `zx` frame: `u = z`, `v = x`, extruded along `+y`.
    let (low, high) = (10.0 - 3.0 * k, 10.0 + 3.0 * k);
    let pts = [(low, -3.0), (high, 3.0), (high, -3.0)]
        .map(|(u, v)| nacre_math::Point2::from_array([u, v]));
    let ring = Ring2d::polygon_decimal(pts.to_vec()).expect("a triangle");
    let profile = from_paths(vec![ring]).expect("one profile").remove(0);
    let frame = SketchFrame::world(&m, Axis::Y);
    let Ok(OpOutput::Extrude { solid: wedge, .. }) = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 6.0,
        },
    ) else {
        panic!("the wedge extrudes")
    };
    let out = boolean(&mut m, BoolKind::Cut, rod, wedge).expect("the rod cuts");
    (m, out)
}

/// **A thin band between an ellipse and the circle of its rod is drawn** — the ellipse is
/// cut finer than its circle where it turns faster ([`walk`]), and the circle stands on the
/// ellipse's face's columns with it ([`FaceThetas`]). A rod of radius 2 less a prism over an oblique plane through
/// its lower part, at slopes `1/20`, `1/2` and `2`, the band between the plane and the bottom rim
/// `0.004` and `1e-5` high at its lowest. Cut each on its own count, the two rims' samples stood on
/// no common ruling, and every facet across the band tilted by the offset sag over its height —
/// past the budget below about `0.008` at `1/20`, which the mesh refused.
#[test]
fn a_band_thin_between_an_ellipse_and_its_circle_is_drawn() {
    let cfg = TessConfig::default();
    let cuts = [
        (-0.046, 0.254),
        (-0.04999, 0.25001),
        (-1.496, 1.504),
        (-1.4999, 1.5001),
        (-5.994, 6.006),
        (-5.9999, 6.0001),
    ];
    for (low, high) in cuts {
        let (m, out) = rod_cut_obliquely(low, high);
        let t = tessellate_solids(&m, &out, &cfg)
            .unwrap_or_else(|e| panic!("cut from {low} to {high}: {e:?}"));
        let faults = crate::drawing_faults(&m, &t, &cfg);
        assert!(faults.is_empty(), "{low}..{high}: {faults:?}");
    }
}

/// A rod of radius 2 on the `z` axis at `(0, 3)`, `20` tall, less a prism over the oblique plane
/// through `z = low` at `x = −3` and `z = high` at `x = 3` — and the boolean's solids.
fn rod_cut_obliquely(low: f64, high: f64) -> (Model, Vec<Handle<nacre_topo::Solid>>) {
    use nacre_exact::Axis;
    use nacre_ops::{
        BoolKind, OpOutput, Operation, Ring2d, SketchFrame, apply, boolean, fixtures, from_paths,
    };
    let mut m = Model::new();
    let rod = fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 3.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        2.0,
        20.0,
    )
    .solid;
    // The world `zx` frame: `u = z`, `v = x`, extruded along `+y`.
    let pts = [(low, -3.0), (high, 3.0), (19.0, 3.0), (19.0, -3.0)]
        .map(|(u, v)| nacre_math::Point2::from_array([u, v]));
    let ring = Ring2d::polygon_decimal(pts.to_vec()).expect("a quadrilateral");
    let profile = from_paths(vec![ring]).expect("one profile").remove(0);
    let frame = SketchFrame::world(&m, Axis::Y);
    let Ok(OpOutput::Extrude { solid: prism, .. }) = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 6.0,
        },
    ) else {
        panic!("the prism extrudes")
    };
    let out = boolean(&mut m, BoolKind::Cut, rod, prism).expect("the rod cuts");
    (m, out)
}

/// **A vertex a ring passes twice on one turn stands at one `θ`, bitwise** — what makes its two
/// visits one chart point, and so a pinch the sweep is handed ([`shared_vertices`]). A ring of
/// samples on a real lateral leaves a vertex, wanders a few hundred steps of uneven size (each
/// under half a turn) and comes back to it — out and back on the same turn, or on round a whole
/// turn. Every visit of the vertex is then its first `θ` plus whole turns, bitwise. Summing the
/// steps' `f64` differences instead leaves the returns a few ulps apart.
#[test]
fn a_vertex_passed_twice_on_one_turn_has_one_theta() {
    use std::f64::consts::{PI, TAU};
    let m = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 4.0);
    let [fh] = laterals(&m, m.live_solids()[0])[..] else {
        panic!("one lateral");
    };
    let Some(cyl) = m.surface_cache(m.face(fh).surface).cylinder() else {
        panic!("a lateral");
    };
    let (o, x, y) = (
        cyl.axis().origin(),
        cyl.ref_dir(),
        cyl.axis().direction().cross(cyl.ref_dir()),
    );
    let mut t = Tessellation::default();
    let mut at = |a: f64| {
        t.vertices.push(TessVertex {
            pos: o + x * (5.0 * a.cos()) + y * (5.0 * a.sin()),
            origin: TessOrigin::OnFace {
                face: fh,
                uv: [0.0, 0.0],
            },
        })
    };
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    // The angle of `(3, −4)`, the rim point the wedge scoreboard pinches its lateral at.
    let home_angle = (-4.0f64).atan2(3.0);
    let home = at(home_angle);
    let mut ring = vec![home];
    for walk in 0..12 {
        let whole = walk % 3 == 2;
        let steps = 200 + (next() * 200.0) as usize;
        let reach = if whole { TAU } else { PI * (0.2 + next()) };
        for k in 1..steps {
            let s = k as f64 / steps as f64;
            let out = if whole {
                s * reach
            } else {
                reach * (1.0 - (2.0 * s - 1.0).abs())
            };
            ring.push(at(home_angle + out + 1e-3 * (next() - 0.5)));
        }
        ring.push(home);
    }
    let (thetas, _) = unwrapped_thetas(&t, cyl, &ring);
    let wrong: Vec<(usize, f64)> = ring
        .iter()
        .zip(&thetas)
        .enumerate()
        .filter(|&(_, (&h, _))| h == home)
        .filter_map(|(k, (_, &theta))| {
            let turns = ((theta - thetas[0]) / TAU).round();
            let want = thetas[0] + TAU * turns;
            (theta.to_bits() != want.to_bits()).then_some((k, theta - want))
        })
        .collect();
    assert!(wrong.is_empty(), "returns off their first θ: {wrong:?}");
}

/// **Every point of a lateral's chart stands at `r·(its angle + whole turns)`, bitwise — the
/// holes too.** A hole unwrapped on its own may land a turn away from its material and rides whole
/// turns into the outer ring's window; the ride is added to the ring's turn count ([`on_turn`]),
/// not as a distance to `v`, so a hole's point keeps the one spelling every other point has.
/// Added to `v` instead, `r·θ + k·τr` and `r·(θ + kτ)` part by an ulp here and there, and a vertex
/// a hole shares with another ring would stand at two chart points. Built the way
/// [`tessellate_solids`] builds them, on laterals whose holes ride (premise counted).
#[test]
fn a_lateral_chart_point_is_its_angle_plus_whole_turns() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    // A window through a boss of radius 3 — at `r = 1` (the shared `windowed_boss`) multiplying by
    // `r` is exact and the two spellings agree bitwise. `1.8² + 2.4² = 3²` keeps the corners
    // rational; the seam faces the window or turns away from it.
    let window = |m: &mut Model, seam_x: f64| -> Handle<Solid> {
        let boss = fixtures::cylinder_with_seam(
            m,
            Point3::from_array([0.0, 0.0, 0.0]),
            Vector3::from_array([0.0, 0.0, 1.0]),
            Vector3::from_array([seam_x, 0.0, 0.0]),
            3.0,
            4.0,
        )
        .solid;
        let cut = fixtures::cuboid(m, [1.5, -1.8, 1.5], [6.0, 1.8, 2.5]);
        boolean(m, BoolKind::Cut, boss, cut).expect("the window")[0]
    };
    type Build = fn(&mut Model, &dyn Fn(&mut Model, f64) -> Handle<Solid>);
    let shapes: [(&str, Build); 3] = [
        ("a window facing the seam", |m, w| {
            w(m, 1.0);
        }),
        ("a window away from the seam", |m, w| {
            w(m, -1.0);
        }),
        ("both rims cut", |m, _| {
            fixtures::cut_at_both_rims(m, BoolKind::Cut, -2.0);
        }),
    ];
    let cfg = TessConfig::default();
    let mut rode = 0usize;
    let mut wrong: Vec<String> = Vec::new();
    for (name, build) in shapes {
        let mut m = Model::new();
        build(&mut m, &window);
        let reach = m.reachable();
        let (live, mut sets) = theta_sets(&m, &cfg, &reach).expect("θ sets");
        let (t, cuts) = finish_polylines(&cfg, &m, &reach, &live, &mut sets, &mut HashMap::new());
        for &(fh, face) in &live {
            let Some(cyl) = m.surface_cache(face.surface).cylinder() else {
                continue;
            };
            let chart = cylinder_chart(&t, &m, face, cyl, cuts.get(&fh).cloned(), &sets.faces[&fh])
                .expect("a chart");
            let r = cyl.radius();
            for (ri, ring) in chart.rings.iter().enumerate() {
                let handles: Vec<Handle<TessVertex>> =
                    ring.iter().map(|&i| chart.handles[i]).collect();
                let own = ring_turns(&t, cyl, &handles);
                for (k, &i) in ring.iter().enumerate() {
                    let angle = own.angle[k];
                    let turns =
                        ((chart.uv[i][1] / r - angle) / std::f64::consts::TAU).round() as i64;
                    if ri > 0 && turns != own.turns[k] {
                        rode += 1;
                    }
                    if chart.uv[i][1].to_bits() != (r * on_turn(angle, turns)).to_bits() {
                        wrong.push(format!("{name}: ring {ri} position {k}"));
                    }
                }
            }
        }
    }
    assert!(rode > 0, "the premise: some hole rides a turn");
    assert!(
        wrong.is_empty(),
        "{} points off the spelling: {wrong:?}",
        wrong.len()
    );
}

/// **A hole rides the fewest whole turns that put its lowest `θ` at or above the outer ring's
/// lowest** ([`hole_ride`]), compared in the one spelling. Synthetic rings of one position each.
/// The ties come first: the hole's lowest point at the outer ring's lowest angle, a turn below it
/// in the counts, rides one turn — the quotient `(floor − lowest)/τ` rounds to a hair over one
/// there and its ceiling is two (premise asserted, so the fixture keeps its point). Then a hole
/// below the window, one already in it, and one far above, which rides down; and the one direction
/// spelled twice — a hole at `π` over an outer ring at `−π` is a tie at a turn below the counts'
/// difference (`π − τ` rounds to `−π`), the bracket's lower end, and the mirror rides one turn up.
#[test]
fn a_hole_rides_the_fewest_turns_that_put_it_in_the_outer_window() {
    use std::f64::consts::{PI, TAU};
    let ring = |angle: f64, turns: i64| RingTurns {
        angle: vec![angle],
        turns: vec![turns],
        total: 0,
    };
    let quotient = |(ao, no): (f64, i64), (ah, nh): (f64, i64)| {
        ((on_turn(ao, no) - on_turn(ah, nh)) / TAU).ceil() as i64
    };
    for (outer, hole) in [((2.527, 1), (2.527, 0)), ((-2.184, 0), (-2.184, -1))] {
        assert_eq!(
            quotient(outer, hole),
            2,
            "the premise: the quotient's ceiling rides {hole:?} a turn too many"
        );
        let (o, h) = (ring(outer.0, outer.1), ring(hole.0, hole.1));
        assert_eq!(hole_ride(&o, &h), Some(1), "{outer:?} {hole:?}");
    }
    for (outer, hole, want) in [
        ((1.0, 0), (-1.0, 0), 1),
        ((-1.0, 0), (1.0, 0), 0),
        ((0.5, 0), (0.5, 3), -3),
        ((0.5, 0), (-0.5, 3), -2),
        ((-PI, 0), (PI, 0), -1),
        ((PI, 0), (-PI, 0), 1),
    ] {
        let (o, h) = (ring(outer.0, outer.1), ring(hole.0, hole.1));
        assert_eq!(hole_ride(&o, &h), Some(want), "{outer:?} {hole:?}");
    }
    assert_eq!(
        hole_ride(&ring(0.0, 0), &ring(f64::NAN, 0)),
        None,
        "a NaN angle"
    );
}
