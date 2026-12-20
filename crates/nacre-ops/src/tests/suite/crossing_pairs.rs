//! A vertex on a plane and two cylinders, named by the first cylinder's chart order and realized
//! from that one statement — pairs on parallel axes the suite did not hold, and pairs whose axes
//! cross.

use super::*;
use nacre_exact::{Angle, Isometry, Rat, Rotation};
use nacre_topo::PointCache;

fn turn(axis: Axis, deg: i128) -> Isometry {
    Isometry::rotation(Rotation {
        axis,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
    })
}

fn shift(by: [i128; 3]) -> Isometry {
    Isometry::translation(by.map(Rat::from_int))
}

/// Two quarter arcs of radius 5 between `(0, 0)` and `(5, 5)`: a leaf with two arc–arc corners.
fn leaf_profile() -> Profile2d {
    stated(vec![
        arc_turns(p2(5.0, 0.0), p2(0.0, 0.0), -1),
        arc_turns(p2(0.0, 5.0), p2(5.0, 5.0), -1),
    ])
    .expect("a leaf")
    .remove(0)
}

fn extruded(m: &mut Model, frame: SketchFrame, profile: Profile2d, dist: f64) -> Handle<Solid> {
    let OpOutput::Extrude { solid, .. } = apply(
        m,
        &Operation::Extrude {
            frame,
            profile,
            dist,
        },
    )
    .expect("the profile extrudes") else {
        unreachable!()
    };
    solid
}

/// Every vertex of `s`, once.
fn vertices_of(m: &Model, s: Handle<Solid>) -> Vec<Handle<Vertex>> {
    let mut out = Vec::new();
    for &fh in &m.shell(m.solid(s).outer).faces {
        let f = m.face(fh);
        for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
            for he in &lp.half_edges {
                for vh in m.edge(he.edge).vertices {
                    if !out.contains(&vh) {
                        out.push(vh);
                    }
                }
            }
        }
    }
    out
}

/// Every corner of the leaf `s` is a cylinder pair, realized, and its cache what the definition
/// answers again; the count is returned.
fn every_corner_is_realized(name: &str, m: &Model, s: Handle<Solid>) -> usize {
    let corners = vertices_of(m, s);
    for &vh in &corners {
        assert!(
            matches!(m.vertex(vh), Vertex::CylinderPair { .. }),
            "{name}"
        );
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
            "{name}: {:?}",
            m.vertex_cache(vh)
        );
        let again = crate::realize_vertex(m, vh, crate::Precision::NearestF64)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .to_f64()
            .map(|(x, _)| x);
        assert_eq!(again, Some(m.vertex_point(vh).as_array()), "{name}");
    }
    let audit = crate::realize::audit_vertex_caches(m, corners.iter().copied());
    assert!(
        audit.mismatches.is_empty(),
        "{name}: {:?}",
        audit.mismatches
    );
    corners.len()
}

/// A leaf raised on every face of `block`, then carried by `moves`.
fn leaves_on_every_face(name: &str, m: &mut Model, block: Handle<Solid>, moves: &[Isometry]) {
    let faces = m.shell(m.solid(block).outer).faces.clone();
    assert_eq!(faces.len(), 6);
    let mut corners = 0;
    for fh in faces {
        let frame = crate::face_sketch_frame(m, fh).expect("a planar live face");
        let mut leaf = extruded(m, frame, leaf_profile(), 2.0);
        for iso in moves {
            leaf = fixtures::xf(m, leaf, *iso);
        }
        corners += every_corner_is_realized(name, m, leaf);
    }
    assert_eq!(corners, 24, "{name}");
    assert!(
        nacre_validate::validate(m).is_empty(),
        "{name}: {:?}",
        nacre_validate::validate(m)
    );
}

/// **A parallel pair's plane answers for itself, whatever chain it sits on.** A leaf's walls share
/// one motion, and its base cap is the face it stands on: after the leaf is carried again the cap
/// is a plane neither the walls' frame nor the world states exactly. The corners' order is the
/// walls' alone, and the cap only picks the point on each ruling.
#[test]
fn a_leaf_on_a_turned_box_is_carried_again() {
    for (name, moves) in [
        ("moved", vec![shift([3, -7, 4])]),
        ("turned 30° about z", vec![turn(Axis::Z, 30)]),
        (
            "moved, then turned 30° about z",
            vec![shift([3, -7, 4]), turn(Axis::Z, 30)],
        ),
    ] {
        let mut m = Model::new();
        let block = crate::fixtures::cuboid(&mut m, [-10.0, -10.0, -10.0], [10.0, 10.0, 10.0]);
        let block = fixtures::xf(&mut m, block, turn(Axis::X, 30));
        leaves_on_every_face(name, &mut m, block, &moves);
    }
}

/// **The same on a box whose motion folds**: moved and turned a quarter, its faces are stated in
/// the world, and a leaf on one has walls on the sketch's frame and a cap on the box's node.
#[test]
fn a_leaf_stands_on_every_face_of_a_quarter_turned_box() {
    let mut m = Model::new();
    let block = crate::fixtures::cuboid(&mut m, [-10.0, -10.0, -10.0], [10.0, 10.0, 10.0]);
    let block = fixtures::xf(&mut m, block, shift([1, 2, 3]));
    let block = fixtures::xf(&mut m, block, turn(Axis::Y, 90));
    leaves_on_every_face("a quarter turn", &mut m, block, &[]);
}

fn circle_at(center: [f64; 2], radius: f64) -> Profile2d {
    stated(vec![circle(nacre_math::Point2::from_array(center), radius)])
        .expect("a circle")
        .remove(0)
}

/// The lateral surface of a solid with one cylinder, and the plane of its cap at height `z` of
/// the frame it was extruded in (told apart by the cached point of a cap vertex).
fn lateral_of(m: &Model, s: Handle<Solid>) -> Handle<Surface> {
    m.shell(m.solid(s).outer)
        .faces
        .iter()
        .map(|&fh| m.face(fh).surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("a lateral face")
}

fn planes_of(m: &Model, s: Handle<Solid>) -> Vec<Handle<Surface>> {
    m.shell(m.solid(s).outer)
        .faces
        .iter()
        .map(|&fh| m.face(fh).surface)
        .filter(|&h| matches!(m.surface(h), Surface::Plane { .. }))
        .collect()
}

/// Push a cylinder-pair definition through the funnel and hand back the vertex.
fn pair_vertex(
    m: &mut Model,
    plane: Handle<Surface>,
    a: Handle<Surface>,
    b: Handle<Surface>,
    rank: u8,
) -> Handle<Vertex> {
    let cylinders = if a.index() < b.index() {
        [a, b]
    } else {
        [b, a]
    };
    crate::realize::push_vertex_realized(
        m,
        Vertex::CylinderPair {
            plane,
            cylinders,
            rank,
        },
        PointCache::Unrealized {
            value: Point3::from_array([0.0; 3]),
        },
        crate::realize::ChainLink::Fresh,
    )
}

/// The pair's points on `plane`, by rank until the definition names none: each realized in the
/// cache, the same at 256 bits, and the cache what the definition answers again.
fn pair_points(
    m: &mut Model,
    plane: Handle<Surface>,
    a: Handle<Surface>,
    b: Handle<Surface>,
) -> Vec<(Handle<Vertex>, [f64; 3])> {
    let mut out = Vec::new();
    for rank in 0..8 {
        let vh = pair_vertex(m, plane, a, b, rank);
        if matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }) {
            assert_eq!(
                crate::realize_vertex(m, vh, crate::Precision::NearestF64).err(),
                Some(crate::RealizeError::NoCurvedPoint),
                "rank {rank}"
            );
            break;
        }
        assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
        let p = m.vertex_point(vh).as_array();
        let deep = crate::realize_vertex(m, vh, crate::Precision::Bits(256))
            .expect("realized at 256 bits")
            .to_f64()
            .map(|(x, _)| x);
        assert_eq!(deep, Some(p), "rank {rank}");
        out.push((vh, p));
    }
    let audit = crate::realize::audit_vertex_caches(m, out.iter().map(|(vh, _)| *vh));
    assert!(audit.mismatches.is_empty(), "{:?}", audit.mismatches);
    out
}

fn close(got: [f64; 3], want: [f64; 3]) -> bool {
    (0..3).all(|k| (got[k] - want[k]).abs() < 1e-12)
}

/// **A shared ruling whose foot is no rational is replayed as it is stated.** Radius 5 about the
/// `z` axis and radius 4 about its parallel through `(6, 0)`: the rulings stand at `x = 15/4`,
/// `y = ±√175/4`. Unmoved, and both turned 30° about `x` by one motion.
#[test]
fn a_parallel_pair_with_irrational_feet_is_realized() {
    let y = 175f64.sqrt() / 4.0;
    for turned in [false, true] {
        let mut m = Model::new();
        let frame = SketchFrame::world(&m, Axis::Z);
        let a = extruded(&mut m, frame, circle_at([0.0, 0.0], 5.0), 3.0);
        let b = extruded(&mut m, frame, circle_at([6.0, 0.0], 4.0), 3.0);
        let (a, b) = if turned {
            let iso = turn(Axis::X, 30);
            (fixtures::xf(&mut m, a, iso), fixtures::xf(&mut m, b, iso))
        } else {
            (a, b)
        };
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        let back = turn(Axis::X, -30);
        let mut seen = 0;
        for cap in planes_of(&m, a) {
            let got = pair_points(&mut m, cap, la, lb);
            assert_eq!(got.len(), 2, "turned: {turned}");
            for (vh, p) in got {
                let exact = crate::realize_vertex(&m, vh, crate::Precision::NearestF64)
                    .expect("realized")
                    .is_exact();
                assert!(!exact, "an irrational foot has no exact point");
                // Back in the frame the circles were drawn in.
                let q = if turned { back.point_approx(p) } else { p };
                assert!((q[0] - 3.75).abs() < 1e-12 && (q[1].abs() - y).abs() < 1e-12);
                assert!(q[2].abs() < 1e-12 || (q[2] - 3.0).abs() < 1e-12);
                seen += 1;
            }
        }
        assert_eq!(seen, 4, "turned: {turned}");
    }
}

/// **The same on a datum whose name is wider than `Rat`**: the plane through three corners of a
/// box stated in long decimals. The leaf's base cap is that plane, which no frame reads as
/// rationals `Rat` holds.
#[test]
fn a_leaf_stands_on_a_wide_datum() {
    let mut m = Model::new();
    let block = crate::fixtures::cuboid(
        &mut m,
        [0.1234567890123456, 0.2345678901234567, 0.3456789012345678],
        [1.1111111111111112, 2.2222222222222223, 3.3333333333333335],
    );
    let corners = vertices_of(&m, block);
    let mut raised = 0;
    for i in 0..corners.len() {
        for j in (i + 1)..corners.len() {
            for k in (j + 1)..corners.len() {
                let mut t = [corners[i], corners[j], corners[k]];
                t.sort_by_key(|v| v.index());
                if !m
                    .plane_name_through(t)
                    .is_some_and(|n| n.narrow().is_none())
                {
                    continue;
                }
                let Ok(OpOutput::DatumPlane { frame, plane, .. }) = apply(
                    &mut m,
                    &Operation::DatumPlane {
                        def: crate::DatumDef::ThroughVertices(t),
                    },
                ) else {
                    continue;
                };
                assert!(m.surface_name(plane).is_some_and(|n| n.narrow().is_none()));
                let leaf = extruded(&mut m, frame, leaf_profile(), 2.0);
                assert_eq!(every_corner_is_realized("a wide datum", &m, leaf), 4);
                raised += 1;
            }
        }
    }
    assert!(raised > 0, "no triple of corners names a wide plane");
}

/// A cylinder of `radius` about the world `z` axis from `z = 0` to `z = 3`, and one of
/// `other` about the world `x` axis: `(the z solid, the x solid)`.
fn crossing_cylinders(m: &mut Model, radius: f64, other: f64) -> (Handle<Solid>, Handle<Solid>) {
    let frame = SketchFrame::world(m, Axis::Z);
    let a = extruded(m, frame, circle_at([0.0, 0.0], radius), 3.0);
    let frame = SketchFrame::world(m, Axis::X);
    let b = extruded(m, frame, circle_at([0.0, 0.0], other), 3.0);
    (a, b)
}

/// The caps of the `z` cylinder `s`, lower first, told apart by a cached corner of each.
fn caps_low_high(m: &Model, s: Handle<Solid>) -> [Handle<Surface>; 2] {
    let mut caps: Vec<(f64, Handle<Surface>)> = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .filter(|&&fh| matches!(m.surface(m.face(fh).surface), Surface::Plane { .. }))
        .map(|&fh| {
            let f = m.face(fh);
            (
                m.vertex_point(m.he_start(f.outer.half_edges[0]))[2],
                f.surface,
            )
        })
        .collect();
    caps.sort_by(|x, y| x.0.total_cmp(&y.0));
    assert_eq!(caps.len(), 2);
    [caps[0].1, caps[1].1]
}

/// `got` is `want`, in any order.
fn same_set(got: &[(Handle<Vertex>, [f64; 3])], want: &[[f64; 3]]) -> bool {
    got.len() == want.len()
        && want
            .iter()
            .all(|w| got.iter().filter(|(_, p)| close(*p, *w)).count() == 1)
}

fn signs(x: f64, y: f64, z: f64) -> Vec<[f64; 3]> {
    vec![[x, y, z], [-x, y, z], [x, -y, z], [-x, -y, z]]
}

fn is_exact(m: &Model, vh: Handle<Vertex>) -> bool {
    crate::realize_vertex(m, vh, crate::Precision::NearestF64)
        .expect("realized")
        .is_exact()
}

/// **A plane across two crossing cylinders names four points, each by its rank.** `x² + y² = 25`
/// and `y² + z² = 16`: on `z = 3` the points are `(±√18, ±√7, 3)`, roots of a quartic with no
/// rational among them; on `z = 0` they are `(±3, ±4, 0)`, exact. A rank past the fourth names no
/// point.
#[test]
fn crossing_cylinders_are_realized_by_rank() {
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    let [low, high] = caps_low_high(&m, a);
    let got = pair_points(&mut m, high, la, lb);
    assert!(
        same_set(&got, &signs(18f64.sqrt(), 7f64.sqrt(), 3.0)),
        "{got:?}"
    );
    assert!(got.iter().all(|(vh, _)| !is_exact(&m, *vh)));
    let got = pair_points(&mut m, low, la, lb);
    assert!(same_set(&got, &signs(3.0, 4.0, 0.0)), "{got:?}");
    assert!(got.iter().all(|(vh, _)| is_exact(&m, *vh)));
}

/// **A plane that holds a curve of the pair names no point.** Two cylinders of one radius on
/// meeting axes share two ellipses, each in a diagonal plane.
#[test]
fn a_plane_holding_the_pairs_ellipse_names_no_point() {
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 5.0);
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    // A wedge on the `zx` plane with one wall on a diagonal through the origin.
    let frame = SketchFrame::world(&m, Axis::Y);
    let wedge = extruded(
        &mut m,
        frame,
        Profile2d::polygon(vec![p2(0.0, 0.0), p2(4.0, 4.0), p2(0.0, 4.0)]).expect("a triangle"),
        1.0,
    );
    let zero = Rat::from_int(0);
    let diagonal = planes_of(&m, wedge)
        .into_iter()
        .find(|&h| {
            crate::planes::world_narrow(&m, h)
                .is_ok_and(|c| c[0] != zero && c[2] != zero && c[1] == zero && c[3] == zero)
        })
        .expect("the diagonal wall");
    assert!(pair_points(&mut m, diagonal, la, lb).is_empty());
}

/// **The pair is read where it is stated, so a turn off the quarters keeps its points.** Both
/// solids take one 30° turn: about an axis along the cap's normal the cap keeps its statement
/// while the cylinders take the node, and about another axis the cap takes the node with them.
#[test]
fn crossing_cylinders_turned_off_the_quarters_keep_their_points() {
    for (name, iso) in [
        (
            "about the cap's normal",
            Isometry::rotation(Rotation {
                axis: Axis::Z,
                pivot: [Rat::from_int(1), Rat::from_int(2), Rat::from_int(0)],
                angle: Angle::from_deg(Rat::from_int(30)).expect("an angle"),
            }),
        ),
        ("about x", turn(Axis::X, 30)),
    ] {
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
        let (a, b) = (fixtures::xf(&mut m, a, iso), fixtures::xf(&mut m, b, iso));
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        assert_eq!(
            m.surface_motion(la),
            m.surface_motion(lb),
            "{name}: one node"
        );
        assert!(
            m.world_cylinder_rat(la).is_err(),
            "{name}: no world statement"
        );
        let moved = |p: Vec<[f64; 3]>| -> Vec<[f64; 3]> {
            p.into_iter().map(|q| iso.point_approx(q)).collect()
        };
        let mut seen = 0;
        for cap in planes_of(&m, a) {
            let got = pair_points(&mut m, cap, la, lb);
            let (high, low) = (
                moved(signs(18f64.sqrt(), 7f64.sqrt(), 3.0)),
                moved(signs(3.0, 4.0, 0.0)),
            );
            assert!(
                same_set(&got, &high) || same_set(&got, &low),
                "{name}: {got:?}"
            );
            seen += got.len();
        }
        assert_eq!(seen, 8, "{name}");
    }
}

/// **A point with rational coordinates is exact**, in the world and through a chain that folds.
#[test]
fn rational_points_of_crossing_cylinders_are_exact() {
    for moves in [vec![], vec![shift([1, -2, 3]), turn(Axis::Y, 90)]] {
        let mut m = Model::new();
        let (mut a, mut b) = crossing_cylinders(&mut m, 5.0, 5.0);
        for iso in &moves {
            (a, b) = (fixtures::xf(&mut m, a, *iso), fixtures::xf(&mut m, b, *iso));
        }
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        let want = |z: f64, x: f64, y: f64| -> Vec<[f64; 3]> {
            signs(x, y, z)
                .into_iter()
                .map(|p| moves.iter().fold(p, |q, iso| iso.point_approx(q)))
                .collect()
        };
        let mut seen = 0;
        for cap in planes_of(&m, a) {
            let got = pair_points(&mut m, cap, la, lb);
            // `z = 3`: `(±3, ±4, 3)`. `z = 0`: the second cylinder touches the plane's circle
            // at `(0, ±5, 0)`, two points.
            let touching: Vec<[f64; 3]> = want(0.0, 0.0, 5.0)
                .into_iter()
                .take(1)
                .chain(want(0.0, 0.0, -5.0).into_iter().take(1))
                .collect();
            assert!(
                same_set(&got, &want(3.0, 3.0, 4.0)) || same_set(&got, &touching),
                "{got:?}"
            );
            assert!(got.iter().all(|(vh, _)| is_exact(&m, *vh)));
            seen += got.len();
        }
        assert_eq!(seen, 6);
    }
}

/// How far `p` is from lying on the world statement of the cylinder `h`.
fn off_cylinder(m: &Model, h: Handle<Surface>, p: [f64; 3]) -> f64 {
    let c = m.world_cylinder_rat(h).expect("a world statement");
    let f = |r: Rat| r.to_f64();
    let (o, d) = (c.origin().map(f), c.dir().map(f));
    let w = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let across2 = dot(w, w) - dot(w, d) * dot(w, d) / dot(d, d);
    (across2.sqrt() - c.radius_f64().expect("a radius")).abs()
}

fn off_plane(m: &Model, h: Handle<Surface>, p: [f64; 3]) -> f64 {
    let c = crate::planes::world_narrow(m, h)
        .expect("a world name")
        .map(|r| r.to_f64());
    let n = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    ((c[0] * p[0] + c[1] * p[1] + c[2] * p[2] + c[3]) / n).abs()
}

/// The pair's points on `plane`, each checked to lie on the three carriers' world statements
/// and apart from the others.
fn world_pair_points(
    m: &mut Model,
    plane: Handle<Surface>,
    a: Handle<Surface>,
    b: Handle<Surface>,
) -> usize {
    let got = pair_points(m, plane, a, b);
    for (i, (_, p)) in got.iter().enumerate() {
        assert!(off_cylinder(m, a, *p) < 1e-9 && off_cylinder(m, b, *p) < 1e-9);
        assert!(off_plane(m, plane, *p) < 1e-9);
        assert!(
            got[..i].iter().all(|(_, q)| !close(*p, *q)),
            "one point twice"
        );
    }
    got.len()
}

/// **A pair is read where both cylinders are stated.** A motion that folds restates the surface,
/// so the relation of two axes is the world's, not the drawn directions': two cylinders drawn
/// about `z`, one then turned a quarter, cross; one drawn about `x` and turned a quarter onto `z`
/// runs parallel to one that was not moved. A cylinder on a turn off the quarters is stated before
/// its node, and with a partner that is not on that node the pair names no point.
#[test]
fn a_pair_is_read_where_both_cylinders_are_stated() {
    // Drawn alike, crossing in the world.
    let mut m = Model::new();
    let frame = SketchFrame::world(&m, Axis::Z);
    let a = extruded(&mut m, frame, circle_at([0.0, 0.0], 5.0), 3.0);
    let b = extruded(&mut m, frame, circle_at([0.0, 0.0], 4.0), 3.0);
    let b = fixtures::xf(&mut m, b, turn(Axis::Y, 90));
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    assert_eq!(m.cylinder_pair_relation(la, lb), Some(false));
    let [low, high] = caps_low_high(&m, a);
    assert_eq!(world_pair_points(&mut m, high, la, lb), 4);
    assert_eq!(world_pair_points(&mut m, low, la, lb), 4);

    // Drawn across each other, parallel in the world.
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
    let b = fixtures::xf(&mut m, b, turn(Axis::Y, 90));
    let b = fixtures::xf(&mut m, b, shift([6, 0, 0]));
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    assert_eq!(m.cylinder_pair_relation(la, lb), Some(true));
    for cap in caps_low_high(&m, a) {
        assert_eq!(world_pair_points(&mut m, cap, la, lb), 2);
    }

    // One of the two is on a node the other is not on.
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
    let b = fixtures::xf(&mut m, b, turn(Axis::X, 30));
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    assert_ne!(m.surface_motion(la), m.surface_motion(lb));
    let [_, high] = caps_low_high(&m, a);
    assert!(pair_points(&mut m, high, la, lb).is_empty());
}

/// **A crossing pair's plane is read in the pair's frame, or the vertex names no point.** The
/// order of a crossing pair's points is the plane's too, so a plane the frame does not state
/// exactly is not ranked on an approximation: the faces of a box turned 30° against cylinders in
/// the world, and the faces of a box in the world against cylinders turned 30°. A box moved by a
/// motion that folds is stated in the world like the cylinders, and is read.
#[test]
fn a_crossing_pairs_plane_is_read_in_the_pairs_frame() {
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    let block = crate::fixtures::cuboid(&mut m, [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]);
    let moved = fixtures::xf(&mut m, block, shift([0, 0, 1]));
    let mut seen = 0;
    for plane in planes_of(&m, moved) {
        seen += world_pair_points(&mut m, plane, la, lb);
    }
    // x = ±1: (±1, ±√24, ±√(16 − 24)) is no point; y = ±1 and z = 0, 2: four each.
    assert_eq!(seen, 16);
    let turned = fixtures::xf(&mut m, moved, turn(Axis::X, 30));
    for plane in planes_of(&m, turned) {
        assert!(pair_points(&mut m, plane, la, lb).is_empty());
    }

    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
    let iso = turn(Axis::X, 30);
    let (a, b) = (fixtures::xf(&mut m, a, iso), fixtures::xf(&mut m, b, iso));
    let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
    let block = crate::fixtures::cuboid(&mut m, [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]);
    let mut unread = 0;
    for plane in planes_of(&m, block) {
        // A face across the turn's axis is fixed by it, and read; the others are not.
        let c = crate::planes::world_narrow(&m, plane).expect("a world name");
        let got = pair_points(&mut m, plane, la, lb);
        if c[0] == Rat::from_int(0) {
            assert!(got.is_empty(), "{got:?}");
            unread += 1;
        }
    }
    assert_eq!(unread, 4);
}

/// **A lens far below the unit extrudes.** Its two corners are ranked on stated numbers, so the
/// size of the circles does not reach a refusal: the sketch is the leaf at `10⁻¹²`.
#[test]
fn a_lens_at_a_trillionth_extrudes() {
    let s = 1e-12;
    let mut m = Model::new();
    let edges = vec![
        arc_turns(p2(5.0 * s, 0.0), p2(0.0, 0.0), -1),
        arc_turns(p2(0.0, 5.0 * s), p2(5.0 * s, 5.0 * s), -1),
    ];
    let profile = stated(edges).expect("a lens").remove(0);
    let frame = SketchFrame::world(&m, Axis::Z);
    apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 1.0,
        },
    )
    .expect("the lens extrudes");
}
