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
            crate::planes::world_narrow::<nacre_exact::Rat>(&m, h)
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

/// How far `p` is from lying on the cylinder `h`, where its cache puts it.
fn off_cylinder(m: &Model, h: Handle<Surface>, p: [f64; 3]) -> f64 {
    let c = m.surface_cache(h).cylinder().expect("a cylinder cache");
    (c.axis().distance(Point3::from_array(p)) - c.radius()).abs()
}

fn off_plane(m: &Model, h: Handle<Surface>, p: [f64; 3]) -> f64 {
    let plane = m.surface_cache(h).plane().expect("a plane cache");
    plane.distance(Point3::from_array(p))
}

/// The pair's points on `plane`, each checked to lie on the three carriers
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

/// `s` turned 30° about `axis`: by one turn, or past statement.
fn thirty(m: &mut Model, s: Handle<Solid>, axis: Axis, stated: bool) -> Handle<Solid> {
    if stated {
        return fixtures::xf(m, s, turn(axis, 30));
    }
    crate::fixtures::turned_past_statement(m, s, axis, 30, [Rat::from_int(0); 3])
}

/// **A pair is read where both cylinders are stated.** A motion that folds restates the surface,
/// so the relation of two axes is the world's, not the drawn directions': two cylinders drawn
/// about `z`, one then turned a quarter, cross; one drawn about `x` and turned a quarter onto `z`
/// runs parallel to one that was not moved. A cylinder turned off the quarters is stated in the world
/// too; one turned past statement is stated before its node alone, and with a partner that is not on
/// that node the pair names no point.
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

    // One of the two is on a node the other is not on: turned about itself, it is where it was.
    for (stated, points) in [(true, 4), (false, 0)] {
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
        let b = thirty(&mut m, b, Axis::X, stated);
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        assert_ne!(m.surface_motion(la), m.surface_motion(lb));
        let [_, high] = caps_low_high(&m, a);
        assert_eq!(world_pair_points(&mut m, high, la, lb), points);
    }
}

/// **A crossing pair's plane is read in the pair's frame, or the vertex names no point.** The
/// order of a crossing pair's points is the plane's too, so a plane the frame does not state
/// exactly is not ranked on an approximation: the faces of a box turned 30° past statement against
/// cylinders in the world, and the faces of a box in the world against cylinders turned so. A box or
/// a pair moved by a motion that folds, or by a stated turn, is stated in the world, and is read.
#[test]
fn a_crossing_pairs_plane_is_read_in_the_pairs_frame() {
    let build = || {
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        let block = crate::fixtures::cuboid(&mut m, [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]);
        let moved = fixtures::xf(&mut m, block, shift([0, 0, 1]));
        (m, la, lb, moved)
    };
    let (mut m, la, lb, moved) = build();
    let mut seen = 0;
    for plane in planes_of(&m, moved) {
        seen += world_pair_points(&mut m, plane, la, lb);
    }
    // x = ±1: (±1, ±√24, ±√(16 − 24)) is no point; y = ±1 and z = 0, 2: four each.
    assert_eq!(seen, 16);
    // A wall turned about `x` keeps its distance from it, and the smaller cylinder's two rulings on
    // it still cross the larger at two heights each.
    for (stated, points) in [(true, 16), (false, 0)] {
        let (mut m, la, lb, moved) = build();
        let turned = thirty(&mut m, moved, Axis::X, stated);
        let mut seen = 0;
        for plane in planes_of(&m, turned) {
            seen += world_pair_points(&mut m, plane, la, lb);
        }
        assert_eq!(seen, points, "stated: {stated}");
    }

    for (stated, points) in [(true, 16), (false, 0)] {
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 5.0, 4.0);
        let [a, b] = [a, b].map(|s| thirty(&mut m, s, Axis::X, stated));
        let (la, lb) = (lateral_of(&m, a), lateral_of(&m, b));
        assert_eq!(m.surface_motion(la), m.surface_motion(lb));
        let block = crate::fixtures::cuboid(&mut m, [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]);
        let mut seen = 0;
        for plane in planes_of(&m, block) {
            seen += world_pair_points(&mut m, plane, la, lb);
        }
        assert_eq!(seen, points, "stated: {stated}");
    }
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

/// Push a pair-curve definition through the funnel and hand back the vertex.
fn curve_vertex(m: &mut Model, cylinders: [Handle<Surface>; 2], rank: u8) -> Handle<Vertex> {
    crate::realize::push_vertex_realized(
        m,
        Vertex::PairCurve { cylinders, rank },
        PointCache::Unrealized {
            value: Point3::from_array([0.0; 3]),
        },
        crate::realize::ChainLink::Fresh,
    )
}

/// The lateral of a closed cylinder of `radius` from `base` along `axis` — a world statement.
fn world_lateral(m: &mut Model, base: [f64; 3], axis: [f64; 3], radius: f64) -> Handle<Surface> {
    let c = crate::fixtures::cylinder(
        m,
        Point3::from_array(base),
        Vector3::from_array(axis),
        radius,
        3.0,
    );
    m.face(c.lateral).surface
}

/// A cylinder of radius `rad` about `dir` through `at`, stated in the world and carried by
/// `motion`, its cache the world one `cache_at`/`cache_dir`/`cache_ref` — pushed directly, for a
/// chain `transform` does not write.
fn stated_lateral(
    m: &mut Model,
    (at, dir, ref_dir): ([i128; 3], [i128; 3], [i128; 3]),
    rad: i128,
    motion: Option<Handle<nacre_topo::MotionNode>>,
    cache_at: [f64; 3],
) -> Handle<Surface> {
    let r = |v: [i128; 3]| v.map(Rat::from_int);
    let f = |v: [i128; 3]| Vector3::from_array(v.map(|x| x as f64));
    m.push_cylinder(
        nacre_geom::Cylinder::from_axis(
            Point3::from_array(cache_at),
            f(dir),
            f(ref_dir),
            rad as f64,
        )
        .expect("a cylinder"),
        nacre_topo::CylinderRat::new(
            r(at),
            r(dir),
            r(ref_dir),
            nacre_exact::BigRat::square_of(Rat::from_int(rad)),
        )
        .expect("a statement"),
        motion,
    )
}

/// The world pair's vertex points as `pair_curve` lists them — read here from the two world
/// statements, apart from the door the realization reads.
fn curve_points(m: &Model, c: [Handle<Surface>; 2]) -> Vec<nacre_exact::cylinder_pair::CurvePoint> {
    use nacre_exact::cylinder_pair::{PairCurve, pair_curve};
    let w = |h| m.world_cylinder_rat(h).expect("a world statement");
    match pair_curve(&w(c[0]), &w(c[1])) {
        PairCurve::Curve { points, .. } => points,
        other => panic!("not a curve: {other:?}"),
    }
}

/// **A pair-curve vertex is its curve's point at its rank.** Three world pairs read by
/// `pair_curve`: radius 2 about `z` and about `x`, whose curve crosses itself at `(0, ±2, 0)`;
/// radius 5 about `z` and 2 about `x`, two closed loops with one anchor each, irrational; radius 2
/// about `z` and 1 about the line `y = 3`, which touch at one point and nowhere else. Each point
/// the curve has for a vertex is realized — the same at 256 bits, on both cylinders, the nearest
/// `f64` of the point the curve lists — and the touching point and the rank past the last name
/// no point.
#[test]
fn a_pair_curve_vertex_is_its_curves_point_by_rank() {
    use nacre_exact::cylinder_pair::PointKind;
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (mut exact, mut approached) = (0, 0);
    for (what, (rz, rx, xat), want) in [
        ("crossing", (2.0, 2.0, [0.0; 3]), 2),
        ("through", (5.0, 2.0, [0.0; 3]), 2),
        ("touching", (2.0, 1.0, [0.0, 3.0, 0.0]), 0),
    ] {
        let mut m = Model::new();
        let c = [
            world_lateral(&mut m, [0.0; 3], z, rz),
            world_lateral(&mut m, xat, x, rx),
        ];
        let listed = curve_points(&m, c);
        let mut realized = Vec::new();
        for rank in 0..=listed.len() {
            let vh = curve_vertex(&mut m, c, rank as u8);
            let named = listed.get(rank).filter(|p| p.kind != PointKind::Isolated);
            let Some(point) = named else {
                assert!(
                    matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }),
                    "{what} {rank}"
                );
                assert_eq!(
                    crate::realize_vertex(&m, vh, crate::Precision::NearestF64).err(),
                    Some(crate::RealizeError::NoPoint),
                    "{what} {rank}"
                );
                continue;
            };
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
                "{what} {rank}"
            );
            let p = m.vertex_point(vh).as_array();
            let deep = crate::realize_vertex(&m, vh, crate::Precision::Bits(256))
                .expect("realized at 256 bits")
                .to_f64()
                .map(|(x, _)| x);
            assert_eq!(deep, Some(p), "{what} {rank}");
            let nearest = point
                .at
                .each_ref()
                .map(|c| c.nearest_f64().expect("a coordinate"));
            assert_eq!(
                p.map(f64::to_bits),
                nearest.map(f64::to_bits),
                "{what} {rank}"
            );
            assert!(off_cylinder(&m, c[0], p) < 1e-9 && off_cylinder(&m, c[1], p) < 1e-9);
            if is_exact(&m, vh) {
                exact += 1;
            } else {
                approached += 1;
            }
            realized.push(vh);
        }
        assert_eq!(realized.len(), want, "{what}");
        let audit = crate::realize::audit_vertex_caches(&m, realized.iter().copied());
        assert!(
            audit.mismatches.is_empty(),
            "{what}: {:?}",
            audit.mismatches
        );
    }
    assert!(
        exact > 0 && approached > 0,
        "exact {exact}, approached {approached}"
    );
}

/// **A pair-curve vertex moves with its pair.** The crossing pair of radius 2 about `z` and `x`:
/// - both on one translation node, pushed so (a `transform` would restate them in the world):
///   read in their own frame through that node, exact, at the moved points;
/// - both turned 30° about `z` by one `transform`: read in their frame and replayed, on both
///   moved caches;
/// - both behind a 30° turn and 69 or 199 translations — past the cost cap by the carriers' sum,
///   or by one carrier: the points the cheap road must replay stop at `Ceiling`, by name, and the
///   paid road answers; the rank past the last names no point at any depth;
/// - one cylinder behind such a chain and one in the world: read in the world, where the chain is
///   one stated map however deep it is; with the turn past statement no frame reads the pair, at any
///   depth;
/// - one cylinder behind 70 or 200 translation nodes, which fold, and one in the world: read in
///   the world with no replay, at the points the unmoved pair has.
#[test]
fn a_pair_curve_vertex_moves_with_its_pair() {
    use nacre_topo::Motion;
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (zs, xs) = (
        ([0; 3], [0, 0, 1], [1, 0, 0]),
        ([0; 3], [1, 0, 0], [0, 0, 1]),
    );

    // One translation node.
    let mut m = Model::new();
    let node = m.push_motion(
        Motion::Translate {
            offset: [1, 2, 3].map(Rat::from_int),
        },
        None,
    );
    let c = [
        stated_lateral(&mut m, zs, 2, Some(node), [1.0, 2.0, 3.0]),
        stated_lateral(&mut m, xs, 2, Some(node), [1.0, 2.0, 3.0]),
    ];
    assert!(matches!(
        m.pair_curve_point(c, 0),
        Some(nacre_topo::PairPoint::Point(_, Some(n))) if n == node
    ));
    let got: Vec<_> = (0..2)
        .map(|rank| {
            let vh = curve_vertex(&mut m, c, rank);
            assert!(is_exact(&m, vh), "rank {rank}");
            (vh, m.vertex_point(vh).as_array())
        })
        .collect();
    assert!(
        same_set(&got, &[[1.0, 4.0, 3.0], [1.0, 0.0, 3.0]]),
        "{got:?}"
    );

    // One turn off the quarters, by `transform`.
    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 2.0, 2.0);
    let a = fixtures::xf(&mut m, a, turn(Axis::Z, 30));
    let b = fixtures::xf(&mut m, b, turn(Axis::Z, 30));
    let c = [lateral_of(&m, a), lateral_of(&m, b)];
    assert!(m.surface_motion(c[0]).is_some() && m.surface_motion(c[0]) == m.surface_motion(c[1]));
    for rank in 0..2 {
        let vh = curve_vertex(&mut m, c, rank);
        assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
        let p = m.vertex_point(vh);
        for h in c {
            let cyl = *m.surface_cache(h).cylinder().expect("a cylinder cache");
            assert!(
                (cyl.axis().distance(p) - cyl.radius()).abs() < 1e-9,
                "rank {rank}"
            );
        }
        assert!(
            p.as_array()[2].abs() < 1e-12 && (p.as_array()[1].abs() - 3f64.sqrt()).abs() < 1e-9
        );
    }

    for (steps, past) in [(69, "sum"), (199, "one")] {
        // A chain of one turn and then translations, recorded node by node.
        let deep = |m: &mut Model, s: Handle<Solid>, stated: bool| {
            let mut s = thirty(m, s, Axis::Z, stated);
            for _ in 0..steps {
                s = fixtures::xf(m, s, shift([0, 0, 1]));
            }
            s
        };
        let depth_premise = |m: &Model, h: Handle<Surface>| {
            let leaf = m.surface_motion(h).expect("a chain");
            assert_eq!(m.chain_deeper_than(leaf, 192), past == "one", "{past}");
            assert!(m.chain_deeper_than(leaf, 64), "{past}");
        };

        // Both behind it.
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 2.0, 2.0);
        let (a, b) = (deep(&mut m, a, true), deep(&mut m, b, true));
        let c = [lateral_of(&m, a), lateral_of(&m, b)];
        depth_premise(&m, c[0]);
        assert_eq!(m.surface_motion(c[0]), m.surface_motion(c[1]));
        for rank in 0..3 {
            let vh = curve_vertex(&mut m, c, rank);
            if rank == 2 {
                assert!(
                    matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }),
                    "{past}: no point, at any depth"
                );
                continue;
            }
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Ceiling { .. }),
                "{past} {rank}: {:?}",
                m.vertex_cache(vh)
            );
            assert_eq!(
                crate::realize_vertex_cache(&m, m.vertex(vh)).err(),
                Some(crate::CacheDecline::CostCap),
                "{past} {rank}: by name"
            );
            assert!(
                crate::realize_vertex(&m, vh, crate::Precision::NearestF64)
                    .expect("the paid road walks the chain")
                    .to_f64()
                    .is_some()
            );
        }

        // One behind it, one in the world: the turned cylinder is where it was.
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 2.0, 2.0);
        let a = deep(&mut m, a, true);
        let c = [lateral_of(&m, a), lateral_of(&m, b)];
        depth_premise(&m, c[0]);
        let got: Vec<_> = (0..2)
            .map(|rank| {
                let vh = curve_vertex(&mut m, c, rank);
                assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
                (vh, m.vertex_point(vh).as_array())
            })
            .collect();
        assert!(
            same_set(&got, &[[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]]),
            "{got:?}"
        );
        let vh = curve_vertex(&mut m, c, 2);
        assert!(matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }));
        // A plane's points on the curve ask the same pair, and no chain of theirs either.
        let box_ = crate::fixtures::cuboid(&mut m, [-1.0; 3], [1.0; 3]);
        let on_box: usize = (planes_of(&m, box_).into_iter())
            .map(|plane| world_pair_points(&mut m, plane, c[0], c[1]))
            .sum();
        assert_eq!(on_box, 24, "{past}");

        // The turn past statement: no frame.
        let mut m = Model::new();
        let (a, b) = crossing_cylinders(&mut m, 2.0, 2.0);
        let a = deep(&mut m, a, false);
        let c = [lateral_of(&m, a), lateral_of(&m, b)];
        assert!(m.surface_motion(c[1]).is_none());
        for rank in 0..3 {
            let vh = curve_vertex(&mut m, c, rank);
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }),
                "{past} {rank}: {:?}",
                m.vertex_cache(vh)
            );
            assert_eq!(
                crate::realize_vertex(&m, vh, crate::Precision::NearestF64).err(),
                Some(crate::RealizeError::NoCurvedPoint)
            );
        }

        // One behind translation nodes, which fold, and one in the world: read in the world.
        let mut m = Model::new();
        let mut leaf = None;
        for _ in 0..=steps {
            leaf = Some(m.push_motion(
                Motion::Translate {
                    offset: [0, 0, 1].map(Rat::from_int),
                },
                leaf,
            ));
        }
        let c = [
            stated_lateral(&mut m, zs, 5, leaf, [0.0, 0.0, (steps + 1) as f64]),
            world_lateral(&mut m, [0.0; 3], x, 2.0),
        ];
        depth_premise(&m, c[0]);
        assert!(m.surface_motion(c[1]).is_none());
        let mut unmoved = Model::new();
        let u = [
            world_lateral(&mut unmoved, [0.0; 3], z, 5.0),
            world_lateral(&mut unmoved, [0.0; 3], x, 2.0),
        ];
        for rank in 0..2 {
            let vh = curve_vertex(&mut m, c, rank);
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
                "{past} {rank}: {:?}",
                m.vertex_cache(vh)
            );
            let uh = curve_vertex(&mut unmoved, u, rank);
            assert_eq!(
                m.vertex_point(vh).as_array().map(f64::to_bits),
                unmoved.vertex_point(uh).as_array().map(f64::to_bits),
                "{past} {rank}"
            );
        }
    }
}

/// **Two cylinders whose curve has no vertex name no point.** Parallel axes share rulings, which a
/// plane picks a point on (`CylinderPair`), and two statements of one surface share all of it:
/// both name no point — the realization refuses it as such. A pair no frame reads names nothing
/// either way.
#[test]
fn pair_curve_vertices_name_no_point_off_a_curve() {
    let z = [0.0, 0.0, 1.0];
    let mut m = Model::new();
    let parallel = [
        world_lateral(&mut m, [0.0; 3], z, 2.0),
        world_lateral(&mut m, [3.0, 0.0, 0.0], z, 2.0),
    ];
    // One surface, stated twice: the same axis and radius, the seam on another side.
    let one = [
        stated_lateral(&mut m, ([0; 3], [0, 0, 1], [1, 0, 0]), 1, None, [0.0; 3]),
        stated_lateral(&mut m, ([0; 3], [0, 0, 1], [0, 1, 0]), 1, None, [0.0; 3]),
    ];
    assert_ne!(one[0], one[1]);
    for c in [parallel, one] {
        for rank in 0..2 {
            let vh = curve_vertex(&mut m, c, rank);
            assert!(matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }));
            assert_eq!(
                crate::realize_vertex(&m, vh, crate::Precision::NearestF64).err(),
                Some(crate::RealizeError::NoPoint)
            );
        }
    }

    let mut m = Model::new();
    let (a, b) = crossing_cylinders(&mut m, 2.0, 2.0);
    let a = thirty(&mut m, a, Axis::Y, false);
    let c = [lateral_of(&m, a), lateral_of(&m, b)];
    let vh = curve_vertex(&mut m, c, 0);
    assert_eq!(
        crate::realize_vertex(&m, vh, crate::Precision::NearestF64).err(),
        Some(crate::RealizeError::NoCurvedPoint)
    );
}
