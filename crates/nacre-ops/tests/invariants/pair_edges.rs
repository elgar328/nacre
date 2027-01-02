//! Edges on the curve two cylinders share: what they say survives a motion and is what `validate`
//! reads, and every reader that has no answer for such a curve says so by name.

use crate::second_operation::Prim;
use nacre_exact::{Angle, Axis, Isometry, Mag, Rat, Rotation};
use nacre_geom::Curve;
use nacre_math::Point3;
use nacre_ops::fixtures::{
    CylinderPairOf, cuboid, cylinder_common, cylinder_pair_points, halved_bite, halved_plug,
};
use nacre_ops::{BoolKind, OpError, OpOutput, Operation, apply, boolean};
use nacre_store::Handle;
use nacre_topo::{
    Edge, EdgeDecline, EdgeGiven, EdgePiece, Face, HalfEdge, Loop, Model, Shell, Solid, Surface,
    Vertex,
};
use nacre_validate::{Violation, validate};
use std::f64::consts::TAU;

enum Cut {
    Whole,
    Halved,
    Bite,
}

pub struct Row {
    pub name: &'static str,
    of: CylinderPairOf,
    cut: Cut,
    /// How many of its edges are on a pair's curve, its vertices and its faces.
    counts: [usize; 3],
}

impl Row {
    pub fn built(&self) -> (Model, Handle<Solid>) {
        let mut m = Model::new();
        let build = match self.cut {
            Cut::Whole => cylinder_common,
            Cut::Halved => halved_plug,
            Cut::Bite => halved_bite,
        };
        let s = build(&mut m, self.of);
        (m, s)
    }

    /// The solid as it is stated: what it is inside all of, and the box across `z` it is in.
    pub fn stated(&self) -> (Vec<Prim>, [[f64; 2]; 2]) {
        let [r0, r1] = self.of.radii.map(|r| r as f64);
        let offset = self.of.offset as f64;
        let d = self.of.dir.map(|x| x as f64);
        let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let d = d.map(|x| x / size);
        let far = |o: [f64; 3], d: [f64; 3], r| {
            let o = core::array::from_fn(|i| o[i] - 50.0 * d[i]);
            Prim::Rod(o, d, r, 100.0)
        };
        let mut all = vec![
            far([0.0; 3], [0.0, 0.0, 1.0], r0),
            far([0.0, offset, 0.0], d, r1),
        ];
        match self.cut {
            Cut::Whole => {}
            Cut::Halved => all.push(Prim::Box([-50.0, -50.0, 0.0], [50.0; 3])),
            Cut::Bite => all.push(Prim::Box([0.0, -50.0, -50.0], [50.0; 3])),
        }
        (all, [[-r0, r0], [-r0, r0]])
    }
}

pub fn rows() -> Vec<Row> {
    let square = CylinderPairOf::square;
    let plug = square([5, 2], 1);
    let row = |name, of, counts| Row {
        name,
        of,
        cut: Cut::Whole,
        counts,
    };
    let half = |name, of| Row {
        name,
        of,
        cut: Cut::Halved,
        counts: [2, 4, 4],
    };
    let mixed = |of| CylinderPairOf { mixed: true, ..of };
    let second_first = CylinderPairOf {
        second_first: true,
        ..plug
    };
    let about_second = CylinderPairOf {
        about_second: true,
        ..plug
    };
    let both = CylinderPairOf {
        second_first: true,
        about_second: true,
        ..plug
    };
    let leaning = CylinderPairOf {
        dir: [2, 0, 1],
        ..plug
    };
    vec![
        row("through", plug, [2, 2, 3]),
        row("through, second first", second_first, [2, 2, 3]),
        row("through, about the second", about_second, [2, 2, 3]),
        row("through, leaning", leaning, [2, 2, 3]),
        row("part way", square([5, 2], 4), [1, 1, 2]),
        row("equal", square([5, 5], 1), [1, 1, 2]),
        row("touching inside", square([10, 5], 5), [2, 1, 3]),
        row("equal, axes meeting", square([5, 5], 0), [4, 2, 4]),
        row("through, each about its own", mixed(plug), [2, 2, 3]),
        row("leaning, each about its own", mixed(leaning), [2, 2, 3]),
        row(
            "touching inside, each about its own",
            mixed(square([10, 5], 5)),
            [2, 1, 3],
        ),
        row(
            "equal, axes meeting, each about its own",
            mixed(square([5, 5], 0)),
            [4, 2, 4],
        ),
        half("halved", plug),
        half("halved, second first", second_first),
        half("halved, about the second", about_second),
        half("halved, second first and about it", both),
        Row {
            name: "part way, halved",
            of: square([5, 2], 4),
            cut: Cut::Bite,
            counts: [1, 2, 3],
        },
    ]
}

fn edges_of(m: &Model, s: Handle<Solid>) -> Vec<Handle<Edge>> {
    let mut all: Vec<_> = m.reachable_from(&[s]).edges.into_iter().collect();
    all.sort_by_key(|e| e.index());
    all
}

pub fn on_a_pair(m: &Model, s: Handle<Solid>) -> Vec<Handle<Edge>> {
    let mut all = edges_of(m, s);
    all.retain(|&e| matches!(m.edge_curve(e), Curve::PairArc(_)));
    all
}

/// The carrier an edge's piece is counted about.
fn read_first(m: &Model, e: Handle<Edge>) -> Handle<Surface> {
    match m.edge(e).piece {
        EdgePiece::Of { about_second, .. } => m.edge(e).surfaces[usize::from(about_second)],
        EdgePiece::Only => panic!("no piece"),
    }
}

pub fn turned(axis: Axis, deg: i128) -> Isometry {
    Isometry::rotation(Rotation {
        axis,
        pivot: [1, 2, 3].map(Rat::from_int),
        angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
    })
}

pub fn moved(m: &mut Model, solid: Handle<Solid>, isometry: Isometry) -> Handle<Solid> {
    match apply(m, &Operation::Transform { solid, isometry }) {
        Ok(OpOutput::Transform { solid }) => solid,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_solid_with_edges_two_cylinders_share_validates() {
    for row in rows() {
        let (name, [on_pair, vertices, faces]) = (row.name, row.counts);
        let (m, s) = row.built();
        assert_eq!(validate(&m), vec![], "{name}");
        let reach = m.reachable_from(&[s]);
        assert_eq!(on_a_pair(&m, s).len(), on_pair, "{name}");
        assert_eq!(reach.vertices.len(), vertices, "{name}");
        assert_eq!(reach.faces.len(), faces, "{name}");
    }
}

/// **The curve starts at the edge's first vertex, stops at its second, and stays on both cylinders
/// between them.** The vertices are read off the exact points, and the curve's branches off the
/// piece, so a piece drawn on another branch, or round from the other side, starts elsewhere.
#[test]
fn the_curve_runs_from_the_first_vertex_to_the_second() {
    for row in rows() {
        let name = row.name;
        let (m, s) = row.built();
        for e in on_a_pair(&m, s) {
            let Curve::PairArc(arc) = m.edge_curve(e) else {
                unreachable!()
            };
            let [from, to] = m.edge(e).vertices.map(|v| m.vertex_point(v));
            let run: Vec<_> = (0..=64)
                .map(|k| arc.point_at(arc.length() * f64::from(k) / 64.0))
                .collect();
            assert!((run[0] - from).norm() < 1e-13, "{name}: {:?}", run[0]);
            assert!((run[64] - to).norm() < 1e-13, "{name}: {:?}", run[64]);
            for p in &run {
                for c in arc.cylinders() {
                    let d = *p - c.axis().origin();
                    let a = c.axis().direction();
                    let off = (d - a * d.dot(a)).norm() - c.radius();
                    assert!(off.abs() < 1e-13, "{name}: {off:e}");
                }
            }
            let step = run.windows(2).map(|w| (w[1] - w[0]).norm());
            let longest = step.fold(0.0, f64::max);
            assert!(longest < arc.cylinders()[0].radius(), "{name}: a jump");
        }
    }
}

/// **Between two points of one run the curve goes straight on or the whole way round, whichever way
/// leads to the second.** On a closed piece the two ways between two points make up the whole of it,
/// and a third point is met exactly where the stretch to it ends, or not at all.
#[test]
fn two_ends_inside_one_run_are_joined_the_way_the_curve_runs() {
    let square = CylinderPairOf::square;
    let plug = square([5, 2], 1);
    let about_second = CylinderPairOf {
        about_second: true,
        ..plug
    };
    let leaning = CylinderPairOf {
        dir: [2, 0, 1],
        ..plug
    };
    for (name, of, pieces) in [
        ("through", plug, vec![4, 4]),
        ("through, about the second", about_second, vec![4, 4]),
        // At `z = 1` the leaning one is over `x > −3`, which the piece at `x ≤ −4` is not.
        ("through, leaning", leaning, vec![2, 4]),
        ("part way", square([5, 2], 4), vec![6]),
    ] {
        let mut m = Model::new();
        let (pair, found) = cylinder_pair_points(&mut m, of);
        let arc = |place: usize, from: usize, to: usize| {
            let piece = EdgePiece::Of {
                about_second: false,
                place: place as u8,
            };
            let ends = [found[from], found[to]];
            match m.derive_edge_curve(pair, ends, piece, |_| EdgeGiven::NONE) {
                Ok(Curve::PairArc(c)) => Some(c),
                Ok(_) => panic!("{name}: another curve"),
                Err(_) => None,
            }
        };
        let at = |i: usize| m.vertex_point(found[i]);
        let mut counts = Vec::new();
        for place in 0..pieces.len() {
            let own: Vec<_> = (0..found.len())
                .filter(|&i| arc(place, i, i).is_some())
                .collect();
            counts.push(own.len());
            for &i in &own {
                for &j in own.iter().filter(|&&j| j != i) {
                    let there = arc(place, i, j).expect("a closed piece");
                    let back = arc(place, j, i).expect("a closed piece");
                    let whole = there.length() + back.length();
                    assert!((whole - TAU).abs() < 1e-12, "{name} {i} {j}: {whole}");
                    let ends = [0.0, there.length()].map(|t| there.point_at(t));
                    assert!((ends[0] - at(i)).norm() < 1e-13, "{name} {i} {j}");
                    assert!((ends[1] - at(j)).norm() < 1e-13, "{name} {i} {j}");
                    for &k in own.iter().filter(|&&k| k != i && k != j) {
                        let to = arc(place, i, k).expect("a closed piece").length();
                        let met = to < there.length();
                        let near = |t: f64| (there.point_at(t) - at(k)).norm();
                        if met {
                            assert!(near(to) < 1e-13, "{name} {i} {j}: past {k}");
                        } else {
                            let nearest = (0..=64)
                                .map(|n| near(there.length() * f64::from(n) / 64.0))
                                .fold(f64::INFINITY, f64::min);
                            assert!(nearest > 1e-2, "{name} {i} {j}: over {k}");
                        }
                    }
                }
            }
        }
        assert_eq!(counts, pieces, "{name}");
    }
}

/// **A curve whose closer numbers cannot build it is kept.** Here the numbers put a stretch's two
/// ends at one point, as they can where the ends are nearer than an `f64` tells apart.
#[test]
fn a_curve_its_closer_numbers_cannot_build_is_kept() {
    let mut m = Model::new();
    let plug = cylinder_common(&mut m, CylinderPairOf::square([5, 2], 1));
    let slab = cuboid(&mut m, [-9.0, 0.5, -9.0], [9.0, 1.0, 9.0]);
    let mut s = boolean(&mut m, BoolKind::Common, plug, slab).expect("a slice")[0];
    // Past the depth a push realizes a chain at, so a vertex's numbers can still come closer.
    for n in 0..219 {
        let axis = [Axis::X, Axis::Y, Axis::Z][n % 3];
        s = moved(&mut m, s, turned(axis, 148));
    }
    let edges = on_a_pair(&m, s);
    let between = |m: &Model, e: Handle<Edge>| m.edge(e).vertices;
    let e = *(edges.iter())
        .find(|&&e| between(&m, e)[0] != between(&m, e)[1])
        .expect("a stretch with two ends");
    let [from, to] = between(&m, e);
    let before = m.edge_curve(e);
    let (at, bound) = (m.vertex_point(from), [Mag::ZERO; 3]);
    m.refine_vertex_cache(to, at, bound);
    m.rebuild_edge_cache(&[s], |_, _| EdgeGiven::NONE);
    let edge = m.edge(e);
    assert_eq!(
        m.derive_edge_curve(edge.surfaces, edge.vertices, edge.piece, |_| {
            EdgeGiven::NONE
        }),
        Err(EdgeDecline::Degenerate)
    );
    assert_eq!(m.edge_curve(e), before);
}

/// **A motion keeps what an edge says.** Its piece is counted in the order its carriers are read
/// in, which a motion does not touch; the pair is stored by handle, so where the moved cylinders are
/// pushed in the other order the edge says so and names the same piece.
#[test]
fn a_moved_edge_is_on_the_same_piece() {
    let slid = [Rat::new(1, 7).unwrap(), Rat::from_int(3), Rat::from_int(-2)];
    // An angle no number states ([`nacre_exact::turn::takes`]).
    let unstated = Isometry::rotation(Rotation {
        axis: Axis::Y,
        pivot: [1, 2, 3].map(Rat::from_int),
        angle: Angle::from_deg(Rat::new(360, 37).expect("a fraction")).expect("an angle"),
    });
    let turn = |[x, y, z]: [f64; 3], angle: f64| {
        let (s, c) = angle.sin_cos();
        let (x, z) = (x - 1.0, z - 3.0);
        [1.0 + c * x + s * z, y, 3.0 - s * x + c * z]
    };
    type By<'a> = &'a dyn Fn([f64; 3]) -> [f64; 3];
    let motions: [(_, _, By); 4] = [
        ("quarter", turned(Axis::X, 90), &|[x, y, z]| {
            [x, 5.0 - z, y + 1.0]
        }),
        ("37°", turned(Axis::Y, 37), &|p| {
            turn(p, 37f64.to_radians())
        }),
        ("unstated", unstated, &|p| turn(p, TAU / 37.0)),
        ("slid", Isometry::translation(slid), &|[x, y, z]| {
            [x + 1.0 / 7.0, y + 3.0, z - 2.0]
        }),
    ];
    let mut swapped = 0;
    for (what, motion, by) in motions {
        for row in rows() {
            let name = row.name;
            let (mut m, s) = row.built();
            let place = |m: &Model, e| match m.edge(e).piece {
                EdgePiece::Of { place, .. } => place,
                EdgePiece::Only => panic!("{name}, {what}: no piece"),
            };
            let middle = |m: &Model, e| match m.edge_curve(e) {
                Curve::PairArc(c) => c.point_at(c.length() / 3.0),
                _ => unreachable!(),
            };
            let before: Vec<_> = on_a_pair(&m, s)
                .into_iter()
                .map(|e| {
                    let first = read_first(&m, e);
                    let r = m.surface_cache(first).cylinder().unwrap().radius();
                    (
                        place(&m, e),
                        Point3::from_array(by(middle(&m, e).as_array())),
                        r,
                        m.edge(e).surfaces[0] == first,
                    )
                })
                .collect();
            let s = moved(&mut m, s, motion);
            assert_eq!(validate(&m), vec![], "{name}, {what}");
            let after = on_a_pair(&m, s);
            assert_eq!(after.len(), before.len(), "{name}, {what}");
            for (at, to, r, first_first) in before {
                let same = after.iter().filter(|&&e| {
                    let first = read_first(&m, e);
                    swapped += usize::from((m.edge(e).surfaces[0] == first) != first_first);
                    place(&m, e) == at
                        && m.surface_cache(first).cylinder().unwrap().radius() == r
                        && (middle(&m, e) - to).norm() < 1e-9
                });
                assert_eq!(same.count(), 1, "{name}, {what}: piece {at}");
            }
        }
    }
    assert!(swapped > 0, "no moved pair is stored the other way round");
}

/// **Two cylinders moved apart are one pair where both are read in the world**: a slide keeps that,
/// and a turn by an angle with a stated cosine; a turn by `360/37` degrees, which has none, is
/// refused.
#[test]
fn a_pair_under_two_motions_is_refused_a_turn_past_statement() {
    let built = || {
        let mut m = Model::new();
        let of = CylinderPairOf {
            second_slid: true,
            ..CylinderPairOf::square([5, 2], 1)
        };
        let s = cylinder_common(&mut m, of);
        assert_eq!(validate(&m), vec![]);
        (m, s)
    };
    let volume = |m: &Model, s| nacre_props::mass_props(m, s).expect("props").volume;
    let (m, s) = built();
    let whole = volume(&m, s);
    for turn in [turned(Axis::X, 90), turned(Axis::Y, 37)] {
        let (mut m, s) = built();
        let s = moved(&mut m, s, turn);
        assert_eq!(validate(&m), vec![]);
        assert_eq!(on_a_pair(&m, s).len(), 2);
        assert!((volume(&m, s) - whole).abs() < 1e-12 * whole);
    }

    let (mut m, solid) = built();
    let isometry = Isometry::rotation(Rotation {
        axis: Axis::Y,
        pivot: [1, 2, 3].map(Rat::from_int),
        angle: Angle::from_deg(Rat::new(360, 37).expect("a fraction")).expect("an angle"),
    });
    assert_eq!(
        apply(&mut m, &Operation::Transform { solid, isometry }),
        Err(OpError::DegenerateGeometry)
    );
}

/// The solid with `old` replaced by an edge that says something else of the same carriers.
fn with_edge(
    m: &mut Model,
    s: Handle<Solid>,
    old: Handle<Edge>,
    vertices: [Handle<Vertex>; 2],
    piece: EdgePiece,
) -> Handle<Edge> {
    let new = m.push_edge_unchecked(old, vertices, piece);
    let faces = m.shell(m.solid(s).outer).faces.clone();
    let faces = faces
        .into_iter()
        .map(|f| {
            let f = m.face(f).clone();
            let swap = |lp: &Loop| Loop {
                half_edges: lp
                    .half_edges
                    .iter()
                    .map(|he| HalfEdge {
                        edge: if he.edge == old { new } else { he.edge },
                        forward: he.forward,
                    })
                    .collect(),
            };
            let face = Face {
                outer: swap(&f.outer),
                inner: f.inner.iter().map(swap).collect(),
                ..f
            };
            m.push_face_unchecked(face)
        })
        .collect();
    let outer = m.push_shell_unchecked(Shell { faces });
    let solid = m.push_solid_unlisted(Solid {
        outer,
        cavities: vec![],
    });
    m.restore_live(vec![solid]);
    new
}

/// **An edge that names a piece its ends are not on, or that does not run from the one to the other,
/// or names none, is not let in, and is told of where it is planted.** Another edge of the same
/// two cylinders and the same ends is no mistake: beside each lock is which of the other statements
/// say one.
#[test]
fn a_piece_that_does_not_run_between_the_ends_is_refused_and_told_of() {
    let mut other_edges = Vec::new();
    for row in rows() {
        let name = row.name;
        let mut stands = [0; 4];
        for k in 0..row.counts[0] {
            for (which, stand) in stands.iter_mut().enumerate() {
                let (mut m, s) = row.built();
                let e = on_a_pair(&m, s)[k];
                let Edge {
                    surfaces,
                    vertices: [from, to],
                    piece,
                } = *m.edge(e);
                let EdgePiece::Of {
                    about_second,
                    place,
                } = piece
                else {
                    panic!("{name}")
                };
                let at = |place| EdgePiece::Of {
                    about_second,
                    place,
                };
                let (piece, vertices, why) = [
                    (at(9), [from, to], EdgeDecline::NoPiece),
                    (EdgePiece::Only, [from, to], EdgeDecline::TwoCylinders),
                    (at(place ^ 1), [from, to], EdgeDecline::NoPiece),
                    (piece, [to, from], EdgeDecline::NoPiece),
                ][which];
                let got = m.derive_edge_curve(surfaces, vertices, piece, |_| EdgeGiven::NONE);
                let new = with_edge(&mut m, s, e, vertices, piece);
                let told = validate(&m).contains(&Violation::EdgePieceMismatch { edge: new });
                match got {
                    Ok(_) => *stand += 1,
                    Err(e) => assert_eq!(e, why, "{name}: {which}"),
                }
                assert_eq!(told, got.is_err(), "{name}: {which}");
            }
        }
        other_edges.push((name, stands));
    }
    // A closed piece runs both ways between its ends. Two pieces that touch or cross share a
    // vertex; of two that cross, each is an open run one way.
    let expected: [(&str, [usize; 4]); 17] = [
        ("through", [0, 0, 0, 2]),
        ("through, second first", [0, 0, 0, 2]),
        ("through, about the second", [0, 0, 0, 2]),
        ("through, leaning", [0, 0, 0, 2]),
        ("part way", [0, 0, 0, 1]),
        ("equal", [0, 0, 0, 1]),
        ("touching inside", [0, 0, 2, 2]),
        ("equal, axes meeting", [0, 0, 4, 0]),
        ("through, each about its own", [0, 0, 0, 2]),
        ("leaning, each about its own", [0, 0, 0, 2]),
        ("touching inside, each about its own", [0, 0, 2, 2]),
        ("equal, axes meeting, each about its own", [0, 0, 4, 0]),
        ("halved", [0, 0, 0, 2]),
        ("halved, second first", [0, 0, 0, 2]),
        ("halved, about the second", [0, 0, 0, 2]),
        ("halved, second first and about it", [0, 0, 0, 2]),
        ("part way, halved", [0, 0, 0, 1]),
    ];
    assert_eq!(other_edges, expected);
}

fn one(m: &mut Model, kind: BoolKind, a: Handle<Solid>, b: Handle<Solid>) -> Handle<Solid> {
    let out = boolean(m, kind, a, b).expect("the fixture builds");
    assert_eq!(out.len(), 1, "the fixture is one body");
    out[0]
}

/// A disk with a block through its rim, and a leaning rod that enters the block's cut in the disk's
/// side: the two side faces share one point, on the block's face `y = −1/2`, and it is a vertex of the
/// union and of the disk less the rod, with no edge on both. The disk, the block and the rod.
pub const SHARING_A_VERTEX: [Prim; 3] = [
    Prim::Rod([0.0, 0.0, -1.5], [0.0, 0.0, 1.0], 2.5, 1.5),
    Prim::Box([-1.0, -0.5, -3.0], [1.5, 2.5, -0.5]),
    Prim::Rod([3.128, -0.6, 0.704], [-0.768, 0.6, -0.224], 0.5, 3.0),
];

/// `kind` of the disk with its block and the rod of [`SHARING_A_VERTEX`].
pub fn sharing_a_vertex(m: &mut Model, kind: BoolKind) -> Handle<Solid> {
    let [disk, block, rod] = SHARING_A_VERTEX.map(|p| p.build(m));
    let a = one(m, BoolKind::Fuse, disk, block);
    let s = one(m, kind, a, rod);
    assert_eq!(on_a_pair(m, s), [], "{kind:?}");
    let shared = |v: &Handle<Vertex>| matches!(m.vertex(*v), Vertex::CylinderPair { .. });
    let vertices = m.reachable_from(&[s]).vertices;
    assert_eq!(vertices.iter().filter(|v| shared(v)).count(), 1, "{kind:?}");
    s
}

/// **What such a solid measures is what its two cylinders share**: its volume, its area and its
/// centroid are the integrals', worked out apart from the kernel to thirty digits, whichever
/// cylinder the curve is counted about and whichever was pushed first.
#[test]
fn a_solid_on_a_pairs_curve_measures_what_the_two_cylinders_share() {
    // Volume, area, centroid.
    type Measure = (f64, f64, [f64; 3]);
    let through: Measure = (
        120.38028519044843,
        143.86433294424986,
        [0.0, 0.9553547140775574, 0.0],
    );
    let leaning = (134.58925041832695, 160.84521400050257, through.2);
    let touching = (
        1270.6644838213597,
        672.2534200199484,
        [0.0, 4.476414773123919, 0.0],
    );
    let meeting = (2000.0 / 3.0, 400.0, [0.0; 3]);
    let halved = (
        60.190142595224214,
        109.95262169728166,
        [0.0, through.2[1], 0.8527582767179898],
    );
    let wants = |name: &str| match name {
        n if n.starts_with("halved") => halved,
        n if n.contains("leaning") => leaning,
        n if n.starts_with("through") => through,
        n if n.starts_with("touching inside") => touching,
        n if n.starts_with("equal, axes meeting") => meeting,
        "equal" => (634.827155477119, 391.6148685581301, [0.0, 0.5, 0.0]),
        "part way" => (
            63.88372665745928,
            100.83138544865686,
            [0.0, 3.4155822041785803, 0.0],
        ),
        "part way, halved" => (
            31.94186332872964,
            60.52532394147009,
            [1.7404735867362858, 3.4155822041785803, 0.0],
        ),
        other => panic!("no figure for {other}"),
    };
    for row in rows() {
        let name = row.name;
        let (m, s) = row.built();
        let got = nacre_props::mass_props(&m, s).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let (volume, area, centroid) = wants(name);
        assert!(
            (got.volume - volume).abs() < 4e-15 * volume,
            "{name}: {got:?}"
        );
        assert!((got.area - area).abs() < 4e-15 * area, "{name}: {got:?}");
        assert!(
            (nacre_props::centroid(&m, s).unwrap() - Point3::from_array(centroid)).norm() < 1e-14,
            "{name}: {got:?}"
        );
        // Each face on its own, and what they come to.
        let faces = &m.shell(m.solid(s).outer).faces;
        let mut sum = 0.0;
        for &f in faces {
            sum += nacre_props::face_props(&m, f)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .area;
        }
        assert!((sum - area).abs() < 4e-15 * area, "{name}: {sum}");
    }
}

/// **The box of such a solid holds every edge of it**, and a box of its vertices would not: a whole
/// branch is farthest out between its ends.
#[test]
fn the_box_of_a_solid_on_a_pairs_curve_holds_the_curve() {
    let mut beyond = 0;
    for row in rows() {
        let name = row.name;
        let (m, s) = row.built();
        let (lo, hi) = nacre_props::bounds(&m, s).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let vertices: Vec<_> = m.reachable_from(&[s]).vertices.into_iter().collect();
        for e in on_a_pair(&m, s) {
            let Curve::PairArc(arc) = m.edge_curve(e) else {
                unreachable!()
            };
            for k in 0..=64 {
                let p = arc.point_at(arc.length() * f64::from(k) / 64.0).as_array();
                for i in 0..3 {
                    let room = 1e-12;
                    assert!(
                        lo.as_array()[i] <= p[i] + room && p[i] <= hi.as_array()[i] + room,
                        "{name}: {p:?} is out of {lo:?} {hi:?}"
                    );
                    beyond += usize::from(
                        vertices
                            .iter()
                            .all(|&v| m.vertex_point(v).as_array()[i] < p[i] - 1e-3),
                    );
                }
            }
        }
    }
    assert!(beyond > 0, "no curve goes past the vertices");
}

/// **A hole drilled again from a plane a distance behind the first is the hole.** The planes are one
/// plane restated at two offsets, each by three points of long decimals, so the two axes stand an
/// `f64`'s rounding apart and the two cylinders all but coincide. A disk fused back into the hole
/// fills it as far.
#[test]
fn a_hole_drilled_again_from_a_restated_plane_is_one_hole() {
    let again = [
        [
            [1.587425197276879, 0.438155641664304, 2.2528668709853292],
            [1.343683958976773, 1.407995942307627, 2.2528668709853292],
            [0.9856226147872343, 0.28691001228498475, 3.0370597116198557],
        ],
        [
            [0.8268833769535483, 0.24701550762196695, 1.63234967646325],
            [0.5831421386534424, 1.2168558082652898, 1.63234967646325],
            [0.22508079446390372, 0.09576987824264771, 2.4165425170977763],
        ],
        [
            [0.06634155663021768, 0.05587537357962991, 1.0118324819411708],
            [-0.17739968166988815, 1.025715674222953, 1.0118324819411708],
            [
                -0.5354610258594269,
                -0.09537025579968933,
                1.7960253225756972,
            ],
        ],
    ];
    let plug = [
        [
            [-0.39812589802568477, -2.5808674585522864, -2.45572191993681],
            [-0.3530374384205578, -3.579850456811234, -2.45572191993681],
            [0.5457350297252614, -2.53826689839468, -2.1281372112897463],
        ],
        [
            [-0.07087434359765749, -2.566097168649196, -3.400543733116744],
            [
                -0.02578588399253053,
                -3.5650801669081438,
                -3.400543733116744,
            ],
            [0.8729865841532887, -2.5234966084915897, -3.0729590244696805],
        ],
        [
            [
                -0.5617516752396984,
                -2.5882526035038316,
                -1.9833110133468428,
            ],
            [
                -0.5166632156345714,
                -3.5872356017627793,
                -1.9833110133468428,
            ],
            [
                0.38210925251124783,
                -2.5456520433462253,
                -1.6557263046997794,
            ],
        ],
    ];
    let pi = std::f64::consts::PI;
    for (planes, radius, [deep, over], kind, want) in [
        (
            again,
            1.31,
            [6.0, 8.0],
            BoolKind::Cut,
            3.0 * (64.0 - pi * 1.31 * 1.31),
        ),
        (
            plug,
            1.42,
            [6.0, 2.0],
            BoolKind::Fuse,
            3.0 * 64.0 - pi * 1.42 * 1.42,
        ),
    ] {
        let mut m = Model::new();
        let square = [[-4.0, -4.0], [4.0, -4.0], [4.0, 4.0], [-4.0, 4.0]];
        let square =
            nacre_ops::Profile2d::polygon(square.map(nacre_math::Point2::from_array).to_vec());
        let disk = nacre_ops::Ring2d::circle(nacre_math::Point2::origin(), radius);
        let disk = nacre_ops::from_paths(vec![disk.expect("a ring")]).expect("a disk");
        let disk = disk.into_iter().next().expect("one");
        let sketches = [
            (square.expect("a square"), 3.0),
            (disk.clone(), deep),
            (disk, over),
        ];
        let mut made = Vec::new();
        for (points, (profile, dist)) in planes.into_iter().zip(sketches) {
            let plane = {
                let [origin, x, y] = points.map(Point3::from_array);
                nacre_ops::SketchPlane::through_points(origin, x, y).expect("a plane")
            };
            let frame = crate::fixtures::datum_frame(&mut m, plane);
            let op = Operation::Extrude {
                frame,
                profile,
                dist,
            };
            match apply(&mut m, &op) {
                Ok(OpOutput::Extrude { solid, .. }) => made.push(solid),
                other => panic!("the extrude: {other:?}"),
            }
        }
        let bored = boolean(&mut m, BoolKind::Cut, made[0], made[1]).expect("a bore")[0];
        let got = boolean(&mut m, kind, bored, made[2]).expect("once more");
        assert_eq!(validate(&m), vec![], "{kind:?}");
        let volume: f64 = got
            .iter()
            .map(|&s| nacre_props::mass_props(&m, s).expect("mass").volume)
            .sum();
        assert!((volume - want).abs() < 1e-9, "{kind:?}: {volume} {want}");
    }
}
