//! Two solids with side faces on cylinders of parallel axes: where the faces cross, the edge between
//! them is a part of a ruling the two cylinders share.

use super::crossing_chart::{
    Body, Prim, V, WAYS, X, Y, Z, answers, built_as_the_solids_say, check, result_faces,
};
use super::second_operation::said_of;
use super::*;
use crate::combinatorics::{
    BoundEdges, ChartPoint, CompFace, CompSurf, LateralLoop, StatedPoint, loop_parity,
};
use nacre_exact::cylinder_pair::Frame;
use nacre_exact::quad::{CylinderMeet, line_meet_exact};
use nacre_exact::{Angle, Axis, BigRat, Isometry, NumDef, Rat, Rotation};
use nacre_geom::intersect::RingSide;
use nacre_topo::{Edge, EdgePiece};
use std::f64::consts::PI;

const DOWN: V = [0.0, 0.0, -1.0];

/// The rod of radius `r` about `c` over the heights `z`.
fn rod(c: [f64; 2], r: f64, z: [f64; 2]) -> Prim {
    Prim::Rod([c[0], c[1], z[0]], Z, X, r, z[1] - z[0])
}

/// [`rod`] with the seam `seam`, its axis stated down.
fn rod_down(c: [f64; 2], r: f64, z: [f64; 2], seam: V) -> Prim {
    Prim::Rod([c[0], c[1], z[1]], DOWN, seam, r, z[1] - z[0])
}

fn one(p: Prim) -> Body {
    Body(p, Vec::new())
}

fn with(p: Prim, more: &[(BoolKind, Prim)]) -> Body {
    Body(p, more.to_vec())
}

/// What two disks share, their radii `r` and `s` and their centres `d` apart, where they cross.
fn lens(d: f64, r: f64, s: f64) -> f64 {
    let a = ((d * d + r * r - s * s) / (2.0 * d * r)).acos();
    let b = ((d * d + s * s - r * r) / (2.0 * d * s)).acos();
    r * r * (a - a.sin() * a.cos()) + s * s * (b - b.sin() * b.cos())
}

fn volume(m: &Model, solids: &[Handle<Solid>]) -> f64 {
    let of = |&s: &_| nacre_props::mass_props(m, s).expect("props").volume;
    solids.iter().map(of).sum()
}

/// The vertices, edges and faces of `solids`.
fn counts(m: &Model, solids: &[Handle<Solid>]) -> [usize; 3] {
    let r = m.reachable_from(solids);
    [r.vertices.len(), r.edges.len(), r.faces.len()]
}

/// The edges of `solids` two cylinders share.
fn on_two_cylinders(m: &Model, solids: &[Handle<Solid>]) -> Vec<Handle<Edge>> {
    let cylinder = |&h: &_| matches!(m.surface(h), nacre_topo::Surface::Cylinder { .. });
    let edges = m.reachable_from(solids).edges.into_iter();
    edges
        .filter(|&e| m.edge(e).surfaces.iter().all(cylinder))
        .collect()
}

fn refusal<T: std::fmt::Debug>(got: Result<T, BoolError>, at: &str) -> RejectReason {
    match got {
        Err(BoolError::Rejected { reason, .. }) => reason,
        got => panic!("{at}: {got:?}"),
    }
}

/// **Two rods whose sides cross are built in every operation, at every relation of their heights** —
/// the volume by the area two disks share, and the vertices, edges and faces counted. Whichever way
/// the second rod's axis and seam are stated, and whichever rod comes first, the answer is one.
#[test]
fn two_rods_build_what_their_disks_share() {
    // The heights of the two, and the counts of the union, the first less the second, the second less
    // the first and the common part.
    let relations = [
        (
            "one height",
            [0.0, 10.0],
            [0.0, 10.0],
            [[4, 6, 4], [4, 6, 4], [4, 6, 4], [4, 6, 4]],
        ),
        (
            "past the top",
            [0.0, 10.0],
            [2.0, 12.0],
            [[6, 8, 6], [5, 7, 5], [5, 7, 5], [4, 6, 4]],
        ),
        (
            "within",
            [0.0, 10.0],
            [2.0, 8.0],
            [[6, 8, 6], [6, 8, 6], [4, 6, 4], [4, 6, 4]],
        ),
        // The first one's top is the second's bottom: a rim each cut where the other crosses it.
        (
            "stacked",
            [0.0, 10.0],
            [10.0, 14.0],
            [[4, 6, 6], [2, 2, 3], [2, 2, 3], [0, 0, 0]],
        ),
    ];
    let places: [([f64; 2], f64); 4] = [
        ([3.0, 0.0], 2.0),
        ([1.5, 2.0], 3.0),
        ([-1.0, -3.0], 2.5),
        ([1.0, 0.0], 2.75),
    ];
    let row = |(name, za, zb, want): (&str, [f64; 2], [f64; 2], [[usize; 3]; 4])| {
        for (c, s) in places {
            let shared = lens(c[0].hypot(c[1]), 3.0, s) * (za[1].min(zb[1]) - za[0].max(zb[0]));
            let whole = [PI * 9.0 * (za[1] - za[0]), PI * s * s * (zb[1] - zb[0])];
            let of = [
                whole[0] + whole[1] - shared,
                whole[0] - shared,
                whole[1] - shared,
                shared,
            ];
            let mut seams = Vec::new();
            for seam in [X, Y, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]] {
                let up = Prim::Rod([c[0], c[1], zb[0]], Z, seam, s, zb[1] - zb[0]);
                seams.extend([up, rod_down(c, s, zb, seam)]);
            }
            for second in seams {
                for (kind, swap, col) in WAYS {
                    let at = format!("{name}, {second:?}, {kind:?}, swapped {swap}");
                    let mut m = Model::new();
                    let (a, b) = (rod([0.0; 2], 3.0, za).build(&mut m), second.build(&mut m));
                    let (a, b) = if swap { (b, a) } else { (a, b) };
                    let out = crate::boolean(&mut m, kind, a, b)
                        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                    let got = volume(&m, &out);
                    assert!((got - of[col]).abs() < 1e-9, "{at}: {got}, {}", of[col]);
                    assert_eq!(counts(&m, &out), want[col], "{at}");
                    assert_eq!(nacre_validate::validate(&m), [], "{at}");
                    let two = if name == "stacked" { 0 } else { 2 };
                    let shared = on_two_cylinders(&m, &out);
                    assert_eq!(shared.len(), two, "{at}");
                    for e in shared {
                        assert_eq!(m.edge(e).piece, EdgePiece::Only, "{at}");
                    }
                }
            }
        }
    };
    std::thread::scope(|s| {
        for r in relations {
            s.spawn(move || row(r));
        }
    });
}

/// The layouts beside the plain ones: a name and two solids.
fn rows() -> Vec<(&'static str, Body, Body)> {
    use BoolKind::{Common, Cut, Fuse};
    let post = || rod([0.0; 2], 1.0, [-3.0, 3.0]);
    vec![
        (
            "a slanted end across the line",
            with(post(), &[(Common, Prim::Roof(0.0, 0.5))]),
            one(rod([1.0, 0.0], 1.0, [-2.0, 2.0])),
        ),
        (
            "two slanted ends across the line",
            with(post(), &[(Common, Prim::Roof(0.0, 0.5))]),
            with(
                rod_down([1.0, 0.5], 0.75, [-4.0, 2.0], Y),
                &[(Common, Prim::Roof(-1.0, -0.25))],
            ),
        ),
        (
            "a key seat over one line",
            with(
                post(),
                &[(Cut, Prim::Box([0.25, 0.25, -1.0], [2.0, 2.0, 1.0]))],
            ),
            one(rod([1.25, 0.0], 0.75, [-2.0, 2.0])),
        ),
        (
            "a bored post",
            with(post(), &[(Cut, rod([0.0; 2], 0.5, [-4.0, 4.0]))]),
            one(rod([1.0, 0.0], 0.75, [-2.0, 4.0])),
        ),
        (
            "two rods of one body in one side",
            one(post()),
            with(
                Prim::Box([-2.5, -0.25, -2.5], [2.5, 0.25, -1.5]),
                &[
                    (Fuse, rod([1.5, 0.0], 0.75, [-2.0, 2.0])),
                    (Fuse, rod_down([-1.5, 0.0], 0.75, [-2.0, 2.5], Y)),
                ],
            ),
        ),
        // The box takes the upper line over the middle heights and leaves the lower one.
        (
            "a window over the middle of a line",
            with(
                rod([0.0; 2], 3.0, [0.0, 10.0]),
                &[(Cut, Prim::Box([1.5, 1.0, 3.0], [4.0, 4.0, 6.0]))],
            ),
            one(rod([3.0, 0.0], 2.0, [-1.0, 11.0])),
        ),
        // What is left of the disk is a part inside the ring and one outside, and both are bounded
        // by the ring's side.
        (
            "a disk less a ring on a plate",
            one(Prim::Rod([0.0, 0.0, 2.5], Z, [-1.0, 0.0, 0.0], 3.0, 1.0)),
            with(
                Prim::Rod([-1.5, 1.0, -1.5], Z, Y, 2.0, 5.0),
                &[
                    (Fuse, Prim::Box([-9.0, -9.0, -2.5], [9.0, 9.0, 1.0])),
                    (Cut, rod([-1.5, 1.0], 0.5, [-20.0, 20.0])),
                ],
            ),
        ),
        // Both rods of the second body pass one line of the first's side, at heights apart.
        (
            "two rods on one line",
            one(rod([0.0; 2], 5.0, [0.0, 10.0])),
            with(
                rod([6.0, 0.0], 5.0, [1.0, 4.0]),
                &[
                    (Fuse, Prim::Box([6.5, 2.5, 1.5], [9.0, 10.0, 7.5])),
                    (Fuse, rod_down([3.0, 9.0], 5.0, [5.0, 8.0], X)),
                ],
            ),
        ),
        // The shelf's top is level with the middle of both lines and ends nowhere near them: the
        // lines are cut there and joined again.
        (
            "a level face beside the lines",
            with(
                rod([0.0; 2], 3.0, [0.0, 10.0]),
                &[(Fuse, Prim::Box([-6.0, -1.0, 0.0], [0.0, 1.0, 5.0]))],
            ),
            one(rod_down([3.0, 0.0], 2.0, [-1.0, 11.0], Y)),
        ),
        // The roof is five from both rods, and its plane cuts both lines between their ends.
        (
            "a slanted face far from the lines",
            with(
                Prim::Roof(0.0, 0.5),
                &[
                    (Fuse, Prim::Box([1.0, -0.5, 5.0], [6.0, 0.5, 5.5])),
                    (Fuse, rod([6.0, 0.0], 1.0, [0.0, 7.0])),
                ],
            ),
            one(rod([7.0, 0.0], 1.0, [1.0, 6.75])),
        ),
    ]
}

/// **What a boolean builds of side faces that cross on a ruling is what the solids say**, however the
/// ruling ends: on a slanted cap, at a key seat's floor, in the middle of itself.
#[test]
fn a_ruling_two_sides_share_is_built_between_its_ends() {
    std::thread::scope(|s| {
        for (name, a, b) in rows() {
            s.spawn(move || built_as_the_solids_say(name, &a, &b));
        }
    });
}

/// **Every cell beside such a ruling is what the solids say of it**, in the charts of both cylinders.
#[test]
fn every_cell_beside_a_shared_ruling_is_what_the_solids_say() {
    std::thread::scope(|s| {
        for (name, a, b) in rows() {
            s.spawn(move || {
                for (kind, swap, _) in WAYS {
                    let (x, y) = if swap { (&b, &a) } else { (&a, &b) };
                    let shapes = check(name, kind, x, y);
                    assert!(shapes.len() >= 2, "{name}: {shapes:?}");
                }
            });
        }
    });
}

/// **A point on the edge two side faces share is on the boundary of either**, its ends included, and
/// one above it, below it or beside it is not. The rods' lines are `(4, ±3)`; the second rod takes
/// the first's side between them from `z = 2` to `z = 8`. With the shelf's top at `z = 5` each line
/// is two stretches of the pair joined again, and says the same.
#[test]
fn a_point_on_a_shared_ruling_is_on_the_boundary() {
    let ri = Rat::from_int;
    let big = |x: i128| NumDef::rat(BigRat::from(ri(x)));
    let post = rod([0.0; 2], 5.0, [0.0, 10.0]);
    let shelf = (
        BoolKind::Fuse,
        Prim::Box([-7.0, -1.0, 0.0], [0.0, 1.0, 5.0]),
    );
    for (body, down) in [
        (one(post), false),
        (one(post), true),
        (with(post, &[shelf]), false),
        (with(post, &[shelf]), true),
    ] {
        let name = format!("{} and the second's axis down {down}", body.1.len());
        let mut m = Model::new();
        let a = body.build(&mut m);
        let second = if down {
            rod_down([8.0, 0.0], 5.0, [2.0, 8.0], Y)
        } else {
            rod([8.0, 0.0], 5.0, [2.0, 8.0])
        };
        let b = second.build(&mut m);
        let setup =
            plane_index_setup::<nacre_exact::Rat>(&m, a, b).expect("the crossing is recorded");
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        // Each class's chart of the pair, by the side it is on: the post's in the difference, both in
        // the common part.
        for kind in [BoolKind::Cut, BoolKind::Common] {
            let faces: Vec<CompFace> = result_faces(&m, kind, [a, b], &setup, &jd)
                .iter()
                .map(|f| crate::assembly::comp_face(&jd, &setup.cyls, f).expect("a face"))
                .collect();
            let sides: Vec<_> = faces
                .iter()
                .filter_map(|f| match (&f.surf, &f.outer) {
                    (CompSurf::Cylinder(def), BoundEdges::Lateral(loops)) => Some((def, loops)),
                    _ => None,
                })
                .collect();
            assert_eq!(sides.len(), 2, "{name}, {kind:?}");
            for (def, loops) in sides {
                let post = def.origin()[0] == ri(0);
                let upright =
                    |l: &LateralLoop| matches!(l, LateralLoop::Piece(p) if p.upright.is_some());
                assert_eq!(
                    loops.iter().filter(|l| upright(l)).count(),
                    2,
                    "{name}, {kind:?}: each line is one part, joined again where a plane cut it"
                );
                let frame = Frame::new(def);
                let ask = |x: i128, y: i128, z: i128| {
                    let p = [big(x), big(y), big(z)];
                    let stated = loop_parity(&jd, def, loops, &StatedPoint::new(def, &frame, &p));
                    // The same point, as the place a line of two planes meets the side.
                    let wall = [ri(0), ri(1), ri(0), ri(-y)];
                    let across = [ri(0), ri(0), ri(1), ri(-z)];
                    let met = line_meet_exact(&wall, &across, def);
                    let Ok(CylinderMeet::Pair { line, s }) = met else {
                        panic!("{x} {y} {z}: the line cuts the side twice: {met:?}");
                    };
                    let here = s.into_iter().find(|s| {
                        line.stated_at(s)
                            .iter()
                            .zip(&p)
                            .all(|(a, b)| a.cmp_value(b).is_eq())
                    });
                    let s = here.expect("the wall holds the point");
                    let met = ChartPoint::realized(across, line, s);
                    assert_eq!(loop_parity(&jd, def, loops, &met), stated, "{x} {y} {z}");
                    stated.unwrap_or_else(|e| panic!("{name}, {kind:?}, {x} {y} {z}: {e:?}"))
                };
                for y in [3, -3] {
                    for z in [2, 3, 5, 7, 8] {
                        assert_eq!(
                            ask(4, y, z),
                            RingSide::OnBoundary,
                            "{name}, {kind:?}, {y} {z}"
                        );
                    }
                    // Past the ends the post's side goes on, and the second's ends at its rims.
                    let past = if post && kind == BoolKind::Cut {
                        RingSide::Inside
                    } else {
                        RingSide::Outside
                    };
                    for z in [1, 9] {
                        assert_eq!(ask(4, y, z), past, "{name}, {kind:?}, {y} {z}");
                    }
                }
                // Beside it, at its own height: the axis side of the second rod, and the far side.
                let near = if post { ask(5, 0, 5) } else { ask(3, 0, 5) };
                let far = if post { ask(-5, 0, 6) } else { ask(13, 0, 6) };
                let (inside, outside) = (RingSide::Inside, RingSide::Outside);
                let want = match (kind, post) {
                    (BoolKind::Cut, true) => (outside, inside),
                    _ => (inside, outside),
                };
                assert_eq!((near, far), want, "{name}, {kind:?}, post {post}");
            }
        }
    }
}

/// **Two rods a last place from touching are built**: their exact numbers cross, and the `f64` ones
/// need not. `0.1 + 0.7` is a last place under `0.8`; `4` less its last place is under `2 + 2`.
#[test]
fn rods_a_last_place_from_touching_are_built() {
    let under = |x: f64| f64::from_bits(x.to_bits() - 1);
    for (r, s, d) in [(0.1, 0.7, 0.1 + 0.7), (2.0, 2.0, under(4.0))] {
        assert!(d < if r == 2.0 { 4.0 } else { 0.8 });
        for (kind, swap, col) in WAYS {
            let at = format!("{r} and {s}, {kind:?}, swapped {swap}");
            let mut m = Model::new();
            let a = rod([0.0; 2], r, [0.0, 4.0]).build(&mut m);
            let b = rod([d, 0.0], s, [-1.0, 5.0]).build(&mut m);
            let whole = [PI * r * r * 4.0, PI * s * s * 6.0];
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let out = crate::boolean(&mut m, kind, a, b).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            assert_eq!(out.len(), 1, "{at}");
            let want = [whole[0] + whole[1], whole[0], whole[1], 0.0][col];
            assert!((volume(&m, &out) - want).abs() < 1e-9, "{at}");
            assert_eq!(on_two_cylinders(&m, &out).len(), 2, "{at}");
            assert_eq!(nacre_validate::validate(&m), [], "{at}");
        }
    }
}

/// **A body with such an edge moves as it is**: by quarter turns, by turns off them and by a slide,
/// its volume, its counts and its straight edges stay, for a wide common part and one a thousandth
/// from the whole.
#[test]
fn a_body_with_a_shared_ruling_moves() {
    let turned = |axis, deg| {
        Isometry::rotation(Rotation {
            axis,
            pivot: [1, 2, 3].map(Rat::from_int),
            angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
        })
    };
    for off in [3.0, 1e-3] {
        for motion in [
            turned(Axis::Z, 90),
            turned(Axis::X, 90),
            turned(Axis::Y, 30),
            turned(Axis::X, 17),
            Isometry::translation([Rat::from_int(7), Rat::from_int(3), Rat::from_int(-1)]),
        ] {
            for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                let at = format!("{off}, {kind:?}, {motion:?}");
                let mut m = Model::new();
                let a = rod([0.0; 2], 2.0, [0.0, 4.0]).build(&mut m);
                let b = rod_down([off, 0.0], 2.0, [-1.0, 5.0], Y).build(&mut m);
                let out = crate::boolean(&mut m, kind, a, b).expect("builds");
                let before: Vec<_> = out
                    .iter()
                    .map(|&s| (volume(&m, &[s]), counts(&m, &[s])))
                    .collect();
                for (s, (v, n)) in out.into_iter().zip(before) {
                    let moved = transform(&mut m, s, &motion).expect("moves");
                    assert!((volume(&m, &[moved]) - v).abs() < 1e-9 * v.max(1.0), "{at}");
                    assert_eq!(counts(&m, &[moved]), n, "{at}");
                    let shared = on_two_cylinders(&m, &[moved]);
                    assert_eq!(shared.len(), 2, "{at}");
                    for e in shared {
                        assert_eq!(m.edge(e).piece, EdgePiece::Only, "{at}");
                        assert!(
                            matches!(m.edge_curve(e), nacre_geom::Curve::Line(_)),
                            "{at}"
                        );
                    }
                }
                assert_eq!(nacre_validate::validate(&m), [], "{at}");
            }
        }
    }
}

/// **Two tangent rods that stand one on the other share the point where their circles touch, and
/// build.** One disk inside the other's rim is one body, two beside each other two; the bores of two
/// plates, one tangent inside the other, one block. Joined elsewhere, two rods beside each other are
/// a body pinched at the point.
#[test]
fn tangent_rods_stacked_are_built() {
    use BoolKind::{Cut, Fuse};
    let base = || Prim::Rod([0.0; 3], Z, Y, 3.0, 1.0);
    let on = |x, r, seam| one(Prim::Rod([x, 0.0, 1.0], Z, seam, r, 1.0));
    let plate = |z0, x, r| {
        with(
            Prim::Box([-5.0, -5.0, z0], [5.0, 5.0, z0 + 1.0]),
            &[(Cut, Prim::Rod([x, 0.0, -1.0], Z, Y, r, 4.0))],
        )
    };
    let whole = |r: f64| PI * r * r;
    let rows = [
        (
            "inside",
            one(base()),
            on(2.0, 1.0, Y),
            [whole(3.0), whole(1.0)],
            1,
        ),
        (
            "inside, wider",
            one(base()),
            on(1.0, 2.0, Y),
            [whole(3.0), whole(2.0)],
            1,
        ),
        (
            "beside",
            one(base()),
            on(4.0, 1.0, X),
            [whole(3.0), whole(1.0)],
            2,
        ),
        (
            "two bored plates",
            plate(0.0, 0.0, 3.0),
            plate(1.0, 2.0, 1.0),
            [100.0 - whole(3.0), 100.0 - whole(1.0)],
            1,
        ),
    ];
    for (name, a, b, [va, vb], bodies) in &rows {
        for (kind, swap, col) in WAYS {
            let at = format!("{name}, {kind:?}, swapped {swap}");
            let mut m = Model::new();
            let (sa, sb) = (a.build(&mut m), b.build(&mut m));
            let (sa, sb) = if swap { (sb, sa) } else { (sa, sb) };
            let out =
                crate::boolean(&mut m, kind, sa, sb).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            let (want, n) = [(va + vb, *bodies), (*va, 1), (*vb, 1), (0.0, 0)][col];
            assert_eq!(out.len(), n, "{at}");
            assert!((volume(&m, &out) - want).abs() < 1e-9, "{at}");
            assert_eq!(on_two_cylinders(&m, &out), [], "{at}");
            assert_eq!(nacre_validate::validate(&m), [], "{at}");
        }
    }
    let joined = with(
        base(),
        &[
            (Fuse, Prim::Box([-1.0, -1.0, 0.5], [1.0, 1.0, 4.0])),
            (Fuse, Prim::Box([-0.5, -0.5, 1.5], [4.0, 0.5, 1.75])),
        ],
    );
    for (at, got) in answers("joined elsewhere", &joined, &on(4.0, 1.0, X)) {
        if at.contains("Fuse") {
            assert!(
                matches!(
                    got,
                    Err(BoolError::Rejected {
                        reason: RejectReason::NonManifoldVertex,
                        at: Some(crate::RejectWhere::Point(p)),
                    }) if p.as_array() == [3.0, 0.0, 1.0]
                ),
                "{at}: {got:?}"
            );
        } else {
            got.unwrap_or_else(|e| panic!("{at}: {e:?}"));
        }
    }
}

/// **Rods that touch along a line are built, apart and one in the other** — beside each other they share
/// nothing and are two bodies; one inside the other is all they share, and is not taken out: what is left
/// would touch itself along the line. At heights that differ, about a line on a 3-4-5 triangle, their
/// axes stated opposite ways or leaning, with an end cut by a slant, and with a line on each side.
#[test]
fn rods_that_touch_along_a_line_are_built() {
    use BoolKind::{Cut, Fuse};
    let whole = [0.0, 10.0];
    let post = || one(rod([0.0; 2], 3.0, whole));
    let within = [2.0, 8.0];
    let (axis, u, v) = ([0.6, 0.0, 0.8], [0.8, 0.0, -0.6], [0.0, 1.0, 0.0]);
    let leaning = |x: f64, r, [z0, z1]: [f64; 2]| {
        let foot = core::array::from_fn(|k| {
            let at = 0.1 + x * u[k] + z0 * axis[k];
            (at * 1e6).round() / 1e6
        });
        one(Prim::Rod(foot, axis, v, r, z1 - z0))
    };
    let slant = |c, r| with(rod(c, r, [-2.0, 4.0]), &[(Cut, Prim::Roof(1.0, 0.5))]);
    let rows = [
        (
            "beside",
            post(),
            one(rod([4.0, 0.0], 1.0, [2.0, 12.0])),
            0.0,
        ),
        (
            "within",
            post(),
            one(rod([2.0, 0.0], 1.0, within)),
            6.0 * PI,
        ),
        (
            "3-4-5, beside",
            post(),
            one(rod([-3.0, 4.0], 2.0, whole)),
            0.0,
        ),
        (
            "3-4-5, within",
            post(),
            one(rod([1.2, 1.6], 1.0, within)),
            6.0 * PI,
        ),
        (
            "opposite ways, beside",
            post(),
            one(rod_down([4.0, 0.0], 1.0, within, Y)),
            0.0,
        ),
        (
            "opposite ways, within",
            post(),
            one(rod_down([2.0, 0.0], 1.0, whole, Y)),
            10.0 * PI,
        ),
        (
            "leaning, beside",
            leaning(0.0, 3.0, whole),
            leaning(4.0, 1.0, [2.0, 12.0]),
            0.0,
        ),
        (
            "leaning, within",
            leaning(0.0, 3.0, whole),
            leaning(2.0, 1.0, within),
            6.0 * PI,
        ),
        ("a slant", slant([0.0; 2], 1.0), slant([1.5, 0.0], 0.5), 0.0),
        // Under the slant over the small disk: its height over the centre, `1 + 0.5 · 0.5`.
        (
            "a slant, within",
            slant([0.0; 2], 1.0),
            one(rod([0.5, 0.0], 0.5, [-3.0, 5.0])),
            3.25 * PI / 4.0,
        ),
        (
            "between two",
            with(
                rod([-3.0, 0.0], 2.0, whole),
                &[
                    (Fuse, Prim::Box([-3.0, -5.0, 0.0], [3.0, -1.5, 10.0])),
                    (Fuse, rod([3.0, 0.0], 2.0, whole)),
                ],
            ),
            one(rod([0.0; 2], 1.0, [2.0, 12.0])),
            0.0,
        ),
    ];
    let pinched = Some(RejectReason::NonManifoldResultEdge);
    for (name, a, b, both) in rows {
        let got = said_of(name, both, pinched, |m| (a.build(m), b.build(m)));
        let want = match name {
            "a slant, within" => "1-21",
            _ if both == 0.0 => "2110",
            _ => "1-01",
        };
        assert_eq!(got, want, "{name}");
    }
}

/// **What is still refused of two parallel cylinders, by the pair rule's name**: a flat face on a plane
/// that holds the line two sides
/// cross on, though the face is ten above both rods, or the line they touch along — and the same arm half
/// a unit longer builds.
#[test]
fn a_plane_that_holds_the_line_is_refused() {
    use BoolKind::Fuse;
    let post = |r| rod([0.0; 2], r, [0.0, 10.0]);
    let arm = |x: f64| {
        with(
            post(5.0),
            &[
                (Fuse, Prim::Box([-1.0, -1.0, 9.0], [1.0, 1.0, 25.0])),
                (Fuse, Prim::Box([-2.0, -2.0, 20.0], [x, 2.0, 25.0])),
            ],
        )
    };
    for (name, a, b) in [
        (
            "a face on the lines' plane",
            arm(3.0),
            one(rod([6.0, 0.0], 5.0, [0.0, 10.0])),
        ),
        (
            "a face on the plane that touches both",
            arm(5.0),
            one(rod([8.0, 0.0], 3.0, [0.0, 10.0])),
        ),
    ] {
        for (kind, swap, _) in WAYS {
            let at = format!("{name}, {kind:?}, swapped {swap}");
            let mut m = Model::new();
            let (sa, sb) = (a.build(&mut m), b.build(&mut m));
            let (sa, sb) = if swap { (sb, sa) } else { (sa, sb) };
            let got = crate::boolean(&mut m, kind, sa, sb);
            assert_eq!(refusal(got, &at), RejectReason::CylinderPairContact, "{at}");
        }
    }
    built_as_the_solids_say(
        "a face beside the lines' plane",
        &arm(3.5),
        &one(rod([6.0, 0.0], 5.0, [0.0, 10.0])),
    );
}

/// **Two cylinders one in their `f64` numbers are refused, whatever stands between them.** A bore
/// slid by the binary double nearest `10.7` onto the axis `x = 18` misses it by `7.1e-16`, which no
/// `f64` near 18 can say: a crescent between the two sides has no width, on the caps of two stacked
/// ones as on the sides of two side by side.
#[test]
fn two_cylinders_one_in_f64_are_refused() {
    let slid = |m: &mut Model, z: [f64; 2]| {
        let s = rod([7.3, 0.0], 2.0, z).build(m);
        let by = Isometry::translation([
            Rat::try_from_f64(10.7).expect("a double"),
            Rat::from_int(0),
            Rat::from_int(0),
        ]);
        transform(m, s, &by).expect("slides")
    };
    for (name, z) in [
        ("beside", [-1.0, 5.0]),
        ("one height", [0.0, 4.0]),
        ("stacked", [4.0, 7.0]),
    ] {
        for (kind, swap, _) in WAYS {
            let at = format!("{name}, {kind:?}, swapped {swap}");
            let mut m = Model::new();
            let a = rod([18.0, 0.0], 2.0, [0.0, 4.0]).build(&mut m);
            let b = slid(&mut m, z);
            let axis = |s| {
                let faces = &m.shell(m.solid(s).outer).faces;
                let mut c = faces
                    .iter()
                    .filter_map(|&f| m.surface_cache(m.face(f).surface).cylinder());
                c.next().expect("a side").axis().origin().as_array()
            };
            assert_eq!(axis(a)[..2], axis(b)[..2], "{at}: one axis in f64");
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let got = crate::boolean(&mut m, kind, a, b);
            assert_eq!(refusal(got, &at), RejectReason::CylinderPairContact, "{at}");
        }
    }
}

/// **Radii a last place apart are two cylinders**, on one axis in `f64` too: `2` and the next double
/// about axes `3 · 2⁻⁵²` apart cross, and both lines are recorded. The setup is asked and no body
/// built: what stands between the two is thinner than the mesher draws.
#[test]
fn radii_a_last_place_apart_on_one_f64_axis_are_two_cylinders() {
    let ulp = f64::EPSILON * 2.0;
    for swap in [false, true] {
        let mut m = Model::new();
        let a = rod([18.0, 0.0], 2.0 + ulp, [0.0, 4.0]).build(&mut m);
        let b = rod([18.0, 0.0], 2.0, [-1.0, 5.0]).build(&mut m);
        let by = Isometry::translation([
            Rat::try_from_f64(1.5 * ulp).expect("a double"),
            Rat::from_int(0),
            Rat::from_int(0),
        ]);
        let b = transform(&mut m, b, &by).expect("slides");
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let setup = plane_index_setup::<nacre_exact::Rat>(&m, a, b)
            .unwrap_or_else(|e| panic!("{swap}: {e:?}"));
        let pieces: Vec<usize> = setup
            .cyls
            .iter()
            .map(|c| c.crossings.iter().map(|x| x.pieces.len()).sum())
            .collect();
        assert_eq!(pieces, [2, 2], "swapped {swap}");
    }
}
