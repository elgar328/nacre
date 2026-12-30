//! Corners on two cylinders' curve, read on the plane class through them: which way the traces of two
//! cylinders leave one, and where a point is against a ring that has one.
//!
//! Every class here is across `z`, and what is expected is worked out in the plane from the numbers
//! the cylinders are stated by, in `f64`.

use super::*;
use crate::planes::{PairPointName, WorkingCyl, WorkingPlane};
use nacre_exact::{BigRat, NumDef, Rat};
use nacre_geom::intersect::RingSide;
use nacre_judge::predicate::PairPoints;
use nacre_topo::CylinderRat;

type V2 = [f64; 2];

fn dot(a: V2, b: V2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: V2, b: V2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sign(x: f64) -> i8 {
    if x.abs() < 1e-9 { 0 } else { x.signum() as i8 }
}

/// Name `at` on the class `plane`, by their places in the list, the points of classes 0 and 1: the
/// table of them.
fn name_on(plane: &mut WorkingPlane, at: Vec<[NumDef; 3]>) -> PairPoints {
    let cyls = [0, 1];
    plane.pair_points = (0..at.len())
        .map(|rank| PairPointName { cyls, rank })
        .collect();
    (0..).zip(at).map(|(rank, at)| ((cyls, rank), at)).collect()
}

/// The caps of a cube from `z = 0` to `1`: the class, its height, and which way along `z` its face
/// looks.
fn caps() -> (Vec<WorkingPlane>, [(usize, i128, i8); 2]) {
    let (planes, _) = super::rings::stated_planes_beside_a_unit_cylinder();
    let jd = crate::planes::test_judge(&planes);
    let at = [(1, -1), (3, 1)].map(|(z, up)| (super::rings::class_at(&jd, 2, z as f64), z, up));
    (planes, at)
}

/// A cylinder through `o` along `m`; the seam is any way square to it.
fn rod(o: [i128; 3], m: [i128; 3], r2: BigRat) -> CylinderRat {
    let ri = Rat::from_int;
    let e = if m[0] == 0 && m[1] == 0 {
        [1, 0, 0]
    } else {
        [m[1], -m[0], 0]
    };
    CylinderRat::new(o.map(ri), m.map(ri), e.map(ri), r2).expect("a cylinder")
}

/// One trace through the origin of the class: the cylinder that leaves it, which ruling where it is
/// one, and the way it runs there as the cylinder says — a tangent and the bend to the left about `z`.
struct Trace {
    def: CylinderRat,
    ruling: Option<i8>,
    tangent: V2,
    bend: f64,
}

/// The section, through the origin of the class at height `z`, of a cylinder about the line through
/// `(c, z)` along `m`: `Q(x − c) · (x − c) = r²` for `Q = 1 − m₂m₂ᵀ/|m|²`.
fn section(c: [i128; 2], m: [i128; 3], z: i128) -> Trace {
    let mm = m.iter().map(|x| x * x).sum::<i128>();
    let cm = c[0] * m[0] + c[1] * m[1];
    let r2 = BigRat::from(Rat::new((c[0] * c[0] + c[1] * c[1]) * mm - cm * cm, mm).unwrap());
    let q = |v: V2| {
        let along = (v[0] * m[0] as f64 + v[1] * m[1] as f64) / mm as f64;
        [v[0] - along * m[0] as f64, v[1] - along * m[1] as f64]
    };
    let out = q([-c[0] as f64, -c[1] as f64]);
    // Counter-clockwise about an axis that looks down is clockwise about `z`.
    let up = m[2].signum() as f64;
    let tangent = [-up * out[1], up * out[0]];
    Trace {
        def: rod([c[0], c[1], z], m, r2),
        ruling: None,
        tangent,
        bend: up * dot(tangent, q(tangent)) / dot(out, out).sqrt() / dot(tangent, tangent),
    }
}

/// The ruling along `d` through the origin, of a cylinder one above the class about a line at `c`.
fn ruling(c: [i128; 2], d: [i128; 2], side: i8, z: i128) -> Trace {
    let dd = d[0] * d[0] + d[1] * d[1];
    let off = c[0] * d[1] - c[1] * d[0];
    let r2 = BigRat::from(Rat::new(off * off + dd, dd).unwrap());
    Trace {
        def: rod([c[0], c[1], z + 1], [d[0], d[1], 0], r2),
        ruling: Some(side),
        tangent: d.map(|x| x as f64),
        bend: 0.0,
    }
}

/// Circles with their axes up and down, sections of leaning cylinders and rulings, all through one
/// point — many of them along one line there, on both its sides, and two with one bend.
fn traces(z: i128) -> Vec<Trace> {
    let (up, down) = ([0, 0, 1], [0, 0, -1]);
    vec![
        section([0, 1], up, z),
        section([0, 2], down, z),
        section([0, 4], up, z),
        section([0, -2], up, z),
        section([0, -3], down, z),
        section([1, 0], up, z),
        section([3, 4], up, z),
        section([6, 8], down, z),
        // Bends as the circle of radius 4 on its side does.
        section([0, 2], [1, 0, 1], z),
        section([0, -3], [2, 0, -1], z),
        section([1, 1], [0, 1, 2], z),
        ruling([0, 0], [1, 0], 0, z),
        ruling([0, 1], [-1, 0], 1, z),
        ruling([0, -2], [4, -3], -1, z),
        ruling([5, 0], [0, 1], 1, z),
    ]
}

/// **The traces of two cylinders leave a shared point in the order of their tangents, and of their
/// bends where those agree** — every pair of [`traces`], each run both ways, on a class that looks up
/// and on one that looks down: the turn from one to the other, whether they are a half turn apart,
/// whether they are one trace run both ways, and the whole order round the point.
#[test]
fn traces_leave_a_shared_point_by_their_tangents_and_their_bends() {
    let (mut planes, caps) = caps();
    let node = NodeId::pair_point([0, 1], 0);
    for (p, z, looks) in caps {
        // A name is one point: the other cap's is another boolean's.
        for q in &mut planes {
            q.pair_points.clear();
        }
        let at = [0, 0, z].map(|v| NumDef::from(Rat::from_int(v)));
        let points = name_on(&mut planes[p], vec![at]);
        let jd = crate::planes::test_judge(&planes).stating(&points);
        // What a pair decided by bending alone came to, so that neither kind is absent.
        let (mut bent, mut alike) = (0, 0);
        let traces = traces(z);
        let cyls = crate::tests::hand_stated_cyls(
            &traces.iter().map(|t| t.def.clone()).collect::<Vec<_>>(),
        );
        let runs: Vec<(usize, bool, V2, f64, EdgeDir)> = traces
            .iter()
            .enumerate()
            .flat_map(|(k, t)| [(k, t, true), (k, t, false)])
            .map(|(k, t, along)| {
                let carrier = match t.ruling {
                    None => Carrier::Arc(Box::new(ArcCarrier {
                        cyl: k,
                        def: t.def.clone(),
                        plane: p,
                        ccw: along,
                    })),
                    Some(side) => Carrier::Ruling(Box::new(RulingCarrier {
                        cyl: k,
                        def: t.def.clone(),
                        side,
                        up: along,
                        plane: p,
                    })),
                };
                let e = RingEdge {
                    node,
                    to: node,
                    carrier,
                    from_h: EndPin::Cylinder,
                    to_h: EndPin::Cylinder,
                };
                let way = if along { 1.0 } else { -1.0 };
                let dir = dir_at(&jd, &cyls, p, &e, node).expect("a direction");
                (k, along, t.tangent.map(|x| way * x), way * t.bend, dir)
            })
            .collect();
        for (i, (ka, wa, ta, ba, a)) in runs.iter().enumerate() {
            for (j, (kb, wb, tb, bb, b)) in runs.iter().enumerate() {
                let at = format!("{ka} {wa} to {kb} {wb}, looking {looks}");
                let across = looks * sign(cross(*ta, *tb));
                assert_eq!(
                    turn(&jd, p, a, b).expect("a turn"),
                    across,
                    "{at}: the turn"
                );
                let agree = dot(*ta, *tb) > 0.0;
                let apart = across == 0 && !agree;
                assert_eq!(
                    departure_pole(&jd, p, a, b).expect("read"),
                    apart,
                    "{at}: a half turn apart"
                );
                assert_eq!(antiparallel(a, b), ka == kb && wa != wb, "{at}: one trace");
                let bend = if across == 0 && agree {
                    looks * sign(bb - ba)
                } else {
                    0
                };
                if across == 0 && agree && i != j {
                    *if bend == 0 { &mut alike } else { &mut bent } += 1;
                }
                assert_eq!(
                    departure_turn(&jd, p, a, b).expect("a turn"),
                    if across != 0 { across } else { bend },
                    "{at}: the turn, bends read"
                );
            }
        }
        assert!(
            bent > 50 && alike > 0,
            "{bent} by their bends, {alike} alike"
        );

        // Round the point, but for the section that bends as a circle does and the second ruling
        // along `x`: two that leave as one have no order.
        let every: Vec<EdgeDir> = runs.iter().map(|r| r.4.clone()).collect();
        assert_eq!(
            angular_order(&jd, p, &every),
            Err(reject(RejectReason::UnorderedEdges))
        );
        let round: Vec<_> = runs.iter().filter(|r| ![8, 12].contains(&r.0)).collect();
        let dirs: Vec<EdgeDir> = round.iter().map(|r| r.4.clone()).collect();
        let got = angular_order(&jd, p, &dirs).expect("ordered");
        let mut want: Vec<usize> = (0..round.len()).collect();
        let place = |i: usize| {
            let (_, _, t, bend, _) = round[i];
            let turn = f64::from(looks) * t[1].atan2(t[0]);
            // `−π` and `π` are one way.
            let turn = if turn < 1e-6 - std::f64::consts::PI {
                -turn
            } else {
                turn
            };
            ((turn * 1e6).round(), f64::from(looks) * bend)
        };
        want.sort_by(|&a, &b| place(a).partial_cmp(&place(b)).expect("numbers"));
        let start = got.iter().position(|&i| i == want[0]).expect("there");
        let got: Vec<usize> = (0..got.len())
            .map(|i| got[(start + i) % got.len()])
            .collect();
        assert_eq!(got, want, "round the point, looking {looks}");
    }
}

/// **Two straight departures along one line that leave opposite ways are one line**, whoever states
/// them: at a point of the curve a wall's line, and a ruling of either cylinder. A circle that touches
/// the line there leaves the other way too, and is no part of it.
#[test]
fn straight_traces_of_one_line_are_one_whoever_states_them() {
    let (mut planes, caps) = caps();
    let node = NodeId::pair_point([0, 1], 0);
    let wall = super::rings::class_at(&crate::planes::test_judge(&planes), 1, 0.0);
    let (p, z, _) = caps[0];
    let points = name_on(
        &mut planes[p],
        vec![[0, 0, z].map(|v| NumDef::from(Rat::from_int(v)))],
    );
    let jd = crate::planes::test_judge(&planes).stating(&points);
    let along = [ruling([0, 0], [1, 0], 0, z), ruling([0, 1], [-1, 0], 1, z)];
    let round = section([0, 1], [0, 0, 1], z);
    let defs = along.iter().chain([&round]).map(|t| t.def.clone());
    let cyls = crate::tests::hand_stated_cyls(&defs.collect::<Vec<_>>());
    let dir = |carrier| {
        let e = RingEdge {
            node,
            to: node,
            carrier,
            from_h: EndPin::Cylinder,
            to_h: EndPin::Cylinder,
        };
        dir_at(&jd, &cyls, p, &e, node).expect("a direction")
    };
    let mut runs = Vec::new();
    for on in [true, false] {
        runs.push(dir(Carrier::Plane {
            wall,
            sense: Some(if on { 1 } else { -1 }),
        }));
        for (k, t) in along.iter().enumerate() {
            runs.push(dir(Carrier::Ruling(Box::new(RulingCarrier {
                cyl: k,
                def: t.def.clone(),
                side: t.ruling.expect("a ruling"),
                up: on,
                plane: p,
            }))));
        }
        runs.push(dir(Carrier::Arc(Box::new(ArcCarrier {
            cyl: 2,
            def: round.def.clone(),
            plane: p,
            ccw: on,
        }))));
    }
    let straight = |i: usize| i % 4 != 3;
    let mut poles = 0;
    for (i, a) in runs.iter().enumerate() {
        for (j, b) in runs.iter().enumerate() {
            assert_eq!(turn(&jd, p, a, b).expect("a turn"), 0, "one line");
            let apart = departure_pole(&jd, p, a, b).expect("read");
            let one = apart && (straight(i) && straight(j) || i % 4 == j % 4);
            assert_eq!(
                one_carrier_pole(&jd, p, a, b).expect("read"),
                one,
                "{i} and {j}"
            );
            poles += usize::from(one);
        }
    }
    assert_eq!(
        poles,
        2 * 9 + 2,
        "three straight ones each way, and the circle"
    );
}

/// One edge of a ring in the plane, from its corner to the next.
#[derive(Clone, Copy)]
enum Side {
    Straight,
    /// Round a cylinder about `(c, z)` along `m`, counter-clockwise about it or not.
    Round([i128; 2], [i128; 3], bool),
}

/// A coordinate: `a·√b`.
type Root = (i128, i128);

/// A name, and each corner with the edge that leaves it.
type Ring2 = (&'static str, Vec<([Root; 2], Side)>);

fn root((a, b): Root) -> NumDef {
    NumDef::from(Rat::from_int(a)).mul(&NumDef::from(Rat::from_int(b)).sqrt().expect("a root"))
}

/// Points along an edge, close together, its first corner among them: a section runs as
/// `(α cos φ, β sin φ)` in the plane where its axis leans.
fn along(from: V2, to: V2, side: Side) -> Vec<V2> {
    let Side::Round(c, m, ccw) = side else {
        return vec![from];
    };
    let (c, m) = (c.map(|x| x as f64), m.map(|x| x as f64));
    let ccw = ccw == (m[2] > 0.0);
    let flat = m[0].hypot(m[1]);
    let u = if flat == 0.0 {
        [1.0, 0.0]
    } else {
        [m[0] / flat, m[1] / flat]
    };
    let stretch = flat.hypot(m[2]) / m[2].abs();
    let phase = |p: V2| {
        let d = [p[0] - c[0], p[1] - c[1]];
        cross(u, d).atan2(dot(u, d) / stretch)
    };
    let d = [from[0] - c[0], from[1] - c[1]];
    let r = cross(u, d).hypot(dot(u, d) / stretch);
    let (a, b) = (phase(from), phase(to));
    let turn = std::f64::consts::TAU;
    let mut span = if ccw { b - a } else { a - b }.rem_euclid(turn);
    if span < 1e-9 || turn - span < 1e-9 {
        span = turn;
    }
    (0..20_000)
        .map(|i| {
            let t = a + if ccw { span } else { -span } * f64::from(i) / 20_000.0;
            let (x, y) = (r * stretch * t.cos(), r * t.sin());
            [c[0] + x * u[0] - y * u[1], c[1] + x * u[1] + y * u[0]]
        })
        .collect()
}

/// **A point against a ring with corners on two cylinders' curve**: an arc of less than half a turn
/// and of more, run each way, half a turn, a whole one from a corner back to it, arcs that bend the
/// same way and apart, sections of a leaning cylinder and corners no rational states — over a lattice
/// that holds the corners' heights, points on the chords, on the arcs, between the two and past them.
/// On a class that looks up and on one that looks down.
#[test]
fn a_point_is_read_against_a_ring_with_corners_on_two_curves() {
    use Side::{Round, Straight};
    const UP: [i128; 3] = [0, 0, 1];
    const DOWN: [i128; 3] = [0, 0, -1];
    const LEAN: [i128; 3] = [1, 0, 1];
    let n = |x: i128| (x, 1);
    let rings: Vec<Ring2> = vec![
        (
            "a cap",
            vec![
                ([n(3), n(4)], Round([0, 0], UP, true)),
                ([n(-3), n(4)], Straight),
            ],
        ),
        (
            "a cap, run back",
            vec![
                ([n(-3), n(4)], Round([0, 0], UP, false)),
                ([n(3), n(4)], Straight),
            ],
        ),
        (
            "all but a cap",
            vec![
                ([n(-3), n(4)], Round([0, 0], UP, true)),
                ([n(3), n(4)], Straight),
            ],
        ),
        (
            "all but a cap, about an axis that looks down",
            vec![
                ([n(-3), n(4)], Round([0, 0], DOWN, false)),
                ([n(3), n(4)], Straight),
            ],
        ),
        (
            "half a disk",
            vec![
                ([n(5), n(0)], Round([0, 0], UP, true)),
                ([n(-5), n(0)], Straight),
            ],
        ),
        (
            "half a disk, on its side",
            vec![
                ([n(0), n(5)], Round([0, 0], UP, true)),
                ([n(0), n(-5)], Straight),
            ],
        ),
        (
            "a lens",
            vec![
                ([n(3), n(4)], Round([0, 0], UP, true)),
                ([n(-3), n(4)], Round([0, 8], UP, true)),
            ],
        ),
        (
            "a crescent",
            vec![
                ([n(3), n(4)], Round([0, 0], UP, true)),
                ([n(-3), n(4)], Round([0, 3], UP, false)),
            ],
        ),
        (
            "a disk and a wedge on one corner",
            vec![
                ([n(5), n(0)], Round([0, 0], UP, true)),
                ([n(5), n(0)], Straight),
                ([n(8), n(2)], Straight),
                ([n(8), n(-2)], Straight),
            ],
        ),
        (
            "a slab with a bite back to its corner",
            vec![
                ([n(5), n(0)], Round([3, 0], DOWN, true)),
                ([n(5), n(0)], Straight),
                ([n(5), n(5)], Straight),
                ([n(-6), n(5)], Straight),
                ([n(-6), n(-5)], Straight),
                ([n(5), n(-5)], Straight),
            ],
        ),
        ("a disk", vec![([n(3), n(4)], Round([0, 0], UP, true))]),
        (
            "part of a leaning section",
            vec![
                ([n(4), n(1)], Round([0, 0], LEAN, true)),
                ([n(-4), n(-1)], Straight),
            ],
        ),
        (
            "the rest of it",
            vec![
                ([n(4), n(-1)], Round([0, 0], LEAN, false)),
                ([n(4), n(1)], Straight),
            ],
        ),
        (
            "corners in radicals",
            vec![
                ([(2, 2), n(1)], Round([0, 0], UP, true)),
                ([(-2, 2), n(1)], Round([0, 0], UP, true)),
                ([n(0), n(-3)], Straight),
            ],
        ),
    ];
    let (mut planes, caps) = caps();
    for (p, z, looks) in caps {
        // A name is one point: the other cap's are another boolean's.
        for q in &mut planes {
            q.pair_points.clear();
        }
        for (name, sides) in &rings {
            let corner = |i: usize| sides[i % sides.len()].0;
            let place = |i: usize| corner(i).map(|(a, b)| a as f64 * (b as f64).sqrt());
            let at = (0..sides.len())
                .map(|i| {
                    let [x, y] = corner(i).map(root);
                    [x, y, NumDef::from(Rat::from_int(z))]
                })
                .collect();
            let points = name_on(&mut planes[p], at);
            let jd = crate::planes::test_judge(&planes).stating(&points);
            // A corner that comes twice is one point.
            let node = |i: usize| {
                let i = i % sides.len();
                let first = (0..=i).find(|&j| corner(j) == corner(i)).expect("itself");
                NodeId::pair_point([0, 1], first)
            };
            let ring: Vec<RingEdge> = (0..sides.len())
                .map(|i| RingEdge {
                    node: node(i),
                    to: node(i + 1),
                    carrier: match sides[i].1 {
                        Straight => Carrier::Plane {
                            wall: 0,
                            sense: None,
                        },
                        Round(c, m, ccw) => {
                            // `r²` by the corner, which is a rational number for each of these.
                            let [x, y] = place(i);
                            let d = [x - c[0] as f64, y - c[1] as f64];
                            let mm = m.iter().map(|x| x * x).sum::<i128>();
                            let on = d[0] * m[0] as f64 + d[1] * m[1] as f64;
                            let r2 = (dot(d, d) * mm as f64 - on * on).round() as i128;
                            Carrier::Arc(Box::new(ArcCarrier {
                                cyl: 0,
                                def: rod(
                                    [c[0], c[1], z],
                                    m,
                                    BigRat::from(Rat::new(r2, mm).unwrap()),
                                ),
                                plane: p,
                                ccw,
                            }))
                        }
                    },
                    from_h: EndPin::Cylinder,
                    to_h: EndPin::Cylinder,
                })
                .collect();
            assert!(ring_is_mixed(&ring), "{name}");
            let drawn: Vec<V2> = (0..sides.len())
                .flat_map(|i| along(place(i), place(i + 1), sides[i].1))
                .collect();
            let near = |q: V2| {
                (0..drawn.len()).any(|i| {
                    let (a, b) = (drawn[i], drawn[(i + 1) % drawn.len()]);
                    let (ab, aq) = ([b[0] - a[0], b[1] - a[1]], [q[0] - a[0], q[1] - a[1]]);
                    let t = (dot(ab, aq) / dot(ab, ab).max(1e-300)).clamp(0.0, 1.0);
                    (aq[0] - t * ab[0]).hypot(aq[1] - t * ab[1]) < 1e-5
                })
            };
            // A ray no drawn point is level with.
            let inside = |q: V2| {
                let y = q[1] + 1.234_567e-5;
                (0..drawn.len())
                    .filter(|&i| {
                        let (a, b) = (drawn[i], drawn[(i + 1) % drawn.len()]);
                        (a[1] > y) != (b[1] > y)
                            && a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) > q[0]
                    })
                    .count()
                    % 2
                    == 1
            };
            let mut met = [0; 3];
            for (i, j) in (-13..=17).flat_map(|i| (-13..=17).map(move |j| (i, j))) {
                let q = [i, j].map(|v| f64::from(v) / 2.0);
                let want = if near(q) {
                    RingSide::OnBoundary
                } else if inside(q) {
                    RingSide::Inside
                } else {
                    RingSide::Outside
                };
                met[want as usize] += 1;
                let at = [
                    NumDef::from(Rat::new(i.into(), 2).unwrap()),
                    NumDef::from(Rat::new(j.into(), 2).unwrap()),
                    NumDef::from(Rat::from_int(z)),
                ];
                assert_eq!(
                    stated_ring_side(&jd, &[], p, &at, &ring).expect("a ring"),
                    RingRead::At(want),
                    "{name}, looking {looks}: {q:?}"
                );
            }
            assert!(met.iter().all(|&n| n > 0), "{name}: {met:?}");
        }
    }
}

/// **A straight ring with one such corner is a mixed ring, and a point no rational states is read
/// against it**: the point `(1/2, −√3/2)` of the unit cylinder against triangles with a corner of the
/// curve, which hold it, do not, and have it on a side. And a point of the curve against a ring of
/// plane corners, and against one that has it for a corner.
#[test]
fn a_stated_corner_makes_a_mixed_ring_and_every_point_is_read_against_it() {
    let (mut planes, cyls): (Vec<WorkingPlane>, Vec<WorkingCyl>) =
        super::rings::stated_planes_beside_a_unit_cylinder();
    let class =
        |k: usize, d: f64| super::rings::class_at(&crate::planes::test_judge(&planes), k, d);
    let (top, x0, x05, x2) = (class(2, 3.0), class(0, 0.0), class(0, 0.5), class(0, 2.0));
    let (low, high) = (class(1, -2.0), class(1, 2.0));
    let q = |n: i128, d: i128| NumDef::from(Rat::new(n, d).unwrap());
    let at = |x: NumDef, y: NumDef| [x, y, q(3, 1)];
    let points = name_on(
        &mut planes[top],
        vec![
            at(q(1, 1), q(0, 1)),
            at(q(1, 2), q(1, 1)),
            at(q(1, 3), root((1, 2)).neg()),
        ],
    );
    let jd = crate::planes::test_judge(&planes).stating(&points);
    let plane = |a: usize, b: usize| NodeId::three_planes(Canon3::three([top, a, b]));
    let pair = |rank: usize| NodeId::pair_point([0, 1], rank);
    let point = NodeId::pierce(top, x05, 0, QuadRoot::Lo);
    assert!(
        pierce_coords_rat(&jd, &cyls, point).is_none(),
        "the point has no rational coordinates"
    );
    let face = |corners: &[NodeId]| {
        let ring: Vec<RingEdge> = (0..corners.len())
            .map(|i| RingEdge {
                node: corners[i],
                to: corners[(i + 1) % corners.len()],
                carrier: Carrier::Plane {
                    wall: x0,
                    sense: None,
                },
                from_h: EndPin::Cylinder,
                to_h: EndPin::Cylinder,
            })
            .collect();
        let mixed = corners.iter().any(|&n| is_pair_point(n));
        assert_eq!(ring_is_mixed(&ring), mixed);
        CompFace {
            surf: CompSurf::Plane(top),
            outer: BoundEdges::Ring(ring),
            inner: Vec::new(),
        }
    };
    let rows = [
        (
            "to its right",
            point,
            face(&[plane(x0, low), pair(0), plane(x0, high)]),
            RingSide::Inside,
        ),
        (
            "to its left",
            point,
            face(&[plane(x2, low), plane(x2, high), pair(0)]),
            RingSide::Outside,
        ),
        (
            "on the side below it",
            point,
            face(&[plane(x05, low), plane(x2, low), pair(1)]),
            RingSide::OnBoundary,
        ),
        (
            "the curve's point in a square",
            pair(2),
            face(&[
                plane(x0, low),
                plane(x2, low),
                plane(x2, high),
                plane(x0, high),
            ]),
            RingSide::Inside,
        ),
        (
            "and out of one",
            pair(2),
            face(&[
                plane(x05, low),
                plane(x2, low),
                plane(x2, high),
                plane(x05, high),
            ]),
            RingSide::Outside,
        ),
        (
            "its own corner",
            pair(2),
            face(&[pair(2), plane(x2, low), plane(x2, high)]),
            RingSide::OnBoundary,
        ),
    ];
    for (name, n, face, want) in rows {
        assert_eq!(
            named_point_in_face(&jd, &cyls, n, &face).expect("read"),
            RingRead::At(want),
            "{name}"
        );
    }
}
