//! `Operation::Fillet` — a straight right-angle edge between two plane faces, rounded by a tool and
//! one boolean.
//!
//! Driven through the public front door (`apply`). Every built result is held to its closed-form
//! volume (the tool's section is `r²(1 − π/4)`), its face count, `validate` and the mesher. Every
//! refusal is held to its own name **and** to leaving the live set as it found it: the operation
//! pushes probes and tools before it may refuse.

use crate::common::*;
use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};
use nacre_math::{Point3, Vector3};
use nacre_ops::{
    BoolError, BoolKind, Edge2d, FilletRefusal, OpError, OpOutput, Operation, Profile2d,
    RejectReason, Ring2d, SketchFrame, SketchPlane, apply, fixtures::cuboid, replay,
};
use nacre_store::Handle;
use nacre_topo::{Edge, Model, Solid, Surface};

/// The tool's section: the corner square less the quarter disk.
fn quarter(r: f64) -> f64 {
    r * r * (1.0 - std::f64::consts::FRAC_PI_4)
}

fn near(p: Point3, q: [f64; 3]) -> bool {
    (0..3).all(|k| (p.as_array()[k] - q[k]).abs() < 1e-9)
}

/// The edge of `s` from `a` to `b`, either way round.
fn edge(m: &Model, s: Handle<Solid>, a: [f64; 3], b: [f64; 3]) -> Handle<Edge> {
    let sol = m.solid(s);
    for sh in std::iter::once(sol.outer).chain(sol.cavities.iter().copied()) {
        for &fh in &m.shell(sh).faces {
            let f = m.face(fh);
            for he in std::iter::once(&f.outer)
                .chain(f.inner.iter())
                .flat_map(|l| l.half_edges.iter())
            {
                let [u, v] = m.edge(he.edge).vertices.map(|v| m.vertex_point(v));
                if (near(u, a) && near(v, b)) || (near(u, b) && near(v, a)) {
                    return he.edge;
                }
            }
        }
    }
    panic!("no edge {a:?}–{b:?}")
}

fn fillet(
    m: &mut Model,
    solid: Handle<Solid>,
    edges: Vec<Handle<Edge>>,
    radius: f64,
) -> Result<Handle<Solid>, OpError> {
    apply(
        m,
        &Operation::Fillet {
            solid,
            edges,
            radius,
        },
    )
    .map(|out| {
        let OpOutput::Fillet { solid } = out else {
            unreachable!("a fillet yields a Fillet output")
        };
        solid
    })
}

/// The fillet builds, alone in the live set where `s` was, to `volume` and `faces`, clean and
/// drawn.
fn built(
    c: &str,
    m: &mut Model,
    s: Handle<Solid>,
    edges: Vec<Handle<Edge>>,
    r: f64,
    want: f64,
    faces: usize,
) -> Handle<Solid> {
    let others: Vec<_> = m
        .live_solids()
        .iter()
        .copied()
        .filter(|&h| h != s)
        .collect();
    let out = fillet(m, s, edges, r).unwrap_or_else(|e| panic!("{c}: {e:?}"));
    let mut live = others;
    live.push(out);
    assert_eq!(
        m.live_solids(),
        live.as_slice(),
        "{c}: the result supersedes the input"
    );
    let v = volume(m, out);
    assert!(
        (v - want).abs() < 1e-9 * want.max(1.0),
        "{c}: volume {v}, want {want}"
    );
    assert_eq!(face_count(m, out), faces, "{c}: faces");
    let faults = nacre_validate::validate(m);
    assert!(faults.is_empty(), "{c}: {faults:?}");
    drawn(&c, m, &[out], v);
    out
}

/// The fillet refuses with `want` and leaves the live set as it was.
fn refuses(
    c: &str,
    m: &mut Model,
    s: Handle<Solid>,
    edges: Vec<Handle<Edge>>,
    r: f64,
    want: impl Fn(&OpError) -> bool,
) {
    let before = m.live_solids().to_vec();
    match fillet(m, s, edges, r) {
        Err(e) if want(&e) => {}
        other => panic!("{c}: {other:?}"),
    }
    assert_eq!(
        m.live_solids(),
        before.as_slice(),
        "{c}: the live set is put back"
    );
}

fn prism_z(m: &mut Model, pts: &[[f64; 2]], h: f64) -> Handle<Solid> {
    let p = Profile2d::polygon(pts.iter().map(|&[x, y]| p2(x, y)).collect()).unwrap();
    let op = extrude_op(m, p, h);
    let OpOutput::Extrude { solid, .. } = apply(m, &op).unwrap() else {
        unreachable!()
    };
    solid
}

fn fuse(m: &mut Model, a: Handle<Solid>, b: Handle<Solid>) -> Handle<Solid> {
    boolean_one(m, BoolKind::Fuse, a, b).unwrap()
}

fn cut(m: &mut Model, a: Handle<Solid>, b: Handle<Solid>) -> Handle<Solid> {
    boolean_one(m, BoolKind::Cut, a, b).unwrap()
}

/// `deg`° about the X axis through `pivot` — planes with no rational world name.
fn about_x(deg: i128, pivot: [f64; 3]) -> Isometry {
    Isometry::rotation(Rotation {
        axis: Axis::X,
        pivot: pivot.map(|c| Rat::from_decimal(c).unwrap()),
        angle: Angle::from_deg(Rat::from_int(deg)).unwrap(),
    })
}

/// The L prism whose inner edge stands at `(2, 2)`, arms 2 thick and 10 long.
const L: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 2.0],
    [2.0, 2.0],
    [2.0, 10.0],
    [0.0, 10.0],
];

#[test]
fn a_convex_and_a_concave_edge_round_to_their_closed_forms() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let planes: Vec<_> = {
        let sh = m.solid(bx).outer;
        m.shell(sh)
            .faces
            .iter()
            .map(|&f| m.face(f).surface)
            .collect()
    };
    let e = edge(&m, bx, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    let out = built(
        "vertical",
        &mut m,
        bx,
        vec![e],
        2.0,
        1000.0 - 10.0 * quarter(2.0),
        7,
    );
    // The result's plane faces carry the body's own handles: a result face takes its plane class's
    // representative, the first operand's, so this holds whatever the tool's walls intern onto
    // (`the_tools_planes_are_the_bodys` asks that of the tool).
    let sh = m.solid(out).outer;
    for &f in &m.shell(sh).faces {
        let s = m.face(f).surface;
        if matches!(m.surface(s), Surface::Plane { .. }) {
            assert!(planes.contains(&s), "a plane face on a new handle");
        }
    }

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let e = edge(&m, bx, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    built(
        "horizontal",
        &mut m,
        bx,
        vec![e],
        2.0,
        1000.0 - 10.0 * quarter(2.0),
        7,
    );

    let mut m = Model::new();
    let l = prism_z(&mut m, &L, 10.0);
    let e = edge(&m, l, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    built(
        "concave",
        &mut m,
        l,
        vec![e],
        1.0,
        360.0 + 10.0 * quarter(1.0),
        9,
    );

    // The radius equal to the plate: the tangent line lands on the far edge.
    let mut m = Model::new();
    let plate = cuboid(&mut m, [0.0; 3], [10.0, 10.0, 3.0]);
    let e = edge(&m, plate, [0.0, 10.0, 3.0], [10.0, 10.0, 3.0]);
    built(
        "r = t",
        &mut m,
        plate,
        vec![e],
        3.0,
        300.0 - 10.0 * quarter(3.0),
        6,
    );

    // An edge of a cavity is an edge of the body: concave, the tool filling the void.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let void = cuboid(&mut m, [3.0; 3], [7.0; 3]);
    let s = cut(&mut m, bx, void);
    assert_eq!(m.solid(s).cavities.len(), 1, "the void is a cavity");
    let e = edge(&m, s, [3.0, 3.0, 3.0], [3.0, 3.0, 7.0]);
    built(
        "cavity",
        &mut m,
        s,
        vec![e],
        1.0,
        1000.0 - 64.0 + 4.0 * quarter(1.0),
        13,
    );
}

#[test]
fn an_edge_ending_on_a_wall_rounds_up_to_the_wall() {
    let mut m = Model::new();
    let plate = cuboid(&mut m, [0.0; 3], [20.0, 20.0, 2.0]);
    let block = cuboid(&mut m, [5.0, 5.0, 2.0], [15.0, 15.0, 10.0]);
    let body = fuse(&mut m, plate, block);
    let e = edge(&m, body, [15.0, 15.0, 2.0], [15.0, 15.0, 10.0]);
    built(
        "wall end",
        &mut m,
        body,
        vec![e],
        2.0,
        1600.0 - 8.0 * quarter(2.0),
        12,
    );
}

/// A wall thinner than the radius is rounded while the tool stays inside it: an arm 2 thick takes
/// a radius of 3 on both its outer and its inner edge (the tool reaches `3·(1 − 1/√2) ≈ 0.88`
/// into the corner).
#[test]
fn a_wall_thinner_than_the_radius_does_not_refuse() {
    const THIN: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 2.0],
        [2.0, 2.0],
        [2.0, 20.0],
        [0.0, 20.0],
    ];
    let mut m = Model::new();
    let l = prism_z(&mut m, &THIN, 10.0);
    let e = edge(&m, l, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    built(
        "outer",
        &mut m,
        l,
        vec![e],
        3.0,
        760.0 - 10.0 * quarter(3.0),
        9,
    );

    let mut m = Model::new();
    let l = prism_z(&mut m, &THIN, 10.0);
    let e = edge(&m, l, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    built(
        "inner",
        &mut m,
        l,
        vec![e],
        3.0,
        760.0 + 10.0 * quarter(3.0),
        9,
    );

    // Both at once: their neighbourhoods meet, though each alone builds.
    let mut m = Model::new();
    let l = prism_z(&mut m, &THIN, 10.0);
    let a = edge(&m, l, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let b = edge(&m, l, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    refuses("both", &mut m, l, vec![a, b], 3.0, |e| {
        *e == OpError::Fillet(FilletRefusal::NeighbourhoodsMeet { a: 0, b: 1 })
    });
}

/// What lies off the bands and the tool is the boolean's to keep: a ledge over a convex band —
/// square, or turned with and without a world statement of its planes —, an end on a low wall, an end under a part
/// lid.
#[test]
fn what_lies_off_the_bands_does_not_refuse() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let tower = cuboid(&mut m, [0.0, 0.0, 10.0], [10.0, 2.0, 12.0]);
    let ledge = cuboid(&mut m, [0.0, 0.0, 11.0], [10.0, 9.5, 12.0]);
    let s = fuse(&mut m, bx, tower);
    let s = fuse(&mut m, s, ledge);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    built(
        "ledge",
        &mut m,
        s,
        vec![e],
        2.0,
        1115.0 - 10.0 * quarter(2.0),
        11,
    );

    // The ledge turned 5° about X: it passes over the band, every face of it above the top.
    for (name, stated) in [("turned ledge", true), ("ledge past statement", false)] {
        let mut m = Model::new();
        let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
        let tower = cuboid(&mut m, [0.0, 0.0, 10.0], [10.0, 2.0, 12.0]);
        let ledge = cuboid(&mut m, [0.0, 1.0, 11.0], [10.0, 9.5, 11.5]);
        let pivot = [0.0, 1.5, 11.25];
        let ledge = if stated {
            xf(&mut m, ledge, about_x(5, pivot))
        } else {
            let pivot = pivot.map(|c| Rat::from_decimal(c).unwrap());
            nacre_ops::fixtures::turned_past_statement(&mut m, ledge, Axis::X, 5, pivot)
        };
        let s = fuse(&mut m, bx, tower);
        let s = fuse(&mut m, s, ledge);
        let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
        let (v, n) = (volume(&m, s), face_count(&m, s));
        let want = v - 10.0 * quarter(2.0);
        built(name, &mut m, s, vec![e], 2.0, want, n + 1);
    }

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let wall = cuboid(&mut m, [10.0, 0.0, 0.0], [12.0, 10.0, 9.0]);
    let s = fuse(&mut m, bx, wall);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    built(
        "low wall",
        &mut m,
        s,
        vec![e],
        2.0,
        1180.0 - 10.0 * quarter(2.0),
        10,
    );

    let mut m = Model::new();
    let l = prism_z(&mut m, &L, 10.0);
    let lid = cuboid(&mut m, [1.0, 0.0, 10.0], [10.0, 2.5, 10.5]);
    let s = fuse(&mut m, l, lid);
    let e = edge(&m, s, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    built(
        "part lid",
        &mut m,
        s,
        vec![e],
        1.0,
        371.25 + 10.0 * quarter(1.0),
        13,
    );
}

/// The side is read off the faces' world names, the sense and the orientation — so a body
/// reflected, turned, cut into shape or sketched on a tilted frame rounds the same.
#[test]
fn a_reflected_turned_cut_or_tilted_body_rounds_alike() {
    let want = 1000.0 - 10.0 * quarter(2.0);
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let OpOutput::Mirror { solid } = apply(
        &mut m,
        &Operation::Mirror {
            solid: bx,
            axis: Axis::X,
            offset: nacre_exact::Rat::from_int(0),
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let e = edge(&m, solid, [-10.0, 10.0, 0.0], [-10.0, 10.0, 10.0]);
    built("mirrored", &mut m, solid, vec![e], 2.0, want, 7);

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let turned = xf(&mut m, bx, rot_iso(Axis::Z, 90));
    let e = edge(&m, turned, [0.0, 10.0, 0.0], [0.0, 10.0, 10.0]);
    built("turned", &mut m, turned, vec![e], 2.0, want, 7);

    // A concave edge a cut made.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let notch = cuboid(&mut m, [5.0, 5.0, 0.0], [10.0, 10.0, 10.0]);
    let s = cut(&mut m, bx, notch);
    let e = edge(&m, s, [5.0, 5.0, 0.0], [5.0, 5.0, 10.0]);
    built(
        "cut",
        &mut m,
        s,
        vec![e],
        1.0,
        750.0 + 10.0 * quarter(1.0),
        9,
    );

    // The same concave edge reflected.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let notch = cuboid(&mut m, [5.0, 5.0, 0.0], [10.0, 10.0, 10.0]);
    let s = cut(&mut m, bx, notch);
    let OpOutput::Mirror { solid } = apply(
        &mut m,
        &Operation::Mirror {
            solid: s,
            axis: Axis::X,
            offset: nacre_exact::Rat::from_int(0),
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let e = edge(&m, solid, [-5.0, 5.0, 0.0], [-5.0, 5.0, 10.0]);
    built(
        "mirrored cut",
        &mut m,
        solid,
        vec![e],
        1.0,
        750.0 + 10.0 * quarter(1.0),
        9,
    );

    // A box on the Pythagorean frame: every unit normal rational, none on an axis.
    let mut m = Model::new();
    let f = pythagorean_frame(&mut m, Point3::from_array([0.0; 3]));
    let sq = Profile2d::polygon(vec![
        p2(0.0, 0.0),
        p2(10.0, 0.0),
        p2(10.0, 10.0),
        p2(0.0, 10.0),
    ])
    .unwrap();
    let OpOutput::Extrude { solid, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame: f,
            profile: sq,
            dist: 10.0,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let (u, v, w) = ([0.6, 0.8, 0.0], [-0.48, 0.36, 0.8], [0.64, -0.48, 0.6]);
    let at = |a: f64, b: f64, c: f64| -> [f64; 3] {
        core::array::from_fn(|k| a * u[k] + b * v[k] + c * w[k])
    };
    let e = edge(&m, solid, at(10.0, 10.0, 0.0), at(10.0, 10.0, 10.0));
    built("tilted", &mut m, solid, vec![e], 2.0, want, 7);
}

/// Two edges whose neighbourhoods only touch round in one operation; the two quarter cylinders
/// share an axis and a radius, so they are one face.
#[test]
fn two_edges_apart_round_together() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0, 4.0, 10.0]);
    let a = edge(&m, bx, [0.0, 0.0, 10.0], [10.0, 0.0, 10.0]);
    let b = edge(&m, bx, [0.0, 4.0, 10.0], [10.0, 4.0, 10.0]);
    built(
        "w = 2r",
        &mut m,
        bx,
        vec![a, b],
        2.0,
        400.0 - 20.0 * quarter(2.0),
        6,
    );
}

#[test]
fn replay_reproduces_a_fillet() {
    let mut m = Model::new();
    let profile = Profile2d::polygon(vec![
        p2(0.0, 0.0),
        p2(10.0, 0.0),
        p2(10.0, 10.0),
        p2(0.0, 10.0),
    ])
    .unwrap();
    let extrude = extrude_op(&m, profile, 10.0);
    let OpOutput::Extrude { solid, .. } = apply(&mut m, &extrude).unwrap() else {
        unreachable!()
    };
    let e = edge(&m, solid, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    let op = Operation::Fillet {
        solid,
        edges: vec![e],
        radius: 2.0,
    };
    apply(&mut m, &op).unwrap();
    let again = replay(&[extrude, op]).unwrap();
    let index = |m: &Model| -> Vec<u32> { m.live_solids().iter().map(|h| h.index()).collect() };
    assert_eq!(index(&again), index(&m));
    let (s, t) = (again.live_solids()[0], m.live_solids()[0]);
    assert_eq!(volume(&again, s), volume(&m, t));
    assert_eq!(face_count(&again, s), 7);
}

#[test]
fn every_refusal_names_its_cause_and_keeps_the_live_set() {
    let fr = |r: FilletRefusal| move |e: &OpError| *e == OpError::Fillet(r.clone());

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let e = edge(&m, bx, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    refuses(
        "no edges",
        &mut m,
        bx,
        vec![],
        2.0,
        fr(FilletRefusal::NoEdges),
    );
    refuses(
        "duplicate",
        &mut m,
        bx,
        vec![e, e],
        2.0,
        fr(FilletRefusal::DuplicateEdge { a: 0, b: 1 }),
    );
    for r in [0.0, -1.0, f64::NEG_INFINITY, f64::NAN] {
        refuses(
            "radius",
            &mut m,
            bx,
            vec![e],
            r,
            fr(FilletRefusal::RadiusNotPositive),
        );
    }
    for r in [1e300, f64::INFINITY] {
        refuses(
            "window",
            &mut m,
            bx,
            vec![e],
            r,
            fr(FilletRefusal::RadiusOutsideDecimalWindow),
        );
    }
    let other = cuboid(&mut m, [20.0; 3], [30.0; 3]);
    let foreign = edge(&m, other, [30.0, 30.0, 20.0], [30.0, 30.0, 30.0]);
    refuses(
        "foreign",
        &mut m,
        bx,
        vec![foreign],
        2.0,
        fr(FilletRefusal::EdgeNotOfSolid { edge: 0 }),
    );
    // Two edges meeting at a corner.
    let top = edge(&m, bx, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses(
        "corner",
        &mut m,
        bx,
        vec![e, top],
        2.0,
        fr(FilletRefusal::NeighbourhoodsMeet { a: 0, b: 1 }),
    );
    xf(&mut m, bx, rot_iso(Axis::Z, 90));
    refuses("superseded", &mut m, bx, vec![e], 2.0, |e| {
        *e == OpError::SolidNotLive
    });

    // A rim: a circle edge, not a straight one.
    let mut m = Model::new();
    let disk = nacre_ops::from_paths(vec![Ring2d::circle(p2(0.0, 0.0), 2.0).unwrap()])
        .unwrap()
        .remove(0);
    let op = extrude_op(&m, disk, 3.0);
    let OpOutput::Extrude { solid: cyl, .. } = apply(&mut m, &op).unwrap() else {
        unreachable!()
    };
    let rim = edge(&m, cyl, [2.0, 0.0, 3.0], [2.0, 0.0, 3.0]);
    refuses(
        "rim",
        &mut m,
        cyl,
        vec![rim],
        0.5,
        fr(FilletRefusal::NotStraightBetweenPlanes { edge: 0 }),
    );

    // A quarter-disk post, its arc meeting both lines square: the ruling at (4, 0) has a curved
    // face beside it; the top edge along y = 0 lies between two planes but ends on the cylinder.
    let mut m = Model::new();
    let q = |n: i128| Rat::from_int(n);
    let ring = Ring2d::new(
        vec![[q(0), q(0)], [q(4), q(0)], [q(0), q(4)]],
        vec![
            Edge2d::Line,
            Edge2d::Arc {
                center: [q(0), q(0)].map(Into::into),
                r2: q(16).into(),
                ccw: true,
            },
            Edge2d::Line,
        ],
    )
    .unwrap();
    let post = nacre_ops::from_paths(vec![ring]).unwrap().remove(0);
    let op = extrude_op(&m, post, 5.0);
    let OpOutput::Extrude { solid: post, .. } = apply(&mut m, &op).unwrap() else {
        unreachable!()
    };
    for (c, a, b) in [
        ("ruling", [4.0, 0.0, 0.0], [4.0, 0.0, 5.0]),
        ("ends on the arc", [0.0, 0.0, 5.0], [4.0, 0.0, 5.0]),
    ] {
        let e = edge(&m, post, a, b);
        refuses(
            c,
            &mut m,
            post,
            vec![e],
            0.5,
            fr(FilletRefusal::NotStraightBetweenPlanes { edge: 0 }),
        );
    }
    // The same post turned 30° about z through (1, 1): the wall beside that top edge has no world
    // name now, and the edge still ends on the cylinder — the kind is asked before the statement.
    let turned = xf(&mut m, post, rot30());
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let at = |p: [f64; 3]| {
        [
            1.0 + c * (p[0] - 1.0) - s * (p[1] - 1.0),
            1.0 + s * (p[0] - 1.0) + c * (p[1] - 1.0),
            p[2],
        ]
    };
    let e = edge(&m, turned, at([0.0, 0.0, 5.0]), at([4.0, 0.0, 5.0]));
    refuses(
        "turned, ends on the arc",
        &mut m,
        turned,
        vec![e],
        0.5,
        fr(FilletRefusal::NotStraightBetweenPlanes { edge: 0 }),
    );

    // A round boss whose rim runs through the box's corner: a curved face at the end of the
    // vertical edge makes that end a point on the cylinder, not a three-plane point.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let boss = cylinder(
        &mut m,
        [7.0, 6.0, 10.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        5.0,
        2.0,
    );
    let s = fuse(&mut m, bx, boss);
    let e = edge(&m, s, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    refuses(
        "boss through the end",
        &mut m,
        s,
        vec![e],
        1.0,
        fr(FilletRefusal::NotStraightBetweenPlanes { edge: 0 }),
    );

    // A box turned 30°: its planes have no rational world name.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let turned = xf(&mut m, bx, rot30());
    let v = |p: [f64; 3]| -> [f64; 3] {
        let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let (x, y) = (p[0] - 1.0, p[1] - 1.0);
        [1.0 + c * x - s * y, 1.0 + s * x + c * y, p[2]]
    };
    let e = {
        let sol = m.solid(turned);
        let sh = m.shell(sol.outer);
        // Any vertical edge; find it by its ends' x and y.
        let mut found = None;
        for &fh in &sh.faces {
            for he in &m.face(fh).outer.half_edges {
                let [a, b] = m.edge(he.edge).vertices.map(|v| m.vertex_point(v));
                let w = v([10.0, 10.0, 0.0]);
                if (a.as_array()[0] - w[0]).abs() < 1e-9
                    && (a.as_array()[1] - w[1]).abs() < 1e-9
                    && (b.as_array()[0] - w[0]).abs() < 1e-9
                {
                    found = Some(he.edge);
                }
            }
        }
        found.expect("the turned vertical edge")
    };
    refuses(
        "turned 30°",
        &mut m,
        turned,
        vec![e],
        2.0,
        fr(FilletRefusal::PlaneUnstated { edge: 0 }),
    );

    // The hypotenuse face `x + y = 10` meets the top square, but its unit normal is irrational.
    let mut m = Model::new();
    let tri = prism_z(&mut m, &[[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]], 10.0);
    let e = edge(&m, tri, [10.0, 0.0, 10.0], [0.0, 10.0, 10.0]);
    refuses(
        "x + y",
        &mut m,
        tri,
        vec![e],
        1.0,
        fr(FilletRefusal::NormalNotRational { edge: 0 }),
    );

    // The 3-4-5 prism's acute edge: rational normals, not square.
    let mut m = Model::new();
    let tri = prism_z(&mut m, &[[0.0, 0.0], [4.0, 0.0], [0.0, 3.0]], 5.0);
    let e = edge(&m, tri, [4.0, 0.0, 0.0], [4.0, 0.0, 5.0]);
    refuses(
        "3-4-5",
        &mut m,
        tri,
        vec![e],
        1.0,
        fr(FilletRefusal::NotRightAngle { edge: 0 }),
    );

    // A slanted end face, the top face wider than the edge there: the bands lie on their faces,
    // and a square-ended tool would stop short of the slant.
    let mut m = Model::new();
    let trap = prism_z(
        &mut m,
        &[[0.0, 0.0], [10.0, 0.0], [12.0, 10.0], [0.0, 10.0]],
        10.0,
    );
    let e = edge(&m, trap, [0.0, 0.0, 10.0], [10.0, 0.0, 10.0]);
    refuses(
        "slanted end",
        &mut m,
        trap,
        vec![e],
        2.0,
        fr(FilletRefusal::EndNotSquare { edge: 0 }),
    );

    // A boss standing on the top face inside the tool's cap: off the bands and outside the tool,
    // but the rounding cuts it off the body.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let boss = cuboid(&mut m, [9.2, 9.2, 10.0], [9.8, 9.8, 15.0]);
    let s = fuse(&mut m, bx, boss);
    let e = edge(&m, s, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    refuses(
        "boss on the cap",
        &mut m,
        s,
        vec![e],
        3.0,
        fr(FilletRefusal::ResultNotOneSolid { solids: 2 }),
    );

    // A refusal names the edge by its place in `edges`: the second edge here, after one that rounds.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let slot = cuboid(&mut m, [0.0, 7.9, 9.9], [10.0, 8.05, 10.0]);
    let grooved = cut(&mut m, bx, slot);
    let good = edge(&m, grooved, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let by_groove = edge(&m, grooved, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    let other = cuboid(&mut m, [20.0; 3], [30.0; 3]);
    let foreign = edge(&m, other, [30.0, 30.0, 20.0], [30.0, 30.0, 30.0]);
    refuses(
        "second, foreign",
        &mut m,
        grooved,
        vec![good, foreign],
        2.0,
        fr(FilletRefusal::EdgeNotOfSolid { edge: 1 }),
    );
    refuses(
        "second, by a groove",
        &mut m,
        grooved,
        vec![good, by_groove],
        2.0,
        |e| {
            matches!(
                e,
                OpError::Fillet(FilletRefusal::StripNotOnFace { edge: 1, .. })
            )
        },
    );
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let tunnel = cuboid(&mut m, [0.0, 9.7, 9.7], [10.0, 9.9, 9.9]);
    let tunnelled = cut(&mut m, bx, tunnel);
    let good = edge(&m, tunnelled, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let over = edge(&m, tunnelled, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses(
        "second, over a tunnel",
        &mut m,
        tunnelled,
        vec![good, over],
        2.0,
        fr(FilletRefusal::ToolCrossesBoundary { edge: 1 }),
    );

    // A radius whose square overflows the exact arithmetic.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let e = edge(&m, bx, [10.0, 10.0, 0.0], [10.0, 10.0, 10.0]);
    refuses("r² overflows", &mut m, bx, vec![e], 1e20, |e| {
        *e == OpError::PlaneWithoutExactForm
    });
}

/// An edge whose length no decimal writes (10/3) rounds to its closed form: the tool is swept the
/// exact length, so its far cap lies on the body's end plane.
#[test]
fn an_edge_no_decimal_measures_rounds_exactly() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let c = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let third = Rat::new(10, 3).unwrap();
    let c = xf(
        &mut m,
        c,
        Isometry::translation([third, Rat::from_int(0), Rat::from_int(0)]),
    );
    let s = cut(&mut m, bx, c);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0 / 3.0, 10.0, 10.0]);
    built(
        "10/3",
        &mut m,
        s,
        vec![e],
        1.0,
        1000.0 / 3.0 - 10.0 / 3.0 * quarter(1.0),
        7,
    );
}

/// An edge of a body in twelve decimals rounds to its closed form, convex or concave: rationals have no
/// room for the cylinder and the planes it touches together, and the booleans are counted in stated
/// numbers.
#[test]
fn an_edge_of_long_decimals_rounds_exactly() {
    let (w, l, h, r) = (
        2.345678901234,
        9.876543210987,
        6.789012345678,
        0.712345678912,
    );
    let arms = [[0.0, 0.0], [l, 0.0], [l, w], [w, w], [w, l], [0.0, l]];
    let whole = w * (2.0 * l - w) * h;
    for (c, at, sign) in [("convex", [l, w], -1.0), ("concave", [w, w], 1.0)] {
        let mut m = Model::new();
        let s = prism_z(&mut m, &arms, h);
        let e = edge(&m, s, [at[0], at[1], 0.0], [at[0], at[1], h]);
        let want = whole + sign * h * quarter(r);
        built(c, &mut m, s, vec![e], r, want, 9);
    }
}

/// The bands refuse what would build silently wrong: a radius wider than the plate (the tool
/// overhangs the side face), a groove at the tangent line (the tool cannot reach it), a rib on the
/// band (the cut would sever it) — square or turned, its planes then with no world name — and on a
/// concave edge a radius wider than the inner face or a rib on its band.
#[test]
fn a_band_off_its_face_refuses() {
    // Name, body, edge ends, radius, outward normal of the face named.
    type Case = (
        &'static str,
        fn(&mut Model) -> Handle<Solid>,
        [[f64; 3]; 2],
        f64,
        [f64; 3],
    );
    let cases: [Case; 6] = [
        (
            "r > t",
            |m| cuboid(m, [0.0; 3], [10.0, 10.0, 3.0]),
            [[0.0, 10.0, 3.0], [10.0, 10.0, 3.0]],
            4.0,
            // The side face y = 10: its band runs past the plate's underside.
            [0.0, 1.0, 0.0],
        ),
        (
            "groove",
            |m| {
                let bx = cuboid(m, [0.0; 3], [10.0; 3]);
                let slot = cuboid(m, [0.0, 7.9, 9.9], [10.0, 8.05, 10.0]);
                cut(m, bx, slot)
            },
            [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]],
            2.0,
            [0.0, 0.0, 1.0],
        ),
        (
            "rib",
            |m| {
                let bx = cuboid(m, [0.0; 3], [10.0; 3]);
                let rib = cuboid(m, [0.0, 8.5, 10.0], [10.0, 9.0, 11.0]);
                fuse(m, bx, rib)
            },
            [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]],
            2.0,
            [0.0, 0.0, 1.0],
        ),
        (
            "turned rib",
            |m| {
                let bx = cuboid(m, [0.0; 3], [10.0; 3]);
                let rib = cuboid(m, [2.0, 8.6, 9.0], [8.0, 9.0, 11.0]);
                let rib = xf(m, rib, about_x(5, [5.0, 8.8, 10.0]));
                fuse(m, bx, rib)
            },
            [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]],
            2.0,
            [0.0, 0.0, 1.0],
        ),
        (
            "concave r > face",
            |m| prism_z(m, &L, 10.0),
            [[2.0, 2.0, 0.0], [2.0, 2.0, 10.0]],
            9.0,
            // Both inner faces are 8 wide; the probes name y = 2 first.
            [0.0, 1.0, 0.0],
        ),
        (
            "concave rib",
            |m| {
                let l = prism_z(m, &L, 10.0);
                let rib = cuboid(m, [2.0, 3.0, 0.0], [2.5, 3.5, 10.0]);
                fuse(m, l, rib)
            },
            [[2.0, 2.0, 0.0], [2.0, 2.0, 10.0]],
            2.0,
            // The rib stands on x = 2.
            [1.0, 0.0, 0.0],
        ),
    ];
    for (c, body, [a, b], r, normal) in cases {
        let mut m = Model::new();
        let s = body(&mut m);
        let e = edge(&m, s, a, b);
        let before = m.live_solids().to_vec();
        let Err(OpError::Fillet(FilletRefusal::StripNotOnFace { edge: 0, face })) =
            fillet(&mut m, s, vec![e], r)
        else {
            panic!("{c}: not refused by the band test");
        };
        // The face named is the one whose band is off — the plane with this outward normal.
        let props = nacre_props::face_props(&m, face).unwrap();
        let n = nacre_props::face_normal_at(&m, face, props.centroid).unwrap();
        assert!(
            (n.as_array()[0] - normal[0]).abs() < 1e-9
                && (n.as_array()[1] - normal[1]).abs() < 1e-9
                && (n.as_array()[2] - normal[2]).abs() < 1e-9,
            "{c}: {n:?}"
        );
        assert_eq!(
            m.live_solids(),
            before.as_slice(),
            "{c}: the live set is put back"
        );
    }
}

/// The tool reaching past what it rounds refuses, though every band lies on its face: a
/// corner whose walls are thinner than `r·(1 − 1/√2)` — an L whose arms the cut would part, a
/// frame it would hole —, a tunnel or a void inside a convex tool, material inside a concave one.
#[test]
fn a_tool_reaching_past_what_it_rounds_refuses() {
    let through =
        |e: &OpError| *e == OpError::Fillet(FilletRefusal::ToolCrossesBoundary { edge: 0 });

    let mut m = Model::new();
    let l = prism_z(
        &mut m,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 0.5],
            [0.5, 0.5],
            [0.5, 20.0],
            [0.0, 20.0],
        ],
        10.0,
    );
    let e = edge(&m, l, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    refuses("thin L", &mut m, l, vec![e], 3.0, through);

    let mut m = Model::new();
    let outer = prism_z(
        &mut m,
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]],
        10.0,
    );
    let hole = cuboid(&mut m, [0.5, 0.5, -1.0], [19.5, 19.5, 11.0]);
    let frame = cut(&mut m, outer, hole);
    let e = edge(&m, frame, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    refuses("thin frame", &mut m, frame, vec![e], 3.0, through);

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let tunnel = cuboid(&mut m, [0.0, 9.7, 9.7], [10.0, 9.9, 9.9]);
    let s = cut(&mut m, bx, tunnel);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses("tunnel", &mut m, s, vec![e], 2.0, through);

    let mut m = Model::new();
    let l = prism_z(&mut m, &L, 10.0);
    let plate = cuboid(&mut m, [0.0, 0.0, -1.0], [10.0, 10.0, 0.0]);
    let column = cuboid(&mut m, [2.1, 2.1, 0.0], [2.2, 2.2, 10.0]);
    let s = fuse(&mut m, l, plate);
    let s = fuse(&mut m, s, column);
    let e = edge(&m, s, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    refuses("column", &mut m, s, vec![e], 1.0, through);

    // A closed void crossing the tool's arc alone: the tool passes through its side face, and the
    // boolean that would place the tool builds that — what refuses is what the tool reaches past.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let void = cylinder(
        &mut m,
        [5.0, 9.0, 8.8],
        [1.0, 0.0, 0.0],
        [0.0, 0.8, -0.6],
        0.1,
        0.9,
    );
    let s = cut(&mut m, bx, void);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses("void across the arc", &mut m, s, vec![e], 2.0, through);

    // A bore along the edge, across the arc: the same with the two cylinders' axes parallel. And one the
    // arc touches along a line, `1.32² + 1.76² = (2 + 0.2)²` from its centre (8, 8).
    for (c, y, z) in [
        ("bore across the arc", 9.5, 9.5),
        ("bore along it", 9.32, 9.76),
    ] {
        let mut m = Model::new();
        let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
        let (along, up) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let bore = cylinder(&mut m, [0.0, y, z], along, up, 0.2, 10.0);
        let s = cut(&mut m, bx, bore);
        let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
        refuses(c, &mut m, s, vec![e], 2.0, through);
    }
}

/// A cylinder of radius `r` about the normal `u × v` of the frame at `origin`, swept `dist` along
/// it.
fn cylinder(
    m: &mut Model,
    origin: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    r: f64,
    dist: f64,
) -> Handle<Solid> {
    let plane = SketchPlane::from_axes(
        Point3::from_array(origin),
        Vector3::from_array(u),
        Vector3::from_array(v),
    );
    let frame: SketchFrame = datum_frame(m, plane);
    let disk = nacre_ops::from_paths(vec![Ring2d::circle(p2(0.0, 0.0), r).unwrap()])
        .unwrap()
        .remove(0);
    let OpOutput::Extrude { solid, .. } = apply(
        m,
        &Operation::Extrude {
            frame,
            profile: disk,
            dist,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    solid
}

/// The tool probe's refusal is the boolean's ([`OpError::Boolean`]), and it leaves the live set as
/// it was. Each body here is refused there, before the boolean that places the tool: a void whose
/// round side touches the tool's arc at a point, and an
/// oblique cylinder beside the tool — a bore through the corner square on the Pythagorean frame's
/// normal, a boss leaning over the band from beyond it — which the gate leaves undecided. The probe and the placing boolean pair
/// the same two solids in different operations, so the probe need not refuse first (next test).
#[test]
fn the_tool_probes_refusal_is_the_booleans() {
    let refused_by = |want: RejectReason| move |e: &OpError| matches!(e, OpError::Boolean(BoolError::Rejected { reason, .. }) if *reason == want);

    // The arc is about (8, 8) in this plane and the void's axis runs across it, square to the radius at
    // (9.26, 9.68): `1.26² + 1.68² = (2 + 0.1)²`.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let void = cylinder(
        &mut m,
        [5.0, 9.1, 9.8],
        [1.0, 0.0, 0.0],
        [0.0, -0.6, -0.8],
        0.1,
        0.4,
    );
    let s = cut(&mut m, bx, void);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses(
        "void",
        &mut m,
        s,
        vec![e],
        2.0,
        refused_by(RejectReason::CylinderPairContact),
    );

    // Along `w`, through (5, 8.6, 8.6): it leaves the box through the top below y = 8 and through the
    // back below z = 8, so it misses both bands, and within the corner square it stays inside the
    // quarter disk, so it misses the tool.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let w = [0.64, -0.48, 0.6];
    let o: [f64; 3] = core::array::from_fn(|k| [5.0, 8.6, 8.6][k] - 6.0 * w[k]);
    let bore = cylinder(&mut m, o, [0.6, 0.8, 0.0], [-0.48, 0.36, 0.8], 0.2, 12.0);
    let s = cut(&mut m, bx, bore);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses(
        "oblique bore",
        &mut m,
        s,
        vec![e],
        2.0,
        refused_by(RejectReason::CylinderGateUndecided),
    );

    // Along (0, 0.8, 0.6) from y = 4 on the top: it stands off the band at the top and passes over
    // it above, inside the far probe of radius 3.
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let boss = cylinder(
        &mut m,
        [5.0, 3.2, 9.4],
        [1.0, 0.0, 0.0],
        [0.0, 0.6, -0.8],
        0.5,
        5.5,
    );
    let s = fuse(&mut m, bx, boss);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses(
        "leaning boss",
        &mut m,
        s,
        vec![e],
        3.0,
        refused_by(RejectReason::CylinderGateUndecided),
    );
}

/// The placing boolean's refusal leaves the live set as it was, also after an earlier edge's tool has
/// gone in. One edge: a tunnel whose top corner line lies on the tool's arc (`1.2² + 1.6² = 2²`)
/// passes the bands and the tool probe, and the cut touches the tunnel along that line — a result
/// edge four faces use. Two edges: a ledge `2r` wide, its concave and its convex edge, whose
/// neighbourhoods only touch; the first tool goes in, and the second touches it along a line the
/// ledge's plane holds.
#[test]
fn the_placing_booleans_refusal_keeps_the_live_set() {
    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let tunnel = cuboid(&mut m, [0.0, 7.0, 7.0], [10.0, 9.2, 9.6]);
    let s = cut(&mut m, bx, tunnel);
    let e = edge(&m, s, [0.0, 10.0, 10.0], [10.0, 10.0, 10.0]);
    refuses("tunnel", &mut m, s, vec![e], 2.0, |e| {
        matches!(
            e,
            OpError::Boolean(BoolError::Rejected {
                reason: RejectReason::NonManifoldResultEdge,
                ..
            })
        )
    });

    for (c, flip) in [("ledge", false), ("ledge, reversed", true)] {
        let mut m = Model::new();
        let l = prism_z(&mut m, &ledge(4.0), 10.0);
        let concave = edge(&m, l, [0.0, 10.0, 0.0], [0.0, 10.0, 10.0]);
        let convex = edge(&m, l, [4.0, 10.0, 0.0], [4.0, 10.0, 10.0]);
        let edges = if flip {
            vec![convex, concave]
        } else {
            vec![concave, convex]
        };
        refuses(c, &mut m, l, edges, 2.0, |e| {
            matches!(
                e,
                OpError::Boolean(BoolError::Rejected {
                    reason: RejectReason::CylinderPairContact,
                    ..
                })
            )
        });
    }
}

/// A step profile: a wall up to `y = 20` over `x < 0`, a ledge at `y = 10` from `x = 0` to `x = w`,
/// and a floor at `y = 5` beyond.
fn ledge(w: f64) -> [[f64; 2]; 8] {
    [
        [-10.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [w, 5.0],
        [w, 10.0],
        [0.0, 10.0],
        [0.0, 20.0],
        [-10.0, 20.0],
    ]
}

/// Edges whose neighbourhoods are apart are each tested on the solid as given and rounded one after
/// another, so the order does not change the answer: two parallel edges, two skew ones, and a
/// ledge's concave and convex edge (what one fills the other cuts away).
#[test]
fn edges_apart_round_in_either_order() {
    type Body = fn(&mut Model) -> Handle<Solid>;
    type Ends = [[f64; 3]; 2];
    let pairs: [(&str, Body, Ends, Ends, f64, usize); 3] = [
        (
            "parallel",
            |m| cuboid(m, [0.0; 3], [10.0; 3]),
            [[0.0, 0.0, 10.0], [10.0, 0.0, 10.0]],
            [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]],
            1000.0 - 20.0 * quarter(2.0),
            8,
        ),
        (
            "skew",
            |m| cuboid(m, [0.0; 3], [10.0; 3]),
            [[0.0, 0.0, 10.0], [10.0, 0.0, 10.0]],
            [[0.0, 10.0, 0.0], [10.0, 10.0, 0.0]],
            1000.0 - 20.0 * quarter(2.0),
            8,
        ),
        (
            "ledge",
            |m| prism_z(m, &ledge(6.0), 10.0),
            [[0.0, 10.0, 0.0], [0.0, 10.0, 10.0]],
            [[6.0, 10.0, 0.0], [6.0, 10.0, 10.0]],
            2800.0,
            12,
        ),
    ];
    for (c, body, a, b, want, faces) in pairs {
        for flip in [false, true] {
            let mut m = Model::new();
            let s = body(&mut m);
            let (a, b) = (edge(&m, s, a[0], a[1]), edge(&m, s, b[0], b[1]));
            let edges = if flip { vec![b, a] } else { vec![a, b] };
            built(
                &format!("{c}, flip {flip}"),
                &mut m,
                s,
                edges,
                2.0,
                want,
                faces,
            );
        }
    }
}

/// A filleted body takes a second fillet on an edge apart from the first: parallel to it, and
/// square to it.
#[test]
fn a_filleted_body_takes_another_fillet() {
    for (c, second) in [
        ("parallel", [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]]),
        ("square", [[0.0, 10.0, 0.0], [0.0, 10.0, 10.0]]),
    ] {
        let mut m = Model::new();
        let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
        let first = edge(&m, bx, [0.0, 0.0, 10.0], [10.0, 0.0, 10.0]);
        let once = built(
            c,
            &mut m,
            bx,
            vec![first],
            2.0,
            1000.0 - 10.0 * quarter(2.0),
            7,
        );
        let e = edge(&m, once, second[0], second[1]);
        built(
            c,
            &mut m,
            once,
            vec![e],
            2.0,
            1000.0 - 20.0 * quarter(2.0),
            8,
        );
    }
}

/// **A body two of whose own cylinders meet takes a fillet as any other does**: a convex edge of a block
/// with two crossing bores and of one with two bores side by side, and the concave edge of an L whose arm
/// two bores cross in. A band over a bore's mouth is off its face; a band ending on the plane that
/// touches the bore the other ends on is a question the boolean does not answer, and its refusal is raised.
#[test]
fn a_body_two_cylinders_meet_in_takes_a_fillet() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    // Bores through a 10-cube, each by a point of its axis on the cube, its section's axes and radius.
    type Bore = ([f64; 3], [f64; 3], [f64; 3], f64);
    let bored = |m: &mut Model, body: Handle<Solid>, bores: [Bore; 2]| {
        bores.into_iter().fold(body, |s, (o, u, v, r)| {
            let t = cylinder(m, o, u, v, r, 10.0);
            cut(m, s, t)
        })
    };
    let crossing = [([5.0, 5.0, 0.0], x, y, 2.0), ([0.0, 5.0, 5.0], y, z, 1.0)];
    let beside = [([4.0, 5.0, 0.0], x, y, 1.5), ([6.0, 5.0, 0.0], x, y, 1.0)];
    let top = [[0.0, 10.0, 10.0], [10.0, 10.0, 10.0]];
    for (c, bores, faces) in [("crossing", crossing, 10), ("side by side", beside, 9)] {
        let mut m = Model::new();
        let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
        let s = bored(&mut m, bx, bores);
        let e = edge(&m, s, top[0], top[1]);
        let want = volume(&m, s) - 10.0 * quarter(2.0);
        built(c, &mut m, s, vec![e], 2.0, want, faces);
    }

    let mut m = Model::new();
    let l = prism_z(&mut m, &L, 10.0);
    let arm = [([6.0, 0.0, 5.0], z, x, 1.0), ([0.0, 1.0, 5.0], y, z, 0.5)];
    let s = bored(&mut m, l, arm);
    let e = edge(&m, s, [2.0, 2.0, 0.0], [2.0, 2.0, 10.0]);
    let want = volume(&m, s) + 10.0 * quarter(1.0);
    built("an L", &mut m, s, vec![e], 1.0, want, 12);

    let mut m = Model::new();
    let bx = cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let s = bored(&mut m, bx, crossing);
    let e = edge(&m, s, top[0], top[1]);
    refuses("over the mouth", &mut m, s, vec![e], 4.0, |e| {
        matches!(e, OpError::Fillet(FilletRefusal::StripNotOnFace { .. }))
    });
    refuses("up to the bore", &mut m, s, vec![e], 3.0, |e| {
        matches!(
            e,
            OpError::Boolean(BoolError::Rejected {
                reason: RejectReason::CylinderPairContact,
                ..
            })
        )
    });
}
