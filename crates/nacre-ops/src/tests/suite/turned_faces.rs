//! **Round sketches on the faces of a turned block** — and of one turned and then mirrored, whose
//! sketch frames are left-handed in the world.

use super::*;
use nacre_exact::{Angle, Isometry, NumDef, Rat, Rotation};
use nacre_geom::mixed::Edge2d;
use std::f64::consts::PI;

/// The block `3.5 × 2.75 × 3.25` turned 30° about a vertical, then mirrored across `x = 1/2`, then
/// turned 30° about a line along `x`: as far as `moves` goes.
fn block(m: &mut Model, moves: usize) -> Handle<Solid> {
    let turned = |m: &mut Model, s, axis, pivot: [i128; 3]| {
        let pivot = pivot.map(Rat::from_int);
        let angle = Angle::from_deg(Rat::from_int(30)).expect("an angle");
        let turn = Isometry::rotation(Rotation { axis, pivot, angle });
        transform(m, s, &turn).expect("the block turns")
    };
    let mut s = crate::fixtures::cuboid(m, [-1.5, -1.0, -2.0], [2.0, 1.75, 1.25]);
    s = turned(m, s, Axis::Z, [1, 0, 0]);
    if moves > 1 {
        let half = Rat::new(1, 2).expect("a half");
        s = crate::transform::mirror(m, s, Axis::X, half).expect("the block mirrors");
    }
    if moves > 2 {
        s = turned(m, s, Axis::X, [0, 1, 0]);
    }
    s
}

/// The frame of the `k`th face, and its middle there, to the quarter.
fn face_frame(m: &Model, s: Handle<Solid>, k: usize) -> (SketchFrame, [f64; 2]) {
    let face = m.shell(m.solid(s).outer).faces[k];
    let frame = crate::ops::face_sketch_frame(m, face).expect("a face frame");
    let plane = crate::ops::frame_plane(m, &frame).expect("its plane");
    let middle = nacre_props::face_props(m, face).expect("props").centroid - plane.origin();
    let to_quarter = |x: f64| (x * 4.0).round() / 4.0;
    let middle = [plane.x_axis(), plane.y_axis()].map(|e| to_quarter(middle.dot(e)));
    (frame, middle)
}

fn raised(m: &mut Model, frame: SketchFrame, profile: Profile2d, dist: f64) -> Handle<Solid> {
    let extrude = Operation::Extrude {
        frame,
        profile,
        dist,
    };
    match apply(m, &extrude) {
        Ok(OpOutput::Extrude { solid, .. }) => solid,
        other => panic!("the extrude: {other:?}"),
    }
}

/// Pieces of the unit disk about `c`, with their areas: the part over a quarter's chord, the rest of
/// the disk, half of it, and the lens it shares with a second unit disk through the same two points.
fn pieces(c: [f64; 2]) -> [(Ring2d, f64); 4] {
    let q = |x: f64| Rat::from_decimal(x).expect("a decimal");
    let at = |x: f64, y: f64| [(c[0], x), (c[1], y)].map(|(o, x)| q(o).checked_add(q(x)).unwrap());
    let arc = |x, y| Edge2d::Arc {
        center: at(x, y).map(NumDef::from),
        r2: q(1.0).into(),
        ccw: true,
    };
    let (p, q) = (at(0.8, 0.6), at(-0.6, 0.8));
    let ring = |from, to, back| Ring2d::new(vec![from, to], vec![arc(0.0, 0.0), back]);
    let ring = |from, to, back| ring(from, to, back).expect("a ring");
    [
        (ring(p, q, Edge2d::Line), PI / 4.0 - 0.5),
        (ring(q, p, Edge2d::Line), 3.0 * PI / 4.0 + 0.5),
        (ring(at(0.6, -0.8), q, Edge2d::Line), PI / 2.0),
        (ring(p, q, arc(0.2, 1.4)), PI / 2.0 - 1.0),
    ]
}

/// **Two disks raised from one face share the lens they draw on it**, whichever way the face was
/// carried.
#[test]
fn two_disks_raised_from_a_turned_face_share_their_lens() {
    let lens = 2.0 * 0.25_f64.acos() - 0.25 * (4.0_f64 - 0.25).sqrt();
    for moves in 1..=3 {
        for k in 0..6 {
            let mut m = Model::new();
            let s = block(&mut m, moves);
            let (frame, [x, y]) = face_frame(&m, s, k);
            let a = raised(&mut m, frame, circle_profile([x, y], 1.0), 2.0);
            let b = raised(&mut m, frame, circle_profile([x + 0.5, y], 1.0), 1.5);
            let at = format!("{moves} moves, face {k}");
            let got = three_kinds(&mut m, a, b, &at);
            assert_eq!(got.map(|(n, _)| n), [1; 3], "{at}");
            assert!((got[2].1 - 1.5 * lens).abs() < 1e-9, "{at}: {got:?}");
        }
    }
}

/// **A disk, and a piece of one between two corners, raised from a face stands on its block**: the
/// prism has the piece's volume, and the two together the sum.
#[test]
fn a_piece_of_a_disk_raised_from_a_turned_face_stands_on_its_block() {
    for moves in 1..=3 {
        for k in 0..6 {
            for shape in 0..5 {
                let at = format!("{moves} moves, face {k}, shape {shape}");
                let mut m = Model::new();
                let s = block(&mut m, moves);
                let (frame, c) = face_frame(&m, s, k);
                let (profile, area) = match pieces(c).into_iter().nth(shape) {
                    Some((ring, area)) => {
                        (from_paths(vec![ring]).expect("a profile").remove(0), area)
                    }
                    None => (circle_profile(c, 1.0), PI),
                };
                let prism = raised(&mut m, frame, profile, 1.5);
                let alone = built_volume(&m, &[prism], 1, &at);
                assert!((alone - 1.5 * area).abs() < 1e-9, "{at}: {alone}");
                let out = boolean(&mut m, BoolKind::Fuse, s, prism)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                let both = built_volume(&m, &out, 1, &at);
                assert!(
                    (both - alone - 3.5 * 2.75 * 3.25).abs() < 1e-9,
                    "{at}: {both}"
                );
            }
        }
    }
}

/// **A cavity's walls are a solid's faces.** The rod left out of the block's middle is turned, and its
/// wall and caps are the only surfaces of either operand with no rational world statement; an upright
/// rod reaches into it from above.
#[test]
fn a_rod_reaches_into_a_turned_cavity() {
    let mut m = Model::new();
    let block = crate::fixtures::cuboid(&mut m, [-7.5; 3], [7.5; 3]);
    let (up, x) = (
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
    );
    let mut rod = |at, r, h| {
        crate::fixtures::cylinder_with_seam(&mut m, Point3::from_array(at), up, x, r, h).solid
    };
    let hole = rod([0.0, 0.0, -1.0], 2.0, 2.0);
    let upright = rod([0.0; 3], 0.5, 9.0);
    let angle = Angle::from_deg(Rat::from_int(30)).expect("an angle");
    let pivot = [0; 3].map(Rat::from_int);
    let axis = Axis::X;
    let turn = Isometry::rotation(Rotation { axis, pivot, angle });
    let hole = transform(&mut m, hole, &turn).expect("the rod turns");
    let hollow = boolean(&mut m, BoolKind::Cut, block, hole).expect("the hollow block");
    assert_eq!(m.solid(hollow[0]).cavities.len(), 1);
    let got = three_kinds(&mut m, hollow[0], upright, "into the cavity");
    // The turned cap `z·cos 30° − y·sin 30° = 1` cuts the rod; its mean height over the rod's base
    // is the axis's, `1/cos 30°`.
    let rod_in_cavity = PI * 0.25 / 30.0_f64.to_radians().cos();
    let hollow = 15.0_f64.powi(3) - 8.0 * PI;
    let common = PI * 0.25 * 7.5 - rod_in_cavity;
    let want = [hollow + PI * 0.25 * 9.0 - common, hollow - common, common];
    for (k, (n, v)) in got.into_iter().enumerate() {
        assert!(
            n == 1 && (v - want[k]).abs() < 1e-9,
            "{k}: {n} {v} {want:?}"
        );
    }
}
