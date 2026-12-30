//! **A point is one point, whatever it is called.** Where several faces pass through one point, each
//! operand, face and pair of surfaces has a name of its own for it, and the answer of a boolean
//! follows from where the point is: not from which name came first, nor from how many faces hold it.
//!
//! Every fixture is asked for its six booleans (both operand orders), and the volumes are read
//! against sums worked out outside the kernel.

use crate::common::datum_frame;
use nacre_math::{Point2, Point3, Vector3};
use nacre_ops::fixtures::cuboid;
use nacre_ops::{
    BoolError, BoolKind, Operation, Profile2d, RejectReason, SketchPlane, apply, boolean,
};
use nacre_store::Handle;
use nacre_topo::{Model, Solid};

type Body = Handle<Solid>;

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The prism over `pts`, drawn at `o` on `u` and `v`, `h` along `u × v`.
fn prism(m: &mut Model, o: [f64; 3], [u, v]: [[f64; 3]; 2], pts: &[[f64; 2]], h: f64) -> Body {
    let plane = SketchPlane::from_axes(
        Point3::from_array(o),
        Vector3::from_array(u),
        Vector3::from_array(v),
    );
    let frame = datum_frame(m, plane);
    let pts = pts.iter().map(|&p| Point2::from_array(p)).collect();
    let op = Operation::Extrude {
        frame,
        profile: Profile2d::polygon(pts).expect("profile"),
        dist: h,
    };
    match apply(m, &op).expect("extrude") {
        nacre_ops::OpOutput::Extrude { solid, .. } => solid,
        _ => unreachable!("an extrusion"),
    }
}

/// The rod of radius `r` from `o`, `len` along `d`, its seam at `x`.
fn rod(m: &mut Model, o: [f64; 3], [d, x]: [[f64; 3]; 2], [r, len]: [f64; 2]) -> Body {
    let (d, x) = (Vector3::from_array(d), Vector3::from_array(x));
    nacre_ops::fixtures::cylinder_with_seam(m, Point3::from_array(o), d, x, r, len).solid
}

/// The one body of `a` and `b` under `kind`.
fn one(m: &mut Model, kind: BoolKind, a: Body, b: Body) -> Body {
    let out = boolean(m, kind, a, b).expect("the operand");
    assert_eq!(out.len(), 1, "the operand is one body");
    out[0]
}

fn volume(m: &Model, s: Body) -> f64 {
    nacre_props::mass_props(m, s).expect("mass").volume
}

/// `a ∪ b`, `a − b`, `b − a`, `a ∩ b`, and the first and the last asked the other way round.
const SIX: [(&str, BoolKind, bool); 6] = [
    ("a + b", BoolKind::Fuse, false),
    ("a - b", BoolKind::Cut, false),
    ("b - a", BoolKind::Cut, true),
    ("a & b", BoolKind::Common, false),
    ("b + a", BoolKind::Fuse, true),
    ("b & a", BoolKind::Common, true),
];

/// The bodies of a boolean by their volumes, smallest first, or why it was refused.
type Got = Result<Vec<f64>, RejectReason>;

/// The six booleans of the two bodies `build` makes, in the order of [`SIX`].
fn six(build: impl Fn(&mut Model) -> (Body, Body)) -> [Got; 6] {
    SIX.map(|(_, kind, swapped)| {
        let mut m = Model::new();
        let (a, b) = build(&mut m);
        let (a, b) = if swapped { (b, a) } else { (a, b) };
        match boolean(&mut m, kind, a, b) {
            Ok(out) => {
                assert_eq!(
                    nacre_validate::validate(&m),
                    vec![],
                    "a built body is valid"
                );
                let mut v: Vec<f64> = out.iter().map(|&s| volume(&m, s)).collect();
                v.sort_by(f64::total_cmp);
                Ok(v)
            }
            Err(BoolError::Rejected { reason, .. }) => Err(reason),
            Err(err) => panic!("no refusal by reason: {err:?}"),
        }
    })
}

/// The six against the volumes of the bodies of `a ∪ b`, `a − b`, `b − a` and `a ∩ b`.
#[track_caller]
fn expect(what: &str, got: &[Got; 6], [fuse, ab, ba, common]: [&[f64]; 4]) {
    for (i, want) in [fuse, ab, ba, common, fuse, common].into_iter().enumerate() {
        let near = |v: &Vec<f64>| {
            v.len() == want.len()
                && v.iter()
                    .zip(want)
                    .all(|(g, w)| (g - w).abs() < 1e-7 * w.max(1.0))
        };
        assert!(
            got[i].as_ref().is_ok_and(near),
            "{what}, {}: {:?}, not {want:?}",
            SIX[i].0,
            got[i]
        );
    }
}

/// `∫ f` over `[a, b]`, by Simpson's rule.
fn integral([a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let weight = |i| match i {
        _ if i == 0 || i == n => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(a + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// **A wedge touching a grooved block along an edge the groove ends on** is two bodies beside each
/// other. The block's face is cut at the groove's tip and the wedge's is not.
#[test]
fn a_wedge_on_an_edge_a_groove_ends_on_is_a_body_of_its_own() {
    let got = six(|m| {
        let tip = [[0.0, 0.0], [-1.0, 0.5], [-1.0, -0.5]];
        let wedge = prism(m, [0.0; 3], [X, Y], &tip, 2.0);
        let block = cuboid(m, [0.0, -1.0, 0.0], [2.0, 1.0, 1.0]);
        let v = [[0.0, 0.5], [2.0, 0.25], [2.0, 0.75]];
        let groove = prism(m, [-1.0, 0.0, 0.0], [Y, Z], &v, 1.75);
        (wedge, one(m, BoolKind::Cut, block, groove))
    });
    // The groove is a triangle 1 deep and 1/4 high at the block's side, 3/4 long.
    let block = 4.0 - 0.75 * 0.125;
    expect("groove", &got, [&[1.0, block], &[1.0], &[block], &[]]);
}

/// **A round block tangent to a plate's edge, lying on it beside a square one, leaves the plate as it
/// was** when both are cut from it.
#[test]
fn a_block_tangent_to_an_edge_it_lies_at_leaves_the_plate() {
    let got = six(|m| {
        let plate = cuboid(m, [-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]);
        let round = rod(m, [1.0, 0.0, 1.0], [Z, X], [1.0, 1.0]);
        let square = cuboid(m, [-2.0, 0.5, 1.0], [2.0, 1.0, 2.0]);
        (plate, one(m, BoolKind::Fuse, round, square))
    });
    // The two share the part of the disk above half its radius.
    let shared = 0.5_f64.acos() - 0.5 * 0.75_f64.sqrt();
    let tool = std::f64::consts::PI + 2.0 - shared;
    expect("lying", &got, [&[16.0 + tool], &[16.0], &[tool], &[]]);
}

/// **A slice of a shaft and its cross boss, put back into the box it was cut from, is the box.**
#[test]
fn a_slice_of_a_bossed_shaft_in_its_box_is_the_box() {
    let got = six(|m| {
        let shaft = rod(m, [0.0, 0.0, -20.0], [Z, X], [5.0, 40.0]);
        let cross = rod(m, [-9.0, 1.2, 5.0], [X, Y], [1.5, 18.0]);
        let both = one(m, BoolKind::Fuse, shaft, cross);
        let slab = cuboid(m, [-5.0, -7.0, -2.0], [5.0, 7.0, 4.0]);
        let slice = one(m, BoolKind::Common, both, slab);
        (slice, cuboid(m, [-5.0, -5.0, -2.0], [5.0, 5.0, 4.0]))
    });
    // The boss under z = 4, on one side of the shaft: over y, how far the shaft is from x = 5 by how
    // high the boss is there.
    let half = 1.25_f64.sqrt();
    let ear = integral([1.2 - half, 1.2 + half], |y| {
        (5.0 - (25.0 - y * y).sqrt()) * ((2.25 - (y - 1.2) * (y - 1.2)).sqrt() - 1.0)
    });
    let shaft = 150.0 * std::f64::consts::PI;
    let corner = (600.0 - shaft) / 4.0;
    let corners = [corner - ear, corner - ear, corner, corner];
    let slice = [shaft + 2.0 * ear];
    expect("slice", &got, [&[600.0], &[], &corners, &slice]);
}

/// **A slice of a rod whose slanted end shares an edge with a box** answers the same in either order.
/// Three walls pass through one point of the rod's side there, and the point goes by the name of two
/// of them.
#[test]
fn a_slanted_slice_sharing_an_edge_with_a_box_answers_in_either_order() {
    let got = six(|m| {
        let cross = rod(m, [-3.5, -9.0, 5.0], [Y, X], [2.0, 18.0]);
        let slant = [[-5.8, 0.6], [-2.2, 5.4], [-3.0, 6.0], [-6.6, 1.2]];
        let block = prism(m, [0.0, 0.0, 1.5], [X, Y], &slant, 2.5);
        let slice = one(m, BoolKind::Common, cross, block);
        (slice, cuboid(m, [-5.0, -2.0, 1.5], [-3.0, 6.0, 4.0]))
    });
    // Over x, how high the rod's bottom is below z = 4 by how long the block is there.
    let high = |x: f64| (4.0 - (x + 3.5) * (x + 3.5)).sqrt() - 1.0;
    let low = |x: f64| 0.6 + (x + 5.8) * 4.0 / 3.0;
    let long = 1.0 / 0.6;
    let left = integral([-3.5 - 3.0_f64.sqrt(), -5.0], |x| long * high(x));
    let right = integral([-3.0, -2.2], |x| {
        (6.0 - 0.75 * (x + 3.0) - low(x)) * high(x)
    });
    let shared = integral([-5.0, -3.0], |x| long * high(x));
    let whole = left + right + 40.0;
    expect(
        "slant",
        &got,
        [&[whole], &[left, right], &[40.0 - shared], &[shared]],
    );
}
