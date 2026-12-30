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

/// Whether a boolean keeps a place, by which of the parts hold it.
type Keep<'a> = &'a dyn Fn(&[bool]) -> bool;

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
fn expect(what: &str, got: &[Got; 6], want: [&[f64]; 4]) {
    expect_or_refusal(what, got, want.map(Ok));
}

/// [`expect`], where some of the four touch themselves and are refused.
#[track_caller]
fn expect_or_refusal(
    what: &str,
    got: &[Got; 6],
    [fuse, ab, ba, common]: [Result<&[f64], RejectReason>; 4],
) {
    let six = [fuse, ab, ba, common, fuse, common];
    for (i, want) in six.into_iter().enumerate() {
        let want = match want {
            Ok(want) => want,
            Err(why) => {
                assert_eq!(got[i], Err(why), "{what}, {}", SIX[i].0);
                continue;
            }
        };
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
    let n = 400;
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

/// A part whose slice across `y` is one rectangle of `x` and `z`.
#[derive(Clone, Copy)]
enum Part {
    /// About the vertical line at `(x, y)`: the radius, and `z`.
    Upright([f64; 2], f64, [f64; 2]),
    /// About the line along `x` at `(y, z)`: the radius, and `x`.
    Level([f64; 2], f64, [f64; 2]),
    /// The three ranges.
    Block([[f64; 2]; 3]),
}

impl Part {
    fn build(self, m: &mut Model) -> Body {
        match self {
            Part::Upright([x, y], r, [lo, hi]) => rod(m, [x, y, lo], [Z, X], [r, hi - lo]),
            Part::Level([y, z], r, [lo, hi]) => rod(m, [lo, y, z], [X, Y], [r, hi - lo]),
            Part::Block(at) => cuboid(m, at.map(|r| r[0]), at.map(|r| r[1])),
        }
    }

    /// Its ranges of `x` and `z` at `y`, if it reaches it.
    fn slice(self, y: f64) -> Option<[[f64; 2]; 2]> {
        let chord = |c: f64, r: f64| (r * r - (y - c) * (y - c)).max(0.0).sqrt();
        match self {
            Part::Upright([x, c], r, z) => {
                let h = chord(c, r);
                (h > 0.0).then_some([[x - h, x + h], z])
            }
            Part::Level([c, z], r, x) => {
                let h = chord(c, r);
                (h > 0.0).then_some([x, [z - h, z + h]])
            }
            Part::Block([x, [lo, hi], z]) => (lo < y && y < hi).then_some([x, z]),
        }
    }

    /// The `y` its slice changes its rule at, against flats at `xs` and `zs`.
    fn stops(self, xs: &[f64], zs: &[f64]) -> Vec<f64> {
        let round = |c: f64, r: f64, at: f64, flats: &[f64]| {
            let on = flats.iter().map(|f| r * r - (f - at) * (f - at));
            let half = on.filter(|&d| d >= 0.0).map(f64::sqrt).chain([r]);
            half.flat_map(|h| [c - h, c + h]).collect()
        };
        match self {
            Part::Upright([x, y], r, _) => round(y, r, x, xs),
            Part::Level([y, z], r, _) => round(y, r, z, zs),
            Part::Block([_, y, _]) => y.to_vec(),
        }
    }
}

/// The stretches of `y` over which the slices of `parts` follow one rule.
fn stretches(parts: &[Part]) -> Vec<[f64; 2]> {
    let flats = |k: usize| -> Vec<f64> {
        let of = |p: &Part| match (*p, k) {
            (Part::Upright(_, _, z), 2) => z.to_vec(),
            (Part::Level(_, _, x), 0) => x.to_vec(),
            (Part::Block(at), _) => at[k].to_vec(),
            _ => Vec::new(),
        };
        parts.iter().flat_map(of).collect()
    };
    let (xs, zs) = (flats(0), flats(2));
    let mut stops: Vec<f64> = parts.iter().flat_map(|p| p.stops(&xs, &zs)).collect();
    stops.sort_by(f64::total_cmp);
    let apart = stops.windows(2).filter(|w| w[1] - w[0] > 1e-6);
    apart.map(|w| [w[0], w[1]]).collect()
}

/// The rectangles, `x` by `z`, that the slice at `y` of the points `keep` keeps is cut into.
fn cells(parts: &[Part], keep: Keep, y: f64) -> Vec<[[f64; 2]; 2]> {
    let slices: Vec<_> = parts.iter().map(|p| p.slice(y)).collect();
    let cuts = |k: usize| -> Vec<[f64; 2]> {
        let mut v: Vec<f64> = slices.iter().flatten().flat_map(|s| s[k]).collect();
        v.sort_by(f64::total_cmp);
        let wide = v.windows(2).filter(|w| w[0] < w[1]);
        wide.map(|w| [w[0], w[1]]).collect()
    };
    let zs = cuts(1);
    let all = cuts(0)
        .into_iter()
        .flat_map(|x| zs.iter().map(move |&z| [x, z]));
    all.filter(|cell| {
        let within =
            |s: &[[f64; 2]; 2]| (0..2).all(|k| s[k][0] <= cell[k][0] && cell[k][1] <= s[k][1]);
        let has: Vec<bool> = slices
            .iter()
            .map(|s| s.is_some_and(|s| within(&s)))
            .collect();
        keep(&has)
    })
    .collect()
}

/// The volume of the points `keep` keeps by which of `parts` have them.
fn volume_of(parts: &[Part], keep: Keep) -> f64 {
    let area = |y: f64| -> f64 {
        let size = |[x, z]: &[[f64; 2]; 2]| (x[1] - x[0]) * (z[1] - z[0]);
        cells(parts, keep, y).iter().map(size).sum()
    };
    // `y = mid + half·sin t`, which leaves no root at the ends of a stretch.
    let quarter = std::f64::consts::FRAC_PI_2;
    let over = |[lo, hi]: [f64; 2]| {
        let (mid, half) = (f64::midpoint(lo, hi), (hi - lo) / 2.0);
        integral([-quarter, quarter], |t| {
            area(mid + half * t.sin()) * half * t.cos()
        })
    };
    stretches(parts).into_iter().map(over).sum()
}

/// How many bodies those points are: two rectangles of one slice are joined along a side they
/// share, two of slices beside each other where they overlap. Slices are taken just inside the
/// ends of every stretch, so what only touches at a stop is not joined.
fn bodies_of(parts: &[Part], keep: Keep) -> usize {
    let ends = |[lo, hi]: [f64; 2]| [lo + 1e-9, f64::midpoint(lo, hi), hi - 1e-9];
    let ys: Vec<f64> = stretches(parts).into_iter().flat_map(ends).collect();
    let slice = |(i, &y): (usize, &f64)| cells(parts, keep, y).into_iter().map(move |c| (i, c));
    let all: Vec<_> = ys.iter().enumerate().flat_map(slice).collect();
    let wide = |c: &[[f64; 2]; 2]| c.iter().all(|r| r[1] - r[0] > 1e-6);
    let all: Vec<_> = all.into_iter().filter(|(_, c)| wide(c)).collect();
    let joined = |i: usize, j: usize| {
        let ((s, a), (t, b)) = (all[i], all[j]);
        let over = [0, 1].map(|k| a[k][1].min(b[k][1]) - a[k][0].max(b[k][0]));
        match s.abs_diff(t) {
            0 => over[0] >= 0.0 && over[1] >= 0.0 && over[0].max(over[1]) > 1e-6,
            1 => over[0].min(over[1]) > 1e-6,
            _ => false,
        }
    };
    let (mut left, mut bodies): (Vec<usize>, _) = ((0..all.len()).collect(), 0);
    while let Some(first) = left.pop() {
        bodies += 1;
        let mut open = vec![first];
        while let Some(i) = open.pop() {
            let (more, rest) = left.into_iter().partition(|&j| joined(i, j));
            left = rest;
            open.extend::<Vec<usize>>(more);
        }
    }
    bodies
}

/// Whether a body of the points `keep` keeps touches itself at `p`: in a small cube about `p` the
/// points are one piece that parts the rest, or more pieces than there are bodies.
fn touches_itself(p: [f64; 3], parts: &[Part], keep: Keep) -> bool {
    let near = Part::Block(p.map(|c| [c - 0.01, c + 0.01]));
    let with: Vec<Part> = parts.iter().copied().chain([near]).collect();
    let n = parts.len();
    let pieces = bodies_of(&with, &|h| h[n] && keep(&h[..n]));
    let rest = bodies_of(&with, &|h| h[n] && !keep(&h[..n]));
    pieces == 1 && rest > 1 || pieces > 1 && bodies_of(parts, keep) < pieces
}

/// The six booleans of `first ∘ second` and `block` against the volumes of the slices. `touch` says
/// whether a result touches itself, by its name in [`SIX`] and what it keeps of the three parts.
#[track_caller]
fn compare(
    what: &str,
    [first, second, block]: [Part; 3],
    kind: BoolKind,
    touch: impl Fn(&str, Keep) -> bool,
) {
    use RejectReason::{NonManifoldResultEdge, NonManifoldVertex, SelfTouchingResult};
    let parts = [first, second, block];
    let got = six(|m| {
        let (a, b) = (first.build(m), second.build(m));
        (one(m, kind, a, b), block.build(m))
    });
    let a = |h: &[bool]| match kind {
        BoolKind::Fuse => h[0] || h[1],
        BoolKind::Cut => h[0] && !h[1],
        BoolKind::Common => h[0] && h[1],
    };
    let fuse = |h: &[bool]| a(h) || h[2];
    let cut = |h: &[bool]| a(h) && !h[2];
    let back = |h: &[bool]| h[2] && !a(h);
    let common = |h: &[bool]| a(h) && h[2];
    let keeps: [Keep; 6] = [&fuse, &cut, &back, &common, &fuse, &common];
    for (i, keep) in keeps.into_iter().enumerate() {
        let (name, got) = (SIX[i].0, &got[i]);
        let (want, touch) = (volume_of(&parts, keep), touch(name, keep));
        let right = match got {
            Ok(v) => !touch && (v.iter().sum::<f64>() - want).abs() < 1e-6 * want.max(1.0),
            Err(NonManifoldResultEdge | NonManifoldVertex | SelfTouchingResult) => touch,
            Err(_) => false,
        };
        assert!(
            right,
            "{what}, {name}: {got:?}, not {want}, touching itself: {touch}"
        );
    }
}

/// **A box with a corner or an edge at a point of two cylinders' curve** — a shaft of radius 5 and a
/// hole, a boss or a pin of radius 2.5 across it, and the point `(3, 4, 3/2)` of the curve they share.
/// Each box has the point as a corner, or in the middle of an edge: two or three of its planes hold it.
/// The six booleans answer with the right volume, or say that the result touches itself where it does.
#[test]
fn a_box_with_a_corner_on_the_curve_of_two_cylinders_answers() {
    let p = [3.0, 4.0, 1.5];
    let shaft = Part::Upright([0.0; 2], 5.0, [-20.0, 20.0]);
    let cross = |from: f64| Part::Level([2.0, 0.0], 2.5, [from, 9.0]);
    // Where a box's edges and floor meet the crossing cylinder: at the shaft's side too, and before
    // and past it.
    let of_yz = |y: f64, z: f64| [1.0, 3.0, 4.0].map(|x| [x, y, z]);
    let met = [
        (0.0, 1.5),
        (0.0, -1.5),
        (4.0, 1.5),
        (4.0, -1.5),
        (2.0, -2.5),
    ]
    .map(|(y, z)| of_yz(y, z));
    let span = |c: f64, way: usize| [[c, c + 4.0], [c - 4.0, c], [c - 3.0, c + 3.0]][way];
    for (body, second, kind) in [
        ("hole", cross(-9.0), BoolKind::Cut),
        ("boss", cross(0.0), BoolKind::Fuse),
        ("pin", cross(-9.0), BoolKind::Common),
    ] {
        for way in 0..27_usize {
            let ways = [way / 9, way / 3 % 3, way % 3];
            if ways.iter().filter(|&&w| w == 2).count() > 1 {
                continue;
            }
            let block = Part::Block([0, 1, 2].map(|k| span(p[k], ways[k])));
            let parts = [shaft, second, block];
            compare(&format!("{body} {ways:?}"), parts, kind, |_, keep| {
                met.iter()
                    .flatten()
                    .any(|&at| touches_itself(at, &parts, keep))
            });
        }
    }
}

/// **A block with an edge on the line its wall touches a shaft along** — the wall on the other side of
/// the edge holds the axis of what crosses the shaft, a hole or a boss, so the line passes two points
/// of the curve of the two cylinders on both walls. Far from it, across it, inside it and over its rim.
///
/// Outside the shaft the block touches it along that line. That is the body touching itself where the
/// boss joins the two and the line goes on past it; two bodies side by side are two bodies.
#[test]
fn a_block_with_an_edge_on_the_line_it_touches_a_drilled_shaft_along_answers() {
    let shaft = Part::Upright([0.0; 2], 5.0, [-20.0, 20.0]);
    let second = Part::Level([0.0; 2], 2.0, [-9.0, 9.0]);
    for (body, kind) in [("hole", BoolKind::Cut), ("boss", BoolKind::Fuse)] {
        for (place, z) in [
            ("far", [10.0, 15.0]),
            ("across", [-4.0, 4.0]),
            ("inside", [-1.0, 1.0]),
            ("over a rim", [1.0, 6.0]),
        ] {
            for (side, x) in [
                ("out", [5.0, 8.0]),
                ("in", [2.0, 5.0]),
                ("through", [0.0, 7.0]),
            ] {
                let parts = [shaft, second, Part::Block([x, [0.0, 7.0], z])];
                let joined = body == "boss" && side == "out" && z[1] > 2.0 && z[0] < 2.0;
                compare(&format!("{body} {place} {side}"), parts, kind, |name, _| {
                    joined && ["a + b", "b + a"].contains(&name)
                });
            }
        }
    }
}

/// Over the height `y` of a rod lying along `x` at `(c, 0)` of radius `r`, from `y = from` to its top:
/// the integral of `f(y, h)`, where the rod is `2h` high.
fn across_rod(c: f64, r: f64, from: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let to = std::f64::consts::FRAC_PI_2;
    let from = ((from - c) / r).asin();
    integral([from, to], |t| {
        let h = r * t.cos();
        f(c + r * t.sin(), h) * h
    })
}

/// How far a shaft of radius 5 reaches along `x` at `y`.
fn reach(y: f64) -> f64 {
    (25.0 - y * y).max(0.0).sqrt()
}

/// **A wedge with an edge through a point of the curve of two cylinders answers** — the point is
/// `(3, 4, 3/2)`, where a shaft meets the hole or the boss across it. The wedge's own two walls pass
/// it, or one of them and a flat the shaft was cut by.
#[test]
fn a_wedge_with_an_edge_through_a_point_of_the_curve_answers() {
    use std::f64::consts::PI;
    let shaft = |m: &mut Model| rod(m, [0.0, 0.0, -20.0], [Z, X], [5.0, 40.0]);
    // Beside a hole, under a cap through the point: they touch at the wedge's edge.
    let got = six(|m| {
        let (a, hole) = (shaft(m), rod(m, [-9.0, 2.0, 0.0], [X, Y], [2.5, 18.0]));
        let drilled = one(m, BoolKind::Cut, a, hole);
        let top = cuboid(m, [-9.0, -9.0, 1.5], [9.0, 9.0, 30.0]);
        let capped = one(m, BoolKind::Cut, drilled, top);
        let wedge = [[3.0, 4.0], [7.0, 5.0], [7.0, 9.0]];
        (capped, prism(m, [0.0, 0.0, -30.0], [X, Y], &wedge, 60.0))
    });
    // The hole reaches `h` over its axis, and past 3/2 where `y` is between 0 and 4.
    let hole = across_rod(2.0, 2.5, -0.5, |y, h| 4.0 * reach(y) * h);
    let past = |from| across_rod(2.0, 2.5, from, |y, h| 2.0 * reach(y) * (h - 1.5));
    let capped = 25.0 * PI * 21.5 - (hole - past(0.0) + past(4.0));
    expect("cap", &got, [&[480.0, capped], &[capped], &[480.0], &[]]);

    // A wedge along the boss, over its top and into the shaft.
    let bossed = |m: &mut Model| {
        let (a, boss) = (shaft(m), rod(m, [0.0, 2.0, 0.0], [X, Y], [2.5, 9.0]));
        one(m, BoolKind::Fuse, a, boss)
    };
    let along = |m: &mut Model| {
        let wedge = [[4.0, 1.5], [8.0, 2.5], [8.0, 6.5]];
        prism(m, [-6.0, 0.0, 0.0], [Y, Z], &wedge, 9.0)
    };
    let got = six(|m| (bossed(m), along(m)));
    let body = 1000.0 * PI + across_rod(2.0, 2.5, -0.5, |y, h| 2.0 * h * (9.0 - reach(y)));
    // Above `y = 4` it is `y − 4` high, and the shaft is under `x = 3`.
    let shared = 18.0 - 8.0 * (12.5 * 0.8_f64.acos() - 6.0);
    expect(
        "along",
        &got,
        [
            &[body + 72.0 - shared],
            &[body - shared],
            &[72.0 - shared],
            &[shared],
        ],
    );
    // What it cut off, put back.
    let mut m = Model::new();
    let [rest, piece] = [BoolKind::Cut, BoolKind::Common].map(|kind| {
        let (a, b) = (bossed(&mut m), along(&mut m));
        one(&mut m, kind, a, b)
    });
    let back = one(&mut m, BoolKind::Fuse, rest, piece);
    assert!((volume(&m, back) - body).abs() < 1e-6 * body, "put back");

    // An upright wedge on a shaft and boss cut off at `x = 3`: a sliver of the boss is left alone.
    let got = six(|m| {
        let (a, end) = (bossed(m), cuboid(m, [3.0, -9.0, -30.0], [12.0, 9.0, 30.0]));
        let cut = one(m, BoolKind::Cut, a, end);
        let wedge = [[3.0, 4.0], [0.0, 8.0], [-2.0, 3.0]];
        (cut, prism(m, [0.0, 0.0, -30.0], [X, Y], &wedge, 60.0))
    });
    let cut = 40.0 * (25.0 * PI - (25.0 * 0.6_f64.acos() - 12.0))
        + across_rod(2.0, 2.5, 4.0, |y, h| 2.0 * h * (3.0 - reach(y)));
    let sliver = across_rod(2.0, 2.5, 4.0, |y, h| 2.0 * h * 0.75 * (y - 4.0));
    // The wedge's far side leaves the shaft at `q`.
    let t = (1876.0_f64.sqrt() - 22.0) / 58.0;
    let q = [2.0 * t - 2.0, 5.0 * t + 3.0];
    let turn = (4.0 * -q[0] + 3.0 * q[1]).atan2(3.0 * q[0] + 4.0 * q[1]);
    let flat = 0.5 * (5.0 * (q[1] - 4.0) - (q[0] - 3.0)).abs();
    let shared = 40.0 * (flat + 12.5 * (turn - turn.sin()))
        + across_rod(2.0, 2.5, 4.0, |y, h| {
            2.0 * h * (3.0 - 0.75 * (y - 4.0) - reach(y))
        });
    expect(
        "upright",
        &got,
        [
            &[cut + 690.0 - shared],
            &[sliver, cut - shared - sliver],
            &[690.0 - shared],
            &[shared],
        ],
    );
}

/// **A block's edge along the line of its two walls is cut where a curve's point is on it**, with no
/// face of the block near the hole's: the hole's side touches the block's wall `y = 0` along `x`, and
/// what is left of the shaft on that side is two wedges meeting in that line.
#[test]
fn a_wall_the_hole_touches_through_the_curve_answers() {
    use std::f64::consts::PI;
    let got = six(|m| {
        let shaft = rod(m, [0.0, 0.0, -20.0], [Z, X], [5.0, 40.0]);
        let hole = rod(m, [-9.0, 2.0, 0.0], [X, Y], [2.0, 18.0]);
        let drilled = one(m, BoolKind::Cut, shaft, hole);
        (drilled, cuboid(m, [2.0, -7.0, -10.0], [5.0, 0.0, 10.0]))
    });
    let drilled = 1000.0 * PI - across_rod(2.0, 2.0, 0.0, |y, h| 4.0 * reach(y) * h);
    let shared = 10.0 * (25.0 * 0.4_f64.acos() - 2.0 * 21.0_f64.sqrt());
    expect_or_refusal(
        "touched wall",
        &got,
        [
            Ok(&[drilled + 420.0 - shared]),
            Err(RejectReason::NonManifoldResultEdge),
            Ok(&[420.0 - shared]),
            Ok(&[shared]),
        ],
    );
}

/// **Two rims that touch at one point of two flat faces**: a post inside a hollow block, its top at
/// `z = 0`, and a rod from the wall whose end at `x = 0` touches that top's rim at the origin. Joined,
/// the body touches itself there; the other three do not see the point.
#[test]
fn a_rod_through_a_wall_touching_a_posts_rim_answers() {
    use std::f64::consts::PI;
    let got = six(|m| {
        let block = cuboid(m, [-12.0; 3], [12.0; 3]);
        let hollow = cuboid(m, [-8.0; 3], [8.0; 3]);
        let walls = one(m, BoolKind::Cut, block, hollow);
        let post = rod(m, [-1.0, 0.0, -9.5], [Z, X], [1.0, 9.5]);
        let inner = one(m, BoolKind::Fuse, walls, post);
        (inner, rod(m, [0.0, 0.6, 0.8], [X, Y], [1.0, 9.5]))
    });
    let walls = 13824.0 - 4096.0 + 8.0 * PI;
    expect_or_refusal(
        "rims",
        &got,
        [
            Err(RejectReason::SelfTouchingResult),
            Ok(&[walls - 1.5 * PI]),
            Ok(&[8.0 * PI]),
            Ok(&[1.5 * PI]),
        ],
    );
}

/// **A slanted block cut from a body four booleans made answers**: a shaft with two square collars and
/// a cross rod, whose curve the collars' faces and the shaft share points with. What the two bodies
/// have in common is one volume in five of the six, and the block less the body touches itself.
#[test]
fn a_slanted_block_on_a_body_of_four_parts_answers() {
    let parts = |m: &mut Model| {
        let shaft = rod(m, [0.0, 0.0, -20.0], [Z, X], [5.0, 40.0]);
        let wide = cuboid(m, [-5.0, -7.0, 0.7], [5.0, 7.0, 6.0]);
        let square = cuboid(m, [-5.0, -5.0, 4.0], [5.0, 5.0, 22.0]);
        let cross = rod(m, [-9.0, 1.0, 5.0], [X, Y], [2.0, 18.0]);
        let two = one(m, BoolKind::Fuse, shaft, wide);
        let three = one(m, BoolKind::Fuse, two, square);
        one(m, BoolKind::Fuse, three, cross)
    };
    let mut m = Model::new();
    let whole = parts(&mut m);
    let whole = volume(&m, whole);
    let got = six(|m| {
        let block = [[3.0, -7.0], [5.0, -7.0], [5.0, 7.0], [3.0, 7.0]];
        let axes = [[0.6, 0.8, 0.0], [-0.8, 0.6, 0.0]];
        let a = parts(m);
        (a, prism(m, [0.0, 0.0, -22.0], axes, &block, 28.0))
    });
    let sum = |i: usize| -> f64 {
        let got = got[i].as_ref();
        got.unwrap_or_else(|e| panic!("{}: {e:?}", SIX[i].0))
            .iter()
            .sum()
    };
    let shared = sum(3);
    // Below the shaft the block's two lobes beside it are one, and higher they meet in a line.
    assert_eq!(got[2], Err(RejectReason::SelfTouchingResult));
    for (i, want) in [
        (0, whole + 784.0 - shared),
        (1, whole - shared),
        (4, whole + 784.0 - shared),
        (5, shared),
    ] {
        assert!((sum(i) - want).abs() < 1e-9 * want, "{}", SIX[i].0);
    }
}

/// **Two hollows of one block that touch at one point of the curve** — one has a corner there, and the
/// other, a rod's, its cap's rim running through. Cut out together they leave a block that touches
/// itself there; the rod is all of the block, so the other three are the block's and the rod's own.
#[test]
fn two_hollows_touching_at_a_point_one_runs_through_are_refused() {
    use std::f64::consts::PI;
    let got = six(|m| {
        let hollow = cuboid(m, [3.0, 1.0, 0.0], [10.0, 11.0, 7.0]);
        let upright = rod(m, [0.0, 0.0, -9.0], [Z, X], [5.0, 18.0]);
        let level = rod(m, [-9.0, 1.0, 0.0], [X, Y], [3.0, 20.0]);
        let hollow = one(m, BoolKind::Cut, hollow, upright);
        let hollow = one(m, BoolKind::Cut, hollow, level);
        let block = cuboid(m, [-14.0; 3], [14.0; 3]);
        let block = one(m, BoolKind::Cut, block, hollow);
        (block, rod(m, [0.0, 0.0, -7.0], [Z, X], [5.0, 7.0]))
    });
    // Over `y`, how long the hollow is beside the upright rod by how high it is over the level one.
    let long = |y: f64| 10.0 - reach(y);
    let hollow =
        343.0 + 7.0 * integral([1.0, 4.0], long) - across_rod(1.0, 3.0, 1.0, |y, h| long(y) * h);
    let plug = 175.0 * PI;
    expect_or_refusal(
        "hollows",
        &got,
        [
            Ok(&[21952.0 - hollow]),
            Err(RejectReason::NonManifoldVertex),
            Ok(&[]),
            Ok(&[plug]),
        ],
    );
}
