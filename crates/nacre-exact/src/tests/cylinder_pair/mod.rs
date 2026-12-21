//! Gates for what two cylinders share, one file a question, and what they share: the model's
//! corpus, and readings of a point, a ruling and an order from coordinates alone.

mod chart;
mod curve;
mod plane;

use super::*;
use crate::cylinder_radial_side_stated;
use core::cmp::Ordering;

fn ri(v: i128) -> Rat {
    Rat::from_int(v)
}

fn int(v: i128) -> NumDef {
    NumDef::from(ri(v))
}

fn root(v: &NumDef) -> NumDef {
    v.sqrt().expect("not negative")
}

fn v3(v: [i128; 3]) -> [Rat; 3] {
    v.map(ri)
}

fn cyl(origin: [i128; 3], dir: [i128; 3], ref_dir: [i128; 3], r2: i128) -> CylinderRat {
    CylinderRat::new(v3(origin), v3(dir), v3(ref_dir), BigRat::from_rat(ri(r2)))
        .expect("a cylinder")
}

fn plane(v: [i128; 4]) -> [Rat; 4] {
    v.map(ri)
}

fn sub3(a: &[NumDef; 3], b: &[Rat; 3]) -> [NumDef; 3] {
    core::array::from_fn(|k| a[k].sub(&NumDef::from(b[k])))
}

fn dot_n(a: &[NumDef; 3], b: &[NumDef; 3]) -> NumDef {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn cross_n(a: &[NumDef; 3], b: &[NumDef; 3]) -> [NumDef; 3] {
    [
        a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
        a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
    ]
}

fn same_point(a: &[NumDef; 3], b: &[NumDef; 3]) -> bool {
    (0..3).all(|k| a[k].cmp_value(&b[k]) == Ordering::Equal)
}

/// Where about `c`'s axis a point of it is, read from the point's coordinates: `0` the seam,
/// `1` the half past it, `2` the ruling opposite, `3` the other half.
fn sector(p: &[NumDef; 3], c: &CylinderRat) -> u8 {
    let m = c.dir().map(NumDef::from);
    let e1 = crate::off_axis_scaled_rat(&c.ref_dir(), &c.dir())
        .expect("small numbers")
        .map(NumDef::from);
    let e2 = cross_n(&m, &e1);
    let w = sub3(p, &c.origin());
    match (dot_n(&w, &e2).sign(), dot_n(&w, &e1).sign()) {
        (Orient::Positive, _) => 1,
        (Orient::Negative, _) => 3,
        (Orient::Zero, Orient::Positive) => 0,
        (Orient::Zero, _) => 2,
    }
}

/// The order of `p` and `q` about `c`'s axis from the seam, read from the coordinates alone.
fn about(p: &[NumDef; 3], q: &[NumDef; 3], c: &CylinderRat) -> Ordering {
    let (sp, sq) = (sector(p, c), sector(q, c));
    if sp != sq {
        return sp.cmp(&sq);
    }
    let m = c.dir().map(NumDef::from);
    let (wp, wq) = (sub3(p, &c.origin()), sub3(q, &c.origin()));
    // Within one open half the turn from `p` to `q` about the axis is the angle's order.
    int(0).cmp_value(&dot_n(&cross_n(&wp, &wq), &m))
}

/// Does `q` come strictly after `p` in `c`'s chart order — the angle about the axis from the
/// seam, then the height along the stated axis direction?
fn follows(p: &[NumDef; 3], q: &[NumDef; 3], c: &CylinderRat) -> bool {
    let m = c.dir().map(NumDef::from);
    let height = |p: &[NumDef; 3]| dot_n(&sub3(p, &c.origin()), &m);
    let order = about(p, q, c).then_with(|| height(p).cmp_value(&height(q)));
    order == Ordering::Less
}

/// Is `p` on the ruling of `c` it is given with — and is that a ruling of `c`? With `w` from the
/// origin, `w·eᵢ` are `E₁a` and `E₂b`.
fn is_on_ruling(p: &[NumDef; 3], ruling: &Ruling, c: &CylinderRat) -> bool {
    let m = c.dir().map(NumDef::from);
    let e1 = crate::off_axis_scaled_rat(&c.ref_dir(), &c.dir())
        .expect("small numbers")
        .map(NumDef::from);
    let e2 = cross_n(&m, &e1);
    let w = sub3(p, &c.origin());
    let (ee1, ee2) = (dot_n(&e1, &e1), dot_n(&e2, &e2));
    let (x, y) = (ee1.mul(ruling.a()), ee2.mul(ruling.b()));
    let circle = x.mul(ruling.a()).add(&y.mul(ruling.b()));
    let same = |a: &NumDef, b: &NumDef| a.cmp_value(b) == Ordering::Equal;
    same(&dot_n(&w, &e1), &x)
        && same(&dot_n(&w, &e2), &y)
        && same(&circle, &NumDef::rat(c.r2().clone()))
}

/// The meet, with every point checked to lie on the three carriers exactly and to follow the
/// one before it in the first cylinder's chart order.
fn meet(pl: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat) -> Option<Vec<[NumDef; 3]>> {
    let PairMeet::Points(points) = plane_cylinder_pair(pl, c0, c1) else {
        return None;
    };
    for p in &points {
        for c in [c0, c1] {
            let side = cylinder_radial_side_stated(p, &c.origin(), &c.dir(), c.r2());
            assert_eq!(side, Orient::Zero, "a point off a cylinder");
        }
        let on = dot_n(&[pl[0], pl[1], pl[2]].map(NumDef::from), p).add(&NumDef::from(pl[3]));
        assert_eq!(on.sign(), Orient::Zero, "a point off the plane");
    }
    for pair in points.windows(2) {
        assert!(follows(&pair[0], &pair[1], c0), "two points out of order");
    }
    Some(points)
}

fn points(pl: [i128; 4], c0: &CylinderRat, c1: &CylinderRat) -> Vec<[NumDef; 3]> {
    meet(&plane(pl), c0, c1).expect("points, not a curve")
}

fn is_curve(pl: [i128; 4], c0: &CylinderRat, c1: &CylinderRat) -> bool {
    matches!(plane_cylinder_pair(&plane(pl), c0, c1), PairMeet::Curve)
}

/// One line of the model's corpus: the plane, the two cylinders, and the points the model
/// ranks — `None` for a curve.
struct Case {
    kind: String,
    plane: [Rat; 4],
    c0: CylinderRat,
    c1: CylinderRat,
    want: Option<Vec<[f64; 3]>>,
}

fn corpus() -> Vec<Case> {
    let rat = |s: &str| {
        let (n, d) = s.split_once('/').expect("a fraction");
        Rat::new(n.parse().expect("an integer"), d.parse().expect("one")).expect("a rational")
    };
    let rats = |s: &str| -> Vec<Rat> { s.split(' ').map(rat).collect() };
    let three = |v: &[Rat]| [v[0], v[1], v[2]];
    include_str!("pair_corpus.txt")
        .lines()
        .map(|line| {
            let part: Vec<&str> = line.split(" | ").collect();
            let (p, a, b) = (rats(part[1]), rats(part[2]), rats(part[3]));
            // The model states no seam for the second cylinder, and none is read.
            let seam = [[1, 0, 0], [0, 1, 0]]
                .map(v3)
                .into_iter()
                .find(|f| !crate::parallel_rat(f, &three(&b[3..6])))
                .expect("one of two directions is off the axis");
            let want = (part[4].trim() != "curve").then(|| {
                part[4]
                    .split(' ')
                    .filter(|s| !s.is_empty())
                    .map(|pt| {
                        let c: Vec<f64> =
                            pt.split(',').map(|x| x.parse().expect("an f64")).collect();
                        [c[0], c[1], c[2]]
                    })
                    .collect()
            });
            Case {
                kind: part[0].to_string(),
                plane: [p[0], p[1], p[2], p[3]],
                c0: CylinderRat::new(
                    three(&a[0..3]),
                    three(&a[3..6]),
                    three(&a[6..9]),
                    BigRat::from_rat(a[9]),
                )
                .expect("a cylinder"),
                c1: CylinderRat::new(
                    three(&b[0..3]),
                    three(&b[3..6]),
                    seam,
                    BigRat::from_rat(b[6]),
                )
                .expect("a cylinder"),
                want,
            }
        })
        .collect()
}
