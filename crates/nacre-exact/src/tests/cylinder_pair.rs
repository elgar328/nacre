//! Gates for the points a plane and two cylinders share: they lie on the three carriers, they
//! come in the first cylinder's chart order, and the model's corpus, the closed forms and the
//! named edges of the rule keep their answers.

use super::*;
use crate::quad::{plane_plane_cylinder, seam_ranked};
use crate::{QuadVal, cylinder_radial_side_stated, dot_rat, vec_sub_rat};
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

/// Does `q` come strictly after `p` in `c`'s chart order — the angle about the axis from the
/// seam, then the height along the stated axis direction? Read from the coordinates alone.
fn follows(p: &[NumDef; 3], q: &[NumDef; 3], c: &CylinderRat) -> bool {
    let (sp, sq) = (sector(p, c), sector(q, c));
    if sp != sq {
        return sp < sq;
    }
    let m = c.dir().map(NumDef::from);
    let (wp, wq) = (sub3(p, &c.origin()), sub3(q, &c.origin()));
    // Within one open half the turn from `p` to `q` about the axis is the angle's order.
    match dot_n(&cross_n(&wp, &wq), &m).sign() {
        Orient::Positive => true,
        Orient::Negative => false,
        Orient::Zero => dot_n(&wq, &m).cmp_value(&dot_n(&wp, &m)) == Ordering::Greater,
    }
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

#[test]
fn the_models_corpus_keeps_its_points_and_their_order() {
    let (mut cases, mut total) = (0, 0);
    for (n, case) in corpus().iter().enumerate() {
        let got = meet(&case.plane, &case.c0, &case.c1);
        let (Some(got), Some(want)) = (&got, &case.want) else {
            assert_eq!(got.is_none(), case.want.is_none(), "line {}", n + 1);
            continue;
        };
        assert_eq!(got.len(), want.len(), "line {}", n + 1);
        for (g, w) in got.iter().zip(want) {
            for k in 0..3 {
                let x = g[k].nearest_f64().expect("a normal number");
                assert!(
                    (x - w[k]).abs() <= 1e-12 * (1.0 + w[k].abs()),
                    "line {}: {x} for {}",
                    n + 1,
                    w[k]
                );
            }
        }
        cases += 1;
        total += got.len();
    }
    assert_eq!((cases, total), (360, 843));
}

/// The plane of equal power of two cylinders with parallel axes — the plane their shared rulings
/// lie in — or `None` where they share an axis. Built here in rationals.
fn radical_wall(c0: &CylinderRat, c1: &CylinderRat) -> Option<[Rat; 4]> {
    let ok = |r: Option<Rat>| r.expect("small numbers");
    let (o0, o1, m) = (c0.origin(), c1.origin(), c0.dir());
    let dot = |a: &[Rat; 3], b: &[Rat; 3]| ok(dot_rat(a, b));
    let (mm, delta) = (dot(&m, &m), vec_sub_rat(&o0, &o1).expect("small numbers"));
    let along = dot(&delta, &m);
    let n: [Rat; 3] = core::array::from_fn(|k| {
        let part = ok(ok(along.checked_mul(m[k])).checked_sub(ok(mm.checked_mul(delta[k]))));
        ok(part.checked_add(part))
    });
    if n.iter().all(|x| *x == ri(0)) {
        return None;
    }
    let sq = |x: Rat| ok(x.checked_mul(x));
    let (r0, r1) = (
        c0.r2().narrow().expect("a small radius"),
        c1.r2().narrow().expect("a small radius"),
    );
    let norms = ok(dot(&o0, &o0).checked_sub(dot(&o1, &o1)));
    let alongs = ok(sq(dot(&o0, &m)).checked_sub(sq(dot(&o1, &m))));
    let radii = ok(r0.checked_sub(r1));
    let d =
        ok(ok(ok(mm.checked_mul(norms)).checked_sub(alongs))
            .checked_sub(ok(mm.checked_mul(radii))));
    Some([n[0], n[1], n[2], d])
}

/// The rulings two parallel cylinders share, as the feet `pl` puts on them, by the other road:
/// the radical wall, the checked meet of two planes and a cylinder, and its seam ranking.
fn ranked_by_the_radical_wall(
    pl: &[Rat; 4],
    c0: &CylinderRat,
    c1: &CylinderRat,
) -> Vec<[NumDef; 3]> {
    let Some(wall) = radical_wall(c0, c1) else {
        return Vec::new();
    };
    let found =
        plane_plane_cylinder(pl, &wall, &c0.origin(), &c0.dir(), c0.r2()).expect("small numbers");
    seam_ranked(found, &c0.origin(), &c0.dir(), &c0.ref_dir())
        .expect("small numbers")
        .iter()
        .map(|(line, s): &(_, QuadVal)| {
            let s = NumDef::from(s);
            core::array::from_fn(|k| {
                NumDef::from(line.base()[k]).add(&s.mul(&NumDef::from(line.dir()[k])))
            })
        })
        .collect()
}

/// **The two functions that order points about a cylinder's axis give one order.** A parallel
/// pair's shared rulings, cut by a plane, are ranked by the pair's meet and by the checked meet
/// with the seam ranking; both lists are also the order read from the coordinates (`meet`
/// asserts `follows`), so the two reading one class type cannot agree on a wrong order.
#[test]
fn the_two_orders_about_the_seam_are_one() {
    use std::collections::BTreeSet;
    let mut seen: BTreeSet<Vec<u8>> = BTreeSet::new();
    let mut both = |pl: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat| -> usize {
        let got = meet(pl, c0, c1).expect("points");
        let want = ranked_by_the_radical_wall(pl, c0, c1);
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert!(same_point(g, w));
        }
        seen.insert(got.iter().map(|p| sector(p, c0)).collect());
        got.len()
    };
    let (mut pairs, mut total) = (0, 0);
    for case in corpus().iter().filter(|c| c.kind == "parallel") {
        total += both(&case.plane, &case.c0, &case.c1);
        pairs += 1;
    }
    assert_eq!((pairs, total), (60, 76));
    // Built rows: a unit cylinder about `z` and a second one placed for each pair of classes.
    let unit = || cyl([0, 0, 0], [0, 0, 1], [1, 0, 0], 1);
    let beside = |x: i128, y: i128| cyl([x, y, 0], [0, 0, 1], [1, 0, 0], 1);
    for (c0, c1, want) in [
        // Tangent on the seam and on the ruling opposite.
        (unit(), beside(2, 0), vec![0]),
        (unit(), beside(-2, 0), vec![2]),
        // One `a` over both halves, and two `a`s in one half.
        (unit(), beside(1, 0), vec![1, 3]),
        (unit(), beside(0, 1), vec![1, 1]),
        (unit(), beside(0, -1), vec![3, 3]),
        // The seam, and the ruling opposite, beside a point of a half.
        (unit(), beside(1, 1), vec![0, 1]),
        (unit(), beside(-1, 1), vec![1, 2]),
        (unit(), beside(1, -1), vec![0, 3]),
        (unit(), beside(-1, -1), vec![2, 3]),
        // An axis of another length and a seam direction slanted to it and turned.
        (
            cyl([0, 0, 0], [0, 0, 3], [1, 1, 2], 1),
            cyl([1, 1, 5], [0, 0, -2], [1, 0, 0], 1),
            vec![1, 3],
        ),
    ] {
        for pl in [plane([0, 0, 1, 0]), plane([1, 2, 3, 1])] {
            both(&pl, &c0, &c1);
            assert_eq!(
                meet(&pl, &c0, &c1)
                    .expect("points")
                    .iter()
                    .map(|p| sector(p, &c0))
                    .collect::<Vec<_>>(),
                want
            );
        }
    }
    for classes in [
        vec![0],
        vec![2],
        vec![1, 1],
        vec![3, 3],
        vec![1, 3],
        vec![0, 1],
        vec![2, 3],
    ] {
        assert!(
            seen.contains(&classes),
            "no row with the classes {classes:?}"
        );
    }
}

/// `p` slid along `c`'s axis onto the plane across it through its origin.
fn foot(p: &[NumDef; 3], c: &CylinderRat) -> [NumDef; 3] {
    let m = c.dir().map(NumDef::from);
    let w = sub3(p, &c.origin());
    let t = dot_n(&w, &m).div(&dot_n(&m, &m)).expect("an axis");
    core::array::from_fn(|k| p[k].sub(&t.mul(&m[k])))
}

#[test]
fn a_parallel_pairs_order_does_not_read_the_plane() {
    let mut seen = 0;
    for case in corpus().iter().filter(|c| c.kind == "parallel") {
        let (m, o) = (case.c0.dir(), case.c0.origin());
        let through = |n: [Rat; 3], shift: i128| -> [Rat; 4] {
            let d = crate::dot_rat(&n, &o).expect("small numbers");
            [n[0], n[1], n[2], ri(shift).checked_sub(d).expect("small")]
        };
        // The plane of the feet, and planes that tilt it: each crosses the axis.
        let feet = meet(&through(m, 0), &case.c0, &case.c1).expect("points");
        for tilt in [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, -2, 3]] {
            let mm = crate::dot_rat(&m, &m).expect("small numbers");
            let n: [Rat; 3] = core::array::from_fn(|k| {
                // `3|m|²·m + tilt` keeps `n·m > 0` for these axes.
                ri(3)
                    .checked_mul(mm)
                    .and_then(|s| s.checked_mul(m[k]))
                    .and_then(|s| s.checked_add(ri(tilt[k])))
                    .expect("small numbers")
            });
            let got = meet(&through(n, 2), &case.c0, &case.c1).expect("points");
            assert_eq!(got.len(), feet.len());
            for (g, f) in got.iter().zip(&feet) {
                assert!(same_point(&foot(g, &case.c0), f), "another ruling");
            }
        }
        seen += feet.len();
    }
    assert_eq!(seen, 76);
}

#[test]
fn crossing_cylinders_give_their_closed_forms() {
    // x² + y² = 4 and (y − 1)² + z² = 9 at z = 1/2: y = 1 − √35/2, x = ±√(√35 − 23/4).
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        cyl([0, 1, 0], [1, 0, 0], [0, 1, 0], 9),
    );
    let got = points([0, 0, 2, -1], &a, &b);
    let half = NumDef::from(Rat::new(1, 2).expect("a rational"));
    let s35 = root(&int(35));
    let y = int(1).sub(&s35.mul(&half));
    let x = root(&s35.sub(&NumDef::from(Rat::new(23, 4).expect("a rational"))));
    // Both below the seam's diameter: the half `b < 0`, by `a` ascending.
    assert_eq!(got.len(), 2);
    assert!(same_point(&got[0], &[x.neg(), y.clone(), half.clone()]));
    assert!(same_point(&got[1], &[x, y, half]));
}

#[test]
fn the_seam_point_is_first_and_a_tangency_is_one_point() {
    // x² + y² = 1 and y² + z² = 1 at z = 1: the plane touches the second cylinder along y = 0.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 1),
        cyl([0; 3], [1, 0, 0], [0, 1, 0], 1),
    );
    let got = points([0, 0, 1, -1], &a, &b);
    assert_eq!(got.len(), 2);
    assert!(same_point(&got[0], &[int(1), int(0), int(1)]));
    assert!(same_point(&got[1], &[int(-1), int(0), int(1)]));
    // Rational points are stated as rationals.
    assert!(got.iter().flatten().all(|c| c.as_rat().is_some()));
}

#[test]
fn a_plane_along_both_axes_gives_two_points_a_ruling() {
    // x² + y² = 4 and y² + z² = 9 at y = 0: x = ±2, z = ±3 — each ruling lower point first.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        cyl([0; 3], [1, 0, 0], [0, 1, 0], 9),
    );
    let got = points([0, 1, 0, 0], &a, &b);
    let want = [[2, 0, -3], [2, 0, 3], [-2, 0, -3], [-2, 0, 3]];
    assert_eq!(got.len(), 4);
    for (g, w) in got.iter().zip(want) {
        assert!(same_point(g, &w.map(int)));
    }
}

#[test]
fn a_plane_that_holds_a_curve_of_the_pair_names_no_point() {
    // Equal radii on meeting axes share two ellipses; x = z holds one of them.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        cyl([0; 3], [1, 0, 0], [0, 1, 0], 4),
    );
    assert!(is_curve([1, 0, -1, 0], &a, &b));
    // A plane beside it meets the other one alone: x = −1/2, z = 1/2, y = ±√15/2.
    let got = points([1, 0, -1, 1], &a, &b);
    let (half, y) = (
        NumDef::from(Rat::new(1, 2).expect("a rational")),
        root(&NumDef::from(Rat::new(15, 4).expect("a rational"))),
    );
    assert_eq!(got.len(), 2);
    assert!(same_point(&got[0], &[half.neg(), y.clone(), half.clone()]));
    assert!(same_point(&got[1], &[half.neg(), y.neg(), half]));
}

#[test]
fn a_root_off_the_cylinder_is_no_point() {
    // x² + y² = 1 and (x − 3)² + z² = 1 at z = 0: R = (a − 2)²(a − 4)², both roots outside.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 1),
        cyl([3, 0, 0], [0, 1, 0], [1, 0, 0], 1),
    );
    assert!(points([0, 0, 1, 0], &a, &b).is_empty());
}

#[test]
fn a_ruling_in_the_plane_and_in_both_cylinders_is_a_curve() {
    // Radius 5 about the z axis and about its parallel through (8, 0, 0): y = 3 holds the shared
    // ruling at x = 4, and a ruling of the first that is clear of the second.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 25),
        cyl([8, 0, 0], [0, 0, 1], [1, 0, 0], 25),
    );
    assert!(is_curve([0, 1, 0, -3], &a, &b));
    // y = 4 holds two rulings of the first, both clear of the second.
    assert!(points([0, 1, 0, -4], &a, &b).is_empty());
}

#[test]
fn one_surface_stated_twice_is_read_by_the_same_rule() {
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 1),
        cyl([0, 0, 1], [0, 0, 2], [0, 1, 0], 1),
    );
    // A plane along the axis: clear of the surface, touching it, cutting it.
    assert!(points([1, 0, 0, -5], &a, &b).is_empty());
    assert!(is_curve([1, 0, 0, -1], &a, &b));
    assert!(is_curve([1, 0, 0, 0], &a, &b));
    // A plane across it holds the whole circle.
    assert!(is_curve([0, 0, 1, 0], &a, &b));
    assert!(is_curve([1, 2, 3, -1], &a, &b));
}

#[test]
fn a_root_where_the_conic_is_free_in_b_gives_both_points() {
    // x² + y² = 4 and (x − 1)² + (z − 1)² = 3 at z = x + y: R = (a − 1)²(5a² − 6a − 7), and at
    // a = 1 alone the conic leaves b free.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        cyl([1, 0, 1], [0, 1, 0], [1, 0, 0], 3),
    );
    let got = points([1, 1, -1, 0], &a, &b);
    let s3 = root(&int(3));
    let (up, down) = (
        [int(1), s3.clone(), int(1).add(&s3)],
        [int(1), s3.neg(), int(1).sub(&s3)],
    );
    assert_eq!(got.len(), 4);
    assert_eq!(got.iter().filter(|p| same_point(p, &up)).count(), 1);
    assert_eq!(got.iter().filter(|p| same_point(p, &down)).count(), 1);
}

#[test]
fn a_plane_along_the_axis_with_a_rational_a_stacks_two_roots() {
    // x² + y² = 4 and (y − 1)² + z² = 5 at x = 1: over b = √3, z = ±√(1 + 2√3); over b = −√3
    // the ruling is clear of the second cylinder.
    let (a, b) = (
        cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        cyl([0, 1, 0], [1, 0, 0], [0, 1, 0], 5),
    );
    let got = points([1, 0, 0, -1], &a, &b);
    let s3 = root(&int(3));
    let z = root(&int(1).add(&int(2).mul(&s3)));
    assert_eq!(got.len(), 2);
    assert!(same_point(&got[0], &[int(1), s3.clone(), z.neg()]));
    assert!(same_point(&got[1], &[int(1), s3, z]));
}

/// **A ruling's heights are the roots `real_roots` states, and the middle is midway between
/// them.** Radius 2 about the z axis and the axis `(0, 1, 1)` through one origin: over
/// `(1, ±√3)` the second cylinder is `z² ∓ 2√3·z = 0`. The root that is zero is the leaf, which
/// `(−q₁ ± √D)/2q₂` does not state under a radical `q₁`.
#[test]
fn a_rulings_heights_are_its_quadratics_roots() {
    let r2 = BigRat::from_rat(Rat::new(5, 2).expect("a rational"));
    let slanted = CylinderRat::new(v3([0; 3]), v3([0, 1, 1]), v3([1, 0, 0]), r2);
    let pair = Pair::new(
        &cyl([0; 3], [0, 0, 1], [1, 0, 0], 4),
        &slanted.expect("a cylinder"),
    );
    let s3 = root(&int(3));
    for (b, zero_at) in [(s3.clone(), 0), (s3.neg(), 1)] {
        let heights = pair.heights(&int(1), &b).expect("the axes cross");
        assert_eq!(heights.len(), 2);
        assert!(heights[zero_at].as_rat().is_some_and(BigRat::is_zero));
        let other = &heights[1 - zero_at];
        assert_eq!(other.cmp_value(&b.add(&b)), Ordering::Equal);
        assert_eq!(pair.middle(&int(1), &b).cmp_value(&b), Ordering::Equal);
    }
}

/// **Both doors state a ruling's points by [`Pair::heights`]**, as written and not only in value:
/// a plane along the axis, and the seam's points that anchor the two pieces of a pair that winds.
/// The radical under each `q₁` is what makes another way to solve the quadratic another
/// statement.
#[test]
fn a_rulings_points_are_stated_by_its_heights() {
    let first = |r2| cyl([0; 3], [0, 0, 1], [1, 0, 0], r2);
    let second = cyl([0; 3], [1, 1, 1], [1, 0, 0], 4);
    let stated = |pair: &Pair, a: &NumDef, b: &NumDef| -> Vec<[NumDef; 3]> {
        let heights = pair.heights(a, b).expect("the axes cross");
        assert_eq!(heights.len(), 2);
        heights.iter().map(|z| pair.point(a, b, z)).collect()
    };
    let same = |got: &[NumDef; 3], want: &[NumDef; 3]| {
        got.iter().zip(want).all(|(g, w)| g.same_statement(w))
    };
    let s3 = root(&int(3));

    let c0 = first(4);
    let pair = Pair::new(&c0, &second);
    let got = points([1, 0, 0, -1], &c0, &second);
    let mut want = stated(&pair, &int(1), &s3);
    want.extend(stated(&pair, &int(1), &s3.neg()));
    assert_eq!(got.len(), want.len());
    assert!(got.iter().zip(&want).all(|(g, w)| same(g, w)));

    let c0 = first(3);
    let read = read(&c0, &second);
    let anchors = read.kinds(PointKind::Anchor);
    let want = stated(&Pair::new(&c0, &second), &s3, &int(0));
    assert_eq!(anchors.len(), want.len());
    assert!(anchors.iter().zip(&want).all(|(g, w)| same(g, w)));
}

#[test]
fn an_axis_of_any_length_and_a_slanted_seam_keep_the_rule() {
    // The axis (1, 2, 2) is not a unit and the seam direction (1, 0, 1) is not across it.
    let a = cyl([1, 0, -1], [1, 2, 2], [1, 0, 1], 9);
    // A parallel partner, its axis stated twice as long and backwards.
    let b = cyl([3, 1, -1], [-2, -4, -4], [0, 1, 0], 8);
    assert_eq!(points([1, 2, 2, -3], &a, &b).len(), 2);
    assert_eq!(points([2, 1, 3, 1], &a, &b).len(), 2);
    // A partner across it, under planes across the axis, oblique, and along it.
    let c = cyl([0, 1, 0], [2, -1, 0], [0, 0, 3], 7);
    assert_eq!(points([1, 2, 2, -3], &a, &c).len(), 2);
    assert_eq!(points([2, 1, 3, 1], &a, &c).len(), 4);
    assert_eq!(points([2, -1, 0, 1], &a, &c).len(), 2);
}

// The curve of a pair: `pair_curve`.

fn f3(p: &[NumDef; 3]) -> [f64; 3] {
    core::array::from_fn(|k| p[k].nearest_f64().unwrap_or(0.0))
}

fn fdot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn fcross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `c`'s frame in `f64`: origin, axis, and the two unit directions across it, the seam's first.
fn frame_f64(c: &CylinderRat) -> ([f64; 3], [f64; 3], [f64; 3], [f64; 3]) {
    let unit = |v: [f64; 3]| {
        let n = fdot(v, v).sqrt();
        v.map(|x| x / n)
    };
    let (o, m, f) = (
        c.origin().map(Rat::to_f64),
        c.dir().map(Rat::to_f64),
        c.ref_dir().map(Rat::to_f64),
    );
    let along = fdot(f, m) / fdot(m, m);
    let e1 = unit(core::array::from_fn(|k| f[k] - along * m[k]));
    let e2 = unit(fcross(m, e1));
    (o, m, e1, e2)
}

/// The chart angle of a point of `c`, in `[0, 2π)`, from its nearest `f64` coordinates.
fn angle(p: &[NumDef; 3], c: &CylinderRat) -> f64 {
    let (o, _, e1, e2) = frame_f64(c);
    let p = f3(p);
    let w = core::array::from_fn(|k| p[k] - o[k]);
    let (x, y) = (fdot(w, e1), fdot(w, e2));
    if y.abs() < 1e-12 && x > 0.0 {
        return 0.0;
    }
    y.atan2(x).rem_euclid(core::f64::consts::TAU)
}

/// Does `c0`'s ruling at chart angle `theta` cut `c1` twice? Read in `f64` from the two
/// statements alone; `None` too near a ruling that touches.
fn cuts_twice(c0: &CylinderRat, c1: &CylinderRat, theta: f64) -> Option<bool> {
    let (o, m, e1, e2) = frame_f64(c0);
    let r0 = c0.r2().narrow().expect("a small radius").to_f64().sqrt();
    let (o1, mb) = (c1.origin().map(Rat::to_f64), c1.dir().map(Rat::to_f64));
    let r1r1 = c1.r2().narrow().expect("a small radius").to_f64();
    let w: [f64; 3] =
        core::array::from_fn(|k| o[k] + r0 * (theta.cos() * e1[k] + theta.sin() * e2[k]) - o1[k]);
    let (wm, mm) = (fcross(w, mb), fcross(m, mb));
    let (a, b, c) = (
        fdot(mm, mm),
        2.0 * fdot(wm, mm),
        fdot(wm, wm) - r1r1 * fdot(mb, mb),
    );
    let (disc, scale) = (b * b - 4.0 * a * c, b * b + 4.0 * a * c.abs());
    (disc.abs() > 1e-7 * scale.max(1e-300)).then_some(disc > 0.0)
}

/// The plane through `c`'s axis and its seam, and the points of the pair on the seam ruling as
/// `plane_cylinder_pair` reads them from it, the lower first.
fn on_the_seam(c0: &CylinderRat, c1: &CylinderRat) -> Vec<[NumDef; 3]> {
    let e1 = crate::off_axis_scaled_rat(&c0.ref_dir(), &c0.dir()).expect("small numbers");
    let e2 = crate::cross3_rat(&c0.dir(), &e1).expect("small numbers");
    let d = ri(0)
        .checked_sub(dot_rat(&e2, &c0.origin()).expect("small numbers"))
        .expect("small numbers");
    meet(&[e2[0], e2[1], e2[2], d], c0, c1)
        .expect("points")
        .into_iter()
        .filter(|p| sector(p, c0) == 0)
        .collect()
}

/// What `pair_curve` says of a pair with axes that are not parallel, checked against the
/// coordinates and against an `f64` reading of the two statements.
struct Read {
    points: Vec<CurvePoint>,
    branches: Vec<Branch>,
    pieces: Vec<Piece>,
    /// The turns: the ends of arcs where a ruling touches and the curve does not cross itself.
    turns: usize,
}

impl Read {
    fn kinds(&self, kind: PointKind) -> Vec<&[NumDef; 3]> {
        self.points
            .iter()
            .filter(|p| p.kind == kind)
            .map(|p| &p.at)
            .collect()
    }

    /// (singular, isolated, turns, arcs, branches, pieces, anchors).
    fn counts(&self) -> [usize; 7] {
        [
            self.kinds(PointKind::Singular).len(),
            self.kinds(PointKind::Isolated).len(),
            self.turns,
            self.branches.len() / 2,
            self.branches.len(),
            self.pieces.len(),
            self.kinds(PointKind::Anchor).len(),
        ]
    }
}

/// How many singular points and how many isolated ones a pair with axes that are not parallel
/// has, from the distance `d` between the axes and the two radii alone: the two touch from
/// outside where `d = r + r′`, and touch and cross where `d = |r − r′|` — at two points where the
/// axes meet. In rationals: `(d² − r² − r′²)² = 4r²r′²`, and the sign of `d² − r² − r′²`.
fn tangencies(c0: &CylinderRat, c1: &CylinderRat) -> (usize, usize) {
    let (o0, o1) = (c0.origin().map(q), c1.origin().map(q));
    let w: V3 = core::array::from_fn(|k| &o0[k] - &o1[k]);
    let across = cross(&c0.dir().map(q), &c1.dir().map(q));
    let along = dot(&w, &across);
    let d2 = &along * &along / dot(&across, &across);
    let (r0, r1) = (&c0.r2().0, &c1.r2().0);
    let gap = &d2 - r0 - r1;
    let four = Q::from_integer(BigInt::from(4));
    if &gap * &gap != four * r0 * r1 {
        return (0, 0);
    }
    match (gap > Q::zero(), d2.is_zero()) {
        (true, _) => (0, 1),
        (false, true) => (2, 0),
        (false, false) => (1, 0),
    }
}

fn read(c0: &CylinderRat, c1: &CylinderRat) -> Read {
    let PairCurve::Curve {
        points,
        branches,
        pieces,
    } = pair_curve(c0, c1)
    else {
        panic!("axes that are not parallel");
    };
    let on_both = |p: &[NumDef; 3]| {
        for c in [c0, c1] {
            let side = cylinder_radial_side_stated(p, &c.origin(), &c.dir(), c.r2());
            assert_eq!(side, Orient::Zero, "a point off a cylinder");
        }
    };
    // Where `c0`'s ruling touches `c1`, `c1`'s normal there is across `c0`'s axis.
    let (m, mb) = (c0.dir().map(NumDef::from), c1.dir().map(NumDef::from));
    let touch = |p: &[NumDef; 3]| {
        let w = sub3(p, &c1.origin());
        dot_n(&cross_n(&w, &mb), &cross_n(&m, &mb)).sign()
    };
    for p in &points {
        on_both(&p.at);
        if p.kind != PointKind::Anchor {
            assert_eq!(
                touch(&p.at),
                Orient::Zero,
                "no ruling touches at a tangency"
            );
        }
    }
    for pair in points.windows(2) {
        assert!(
            follows(&pair[0].at, &pair[1].at, c0),
            "two points out of order"
        );
    }
    let count = |kind: PointKind| points.iter().filter(|p| p.kind == kind).count();
    assert_eq!(
        (count(PointKind::Singular), count(PointKind::Isolated)),
        tangencies(c0, c1),
        "the tangencies the axes and radii state"
    );

    // The arcs, as chart angles, against the `f64` reading of every ruling.
    let end_angle = |end: &BranchEnd| match end {
        BranchEnd::Turn(p) => Some(angle(p, c0)),
        BranchEnd::Singular(i) => Some(angle(&points[*i].at, c0)),
        BranchEnd::Winds => None,
    };
    let mut turns = 0;
    let mut arcs: Vec<Option<(f64, f64)>> = Vec::new();
    for (k, pair) in branches.chunks(2).enumerate() {
        let [lower, upper] = pair else {
            panic!("an arc with one branch");
        };
        assert!(!lower.upper && upper.upper && lower.arc == k && upper.arc == k);
        for (a, b) in lower.ends.iter().zip(&upper.ends) {
            match (a, b) {
                (BranchEnd::Turn(p), BranchEnd::Turn(q)) => {
                    assert!(same_point(p, q));
                    on_both(p);
                    assert_eq!(touch(p), Orient::Zero, "a turn where no ruling touches");
                    turns += 1;
                }
                (BranchEnd::Singular(i), BranchEnd::Singular(j)) => {
                    assert!(i == j && points[*i].kind == PointKind::Singular);
                }
                (BranchEnd::Winds, BranchEnd::Winds) => {}
                _ => panic!("the two branches of an arc end apart"),
            }
        }
        arcs.push(end_angle(&lower.ends[0]).zip(end_angle(&lower.ends[1])));
    }
    let starts: Vec<f64> = arcs.iter().flatten().map(|a| a.0).collect();
    assert!(
        starts.windows(2).all(|w| w[0] < w[1]),
        "arcs not numbered from the seam"
    );
    let inside = |theta: f64| {
        arcs.iter().any(|arc| match *arc {
            None => true,
            Some((from, to)) if from < to => from < theta && theta < to,
            Some((from, to)) => theta > from || theta < to,
        })
    };
    let near_an_end = |theta: f64| {
        arcs.iter().flatten().any(|&(from, to)| {
            [from, to].iter().any(|e| {
                let d = (theta - e).rem_euclid(core::f64::consts::TAU);
                d.min(core::f64::consts::TAU - d) < 1e-6
            })
        })
    };
    let (mut decided, steps) = (0, 1440);
    for step in 0..steps {
        let theta = core::f64::consts::TAU * (f64::from(step) + 0.37) / f64::from(steps);
        if near_an_end(theta) {
            continue;
        }
        if let Some(twice) = cuts_twice(c0, c1, theta) {
            assert_eq!(inside(theta), twice, "the ruling at {theta}");
            decided += 1;
        }
    }
    assert!(decided > steps * 9 / 10, "the reading decided too little");

    // Every branch is in one piece, and a piece runs on from each branch into the next: where
    // one ends the next starts, and the piece starts and ends at the singular points it names,
    // or comes back to where it started. A closed piece through no singular point has an anchor:
    // on the seam the lowest point the piece has there, and off it the turn its arc starts at.
    let joined = |a: &BranchEnd, b: &BranchEnd| match (a, b) {
        (BranchEnd::Turn(p), BranchEnd::Turn(q)) => same_point(p, q),
        (BranchEnd::Singular(i), BranchEnd::Singular(j)) => i == j,
        (BranchEnd::Winds, BranchEnd::Winds) => true,
        _ => false,
    };
    let mut used = vec![0; branches.len()];
    let mut anchors = 0;
    for piece in &pieces {
        for (b, _) in &piece.branches {
            used[*b] += 1;
        }
        let run: Vec<[&BranchEnd; 2]> = piece
            .branches
            .iter()
            .map(|&(b, forward)| {
                let [from, to] = &branches[b].ends;
                if forward { [from, to] } else { [to, from] }
            })
            .collect();
        for pair in run.windows(2) {
            assert!(joined(pair[0][1], pair[1][0]), "a piece that jumps");
        }
        let (start, finish) = (run[0][0], run[run.len() - 1][1]);
        assert_eq!(piece.anchor.is_some(), piece.ends.is_none());
        let Some(anchor) = piece.anchor else {
            let [from, to] = piece.ends.expect("ends where there is no anchor");
            assert_eq!(points[from].kind, PointKind::Singular);
            assert_eq!(points[to].kind, PointKind::Singular);
            assert!(
                joined(start, &BranchEnd::Singular(from)),
                "a piece's first end"
            );
            assert!(
                joined(finish, &BranchEnd::Singular(to)),
                "a piece's last end"
            );
            continue;
        };
        assert!(joined(finish, start), "a closed piece that does not close");
        anchors += 1;
        assert_eq!(points[anchor].kind, PointKind::Anchor);
        let at = &points[anchor].at;
        if sector(at, c0) == 0 {
            // Two pieces that wind have a point of the seam each, the lower piece the lower.
            let first = &branches[piece.branches[0].0];
            let winds = matches!(first.ends[0], BranchEnd::Winds);
            let place = usize::from(winds && first.upper);
            assert!(
                same_point(at, &on_the_seam(c0, c1)[place]),
                "a piece anchored off its lowest point on the seam"
            );
            continue;
        }
        let [BranchEnd::Turn(from), BranchEnd::Turn(to)] = &branches[piece.branches[0].0].ends
        else {
            panic!("a closed piece off the seam runs between two turns");
        };
        assert!(same_point(at, from) && follows(from, to, c0));
    }
    assert!(used.iter().all(|n| *n == 1));
    assert_eq!(
        anchors,
        points
            .iter()
            .filter(|p| p.kind == PointKind::Anchor)
            .count()
    );
    Read {
        points,
        branches,
        pieces,
        turns,
    }
}

/// A cylinder about the `z` axis with its seam toward `ref_dir`.
fn upright(r2: i128, ref_dir: [i128; 3]) -> CylinderRat {
    cyl([0, 0, 0], [0, 0, 1], ref_dir, r2)
}

fn is_at(p: &[NumDef; 3], want: [NumDef; 3]) -> bool {
    same_point(p, &want)
}

/// **Each way two crossing cylinders meet, by its counts** — singular points, isolated points,
/// turns, arcs, branches, pieces, anchors — in both orders of the pair, with the number of
/// pieces the same either way.
#[test]
fn a_pairs_curve_is_its_points_and_pieces() {
    let x = [1, 0, 0];
    for (name, c0, c1, counts, swapped) in [
        (
            "apart",
            upright(1, x),
            cyl([5, 0, 0], [0, 1, 0], x, 1),
            [0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0],
        ),
        (
            "touching from outside",
            upright(1, x),
            cyl([2, 0, 0], [0, 1, 0], x, 1),
            [0, 1, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0, 0],
        ),
        (
            "partly through",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 1),
            [0, 0, 2, 1, 2, 1, 1],
            [0, 0, 2, 1, 2, 1, 1],
        ),
        (
            "through, the thinner first",
            upright(1, x),
            cyl([0, 0, 0], [1, 0, 0], [0, 1, 0], 4),
            [0, 0, 0, 1, 2, 2, 2],
            [0, 0, 4, 2, 4, 2, 2],
        ),
        (
            "touching from inside, the thinner first",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 4),
            [1, 0, 0, 1, 2, 2, 0],
            [1, 0, 2, 2, 4, 2, 0],
        ),
        (
            "one radius, axes that meet",
            upright(1, x),
            cyl([0, 0, 0], [0, 1, 0], x, 1),
            [2, 0, 0, 2, 4, 4, 0],
            [2, 0, 0, 2, 4, 4, 0],
        ),
        (
            "one radius, a seam turned off the singular points",
            upright(1, [1, 1, 0]),
            cyl([0, 0, 0], [0, 1, 0], [1, 0, 1], 1),
            [2, 0, 0, 2, 4, 4, 0],
            [2, 0, 0, 2, 4, 4, 0],
        ),
        (
            "through, the thicker first with its seam turned",
            upright(4, [1, 2, 0]),
            cyl([0, 0, 0], [1, 0, 0], [0, 1, 1], 1),
            [0, 0, 4, 2, 4, 2, 2],
            [0, 0, 0, 1, 2, 2, 2],
        ),
        (
            "partly through, an axis of another length and a slanted seam",
            cyl([0, 0, 0], [0, 0, 3], [1, 1, 2], 1),
            cyl([1, 1, 0], [2, -2, 0], [0, 0, 1], 1),
            [0, 0, 2, 1, 2, 1, 1],
            [0, 0, 2, 1, 2, 1, 1],
        ),
    ] {
        let (there, back) = (read(&c0, &c1), read(&c1, &c0));
        assert_eq!(there.counts(), counts, "{name}");
        assert_eq!(back.counts(), swapped, "{name}, swapped");
        assert_eq!(there.pieces.len(), back.pieces.len(), "{name}");
    }
}

/// **Where a closed piece is anchored, case by case**: on the seam wherever the piece reaches
/// it — the lower of its two points there, or the turn that is the seam, whether its arc starts
/// or ends there — and otherwise at the turn its arc starts at. A point on the seam is the one
/// `plane_cylinder_pair` reads from the seam's plane.
#[test]
fn a_closed_piece_is_anchored_at_its_first_point() {
    let x = [1, 0, 0];
    let s3 = root(&int(3));
    // Across the seam: the lower of the two points on it.
    for (c0, c1, low) in [
        (
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 1),
            [int(1), int(0), int(-1)],
        ),
        // The seam direction is `(1, 1)/√2` and the axis three long: `z` counts thirds.
        (
            cyl([0, 0, 0], [0, 0, 3], [1, 1, 2], 1),
            cyl([1, 1, 0], [2, -2, 0], [0, 0, 1], 1),
            [
                root(&int(2)).div(&int(2)).expect("two"),
                root(&int(2)).div(&int(2)).expect("two"),
                root(&root(&int(8)).sub(&int(2))).neg(),
            ],
        ),
    ] {
        let got = read(&c0, &c1);
        let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
        assert!(anchors.len() == 1 && seam.len() == 2);
        assert!(sector(anchors[0], &c0) == 0 && same_point(anchors[0], &seam[0]));
        assert!(is_at(anchors[0], low));
        assert_eq!(got.pieces[0].anchor, Some(0));
    }
    // Two pieces that wind about the first cylinder: one point of the seam each, the lower
    // piece first.
    let (c0, c1) = (upright(1, x), cyl([0, 0, 0], [1, 0, 0], [0, 1, 0], 4));
    let got = read(&c0, &c1);
    let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
    assert!(anchors.len() == 2 && seam.len() == 2);
    for (k, (a, s)) in anchors.iter().zip(&seam).enumerate() {
        assert!(sector(a, &c0) == 0 && same_point(a, s));
        assert_eq!(got.pieces[k].anchor, Some(k));
        assert_eq!(got.branches[got.pieces[k].branches[0].0].upper, k == 1);
    }
    assert!(is_at(anchors[0], [int(1), int(0), int(-2)]));
    // The thicker first: the piece across the seam is anchored on it, the other at the turn
    // its arc starts at, `(−√3, 1, 0)`.
    let (c0, c1) = (upright(4, x), cyl([0, 0, 0], [1, 0, 0], [0, 1, 0], 1));
    let got = read(&c0, &c1);
    let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
    assert!(anchors.len() == 2 && seam.len() == 2);
    assert!(sector(anchors[0], &c0) == 0 && same_point(anchors[0], &seam[0]));
    assert!(is_at(anchors[0], [int(2), int(0), int(-1)]));
    assert!(is_at(anchors[1], [s3.neg(), int(1), int(0)]));
    // The seam is the turn the arc starts at, and the turn it ends at.
    for (centre, seam_starts) in [(1, true), (-1, false)] {
        let (c0, c1) = (upright(1, x), cyl([0, centre, 0], [1, 0, 0], [0, 1, 0], 1));
        let got = read(&c0, &c1);
        let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
        assert!(anchors.len() == 1 && seam.len() == 1);
        assert!(sector(anchors[0], &c0) == 0 && same_point(anchors[0], &seam[0]));
        assert!(is_at(anchors[0], [int(1), int(0), int(0)]));
        // The arc is the half past the seam, from it, or the other half, back to it.
        let [BranchEnd::Turn(from), BranchEnd::Turn(to)] = &got.branches[0].ends else {
            panic!("two turns");
        };
        let (seam_end, other) = if seam_starts { (from, to) } else { (to, from) };
        assert!(sector(seam_end, &c0) == 0 && sector(other, &c0) == 2);
    }
    // A piece in one half, clear of the seam: the turn nearer the seam, `(√3, 1, 0)`.
    let (c0, c1) = (upright(4, x), cyl([0, 3, 0], [1, 0, 0], [0, 1, 0], 4));
    let got = read(&c0, &c1);
    let anchors = got.kinds(PointKind::Anchor);
    assert!(anchors.len() == 1 && is_at(anchors[0], [s3.clone(), int(1), int(0)]));
    assert!(on_the_seam(&c0, &c1).is_empty());
}

/// **A singular point and an isolated one are told apart, and found where they are**: on the
/// seam, on the ruling opposite, and off both.
#[test]
fn a_tangency_is_singular_or_isolated() {
    let x = [1, 0, 0];
    // Outside, on the seam and on the ruling opposite.
    for (centre, at) in [(2, 1), (-2, -1)] {
        let got = read(&upright(1, x), &cyl([centre, 0, 0], [0, 1, 0], x, 1));
        let isolated = got.kinds(PointKind::Isolated);
        assert!(isolated.len() == 1 && is_at(isolated[0], [int(at), int(0), int(0)]));
    }
    // Inside: the thinner first touches opposite its seam, and its two branches are a piece
    // apiece from the point back to it.
    let got = read(&upright(1, x), &cyl([1, 0, 0], [0, 1, 0], x, 4));
    let singular = got.kinds(PointKind::Singular);
    assert!(singular.len() == 1 && is_at(singular[0], [int(-1), int(0), int(0)]));
    for (k, piece) in got.pieces.iter().enumerate() {
        assert_eq!(piece.ends, Some([0, 0]));
        assert_eq!(piece.branches, vec![(k, true)]);
    }
    // The thicker first touches on its seam, with a turn on either side: each piece leaves the
    // point by one branch and comes back by the other.
    let got = read(&upright(4, x), &cyl([1, 0, 0], [0, 1, 0], x, 1));
    assert_eq!(got.counts(), [1, 0, 2, 2, 4, 2, 0]);
    assert!(got.points[0].kind == PointKind::Singular);
    assert!(is_at(&got.points[0].at, [int(2), int(0), int(0)]));
    assert_eq!(got.pieces[0].branches, vec![(0, true), (1, false)]);
    assert_eq!(got.pieces[1].branches, vec![(2, false), (3, true)]);
    assert!(got.pieces.iter().all(|p| p.ends == Some([0, 0])));
    // One radius: the two points in the chart order of a seam turned an eighth, and four pieces
    // from the first to the second.
    let got = read(
        &upright(1, [1, 1, 0]),
        &cyl([0, 0, 0], [0, 1, 0], [1, 0, 1], 1),
    );
    let singular = got.kinds(PointKind::Singular);
    assert!(is_at(singular[0], [int(-1), int(0), int(0)]));
    assert!(is_at(singular[1], [int(1), int(0), int(0)]));
    // The arc from the first point to the second, and the one from the second back to it.
    let ends: Vec<Option<[usize; 2]>> = got.pieces.iter().map(|p| p.ends).collect();
    assert_eq!(
        ends,
        [Some([0, 1]), Some([0, 1]), Some([1, 0]), Some([1, 0])]
    );
}

/// **Parallel axes share rulings, and one surface is said to be one**: the list is the one a
/// plane across the axes gives.
#[test]
fn a_parallel_pair_is_its_rulings() {
    let x = [1, 0, 0];
    let lines = |c0: &CylinderRat, c1: &CylinderRat| match pair_curve(c0, c1) {
        PairCurve::Lines(feet) => feet,
        other => panic!("parallel axes: {other:?}"),
    };
    let (first, beside) = (upright(1, x), cyl([1, 0, 7], [0, 0, -2], [0, 1, 0], 1));
    let feet = lines(&first, &beside);
    let want = points([0, 0, 1, 0], &first, &beside);
    assert!(feet.len() == 2 && want.len() == 2);
    assert!(same_point(&feet[0], &want[0]) && same_point(&feet[1], &want[1]));
    assert!(lines(&first, &cyl([2, 0, 0], [0, 0, 1], x, 1)).len() == 1);
    assert!(lines(&first, &upright(4, x)).is_empty());
    assert!(lines(&first, &cyl([9, 0, 0], [0, 0, 1], x, 1)).is_empty());
    assert!(matches!(
        pair_curve(&first, &cyl([0, 0, 5], [0, 0, -3], [1, 2, 0], 1)),
        PairCurve::OneSurface
    ));
    // An origin off the plane `z = 0`: the feet are on the plane through it.
    let lifted = cyl([0, 0, 4], [0, 0, 1], x, 1);
    for foot in lines(&lifted, &beside) {
        assert_eq!(foot[2].cmp_value(&int(4)), Ordering::Equal);
    }
}

/// **The model's corpus, every row**: the pair's curve is read without a panic, a parallel
/// row is rulings, and a point the row's plane puts on both cylinders is on a ruling that
/// cuts twice or touches.
#[test]
fn the_models_corpus_has_its_curves() {
    let (mut crossing, mut parallel, mut seen) = (0, 0, 0);
    for case in corpus() {
        if case.kind == "parallel" {
            assert!(matches!(
                pair_curve(&case.c0, &case.c1),
                PairCurve::Lines(_) | PairCurve::OneSurface
            ));
            parallel += 1;
            continue;
        }
        let got = read(&case.c0, &case.c1);
        crossing += 1;
        let arcs: Vec<Option<(f64, f64)>> = got
            .branches
            .iter()
            .step_by(2)
            .map(|b| {
                let at = |end: &BranchEnd| match end {
                    BranchEnd::Turn(p) => Some(angle(p, &case.c0)),
                    BranchEnd::Singular(i) => Some(angle(&got.points[*i].at, &case.c0)),
                    BranchEnd::Winds => None,
                };
                at(&b.ends[0]).zip(at(&b.ends[1]))
            })
            .collect();
        let Some(found) = meet(&case.plane, &case.c0, &case.c1) else {
            continue;
        };
        for p in &found {
            let theta = angle(p, &case.c0);
            let slack = 1e-9;
            let on_an_arc = arcs.iter().any(|arc| match *arc {
                None => true,
                Some((from, to)) if from < to => from - slack <= theta && theta <= to + slack,
                Some((from, to)) => theta >= from - slack || theta <= to + slack,
            });
            let alone = got
                .kinds(PointKind::Isolated)
                .iter()
                .any(|q| same_point(p, q));
            assert!(on_an_arc || alone, "a shared point off the curve");
            seen += 1;
        }
    }
    assert_eq!((crossing, parallel), (300, 60));
    assert!(seen > 600, "{seen} points read");
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config {
        cases: 96,
        failure_persistence: Some(Box::new(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions"),
        )),
        ..proptest::test_runner::Config::default()
    })]

    /// Two cylinders at random, small integers: the curve stands on both, its arcs are the
    /// rulings that cut twice, its points follow the chart, and the pair read the other way
    /// round has as many pieces.
    #[test]
    fn a_random_pairs_curve_is_read_both_ways(
        o in proptest::array::uniform3(-3i128..4), d in proptest::array::uniform3(-2i128..3),
        f in proptest::array::uniform3(-2i128..3), r in 1i128..6,
        o1 in proptest::array::uniform3(-3i128..4), d1 in proptest::array::uniform3(-2i128..3),
        f1 in proptest::array::uniform3(-2i128..3), r1 in 1i128..6,
    ) {
        let make = |o: [i128; 3], d: [i128; 3], f: [i128; 3], r: i128| {
            CylinderRat::new(v3(o), v3(d), v3(f), BigRat::from_rat(ri(r)))
        };
        let (Some(c0), Some(c1)) = (make(o, d, f, r), make(o1, d1, f1, r1)) else {
            return Err(proptest::test_runner::TestCaseError::reject("no cylinder"));
        };
        proptest::prop_assume!(!crate::parallel_rat(&c0.dir(), &c1.dir()));
        let (there, back) = (read(&c0, &c1), read(&c1, &c0));
        proptest::prop_assert_eq!(there.pieces.len(), back.pieces.len());
    }
}
