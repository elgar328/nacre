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
