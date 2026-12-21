//! The order of rulings about the axis, the ruling a point is on, and a ruling between two.

use super::*;
use crate::QuadVal;
use crate::quad::{
    MeetLine, SeamOrder, circular_order_about_seam, plane_plane_cylinder, seam_ranked,
};

/// The rulings a pair puts on its first cylinder: its points on each of `planes`, its points of
/// its own, and the ends of its arcs — each with its point.
fn rulings(planes: &[[Rat; 4]], c0: &CylinderRat, c1: &CylinderRat) -> Vec<(Ruling, [NumDef; 3])> {
    let frame = Frame::new(c0);
    let mut out = Vec::new();
    for plane in planes {
        if let PairMeet::Points(points) = plane_cylinder_pair(plane, c0, c1) {
            out.extend(points.into_iter().map(|p| (frame.ruling_of(&p).0, p)));
        }
    }
    if let PairCurve::Curve { points, arcs, .. } = pair_curve(c0, c1) {
        out.extend(points.into_iter().map(|p| (p.ruling, p.at)));
        for arc in arcs {
            let Arc::Between(ends) = arc else { continue };
            for end in ends {
                if let ArcEnd::Turn { at, ruling } = end {
                    out.push((ruling, at));
                }
            }
        }
    }
    out
}

/// **The order about the seam is the one the coordinates give** — for the points of two planes,
/// the points of the curve and the ends of its arcs, over the corpus — and a ruling that was
/// never read answers the same. Both roads are taken: some signs the reading leaves to the exact
/// one.
#[test]
fn rulings_stand_about_the_seam_as_their_points_do() {
    let (mut asked, mut equal, mut read, mut unread) = (0, 0, 0, 0);
    for (n, case) in corpus().iter().enumerate() {
        // Every row's own list is in order and each point is on its ruling; a comparison of all
        // the rulings a pair has is made for one row in six.
        let frame = Frame::new(&case.c0);
        if let PairMeet::Points(points) = plane_cylinder_pair(&case.plane, &case.c0, &case.c1) {
            let read: Vec<_> = points.iter().map(|p| frame.ruling_of(p)).collect();
            for ((ruling, z), p) in read.iter().zip(&points) {
                assert!(is_on_ruling(p, ruling, &case.c0));
                assert!(same_point(&frame.point(ruling, z), p));
            }
            for pair in read.windows(2) {
                let order = pair[0].0.about_seam(&pair[1].0);
                assert!(order.then_with(|| pair[0].1.cmp_value(&pair[1].1)) == Ordering::Less);
            }
        }
        if n % 6 != 0 {
            continue;
        }
        let [n0, n1, n2, d] = case.plane;
        let beside = [n0, n1, n2, d.checked_add(ri(1)).expect("small numbers")];
        let all = rulings(&[case.plane, beside], &case.c0, &case.c1);
        for (i, (ruling, p)) in all.iter().enumerate() {
            for (other, q) in &all[i..] {
                let want = about(p, q, &case.c0);
                assert_eq!(ruling.about_seam(other), want, "row {n}");
                assert_eq!(other.about_seam(ruling), want.reverse());
                assert_eq!(ruling.unread().about_seam(&other.unread()), want);
                asked += 1;
                equal += usize::from(want == Ordering::Equal);
                match ruling.apart(other) {
                    Some(_) => read += 1,
                    None => unread += 1,
                }
            }
        }
    }
    assert!(asked > 1000 && equal > 100, "{asked} asked, {equal} equal");
    assert!(read > 1000 && unread > 100, "{read} read, {unread} not");
}

/// Pairs whose first cylinder has a ruling that two planes share, each with the two planes: the
/// planes hold one line through both origins, and it meets both cylinders in the same two points.
fn planes_through_one_line() -> Vec<(CylinderRat, CylinderRat, [[Rat; 4]; 2])> {
    let dot = |a: [i128; 3], b: [i128; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [i128; 3], b: [i128; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    [
        ([0, 0, 1], [1, 2, 2], [1, 2, -1], [1, 0, 3]),
        ([1, 1, 1], [1, -2, 3], [2, 1, 0], [0, 1, 1]),
        ([0, 1, 2], [3, 0, 1], [1, 1, 1], [1, 2, 0]),
        ([1, 2, 2], [2, -1, 3], [1, 3, -1], [1, 1, 0]),
    ]
    .map(|(d0, d1, line, w)| {
        // The squared distance of `line`'s tip from each axis; the points are `±t·line` for
        // `t² = 3/dist0²`.
        let dist2 = |d: [i128; 3]| {
            Rat::new(dot(cross(line, d), cross(line, d)), dot(d, d)).expect("a rational")
        };
        let t2 = Rat::new(3 * dist2(d0).denom(), dist2(d0).numer()).expect("a rational");
        let r1 = t2.checked_mul(dist2(d1)).expect("small numbers");
        let make = |d: [i128; 3], r2: Rat| {
            CylinderRat::new(v3([0; 3]), v3(d), v3([1, 5, 2]), BigRat::from_rat(r2))
                .expect("a cylinder")
        };
        let through = |w: [i128; 3]| {
            let n = cross(line, w);
            plane([n[0], n[1], n[2], 0])
        };
        (
            make(d0, ri(3)),
            make(d1, r1),
            [through(w), through([w[1] + 1, w[2] - 2, w[0]])],
        )
    })
    .into()
}

/// **One ruling reached through two planes is one ruling**: the two points are stated over the
/// roots of two polynomials, and no reading at any precision says they are the same.
#[test]
fn one_ruling_of_two_planes_is_equal() {
    let mut met = 0;
    for (c0, c1, [p, q]) in planes_through_one_line() {
        let (first, second) = (rulings(&[p], &c0, &c1), rulings(&[q], &c0, &c1));
        let mut here = 0;
        for (r, at) in &first {
            for (s, other) in &second {
                assert_eq!(r.about_seam(s), about(at, other, &c0));
                if same_point(at, other) && !r.a().same_statement(s.a()) {
                    assert_eq!(r.about_seam(s), Ordering::Equal);
                    here += 1;
                }
            }
        }
        assert!(here >= 2, "the shared line's two points");
        met += here;
    }
    assert!(met >= 8);
}

/// **The order is [`circular_order_about_seam`]'s wherever that one speaks**: points where two
/// planes and a cylinder meet, all pairs of them on each cylinder of the corpus.
#[test]
fn the_order_about_the_seam_is_the_pierce_points_own() {
    let walls: Vec<[Rat; 4]> = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [1, 2, -1, 1],
        [2, -1, 1, -1],
        [1, 1, 3, 2],
    ]
    .map(plane)
    .into();
    let (mut asked, mut seam) = (0, 0);
    for case in corpus().iter().step_by(5) {
        let c = &case.c0;
        let frame = Frame::new(c);
        let mut found: Vec<(MeetLine, QuadVal, Ruling)> = Vec::new();
        for (i, p) in walls.iter().enumerate() {
            for q in &walls[i + 1..] {
                let points = plane_plane_cylinder(p, q, &c.origin(), &c.dir(), c.r2());
                let points = points.expect("small numbers");
                let points = seam_ranked(points, &c.origin(), &c.dir(), &c.ref_dir());
                for (line, s) in points.expect("small numbers") {
                    let t = NumDef::from(&s);
                    let at = core::array::from_fn(|k| {
                        NumDef::from(line.base()[k]).add(&t.mul(&NumDef::from(line.dir()[k])))
                    });
                    found.push((line, s, frame.ruling_of(&at).0));
                }
            }
        }
        for (i, p) in found.iter().enumerate() {
            for q in &found[i..] {
                let want = circular_order_about_seam(
                    &c.origin(),
                    &c.dir(),
                    &c.ref_dir(),
                    (&p.0, &p.1),
                    (&q.0, &q.1),
                );
                let want = want.expect("small numbers");
                seam += usize::from(matches!(want, SeamOrder::SeamIncident { .. }));
                let want = want.seam_first();
                assert_eq!(p.2.about_seam(&q.2), want);
                asked += 1;
            }
        }
    }
    assert!(
        asked > 5000 && seam > 0,
        "{asked} asked, {seam} on the seam"
    );
}

/// **A ruling between two is a ruling of the cylinder, strictly between them about the axis, with
/// a rational `a`** — from every class to every class, both ways round where the two are in one
/// half, all the way round where the two are one, and with no ends at all.
#[test]
fn a_ruling_between_two_is_between_them() {
    // Three cylinders: rational rulings, an irrational rim, and no rational ruling at all.
    for c in [
        cyl([1, 2, 3], [0, 0, 1], [1, 0, 0], 25),
        cyl([0, 1, 0], [1, 2, 2], [1, 0, 1], 7),
        cyl([0, 0, 0], [0, 0, 2], [1, 0, 1], 3),
    ] {
        let frame = Frame::new(&c);
        let rim = NumDef::rat(BigRat(&frame.r2 / &frame.ee1));
        // `a = ±rim·√k/5` with `b` above and below, the seam and the ruling opposite. At `k = 0`
        // an end is where the search looks first.
        let mut ends = vec![frame.seam(), Ruling::new(frame.seam().a().neg(), int(0))];
        for k in [0, 1, 9, 20] {
            let share = NumDef::from(Rat::new(k, 25).expect("a rational"));
            let a = root(&rim.mul(&share));
            let left = int(1).sub(&share).mul(&rat_leaf(&(&frame.r2 / &frame.ee2)));
            let b = root(&left);
            for (a, b) in [
                (a.clone(), b.clone()),
                (a.neg(), b.clone()),
                (a.clone(), b.neg()),
                (a.neg(), b.neg()),
            ] {
                ends.push(Ruling::new(a, b));
            }
        }
        let at = |r: &Ruling| frame.point(r, &int(0));
        let check = |from_to: Option<[&Ruling; 2]>| {
            let r = &frame.ruling_between(from_to);
            assert!(is_on_ruling(&at(r), r, &c));
            assert!(r.a().as_rat().is_some());
            let Some([from, to]) = from_to else { return };
            let (f, x, t) = (at(from), at(r), at(to));
            let after = about(&f, &x, &c) == Ordering::Less;
            let before = about(&x, &t, &c) == Ordering::Less;
            match about(&f, &t, &c) {
                Ordering::Less => assert!(after && before),
                Ordering::Greater => assert!(after || before),
                Ordering::Equal => assert!(about(&f, &x, &c) != Ordering::Equal),
            }
        };
        check(None);
        for from in &ends {
            for to in &ends {
                check(Some([from, to]));
            }
        }
    }
}
