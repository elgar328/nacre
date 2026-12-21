//! The curve of a pair: `pair_curve`.

use super::*;
use crate::dot_rat;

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
pub(super) struct Read {
    points: Vec<CurvePoint>,
    branches: Vec<Branch>,
    pieces: Vec<Piece>,
    /// The turns: the ends of arcs where a ruling touches and the curve does not cross itself.
    turns: usize,
}

impl Read {
    pub(super) fn kinds(&self, kind: PointKind) -> Vec<&[NumDef; 3]> {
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

pub(super) fn read(c0: &CylinderRat, c1: &CylinderRat) -> Read {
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
