//! The curve of a pair: `pair_curve`.

use super::*;
use crate::dot_rat;

/// The plane through `c`'s axis and its seam, and the points of the pair on the seam ruling as
/// `plane_cylinder_pair` reads them from it, the lower first.
fn on_the_seam(c0: &CylinderRat, c1: &CylinderRat) -> Vec<[NumDef; 3]> {
    let e1 = crate::off_axis_scaled(&c0.ref_dir(), &c0.dir()).expect("small numbers");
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
    pub(super) points: Vec<CurvePoint>,
    pub(super) arcs: Vec<Arc>,
    pub(super) pieces: Vec<Piece>,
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

    /// (singular, isolated, turns, arcs, pieces, anchors).
    fn counts(&self) -> [usize; 6] {
        [
            self.kinds(PointKind::Singular).len(),
            self.kinds(PointKind::Isolated).len(),
            self.turns,
            self.arcs.len(),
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
    let w: V3<Rat> = core::array::from_fn(|k| &o0[k] - &o1[k]);
    let across = cross(&c0.dir().map(q), &c1.dir().map(q));
    let along = dot(&w, &across);
    let d2 = &along * &along / dot(&across, &across);
    let (r0, r1) = (Q(c0.r2().clone()), Q(c1.r2().clone()));
    let gap = &d2 - &r0 - &r1;
    if !(&gap * &gap).same(&(Q::int(4) * r0 * r1)) {
        return (0, 0);
    }
    match (gap.orient() == Orient::Positive, d2.is_zero()) {
        (true, _) => (0, 1),
        (false, true) => (2, 0),
        (false, false) => (1, 0),
    }
}

pub(super) fn read(c0: &CylinderRat, c1: &CylinderRat) -> Read {
    let PairCurve::Curve {
        points,
        arcs,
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
        assert!(is_on_ruling(&p.at, &p.ruling, c0), "a point off its ruling");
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
    let mut turns = 0;
    for arc in &arcs {
        let Arc::Between(ends) = arc else { continue };
        for end in ends {
            match end {
                ArcEnd::Turn { at, ruling } => {
                    on_both(at);
                    assert!(is_on_ruling(at, ruling, c0), "a turn off its ruling");
                    assert_eq!(touch(at), Orient::Zero, "a turn where no ruling touches");
                    turns += 1;
                }
                ArcEnd::Singular(i) => assert_eq!(points[*i].kind, PointKind::Singular),
            }
        }
    }
    let spans = spans(&arcs, &points, c0);
    let starts: Vec<f64> = spans.iter().flatten().map(|a| a.0).collect();
    assert!(
        starts.windows(2).all(|w| w[0] < w[1]),
        "arcs not numbered from the seam"
    );
    let inside = |theta: f64| {
        spans.iter().any(|arc| match *arc {
            None => true,
            Some((from, to)) if from < to => from < theta && theta < to,
            Some((from, to)) => theta > from || theta < to,
        })
    };
    let near_an_end = |theta: f64| {
        spans.iter().flatten().any(|&(from, to)| {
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
    let at_end = |end: &ArcEnd| match end {
        ArcEnd::Turn { at, .. } => (at.clone(), false),
        ArcEnd::Singular(i) => (points[*i].at.clone(), true),
    };
    let joined =
        |a: &([NumDef; 3], bool), b: &([NumDef; 3], bool)| a.1 == b.1 && same_point(&a.0, &b.0);
    let mut used = vec![[0; 2]; arcs.len()];
    let mut anchors = vec![0; points.len()];
    for piece in &pieces {
        for (b, _) in &piece.branches {
            used[b.arc][usize::from(b.upper)] += 1;
        }
        let first = piece.branches[0].0;
        let singular = |i: usize| {
            assert_eq!(points[i].kind, PointKind::Singular);
            (points[i].at.clone(), true)
        };
        // Where the piece starts and where it ends; `None` where it winds.
        let run: Vec<_> = piece
            .branches
            .iter()
            .filter_map(|&(b, forward)| match &arcs[b.arc] {
                Arc::Round => None,
                Arc::Between([from, to]) if forward => Some([at_end(from), at_end(to)]),
                Arc::Between([from, to]) => Some([at_end(to), at_end(from)]),
            })
            .collect();
        for pair in run.windows(2) {
            assert!(joined(&pair[0][1], &pair[1][0]), "a piece that jumps");
        }
        let ends = run.first().zip(run.last()).map(|(a, b)| (&a[0], &b[1]));
        if ends.is_none() {
            assert_eq!(piece.branches.len(), 1);
        }
        match piece.ends {
            PieceEnds::Open { from, to } => {
                let (start, finish) = ends.expect("two ends");
                assert!(from != to);
                assert!(joined(start, &singular(from)), "a piece's first end");
                assert!(joined(finish, &singular(to)), "a piece's last end");
            }
            PieceEnds::Returns(point) => {
                let (start, finish) = ends.expect("one end twice");
                assert!(joined(start, &singular(point)) && joined(finish, &singular(point)));
            }
            PieceEnds::Closed { anchor, at } => {
                assert!(ends.is_none_or(|(a, b)| joined(a, b) && !a.1), "not closed");
                anchors[anchor] += 1;
                let point = &points[anchor];
                assert_eq!(point.kind, PointKind::Anchor);
                let place = match (at, &arcs[first.arc]) {
                    (AnchorAt::ArcStart, Arc::Between([from, _])) => at_end(from).0,
                    (AnchorAt::ArcEnd, Arc::Between([_, to])) => at_end(to).0,
                    (AnchorAt::Seam, arc) => {
                        // The seam is inside the arc, and the first branch crosses it here.
                        if let Arc::Between(ends) = arc {
                            assert!(ends.iter().all(|e| sector(&at_end(e).0, c0) != 0));
                        }
                        on_the_seam(c0, c1)[usize::from(first.upper)].clone()
                    }
                    (_, Arc::Round) => panic!("a turn on an arc that has none"),
                };
                assert!(same_point(&point.at, &place), "an anchor somewhere else");
                match (sector(&point.at, c0) == 0, &arcs[first.arc]) {
                    // Two pieces that wind have a point of the seam each.
                    (true, Arc::Round) => assert_eq!(at, AnchorAt::Seam),
                    (true, _) => assert!(same_point(&point.at, &on_the_seam(c0, c1)[0])),
                    (false, Arc::Between([from, to])) => {
                        assert_eq!(at, AnchorAt::ArcStart);
                        assert!(follows(&at_end(from).0, &at_end(to).0, c0));
                    }
                    (false, Arc::Round) => panic!("a piece that winds crosses the seam"),
                }
            }
        }
    }
    assert!(used.iter().flatten().all(|n| *n == 1));
    for (point, times) in points.iter().zip(anchors) {
        assert_eq!(times, usize::from(point.kind == PointKind::Anchor));
    }
    Read {
        points,
        arcs,
        pieces,
        turns,
    }
}

/// The arcs as chart angles, from and to; `None` for the whole circle.
pub(super) fn spans(
    arcs: &[Arc],
    points: &[CurvePoint],
    c0: &CylinderRat,
) -> Vec<Option<(f64, f64)>> {
    let at = |end: &ArcEnd| match end {
        ArcEnd::Turn { at, .. } => angle(at, c0),
        ArcEnd::Singular(i) => angle(&points[*i].at, c0),
    };
    arcs.iter()
        .map(|arc| match arc {
            Arc::Round => None,
            Arc::Between([from, to]) => Some((at(from), at(to))),
        })
        .collect()
}

fn branch(arc: usize, upper: bool) -> Branch {
    Branch { arc, upper }
}

fn anchored(piece: &Piece) -> (usize, AnchorAt) {
    match piece.ends {
        PieceEnds::Closed { anchor, at } => (anchor, at),
        ends => panic!("a closed piece: {ends:?}"),
    }
}

fn is_at(p: &[NumDef; 3], want: [NumDef; 3]) -> bool {
    same_point(p, &want)
}

/// **Each way two crossing cylinders meet, by its counts** — singular points, isolated points,
/// turns, arcs, pieces, anchors — in both orders of the pair, with the number of
/// pieces the same either way.
#[test]
fn a_pairs_curve_is_its_points_and_pieces() {
    let x = [1, 0, 0];
    for (name, c0, c1, counts, swapped) in [
        (
            "apart",
            upright(1, x),
            cyl([5, 0, 0], [0, 1, 0], x, 1),
            [0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0],
        ),
        (
            "touching from outside",
            upright(1, x),
            cyl([2, 0, 0], [0, 1, 0], x, 1),
            [0, 1, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0],
        ),
        (
            "partly through",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 1),
            [0, 0, 2, 1, 1, 1],
            [0, 0, 2, 1, 1, 1],
        ),
        (
            "through, the thinner first",
            upright(1, x),
            cyl([0, 0, 0], [1, 0, 0], [0, 1, 0], 4),
            [0, 0, 0, 1, 2, 2],
            [0, 0, 4, 2, 2, 2],
        ),
        (
            "touching from inside, the thinner first",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 4),
            [1, 0, 0, 1, 2, 0],
            [1, 0, 2, 2, 2, 0],
        ),
        (
            "one radius, axes that meet",
            upright(1, x),
            cyl([0, 0, 0], [0, 1, 0], x, 1),
            [2, 0, 0, 2, 4, 0],
            [2, 0, 0, 2, 4, 0],
        ),
        (
            "one radius, a seam turned off the singular points",
            upright(1, [1, 1, 0]),
            cyl([0, 0, 0], [0, 1, 0], [1, 0, 1], 1),
            [2, 0, 0, 2, 4, 0],
            [2, 0, 0, 2, 4, 0],
        ),
        (
            "through, the thicker first with its seam turned",
            upright(4, [1, 2, 0]),
            cyl([0, 0, 0], [1, 0, 0], [0, 1, 1], 1),
            [0, 0, 4, 2, 2, 2],
            [0, 0, 0, 1, 2, 2],
        ),
        (
            "partly through, an axis of another length and a slanted seam",
            cyl([0, 0, 0], [0, 0, 3], [1, 1, 2], 1),
            cyl([1, 1, 0], [2, -2, 0], [0, 0, 1], 1),
            [0, 0, 2, 1, 1, 1],
            [0, 0, 2, 1, 1, 1],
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
        assert_eq!(anchored(&got.pieces[0]), (0, AnchorAt::Seam));
    }
    // Two pieces that wind about the first cylinder: one point of the seam each, the lower
    // piece first.
    let (c0, c1) = (upright(1, x), cyl([0, 0, 0], [1, 0, 0], [0, 1, 0], 4));
    let got = read(&c0, &c1);
    let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
    assert!(anchors.len() == 2 && seam.len() == 2);
    for (k, (a, s)) in anchors.iter().zip(&seam).enumerate() {
        assert!(sector(a, &c0) == 0 && same_point(a, s));
        assert_eq!(anchored(&got.pieces[k]), (k, AnchorAt::Seam));
        assert_eq!(got.pieces[k].branches[0].0.upper, k == 1);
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
    assert_eq!(anchored(&got.pieces[0]), (1, AnchorAt::ArcStart));
    assert_eq!(anchored(&got.pieces[1]), (0, AnchorAt::Seam));
    // The seam is the turn the arc starts at, and the turn it ends at.
    for (centre, seam_starts) in [(1, true), (-1, false)] {
        let (c0, c1) = (upright(1, x), cyl([0, centre, 0], [1, 0, 0], [0, 1, 0], 1));
        let got = read(&c0, &c1);
        let (anchors, seam) = (got.kinds(PointKind::Anchor), on_the_seam(&c0, &c1));
        assert!(anchors.len() == 1 && seam.len() == 1);
        assert!(sector(anchors[0], &c0) == 0 && same_point(anchors[0], &seam[0]));
        assert!(is_at(anchors[0], [int(1), int(0), int(0)]));
        // The arc is the half past the seam, from it, or the other half, back to it.
        let Arc::Between([ArcEnd::Turn { at: from, .. }, ArcEnd::Turn { at: to, .. }]) =
            &got.arcs[0]
        else {
            panic!("two turns");
        };
        let (seam_end, other, at) = if seam_starts {
            (from, to, AnchorAt::ArcStart)
        } else {
            (to, from, AnchorAt::ArcEnd)
        };
        assert_eq!(anchored(&got.pieces[0]), (0, at));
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
        assert_eq!(piece.ends, PieceEnds::Returns(0));
        assert_eq!(piece.branches, vec![(branch(0, k == 1), true)]);
    }
    // The thicker first touches on its seam, with a turn on either side: each piece leaves the
    // point by one branch and comes back by the other.
    let got = read(&upright(4, x), &cyl([1, 0, 0], [0, 1, 0], x, 1));
    assert_eq!(got.counts(), [1, 0, 2, 2, 2, 0]);
    assert!(got.points[0].kind == PointKind::Singular);
    assert!(is_at(&got.points[0].at, [int(2), int(0), int(0)]));
    let run = |arc: usize, forward: bool| {
        vec![(branch(arc, false), forward), (branch(arc, true), !forward)]
    };
    assert_eq!(got.pieces[0].branches, run(0, true));
    assert_eq!(got.pieces[1].branches, run(1, false));
    assert!(got.pieces.iter().all(|p| p.ends == PieceEnds::Returns(0)));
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
    let ends: Vec<PieceEnds> = got.pieces.iter().map(|p| p.ends).collect();
    let open = |from: usize, to: usize| PieceEnds::Open { from, to };
    assert_eq!(ends, [open(0, 1), open(0, 1), open(1, 0), open(1, 0)]);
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

/// **The feet are those of the plane across the first axis through its origin**, read from that
/// plane: as many, in the same order, and the same to a reader — the value, whether it is a
/// rational and the nearest `f64`. The statement is not the same: the plane's has the squared
/// length of the axis in it. The corpus, and rational feet about axes of five lengths.
#[test]
fn a_parallel_pairs_feet_are_those_of_the_plane_through_its_origin() {
    let scaled = |v: [i128; 3], s: Rat| v3(v).map(|x| x.checked_mul(s).expect("small numbers"));
    let mut rows: Vec<(CylinderRat, CylinderRat)> = corpus()
        .into_iter()
        .filter(|c| c.kind == "parallel")
        .map(|c| (c.c0, c.c1))
        .collect();
    // Radius 5 about two axes 6 apart: the feet are 3 along and 4 across, in units of `|s|/n`.
    for (axis, s, t) in [
        ([0, 0, 1], [1, 0, 0], [0, 1, 0]),
        ([0, 0, 3], [1, 0, 0], [0, 1, 0]),
        ([2, 2, 1], [1, -2, 2], [2, -1, -2]),
        ([-4, -4, -2], [1, -2, 2], [2, -1, -2]),
        ([3, 4, 0], [-4, 3, 0], [0, 0, 5]),
    ] {
        for n in [1, 7] {
            let unit = Rat::new(1, n).expect("a rational");
            let across = dot_rat(&scaled(s, unit), &scaled(s, unit)).expect("small numbers");
            let r2 = BigRat::from_rat(across.checked_mul(ri(25)).expect("small numbers"));
            let six = Rat::new(6, n).expect("a rational");
            for seam in [s, t, s.map(|x| -x)] {
                let make = |o: [Rat; 3], f: [i128; 3]| {
                    CylinderRat::new(o, v3(axis), v3(f), r2.clone()).expect("a cylinder")
                };
                rows.push((make(v3([0; 3]), seam), make(scaled(s, six), t)));
            }
        }
    }
    let (mut feet, mut rational, mut restated) = (0, 0, 0);
    for (c0, c1) in &rows {
        let across = crate::plane_coeffs_at_rat(&c0.dir(), &c0.origin()).expect("small numbers");
        let want = meet(&across, c0, c1).expect("points");
        let PairCurve::Lines(got) = pair_curve(c0, c1) else {
            panic!("parallel axes");
        };
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().flatten().zip(want.iter().flatten()) {
            assert_eq!(g.cmp_value(w), Ordering::Equal);
            assert_eq!(g.as_rat(), w.as_rat());
            assert_eq!(g.nearest_f64(), w.nearest_f64());
            rational += usize::from(g.as_rat().is_some());
            restated += usize::from(!g.same_statement(w));
        }
        feet += got.len();
    }
    assert_eq!(feet, 76 + 60);
    assert!(rational >= 180 && restated > 0, "{rational} {restated}");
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
        let arcs = spans(&got.arcs, &got.points, &case.c0);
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

/// **A piece runs along the cross product of the two outward normals, or against it** — against the
/// product in `f64` at the middle of each branch a piece runs through, and at each ruling of a
/// parallel pair, for each axis stated along either direction.
#[test]
fn a_piece_runs_one_way_against_the_two_normals() {
    let turned = |c: &CylinderRat| {
        let less = c
            .dir()
            .map(|d| ri(0).checked_sub(d).expect("small numbers"));
        CylinderRat::new(c.origin(), less, c.ref_dir(), c.r2().clone()).expect("a cylinder")
    };
    let mut seen = [0usize; 4];
    let x = [1, 0, 0];
    let touching = [2, -2].map(|at| (upright(1, x), cyl([at, 0, 0], [0, 0, 1], x, 1)));
    let pairs = corpus().into_iter().map(|case| (case.c0, case.c1));
    for (a, b) in pairs.chain(touching) {
        for (c0, c1) in [
            (a.clone(), b.clone()),
            (b.clone(), a.clone()),
            (turned(&a), b.clone()),
            (a.clone(), turned(&b)),
        ] {
            let pair = Pair::new(&c0, &c1);
            let curve = pair.curve();
            let (o, m, e1, e2) = frame_f64(&c0);
            let (o1, m1, ..) = frame_f64(&c1);
            let r = c0.r2().narrow().expect("a small radius").to_f64().sqrt();
            // The product at a point of both, against the first axis and against the way about it.
            let product = |p: [f64; 3]| {
                let normal = |o: [f64; 3], m: [f64; 3]| {
                    let w: [f64; 3] = core::array::from_fn(|k| p[k] - o[k]);
                    let along = fdot(w, m) / fdot(m, m);
                    core::array::from_fn(|k| w[k] - along * m[k])
                };
                let (n0, n1) = (normal(o, m), normal(o1, m1));
                let t = fcross(n0, n1);
                (fdot(t, m), fdot(t, fcross(m, n0)))
            };
            let n = match &curve {
                PairCurve::OneSurface => {
                    assert_eq!(pair.runs(&curve, 0), None);
                    continue;
                }
                PairCurve::Lines(feet) => {
                    for (i, foot) in feet.iter().enumerate() {
                        let got = pair.runs(&curve, i).expect("a ruling");
                        if feet.len() == 1 {
                            assert_eq!(got, Orient::Zero, "the two normals are on one line");
                            seen[2] += 1;
                            continue;
                        }
                        assert_eq!(got, Orient::from_positive(product(f3(foot)).0 > 0.0));
                        seen[3] += 1;
                    }
                    feet.len()
                }
                PairCurve::Curve {
                    points,
                    arcs,
                    pieces,
                } => {
                    let spans = spans(arcs, points, &c0);
                    for (i, piece) in pieces.iter().enumerate() {
                        let got = pair.runs(&curve, i).expect("a piece");
                        for &(b, along) in &piece.branches {
                            let theta = spans[b.arc].map_or(1.0, |(from, to)| {
                                let past = (to - from).rem_euclid(core::f64::consts::TAU);
                                let whole = past < 1e-9;
                                from + 0.5 * if whole { core::f64::consts::TAU } else { past }
                            });
                            let h = heights_f64(&c0, &c1, theta)[usize::from(b.upper)];
                            let p = core::array::from_fn(|k| {
                                o[k] + r * (theta.cos() * e1[k] + theta.sin() * e2[k]) + h * m[k]
                            });
                            let about = product(p).1 > 0.0;
                            assert_eq!(got, Orient::from_positive(about == along));
                            seen[usize::from(got == Orient::Positive)] += 1;
                        }
                    }
                    pieces.len()
                }
            };
            assert_eq!(pair.runs(&curve, n), None, "no such piece");
        }
    }
    assert!(seen.iter().all(|&n| n > 5), "{seen:?}");
}
