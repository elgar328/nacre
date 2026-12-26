//! One curve and one list of points under two statements.

use super::curve::read;
use super::*;

/// Another statement of `c`'s surface: another point of the axis, the axis at another length and
/// one way or the other, another seam.
fn restated(c: &CylinderRat, k: usize) -> CylinderRat {
    let m = c.dir();
    let (length, seam) = [(-1, [1, 2, 3]), (2, [-3, 1, 1]), (-3, [0, 1, -2])][k % 3];
    let seam = v3(seam);
    let seam = if crate::parallel_rat(&seam, &m) {
        v3([1, 0, 5])
    } else {
        seam
    };
    let origin = crate::vec_add_rat(&c.origin(), &m).expect("small numbers");
    let axis = crate::vec_scale_rat(&m, ri(length)).expect("small numbers");
    CylinderRat::new(origin, axis, seam, c.r2().clone()).expect("a cylinder")
}

/// `c`'s outward normal at a point of it, not a unit one, and its stated axis.
fn normal(p: &[NumDef; 3], c: &CylinderRat) -> ([NumDef; 3], [NumDef; 3]) {
    let m = c.dir().map(NumDef::from);
    let w = sub3(p, &c.origin());
    let (mm, along) = (dot_n(&m, &m), dot_n(&w, &m));
    let n = core::array::from_fn(|k| w[k].mul(&mm).sub(&m[k].mul(&along)));
    (n, m)
}

/// Does `tangent` at `p` run the way a branch run `forward` does — right-handed about `c`'s axis?
fn runs(p: &[NumDef; 3], c: &CylinderRat, tangent: &[NumDef; 3], forward: bool) -> bool {
    let (n, m) = normal(p, c);
    let sign = dot_n(tangent, &cross_n(&m, &n)).sign();
    assert_ne!(sign, Orient::Zero, "a sample where the curve turns");
    (sign == Orient::Positive) == forward
}

/// Every piece and every point of `from`'s reading against the one it is in `to`'s, by points of
/// the curve and by the tangent there: the piece has the point, and the two run it one way or not
/// as said. Read back again, each piece and point is itself.
fn check(from: [&CylinderRat; 2], to: [&CylinderRat; 2]) -> Restated {
    let got = restate(from, to).expect("the same two surfaces");
    let (here, there) = (read(from[0], from[1]), read(to[0], to[1]));
    let (pair, pair_to) = (Pair::new(from[0], from[1]), Pair::new(to[0], to[1]));
    assert_eq!(got.pieces.len(), here.pieces.len());
    let mut hit = vec![0; there.pieces.len()];
    for (piece, &(index, same_way)) in here.pieces.iter().zip(&got.pieces) {
        hit[index] += 1;
        let other = &there.pieces[index];
        for &(branch, forward) in &piece.branches {
            // Past the ruling the answer itself was read from.
            let ends = here.arcs[branch.arc].ends(&here.points);
            let read_from = pair.frame.ruling_between(ends);
            let end = ends.map_or(&read_from, |[_, to]| to);
            // Off the other reading's turns, which are on no branch's inside: a curve has few.
            let mut ruling = pair.frame.ruling_between(Some([&read_from, end]));
            let (p, at, z) = loop {
                let heights = pair.heights(&ruling).expect("the axes cross");
                assert_eq!(heights.len(), 2);
                let p = pair
                    .frame
                    .point(&ruling, &heights[usize::from(branch.upper)]);
                let (at, z) = pair_to.frame.ruling_of(&p);
                if pair_to.steepness(&at, &z).sign() != Orient::Zero {
                    break (p, at, z);
                }
                ruling = pair.frame.ruling_between(Some([&ruling, end]));
            };
            let on = |&&(b, _): &&(Branch, bool)| {
                let inside = match there.arcs[b.arc].ends(&there.points) {
                    None => true,
                    Some([from, to]) => {
                        let after = from.about_seam(&at) == Ordering::Less;
                        let before = at.about_seam(to) == Ordering::Less;
                        match from.about_seam(to) {
                            Ordering::Less => after && before,
                            _ => after || before,
                        }
                    }
                };
                let heights = pair_to.heights(&at).expect("the axes cross");
                inside && heights[usize::from(b.upper)].cmp_value(&z) == Ordering::Equal
            };
            let (_, forward_to) = *other.branches.iter().find(on).expect("the piece's point");
            let tangent = cross_n(&normal(&p, from[0]).0, &normal(&p, from[1]).0);
            let along = runs(&p, from[0], &tangent, forward);
            assert_eq!(runs(&p, to[0], &tangent, forward_to) == along, same_way);
        }
    }
    assert!(hit.iter().all(|n| *n == 1), "two pieces for one");
    assert_eq!(got.points.len(), here.points.len());
    for (point, index) in here.points.iter().zip(&got.points) {
        assert_eq!(index.is_none(), point.kind == PointKind::Anchor);
        let Some(index) = index else { continue };
        assert_eq!(there.points[*index].kind, point.kind);
        assert!(same_point(&there.points[*index].at, &point.at));
    }
    let back = restate(to, from).expect("the same two surfaces");
    for (k, &(index, same_way)) in got.pieces.iter().enumerate() {
        assert_eq!(back.pieces[index], (k, same_way));
    }
    got
}

/// Each way two crossing cylinders meet, in five statements each.
#[test]
fn a_curve_is_found_in_every_statement_of_it() {
    let x = [1, 0, 0];
    let (mut turned, mut unlike) = (0, 0);
    for (name, c0, c1, pieces) in [
        ("apart", upright(1, x), cyl([5, 0, 0], [0, 1, 0], x, 1), 0),
        (
            "isolated",
            upright(1, x),
            cyl([2, 0, 0], [0, 1, 0], x, 1),
            0,
        ),
        (
            "partly through",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 1),
            1,
        ),
        (
            "through",
            upright(1, x),
            cyl([0; 3], [1, 0, 0], [0, 1, 0], 4),
            2,
        ),
        (
            "through, thicker",
            upright(4, x),
            cyl([0; 3], [1, 0, 0], [0, 1, 0], 1),
            2,
        ),
        (
            "one singular point",
            upright(1, x),
            cyl([1, 0, 0], [0, 1, 0], x, 4),
            2,
        ),
        (
            "on the seam",
            upright(4, x),
            cyl([1, 0, 0], [0, 1, 0], x, 1),
            2,
        ),
        (
            "two singular points",
            upright(1, [1, 1, 0]),
            cyl([0; 3], [0, 1, 0], [1, 0, 1], 1),
            4,
        ),
    ] {
        for k in 0..3 {
            let (a, b) = (restated(&c0, k), restated(&c1, k + 1));
            for to in [[&c0, &c1], [&c1, &c0], [&a, &b], [&b, &a], [&a, &c1]] {
                let got = check([&c0, &c1], to);
                assert_eq!(got.pieces.len(), pieces, "{name}");
                let (here, there) = (read(&c0, &c1), read(to[0], to[1]));
                for (piece, &(index, same_way)) in here.pieces.iter().zip(&got.pieces) {
                    turned += usize::from(!same_way);
                    unlike += usize::from(piece.branches[0].1 != there.pieces[index].branches[0].1);
                }
            }
        }
        let itself = restate([&c0, &c1], [&c0, &c1]).expect("the same two surfaces");
        assert!(
            itself
                .pieces
                .iter()
                .enumerate()
                .all(|(k, p)| *p == (k, true))
        );
    }
    assert!(turned > 0 && unlike > 0, "{turned} {unlike}");
}

/// **A point of the curve that is a turn of the other reading**: the ruling halfway along this
/// piece meets it where the other cylinder's rulings touch it.
#[test]
fn a_curve_is_found_past_a_turn_of_the_other_statement() {
    let c0 = cyl([0, 0, 0], [1, -1, -1], [1, -2, -2], 2);
    let c1 = cyl([1, 2, 0], [2, -2, 0], [0, 0, -1], 1);
    let (a, b) = (restated(&c0, 0), restated(&c1, 0));
    assert_eq!(check([&c0, &c1], [&b, &a]).pieces.len(), 1);
}

/// The model's corpus, each row in five statements: the other order, and either or both of the
/// cylinders stated another way.
#[test]
fn the_models_corpus_is_found_in_other_statements() {
    let (mut pieces, mut parallel) = (0, 0);
    for (n, case) in corpus().iter().enumerate() {
        let (c0, c1) = (&case.c0, &case.c1);
        if case.kind == "parallel" {
            parallel += rulings_found([c0, c1], n);
            continue;
        }
        let (a, b) = (restated(c0, n), restated(c1, n / 3));
        for to in [[&a, &b], [&b, &a], [c1, c0], [&a, c1], [&b, c0]] {
            pieces += check([c0, c1], to).pieces.len();
        }
    }
    assert!(pieces > 1500, "{pieces}");
    assert!(parallel > 20, "{parallel}");
}

/// **A ruling two parallel cylinders share is found in the other statements by its place**: a point of
/// it stands on the foot's ruling there, and one further along it is further along there or less, as
/// the way it runs says. How many were asked.
fn rulings_found(from: [&CylinderRat; 2], n: usize) -> usize {
    let feet = |[a, b]: [&CylinderRat; 2]| match pair_curve(a, b) {
        PairCurve::Lines(feet) => feet,
        _ => Vec::new(),
    };
    let here = feet(from);
    let (frame, one) = (Frame::new(from[0]), NumDef::from(Rat::from_int(1)));
    let mut asked = 0;
    for k in 0..6 {
        let (a, b) = (restated(from[0], n + k), restated(from[1], n / 3 + k));
        for to in [[&a, &b], [&b, &a], [from[1], from[0]]] {
            let got = restate(from, to).expect("the same two surfaces");
            assert_eq!((got.pieces.len(), got.points.len()), (here.len(), 0));
            let there = feet(to);
            let frame_to = Frame::new(to[0]);
            for (foot, &(k, same_way)) in here.iter().zip(&got.pieces) {
                let (ruling, z) = frame.ruling_of(foot);
                let up = frame.point(&ruling, &z.add(&one));
                let (at, low) = frame_to.ruling_of(foot);
                let high = frame_to.ruling_of(&up).1;
                let of = frame_to.ruling_of(&there[k]).0;
                assert!(at.about_seam(&of).is_eq(), "row {n}");
                assert_eq!(high.cmp_value(&low).is_gt(), same_way, "row {n}");
                asked += 1;
            }
        }
    }
    asked
}

/// Two pairs that are not the same two surfaces, and a pair that shares no curve.
#[test]
fn a_curve_is_not_found_in_another_pair() {
    let x = [1, 0, 0];
    let (c0, c1) = (upright(4, x), cyl([0; 3], [1, 0, 0], [0, 1, 0], 1));
    let thinner = cyl([0; 3], [1, 0, 0], [0, 1, 0], 2);
    // One radius or one axis, each place in either order, or one of the two surfaces twice.
    for to in [
        [&upright(5, x), &c1],
        [&c1, &upright(5, x)],
        [&c0, &thinner],
        [&thinner, &c0],
        [&cyl([1, 0, 0], [0, 0, 1], x, 4), &c1],
        [&c0, &c0],
        [&c1, &c1],
    ] {
        assert_eq!(restate([&c0, &c1], to), None);
    }
    let again = restated(&c0, 1);
    assert_eq!(restate([&c0, &again], [&again, &c0]), None);
}

/// **A list of points takes the places [`plane_cylinder_pair`] gives it on another cylinder** or
/// in another statement: every row of the corpus in three statements, and the feet of a parallel
/// pair's rulings on its other cylinder.
#[test]
fn points_take_their_places_on_another_statement() {
    let (mut moved, mut asked) = (0, 0);
    for (n, case) in corpus().iter().enumerate() {
        let list =
            |c0: &CylinderRat, c1: &CylinderRat| match plane_cylinder_pair(&case.plane, c0, c1) {
                PairMeet::Points(points) => points,
                PairMeet::Curve => Vec::new(),
            };
        let points = list(&case.c0, &case.c1);
        let (a, b) = (restated(&case.c0, n), restated(&case.c1, n));
        for (c0, c1) in [(&case.c1, &case.c0), (&a, &b), (&b, &a)] {
            let there = list(c0, c1);
            let ranks = chart_ranks(c0, &points);
            assert_eq!(ranks.len(), there.len());
            for (i, &rank) in ranks.iter().enumerate() {
                assert!(same_point(&points[i], &there[rank]), "row {n}");
                moved += usize::from(i != rank);
                asked += 1;
            }
        }
        let feet = |c0: &CylinderRat, c1: &CylinderRat| match pair_curve(c0, c1) {
            PairCurve::Lines(feet) => feet,
            _ => Vec::new(),
        };
        let (here, there) = (feet(&case.c0, &case.c1), feet(&case.c1, &case.c0));
        let slid: Vec<_> = here.iter().map(|p| foot(p, &case.c1)).collect();
        for (p, rank) in slid.iter().zip(chart_ranks(&case.c1, &here)) {
            assert!(same_point(p, &there[rank]), "row {n}, a ruling's foot");
        }
    }
    assert!(asked > 2000 && moved > 500, "{asked} asked, {moved} moved");
}

/// **Heights no reading tells apart are ranked by their values**: points of one ruling `2⁻⁸⁰`
/// apart, on either side of `z = 1`.
#[test]
fn heights_too_near_to_read_are_ranked_exactly() {
    let step = Rat::new(1, 1 << 80).expect("a rational");
    let point = |k: i128| {
        let z = int(1).add(&NumDef::from(step).mul(&int(k)));
        [int(2), int(0), z]
    };
    let points = [2, -1, 1, 0].map(point);
    let near = NumDef::hp_all(&points.each_ref().map(|p| p[2].clone()), 32).expect("leaves");
    assert!(
        near[0].sub(&near[1], 64).sign().is_none(),
        "the readings tell the heights apart"
    );
    assert_eq!(chart_ranks(&upright(4, [1, 0, 0]), &points), [3, 0, 2, 1]);
    let down = cyl([0, 0, 0], [0, 0, -1], [1, 0, 0], 4);
    assert_eq!(chart_ranks(&down, &points), [0, 3, 1, 2]);
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config {
        cases: 48,
        failure_persistence: Some(Box::new(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions"),
        )),
        ..proptest::test_runner::Config::default()
    })]

    /// Two cylinders at random, small integers, in another statement and the other order.
    #[test]
    fn a_random_curve_is_found_in_another_statement(
        o in proptest::array::uniform3(-2i128..3), d in proptest::array::uniform3(-2i128..3),
        f in proptest::array::uniform3(-2i128..3), r in 1i128..5,
        o1 in proptest::array::uniform3(-2i128..3), d1 in proptest::array::uniform3(-2i128..3),
        f1 in proptest::array::uniform3(-2i128..3), r1 in 1i128..5,
        k in 0usize..9, exchanged in proptest::bool::ANY,
    ) {
        let make = |o: [i128; 3], d: [i128; 3], f: [i128; 3], r: i128| {
            CylinderRat::new(v3(o), v3(d), v3(f), BigRat::from_rat(ri(r)))
        };
        let (Some(c0), Some(c1)) = (make(o, d, f, r), make(o1, d1, f1, r1)) else {
            return Err(proptest::test_runner::TestCaseError::reject("no cylinder"));
        };
        proptest::prop_assume!(!crate::parallel_rat(&c0.dir(), &c1.dir()));
        let (a, b) = (restated(&c0, k), restated(&c1, k / 3));
        check([&c0, &c1], if exchanged { [&b, &a] } else { [&a, &b] });
    }
}

/// **A point two pieces name differently has no answer**: one piece of the other reading said to run
/// between the two singular points the other way.
#[test]
fn a_point_two_pieces_name_differently_is_not_restated() {
    let (c0, c1) = (upright(1, [1, 0, 0]), cyl([0; 3], [0, 1, 0], [1, 0, 0], 1));
    let (here, there) = (Pair::new(&c0, &c1), Pair::new(&c1, &c0));
    let (curve, mut other) = (here.curve(), there.curve());
    assert!(exchanged((&here, &curve), (&there, &other)).is_some());
    let PairCurve::Curve { pieces, .. } = &mut other else {
        panic!("a curve")
    };
    let PieceEnds::Open { from, to } = pieces[0].ends else {
        panic!("a piece between the two points")
    };
    pieces[0].ends = PieceEnds::Open { from: to, to: from };
    assert_eq!(exchanged((&here, &curve), (&there, &other)), None);
}
