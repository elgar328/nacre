//! **A pair of cylinders, stated in numbers that hold an angle** — the questions of
//! [`crate::scalar::turned`], asked of what two and three cylinders share.

use super::*;
use crate::quad::Toward;
use crate::scalar::normal;
use crate::scalar::turned::{
    Answers, Draw, Matrix, Turn, about, apart, ask, asked, beside, cylinder, degrees, doors,
    leaves, listening, n, near, near_cylinder, r, same_point, say, second_cylinders, stated,
    thirty, twice, upright,
};
use std::collections::BTreeSet;

/// Three cylinders and three planes.
#[derive(Clone)]
struct Scene<N: Num> {
    cylinders: [Cylinder<N>; 3],
    planes: [[N; 4]; 3],
}

impl Scene<Rat> {
    fn stated(&self) -> Scene<NumDef> {
        Scene {
            cylinders: self.cylinders.each_ref().map(stated),
            planes: self.planes.map(leaves),
        }
    }
}

impl Scene<NumDef> {
    fn turned(&self, t: &Turn) -> Self {
        Scene {
            cylinders: self.cylinders.each_ref().map(|c| t.cylinder(c)),
            planes: self.planes.each_ref().map(|p| t.plane(p)),
        }
    }
    /// The scene beside this one in rationals.
    fn near(&self, up: bool, bits: i32) -> Self {
        let plane = |p: &[NumDef; 4]| p.each_ref().map(|x| near(x, up, bits));
        Scene {
            cylinders: self
                .cylinders
                .each_ref()
                .map(|c| near_cylinder(c, up, bits)),
            planes: self.planes.each_ref().map(plane),
        }
    }
}

/// A ruling a reading chose: `a`, a rational, and which half it is in.
type Chosen = (NumDef, bool);

/// What a reading says, and the rulings it chose.
///
/// Where a ruling between two is asked for, which one is the kernel's to choose and the kind of
/// number shows in it. So the choice is checked for what it promises, and what is asked over it is
/// asked over the rulings `given`: the ones another reading of the same arrangement chose.
fn read<N: Num>(
    s: &Scene<N>,
    [first, second, third]: [usize; 3],
    given: Option<&[Chosen]>,
) -> (Answers, Vec<Chosen>) {
    let to = &mut Answers::default();
    let mut chosen = vec![];
    let [c0, c1, c2] = [first, second, third].map(|k| &s.cylinders[k]);
    let pair = ask!(Pair::new(c0, c1));
    let curve = ask!(Pair::curve(&pair));
    let (back, other) = (Pair::new(c1, c0), Pair::new(c0, c2));
    let back_curve = back.curve();
    say!(to.word: restate([c0, c1], [c1, c0]));
    say!(to.word: exchanged((&pair, &curve), (&back, &back_curve)));
    to.word("the shape", shape(&curve));
    to.word("the shape again", shape(&ask!(pair_curve(c0, c1))));
    match &curve {
        PairCurve::OneSurface => {}
        PairCurve::Lines(feet) => {
            for (k, foot) in feet.iter().enumerate() {
                asked("Pair::runs, a line");
                say!(to.word: Pair::runs(&pair, &curve, k));
                to.point("a line's foot", Some(foot.clone()));
            }
        }
        PairCurve::Curve {
            points,
            arcs,
            pieces,
        } => {
            for p in points {
                to.point("a vertex", Some(p.at.clone()));
                on_ruling(s, &pair, &other, &p.ruling, to);
            }
            for k in 0..pieces.len() {
                asked("Pair::runs, a curve");
                say!(to.word: Pair::runs(&pair, &curve, k));
                let places: Vec<_> = points
                    .iter()
                    .map(|p| {
                        let place = ask!(PairCurve::place(&curve, &pair, k, &p.at));
                        let known = ask!(PairCurve::place_on_curve(&curve, &pair, k, &p.at));
                        let said = [&place, &known]
                            .map(|x| x.as_ref().map(|x| (x.piece, x.branch, x.kind)));
                        assert_eq!(said[0], said[1], "one answer, asked or known");
                        place
                    })
                    .collect();
                for x in &places {
                    let place = x.as_ref().map(|x| (x.piece, x.branch, x.kind));
                    to.word("a vertex's place", place);
                }
                for x in places.iter().flatten() {
                    for y in places.iter().flatten() {
                        to.word("order", x.order(y));
                        to.word("stretch", curve.stretch(x, y));
                    }
                }
            }
            for arc in arcs {
                let ends = arc.ends(points);
                let frame = ask!(Pair::frame(&pair));
                assert!(*frame == ask!(Frame::new(c0)));
                chosen.push(between(frame, ends, c0, to));
                let (a, upper) = given.unwrap_or(&chosen)[chosen.len() - 1].clone();
                let at = over(frame, a, upper);
                to.dir("a wall", wall(frame, &at));
                on_ruling(s, &pair, &other, &at, to);
            }
        }
    }
    for p in &s.planes {
        match ask!(plane_cylinder_pair(p, c0, c1)) {
            PairMeet::Curve => to.word("a plane's meet", "a curve"),
            PairMeet::Points(at) => {
                say!(to.word: chart_ranks(c0, &at));
                for x in at {
                    let (ruling, z) = ask!(Frame::ruling_of(&pair.frame, &x));
                    assert!(same_point(
                        &x,
                        &ask!(Frame::point(&pair.frame, &ruling, &z))
                    ));
                    for upper in [false, true] {
                        say!(to.word: Pair::section_beside_branch(&pair, p, upper, &ruling, Toward::At));
                        say!(to.word: Pair::height_beside_branch(&pair, &z, upper, &ruling));
                    }
                    to.value("a height", Some(z));
                    to.point("a plane's meet", Some(x));
                }
            }
        }
    }
    (core::mem::take(to), chosen)
}

fn shape(curve: &PairCurve) -> String {
    match curve {
        PairCurve::OneSurface => "one surface".into(),
        PairCurve::Lines(feet) => format!("{} lines", feet.len()),
        PairCurve::Curve {
            points,
            arcs,
            pieces,
        } => {
            let kinds: Vec<_> = points.iter().map(|p| p.kind).collect();
            let pieces: Vec<_> = pieces.iter().map(|p| (&p.branches, p.ends)).collect();
            format!("{kinds:?}, {} arcs, {pieces:?}", arcs.len())
        }
    }
}

/// The ruling at a rational `a`, in the upper half or the lower.
fn over<N: Num>(frame: &Frame<N>, a: NumDef, upper: bool) -> Ruling {
    let left = as_def(&frame.r2).sub(&as_def(&frame.ee1).mul(&a).mul(&a));
    let b = (left.div(&as_def(&frame.ee2)))
        .and_then(|b2| b2.sqrt())
        .expect("inside the rim");
    Ruling::new(a, if upper { b } else { b.neg() })
}

/// The ruling the frame chooses between two: a ruling of the cylinder, between them, over a
/// rational `a`.
fn between<N: Num>(
    frame: &Frame<N>,
    ends: Option<[&Ruling; 2]>,
    c: &Cylinder<N>,
    to: &mut Answers,
) -> Chosen {
    asked(
        [
            "Frame::ruling_between, all round",
            "Frame::ruling_between, two ends",
        ][ends.is_some() as usize],
    );
    let at = ask!(Frame::ruling_between(frame, ends));
    assert!(at.a().as_rat().is_some(), "a rational `a`");
    let on = frame.point(&at, &int(0));
    let c = Cylinder::stated_in(
        c.origin().map(|x| x.stated()),
        c.dir().map(|x| x.stated()),
        c.ref_dir().map(|x| x.stated()),
        Field::stated(c.r2()),
    )
    .expect("the same cylinder");
    let side = crate::quad::cylinder_radial_side(&on, &c.origin(), &c.dir(), c.r2());
    assert_eq!(side, Orient::Zero, "a ruling of the cylinder");
    if let Some([from, till]) = ends {
        let [past, short, whole] = [(from, &at), (&at, till), (from, till)]
            .map(|(x, y)| x.about_seam(y) == Ordering::Less);
        // Round past the seam where the far end is not after the near one.
        assert!(if whole { past && short } else { past || short }, "between");
    }
    to.word("a wall there", ask!(Frame::wall_of(frame, &at)).is_some());
    let upper = at.b().sign() == Orient::Positive;
    (at.a().clone(), upper)
}

/// The normal of the wall over a ruling, checked to hold it.
fn wall<N: Num>(frame: &Frame<N>, at: &Ruling) -> Option<[N; 3]> {
    let wall = ask!(Frame::wall_of(frame, at))?;
    let stated = wall.each_ref().map(|x| x.stated());
    for z in [0, 1] {
        let side = crate::scalar::point_side(&stated, &frame.point(at, &int(z)));
        assert_eq!(side, Orient::Zero, "the wall holds the ruling");
    }
    Some(normal(&wall).clone())
}

/// What is asked over one ruling of the first cylinder.
fn on_ruling<N: Num>(s: &Scene<N>, pair: &Pair<N>, other: &Pair<N>, at: &Ruling, to: &mut Answers) {
    for p in &s.planes {
        say!(to.value: Frame::height_of(&pair.frame, p, at));
        for upper in [false, true] {
            for toward in [Toward::Before, Toward::At, Toward::After] {
                asked(format!("Pair::section_beside_branch, {toward:?}"));
                say!(to.word: Pair::section_beside_branch(pair, p, upper, at, toward));
            }
        }
    }
    for upper in [false, true] {
        for theirs in [false, true] {
            say!(to.word: Pair::branch_beside_branch(pair, upper, other, theirs, at));
        }
        let z = ask!(Pair::height_on(pair, upper, at));
        if let Some(z) = &z {
            say!(to.word: Pair::height_beside_branch(pair, z, !upper, at));
        }
        to.value("a branch's height", z);
        say!(to.point: Pair::point_on(pair, upper, at));
    }
}

fn three<N: Num>(s: &Scene<N>, to: &mut Answers) {
    let [a, b, c] = &s.cylinders;
    let shared = ask!(triple_points(b, a, c));
    to.word("three cylinders' points", shared.as_ref().map(Vec::len));
    for p in shared.into_iter().flatten() {
        to.point("a point of three", Some(p));
    }
}

/// Whether an arrangement and its image under a turn answer alike.
type Hold = fn(&Turn, &Scene<NumDef>, &Scene<NumDef>, &str);

fn hold(turn: &Turn, s: &Scene<NumDef>, image: &Scene<NumDef>, name: &str) {
    for order in [[1, 0, 2], [0, 1, 2]] {
        let (want, chosen) = read(s, order, None);
        want.hold_under(turn, &read(image, order, Some(&chosen)).0, name);
    }
}

/// [`hold()`] for the points three cylinders share.
fn hold_three(turn: &Turn, s: &Scene<NumDef>, image: &Scene<NumDef>, name: &str) {
    let mut said = [s, image].map(|s| {
        let mut to = Answers::default();
        three(s, &mut to);
        to
    });
    let [want, got] = &mut said;
    want.hold_under(turn, got, name);
}

/// Pairs at a tie and `e` off it, a third cylinder across both.
fn built(e: Rat) -> Vec<(String, Scene<Rat>)> {
    let third = cylinder([1, 1, 2].map(ri), [1, 0, 0], [0, 1, 0], 9).expect("a cylinder");
    let against = Rat::from_int(-6).checked_sub(e).expect("narrow");
    let planes = [
        [ri(1), ri(0), ri(0), against],
        [0, 1, 0, -2].map(ri),
        [1, 1, 2, -8].map(ri),
    ];
    (second_cylinders(e).into_iter())
        .map(|(name, second)| {
            let cylinders = [upright(), second, third.clone()];
            (
                format!("{name}, off by {:.0e}", e.to_f64()),
                Scene { cylinders, planes },
            )
        })
        .collect()
}

/// Everything but one cylinder turned about that cylinder's axis, as in
/// [`crate::scalar::turned`]: that cylinder is the same surface, its seam alone turned.
fn about_one_axis(ways: &[(NumDef, NumDef)], nudges: &[u32], hold: Hold) {
    let turn = Turn::new(
        ways.iter().map(|w| about(2, w)).collect(),
        leaves(upright().origin()),
    );
    for (name, s) in beside(nudges).into_iter().flat_map(built) {
        let s = s.stated();
        let mut image = s.turned(&turn);
        image.cylinders[0] = turn.seam_of(&s.cylinders[0]);
        hold(&turn, &s, &image, &name);
    }
}

#[test]
fn about_one_axis_by_30_degrees() {
    about_one_axis(&[degrees(30, 1)], &[20], hold);
}

#[test]
fn three_cylinders_about_one_axis_by_30_degrees() {
    about_one_axis(&[degrees(30, 1)], &[6], hold_three);
}

#[test]
fn about_one_axis_by_30_degrees_spelled_three_ways() {
    about_one_axis(&thirty(), &[], hold);
}

#[test]
fn about_one_axis_by_12_3_degrees() {
    about_one_axis(&[degrees(123, 10)], &[], hold);
}

#[test]
fn about_one_axis_by_37_1234_degrees() {
    about_one_axis(&[degrees(371_234, 10_000)], &[], hold);
}

const SEED: u64 = 0x9e37_79b9_7f4a_7c15;

/// A pair whose axes are parallel about one time in three, and three planes.
fn drawn(draw: &mut Draw) -> Scene<Rat> {
    let dir = draw.vector(1);
    let second = (draw.int(1) == 0).then_some(dir);
    Scene {
        cylinders: [Some(dir), second, None].map(|dir| draw.cylinder(dir, 1)),
        planes: [(); 3].map(|()| {
            let [a, b, c] = draw.vector(2);
            [a, b, c, draw.int(3)].map(ri)
        }),
    }
}

/// Everything turned, about axes of no cylinder.
fn as_a_whole(way: Matrix, seed: u64, rows: usize, hold: Hold) {
    let turn = Turn::new(vec![way], leaves([r(1, 3), r(-7, 2), r(5, 1)]));
    let mut draw = Draw(seed);
    for k in 0..rows {
        let s = drawn(&mut draw).stated();
        let (image, name) = (s.turned(&turn), format!("drawn {k}"));
        hold(&turn, &s, &image, &name);
    }
}

/// The rational arrangement and the same numbers as statements.
#[test]
fn a_statement_with_no_angle_answers_as_the_rational() {
    let still = Turn::new(vec![about(2, &(n(1), n(0)))], [n(0), n(0), n(0)]);
    let mut draw = Draw(SEED);
    let rows = (0..20).map(|k| (format!("drawn {k}"), drawn(&mut draw)));
    for (name, s) in rows.chain(built(ri(0))) {
        let (want, chosen) = read(&s, [0, 1, 2], None);
        want.hold_under(
            &still,
            &read(&s.stated(), [0, 1, 2], Some(&chosen)).0,
            &name,
        );
    }
}

#[test]
fn as_a_whole_by_30_degrees() {
    as_a_whole(about(1, &degrees(30, 1)), SEED, 12, hold);
}

#[test]
fn three_cylinders_as_a_whole_by_30_degrees() {
    as_a_whole(about(1, &degrees(30, 1)), SEED, 12, hold_three);
}

#[test]
fn as_a_whole_by_12_3_degrees() {
    as_a_whole(about(1, &degrees(123, 10)), SEED, 6, hold);
}

#[test]
fn as_a_whole_by_30_and_45_degrees() {
    as_a_whole(twice(&degrees(30, 1), &degrees(45, 1)), SEED, 5, hold);
}

/// **The first cylinder left where it is, the others turned about an axis of none of them**: the
/// witness is two rational arrangements beside it, so an arrangement is drawn again until it stands
/// [`apart`] from a tie.
fn mixed_scene(way: &Matrix, draw: &mut Draw, m: i128) -> Scene<NumDef> {
    let turn = Turn::new(vec![way.clone()], leaves([r(1, 3), r(-7, 2), r(5, 1)]));
    loop {
        let mut s = Scene {
            cylinders: [(); 3].map(|()| draw.cylinder(None, m)),
            planes: [(); 3].map(|()| {
                let [a, b, c] = draw.vector(5).map(ri);
                [a, b, c, r(draw.int(12) * 7 + 1, 7)]
            }),
        }
        .stated();
        for k in [1, 2] {
            s.cylinders[k] = turn.cylinder(&s.cylinders[k]);
            s.planes[k] = turn.plane(&s.planes[k]);
        }
        if apart(&s.planes, &s.cylinders, &[]) {
            return s;
        }
    }
}

fn mixed(way: &Matrix, seed: u64, rows: usize) -> usize {
    let mut draw = Draw(seed);
    let mut held = 0;
    for k in 0..rows {
        let s = mixed_scene(way, &mut draw, 3);
        let beside = [false, true].map(|up| s.near(up, 60));
        for order in [[1, 0, 2], [0, 1, 2]] {
            let (exact, chosen) = read(&s, order, None);
            let near = beside.each_ref().map(|s| read(s, order, Some(&chosen)).0);
            held += exact.hold_near(near.each_ref(), &format!("drawn {k}"));
        }
    }
    held
}

/// [`mixed`] for the points three cylinders share, and how many there were. The numbers beside are
/// short: the resultant multiplies their lengths.
fn mixed_threes(way: &Matrix, seed: u64, rows: usize) -> usize {
    let mut draw = Draw(seed);
    let mut points = 0;
    for k in 0..rows {
        let s = mixed_scene(way, &mut draw, 1);
        let [exact, a, b] = [s.clone(), s.near(false, 30), s.near(true, 30)].map(|s| {
            let mut to = Answers::default();
            three(&s, &mut to);
            to
        });
        assert_eq!(
            exact.hold_near([&a, &b], &format!("drawn {k}")),
            1,
            "the count"
        );
        points += exact.len() - 1;
    }
    points
}

#[test]
fn mixed_by_30_degrees() {
    let held = mixed(&about(1, &degrees(30, 1)), SEED, 3);
    assert!(held > 300, "{held}");
}

#[test]
fn mixed_by_30_and_45_degrees() {
    let held = mixed(&twice(&degrees(30, 1), &degrees(45, 1)), SEED, 2);
    assert!(held > 200, "{held}");
}

#[test]
fn three_cylinders_mixed_by_30_degrees() {
    let points = mixed_threes(&about(1, &degrees(30, 1)), SEED, 4);
    assert!(points > 3, "{points}");
}

/// The same questions of other arrangements: `SEED` draws them, `ROWS` of each kind, `ANGLE` is
/// the turn in hundredths of a degree, and `THREES` asks what three cylinders share instead.
#[test]
#[ignore = "a sample as long as it is asked to be"]
fn measure_a_turned_sample() {
    let read_env = |k: &str, or: u64| std::env::var(k).map_or(or, |v| v.parse().expect("a number"));
    let (seed, rows) = (read_env("SEED", 1), read_env("ROWS", 4) as usize);
    let by = degrees(read_env("ANGLE", 1230) as i128, 100);
    let seed = seed.wrapping_mul(SEED) | 1;
    for way in [about(1, &by), about(0, &by)] {
        if read_env("THREES", 0) == 1 {
            as_a_whole(way.clone(), seed, rows, hold_three);
            println!("{} points of three", mixed_threes(&way, seed, rows));
        } else {
            as_a_whole(way.clone(), seed, rows, hold);
            println!("{} words held", mixed(&way, seed, rows));
        }
    }
}

/// Turned cylinders and planes through one point of a cylinder left still: every question asked
/// of that point is at a tie, and no rational arrangement has it.
#[test]
fn a_point_of_a_still_cylinder_and_turned_ones() {
    let way = about(1, &degrees(30, 1));
    let turn = Turn::new(vec![way], [n(0), n(0), n(0)]);
    let (a, q) = (stated(&upright()), [4, 6, 3].map(n));
    let through = |v: [i128; 3], turned: bool| {
        let v = v.map(n);
        let v = if turned { turn.dir(&v) } else { v };
        crate::scalar::plane_coeffs_at(&v, &q).expect("any width")
    };
    // `arm` leads square to the axis from it to the point.
    let rod = |axis: [i128; 3], arm: [i128; 3], r2: i128| {
        let arm = turn.dir(&arm.map(n));
        let o = crate::scalar::vec_sub(&q, &arm).expect("any width");
        Cylinder::stated_in(o, turn.dir(&axis.map(n)), arm, n(r2)).expect("a cylinder")
    };
    let (b, c) = (rod([2, -2, 1], [1, 2, 2], 9), rod([0, 3, 4], [2, 0, 0], 4));
    let holds = |at: &[[NumDef; 3]]| at.iter().filter(|x| same_point(x, &q)).count();
    for plane in [through([1, 2, 2], true), through([1, 1, 3], false)] {
        for (c0, c1) in [(&a, &b), (&b, &a), (&c, &a)] {
            let PairMeet::Points(at) = plane_cylinder_pair(&plane, c0, c1) else {
                panic!("a plane of no curve");
            };
            assert_eq!(holds(&at), 1);
            let pair = Pair::new(c0, c1);
            let (ruling, z) = pair.frame().ruling_of(&q);
            let on = [false, true].map(|upper| pair.height_beside_branch(&z, upper, &ruling));
            assert!(on.contains(&Some(Ordering::Equal)), "{on:?}");
        }
    }
    let shared = triple_points(&a, &b, &c).expect("points");
    assert_eq!(holds(&shared), 1);
}

/// One arrangement stated twice, its numbers spelled two ways: whether two things are one is
/// asked of their values.
#[test]
fn one_arrangement_spelled_two_ways() {
    let turns = thirty().map(|way| Turn::new(vec![about(2, &way)], [n(0), n(0), n(0)]));
    let still = [
        cylinder([1, 2, 0].map(ri), [0, 1, 1], [1, 0, 0], 9),
        cylinder([2, 2, 1].map(ri), [1, 0, 0], [0, 0, 1], 4),
    ]
    .map(|c| stated(&c.expect("a cylinder")));
    for (x, y) in turns.iter().flat_map(|x| turns.iter().map(move |y| (x, y))) {
        let [a, b] = still.each_ref().map(|c| x.cylinder(c));
        let [a2, b2] = still.each_ref().map(|c| y.cylinder(c));
        let (u, v) = (Pair::new(&a, &b), Pair::new(&a2, &b2));
        assert!(u.frame() == v.frame() && u.frame() != Pair::new(&b2, &a2).frame());
        let (cu, cv) = (u.curve(), v.curve());
        let same = restate([&a, &b], [&a2, &b2]).expect("the same two");
        assert!(
            (same.pieces.iter().enumerate()).all(|(k, (to, same_way))| k == *to && *same_way),
            "{same:?}"
        );
        let back = (Pair::new(&b, &a), pair_curve(&b, &a));
        assert_eq!(
            restate([&a, &b], [&b2, &a2]),
            exchanged((&u, &cu), (&back.0, &back.1))
        );
        let PairCurve::Curve { points, arcs, .. } = &cu else {
            panic!("a curve");
        };
        for arc in arcs {
            let at = u.frame().ruling_between(arc.ends(points));
            for upper in [false, true] {
                let order = u.branch_beside_branch(upper, &v, upper, &at);
                assert_eq!(order, Some(Ordering::Equal));
            }
        }
        for p in points {
            let places = [(&cu, &u), (&cv, &v)].map(|(c, pair)| c.place(pair, 0, &p.at));
            if let [Some(s), Some(t)] = &places {
                assert_eq!((s.branch, s.order(t)), (t.branch, Some(Ordering::Equal)));
            } else {
                assert!(places.iter().all(Option::is_none), "{places:?}");
            }
        }
        assert!(matches!(pair_curve(&a, &a2), PairCurve::OneSurface));
        assert!(triple_points(&a, &a2, &a).is_none());
        assert!(triple_points(&a, &b, &b2).is_none());
    }
}

/// **Six frames that differ in one part, asked of one point all six hold**: the rulings are
/// remembered, and none is another frame's.
#[test]
fn a_ruling_is_of_the_frame_it_was_asked_of() {
    fn check<N: Num>() {
        let int = |v: [i128; 3]| v.map(N::int);
        let p = [3, 4, 0].map(n);
        for (o, m, e) in [
            ([0, 0, 0], [0, 0, 1], [1, 0, 0]),
            ([6, 0, 0], [0, 0, 1], [1, 0, 0]),
            ([0, 0, 5], [0, 0, 1], [1, 0, 0]),
            ([0, 0, 0], [0, 0, 2], [1, 0, 0]),
            ([0, 0, 0], [0, 0, -1], [1, 0, 0]),
            ([0, 0, 0], [0, 0, 1], [0, 1, 0]),
        ] {
            let c = Cylinder::stated_in(int(o), int(m), int(e), N::int(25).wide());
            let frame = Frame::new(&c.expect("a cylinder"));
            let (at, z) = frame.ruling_of(&p);
            assert!(same_point(&frame.point(&at, &z), &p), "{o:?} {m:?} {e:?}");
        }
    }
    check::<Rat>();
    check::<NumDef>();
    let [five, six] = [25, 36].map(|r2| cylinder([0; 3].map(ri), [0, 0, 1], [1, 0, 0], r2));
    let [five, six] = [five, six].map(|c| Frame::new(&c.expect("a cylinder")));
    assert!(five != six, "another radius");
}

/// A wall is over a rational `a` whatever its frame is stated in: over any other there is none.
#[test]
fn no_wall_is_over_a_root() {
    let c = cylinder([1, 2, 3].map(ri), [0, 0, 1], [1, 0, 0], 25).expect("a cylinder");
    let root = root(&int(2));
    let rational = Frame::new(&c);
    let stated = Frame::new(&stated(&c));
    for (a, some) in [(root, false), (int(3), true)] {
        let at = over(&rational, a, true);
        assert_eq!(rational.wall_of(&at).is_some(), some);
        assert_eq!(stated.wall_of(&at).is_some(), some);
    }
}

/// Coefficients that are zero and written as something else.
#[test]
fn a_zero_is_read_off_the_value() {
    let two = n(2).sqrt().expect("not negative");
    let nought = two.mul(&two).mul(&n(2)).sub(&n(4));
    let written = |v: [i128; 3]| v.map(|x| if x == 0 { nought.clone() } else { n(x) });
    let still = [
        ([0, 0, 0], [0, 0, 1], [1, 0, 0], 9),
        ([1, 0, 0], [1, 0, 0], [0, 1, 0], 4),
        ([0, 1, 0], [0, 1, 0], [0, 0, 1], 9),
    ];
    let plain = still.map(|(o, m, e, r2)| cylinder(o.map(ri), m, e, r2).expect("a cylinder"));
    let hidden = still.map(|(o, m, e, r2)| {
        Cylinder::stated_in(written(o), written(m), written(e), n(r2)).expect("a cylinder")
    });
    let planes = [[1, 0, 0, -3], [0, 0, 1, -2], [0, 1, 0, 0]];
    let unturned = Turn::new(vec![about(2, &(n(1), n(0)))], [n(0), n(0), n(0)]);
    let plain = Scene {
        cylinders: plain,
        planes: planes.map(|p| p.map(ri)),
    };
    let hidden = Scene {
        cylinders: hidden,
        planes: planes.map(|p| p.map(|x| if x == 0 { nought.clone() } else { n(x) })),
    };
    let (want, chosen) = read(&plain, [0, 1, 2], None);
    want.hold_under(
        &unturned,
        &read(&hidden, [0, 1, 2], Some(&chosen)).0,
        "written",
    );
    hold_three(&unturned, &plain.stated(), &hidden, "written");
}

/// As [`crate::scalar::turned`]'s: the reading asks every door of these files, and every arm of
/// what it hands in.
#[test]
fn every_door_is_asked() {
    let turn = Turn::new(vec![about(2, &degrees(30, 1))], leaves(upright().origin()));
    let heard = listening(|| {
        for (_, s) in built(ri(0)) {
            let image = s.stated().turned(&turn);
            read(&image, [1, 0, 2], None);
            three(&image, &mut Answers::default());
        }
        let round = cylinder([0; 3].map(ri), [0, 0, 1], [1, 0, 0], 9);
        let through = cylinder([0; 3].map(ri), [0, 1, 0], [1, 0, 0], 4);
        let [round, through] = [round, through].map(|c| turn.cylinder(&stated(&c.expect("one"))));
        // Every ruling of the thin one cuts the wide one: its arcs go all the way round.
        let s = Scene {
            cylinders: [through, round.clone(), round],
            planes: [
                [1, 0, 0, 0].map(n),
                [0, 1, 0, 0].map(n),
                [0, 0, 1, 0].map(n),
            ],
        };
        read(&s, [0, 1, 2], None);
    });
    let mut want = BTreeSet::from(
        [
            "Cylinder::stated_in",
            "Pair::runs, a line",
            "Pair::runs, a curve",
            "Frame::ruling_between, all round",
            "Frame::ruling_between, two ends",
            "Pair::section_beside_branch, Before",
            "Pair::section_beside_branch, At",
            "Pair::section_beside_branch, After",
        ]
        .map(String::from),
    );
    for source in [
        include_str!("../../cylinder_pair/chart.rs"),
        include_str!("../../cylinder_pair/curve.rs"),
        include_str!("../../cylinder_pair/height.rs"),
        include_str!("../../cylinder_pair/mod.rs"),
        include_str!("../../cylinder_pair/place.rs"),
        include_str!("../../cylinder_pair/plane.rs"),
        include_str!("../../cylinder_pair/restate.rs"),
        include_str!("../../cylinder_pair/triple.rs"),
    ] {
        let found = doors(source);
        assert!(!found.is_empty(), "the scan reads the file");
        want.extend(found);
    }
    let heard: BTreeSet<String> = heard.into_keys().collect();
    assert_eq!(heard, want);
}
