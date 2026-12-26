//! Heights on one ruling: a plane's section against a crossing, and two crossings.

use super::*;
use crate::quad::Toward;

const SIDES: [Toward; 3] = [Toward::Before, Toward::At, Toward::After];

/// The height of `plane` on a ruling, in the frame's `z`.
fn section_height(plane: &[Rat; 4], ruling: &Ruling, frame: &Frame) -> NumDef {
    let p = frame.plane(plane).map(|x| rat_leaf(&x));
    p[0].add(&p[1].mul(ruling.a()))
        .add(&p[2].mul(ruling.b()))
        .neg()
        .div(&p[3])
        .expect("a plane across the axis")
}

/// The two exact heights compared: `None` where the ruling does not reach the second cylinder.
fn by_the_heights(pair: &Pair, plane: &[Rat; 4], upper: bool, ruling: &Ruling) -> Option<Ordering> {
    let heights = pair.heights(ruling)?;
    let height = if upper {
        heights.last()
    } else {
        heights.first()
    }?;
    Some(section_height(plane, ruling, &pair.frame).cmp_value(height))
}

/// The rulings where something changes for a section: where it crosses the curve, and where a
/// ruling touches the second cylinder — about the axis from the seam, each once.
fn events(plane: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat) -> Vec<Ruling> {
    let mut all: Vec<Ruling> = Vec::new();
    if let PairMeet::Points(points) = plane_cylinder_pair(plane, c0, c1) {
        let frame = Frame::new(c0);
        all.extend(points.iter().map(|p| frame.ruling_of(p).0));
    }
    if let PairCurve::Curve { points, arcs, .. } = pair_curve(c0, c1) {
        let touching = points.iter().filter(|p| p.kind != PointKind::Anchor);
        all.extend(touching.map(|p| p.ruling.clone()));
        for arc in arcs {
            let Arc::Between(ends) = arc else { continue };
            for end in ends {
                if let ArcEnd::Turn { ruling, .. } = end {
                    all.push(ruling);
                }
            }
        }
    }
    all.sort_by(Ruling::about_seam);
    all.dedup_by(|a, b| a.about_seam(b) == Ordering::Equal);
    all
}

/// **A section is above or below a crossing as the two heights are** — on the ruling, stated as its
/// height too, and beside it as on a ruling between it and the next event. At the events of each row of the corpus and
/// between them, for the row's plane, that plane with its normal the other way, and a ruling that
/// was never read. Both roads are taken: some signs the reading leaves to the exact one.
#[test]
fn a_section_is_beside_a_branch_as_its_heights_are() {
    let (mut asked, mut none, mut equal) = (0, 0, 0);
    let (mut read, mut unread) = (0, 0);
    for (n, case) in corpus().iter().enumerate() {
        let pair = Pair::new(&case.c0, &case.c1);
        let frame = &pair.frame;
        let along = frame.plane(&case.plane)[3].is_zero();
        let events = events(&case.plane, &case.c0, &case.c1);
        // Each event with a ruling before it and one after, and each of those with itself.
        let mut rows: Vec<[Ruling; 3]> = Vec::new();
        for (i, at) in events.iter().enumerate() {
            let next = &events[(i + 1) % events.len()];
            let last = &events[(i + events.len() - 1) % events.len()];
            let after = frame.ruling_between(Some([at, next]));
            let before = frame.ruling_between(Some([last, at]));
            rows.push([after.clone(), after.clone(), after.clone()]);
            rows.push([before, at.clone(), after]);
        }
        if events.is_empty() {
            let any = frame.ruling_between(None);
            rows.push([any.clone(), any.clone(), any]);
        }
        let turned = case
            .plane
            .map(|x| ri(0).checked_sub(x).expect("small numbers"));
        for row in &rows {
            let at = &row[1];
            let height = frame.height_of(&case.plane, at);
            assert_eq!(height.is_none(), along, "row {n}");
            if let Some(height) = height {
                let want = section_height(&case.plane, at, frame);
                assert_eq!(height.cmp_value(&want), Ordering::Equal, "row {n}");
            }
            for upper in [false, true] {
                for (toward, sample) in SIDES.into_iter().zip(row) {
                    let ask =
                        |plane, at: &Ruling| pair.section_beside_branch(plane, upper, at, toward);
                    let got = ask(&case.plane, at);
                    if along || case.kind == "parallel" {
                        assert_eq!(got, None);
                        if case.kind == "parallel" {
                            assert_eq!(pair.height_beside_branch(&int(0), upper, at), None);
                        }
                        none += 1;
                        continue;
                    }
                    let want = by_the_heights(&pair, &case.plane, upper, sample);
                    let height = section_height(&case.plane, sample, frame);
                    let stated = pair.height_beside_branch(&height, upper, sample);
                    assert_eq!(stated, want, "row {n}, upper {upper}, the height stated");
                    assert_eq!(got, want, "row {n}, upper {upper}, {toward:?}");
                    assert_eq!(ask(&turned, at), want, "row {n}, the normal turned");
                    asked += 1;
                    none += usize::from(want.is_none());
                    equal += usize::from(want == Some(Ordering::Equal));
                    if n % 4 == 0 {
                        assert_eq!(ask(&case.plane, &at.unread()), want, "row {n}, never read");
                    }
                }
            }
            if !along {
                match pair.on_plane(&frame.plane(&case.plane)).read(at) {
                    Some(_) => read += 1,
                    None => unread += 1,
                }
            }
        }
    }
    assert!(asked > 5000 && none > 500 && equal > 300);
    assert!(read > 300 && unread > 300);
}

/// **Case by case, where the signs are zero**: each row is a plane, a ruling, and the answers for
/// the lower crossing and then the upper one, before, at and after.
#[test]
fn a_section_beside_a_branch_case_by_case() {
    use Ordering::{Equal, Greater, Less};
    let x = [1, 0, 0];
    let (up, on, down) = (Some(Greater), Some(Equal), Some(Less));
    // `x² + y² = 1` and `y² + z² = 1`: the crossings are `z = ±|x|`, one point at `(0, 1, 0)`,
    // and `x` falls through zero there going about the axis.
    let thin = (upright(1, x), cyl([0; 3], [1, 0, 0], [0, 1, 0], 1));
    let singular = Ruling::new(int(0), int(1));
    // `x² + y² = 4` and `y² + z² = 1`: a ruling touches at `(√3, 1, 0)`, and none past it reaches.
    let thick = (upright(4, x), cyl([0; 3], [1, 0, 0], [0, 1, 0], 1));
    let turn = Ruling::new(root(&int(3)), int(1));
    // Touching from outside at `(1, 0, 0)`.
    let outside = (upright(1, x), cyl([2, 0, 0], [0, 1, 0], x, 1));
    let alone = Ruling::new(int(1), int(0));
    // On `z = 0` the second is `2y² + (x + 1)² = 4`, and at `(1, 0, 0)` that circle and this
    // ellipse part only at the fourth order.
    let four = (upright(1, x), cyl([-1, 0, 0], [1, 0, 1], [0, 1, 0], 2));
    let parallel = (upright(1, x), cyl([1, 0, 0], [0, 0, 1], x, 1));
    for (name, (c0, c1), pl, at, lower, upper) in [
        // Two sections through the singular point, alike in `F` and unlike beside it: `z = ±2x`.
        (
            "steep",
            &thin,
            [2, 0, -1, 0],
            &singular,
            [up, on, down],
            [up, on, down],
        ),
        (
            "steep, falling",
            &thin,
            [2, 0, 1, 0],
            &singular,
            [down, on, up],
            [down, on, up],
        ),
        (
            "shallow",
            &thin,
            [1, 0, -2, 0],
            &singular,
            [up, on, up],
            [down, on, down],
        ),
        // The middle of every ruling.
        (
            "level",
            &thin,
            [0, 0, 1, 0],
            &singular,
            [up, on, up],
            [down, on, down],
        ),
        // `z = x` holds a curve of the pair: the upper crossing where `x > 0`, then the lower.
        (
            "holds a curve",
            &thin,
            [1, 0, -1, 0],
            &singular,
            [up, on, on],
            [on, on, down],
        ),
        (
            "through the turn",
            &thick,
            [0, 0, 1, 0],
            &turn,
            [up, on, None],
            [down, on, None],
        ),
        (
            "above the turn",
            &thick,
            [0, 0, 1, -1],
            &turn,
            [up, up, None],
            [up, up, None],
        ),
        (
            "through the point",
            &outside,
            [0, 0, 1, 0],
            &alone,
            [None, on, None],
            [None, on, None],
        ),
        (
            "under the point",
            &outside,
            [0, 0, 1, 1],
            &alone,
            [None, down, None],
            [None, down, None],
        ),
        (
            "four deep",
            &four,
            [0, 0, 1, 0],
            &alone,
            [up, on, up],
            [down, down, down],
        ),
        (
            "parallel axes",
            &parallel,
            [0, 0, 1, 0],
            &alone,
            [None; 3],
            [None; 3],
        ),
        (
            "along the axis",
            &thin,
            [0, 1, 0, -1],
            &singular,
            [None; 3],
            [None; 3],
        ),
    ] {
        let pair = Pair::new(c0, c1);
        for (is_upper, want) in [(false, lower), (true, upper)] {
            let got = SIDES.map(|t| pair.section_beside_branch(&plane(pl), is_upper, at, t));
            assert_eq!(got, want, "{name}, upper {is_upper}");
        }
    }
}

/// **Two crossings stand as their heights do**, read in `f64` from the statements: each row of the
/// corpus against the next row's second cylinder, on rulings of the arcs and at their ends, where
/// one crossing goes by both names. `None` where either second cylinder is out of reach.
#[test]
fn a_branch_is_beside_a_branch_as_its_heights_are() {
    let rows: Vec<Case> = corpus().into_iter().step_by(5).collect();
    let (mut asked, mut none, mut touching) = (0, 0, 0);
    for (k, case) in rows.iter().enumerate() {
        let next = &rows[(k + 1) % rows.len()].c1;
        let (pair, other) = (Pair::new(&case.c0, &case.c1), Pair::new(&case.c0, next));
        let far = [ri(0), ri(0), ri(1), ri(1000)];
        let mut at = events(&far, &case.c0, &case.c1);
        at.extend(events(&far, &case.c0, next));
        at.sort_by(Ruling::about_seam);
        let between: Vec<Ruling> = (0..at.len())
            .map(|i| {
                pair.frame
                    .ruling_between(Some([&at[i], &at[(i + 1) % at.len()]]))
            })
            .collect();
        at.extend(between);
        at.push(pair.frame.ruling_between(None));
        for ruling in &at {
            let theta = angle(&pair.frame.point(ruling, &int(0)), &case.c0);
            let (mine, its) = (pair.heights(ruling), other.heights(ruling));
            let reach = |h: &Option<Vec<NumDef>>| h.as_ref().map_or(0, Vec::len);
            touching += usize::from(reach(&mine) == 1 || reach(&its) == 1);
            for (upper, other_upper) in [(false, false), (false, true), (true, false), (true, true)]
            {
                let got = pair.branch_beside_branch(upper, &other, other_upper, ruling);
                assert_eq!(got.is_none(), reach(&mine) == 0 || reach(&its) == 0);
                let back = other.branch_beside_branch(other_upper, &pair, upper, ruling);
                assert_eq!(back, got.map(Ordering::reverse));
                let Some(got) = got else {
                    none += 1;
                    continue;
                };
                let here = heights_f64(&case.c0, &case.c1, theta)[usize::from(upper)];
                let there = heights_f64(&case.c0, next, theta)[usize::from(other_upper)];
                // A height at a touching ruling is good to half the digits.
                if (here - there).abs() > 1e-6 * (1.0 + here.abs()) {
                    assert_eq!(Some(got), here.partial_cmp(&there), "row {k}");
                    asked += 1;
                }
            }
        }
    }
    assert!(asked > 600 && none > 100 && touching > 50);
}

/// **Two crossings no reading tells apart stand by their values**: on the seam of the unit
/// cylinder, where the first's upper crossing is `z = 1`, against `√(1 + d)` for `d` zero and
/// `2⁻⁸⁰` to either side.
#[test]
fn crossings_too_near_to_read_stand_by_their_values() {
    let c0 = upright(1, [1, 0, 0]);
    let pair = Pair::new(&c0, &cyl([0; 3], [0, 1, 0], [1, 0, 0], 2));
    let step = Rat::new(1, 1 << 80).expect("a rational");
    for (k, want) in [
        (-1, Ordering::Greater),
        (0, Ordering::Equal),
        (1, Ordering::Less),
    ] {
        let r2 = step.checked_mul(ri(k)).and_then(|d| d.checked_add(ri(1)));
        let r2 = BigRat::from_rat(r2.expect("fits"));
        let along = CylinderRat::new(v3([0; 3]), v3([1, 0, 0]), v3([0, 1, 0]), r2);
        let other = Pair::new(&c0, &along.expect("a cylinder"));
        for (upper, want) in [(true, want), (false, want.reverse())] {
            let got = pair.branch_beside_branch(upper, &other, upper, &pair.frame.seam());
            assert_eq!(got, Some(want), "{k}, upper {upper}");
        }
    }
}
