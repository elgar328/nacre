use super::*;
use crate::uncertainty::tests::{B3, STAMP, b3, bcross, bdot, big, bsub, turn, within_round};
use crate::uncertainty::{Uncertainty, uncertainty_with};
use nacre_exact::Axis;
use nacre_geom::{Curve, Cylinder, PairBetween, PairEnd, PairReach, PairRun};
use nacre_math::{Point3, Vector3};
use nacre_ops::fixtures::{CylinderPairOf, cylinder_common, halved_plug};
use nacre_topo::{Model, Solid};
use num_bigint::BigInt;

/// The solids whose files are read back: an edge that is a whole closed piece, one between two
/// singular points, one that starts and ends at a plane's; cylinders that lean, that are equal,
/// that touch or cross, and that are turned, so that no number is whole.
fn solids() -> Vec<(&'static str, Model, Handle<Solid>)> {
    let mut out = Vec::new();
    let mut build = |name, f: &dyn Fn(&mut Model) -> Handle<Solid>| {
        let mut m = Model::new();
        let s = f(&mut m);
        out.push((name, m, s));
    };
    let square = CylinderPairOf::square;
    build("through", &|m| cylinder_common(m, square([5, 2], 1)));
    build("part way", &|m| cylinder_common(m, square([5, 2], 4)));
    build("equal", &|m| cylinder_common(m, square([5, 5], 1)));
    build("touching", &|m| cylinder_common(m, square([10, 5], 5)));
    build("meeting", &|m| cylinder_common(m, square([5, 5], 0)));
    build("halved", &|m| halved_plug(m, square([5, 2], 1)));
    build("leaning and turned", &|m| {
        let of = CylinderPairOf {
            dir: [2, 0, 1],
            ..square([5, 2], 1)
        };
        let s = cylinder_common(m, of);
        turn(m, s, Axis::X, 37)
    });
    out
}

fn fitted(m: &Model, s: Handle<Solid>) -> (f64, Fits) {
    let mut fits = Fits::new();
    let Uncertainty::Proven(u) = uncertainty_with(m, &[s], &mut fits) else {
        panic!("a proven distance");
    };
    (u, fits)
}

fn on(m: &Model, e: Handle<Edge>) -> PairArc {
    match m.edge_curve(e) {
        Curve::PairArc(arc) => *arc,
        _ => panic!("an edge on a pair's curve"),
    }
}

/// The point `eighths / 8` of the way over a span of a B-spline whose knots are whole numbers of
/// `2⁻⁵³`, and what it is in units of to a grid step ([`big`]): de Boor's recursion in whole
/// numbers.
fn point_of(
    points: &[[f64; 3]],
    knots: &[f64],
    degree: usize,
    span: f64,
    eighths: i64,
) -> (B3, BigInt) {
    let whole = |k: f64| {
        let k = k * 2f64.powi(53);
        assert_eq!(k.fract(), 0.0);
        BigInt::from(k as i64) * 8
    };
    let k = knots.iter().rposition(|k| *k == span).expect("a knot");
    let at = whole(span) + (whole(knots[k + 1]) - whole(span)) / 8 * eighths;
    let mut row: Vec<(B3, BigInt)> = (k - degree..=k)
        .map(|i| (b3(points[i]), BigInt::from(1)))
        .collect();
    for r in 1..=degree {
        for a in (r..=degree).rev() {
            let i = k - degree + a;
            let (low, high) = (whole(knots[i]), whole(knots[i + degree + 1 - r]));
            let (before, after) = (&row[a - 1], &row[a]);
            // Over the two scales' product.
            let (x, y) = ((&high - &at) * &after.1, (&at - &low) * &before.1);
            let p = core::array::from_fn(|c| &before.0[c] * &x + &after.0[c] * &y);
            row[a] = (p, (high - low) * &before.1 * &after.1);
        }
    }
    row.swap_remove(degree)
}

fn repeated((knots, times): (Vec<f64>, Vec<usize>)) -> Vec<f64> {
    let spread = knots.into_iter().zip(times);
    spread.flat_map(|(k, n)| vec![k; n]).collect()
}

/// Whether `p`, in units of `scale` to a grid step, stands within `u` of the round surface.
fn within(p: &B3, scale: &BigInt, c: &Cylinder, u: f64) -> bool {
    let axis = b3(c.axis().direction().as_array());
    let o = b3(c.axis().origin().as_array()).map(|x| x * scale);
    let arm = bcross(&bsub(p, &o), &axis);
    let [r, u] = [big(c.radius()), big(u)].map(|x| x * scale);
    within_round(&bdot(&arm, &arm), &bdot(&axis, &axis), &r, &u)
}

/// **The file holds the spline the distance was proven on, and no point of it stands further from
/// either cylinder.** Every number is read back from the file, and the points are taken in whole
/// numbers off those alone.
#[test]
fn the_spline_in_the_file_stands_within_the_stated_distance() {
    for (name, m, s) in solids() {
        let (u, fits) = fitted(&m, s);
        let text = crate::to_step(&m, STAMP).expect("a file");
        let (read, report) = step_io::read(text.as_bytes()).expect("read back");
        assert!(report.dropped.is_empty(), "{name}: {:?}", report.dropped);
        let scene = read.scene();
        assert_eq!(scene.units().precision, Some(u), "{name}");
        let mut curves = Vec::new();
        let mut keys = Vec::new();
        let solid = scene.all_solids().next().expect("a solid");
        for face in solid.faces() {
            for bound in face.bounds() {
                for (edge, _) in bound.oriented_edges() {
                    let curve = edge.curve();
                    let step_io::scene::geometry::CurveKind::BSplineWithKnots(_) = curve.kind()
                    else {
                        continue;
                    };
                    if !keys.contains(&curve.key()) {
                        keys.push(curve.key());
                        curves.push(curve.to_nurbs().expect("a spline"));
                    }
                }
            }
        }
        assert_eq!(curves.len(), fits.len(), "{name}");
        for (&e, fit) in &fits {
            let gap = fit.gap.expect("a proven gap");
            assert!(gap <= u, "{name}");
            let round = on(&m, e).cylinders().map(|c| Round::of(&c).unwrap());
            let near = Near::to(&[&round[0], &round[1]]).unwrap();
            assert_eq!(
                fit.off(&near),
                Some(gap),
                "{name}: not of the points written"
            );
            let read = curves
                .iter()
                .find(|c| c.control_points == fit.control_points)
                .unwrap_or_else(|| panic!("{name}: no curve of the file is the one fitted"));
            assert_eq!(read.degree, DEGREE);
            assert!(read.weights.iter().all(|w| *w == 1.0));
            assert_eq!(read.knots, repeated(fit.knots()), "{name}");
            assert_eq!(read.knots.last(), Some(&1.0), "{name}");
            for &span in &fit.knots[..fit.knots.len() - 1] {
                for part in [1, 4] {
                    let (p, scale) =
                        point_of(&read.control_points, &read.knots, DEGREE, span, part);
                    for c in on(&m, e).cylinders() {
                        assert!(
                            within(&p, &scale, &c, gap),
                            "{name}: {part}/8 past {span}, past {gap:e}"
                        );
                    }
                }
            }
        }
    }
}

/// The spline over the parts of `arc` between those fractions.
fn over(arc: &PairArc, fractions: &[f64]) -> PairSpline {
    let on = arc.cylinders().map(|c| Round::of(&c).unwrap());
    let near = Near::to(&[&on[0], &on[1]]).unwrap();
    let parts: Vec<Part> = fractions
        .windows(2)
        .map(|w| Part::of(arc, w[0], w[1]))
        .collect();
    let mut spline = PairSpline::joined(&parts);
    spline.gap = spline.off(&near);
    spline
}

/// **The gap proven of a coarse fit is over the widest one found on it, and under four times it**,
/// whether its spans are as long as one another or not. A Bernstein coefficient stands over the
/// polynomial: what a fit matched at a span's ends leaves goes as `t³(1 − t)³`, whose one
/// coefficient is 64/20 of its height.
#[test]
fn the_proven_gap_is_close_over_the_widest_found() {
    let even = |n: usize| (0..=n).map(|i| i as f64 / n as f64).collect::<Vec<_>>();
    let uneven = [0, 4, 8, 9, 10, 11, 12, 16, 20, 24, 28, 32].map(|i| f64::from(i) / 32.0);
    // From a span of a millionth up to a sixteenth, each as long as all before it.
    let steep: Vec<f64> = core::iter::once(0.0)
        .chain((5..=20).rev().map(|k| 0.5f64.powi(k)))
        .chain((1..=16).map(|i| f64::from(i) / 16.0))
        .collect();
    // The widest span the last.
    let last: Vec<f64> = (0..=14).map(|i| f64::from(i) / 16.0).chain([1.0]).collect();
    // And the first.
    let first: Vec<f64> = last.iter().rev().map(|k| 1.0 - k).collect();
    for (name, m, s) in solids() {
        for e in fitted(&m, s).1.into_keys() {
            let arc = on(&m, e);
            for fractions in [
                even(4),
                even(16),
                even(32),
                uneven.to_vec(),
                steep.clone(),
                last.clone(),
                first.clone(),
            ] {
                let fit = over(&arc, &fractions);
                let knots = repeated(fit.knots());
                let points: Vec<(B3, BigInt)> = fit.knots[..fit.knots.len() - 1]
                    .iter()
                    .flat_map(|&span| (0..=8).map(move |at| (span, at)))
                    .map(|(span, at)| point_of(&fit.control_points, &knots, DEGREE, span, at))
                    .collect();
                for c in arc.cylinders() {
                    let round = Round::of(&c).unwrap();
                    let gap = fit.off(&Near::to(&[&round]).unwrap()).unwrap();
                    assert!(fit.gap.unwrap() >= gap);
                    let held = |u: f64| points.iter().all(|(p, scale)| within(p, scale, &c, u));
                    let of = format!("{name}, {} spans", fractions.len() - 1);
                    assert!(held(gap), "{of}: past {gap:e}");
                    assert!(!held(gap / 4.0), "{of}: idle");
                }
            }
        }
    }
}

/// Whether every span stands within `room` of the curve's own points at those eighths of it.
fn beside<const N: usize>(
    fit: &PairSpline,
    arc: &PairArc,
    eighths: [i64; N],
    room: impl Fn(f64) -> f64,
) -> bool {
    let knots = repeated(fit.knots());
    fit.knots.windows(2).all(|pair| {
        eighths.iter().all(|&i| {
            let (p, scale) = point_of(&fit.control_points, &knots, DEGREE, pair[0], i);
            let t = arc.length() * (pair[0] + (pair[1] - pair[0]) * (i as f64 / 8.0));
            let at = arc.point_at(t);
            let far = bsub(&p, &b3(at.as_array()).map(|x| x * &scale));
            let room = big(room(t)) * &scale;
            bdot(&far, &far) <= &room * &room
        })
    })
}

fn shortest(fit: &PairSpline) -> f64 {
    let widths = fit.knots.windows(2).map(|k| k[1] - k[0]);
    widths.fold(1.0, f64::min)
}

/// Pairs that come close to a singular one: by a part in `10¹⁵` of a radius from either side, and
/// one whose axes meet, whose curve bends all along.
fn sharp() -> Vec<(String, Model, Handle<Solid>)> {
    let mut of = vec![
        ("wide".to_string(), CylinderPairOf::square([5, 4], 0)),
        (
            "far apart".to_string(),
            CylinderPairOf::square([100_000, 90_000], 9_999),
        ),
    ];
    for e in [3, 9, 15] {
        let r = 10i128.pow(e);
        for past in [-2, 2] {
            let pair = CylinderPairOf::square([2 * r, r], r + past);
            of.push((format!("{past} of 1e{e}"), pair));
        }
    }
    of.into_iter()
        .map(|(name, pair)| {
            let mut m = Model::new();
            let s = cylinder_common(&mut m, pair);
            (name, m, s)
        })
        .collect()
}

/// **Every span is cut until it is the numbers' rounding that is left, and no finer than the turn
/// in it asks**: within sixteen spacings of the largest coordinate written, on a curve that passes
/// a singular point by the last digit of its numbers too, where the shortest span is some 10⁻⁹ of
/// the curve and the longest over 10⁻³.
#[test]
fn every_span_is_cut_to_the_rounding_of_its_numbers() {
    let plain = solids().into_iter().map(|(n, m, s)| (n.to_string(), m, s));
    for (name, m, s) in plain.chain(sharp()) {
        for (e, fit) in fitted(&m, s).1 {
            let gap = fit.gap.expect("a proven gap");
            let written = fit.control_points.iter().flatten();
            let largest = written.fold(0.0f64, |most, c| c.abs().max(most));
            assert!(gap <= 32.0 * half_ulp(largest), "{name}: {gap:e}");
            let shortest = shortest(&fit);
            assert!(shortest >= 2f64.powi(-30), "{name}: a span of {shortest:e}");
            assert!(fit.knots.len() <= 4096, "{name}: {} knots", fit.knots.len());
            // Where it is, not only how far off: beside a singular point the other piece is near
            // both cylinders too.
            let arc = on(&m, e);
            assert!(
                beside(&fit, &arc, [4], |_| 1e-8 * largest),
                "{name}: off the curve"
            );
        }
    }
}

/// **A span is beside its own curve and not only on the two cylinders**: where the two are nearly
/// one, whatever is on the one is on the other, and a span that runs past the end of its edge or
/// the wrong way is as near to both as one that does not. One that is held aside by a stated end is
/// let be: no shorter one is nearer.
#[test]
fn a_span_keeps_to_its_curve_where_the_cylinders_are_nearly_one() {
    // Two equal rods, the second turned by `tilt` about the common perpendicular `y` and moved
    // along it a thousandth as much: they share the points where `x·z = tilt·(z² + 10⁻⁶)/2 − y/1000`.
    for tilt in [1e-9, 1e-12] {
        let rod = |origin: [f64; 3], axis: [f64; 3]| {
            let [axis, across] = [axis, [0.0, 1.0, 0.0]].map(Vector3::from_array);
            Cylinder::from_unit_frame(Point3::from_array(origin), axis, across, 5.0).unwrap()
        };
        let rods = [
            rod([0.0; 3], [0.0, 0.0, 1.0]),
            rod([0.0, tilt / 1000.0, 0.0], [tilt, 0.0, 1.0]),
        ];
        let end = |z: f64, aside: f64| {
            let (mut x, mut y) = (0.0, 5.0);
            for _ in 0..8 {
                x = (tilt * (z * z + 1e-6) / 2.0 - y / 1000.0) / z;
                y = (25.0 - x * x).sqrt();
            }
            PairEnd::Inside(Point3::from_array([x, y, z + aside]))
        };
        let run = PairRun {
            first: true,
            second: true,
            forward: false,
        };
        let between = PairBetween::said(&rods).expect("not parallel");
        let reach = [PairReach::First, PairReach::Second];
        let new = |aside: f64| {
            let ends = [end(1.0, aside), end(9.0, -aside)];
            PairArc::new(rods[0], rods[1], &between, reach, &[run], ends).expect("a stretch")
        };
        let arc = new(0.0);
        let fit = PairSpline::of(&arc);
        assert!(fit.gap.expect("a proven gap") < 1e-14);
        let room = |t: f64| 64.0 * arc.rounding_at(t);
        let eighths = [1, 2, 3, 4, 5, 6, 7];
        assert!(beside(&fit, &arc, eighths, room), "{tilt:e}");
        let aside = new(1e-6);
        let fit = PairSpline::of(&aside);
        assert!(beside(&fit, &aside, eighths, |_| 4e-6), "{tilt:e}");
        assert!(shortest(&fit) >= 1.0 / 1024.0, "{tilt:e}");
    }
}

/// **A halving that gains nothing does not end the search** while the gap is wider than rounding: a
/// pair that passes close by a singular point holds one gap over several halvings, until the spans
/// are as short as the turn.
#[test]
fn a_halving_that_gains_nothing_does_not_end_the_search() {
    let mut m = Model::new();
    let s = cylinder_common(&mut m, CylinderPairOf::square([100_000, 90_000], 9_999));
    let mut held = false;
    for (e, fit) in fitted(&m, s).1 {
        let even = |n: usize| (0..=n).map(|i| i as f64 / n as f64).collect::<Vec<_>>();
        let gaps: Vec<f64> = (4..8)
            .map(|k| over(&on(&m, e), &even(1 << k)).gap.unwrap())
            .collect();
        held |= gaps.windows(2).any(|w| w[1] > w[0] / 2.0);
        let gap = fit.gap.unwrap();
        assert!(gap <= 32.0 * half_ulp(100_000.0), "{gap:e}");
    }
    assert!(held, "no halving here gains nothing");
}

/// **A span is let be where the curve's own numbers are worse than their rounding**: a pair whose
/// axes meet, turned, has points of its curve that stand further off than the rounding a span is
/// asked for, and cutting on there would go down to the shortest there is.
#[test]
fn a_span_as_near_as_its_ends_is_let_be() {
    let mut m = Model::new();
    let s = cylinder_common(&mut m, CylinderPairOf::square([50, 6], 0));
    let s = turn(&mut m, s, Axis::X, 153);
    let (_, fits) = fitted(&m, s);
    assert!(!fits.is_empty());
    for (e, fit) in fits {
        let arc = on(&m, e);
        let round = arc.cylinders().map(|c| Round::of(&c).unwrap());
        let near = Near::to(&[&round[0], &round[1]]).unwrap();
        let held = fit.knots.windows(2).fold(0.0f64, |far, k| {
            let start = arc.fit(k[0], k[1])[0];
            far.max(near.point(&start.as_array()).unwrap())
        });
        let gap = fit.gap.unwrap();
        let reach = arc.bounds().into_iter().flat_map(|p| p.as_array());
        let rounding = ROUNDING * half_ulp(reach.fold(0.0, |most, c| c.abs().max(most)));
        assert!(gap > rounding, "{gap:e} is under the rounding {rounding:e}");
        assert!(gap <= 2.0 * held, "{gap:e} of {held:e}");
        assert!(shortest(&fit) >= 1.0 / 1024.0);
    }
}

/// **A span is cut while that brings it nearer**, past the rounding of the largest coordinate too:
/// where the two axes are nearly parallel the curve goes far along them, and only the numbers
/// across them, which are small, say how far off the cylinders it is.
#[test]
fn a_halving_that_gains_goes_on_past_the_rounding() {
    let mut m = Model::new();
    let of = CylinderPairOf {
        dir: [1, 0, 100],
        ..CylinderPairOf::square([1, 1_000_000], 999_997)
    };
    let s = cylinder_common(&mut m, of);
    let (_, fits) = fitted(&m, s);
    assert!(!fits.is_empty());
    for fit in fits.values() {
        let written = fit.control_points.iter().flatten();
        let largest = written.fold(0.0f64, |most, c| c.abs().max(most));
        let gap = fit.gap.unwrap();
        assert!(gap < half_ulp(largest) / 16.0, "{gap:e} by {largest:e}");
    }
}

/// **A span within the rounding is let be** where its ends happen to stand nearer still: cutting on
/// would follow the rounding itself down.
#[test]
fn a_span_within_the_rounding_is_let_be() {
    let mut m = Model::new();
    let of = CylinderPairOf {
        dir: [1, 0, 100],
        ..CylinderPairOf::square([2, 3], 0)
    };
    let s = cylinder_common(&mut m, of);
    let (_, fits) = fitted(&m, s);
    assert!(!fits.is_empty());
    for fit in fits.values() {
        let shortest = shortest(fit);
        assert!(shortest >= 2f64.powi(-12), "a span of {shortest:e}");
    }
}

/// **Every cut is one the rule asks, and none it asks is missing**: a span left has halves whose gap
/// is not under half its own, and a gap within the rounding or twice what its ends stand off, and
/// every span above it, up to the whole, was cut for one of those not being so.
#[test]
fn a_span_is_cut_exactly_where_the_rule_says() {
    for (name, m, s) in solids() {
        for (e, fit) in fitted(&m, s).1 {
            let arc = on(&m, e);
            let on = arc.cylinders().map(|c| Round::of(&c).unwrap());
            let each = [&on[0], &on[1]].map(|c| Near::to(&[c]).unwrap());
            let off = |of: &dyn Fn(&Near) -> f64| each.iter().map(of).fold(0.0, f64::max);
            let gap = |from: f64, to: f64| {
                let points = Part::of(&arc, from, to).points().unwrap();
                off(&|near| near.span(&points).unwrap())
            };
            let reach = arc.bounds().into_iter().flat_map(|p| p.as_array());
            let rounding = ROUNDING * half_ulp(reach.fold(0.0, |most, c| c.abs().max(most)));
            let cut = |from: f64, to: f64| {
                let whole = gap(from, to);
                let mid = f64::midpoint(from, to);
                let ends = arc.fit(from, to);
                let held = [ends[0], ends[DEGREE]]
                    .map(|p| off(&|near| near.point(&p.as_array()).unwrap()));
                2.0 * gap(from, mid).max(gap(mid, to)) < whole
                    || whole > rounding && whole > 2.0 * held[0].max(held[1])
            };
            let mut leaves = fit.knots.windows(2);
            let mut rest = vec![(0.0, 1.0)];
            let mut next = leaves.next();
            while let Some((from, to)) = rest.pop() {
                let left = next.is_some_and(|k| *k == [from, to]);
                assert_eq!(cut(from, to), !left, "{name}: {from} to {to}");
                if left {
                    next = leaves.next();
                } else {
                    let mid = f64::midpoint(from, to);
                    rest.extend([(mid, to), (from, mid)]);
                }
            }
            assert!(next.is_none(), "{name}");
        }
    }
}

/// **A point is as far off as it is from the further of the two**, whichever comes first.
#[test]
fn a_point_is_as_far_off_as_from_the_further() {
    let mut m = Model::new();
    let s = cylinder_common(&mut m, CylinderPairOf::square([5, 2], 1));
    for e in fitted(&m, s).1.into_keys() {
        let arc = on(&m, e);
        let [a, b] = arc.cylinders();
        for (own, other) in [(a, b), (b, a)] {
            // On the one and at least a radius of the smaller off the other.
            let mut on_own = (0..64).map(|i| own.point_at(f64::from(i) / 10.0, 0.0));
            let p = on_own.find(|p| other.distance(*p) > 1.0).unwrap();
            let round = [a, b].map(|c| Round::of(&c).unwrap());
            let near = Near::to(&[&round[0], &round[1]]).unwrap();
            assert!(near.point(&p.as_array()).unwrap() >= other.distance(p));
        }
    }
}

/// **A short span beside a long one costs no rounding**: the point between the two is read off the
/// long one. Off the short one it would be carried two thousand of its lengths.
#[test]
fn a_short_span_beside_a_long_one_costs_no_rounding() {
    let mut m = Model::new();
    let s = cylinder_common(&mut m, CylinderPairOf::square([5, 2], 1));
    let even = (1..=512).map(|i| f64::from(i) / 512.0);
    let fractions: Vec<f64> = [0.0, 2f64.powi(-20)].into_iter().chain(even).collect();
    let back: Vec<f64> = fractions.iter().rev().map(|k| 1.0 - k).collect();
    for e in fitted(&m, s).1.into_keys() {
        for fractions in [&fractions, &back] {
            let gap = over(&on(&m, e), fractions).gap.unwrap();
            assert!(gap <= 32.0 * half_ulp(5.0), "{gap:e}");
        }
    }
}

/// Half a turn of the curve of two cylinders whose axes cross at a right angle `off` apart, the
/// second the thinner, and the stretch between those ends of it.
fn half_turn(radii: [f64; 2], off: f64, ends: [Point3; 2]) -> PairArc {
    let cylinder = |y: f64, axis: [f64; 3], reference: [f64; 3], radius: f64| {
        let [axis, reference] = [axis, reference].map(Vector3::from_array);
        let origin = Point3::from_array([0.0, y, 0.0]);
        Cylinder::from_unit_frame(origin, axis, reference, radius).unwrap()
    };
    let run = PairRun {
        first: true,
        second: true,
        forward: true,
    };
    let cylinders = [
        cylinder(0.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radii[0]),
        cylinder(off, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], radii[1]),
    ];
    PairArc::new(
        cylinders[0],
        cylinders[1],
        &PairBetween::said(&cylinders).expect("not parallel"),
        [PairReach::Second; 2],
        &[run],
        ends.map(PairEnd::Joint),
    )
    .expect("a stretch")
}

/// The same with its own ends.
fn own_half_turn(radii: [f64; 2], off: f64) -> PairArc {
    let own = half_turn(radii, off, [Point3::from_array([0.0; 3]); 2]);
    half_turn(radii, off, [0.0, own.length()].map(|t| own.point_at(t)))
}

/// **A stretch whose ends stand along the curve from where its numbers put them is still fitted**:
/// no span beside either is short enough, and the search ends while two knots still have an `f64`
/// between them.
#[test]
fn an_end_off_its_own_place_ends_the_search() {
    let (radii, off) = ([5.0, 2.0], 1.0);
    let own = own_half_turn(radii, off);
    let ends = [1e-6, own.length() - 1e-6].map(|t| own.point_at(t));
    let fit = PairSpline::of(&half_turn(radii, off, ends));
    assert!(fit.gap.expect("a proven gap") < 1e-11);
    let least = 2f64.powi(-52);
    assert_eq!(shortest(&fit), least);
    assert_eq!(fit.knots[1], least);
    assert_eq!(fit.knots[fit.knots.len() - 2], 1.0 - least);
}

/// **A gap is proven where its square is past `f64`**, and where only a whole stretch's own is: a
/// rod that all but reaches the other's side turns so sharply that the numbers of one span over it
/// leave the range, and those of a shorter one do not.
#[test]
fn a_gap_is_proven_up_to_the_range_of_the_numbers() {
    for (radii, off) in [
        ([1e160, 0.5e160], 0.3e160),
        ([1e302, 0.5e302 - 1e293], 0.5e302),
    ] {
        let fit = PairSpline::of(&own_half_turn(radii, off));
        let gap = fit.gap.expect("a proven gap");
        assert!(
            gap <= 32.0 * half_ulp(radii[0]),
            "{gap:e} at {:e}",
            radii[0]
        );
    }
}

/// **The search for spans ends**: on a whole loop, whose parameter is the longest, what rounding
/// leaves of a span too short to turn is under what cuts it. Near one cylinder, beside a far larger
/// one and far from the origin too.
#[test]
fn a_whole_loop_ends_its_search() {
    use PairReach::{First, Second};
    for tilt in [1.0, 1e-3, 1e-9] {
        for (radii, off, at) in [
            ([1.0, 1.1], 0.05, 0.0),
            ([1.0, 1.1], 0.3, 0.0),
            ([1.0, 1.0], 1e-3 * tilt, 0.0),
            ([5.0, 300.0], 1.0, 0.0),
            ([1.0, 1.1], 0.3, 1e6),
        ] {
            let rod = |origin: [f64; 3], axis: [f64; 3], r: f64| {
                let [axis, across] = [axis, [0.0, 1.0, 0.0]].map(Vector3::from_array);
                Cylinder::from_axis(Point3::from_array(origin), axis, across, r).unwrap()
            };
            let rods = [
                rod([at, 0.0, at], [0.0, 0.0, 1.0], radii[0]),
                rod([at, off, at], [tilt, 0.0, 1.0], radii[1]),
            ];
            let between = PairBetween::said(&rods).expect("not parallel");
            // The sine that is zero first, up the common perpendicular and down it.
            let reach = [off, -off].map(|off| {
                if radii[0] < radii[1] + off {
                    First
                } else {
                    Second
                }
            });
            let start = PairRun {
                first: true,
                second: true,
                forward: false,
            };
            let mut runs = vec![start];
            loop {
                let mut next = runs[runs.len() - 1];
                match reach[usize::from(next.forward == next.first)] {
                    First => next.first = !next.first,
                    _ => {
                        next.second = !next.second;
                        next.forward = !next.forward;
                    }
                }
                if next == start {
                    break;
                }
                runs.push(next);
            }
            let new = |ends| PairArc::new(rods[0], rods[1], &between, reach, &runs, ends);
            let bare = new([PairEnd::Joint(Point3::from_array([0.0; 3])); 2]).expect("a loop");
            let arc = new([PairEnd::Joint(bare.point_at(0.0)); 2]).expect("a loop");
            let of = format!("{tilt:e}, {radii:?}, {off:e}, {at:e}");
            let short = 2f64.powi(-40);
            for i in 0..512 {
                let from = f64::from(i) / 512.0;
                let part = Part::of(&arc, from, from + short);
                assert!(!part.strays(&arc), "{of}: at {from}");
            }
            let fit = PairSpline::of(&arc);
            assert!(fit.knots.len() <= 4096, "{of}: {} knots", fit.knots.len());
        }
    }
}
