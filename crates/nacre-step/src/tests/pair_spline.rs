use super::*;
use crate::uncertainty::tests::{B3, STAMP, b3, bcross, bdot, big, bsub, turn, within_round};
use crate::uncertainty::{Uncertainty, uncertainty_with};
use nacre_exact::Axis;
use nacre_geom::{Curve, Cylinder};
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

/// How much of a whole a level of [`point_of`]'s recursion is taken in.
const LEVEL: i64 = 16;

/// The point at `eighths / 8` of a B-spline with whole knots one apart, in units of
/// `LEVEL^degree` to a grid step ([`big`]): de Boor's recursion in whole numbers.
fn point_of(points: &[[f64; 3]], knots: &[f64], degree: usize, eighths: i64) -> B3 {
    let knots: Vec<i64> = knots.iter().map(|k| *k as i64 * 8).collect();
    let last = points.len() - 1;
    let k = (degree..=last)
        .rev()
        .find(|&k| knots[k] <= eighths && knots[k] < knots[k + 1])
        .expect("inside");
    let mut row: Vec<B3> = (k - degree..=k).map(|i| b3(points[i])).collect();
    for r in 1..=degree {
        for a in (r..=degree).rev() {
            let i = k - degree + a;
            let (low, high) = (knots[i], knots[i + degree + 1 - r]);
            let to = LEVEL * (eighths - low);
            assert_eq!(to % (high - low), 0);
            let to = to / (high - low);
            row[a] = core::array::from_fn(|c| &row[a - 1][c] * (LEVEL - to) + &row[a][c] * to);
        }
    }
    row[degree].clone()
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
            let read = curves
                .iter()
                .find(|c| c.control_points == fit.control_points)
                .unwrap_or_else(|| panic!("{name}: no curve of the file is the one fitted"));
            assert_eq!(read.degree, DEGREE);
            assert!(read.weights.iter().all(|w| *w == 1.0));
            let (knots, times) = fit.knots();
            let spread = knots.iter().zip(&times);
            let expected: Vec<f64> = spread.flat_map(|(k, n)| vec![*k; *n]).collect();
            assert_eq!(read.knots, expected, "{name}");
            let scale = BigInt::from(LEVEL).pow(DEGREE as u32);
            for span in 0..fit.spans as i64 {
                for part in [1, 4] {
                    let at = 8 * span + part;
                    let p = point_of(&read.control_points, &read.knots, DEGREE, at);
                    for c in on(&m, e).cylinders() {
                        assert!(within(&p, &scale, &c, gap), "{name}: {at}/8 past {gap:e}");
                    }
                }
            }
        }
    }
}

/// **The gap proven of a coarse fit is over the widest one found on it, and under four times it.**
/// A Bernstein coefficient stands over the polynomial: what a fit matched at a span's ends leaves
/// goes as `t³(1 − t)³`, whose one coefficient is 64/20 of its height.
#[test]
fn the_proven_gap_is_close_over_the_widest_found() {
    let scale = BigInt::from(LEVEL).pow(DEGREE as u32);
    for (name, m, s) in solids() {
        for e in fitted(&m, s).1.into_keys() {
            let arc = on(&m, e);
            for spans in [4, 16, 32] {
                let fit = PairSpline::joined(&arc.fit(NonZeroUsize::new(spans).unwrap()));
                let (knots, times) = fit.knots();
                let knots: Vec<f64> = knots
                    .iter()
                    .zip(&times)
                    .flat_map(|(k, n)| vec![*k; *n])
                    .collect();
                for c in arc.cylinders() {
                    let gap = fit.off(&Round::of(&c).unwrap()).expect("a proven gap");
                    let points: Vec<B3> = (0..=8 * spans as i64)
                        .map(|at| point_of(&fit.control_points, &knots, DEGREE, at))
                        .collect();
                    assert!(
                        points.iter().all(|p| within(p, &scale, &c, gap)),
                        "{name}, {spans} spans: past {gap:e}"
                    );
                    assert!(
                        !points.iter().all(|p| within(p, &scale, &c, gap / 4.0)),
                        "{name}, {spans} spans: {gap:e} is idle"
                    );
                }
            }
        }
    }
}

/// **The fit is carried on until it is the numbers' rounding that is left**: on these solids within
/// eight spacings of the largest coordinate written.
#[test]
fn the_fit_is_carried_to_the_rounding_of_its_numbers() {
    for (name, m, s) in solids() {
        for fit in fitted(&m, s).1.values() {
            let gap = fit.gap.expect("a proven gap");
            assert!(
                gap <= 16.0 * fit.spacing(),
                "{name}: {gap:e} at {} spans",
                fit.spans
            );
        }
    }
}

/// **A doubling that gains nothing does not end the search** while the gap is wider than rounding:
/// a pair that passes close by a singular point holds one gap over several doublings, until the
/// spans are as short as the bend.
#[test]
fn a_doubling_that_gains_nothing_does_not_end_the_search() {
    let mut m = Model::new();
    let s = cylinder_common(&mut m, CylinderPairOf::square([100_000, 90_000], 9_999));
    let (_, fits) = fitted(&m, s);
    assert_eq!(fits.len(), 2);
    let mut held = false;
    for (&e, fit) in &fits {
        let round = on(&m, e).cylinders().map(|c| Round::of(&c).unwrap());
        let at = |spans| {
            let fit = PairSpline::joined(&on(&m, e).fit(NonZeroUsize::new(spans).unwrap()));
            round
                .iter()
                .map(|c| fit.off(c).unwrap())
                .fold(0.0, f64::max)
        };
        let gaps: Vec<f64> = (4..8).map(|k| at(1 << k)).collect();
        held |= gaps.windows(2).any(|w| w[1] > w[0] / 2.0);
        assert_eq!(fit.spans, MOST);
        assert!(fit.gap.unwrap() < 1e-5, "{:?}", fit.gap);
    }
    assert!(held, "no doubling here gains nothing");
}
