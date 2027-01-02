use super::*;
use PairReach::{Both, First, Second};
use nacre_exact::cylinder_pair::{AnchorAt, Arc, ArcEnd, PairCurve, Piece, PieceEnds, pair_curve};
use nacre_exact::{BigRat, CylinderRat, NumDef, Orient, Rat};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn cyl(origin: [f64; 3], dir: [f64; 3], radius: f64) -> Cylinder {
    let dir = Vector3::from_array(dir);
    let across = dir.any_perpendicular().unwrap();
    Cylinder::from_axis(Point3::from_array(origin), dir, across, radius).unwrap()
}

/// The arc of two cylinders that are what their `f64`s say.
fn arc_of(
    cylinders: [Cylinder; 2],
    reach: [PairReach; 2],
    runs: &[PairRun],
    ends: [PairEnd; 2],
) -> Option<PairArc> {
    let [a, b] = cylinders;
    PairArc::new(a, b, &PairBetween::said(&cylinders)?, reach, runs, ends)
}

fn run(first: bool, second: bool, forward: bool) -> PairRun {
    PairRun {
        first,
        second,
        forward,
    }
}

/// The runs from `start` on, `count` of them: each joint reverses the sine that is zero there.
fn walk(reach: [PairReach; 2], start: PairRun, count: usize) -> Vec<PairRun> {
    let mut runs = vec![start];
    while runs.len() < count {
        let mut next = *runs.last().unwrap();
        match reach[usize::from(next.forward == next.first)] {
            // Through `φ₁ = 0` or `π` the first angle goes on; at a turn it comes back.
            First => next.first = !next.first,
            Second => {
                next.second = !next.second;
                next.forward = !next.forward;
            }
            Both => panic!("a stretch ends at a singular point"),
        }
        runs.push(next);
    }
    runs
}

/// A stretch between two joints, whose end coordinates are the curve's own.
struct Row {
    name: &'static str,
    cylinders: [Cylinder; 2],
    reach: [PairReach; 2],
    start: PairRun,
    count: usize,
    off: f64,
}

impl Row {
    fn runs(&self) -> Vec<PairRun> {
        walk(self.reach, self.start, self.count)
    }

    fn given(&self, runs: &[PairRun], ends: [PairEnd; 2]) -> Option<PairArc> {
        let [a, b] = self.cylinders;
        arc_of([a, b], self.reach, runs, ends)
    }

    fn build(&self) -> PairArc {
        let joints = |ends: [Point3; 2]| {
            self.given(&self.runs(), ends.map(PairEnd::Joint))
                .expect(self.name)
        };
        let bare = joints([Point3::origin(); 2]);
        joints([0.0, bare.length()].map(|t| bare.point_at(t)))
    }
}

/// The rows, each with the farthest a sample of it is measured from either cylinder: two units in
/// the last place of the largest coordinate or so, which is 5e6 on the tilted nearly parallel row
/// and 1e3 on the last.
fn rows() -> Vec<Row> {
    let y = |d: f64| [0.0, d, 0.0];
    let slant = [3f64.sqrt() / 2.0, 0.0, 0.5];
    let a = cyl(y(0.0), Z, 5.0);
    let row = |name, first, second, reach, start, count, off| Row {
        name,
        cylinders: [first, second],
        reach,
        start,
        count,
        off,
    };
    let up = run(true, true, true);
    let low = run(true, false, true);
    let near = 5.0 * (1.0 - 1e-12);
    let hair = [1e-6f64.sin(), 0.0, 1e-6f64.cos()];
    let far = [
        cyl([1000.3, -999.1, 1001.7], [1.0, 2.0, 2.0], 3.0),
        cyl([1002.1, -997.4, 999.2], [2.0, -1.0, 3.0], 2.5),
    ];
    // The second axis is the first turned by 1e-6 about a direction across it.
    let tilted = [
        cyl([0.3, -0.7, 0.2], [1.0, 2.0, 2.0], 5.0),
        cyl([1.1, 0.4, -0.5], [1.0 + 2e-6, 2.0 + 1e-6, 2.0 - 2e-6], 2.0),
    ];
    vec![
        row(
            "through",
            a,
            cyl(y(1.0), X, 2.0),
            [Second; 2],
            low,
            2,
            1.8e-15,
        ),
        row(
            "slant",
            a,
            cyl(y(1.0), slant, 2.0),
            [Second; 2],
            low,
            2,
            1.8e-15,
        ),
        row(
            "slant swapped",
            cyl(y(1.0), slant, 2.0),
            a,
            [First; 2],
            up,
            2,
            2.7e-15,
        ),
        row(
            "eight",
            cyl(y(0.0), Z, 10.0),
            cyl(y(5.0), X, 5.0),
            [Both, Second],
            low,
            2,
            3.6e-15,
        ),
        row(
            "eight swapped",
            cyl(y(5.0), X, 5.0),
            cyl(y(0.0), Z, 10.0),
            [First, Both],
            run(false, true, true),
            2,
            3.6e-15,
        ),
        row("equal", a, cyl(y(0.0), X, 5.0), [Both; 2], up, 1, 1.8e-15),
        row(
            "nearly equal",
            cyl(y(0.0), Z, near),
            cyl(y(near - 5.0), X, 5.0),
            [Both, First],
            up,
            2,
            1.8e-15,
        ),
        row(
            "nearly parallel",
            a,
            cyl(y(1.0), hair, 2.0),
            [Second; 2],
            low,
            2,
            2.0e-15,
        ),
        row(
            "nearly parallel, tilted",
            tilted[0],
            tilted[1],
            [Second; 2],
            low,
            2,
            1.5e-9,
        ),
        row("far", far[0], far[1], [First, Second], low, 4, 1.7e-13),
    ]
}

fn named(name: &str) -> Row {
    rows().into_iter().find(|row| row.name == name).unwrap()
}

/// `count + 1` parameters from the start to the end.
fn sweep(arc: &PairArc, count: u32) -> impl Iterator<Item = f64> {
    let length = arc.length();
    (0..=count).map(move |i| length * (f64::from(i) / f64::from(count)))
}

fn largest(v: [f64; 3]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

#[test]
fn a_stretch_is_on_both_cylinders() {
    for row in rows() {
        let arc = row.build();
        let off = sweep(&arc, 5000)
            .map(|t| arc.distance(arc.point_at(t)))
            .fold(0.0, f64::max);
        assert!(off <= 1.5 * row.off, "{}: {off:e}", row.name);
        assert!(off >= 0.5 * row.off, "{}: {off:e}", row.name);
    }
}

/// Every run each pair of cylinders has, from both sides of both, either way: the points are on
/// the sides it says, the first angle goes the way it says, and no two samples are farther apart
/// than the speed between them allows.
#[test]
fn a_stretch_goes_through_its_runs_in_order() {
    let mut seen = 0;
    for row in rows() {
        for signs in 0..8 {
            let [a, b, c] = [1, 2, 4].map(|bit| signs & bit != 0);
            let start = run(a, b, c);
            for count in 1..=4 {
                // A longer walk goes through a singular point, or round again.
                let whole = match row.reach {
                    [First, First] | [Second, Second] => 2,
                    [Both, Both] => 1,
                    [First, Second] | [Second, First] => 4,
                    // Two runs from the singular point, one towards it.
                    [end, _] => 1 + usize::from((start.forward == start.first) == (end == Both)),
                };
                if count > whole {
                    continue;
                }
                let runs = walk(row.reach, start, count);
                let arc = row
                    .given(&runs, [PairEnd::Joint(Point3::origin()); 2])
                    .expect(row.name);
                seen += 1;
                let (length, f) = (arc.length(), arc.frame);
                for (i, run) in runs.iter().enumerate() {
                    for part in [0.1, 0.5, 0.9] {
                        let t = length * (i as f64 + part) / count as f64;
                        let (p, d) = (arc.point_at(t), arc.derivatives_at(t)[0]);
                        let sine =
                            [0, 1].map(|j| (p - arc.cylinders[j].axis().origin()).dot(f.across[j]));
                        assert_eq!(
                            sine.map(|s| s > 0.0),
                            [run.first, run.second],
                            "{}",
                            row.name
                        );
                        let axis = arc.cylinders()[0].axis().direction();
                        let turning = axis.cross(p - arc.cylinders[0].axis().origin()).dot(d);
                        assert_eq!(turning > 0.0, run.forward, "{} {run:?}", row.name);
                    }
                }
                let steps: Vec<f64> = sweep(&arc, 4000).collect();
                for w in steps.windows(2) {
                    let gone = (arc.point_at(w[1]) - arc.point_at(w[0])).norm();
                    let speed = arc.derivatives_at((w[0] + w[1]) / 2.0)[0].norm();
                    assert!(
                        speed > 0.0 && gone <= 1.5 * speed * (w[1] - w[0]),
                        "{}",
                        row.name
                    );
                }
            }
        }
    }
    assert_eq!(seen, 156);
}

/// The point and the first two derivatives at a parameter, from sixty digits: the two angles by
/// inverse cosines and sines of the equation, the height from the two directions across the second
/// axis, and the derivatives by differences at 1e-20.
type Known = (&'static str, f64, [[f64; 3]; 3]);

#[rustfmt::skip]
#[allow(clippy::excessive_precision)]
const KNOWN: &[Known] = &[
    ("through", 0.0, [[-4.0, 3.0, -4.898587196589413e-16], [-3.6739403974420594e-16, -4.898587196589413e-16, -2.0], [-1.5, -2.0, 4.898587196589413e-16]]),
    ("through", 0.7, [[-4.312852532264645, 2.5296843745689768, -1.2884353744753825], [-0.7557260096581255, -1.2884353744753825, -1.5296843745689765], [-0.3798950073620574, -1.5296843745689765, 1.2884353744753825]]),
    ("through", PI, [[-4.898979485566356, -1.0, 2.4492935982947064e-16], [-4.9995996217394874e-17, 2.4492935982947064e-16, 2.0], [-0.408248290463863, 2.0, -2.4492935982947064e-16]]),
    ("through", TAU, [[-4.0, 3.0, 0.0], [0.0, 0.0, -2.0], [-1.5, -2.0, 0.0]]),
    ("slant", 0.0, [[-4.0, 3.0, -2.309401076758504], [-3.6739403974420594e-16, -4.898587196589413e-16, -2.3094010767585034], [-1.5, -2.0, -0.8660254037844383]]),
    ("slant", 0.7, [[-4.312852532264645, 2.5296843745689768, -3.9777835910517494], [-0.7557260096581255, -1.2884353744753825, -2.2026459859748466], [-0.3798950073620574, -1.5296843745689765, 1.268424535809318]]),
    ("slant", PI, [[-4.898979485566356, -1.0, -2.8284271247461903], [-4.9995996217394874e-17, 2.4492935982947064e-16, 2.309401076758503], [-0.408248290463863, 2.0, -0.23570226039551617]]),
    ("slant", TAU, [[-4.0, 3.0, -2.3094010767585034], [0.0, 0.0, -2.309401076758503], [-1.5, -2.0, -0.8660254037844388]]),
    ("slant swapped", 0.0, [[4.898979485566356, -1.0, 2.8284271247461907], [0.0, 0.0, -2.309401076758503], [0.408248290463863, 2.0, 0.23570226039551587]]),
    ("slant swapped", 0.7, [[4.971864284484993, -0.5296843745689769, 1.3827501624481011], [0.13726522818235593, 1.288435374475382, -1.6870772544236678], [-0.1747146535247686, 1.529684374568977, 1.386885468329699]]),
    ("slant swapped", PI, [[4.0, 3.0, 2.309401076758503], [-1.8369701987210297e-16, 2.4492935982947064e-16, 2.309401076758503], [1.5, -2.0, 0.866025403784439]]),
    ("slant swapped", TAU, [[4.898979485566356, -1.0, 2.828427124746191], [-9.999199243478975e-17, -4.898587196589413e-16, -2.3094010767585034], [0.408248290463863, 2.0, 0.2357022603955153]]),
    ("eight", 0.0, [[-1.7319121124709865e-15, 10.0, -1.2246467991473533e-15], [-7.0710678118654755, -1.2246467991473533e-15, -5.0], [1.0824450702943666e-15, -5.0, 1.2246467991473533e-15]]),
    ("eight", 0.7, [[-4.704604271298765, 8.82421093642244, -3.221088436188456], [-6.041648174151607, -3.221088436188456, -3.8242109364224417], [2.7911549300162872, -3.8242109364224417, 3.221088436188456]]),
    ("eight", PI, [[-10.0, 3.749399456654644e-32, 6.123233995736766e-16], [2.2958450369665526e-48, 6.123233995736766e-16, 5.0], [5.624099209981966e-32, 5.0, -6.123233995736766e-16]]),
    ("eight", TAU, [[0.0, 10.0, 0.0], [7.0710678118654755, 0.0, -5.0], [0.0, -5.0, 0.0]]),
    ("eight swapped", 0.0, [[8.659560562354932e-16, 10.0, 6.123233995736766e-16], [7.0710678118654755, -6.123233995736766e-16, 5.0], [-5.412225351471833e-16, -5.0, -6.123233995736766e-16]]),
    ("eight swapped", 0.7, [[4.704604271298764, 8.824210936422443, 3.2210884361884555], [6.041648174151607, -3.2210884361884555, 3.8242109364224417], [-2.791154930016287, -3.8242109364224417, -3.2210884361884555]]),
    ("eight swapped", PI, [[10.0, 0.0, 0.0], [0.0, 0.0, -5.0], [-2.5e-40, 5.0, 0.0]]),
    ("eight swapped", TAU, [[8.659560562354932e-16, 10.0, -6.123233995736766e-16], [-7.0710678118654755, 6.123233995736766e-16, 5.0], [-5.412225351471833e-16, -5.0, 6.123233995736766e-16]]),
    ("equal", 0.0, [[0.0, 5.0, 0.0], [-5.0, 0.0, 5.0], [0.0, -5.0, 0.0]]),
    ("equal", 0.7, [[-3.221088436188455, 3.824210936422442, 3.221088436188455], [-3.824210936422442, -3.221088436188455, 3.824210936422442], [3.221088436188455, -3.824210936422442, -3.221088436188455]]),
    ("equal", PI, [[-6.123233995736766e-16, -5.0, 6.123233995736766e-16], [5.0, -6.123233995736766e-16, -5.0], [6.123233995736766e-16, 5.0, -6.123233995736766e-16]]),
    ("nearly equal", 0.0, [[0.0, 4.999999999995, 0.0], [-4.999999999995, 0.0, 4.9999999999975], [0.0, -4.999999999995, 0.0]]),
    ("nearly equal", 0.7, [[-3.221088436185234, 3.8242109364186185, 3.2210884361870593], [-3.8242109364186185, -3.221088436185234, 3.8242109364214514], [3.221088436185234, -3.8242109364186185, -3.2210884361842003]]),
    ("nearly equal", PI, [[-6.123233995730643e-16, -4.999999999995, 9.99955631464417e-06], [4.999999999995, -6.123233995730643e-16, -3.061752843349175e-10], [6.123233995730643e-16, 4.999999999995, 2500110.9262530934]]),
    ("nearly equal", TAU, [[1.2246467991461285e-15, 4.999999999995, 1.224646799146741e-15], [-4.999999999995, 1.2246467991461285e-15, -4.9999999999975], [-1.2246467991461285e-15, -4.999999999995, -1.2246467991458225e-15]]),
    ("nearly parallel", 0.0, [[-4.0, 3.0, -3999999.999998667], [-3.6739403974420594e-16, -4.898587196589413e-16, -2000000.0000003334], [-1.5, -2.0, -1499999.9999994994]]),
    ("nearly parallel", 0.7, [[-4.312852532264645, 2.5296843745689768, -5601287.906738805], [-0.7557260096581255, -1.2884353744753825, -2285410.384227105], [-0.3798950073620574, -1.5296843745689765, 908540.3671136663]]),
    ("nearly parallel", PI, [[-4.898979485566356, -1.0, -4898979.485564723], [-4.9995996217394874e-17, 2.4492935982947064e-16, 2000000.000000333], [-0.408248290463863, 2.0, -408248.29046372714]]),
    ("nearly parallel", TAU, [[-4.0, 3.0, -3999999.9999986663], [0.0, 0.0, -2000000.0000003332], [-1.5, -2.0, -1499999.9999994999]]),
    ("nearly parallel, tilted", 0.0, [[-1911539.1938650592, -3823070.453124706, -3823067.618519293], [-666666.6666228246, -1333333.3332456492, -1333333.3332456492], [-371392.48897082463, -742787.8637624109, -742784.7495831724]]),
    ("nearly parallel, tilted", 0.7, [[-2417884.2632200997, -4835761.301865726, -4835757.766344374], [-693229.4427293857, -1386460.91232409, -1386459.073883285], [354076.69646296004, 708150.5597650628, 708152.3156573292]]),
    ("nearly parallel, tilted", PI, [[-2038295.878430972, -4076591.441979239, -4076584.227096533], [666666.6666228245, 1333333.333245649, 1333333.333245649], [-219967.42685170352, -439930.19380644616, -439931.53390948515]]),
    ("nearly parallel, tilted", TAU, [[-1911539.193865059, -3823070.453124706, -3823067.6185192927], [-666666.6666228246, -1333333.3332456492, -1333333.3332456492], [-371392.48897082475, -742787.8637624113, -742784.7495831727]]),
    ("far", 0.0, [[1002.2482703318602, -999.946875826532, 998.955757577367], [-2.442275314851829, 1.2211376574259143, -3.6634129722777424], [-4.180038825268775, -0.5008838529449945, 2.6427936660920293]]),
    ("far", 0.7, [[1000.0371987935944, -999.158798383892, 997.5326753293645], [-2.967201634132528, 1.305415384575419, 0.16046470576177807], [3.1825080152172673, 1.504980198227141, 6.995974522324376]]),
    ("far", FRAC_PI_2, [[999.2692486617154, -997.3022400225944, 999.4337663444783], [1.3903263837891762, 2.7806527675783514, 2.7806527675783514], [4.7390430249676, 0.2502097533803848, -1.7985217664868303]]),
    ("far", TAU, [[1002.2482703318602, -999.946875826532, 998.955757577367], [-2.442275314851828, 1.2211376574259143, -3.6634129722777433], [-4.180038825268776, -0.5008838529449938, 2.642793666092027]]),
];

/// Joints, places between them, and singular ends, each to three units in the last place of the
/// largest coordinate there or of the derivative itself.
#[test]
fn the_derivatives_are_the_curves() {
    for (name, t, known) in KNOWN {
        let arc = named(name).build();
        let d = arc.derivatives_at(*t).map(|d| d.as_array());
        let got = [arc.point_at(*t).as_array(), d[0], d[1]];
        for (j, (got, value)) in got.iter().zip(known).enumerate() {
            let far = largest([0, 1, 2].map(|i| got[i] - value[i]));
            let ulps = far / f64::EPSILON / largest(*value).max(largest(known[0]));
            assert!(
                ulps <= 3.0,
                "{name} at {t}, derivative {j}: {far:e} is {ulps}"
            );
        }
    }
}

/// Sixth order, until the rounding of the control points stops it.
#[test]
fn a_chain_closes_on_the_curve_by_its_order() {
    // The farthest a sample inside a span is measured from either cylinder at 16, 64, 256 spans,
    // and at 1024, where what is left is rounding.
    let through = [2.1e-6, 7.5e-10, 1.9e-13, 2.7e-15];
    let eight = [2.4e-6, 7.1e-10, 1.8e-13, 5.3e-15];
    for (name, measured) in [
        ("through", through),
        ("slant", through),
        ("slant swapped", through),
        ("eight", eight),
        ("eight swapped", eight),
        ("equal", [6.1e-9, 1.5e-12, 1.8e-15, 1.8e-15]),
        ("nearly parallel", [2.1e-6, 7.5e-10, 1.9e-13, 3.6e-15]),
        ("far", [2.0e-5, 1.1e-8, 2.9e-12, 3.4e-13]),
    ] {
        let arc = named(name).build();
        let gap = |n: usize| gap(&arc, &fit(&arc, n));
        for (n, measured) in [16, 64, 256, 1024].into_iter().zip(measured) {
            let gap = gap(n);
            assert!(gap <= 1.5 * measured, "{name} at {n}: {gap:e}");
        }
        for (n, twice) in [(32, 64), (64, 128)] {
            let fell = gap(n) / gap(twice);
            assert!((54.0..=66.0).contains(&fell), "{name} at {n}: {fell}");
        }
    }
}

/// A pair 2e-5 of a radius from a singular one, and one 1e-12 from having a second singular point:
/// the stretch turns there within about the root of that, and spans longer than the turn miss the
/// curve by more than their length. The chain comes back only as they shorten.
#[test]
fn a_chain_past_a_near_singular_point_closes_late() {
    let near = Row {
        name: "near",
        cylinders: [cyl([0.0; 3], Z, 5.0), cyl([0.0, 1e-4, 0.0], X, 5.0)],
        reach: [First, Second],
        start: run(true, false, true),
        count: 4,
        off: 0.0,
    };
    for (row, measured) in [
        (near, [4.5e-2, 1.9e-6, 9.3e-10]),
        (named("nearly equal"), [4.1e2, 2.6e-1, 1.1e-3]),
    ] {
        let arc = row.build();
        for (n, measured) in [64, 1024, 4096].into_iter().zip(measured) {
            let gap = gap(&arc, &fit(&arc, n));
            let expected = 0.8 * measured..=1.2 * measured;
            assert!(expected.contains(&gap), "{} at {n}: {gap:e}", row.name);
        }
    }
}

#[test]
fn a_chain_has_the_given_ends_and_goes_on_through_its_joints() {
    for row in rows() {
        // Not the curve's own numbers, so that only a copy of them matches.
        let given = row.build().ends().map(|p| {
            Point3::from_array(
                p.as_array()
                    .map(|x| x + 4.0 * f64::EPSILON * x.abs().max(1.0)),
            )
        });
        let arc = row
            .given(&row.runs(), given.map(PairEnd::Joint))
            .expect(row.name);
        for spans in [1, 2, 7, 64] {
            let chain = fit(&arc, spans);
            let points = &chain;
            assert_eq!(points.len(), spans * PAIR_FIT_DEGREE + 1);
            assert_eq!([points[0], points[points.len() - 1]], given);
            for joint in (1..spans).map(|i| i * PAIR_FIT_DEGREE) {
                let (into, out) = (
                    points[joint] - points[joint - 1],
                    points[joint + 1] - points[joint],
                );
                let size = largest(points[joint].as_array()).max(1.0);
                assert!(
                    (into - out).norm() <= 16.0 * f64::EPSILON * size,
                    "{}",
                    row.name
                );
            }
        }
    }
}

/// Every stretch from a place inside a run to a place inside another, once round and less: it is
/// the part of the whole between them.
#[test]
fn an_end_inside_a_run_is_placed_there() {
    for row in rows() {
        let whole = row.build();
        let runs = row.runs();
        let (count, length) = (runs.len(), whole.length());
        let step = length / count as f64;
        // The nearer an end of a run, the more its angles say through a zero of a sine.
        for (i, a) in (0..count).flat_map(|i| [1e-9, 0.3, 0.8].map(|a| (i, a))) {
            for (j, b) in (0..count).flat_map(|j| [2e-9, 0.4, 0.9].map(|b| (j, b))) {
                let [s, t] = [(i, a), (j, b)].map(|(i, part)| (i as f64 + part) * step);
                let closed = !row.reach.contains(&Both);
                let past = t < s;
                if past && !closed {
                    continue;
                }
                let steps = if past { j + count - i } else { j - i };
                let ends = [s, t].map(|t| PairEnd::Inside(whole.point_at(t)));
                let runs = walk(row.reach, runs[i], steps + 1);
                let part = row.given(&runs, ends).expect(row.name);
                let gone = if past { t + length - s } else { t - s };
                // An ulp of the coordinates over the speed there; the slowest is about one.
                let room = 8.0 * f64::EPSILON * largest(whole.point_at(s).as_array()).max(10.0);
                assert!((part.length() - gone).abs() <= room, "{} {s} {t}", row.name);
            }
        }
        if !row.reach.contains(&Both) {
            let at = PairEnd::Inside(whole.point_at(0.3 * step));
            let round = walk(row.reach, runs[0], count + 1);
            assert_eq!(row.given(&round, [at; 2]).unwrap().length(), TAU);
        }
    }
}

/// A cylinder of small integers, stated and in `f64`.
struct Stated {
    exact: CylinderRat,
    near: Cylinder,
    origin: [i128; 3],
    dir: [i128; 3],
}

fn stated(origin: [i128; 3], dir: [i128; 3], ref_dir: [i128; 3], r: i128) -> Stated {
    let rat = |v: [i128; 3]| v.map(Rat::from_int);
    let near = |v: [i128; 3]| v.map(|x| x as f64);
    let r2 = BigRat::from_rat(Rat::from_int(r * r));
    Stated {
        exact: CylinderRat::new(rat(origin), rat(dir), rat(ref_dir), r2).unwrap(),
        near: Cylinder::from_axis(
            Point3::from_array(near(origin)),
            Vector3::from_array(near(dir)),
            Vector3::from_array(near(ref_dir)),
            r as f64,
        )
        .unwrap(),
        origin,
        dir,
    }
}

fn cross_int(a: [i128; 3], b: [i128; 3]) -> [i128; 3] {
    [(1, 2), (2, 0), (0, 1)].map(|(j, k)| a[j] * b[k] - a[k] * b[j])
}

/// The sign of `(p − o)·v`.
fn sign_along(p: &[NumDef; 3], o: [i128; 3], v: [i128; 3]) -> Orient {
    let int = |x: i128| NumDef::from(Rat::from_int(x));
    (0..3)
        .map(|i| p[i].sub(&int(o[i])).mul(&int(v[i])))
        .reduce(|a, b| a.add(&b))
        .unwrap()
        .sign()
}

fn near_point(p: &[NumDef; 3]) -> Point3 {
    Point3::from_array([0, 1, 2].map(|i| p[i].nearest_f64().unwrap()))
}

const SIGNS: [[bool; 2]; 4] = [[false, false], [false, true], [true, false], [true, true]];

/// The angle of `p` about `c`'s axis, from its `ref_dir`.
fn about(c: &Cylinder, p: Point3) -> f64 {
    let (x, z) = (c.ref_dir(), c.axis().direction());
    let d = p - c.axis().origin();
    d.dot(z.cross(x)).atan2(d.dot(x))
}

fn off_turn(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// **A depth's places are where the stretch is at it, and no others**: every parameter is among the
/// places of its own depth, and at each of them the curve is one of the four points of the depth,
/// going the way that point's run does.
#[test]
fn the_places_at_a_depth_are_the_stretchs_own() {
    for row in rows() {
        let (name, arc) = (row.name, row.build());
        for t in sweep(&arc, 97).filter(|&t| t > 0.0 && t < arc.length()) {
            let u = arc.depth_at(t);
            assert!((0.0..=arc.depth_span()).contains(&u), "{name}: {u}");
            let places = arc.places_at_depth(u);
            let own = |&s: &f64| (s - t).abs() < 1e-14 * (1.0 + arc.length());
            assert_eq!(places.iter().filter(|s| own(s)).count(), 1, "{name}: {t}");
            for s in places {
                let runs = SIGNS.map(|up| arc.run_at_depth(u, up));
                let p = arc.point_at(s);
                let near = |q: &(Point3, Vector3)| (q.0 - p).norm();
                let at = runs
                    .iter()
                    .min_by(|a, b| near(a).total_cmp(&near(b)))
                    .unwrap();
                let way = arc.derivatives_at(s)[0];
                // A point far along two axes that are nearly parallel is off by its coordinates' rounding.
                let slack = 40.0 * row.off + 8.0 * f64::EPSILON * largest(p.as_array());
                assert!(near(at) <= slack, "{name}: {:e}", near(at));
                let turn = way.cross(at.1).norm() / (way.norm() * at.1.norm());
                assert!(turn < 1e-6, "{name}: {turn:e}");
            }
        }
    }
}

/// **At one depth the four runs stand on two rulings of either cylinder**, those at the angles
/// given, and a parameter's angles are its point's.
#[test]
fn a_depths_points_stand_on_its_angles() {
    for row in rows() {
        let (name, arc) = (row.name, row.build());
        let cylinders = arc.cylinders();
        for k in 0..=24 {
            let u = arc.depth_span() * f64::from(k) / 24.0;
            let angles = arc.angles_at_depth(u);
            for up in SIGNS {
                let p = arc.run_at_depth(u, up).0;
                for (i, c) in cylinders.iter().enumerate() {
                    let slack = 1e-15 + 40.0 * row.off / c.radius();
                    let on = angles[i][usize::from(!up[i])];
                    let off = off_turn(about(c, p), on);
                    assert!(off <= slack, "{name}, {i}, {u}: {off:e}");
                    assert!(c.distance(p) <= 40.0 * row.off, "{name}, {i}: {up:?}");
                }
            }
        }
        for t in sweep(&arc, 64) {
            let (p, on) = (arc.point_at(t), arc.angles_at(t));
            for (i, c) in cylinders.iter().enumerate() {
                let off = off_turn(about(c, p), on[i]);
                assert!(
                    off <= 1e-15 + 40.0 * row.off / c.radius(),
                    "{name}: {off:e}"
                );
            }
        }
    }
}

/// **With the two cylinders the other way round the depth is counted from the other end.**
#[test]
fn a_swapped_pairs_depth_runs_the_other_way() {
    for name in ["slant", "eight"] {
        let (one, other) = (
            named(name).build(),
            named(&format!("{name} swapped")).build(),
        );
        assert_eq!(one.cylinders()[0], other.cylinders()[1], "{name}");
        let span = one.depth_span();
        assert!((span - other.depth_span()).abs() < 1e-14, "{name}");
        for k in 0..=24 {
            let u = span * f64::from(k) / 24.0;
            for up in SIGNS {
                let p = one.run_at_depth(u, up).0;
                let near = SIGNS
                    .map(|up| (other.run_at_depth(span - u, up).0 - p).norm())
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                assert!(near < 1e-13, "{name}, {u}: {near:e}");
            }
        }
    }
}

/// [`PairArc::new`]'s reading of the exact curve, on every piece of it: each piece comes to its
/// arcs' turns and singular points in its order, and is given its anchor.
#[test]
fn a_piece_of_the_exact_curve_is_a_stretch() {
    let x = [1, 0, 0];
    let (mut whole_pieces, mut reaches) = (0, Vec::new());
    for (r1, r2, d) in [(5, 2, 1), (10, 5, 5), (5, 5, 0), (5, 2, 4), (5, 4, 3)] {
        for (r1, r2) in [(r1, r2), (r2, r1)] {
            for (d, dir) in [(d, x), (-d, x), (d, [-2, 0, 1]), (-d, [1, 0, 3])] {
                for seam in [x, [0, 1, 0], [0, -1, 0], [-1, 2, 0], [-1, -1, 0]] {
                    let a = stated([0; 3], [0, 0, 1], seam, r1);
                    let b = stated([0, d, 0], dir, [0, 1, 0], r2);
                    check_pieces(&a, &b, &mut whole_pieces, &mut reaches);
                }
            }
        }
    }
    // Every shape there is: one angle at both ends, each at one, and a singular point at either.
    assert_eq!(reaches.len(), 9, "{reaches:?}");
    // Forty pairs a row: two loops, two lobes, four halves, and one loop on each of the last two.
    assert_eq!(whole_pieces, 40 * (2 + 2 + 4 + 1 + 1));
}

fn check_pieces(a: &Stated, b: &Stated, count: &mut usize, reaches: &mut Vec<[PairReach; 2]>) {
    let PairCurve::Curve {
        points,
        arcs,
        pieces,
    } = pair_curve(&a.exact, &b.exact)
    else {
        panic!("the axes are not parallel");
    };
    let c = cross_int(a.dir, b.dir);
    // Which end of the cosines an arc's end is at, `0` the highest, and its point.
    let end = |e: &ArcEnd| {
        let (at, from) = match e {
            ArcEnd::Turn { at, .. } => (at, b.origin),
            ArcEnd::Singular(i) => (&points[*i].at, a.origin),
        };
        let lowest = sign_along(at, from, c) == Orient::Negative;
        (usize::from(lowest), near_point(at))
    };
    let mut reach = [First; 2];
    for arc in &arcs {
        if let Arc::Between(ends) = arc {
            for e in ends {
                let singular = matches!(e, ArcEnd::Singular(_));
                reach[end(e).0] = if singular { Both } else { Second };
            }
        }
    }
    if !reaches.contains(&reach) {
        reaches.push(reach);
    }
    for Piece { branches, ends } in &pieces {
        *count += 1;
        // The runs, and the point before each and after the last where the exact curve names one.
        let mut runs: Vec<PairRun> = Vec::new();
        let mut named: Vec<Option<Point3>> = Vec::new();
        for (branch, forward) in branches {
            let (leaves, at) = match &arcs[branch.arc] {
                Arc::Round => (0, [None; 2]),
                Arc::Between([from, to]) => (end(from).0, [from, to].map(|e| Some(end(e).1))),
            };
            let twice = match &arcs[branch.arc] {
                Arc::Round => true,
                Arc::Between([from, to]) => end(from).0 == end(to).0,
            };
            let there = run(leaves == 0, branch.upper, *forward);
            let back = PairRun {
                first: !there.first,
                ..there
            };
            let mut own = if twice {
                vec![there, back]
            } else {
                vec![there]
            };
            let mut at = at;
            if !forward {
                own.reverse();
                at.reverse();
            }
            if named.is_empty() {
                named.push(at[0]);
            } else {
                assert_eq!(*named.last().unwrap(), at[0]);
            }
            named.extend(own.iter().skip(1).map(|_| None));
            named.push(at[1]);
            runs.extend(own);
        }
        let build = |runs: &[PairRun], ends| arc_of([a.near, b.near], reach, runs, ends);
        let whole = build(&runs, [PairEnd::Joint(Point3::origin()); 2]).expect("a piece");
        for (i, at) in named.iter().enumerate() {
            let p = whole.point_at(whole.length() * i as f64 / runs.len() as f64);
            if let Some(at) = at {
                assert!(largest((p - *at).as_array()) <= 1e-13, "{p:?} {at:?}");
            }
        }
        // Upper: up the first axis is out of the second cylinder.
        for (i, run) in runs.iter().enumerate() {
            let p = whole.point_at(whole.length() * (i as f64 + 0.5) / runs.len() as f64);
            let out = b.near.normal_toward(p).unwrap();
            assert_eq!(out.dot(a.near.axis().direction()) > 0.0, run.second);
        }
        let PieceEnds::Closed { anchor, at } = ends else {
            continue;
        };
        let (anchor, half) = (&points[*anchor].at, runs.len() / 2);
        let side = sign_along(anchor, a.origin, cross_int(a.dir, c));
        let starts = match at {
            AnchorAt::ArcStart => 0,
            AnchorAt::ArcEnd => half,
            AnchorAt::Seam => {
                // Inside its first branch, or where that parts.
                let own = runs.len() / branches.len();
                match side {
                    Orient::Zero if own == 1 => panic!("an end of the arc is no seam anchor"),
                    // One of the two rulings the runs part at; a round arc has both.
                    Orient::Zero => {
                        let lowest = sign_along(anchor, a.origin, c) == Orient::Negative;
                        usize::from(lowest == (runs[0].forward == runs[0].first))
                    }
                    side => (0..own)
                        .find(|i| runs[*i].first == (side == Orient::Positive))
                        .unwrap(),
                }
            }
        };
        let mut round = runs.clone();
        round.rotate_left(starts);
        let p = near_point(anchor);
        let joint = *at != AnchorAt::Seam || side == Orient::Zero;
        let ends = if joint {
            [PairEnd::Joint(p); 2]
        } else {
            round.push(round[0]);
            [PairEnd::Inside(p); 2]
        };
        let arc = build(&round, ends).expect("a closed piece");
        assert!((arc.length() - TAU).abs() <= 1e-15);
        assert!(largest((arc.point_at(0.0) - p).as_array()) <= 1e-13);
    }
}

/// What the numbers do not carry, and what does not follow, is no stretch.
#[test]
fn what_does_not_hold_together_is_refused() {
    let o = Point3::origin();
    let joints = [PairEnd::Joint(o); 2];
    let through = named("through");
    let runs = through.runs();
    assert!(through.given(&runs, joints).is_some());
    assert!(through.given(&[], joints).is_none());
    // The second run on the side, then the way, of no neighbour of the first.
    let [first, second] = [runs[0], runs[1]];
    assert!(through.given(&[first, first], joints).is_none());
    let wrong_way = run(second.first, second.second, !second.forward);
    assert!(through.given(&[first, wrong_way], joints).is_none());
    // Axes no `f64` tells from parallel.
    let [a, b] = through.cylinders;
    let between = PairBetween::said(&[a, b]).unwrap();
    let new = |between| PairArc::new(a, b, &between, through.reach, &runs, joints);
    assert!(new(between).is_some());
    assert!(
        new(PairBetween {
            sin: 0.0,
            ..between
        })
        .is_none()
    );
    // Round again between joints, and twice round.
    let again = walk(through.reach, first, 3);
    assert!(through.given(&again, joints).is_none());
    let inside = [PairEnd::Inside(through.build().point_at(1.0)); 2];
    assert!(through.given(&again, inside).is_some());
    assert!(
        through
            .given(&walk(through.reach, first, 4), inside)
            .is_none()
    );
    // The end before the start, inside one run.
    let arc = through.build();
    let ends = [2.0, 1.0].map(|t| PairEnd::Inside(arc.point_at(t)));
    assert!(through.given(&[first], ends).is_none());

    // Through a singular point.
    let eight = named("eight");
    let start = eight.runs()[1];
    let past = PairRun {
        second: !start.second,
        forward: !start.forward,
        ..start
    };
    assert!(eight.given(&[start], joints).is_some());
    assert!(eight.given(&[start, past], joints).is_none());

    // Radii and an offset that leave another shape than the one named, and a singular pair's under
    // a shape with no singular point.
    let up = [run(true, true, true)];
    for reach in [[First; 2], [First, Second], [Second, First]] {
        let [a, b] = through.cylinders;
        assert!(arc_of([a, b], reach, &up, joints).is_none(), "{reach:?}");
        let [a, b] = eight.cylinders;
        assert!(arc_of([a, b], reach, &up, joints).is_none(), "{reach:?}");
    }
    let [a, b] = eight.cylinders;
    assert!(arc_of([a, b], [Second; 2], &up, joints).is_none());

    // Nothing stands between parallel axes.
    let a = cyl([0.0; 3], Z, 5.0);
    let beside = cyl([0.0, 1.0, 0.0], Z, 2.0);
    assert!(PairBetween::said(&[a, beside]).is_none());
}

#[test]
fn a_box_holds_its_stretch() {
    for row in rows() {
        let runs = row.runs();
        for count in 1..=runs.len() {
            let arc = row
                .given(&runs[..count], [PairEnd::Joint(Point3::origin()); 2])
                .unwrap();
            let [low, high] = arc.bounds().map(|p| p.as_array());
            for t in sweep(&arc, 5000) {
                let p = arc.point_at(t).as_array();
                for i in 0..3 {
                    assert!(low[i] <= p[i] && p[i] <= high[i], "{} {i} at {t}", row.name);
                }
            }
        }
    }
}

/// The faces a stretch comes to are where the box is, and one of two loops is not in the other's.
#[test]
fn a_box_is_no_larger_than_its_terms() {
    // Along the first axis the slant pair reaches `(r₂ + r₁ cos α)/sin α` where the first sine
    // helps and `r₂/sin α` where it cannot.
    let tall = 9.0 / 3f64.sqrt();
    for (name, low, high) in [
        ("through", [-5.0, -1.0, -2.0], [0.0, 3.0, 2.0]),
        ("slant", [-5.0, -1.0, -tall], [0.0, 3.0, 4.0 / 3f64.sqrt()]),
        // The other loop, with the sine that cannot help the second's.
        (
            "slant swapped",
            [0.0, -1.0, -4.0 / 3f64.sqrt()],
            [5.0, 3.0, tall],
        ),
        ("eight", [-10.0, 0.0, -5.0], [0.0, 10.0, 5.0]),
    ] {
        let got = named(name).build().bounds().map(|p| p.as_array());
        for (got, known) in got.iter().zip([low, high]) {
            let far = largest([0, 1, 2].map(|i| got[i] - known[i]));
            assert!(far <= 1e-12, "{name}: {got:?} is not {known:?}");
        }
    }
}

#[test]
fn a_distance_is_the_larger_of_the_two() {
    let arc = named("through").build();
    // On the first cylinder and the second's axis; on both; off both.
    assert_eq!(arc.distance(Point3::from_array([0.0, 5.0, 0.0])), 2.0);
    assert_eq!(arc.distance(Point3::from_array([-4.0, 3.0, 0.0])), 0.0);
    assert_eq!(arc.distance(Point3::from_array([4.0, 3.0, 0.0])), 0.0);
    assert_eq!(arc.distance(Point3::from_array([0.0, 1.0, 0.0])), 4.0);
}

#[test]
fn a_translated_stretch_is_the_same_one_moved() {
    let offset = Vector3::from_array([1.25, -3.5, 0.1]);
    for row in rows() {
        let arc = row.build();
        let moved = arc.translated(offset);
        assert_eq!(moved.length(), arc.length());
        assert_eq!(moved.ends(), arc.ends().map(|p| p + offset));
        assert_eq!(
            moved.cylinders(),
            arc.cylinders().map(|c| c.translated(offset))
        );
        for t in sweep(&arc, 50) {
            assert_eq!(moved.derivatives_at(t), arc.derivatives_at(t));
            let far = largest((moved.point_at(t) - (arc.point_at(t) + offset)).as_array());
            let size = largest(arc.point_at(t).as_array()).max(4.0);
            assert!(far <= 2.0 * f64::EPSILON * size, "{} {far:e}", row.name);
        }
    }
}

/// The stretch in `spans` equal spans, each span's last point the next one's first.
fn fit(arc: &PairArc, spans: usize) -> Vec<Point3> {
    let at = |i: usize| i as f64 / spans as f64;
    let mut chain = vec![arc.fit(0.0, at(1))[0]];
    for i in 0..spans {
        chain.extend_from_slice(&arc.fit(at(i), at(i + 1))[1..]);
    }
    chain
}

/// The farthest a chain goes from the two cylinders, at 16 places inside each span.
fn gap(arc: &PairArc, chain: &[Point3]) -> f64 {
    let mut worst = 0f64;
    for span in chain.windows(PAIR_FIT_DEGREE + 1).step_by(PAIR_FIT_DEGREE) {
        for i in 0..16 {
            worst = worst.max(arc.distance(casteljau(span, (f64::from(i) + 0.5) / 16.0)));
        }
    }
    worst
}

fn casteljau(span: &[Point3], t: f64) -> Point3 {
    let mut p = span.to_vec();
    while p.len() > 1 {
        p = p.windows(2).map(|w| w[0].lerp(w[1], t)).collect();
    }
    p[0]
}

/// How far a stretch's steps are off what its ends say — `Σ dq = p₁ − p₀` and
/// `Σ pᵢ² dqᵢ = (p₁ᵢ³ − p₀ᵢ³)/3` — and off its two cylinders, over the size of its coordinates.
fn steps_off(arc: &PairArc) -> f64 {
    steps_off_to(arc, arc.ends()[1])
}

/// The same where the stretch goes to `end`.
fn steps_off_to(arc: &PairArc, end: Point3) -> f64 {
    let [p0, p1] = [arc.ends()[0], end].map(|p| p.as_array());
    let (mut sum, mut cube, mut off, mut size) = ([0.0; 3], [0.0; 3], 0.0f64, 1.0f64);
    for (q, dq) in arc.steps() {
        let p = arc.ends()[0] + q;
        off = off.max(arc.distance(p));
        for i in 0..3 {
            size = size.max(p[i].abs());
            sum[i] += dq[i];
            cube[i] += p[i] * p[i] * dq[i];
        }
    }
    (0..3).fold(off / size, |worst, i| {
        let third = |p: [f64; 3]| p[i].powi(3) / 3.0;
        let line = (sum[i] - (p1[i] - p0[i])).abs() / size;
        let cube = (cube[i] - (third(p1) - third(p0))).abs() / size.powi(3);
        worst.max(line).max(cube)
    })
}

/// **A stretch's steps sum to what its two ends say, and stand on it**: over every row, and over
/// pairs a gap away from touching on either side, where a root of the chart all but vanishes at a
/// joint — walked either way from every start, one run to a loop, and from inside a run round to
/// itself.
#[test]
fn the_steps_of_a_stretch_sum_to_what_its_ends_say() {
    for row in rows() {
        let off = steps_off(&row.build());
        assert!(off < 1e-13, "{}: {off:e}", row.name);
    }
    let gaps = |exps: &[i32]| -> Vec<f64> { exps.iter().map(|&e| 10f64.powi(-e)).collect() };
    let mut pairs = Vec::new();
    for gap in gaps(&[0, 2, 4, 8, 12]) {
        pairs.extend([3.0 - gap, 3.0 + gap].map(|d| (d, 2.0)));
    }
    pairs.extend(
        gaps(&[1, 8, 16, 24, 32, 40])
            .into_iter()
            .map(|gap| (gap, 5.0)),
    );
    let (mut seen, mut most) = ([0; 2], 0);
    for (d, radius) in pairs {
        let cylinders = [cyl([0.0; 3], Z, 5.0), cyl([0.0, d, 0.0], X, radius)];
        for code in 0..32 {
            let [a, b, c, e, f] = [0, 1, 2, 3, 4].map(|bit| code >> bit & 1 == 1);
            let row = |count| Row {
                name: "near",
                cylinders,
                reach: [a, b].map(|first| if first { First } else { Second }),
                start: run(c, e, f),
                count,
                off: 0.0,
            };
            let bare = |count| {
                let row = row(count);
                row.given(&row.runs(), [PairEnd::Joint(Point3::origin()); 2])
            };
            for count in 1..=5 {
                let row = row(count);
                let arc = match bare(count) {
                    // Between two joints: its ends are the curve's own there.
                    Some(arc) => {
                        let ends = [0.0, arc.length()].map(|t| PairEnd::Joint(arc.point_at(t)));
                        row.given(&row.runs(), ends)
                    }
                    // One run over a loop: round to a point inside its first run.
                    None if count > 1 => bare(1).and_then(|one| {
                        let p = one.point_at(0.3 * one.length());
                        row.given(&row.runs(), [PairEnd::Inside(p); 2])
                    }),
                    None => None,
                };
                let Some(arc) = arc else { continue };
                let off = steps_off(&arc);
                assert!(off < 1e-14, "{d} {radius}, {count} from {code}: {off:e}");
                seen[usize::from(arc.ends()[0] == arc.ends()[1])] += 1;
                most = most.max(arc.steps().len());
            }
        }
    }
    assert!(
        seen.iter().all(|&n| n > 50) && most > 5_000,
        "{seen:?} {most}"
    );
}

/// **A stretch round a small cylinder keeps the small one's precision however large the other is**:
/// the large one's axis is its radius away, so all of the curve is within a few units of the
/// origin, and the points it goes through are known there without the radius in them.
#[test]
fn the_steps_of_a_stretch_keep_the_smaller_cylinders_size() {
    // The rod along `x` is at the angle `a` where `y = cos a`, `z = sin a`, and there the large
    // cylinder, about `z` through `(−0.8R, −0.6R)`, is at `x = −(y² + 1.2·R·y)/(√(R² − (y + 0.6R)²) + 0.8R)`.
    let mut worst = 0.0f64;
    let mut seen = 0;
    for big in [1e1f64, 1e3, 1e6, 1e9, 1e12, 1e15].map(|b| b * 3.0) {
        let x = |y: f64| -(y * y / big + 1.2 * y) / ((1.0 - (y / big + 0.6).powi(2)).sqrt() + 0.8);
        for swap in [false, true] {
            let mut cylinders = [
                cyl([-0.8 * big, -0.6 * big, 0.0], Z, big),
                cyl([0.0; 3], X, 1.0),
            ];
            if swap {
                cylinders.swap(0, 1);
            }
            for code in 0..32 {
                let [a, b, c, e, f] = [0, 1, 2, 3, 4].map(|bit| code >> bit & 1 == 1);
                let row = |count| Row {
                    name: "small beside large",
                    cylinders,
                    reach: [a, b].map(|first| if first { First } else { Second }),
                    start: run(c, e, f),
                    count,
                    off: 0.0,
                };
                for count in 1..=2 {
                    let row = row(count);
                    let bare = row.given(&row.runs(), [PairEnd::Joint(Point3::origin()); 2]);
                    let Some(bare) = bare else { continue };
                    let ends = [0.0, bare.length()].map(|t| bare.point_at(t).as_array());
                    if ends[0][0].abs() > 10.0 {
                        continue; // the far side of the large one
                    }
                    // A run goes between the rod's rulings at `y = ±1`.
                    let [p0, p1] = ends.map(|p| [p[0], p[1].signum(), 0.0]);
                    let (mut sum, mut cube) = ([0.0; 3], [0.0; 3]);
                    let q1 = [x(p1[1]) - x(p0[1]), p1[1] - p0[1], p1[2] - p0[2]];
                    for (q, dq) in bare.steps() {
                        let (q, dq) = (q.as_array(), dq.as_array());
                        worst = worst.max((q[0] - (x(p0[1] + q[1]) - x(p0[1]))).abs());
                        worst = worst.max(((p0[1] + q[1]).hypot(p0[2] + q[2]) - 1.0).abs());
                        for i in 0..3 {
                            sum[i] += dq[i];
                            cube[i] += q[i] * q[i] * dq[i];
                        }
                    }
                    for i in 0..3 {
                        worst = worst.max((sum[i] - q1[i]).abs());
                        worst = worst.max((cube[i] - q1[i].powi(3) / 3.0).abs());
                    }

                    seen += 1;
                }
            }
        }
    }
    assert!(worst < 2e-15 && seen == 96, "{worst:e} {seen}");
}

/// **The same where a stretch starts and stops inside its runs, and the axes point anywhere**: a
/// rod of radius `1` about `x` and a large cylinder about `z`, which it goes into the side of, or
/// whose side it is half through all along so that the curve goes over the large one's edge.
#[test]
fn the_steps_between_two_inside_ends_keep_the_smaller_cylinders_size() {
    let turn = {
        let k = Vector3::from_array([1.0, 2.0, 3.0]).normalize().unwrap();
        let (s, c) = 0.7f64.sin_cos();
        move |v: Vector3| v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    };
    for half_in in [false, true] {
        let (mut worst, mut seen) = (0.0f64, 0);
        for big in [1e1f64, 1e3, 1e6, 1e9, 1e12].map(|b| b * 3.0) {
            // Along `x` at the height `y`, on the side of the large cylinder `side` says.
            let x = |y: f64, side: f64| {
                if half_in {
                    side * ((0.5 - y) * (2.0 * big - 0.5 + y)).sqrt()
                } else {
                    -(y * y / big + 1.2 * y) / ((1.0 - (y / big + 0.6).powi(2)).sqrt() + 0.8)
                }
            };
            let axis = if half_in {
                [0.0, 0.5 - big, 0.0]
            } else {
                [-0.8 * big, -0.6 * big, 0.0]
            };
            for code in 0..32 {
                let [turned, swap, c, e, f] = [0, 1, 2, 3, 4].map(|bit| code >> bit & 1 == 1);
                // Turned, the large axis rounds by its own size, and the curve over the edge
                // moves by the root of that: the points below would be on another one.
                if turned && half_in {
                    continue;
                }
                let to = |v: [f64; 3]| {
                    let v = Vector3::from_array(v);
                    if turned { turn(v) } else { v }
                };
                let made = |o: [f64; 3], d: [f64; 3], r| cyl(to(o).as_array(), to(d).as_array(), r);
                let mut cylinders = [made(axis, Z, big), made([0.0; 3], X, 1.0)];
                let mut dirs = [Z, X];
                if swap {
                    cylinders.swap(0, 1);
                    dirs.swap(0, 1);
                }
                let [large, rod] = if swap { [1, 0] } else { [0, 1] };
                let reach = match (half_in, swap) {
                    (true, _) => [First, Second],
                    (false, true) => [First; 2],
                    (false, false) => [Second; 2],
                };
                let [u, v] = dirs.map(Vector3::from_array);
                let n = u.cross(v);
                let across = [u.cross(n), v.cross(n)];
                let start = run(c, e, f);
                for count in 1..=2 {
                    let runs = walk(reach, start, count);
                    let sides = |run: &PairRun| {
                        let sine = [run.first, run.second].map(|s| if s { 1.0 } else { -1.0 });
                        (sine[large] * across[large][0], sine[rod] * across[rod][2])
                    };
                    if !half_in && sides(&start).0 < 0.0 {
                        continue; // the far side of the large one
                    }
                    let point = |y: f64, run: &PairRun| {
                        let (side, z) = sides(run);
                        [x(y, side), y, z * (1.0 - y * y).sqrt()]
                    };
                    let up = (start.forward == start.first) == (n[1] < 0.0);
                    let stop = match (count, up) {
                        (1, true) => 0.25,
                        (1, false) => -0.75,
                        _ => -0.5,
                    };
                    let (p0, p1) = (point(-0.25, &start), point(stop, &runs[count - 1]));
                    let given =
                        [p0, p1].map(|p| PairEnd::Inside(Point3::from_array(to(p).as_array())));
                    let arc = arc_of(cylinders, reach, &runs, given).unwrap();
                    // Along `x` the half-in curve is as long as the root of the large radius.
                    let long = if half_in { big.sqrt() } else { 1.0 };
                    let back = [X, [0.0, 1.0, 0.0], Z].map(to);
                    let own = |v: Vector3| back.map(|axis| v.dot(axis));
                    let mut sum = [0.0; 3];
                    for (q, dq) in arc.steps() {
                        let (q, dq) = (own(q), own(dq));
                        let y = p0[1] + q[1];
                        worst = worst.max((y.hypot(p0[2] + q[2]) - 1.0).abs());
                        let on = p0[0] + q[0];
                        worst = worst.max(if half_in {
                            (on * on / (2.0 * big - 0.5 + y) - (0.5 - y)).abs()
                        } else {
                            (on - x(y, 1.0)).abs()
                        });
                        for i in 0..3 {
                            sum[i] += dq[i];
                        }
                    }
                    for i in 0..3 {
                        let size = if i == 0 { long } else { 1.0 };
                        worst = worst.max((sum[i] - (p1[i] - p0[i])).abs() / size);
                    }
                    seen += 1;
                }
            }
        }
        assert!(worst < 3e-15 && seen == 160, "{half_in} {worst:e} {seen}");
    }
}

/// A pair from its statements, and the `f64` cylinders they round to.
fn rounded(pair: [[[NumDef; 3]; 3]; 2], r2: [NumDef; 2]) -> ([Cylinder; 2], PairBetween) {
    let v = |v: &[NumDef; 3]| v.each_ref().map(|c| c.nearest_f64().unwrap());
    let near = [0, 1].map(|i| {
        let [o, d, x] = pair[i].each_ref().map(v);
        let [d, x] = [d, x].map(Vector3::from_array);
        let r = r2[i].sqrt().unwrap().nearest_f64().unwrap();
        Cylinder::from_axis(Point3::from_array(o), d, x, r).unwrap()
    });
    let [a, b] = [0, 1].map(|i| {
        let [o, d, x] = pair[i].clone();
        nacre_exact::Cylinder::stated_in(o, d, x, r2[i].clone()).unwrap()
    });
    (near, PairBetween::of([&a, &b]).unwrap())
}

fn num(n: i128, d: i128) -> NumDef {
    NumDef::from(Rat::new(n, d).unwrap())
}

/// **Two cylinders nearly one share the curve their statements say**, however little of what stands
/// between them their `f64`s hold.
///
/// The second axis is the first turned by `s` at the height `0.4` and moved `0.7·s` across the turn,
/// and its squared radius is `0.4·s` more. In the first cylinder's frame, `x` toward the move and
/// `y` toward the turn, the curve is at the height `0.4 − (0.7·x + 0.2)/y` to the first order.
#[test]
fn two_cylinders_nearly_one_share_what_their_statements_say() {
    let axes = [[2, -2, 1], [2, 1, -2], [1, 2, 2]].map(|v: [i128; 3]| v.map(|c| num(c, 3)));
    let [x, y, z] = &axes;
    let on = |a: &[NumDef; 3], t: &NumDef, b: &[NumDef; 3]| -> [NumDef; 3] {
        core::array::from_fn(|i| a[i].add(&t.mul(&b[i])))
    };
    let from = [num(7, 3), num(-11, 7), num(5, 9)];
    let r2 = num(10, 9);
    for (k, back, rough) in [3u32, 6, 9, 12, 15, 16, 17, 36]
        .into_iter()
        .flat_map(|k| [(k, false, false), (k, true, false), (k, false, true)])
    {
        // A root in it, and no number that stands between is read but by its interval.
        let root = num(2, 1).sqrt().unwrap();
        let s = num(1, 10i128.pow(k)).mul(&if rough { root } else { num(1, 1) });
        let pivot = on(&on(&from, &num(2, 5), z), &s.mul(&num(7, 10)), x);
        let up = on(z, &s, y);
        let second = if back { up.map(|c| c.neg()) } else { up };
        let (near, between) = rounded(
            [
                [from.clone(), z.clone(), x.clone()],
                [pivot, second, x.clone()],
            ],
            [r2.clone(), r2.add(&s.mul(&num(2, 5)))],
        );
        let of =
            |v: &[NumDef; 3]| Vector3::from_array(v.each_ref().map(|c| c.nearest_f64().unwrap()));
        let (frame, origin) = (axes.each_ref().map(of), near[0].axis().origin());
        let own = |p: Point3| frame.map(|a| a.dot(p - origin));
        let size = 10f64.powi(-(k as i32));
        let mut seen = 0;
        for code in 0..16 {
            let [a, first, second, forward] = [0, 1, 2, 3].map(|bit| code >> bit & 1 == 1);
            // Where the two run side by side, each sine as the other; about an axis turned back it
            // is the reverse.
            if (first == second) == back {
                continue;
            }
            let reach = if a { [First, Second] } else { [Second, First] };
            let arc = |ends| {
                let run = [run(first, second, forward)];
                PairArc::new(near[0], near[1], &between, reach, &run, ends)
            };
            let Some(whole) = arc([PairEnd::Joint(Point3::origin()); 2]) else {
                continue;
            };
            let inside: Vec<Point3> = (sweep(&whole, 40).map(|t| whole.point_at(t)))
                .filter(|&p| own(p)[1].abs() > 0.5)
                .collect();
            for &p in &inside {
                let [x, y, z] = own(p);
                let off = (z - 0.4 + (0.7 * x + 0.2) / y).abs();
                assert!(
                    off < 20.0 * size + 1e-14,
                    "1e-{k} {back} {rough}: {off:e} at {x} {y}"
                );
            }
            // Put at two of them, it is there and its steps go from the one to the other.
            let ends = [inside[0], inside[inside.len() - 1]];
            let cut = arc(ends.map(PairEnd::Inside)).unwrap();
            for (t, p) in [0.0, cut.length()].into_iter().zip(ends) {
                let off = (cut.point_at(t) - p).norm();
                assert!(off < 1e-14, "1e-{k} {back} {rough}: {off:e}");
            }
            // Past the next joint, where they come to run on opposite sides.
            let two = walk(reach, run(first, second, forward), 2);
            let arc = |ends| PairArc::new(near[0], near[1], &between, reach, &two, ends);
            let both = arc([PairEnd::Joint(Point3::origin()); 2]).filter(|_| k <= 9);
            // The end is as the parameter has it: the numbers of a point so far along tell its
            // place on the curve no better than the curve is steep there.
            for by in [1e-6, 1e-3] {
                let Some(both) = both else { break };
                let past = both.point_at(whole.length() * (1.0 + by));
                let over = arc([inside[20], past].map(PairEnd::Inside)).unwrap();
                let off = steps_off_to(&over, over.point_at(over.length()));
                assert!(off < 1e-11, "1e-{k} {back} {rough}: over a joint {off:e}");
            }
            let off = steps_off(&cut);
            assert!(off < 1e-14, "1e-{k} {back} {rough}: steps {off:e}");
            seen += 1;
        }
        assert_eq!(seen, 4, "1e-{k} {back} {rough}");
    }
}

/// **And where their curve crosses itself it goes the way it goes beside it.**
///
/// The second cylinder's radius is `0.7·s` more than the first's `1`, and its axis is moved as much
/// toward `−x` and turned by `s`: they touch on the first's ruling `x = 1`, and the curve is at the
/// height `−0.7·tan(φ/2)` to the first order, `φ` the angle from there.
#[test]
fn a_singular_point_of_two_cylinders_nearly_one_has_its_way() {
    let axis = |v: [i128; 3]| v.map(|c| num(c, 1));
    for (k, back) in [3u32, 6, 9, 12, 15, 16, 17, 36]
        .into_iter()
        .flat_map(|k| [(k, false), (k, true)])
    {
        let s = num(1, 10i128.pow(k));
        let gap = s.mul(&num(7, 10));
        let way = num(if back { -1 } else { 1 }, 1);
        let r = num(1, 1).add(&gap);
        let (near, between) = rounded(
            [
                [axis([0; 3]), axis([0, 0, 1]), axis([1, 0, 0])],
                [
                    [gap.neg(), num(0, 1), num(0, 1)],
                    [num(0, 1), s.mul(&way), way.clone()],
                    axis([1, 0, 0]),
                ],
            ],
            [num(1, 1), r.mul(&r)],
        );
        // Turned back, the common perpendicular is the other way, and the two ends are swapped.
        let reach = if back { [Both, First] } else { [First, Both] };
        let size = 10f64.powi(-(k as i32));
        let mut seen = 0;
        for code in 0..8 {
            let [first, second, forward] = [0, 1, 2].map(|bit| code >> bit & 1 == 1);
            if (first == second) == back {
                continue;
            }
            let joints = [PairEnd::Joint(Point3::origin()); 2];
            let runs = [run(first, second, forward)];
            let arc = PairArc::new(near[0], near[1], &between, reach, &runs, joints);
            let Some(arc) = arc else { continue };
            let t = [0.0, arc.length()]
                .into_iter()
                .max_by(|a, b| {
                    let x = |t: &f64| arc.point_at(*t).as_array()[0];
                    x(a).total_cmp(&x(b))
                })
                .unwrap();
            let [d1, d2] = [0, 1].map(|j| arc.derivatives_at(t)[j].as_array());
            let off = [arc.point_at(t).as_array()[2], d1[2] / d1[1] + 0.35, d2[2]];
            let near = |x: &f64| x.abs() < 20.0 * size + 1e-14;
            assert!(off.iter().all(near), "1e-{k} {back}: {off:?}");
            seen += 1;
        }
        assert_eq!(seen, 4, "1e-{k} {back}");
    }
}

/// **What stands between is the axes' and not their statements'**: however long a direction is
/// stated, and however far off the axis a `ref_dir` leans. A number too small for an `f64` is zero
/// beside the rest, and no reason to have none of them.
#[test]
fn what_stands_between_is_read_off_any_statement() {
    let axis = |v: [i128; 3]| v.map(|c| num(c, 1));
    let of = |scale: f64, lean: i128, turn: &NumDef| {
        let by = NumDef::of_f64(scale);
        let by = by.mul(&by);
        let long = |v: [NumDef; 3]| v.map(|c| c.mul(&by));
        let a = nacre_exact::Cylinder::stated_in(
            axis([0; 3]),
            long(axis([0, 0, 1])),
            long([turn.clone(), num(2, 1), num(lean, 1)]),
            num(4, 1),
        );
        let b = nacre_exact::Cylinder::stated_in(
            [num(3, 1), num(1, 2), num(0, 1)],
            long(axis([2, 0, 1])),
            long(axis([1, 1, lean])),
            num(1, 1),
        );
        PairBetween::of([&a.unwrap(), &b.unwrap()]).unwrap()
    };
    // `n` is `y`, and the second axis is over the first's at the height `−3/2`.
    let plain = of(1.0, 0, &num(0, 1));
    assert_eq!(plain.perpendicular, [1.0, 0.0]);
    assert!((plain.foot + 1.5 * plain.sin).abs() < 1e-15);
    assert_eq!(plain.gaps, [-1.5, -0.5]);
    let tiny = NumDef::of_f64(1e-200);
    let turned = tiny.mul(&tiny);
    for scale in [1e-200, 1.0, 1e200] {
        for lean in [0, 7] {
            assert_eq!(of(scale, lean, &turned), plain, "{scale} {lean}");
        }
    }
}

/// **A cylinder far larger than the other takes nothing from it**, whichever comes first: the
/// statements put the large one's side a third inside the axis of the rod, and their numbers are no
/// whole ones.
#[test]
fn a_far_larger_cylinder_takes_nothing_from_the_curve() {
    let axis = |v: [i128; 3]| v.map(|c| num(c, 1));
    let big = num(10i128.pow(12), 3);
    let rod = [axis([0; 3]), axis([1, 0, 0]), axis([0, 0, 1])];
    let large = [
        [num(0, 1), num(1, 3).sub(&big), num(0, 1)],
        axis([0, 0, 1]),
        axis([1, 0, 0]),
    ];
    let r2 = [num(1, 1), big.mul(&big)];
    for swap in [false, true] {
        let (mut pair, mut r2) = ([rod.clone(), large.clone()], r2.clone());
        let mut reach = [Second, First];
        if swap {
            pair.swap(0, 1);
            r2.swap(0, 1);
            reach = [First, Second];
        }
        let (near, between) = rounded(pair, r2);
        let joints = [PairEnd::Joint(Point3::origin()); 2];
        let mut seen = 0;
        for code in 0..8 {
            let [c, e, f] = [0, 1, 2].map(|bit| code >> bit & 1 == 1);
            for reach in [reach, [reach[1], reach[0]]] {
                let Some(arc) =
                    PairArc::new(near[0], near[1], &between, reach, &[run(c, e, f)], joints)
                else {
                    continue;
                };
                // A run goes from the rod's far side to where it comes to the large one's.
                let gone: f64 = arc.steps().iter().map(|(_, dq)| dq.as_array()[1]).sum();
                let off = (gone.abs() - 4.0 / 3.0).abs();
                assert!(off < 1e-14, "{swap} {gone}");
                seen += 1;
            }
        }
        assert!(seen > 0, "{swap}");
    }
}
