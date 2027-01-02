//! `PairArc` — a stretch of the curve two cylinders share, the axes not parallel.

use crate::Cylinder;
use crate::gauss::gauss;
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use nacre_exact::{Field, Num, NumDef};
use nacre_math::{Point3, Vector3};

/// The degree of the span [`PairArc::fit`] gives, odd: half of a span's control points come from
/// each of its ends.
#[doc(hidden)]
pub const PAIR_FIT_DEGREE: usize = 5;

/// How many derivatives a span of that degree matches at an end.
#[doc(hidden)]
pub const PAIR_FIT_ORDER: usize = (PAIR_FIT_DEGREE - 1) / 2;

const _: () = assert!(PAIR_FIT_DEGREE % 2 == 1);

/// **Which of the two angles comes to one end of the curve's cosines** ([`PairArc`]): at the
/// highest end an angle comes to `0`, at the lowest to `π`.
///
/// `Both` is a singular point: the two cylinders touch and cross there, and a stretch ends at it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum PairReach {
    First,
    Second,
    Both,
}

/// **One run of a stretch**: a part of it where neither sine changes sign, and which way it goes.
///
/// Both angles are monotone over a run, and a pair of signs names at most one run of the whole
/// curve ([`PairArc`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub struct PairRun {
    /// `sin φ > 0` on the first cylinder.
    pub first: bool,
    /// `sin φ > 0` on the second cylinder. The crossing of a ruling of the first that is the upper
    /// along the first axis has it, and the lower has not.
    pub second: bool,
    /// The first cylinder's angle grows along the stretch.
    pub forward: bool,
}

/// An end of a stretch, and the coordinates it is given there.
#[derive(Clone, Copy, Debug, PartialEq)]
#[doc(hidden)]
pub enum PairEnd {
    /// Where its run starts or stops by itself: a singular point, or a place one of the two sines
    /// is zero.
    Joint(Point3),
    /// Inside its run.
    Inside(Point3),
}

impl PairEnd {
    fn point(self) -> Point3 {
        match self {
            PairEnd::Joint(p) | PairEnd::Inside(p) => p,
        }
    }
}

/// **A stretch of the curve two cylinders share**, evaluated from the two cylinders and from what
/// stands between them: nothing in it is sampled or fitted.
///
/// **The angles.** With unit axes `u₁`, `u₂`, take `n = u₁ × u₂` normalized, the direction of the
/// common perpendicular, and its feet on the axes, the second `δ·n` from the first. On cylinder
/// `i` the angle `φᵢ` is measured from `n`, right-handed about `uᵢ`: its sine is along `uᵢ × n`.
/// A pair of angles is a point of the curve exactly where the two cylinders agree along `n`,
///
/// ```text
/// r₁ cos φ₁ − r₂ cos φ₂ = δ,
/// ```
///
/// and across `n` they agree at the height `(r₂ sin φ₂ − r₁ sin φ₁ cos α)/sin α` on the first
/// axis, `α` the angle between the axes — no root is taken for it.
///
/// **The runs.** In the two cosines that is one segment of the square `[−1, 1]²`, rising, and the
/// curve lies over it once for each pair of signs of the sines: at most four runs. The segment
/// leaves the square at its highest end where an angle is `0` and at its lowest where one is `π`,
/// and the run goes on into the one with that angle's sine reversed. Which
/// angle it is at each end is what the whole curve is made of:
/// - one angle at both ends: it goes round, the other stays on its side, and the curve is two
///   loops of two runs;
/// - one at the highest end and the other at the lowest: neither goes round, and the curve is one
///   loop of all four runs;
/// - both at one end, where the curve crosses or touches itself: the loops are cut there.
///
/// **The parameter** is regular over every run, through the joints and up to a singular point,
/// because the equation is a conic in the half angles. With `x` and `y` the two angles, either
/// way round, and `δ′` the equation's right-hand side for `y` less `x`,
///
/// ```text
/// r_y sin²(y/2) = (r_y − r_x − δ′)/2 + r_x sin²(x/2)
/// r_y cos²(y/2) = (r_y − r_x + δ′)/2 + r_x cos²(x/2).
/// ```
///
/// Where one angle goes round it is `x`, the smaller cylinder's, and the parameter. Both constants
/// are positive, but one is zero where the curve has a singular point: the root is then `x`'s own
/// sine or cosine times `√(r_x/r_y)`, and stays smooth. Where neither goes round, with `y` about
/// `0` and `x` about `π`, the sum `r_y sin²(y/2) + r_x cos²(x/2) = (r_y + r_x − δ′)/2` is an
/// ellipse, and its angle the parameter. Both sine and cosine of a half angle are roots of a sum
/// of what is not negative, so neither is got from the other.
///
/// The branches it runs through are read exactly off the two cylinders where it is made. Its numbers
/// are the two cylinders', and how the two stand to one another is read off what they round.
// The `PairReach`es, the runs, and whether an end is a joint are handed in, from the exact pair:
// nothing here compares `δ` with the radii to choose a curve, a branch or a direction, or to call
// an end singular. An end inside its run is placed by its angles and held to that run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairArc {
    cylinders: [Cylinder; 2],
    ends: [Point3; 2],
    /// Per cylinder, whether the stretch has a run with a negative sine and one with a positive.
    sides: [[bool; 2]; 2],
    frame: Frame,
    chart: Chart,
    /// The chart's parameter where the stretch starts, which way it goes (`±1`), and how far.
    from: f64,
    way: f64,
    length: f64,
}

/// **What stands between two cylinders** ([`PairArc`]), read off their statements: no motion of
/// the two together changes it.
///
/// Where the axes are nearly parallel, or the radii nearly as far apart as the axes, each of these
/// is a small difference of large numbers. Two rounded cylinders hold none of its digits; the
/// statements hold them all.
#[derive(Clone, Copy, Debug, PartialEq)]
#[doc(hidden)]
pub struct PairBetween {
    /// The cosine and sine of the angle of `n` about the first axis, from its `ref_dir`.
    perpendicular: [f64; 2],
    /// Of the angle between the axes.
    sin: f64,
    /// The height of the common perpendicular's foot on the first axis over its origin, times `sin`.
    foot: f64,
    /// `r₂ − r₁` less `δ`, and with `δ`.
    gaps: [f64; 2],
}

impl PairBetween {
    /// `None` where the axes are parallel, or a number has no interval.
    pub fn of<N: Num>([a, b]: [&nacre_exact::Cylinder<N>; 2]) -> Option<PairBetween> {
        /// The bits each number is read at. What its terms cancel past them is a zero here, and a
        /// gap of zero where the curve has none is refused ([`PairArc::new`]).
        const PREC: usize = 256;
        /// How many bits of `n`'s and of `foot`'s terms may cancel within that.
        const LOST: f64 = 60.0;
        let dot = NumDef::dot;
        let length = |v: &[NumDef; 3]| dot(v, v).sqrt().expect("a sum of squares");
        let cross = |a, b| nacre_exact::cross3(a, b).expect("stated numbers multiply");
        let stated = |v: [N; 3]| v.map(|x| x.stated());
        let [ua, ub, x] = [a.dir(), b.dir(), a.ref_dir()].map(stated);
        let n = cross(&ua, &ub);
        if n.iter().all(NumDef::is_nought) {
            return None;
        }
        let w: [NumDef; 3] = {
            let [a, b] = [a, b].map(|c| stated(c.origin()));
            core::array::from_fn(|i| b[i].sub(&a[i]))
        };
        let (la, lb, ln, lx) = (length(&ua), length(&ub), length(&n), length(&x));
        let delta = dot(&w, &n).div(&ln)?;
        let apart = b.r2().stated().sqrt()?.sub(&a.r2().stated().sqrt()?);
        let numbers = [
            dot(&x, &n).div(&ln.mul(&lx))?,
            dot(&cross(&ua, &x), &n).div(&la.mul(&ln).mul(&lx))?,
            ln.div(&la.mul(&lb))?,
            dot(&w, &cross(&ub, &n)).div(&lb.mul(&ln))?,
            apart.sub(&delta),
            apart.add(&delta),
        ];
        let mut read = NumDef::close_f64s(&numbers, PREC)?;
        // `n`'s terms cancel as far as the sine is small, and `foot`'s twice as far.
        let lost = -read[2].log2();
        if lost.is_finite() && lost > LOST {
            read = NumDef::close_f64s(&numbers, PREC + 2 * lost as usize)?;
        }
        let [c, s, sin, foot, less, more] = read;
        let size = c.hypot(s);
        Some(PairBetween {
            perpendicular: [c / size, s / size],
            sin,
            foot,
            gaps: [less, more],
        })
    }
}

#[cfg(any(test, feature = "test-util"))]
impl PairBetween {
    /// [`PairBetween::of`] two cylinders that are what their `f64`s say.
    pub fn said(pair: &[Cylinder; 2]) -> Option<PairBetween> {
        let num = NumDef::of_f64;
        let [a, b] = pair.each_ref().map(|c| {
            let (origin, dir) = (c.axis().origin(), c.axis().direction());
            let [origin, dir, across] = [origin.as_array(), dir.as_array(), c.ref_dir().as_array()];
            let r = num(c.radius());
            nacre_exact::Cylinder::stated_in(
                origin.map(num),
                dir.map(num),
                across.map(num),
                r.mul(&r),
            )
            .expect("a cylinder")
        });
        PairBetween::of([&a, &b])
    }
}

/// The two axes about their common perpendicular ([`PairArc`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Frame {
    n: Vector3,
    /// `uᵢ × n`.
    across: [Vector3; 2],
    /// Of the angle between the axes.
    cos: f64,
    sin: f64,
    /// [`PairBetween`]'s.
    foot: f64,
    gaps: [f64; 2],
}

impl Frame {
    /// `None` where no `f64` says how far the axes are from parallel.
    fn new([a, b]: &[Cylinder; 2], between: &PairBetween) -> Option<Frame> {
        if between.sin <= 0.0 {
            return None;
        }
        let [ua, ub] = [a, b].map(|c| c.axis().direction());
        let (x, [c, s]) = (a.ref_dir(), between.perpendicular);
        let n = x * c + ua.cross(x) * s;
        let across = ua.cross(n);
        let (cos, sin) = (ua.dot(ub), between.sin);
        Some(Frame {
            n,
            across: [across, across * cos + ua * sin],
            cos,
            sin,
            foot: between.foot,
            gaps: between.gaps,
        })
    }

    /// `1 − |cos α|`.
    fn versine(&self) -> f64 {
        self.sin * self.sin / (1.0 + self.cos.abs())
    }

    fn delta(&self) -> f64 {
        (self.gaps[1] - self.gaps[0]) / 2.0
    }

    /// The sizes in `[0, π]` of `p`'s angles on cylinder `i` from `n` and from `−n`, `p` being on
    /// the side of it whose sine is positive where `positive`. What rounding puts across that side
    /// is held to its edge. Near `π` the second is the one with digits left.
    ///
    /// Any point of the axis gives them. The foot is a worse one than the cylinder's own origin:
    /// beside a much larger cylinder, or on nearly parallel axes, it is far off and rounds by that.
    fn angles(&self, i: usize, cylinder: &Cylinder, p: Point3, positive: bool) -> [f64; 2] {
        let w = p - cylinder.axis().origin();
        let sine = w.dot(self.across[i]);
        let sine = if positive { sine } else { -sine }.max(0.0);
        let cosine = w.dot(self.n);
        [sine.atan2(cosine), sine.atan2(-cosine)]
    }
}

/// The half angles over the parameter ([`PairArc`]); `x` and `y` are cylinders by index.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Chart {
    x: usize,
    kind: Kind,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// The parameter is `x`. `y` keeps the sign `side` of its sine, and `sin(y/2)`, `cos(y/2)`
    /// are the two rows over `x/2`.
    Round { side: f64, rows: [Row; 2] },
    /// The parameter is the ellipse's angle `t`: `sin(y/2) = big[0]·sin t` and
    /// `cos(x/2) = big[1]·cos t`, and `cos(y/2)`, `sin(x/2)` are rows over `cos t`, `sin t`.
    Oval { big: [f64; 2], rows: [Row; 2] },
}

/// `√(constant + scale·s²)` for a sine or cosine `s`.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Row {
    Clear {
        constant: f64,
        scale: f64,
    },
    /// The constant is zero in truth: the root is `factor·s`, `factor` with the sign `s` keeps.
    Singular {
        factor: f64,
    },
}

impl Row {
    fn over(self, s: Series) -> Series {
        match self {
            Row::Clear { constant, scale } => (s * s * scale + constant).sqrt(),
            Row::Singular { factor } => s * factor,
        }
    }
}

/// An angle's cosine and sine, and its half's.
#[derive(Clone, Copy, Debug)]
struct Angle {
    cos: Series,
    sin: Series,
    half_sin: Series,
    half_cos: Series,
}

impl Angle {
    fn twice(half_sin: Series, half_cos: Series) -> Angle {
        Angle {
            cos: half_cos * half_cos - half_sin * half_sin,
            sin: half_sin * half_cos * 2.0,
            half_sin,
            half_cos,
        }
    }
}

impl Chart {
    /// How far the parameter goes over one run.
    fn width(&self) -> f64 {
        match self.kind {
            Kind::Round { .. } => PI,
            Kind::Oval { .. } => FRAC_PI_2,
        }
    }

    /// The first cylinder's angle, then the second's, about `t` along a parameter that goes at
    /// `way`.
    fn angles(&self, t: f64, way: f64) -> [Angle; 2] {
        let (x, y) = match self.kind {
            Kind::Round { side, rows } => {
                let (half_sin, half_cos) = Series::sin_cos(t / 2.0, way / 2.0);
                let (sin, cos) = Series::sin_cos(t, way);
                (
                    Angle {
                        cos,
                        sin,
                        half_sin,
                        half_cos,
                    },
                    Angle::twice(rows[0].over(half_sin) * side, rows[1].over(half_cos)),
                )
            }
            Kind::Oval { big, rows } => {
                let (s, c) = Series::sin_cos(t, way);
                (
                    Angle::twice(rows[1].over(s), c * big[1]),
                    Angle::twice(s * big[0], rows[0].over(c)),
                )
            }
        };
        if self.x == 0 { [x, y] } else { [y, x] }
    }
}

impl PairArc {
    /// The stretch of the curve `first` and `second` share that goes through `runs` in order, from
    /// `ends[0]` to `ends[1]`. `reach` is the [`PairReach`] at the highest end of the cosines, then
    /// at the lowest.
    ///
    /// The first run holds the start and the last the end: a stretch inside one run names it once,
    /// one that goes past the end of a run names the next, and one that comes round into its first
    /// run again names that run twice. A whole loop is all of its runs between two joints, or all
    /// of them and the first again from a point inside to itself.
    ///
    /// **From an exact reading.** For stated axis directions `m`, `m′`, each a positive multiple
    /// of its cylinder's, origins `o`, `o′`, `c = m × m′`, and a point `P` of the curve:
    /// `cos φ₁` has the sign of `(P − o)·c` and `sin φ₁` of `(P − o)·(m × c)`; `cos φ₂` that of
    /// `(P − o′)·c` and `sin φ₂` of `(P − o′)·(m′ × c)`. The arcs of `nacre_exact`'s `pair_curve`
    /// are of the first cylinder's rulings, in the direction `φ₁` grows, and `Branch::upper` is
    /// `second`. Then:
    /// - an arc's turn is where `sin φ₂ = 0`: it is at the highest end where `cos φ₂ > 0` and at the
    ///   lowest where `cos φ₂ < 0`, and that end's reach is `Second`. A singular point is at the
    ///   highest end where `cos φ₁ > 0`, else at the lowest, and the reach there is `Both`. An end
    ///   with neither is `First`;
    /// - a branch is one run where its arc goes between the two ends, and two, parted at the
    ///   ruling `sin φ₁ = 0` inside the arc, where the arc is every ruling or comes back to the
    ///   end it left. In the arc's direction `first` holds going from the highest end to the
    ///   lowest and not going back, and a branch run against its arc has its runs in the opposite
    ///   order. `forward` is the piece's own flag for the branch;
    /// - the ruling that parts two runs is an end's joint as a turn is.
    ///
    /// `None` where the numbers do not carry what is given:
    /// - the axes are nearer parallel than an `f64` says;
    /// - the radii and `δ` do not leave the constants above positive where `reach` says they are —
    ///   a pair nearer a singular one than `between` tells;
    /// - the two ends of a stretch inside one run are not in the stated order;
    /// - the runs do not follow one another, or go through a singular point or more than once
    ///   round.
    #[doc(hidden)]
    pub fn new(
        first: Cylinder,
        second: Cylinder,
        between: &PairBetween,
        reach: [PairReach; 2],
        runs: &[PairRun],
        ends: [PairEnd; 2],
    ) -> Option<PairArc> {
        let cylinders = [first, second];
        let frame = Frame::new(&cylinders, between)?;
        let start = *runs.first()?;
        // Towards the lowest end both cosines fall.
        let falls = |run: &PairRun| run.forward == run.first;
        let sides_of = |run: &PairRun| [run.first, run.second];

        let round = !matches!(
            reach,
            [PairReach::First, PairReach::Second] | [PairReach::Second, PairReach::First]
        );
        let x = match reach {
            [PairReach::First, PairReach::Second] => 1,
            [PairReach::Second, PairReach::First] => 0,
            _ => usize::from(reach.contains(&PairReach::Second)),
        };
        let y = 1 - x;

        // The parameter's runs are the intervals `[k, k + 1]` of its width; it leaves the highest
        // end upwards in an even one and comes to it in an odd one.
        let side = |i: usize| sides_of(&start)[i];
        let k: i32 = match (round, side(x), side(y)) {
            (true, true, _) => 0,
            // A loop cut at the lowest end alone goes through the highest.
            (true, false, _) if reach[1] == PairReach::Both && reach[0] != PairReach::Both => -1,
            (true, false, _) => 1,
            (false, true, true) => 0,
            (false, false, true) => 1,
            (false, false, false) => 2,
            (false, true, false) => 3,
        };
        let even = |k: i32| k.rem_euclid(2) == 0;
        let step: i32 = if falls(&start) == even(k) { 1 } else { -1 };
        let last = k + step * i32::try_from(runs.len() - 1).ok()?;
        for (i, run) in (0..).zip(runs) {
            let k = k + step * i;
            let expected = if round {
                [even(k), side(y)]
            } else {
                [matches!(k.rem_euclid(4), 0 | 3), k.rem_euclid(4) < 2]
            };
            let [on_x, on_y] = expected;
            let goes_down = (step > 0) == even(k);
            if [sides_of(run)[x], sides_of(run)[y]] != [on_x, on_y] || falls(run) != goes_down {
                return None;
            }
            if k != last && reach[usize::from(goes_down)] == PairReach::Both {
                return None;
            }
        }
        let loop_runs = if round { 2 } else { 4 };
        let again = runs.len() > loop_runs;
        let inside = ends.iter().all(|e| matches!(e, PairEnd::Inside(_)));
        if runs.len() > loop_runs + 1 || (again && !inside) {
            return None;
        }

        let (rx, ry) = (cylinders[x].radius(), cylinders[y].radius());
        // `r_y − r_x` less and plus the right-hand side.
        let [less, more] = if y == 1 {
            [frame.gaps[1], frame.gaps[0]]
        } else {
            [-frame.gaps[1], -frame.gaps[0]]
        };
        let positive = |v: f64| (v > 0.0 && v.is_finite()).then_some(v);
        let kind = if round {
            // The half of the parameter's sine and cosine over the middle of the first run, which
            // is their sign up to a singular point.
            let (s, c) = ((f64::from(k) + 0.5) * FRAC_PI_2).sin_cos();
            let ratio = rx / ry;
            let clear = |constant: f64| {
                positive(constant / ry).map(|constant| Row::Clear {
                    constant,
                    scale: ratio,
                })
            };
            let singular = |of: f64| Row::Singular {
                factor: ratio.sqrt().copysign(of),
            };
            let rows = match reach.map(|r| r == PairReach::Both) {
                [false, false] => [clear(less / 2.0)?, clear(more / 2.0)?],
                [true, false] => [singular(s), clear(more / 2.0)?],
                [false, true] => [clear(less / 2.0)?, singular(c)],
                [true, true] => [singular(s), singular(c)],
            };
            Kind::Round {
                side: if side(y) { 1.0 } else { -1.0 },
                rows,
            }
        } else {
            // `(r_y + r_x − δ′)/2`, from the smaller radius: the larger may swallow it.
            let sum = positive(if rx < ry {
                rx + less / 2.0
            } else {
                ry - more / 2.0
            })?;
            let row = |constant: f64, r: f64| {
                positive(constant / 2.0 / r).map(|constant| Row::Clear {
                    constant,
                    scale: sum / r,
                })
            };
            Kind::Oval {
                big: [(sum / ry).sqrt(), (sum / rx).sqrt()],
                rows: [row(more, ry)?, row(-less, rx)?],
            }
        };
        let chart = Chart { x, kind };

        let width = chart.width();
        // How far from the highest end a point of a run is, in the parameter.
        let depth = |p: Point3, run: &PairRun| {
            let on = |i: usize| frame.angles(i, &cylinders[i], p, sides_of(run)[i]);
            if round {
                on(x)[0]
            } else {
                let (sin, cos) = ((on(y)[0] / 2.0).sin(), (on(x)[1] / 2.0).sin());
                (sin * ry.sqrt()).atan2(cos * rx.sqrt())
            }
        };
        let place = |end: PairEnd, k: i32, run: &PairRun, starts: bool| {
            let edge = |up: bool| f64::from(k + i32::from(up)) * width;
            match end {
                PairEnd::Joint(_) => edge((step > 0) != starts),
                PairEnd::Inside(p) if even(k) => edge(false) + depth(p, run),
                PairEnd::Inside(p) => edge(true) - depth(p, run),
            }
        };
        let from = place(ends[0], k, &start, true);
        let to = place(ends[1], last, &runs[runs.len() - 1], false);
        let way = f64::from(step);
        let mut length = positive((to - from) * way)?;
        if again {
            // The end is not past the start in truth.
            length = length.min(TAU);
        }
        Some(PairArc {
            cylinders,
            ends: ends.map(PairEnd::point),
            sides: [0, 1].map(|i| [false, true].map(|s| runs.iter().any(|r| sides_of(r)[i] == s))),
            frame,
            chart,
            from,
            way,
            length,
        })
    }

    /// The two cylinders, in the order given.
    #[inline]
    pub fn cylinders(&self) -> [Cylinder; 2] {
        self.cylinders
    }

    /// The coordinates the stretch was given at its start and its end.
    #[inline]
    pub fn ends(&self) -> [Point3; 2] {
        self.ends
    }

    /// The parameter where the stretch ends; it starts at `0`. A whole loop is `2π` long.
    #[inline]
    pub fn length(&self) -> f64 {
        self.length
    }

    /// **How finely the numbers tell the place of the point at `t`**: half a spacing of the largest
    /// number it is added up from, and as far as it goes while the parameter moves by half a
    /// spacing of its own. That is under `16`, where half a spacing is `8` halves of `ε`.
    #[doc(hidden)]
    pub fn rounding_at(&self, t: f64) -> f64 {
        let f = &self.frame;
        let at = self.chart.angles(self.from + self.way * t, self.way);
        let p = self.placed(&at);
        // What the height is the difference of.
        let terms = if self.nearly_one() {
            [0.0; 2]
        } else {
            self.sines(&at).map(|s| s.0[0] / f.sin)
        };
        let most = |most: f64, c: f64| most.max(c.abs());
        let place = p.iter().map(|c| c.0[0]).chain(terms);
        let size = place.fold((f.foot / f.sin).abs(), most);
        let speed = p.iter().map(|c| c.0[1] / self.way).fold(0.0, most);
        f64::EPSILON / 2.0 * (size + 8.0 * speed)
    }

    /// The point at `t`, for `t` from `0` to [`PairArc::length`].
    pub fn point_at(&self, t: f64) -> Point3 {
        let p = self.at(t);
        Point3::from_array(p.map(|c| c.0[0]))
    }

    /// The derivatives of [`PairArc::point_at`] in `t`, the first, the second and so on. The first
    /// is not zero anywhere on the stretch.
    #[doc(hidden)]
    pub fn derivatives_at(&self, t: f64) -> [Vector3; PAIR_FIT_ORDER] {
        let p = self.at(t);
        let mut factorial = 1.0;
        core::array::from_fn(|j| {
            factorial *= (j + 1) as f64;
            Vector3::from_array(p.map(|c| c.0[j + 1] * factorial))
        })
    }

    /// **How deep the whole curve goes**: the depth of a point of it is how far its parameter is
    /// from the highest end of the cosines, from `0` there to this at the lowest.
    ///
    /// The cosines are functions of the depth alone, so the depth is what the runs share: at one
    /// depth there is a point for each pair of signs of the sines, and they stand on two rulings of
    /// either cylinder, one on each side of the common perpendicular. With the two cylinders the
    /// other way round the perpendicular is reversed and the highest end is the lowest: what is at
    /// depth `u` here is at `depth_span() − u` there.
    #[doc(hidden)]
    pub fn depth_span(&self) -> f64 {
        self.chart.width()
    }

    /// The depth of the point at `t` ([`PairArc::depth_span`]).
    #[doc(hidden)]
    pub fn depth_at(&self, t: f64) -> f64 {
        let span = self.chart.width();
        let runs = (self.from + self.way * t) / span;
        let past = (runs - runs.floor()) * span;
        if (runs.floor() as i64).rem_euclid(2) == 0 {
            past
        } else {
            span - past
        }
    }

    /// Every `t` strictly inside the stretch whose point is at depth `u`, one for each run that
    /// comes there.
    #[doc(hidden)]
    pub fn places_at_depth(&self, u: f64) -> Vec<f64> {
        let span = self.chart.width();
        let ends = [self.from, self.from + self.way * self.length];
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let mut out = Vec::new();
        // The parameter goes down the runs of even number and up the odd ones.
        let mut run = (lo / span).floor() as i64;
        while run as f64 * span <= hi {
            let at = if run.rem_euclid(2) == 0 {
                run as f64 * span + u
            } else {
                (run + 1) as f64 * span - u
            };
            if lo < at && at < hi {
                out.push((at - self.from) * self.way);
            }
            run += 1;
        }
        out
    }

    /// The point at depth `u` of the run whose two sines are positive where `positive`, and the
    /// derivative there, down the run. The run need not be one of the stretch's.
    #[doc(hidden)]
    pub fn run_at_depth(&self, u: f64, positive: [bool; 2]) -> (Point3, Vector3) {
        let mut at = self.chart.angles(u, 1.0);
        // At a joint a sine is zero, and the side is the one it goes to.
        for (angle, up) in at.iter_mut().zip(positive) {
            if angle.sin.is_negative() == up {
                (angle.sin, angle.half_sin) = (angle.sin * -1.0, angle.half_sin * -1.0);
            }
        }
        let p = self.placed(&at);
        (
            Point3::from_array(p.map(|c| c.0[0])),
            Vector3::from_array(p.map(|c| c.0[1])),
        )
    }

    /// The angle of the point at `t` about each cylinder's axis, from its `ref_dir`. Not reduced to
    /// a turn.
    #[doc(hidden)]
    pub fn angles_at(&self, t: f64) -> [f64; 2] {
        let at = self.chart.angles(self.from + self.way * t, self.way);
        let from = self.perpendicular();
        [0, 1].map(|i| from[i] + at[i].sin.0[0].atan2(at[i].cos.0[0]))
    }

    /// The angles of the points at depth `u` about each cylinder's axis, from its `ref_dir`: the one
    /// with the positive sine, then the other. Not reduced to a turn.
    #[doc(hidden)]
    pub fn angles_at_depth(&self, u: f64) -> [[f64; 2]; 2] {
        let at = self.chart.angles(u, 1.0);
        let from = self.perpendicular();
        [0, 1].map(|i| {
            let size = at[i].sin.0[0].abs().atan2(at[i].cos.0[0]);
            [from[i] + size, from[i] - size]
        })
    }

    /// The common perpendicular's angle about each cylinder's axis, from its `ref_dir`.
    fn perpendicular(&self) -> [f64; 2] {
        self.cylinders.map(|c| {
            let (x, z) = (c.ref_dir(), c.axis().direction());
            self.frame.n.dot(z.cross(x)).atan2(self.frame.n.dot(x))
        })
    }

    /// The three coordinates about `t`.
    fn at(&self, t: f64) -> [Series; 3] {
        self.placed(&self.chart.angles(self.from + self.way * t, self.way))
    }

    /// The point at those half angles.
    fn placed(&self, at: &[Angle; 2]) -> [Series; 3] {
        let f = &self.frame;
        let r1 = self.cylinders[0].radius();
        let (cos1, sin1, height) = (at[0].cos, at[0].sin, self.height(at));
        let (origin, axis) = (
            self.cylinders[0].axis().origin(),
            self.cylinders[0].axis().direction(),
        );
        core::array::from_fn(|i| {
            cos1 * (r1 * f.n[i])
                + sin1 * (r1 * f.across[0][i])
                + height * axis[i]
                + origin.as_array()[i]
        })
    }

    /// The height on the first axis over its origin: `(a − b |cos α| + foot)/sin α`, with
    /// `a = r₂ sin φ₂` and `b = ±r₁ sin φ₁`, the sign `cos α`'s.
    fn height(&self, at: &[Angle; 2]) -> Series {
        (self.less(at) + self.frame.foot) * (1.0 / self.frame.sin)
    }

    /// `a − b |cos α|` ([`PairArc::height`]). Where [`PairArc::apart`] says `a − b` it is as well
    /// `(a − b) + b·(1 − |cos α|)`.
    fn less(&self, at: &[Angle; 2]) -> Series {
        let f = &self.frame;
        let [a, b] = self.sines(at);
        match self.apart(at) {
            Some(apart) => apart + b * f.versine(),
            None => a - b * f.cos.abs(),
        }
    }

    /// `a` and `b` of [`PairArc::height`].
    fn sines(&self, at: &[Angle; 2]) -> [Series; 2] {
        let [r1, r2] = self.cylinders.map(|c| c.radius());
        [at[1].sin * r2, at[0].sin * r1.copysign(self.frame.cos)]
    }

    /// Whether the two cylinders are near enough to one for [`PairArc::apart`]. Farther from it its
    /// terms are larger than `a` and `b`; near this bound neither form loses more than a few times
    /// what the other does.
    fn nearly_one(&self) -> bool {
        const NEARLY: f64 = 0.125;
        let [r1, r2] = self.cylinders.map(|c| c.radius());
        let [less, more] = self.frame.gaps;
        less.abs().max(more.abs()) <= NEARLY * r1.min(r2) && self.frame.versine() <= NEARLY
    }

    /// `a − b` ([`PairArc::height`]) where it is the small difference of two large numbers: on one
    /// side of two cylinders nearly one.
    ///
    /// In the half angles, `A`, `C` being `√(r₂/r₁)` times the second's sine and cosine and `B`, `D`
    /// the first's, `a − b` is `2r₁(AC − BD)`, and that is
    /// `r₁((A − B)(C + D) + (A + B)(C − D))`. What the cosines of the two angles agree in says
    /// `A² − B² = (r₂ − r₁ + δ)/2r₁` and `C² − D² = (r₂ − r₁ − δ)/2r₁`. So with
    /// `q = (A + B)/(C + D)` it is
    ///
    /// ```text
    /// ((r₂ − r₁ + δ)/q + (r₂ − r₁ − δ)·q)/2,
    /// ```
    ///
    /// and no two large numbers are taken from each other.
    fn apart(&self, at: &[Angle; 2]) -> Option<Series> {
        let f = &self.frame;
        let [r1, r2] = self.cylinders.map(|c| c.radius());
        let [less, more] = f.gaps;
        if !self.nearly_one() {
            return None;
        }
        let root = (r2 / r1).sqrt();
        let (b, d) = (at[0].half_sin, at[0].half_cos * 1.0f64.copysign(f.cos));
        let (mut a, mut c) = (at[1].half_sin * root, at[1].half_cos * root);
        if (a * c).is_negative() != (b * d).is_negative() {
            return None;
        }
        if a.is_negative() != b.is_negative() {
            (a, c) = (a * -1.0, c * -1.0);
        }
        // With no such gap the two are one number all along, and both may be zero.
        let over = |gap: f64, sum: Series| match gap {
            0.0 => Series::ZERO,
            _ => (Series::ZERO + gap).over(sum),
        };
        let (ab, cd) = (a + b, c + d);
        Some((over(more, ab) * cd + ab * over(less, cd)) * 0.5)
    }

    /// **Points of the stretch, each as its offset from [`PairArc::ends`]' first, with the small
    /// displacement toward the second that it stands for**: `Σ F(p)·dp` is `∫ F·dp` for any `F`
    /// smooth on the two cylinders. They come in no stated order.
    ///
    /// They are the Gauss points of panels of the parameter, and **no panel is longer than it is
    /// far from the nearest place the integrand is not analytic**. Those places are where the root
    /// of a [`Row::Clear`] is zero: off the real line by `unit·asinh √(constant/scale)`, at every
    /// other joint, with `unit` `2` where the root is over half the parameter and `1` where it is
    /// over the whole. A [`Row::Singular`] has none. The place then lies on an ellipse about the
    /// panel's ends of `ρ > 4.6`, and the rule's error, which falls as `ρ⁻⁴⁰`, is under the rounding.
    #[doc(hidden)]
    pub fn steps(&self) -> Vec<(Vector3, Vector3)> {
        let width = self.chart.width();
        let start = self.chart.angles(self.from, self.way);
        let ends = [self.from, self.from + self.way * self.length];
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let off = |row: Row, unit: f64| match row {
            Row::Clear { constant, scale } => unit * (constant / scale).sqrt().asinh(),
            Row::Singular { .. } => f64::INFINITY,
        };
        // At an even joint, then at an odd one.
        let off = match self.chart.kind {
            Kind::Round { rows, .. } => rows.map(|row| off(row, 2.0)),
            Kind::Oval { rows, .. } => [off(rows[1], 1.0), off(rows[0], 1.0)],
        };
        let mut out = Vec::new();
        let mut run = (lo / width).floor();
        while run * width < hi {
            let joints = [run * width, (run + 1.0) * width];
            let odd = usize::from(run.rem_euclid(2.0) != 0.0);
            let away = [off[odd], off[1 - odd]];
            let mut left = vec![[lo.max(joints[0]), hi.min(joints[1])]];
            while let Some([a, b]) = left.pop() {
                let near = (a - joints[0])
                    .hypot(away[0])
                    .min((joints[1] - b).hypot(away[1]));
                let mid = a + (b - a) / 2.0;
                if b - a > near && a < mid && mid < b {
                    left.extend([[mid, b], [a, mid]]);
                    continue;
                }
                out.extend(gauss(a, b).map(|(t, weight)| {
                    let at = self.chart.angles(t, self.way);
                    let along = self.placed(&at).map(|c| c.0[1]);
                    (
                        self.offset(&start, &at),
                        Vector3::from_array(along) * weight,
                    )
                }));
            }
            run += 1.0;
        }
        out
    }

    /// The way from the point at one pair of angles to the point at another, to the rounding of the
    /// larger of its own size and the smaller cylinder's, however large the other cylinder is; along
    /// the axes that is divided by the sine of the angle between them.
    ///
    /// Both circles go as far along `n`, which the smaller one tells the closer. Across it a circle
    /// goes `r·(s − s₀) = −r·(c − c₀)·(c + c₀)/(s + s₀)`: for the larger one the second is the
    /// closer, but where its sines are so small that dividing by them loses more than it saves.
    fn offset(&self, from: &[Angle; 2], to: &[Angle; 2]) -> Vector3 {
        let f = &self.frame;
        let r = self.cylinders.map(|c| c.radius());
        let small = usize::from(r[1] < r[0]);
        let whole = |at: &[Angle; 2]| at.each_ref().map(|h| [h.cos.0[0], h.sin.0[0]]);
        let (from_at, to_at) = (whole(from), whole(to));
        let rise = r[small] * (to_at[small][0] - from_at[small][0]);
        let across = [0, 1].map(|i| {
            let ([c0, s0], [c, s]) = (from_at[i], to_at[i]);
            if r[i] * (s + s0).powi(2) > 4.0 * r[small] {
                -rise * (c + c0) / (s + s0)
            } else {
                r[i] * (s - s0)
            }
        });
        let less = if self.nearly_one() {
            self.less(to).0[0] - self.less(from).0[0]
        } else {
            across[1] - across[0] * f.cos
        };
        let height = less / f.sin;
        f.n * rise + f.across[0] * across[0] + self.cylinders[0].axis().direction() * height
    }

    /// The larger of `p`'s distances to the two cylinders. This is how far `p` is from the two
    /// surfaces the curve is on, not from the stretch: it is zero anywhere on the whole curve they
    /// share. Closed-form and always finite.
    #[inline]
    pub fn distance(&self, p: Point3) -> f64 {
        let [a, b] = self.cylinders.map(|c| c.distance(p));
        a.max(b)
    }

    /// The stretch translated by `offset`. The angles and `δ` are kept as they are: read again from
    /// the translated origins they would round again.
    pub fn translated(self, offset: Vector3) -> PairArc {
        PairArc {
            cylinders: self.cylinders.map(|c| c.translated(offset)),
            ends: self.ends.map(|p| p + offset),
            ..self
        }
    }

    /// **A box that holds the stretch**: its least and greatest coordinates.
    ///
    /// The height on the first axis put into the point leaves, on world axis `e`,
    ///
    /// ```text
    /// foot₁ + r₁ cos φ₁ n + (r₂ sin φ₂ u₁ − r₁ sin φ₁ u₂)/sin α,
    /// ```
    ///
    /// or the same with `foot₂ + r₂ cos φ₂ n`. In either, the cosine and sine of one angle reach
    /// the root of the squares of what they are multiplied by, or `|r n|` alone where that sine
    /// keeps the sign that lowers it, and the other sine reaches one or zero. The two are both
    /// bounds, so the nearer holds.
    ///
    /// Each bound is moved out by what the rounding of [`PairArc::point_at`] and of the bound
    /// itself can be. The components of a unit vector, a sine and a cosine err by a few halves of
    /// `ε`, the largest being the second axis as the frame has it, `cos α u₁ − sin α (u₁ × n)`,
    /// under `12·ε/2`; the terms they go into are at most `|foot₁|`, `|δ|`, and `r₁` and `r₂` over
    /// `sin α` twice. All of it together is under `32·ε/2` of the sum of those, and is held here
    /// at `32ε` — loose, the safe direction.
    // It holds the stretch, not the control points of `PairArc::fit`.
    pub fn bounds(&self) -> [Point3; 2] {
        let f = &self.frame;
        let [r1, r2] = self.cylinders.map(|c| c.radius());
        let [u1, u2] = self.cylinders.map(|c| c.axis().direction());
        let foot = (self.cylinders[0].axis().point_at(f.foot / f.sin)).as_array();
        let bound = |i: usize, sign: f64| {
            // What `sin φ₁`, `sin φ₂` and the cosines are multiplied by, outward positive.
            let sines = [-sign * r1 * u2[i] / f.sin, sign * r2 * u1[i] / f.sin];
            // The most a sine alone, or with its cosine beside it, comes to.
            let open = |j: usize| self.sides[j][usize::from(sines[j] > 0.0)];
            let alone = |j: usize| if open(j) { sines[j].abs() } else { 0.0 };
            let with = |j: usize, r: f64| (r * f.n[i]).hypot(alone(j));
            let first = with(0, r1) + alone(1);
            let second = sign * f.delta() * f.n[i] + with(1, r2) + alone(0);
            let room =
                32.0 * f64::EPSILON * (foot[i].abs() + f.delta().abs() + 2.0 * (r1 + r2) / f.sin);
            foot[i] + sign * (first.min(second) + room)
        };
        [-1.0, 1.0].map(|sign| Point3::from_array([0, 1, 2].map(|i| bound(i, sign))))
    }

    /// **A Bézier span over a part of the stretch**, of degree [`PAIR_FIT_DEGREE`]: from the
    /// fraction `from` of its length to the fraction `to`, with the stretch's point and
    /// [`PAIR_FIT_ORDER`] derivatives at both, so two spans that meet are smooth there whatever
    /// their lengths. At `0` and `1` the control point is [`PairArc::ends`]' bit for bit.
    ///
    /// How far the span is from the two cylinders is not claimed: it falls with the span's
    /// `PAIR_FIT_DEGREE + 1`st power once the span is short beside the sharpest turn the stretch
    /// makes there, and near a singular pair one turn is sharp.
    #[doc(hidden)]
    pub fn fit(&self, from: f64, to: f64) -> [Point3; PAIR_FIT_DEGREE + 1] {
        let h = self.length * (to - from);
        let ends = [from, to].map(|t| self.at(self.length * t));
        // Control points `0..=PAIR_FIT_ORDER` from an end, a step `h` away from the other:
        // `P_k = Σ_j C(k, j)·(n − j)!/n!·hʲ·Dʲ`, and `Dʲ` is `j!` times the series' coefficient.
        let beside = |at: &[Series; 3], h: f64, k: usize| {
            Point3::from_array(at.map(|c| {
                let (mut sum, mut weight) = (0.0, 1.0);
                for (j, c) in c.0.iter().enumerate().take(k + 1) {
                    sum += weight * c;
                    weight *= h * (k - j) as f64 / (PAIR_FIT_DEGREE - j) as f64;
                }
                sum
            }))
        };
        core::array::from_fn(|k| match k {
            0 if from == 0.0 => self.ends[0],
            PAIR_FIT_DEGREE if to == 1.0 => self.ends[1],
            k if k <= PAIR_FIT_ORDER => beside(&ends[0], h, k),
            k => beside(&ends[1], -h, PAIR_FIT_DEGREE - k),
        })
    }
}

/// A value and its derivatives, each over its factorial: the start of its Taylor series.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Series([f64; PAIR_FIT_ORDER + 1]);

impl Series {
    /// The sine and cosine of an angle at `at` that grows at `rate`.
    fn sin_cos(at: f64, rate: f64) -> (Series, Series) {
        let (mut sin, mut cos) = ([0.0; PAIR_FIT_ORDER + 1], [0.0; PAIR_FIT_ORDER + 1]);
        (sin[0], cos[0]) = at.sin_cos();
        for j in 1..=PAIR_FIT_ORDER {
            sin[j] = rate * cos[j - 1] / j as f64;
            cos[j] = -rate * sin[j - 1] / j as f64;
        }
        (Series(sin), Series(cos))
    }

    const ZERO: Series = Series([0.0; PAIR_FIT_ORDER + 1]);

    /// The sign beside the place: a value of zero has the sign it goes to.
    fn is_negative(self) -> bool {
        let first = self.0.iter().find(|c| **c != 0.0);
        first.is_some_and(|c| *c < 0.0)
    }

    /// The value divided by is not zero.
    fn over(self, by: Series) -> Series {
        let mut out = [0.0; PAIR_FIT_ORDER + 1];
        for j in 0..=PAIR_FIT_ORDER {
            let known: f64 = (0..j).map(|i| out[i] * by.0[j - i]).sum();
            out[j] = (self.0[j] - known) / by.0[0];
        }
        Series(out)
    }

    /// The value is positive.
    fn sqrt(self) -> Series {
        let mut root = [0.0; PAIR_FIT_ORDER + 1];
        root[0] = self.0[0].sqrt();
        for j in 1..=PAIR_FIT_ORDER {
            let known: f64 = (1..j).map(|i| root[i] * root[j - i]).sum();
            root[j] = (self.0[j] - known) / (2.0 * root[0]);
        }
        Series(root)
    }
}

impl core::ops::Add for Series {
    type Output = Series;
    fn add(self, o: Series) -> Series {
        Series(core::array::from_fn(|j| self.0[j] + o.0[j]))
    }
}

impl core::ops::Sub for Series {
    type Output = Series;
    fn sub(self, o: Series) -> Series {
        Series(core::array::from_fn(|j| self.0[j] - o.0[j]))
    }
}

impl core::ops::Mul for Series {
    type Output = Series;
    fn mul(self, o: Series) -> Series {
        Series(core::array::from_fn(|j| {
            (0..=j).map(|i| self.0[i] * o.0[j - i]).sum()
        }))
    }
}

impl core::ops::Mul<f64> for Series {
    type Output = Series;
    fn mul(self, s: f64) -> Series {
        Series(self.0.map(|c| c * s))
    }
}

impl core::ops::Add<f64> for Series {
    type Output = Series;
    fn add(mut self, s: f64) -> Series {
        self.0[0] += s;
        self
    }
}

#[cfg(test)]
#[path = "tests/pair_arc.rs"]
mod tests;
