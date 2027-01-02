//! The B-spline a file writes for the curve two cylinders share: Part 21 has no name for the curve
//! itself, so it is fitted here, and how far the numbers written stand from the two is proven.
//!
//! **One fit is read by both** the writer and the uncertainty ([`Fits`]), so what is proven is
//! proven of what is written.

use crate::uncertainty::{Round, V3, half_ulp, hp, sub, upper, v3};
use nacre_exact::HpBounded;
use nacre_geom::{PAIR_FIT_DEGREE, PAIR_FIT_ORDER, PairArc};
use nacre_store::Handle;
use nacre_topo::Edge;
use std::collections::HashMap;

/// The spline of each edge on two cylinders' curve, fitted once.
pub(crate) type Fits = HashMap<Handle<Edge>, PairSpline>;

const DEGREE: usize = PAIR_FIT_DEGREE;
/// How often a knot between two spans repeats: the spans meet with as many derivatives as each
/// matches, so the spline is one smooth curve and not a chain.
const INNER: usize = DEGREE - PAIR_FIT_ORDER;

/// Within how many half spacings of the largest coordinate a gap is taken for the rounding of the
/// numbers themselves.
const ROUNDING: f64 = 16.0;

/// How many times what the curve's own numbers tell a place by ([`PairArc::rounding_at`]) a span may
/// stand from it. Under eight the two are one: the span's ends and the place are each rounded over
/// several steps.
const STRAY: f64 = 16.0;

/// The least part of the stretch a span is, so that every knot is a whole number of it and every
/// difference of two an `f64`, and no two knots are neighbouring ones, which a reader may take for
/// one. A stretch's own end is a vertex's numbers, and beside one that stands along the curve from
/// where the curve's numbers put it no span is short enough.
const SHORTEST: f64 = f64::EPSILON;

type Bezier<T> = [T; DEGREE + 1];

/// A non-rational B-spline of [`DEGREE`], its spans as long as the curve lets each be.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct PairSpline {
    /// Where the spans meet and the two ends, in fractions of the stretch: whole numbers of
    /// [`SHORTEST`]. A reader's tolerance on a parameter is an absolute number, so the range is one.
    pub(crate) knots: Vec<f64>,
    pub(crate) control_points: Vec<[f64; 3]>,
    /// No point of it stands further from either of the two cylinders it was fitted to; `None`
    /// where that was not proven.
    pub(crate) gap: Option<f64>,
}

/// A part of the stretch between two fractions of its length, and the span fitted to it.
struct Part {
    from: f64,
    to: f64,
    bezier: Bezier<[f64; 3]>,
}

impl PairSpline {
    /// **The spline of `arc` whose numbers can get no nearer: a span is halved until it is as near
    /// the two cylinders as the numbers go and halving it no longer halves its gap.** One rule for
    /// every span, so a sharp turn is cut fine and what is beside it is not.
    ///
    /// As the numbers go is the rounding of the coordinates, or twice what the span's own ends stand
    /// off, where the curve's numbers are worse than that: a span is held at its ends and gets no
    /// nearer than they are.
    ///
    /// Not halving is not enough by itself: until a span is as short as the turn inside it, halving
    /// it may gain nothing.
    ///
    /// What a file states and [`PairSpline::gap`] proves is how far off the two cylinders it is.
    /// Where the two are nearly one that says little of where on them it is, so a span is halved as
    /// well until it is beside the curve ([`Part::strays`]), as near as the curve's own numbers go.
    pub(crate) fn of(arc: &PairArc) -> PairSpline {
        let on = arc.cylinders().map(|c| Round::of(&c));
        let near = match &on {
            [Some(a), Some(b)] => Near::to(&[a, b]),
            _ => None,
        };
        let whole = Part::of(arc, 0.0, 1.0);
        let parts = match &near {
            Some(near) => PairSpline::parts(arc, whole, near),
            None => vec![whole],
        };
        let mut spline = PairSpline::joined(&parts);
        spline.gap = near.and_then(|near| spline.off(&near));
        spline
    }

    /// The spans of [`PairSpline::of`], in order. A span whose halves' gaps cannot be proven is let
    /// be, and [`PairSpline::off`] has the last word.
    fn parts(arc: &PairArc, whole: Part, near: &Near) -> Vec<Part> {
        let reach = arc.bounds().into_iter().flat_map(|p| p.as_array());
        let rounding = ROUNDING * half_ulp(reach.fold(0.0, |most, c| c.abs().max(most)));
        // The two halves of a span that is cut.
        let cut = |part: &Part, gap: f64| -> Option<[(Part, f64); 2]> {
            if part.to - part.from <= SHORTEST {
                return None;
            }
            let mid = f64::midpoint(part.from, part.to);
            let halves = [(part.from, mid), (mid, part.to)].map(|(from, to)| {
                let half = Part::of(arc, from, to);
                let gap = near.span(&half.points()?)?;
                Some((half, gap))
            });
            let [Some(before), Some(after)] = halves else {
                return None;
            };
            let gains = before.1.max(after.1) < gap / 2.0;
            let [start, end] = [&part.bezier[0], &part.bezier[DEGREE]].map(|p| near.point(p));
            let held = start?.max(end?);
            let far = gap > rounding && gap > 2.0 * held;
            (gains || far || part.strays(arc)).then_some([before, after])
        };
        let mut done = Vec::new();
        let gap = whole.points().and_then(|points| near.span(&points));
        let mut rest = vec![(whole, gap.unwrap_or(f64::INFINITY))];
        while let Some((part, gap)) = rest.pop() {
            match cut(&part, gap) {
                Some([before, after]) => rest.extend([after, before]),
                None => done.push(part),
            }
        }
        done
    }

    /// **The spans joined.** A joint's three control points are the blossom at the joint's knot three
    /// times over and twice the knot before, once each, and twice the one after. The first and the
    /// last are Bézier points of the two spans. The middle one either span gives, carried on past
    /// the joint by the other's length: with `c = (1 + by)·b − by·a`, `f(…, c)` is
    /// `(1 + by)·f(…, b) − by·f(…, a)`. The longer is read, so `by` is at most one.
    fn joined(parts: &[Part]) -> PairSpline {
        let (first, last) = (&parts[0], &parts[parts.len() - 1]);
        let mut control_points = first.bezier[..=PAIR_FIT_ORDER].to_vec();
        for pair in parts.windows(2) {
            let [before, after] = pair else {
                unreachable!()
            };
            let ([.., p3, p4, _], [_, q1, q2, ..]) = (&before.bezier, &after.bezier);
            let [one, other] = [before.to - before.from, after.to - after.from];
            let carried = |near: &[f64; 3], far: &[f64; 3], by: f64| {
                core::array::from_fn(|c| (1.0 + by) * near[c] - by * far[c])
            };
            let middle = if other <= one {
                carried(p4, p3, other / one)
            } else {
                carried(q1, q2, one / other)
            };
            control_points.extend([*p3, middle, *q2]);
        }
        control_points.extend_from_slice(&last.bezier[DEGREE - PAIR_FIT_ORDER..]);
        PairSpline {
            knots: core::iter::once(0.0)
                .chain(parts.iter().map(|part| part.to))
                .collect(),
            control_points,
            gap: None,
        }
    }

    /// The knots, and how often each repeats.
    pub(crate) fn knots(&self) -> (Vec<f64>, Vec<usize>) {
        let mut times = vec![INNER; self.knots.len()];
        times[0] = DEGREE + 1;
        times[self.knots.len() - 1] = DEGREE + 1;
        (self.knots.clone(), times)
    }

    /// **How far any point of the spline stands from the surfaces, at most**, read off the control
    /// points written.
    pub(crate) fn off(&self, near: &Near) -> Option<f64> {
        let points: Vec<V3> = self
            .control_points
            .iter()
            .map(|p| v3(*p))
            .collect::<Option<_>>()?;
        (0..self.knots.len() - 1).try_fold(0.0, |far: f64, span| {
            Some(far.max(near.span(&self.bezier_of(span, &points)?)?))
        })
    }

    /// The knot at an index of the whole knot row, every repeat counted.
    fn knot(&self, i: usize) -> f64 {
        let last = self.knots.len() - 1;
        self.knots[match i.checked_sub(DEGREE + 1) {
            None => 0,
            Some(past) => (past / INNER + 1).min(last),
        }]
    }

    /// The Bézier points of a span: the blossom at `j` times the span's end and the rest its start,
    /// by de Boor's recursion. The knots' differences are exact ([`SHORTEST`]).
    fn bezier_of(&self, span: usize, points: &[V3]) -> Option<Bezier<V3>> {
        let mut out: Vec<V3> = Vec::with_capacity(DEGREE + 1);
        for j in 0..=DEGREE {
            let mut row = points[span * INNER..=span * INNER + DEGREE].to_vec();
            for r in 1..=DEGREE {
                let t = self.knots[span + usize::from(r <= j)];
                for a in (r..=DEGREE).rev() {
                    let i = span * INNER + a;
                    let (low, high) = (self.knot(i), self.knot(i + DEGREE + 1 - r));
                    if t == high {
                        continue;
                    }
                    row[a] = if t == low {
                        row[a - 1].clone()
                    } else {
                        let whole = hp(high - low)?;
                        let (to, from) = (hp(t - low)?, hp(high - t)?);
                        let mut at = Vec::with_capacity(3);
                        for c in 0..3 {
                            let sum = from
                                .mul(&row[a - 1][c], PREC)
                                .add(&to.mul(&row[a][c], PREC), PREC);
                            at.push(sum.div(&whole, PREC)?);
                        }
                        at.try_into().expect("three coordinates")
                    };
                }
            }
            out.push(row.swap_remove(DEGREE));
        }
        out.try_into().ok()
    }
}

impl Part {
    fn of(arc: &PairArc, from: f64, to: f64) -> Part {
        let bezier = arc.fit(from, to).map(|p| p.as_array());
        Part { from, to, bezier }
    }

    /// Whether the span stands aside of the curve's own points at the same parameters, at places
    /// inside it: by more than the curve's numbers tell a place by ([`PairArc::rounding_at`]), and
    /// than twice what the span's own ends do.
    fn strays(&self, arc: &PairArc) -> bool {
        const INSIDE: i32 = 7;
        let place = |t: f64| arc.length() * (self.from + (self.to - self.from) * t);
        // Not the length, whose square the numbers may not hold.
        let apart = |on: [f64; 3], at: f64| {
            let p = arc.point_at(at).as_array();
            (0..3).fold(0.0, |most: f64, c| most.max((on[c] - p[c]).abs()))
        };
        let start = apart(self.bezier[0], place(0.0));
        let held = start.max(apart(self.bezier[DEGREE], place(1.0)));
        (1..=INSIDE).any(|i| {
            let t = f64::from(i) / f64::from(INSIDE + 1);
            let weight = |k: usize| {
                binomial(DEGREE, k) * t.powi(k as i32) * (1.0 - t).powi((DEGREE - k) as i32)
            };
            let on = core::array::from_fn(|c| {
                let terms = (0..=DEGREE).map(|k| weight(k) * self.bezier[k][c]);
                terms.sum()
            });
            let off = apart(on, place(t));
            off > 2.0 * held && off > STRAY * arc.rounding_at(place(t))
        })
    }

    fn points(&self) -> Option<Bezier<V3>> {
        let points: Vec<V3> = self.bezier.iter().map(|p| v3(*p)).collect::<Option<_>>()?;
        points.try_into().ok()
    }
}

/// How far a span is from round surfaces.
pub(crate) struct Near<'a> {
    /// Each with what the square of an arm on it is, and what the square's excess over that is
    /// taken with to bound the distance ([`Round::level`], [`Round::over`]).
    on: Vec<(&'a Round, HpBounded, HpBounded)>,
    weights: Vec<Vec<(usize, HpBounded)>>,
}

impl<'a> Near<'a> {
    pub(crate) fn to(on: &[&'a Round]) -> Option<Near<'a>> {
        Some(Near {
            on: on
                .iter()
                .map(|round| Some((*round, round.level(), round.over()?)))
                .collect::<Option<_>>()?,
            weights: product_weights()?,
        })
    }

    /// **How far any point of a span stands from the furthest of them, at most.**
    ///
    /// The point is a polynomial `P(t)` of [`DEGREE`], so `|(P − o) × a|² − r²|a|²` is one of twice
    /// that, and lies between the least and the greatest of its Bernstein coefficients, which are
    /// read off the span's Bézier points. Over `|a|²·r` that bounds the distance, as `off_round` has
    /// it for a point.
    fn span(&self, bezier: &Bezier<V3>) -> Option<f64> {
        self.on
            .iter()
            .try_fold(0.0, |far: f64, (round, level, over)| {
                // `(P − o) × a` is linear in `P`, so it is taken once a point.
                let arms = bezier.each_ref().map(|p| round.arm(p));
                let mut worst = 0.0f64;
                for (k, terms) in self.weights.iter().enumerate() {
                    let mut c = hp(0.0)?;
                    for (i, w) in terms {
                        c = c.add(&w.mul(&dot(&arms[*i], &arms[k - i]), PREC), PREC);
                    }
                    worst = worst.max(upper(&c.sub(level, PREC).mul(over, PREC))?);
                }
                Some(far.max(worst))
            })
    }

    fn point(&self, p: &[f64; 3]) -> Option<f64> {
        let p = v3(*p)?;
        self.on
            .iter()
            .try_fold(0.0, |far: f64, (round, level, over)| {
                let arm = round.arm(&p);
                let excess = dot(&arm, &arm).sub(level, PREC);
                Some(far.max(upper(&excess.mul(over, PREC))?))
            })
    }
}

const PREC: usize = crate::uncertainty::PREC;

/// For each Bernstein coefficient `k` of a span's `q·q`, the `i ≤ k − i` and what `qᵢ·q₍ₖ₋ᵢ₎` is
/// taken with.
fn product_weights() -> Option<Vec<Vec<(usize, HpBounded)>>> {
    (0..=2 * DEGREE)
        .map(|k| {
            (k.saturating_sub(DEGREE)..=k / 2)
                .map(|i| {
                    let twice = if 2 * i == k { 1.0 } else { 2.0 };
                    let of = hp(twice * binomial(DEGREE, i) * binomial(DEGREE, k - i))?;
                    Some((i, of.div(&hp(binomial(2 * DEGREE, k))?, PREC)?))
                })
                .collect()
        })
        .collect()
}

/// `C(n, k)`, exact for the small `n` here.
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

fn dot(a: &V3, b: &V3) -> HpBounded {
    nacre_exact::dot3_hp(a, b, PREC)
}

/// How far `v` stands from an end of the spline, at most — the nearer one.
pub(crate) fn off_ends(spline: &PairSpline, v: &V3) -> Option<f64> {
    let ends = [
        spline.control_points.first()?,
        spline.control_points.last()?,
    ];
    let mut near = f64::INFINITY;
    for end in ends {
        let d = sub(v, &v3(*end)?);
        near = near.min(crate::uncertainty::root_up(&dot(&d, &d))?);
    }
    Some(near)
}

#[cfg(test)]
#[path = "tests/pair_spline.rs"]
mod tests;
