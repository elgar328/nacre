//! The B-spline a file writes for the curve two cylinders share: Part 21 has no name for the curve
//! itself, so it is fitted here, and how far the numbers written stand from the two is proven.
//!
//! **One fit is read by both** the writer and the uncertainty ([`Fits`]), so what is proven is
//! proven of what is written.

use crate::uncertainty::{Round, V3, half_ulp, hp, sub, upper, v3};
use nacre_exact::HpBounded;
use nacre_geom::{PAIR_FIT_DEGREE, PAIR_FIT_ORDER, PairArc, PairFit};
use nacre_store::Handle;
use nacre_topo::Edge;
use std::collections::HashMap;
use std::num::NonZeroUsize;

/// The spline of each edge on two cylinders' curve, fitted once.
pub(crate) type Fits = HashMap<Handle<Edge>, PairSpline>;

const DEGREE: usize = PAIR_FIT_DEGREE;
/// How often a knot between two spans repeats: the spans meet with as many derivatives as each
/// matches, so the spline is one smooth curve and not a chain.
const INNER: usize = DEGREE - PAIR_FIT_ORDER;

/// The spans the search starts from and the most it goes to.
const FEWEST: usize = 16;
const MOST: usize = 4096;
/// Within how many half spacings of the largest coordinate a gap is taken for the rounding of the
/// numbers themselves. It answers nothing: a spline whose rounding is wider is only sought up to
/// [`MOST`] for want of it, and the least gap found is the one kept.
const ROUNDING: f64 = 16.0;

/// A non-rational B-spline of [`DEGREE`] over `spans` equal spans.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct PairSpline {
    pub(crate) spans: usize,
    pub(crate) control_points: Vec<[f64; 3]>,
    /// No point of it stands further from either of the two cylinders it was fitted to; `None`
    /// where that was not proven.
    pub(crate) gap: Option<f64>,
}

impl PairSpline {
    /// **The spline of `arc` whose numbers can get no nearer**: the spans are doubled until the
    /// proven gap is down to the rounding of the control points and that no longer halves it, or
    /// there are [`MOST`].
    ///
    /// Not halving is not enough by itself: a curve that passes close by a singular point bends
    /// sharply there, and until the spans are as short as the bend a doubling may gain nothing. It
    /// may still be closing at [`MOST`]; the gap is then what was proven, and is stated so.
    pub(crate) fn of(arc: &PairArc) -> PairSpline {
        let on = arc.cylinders().map(|c| Round::of(&c));
        let at = |spans: usize| {
            let count = NonZeroUsize::new(spans).expect("a doubling of a positive number");
            let mut spline = PairSpline::joined(&arc.fit(count));
            spline.gap = on.iter().try_fold(0.0, |far: f64, round| {
                Some(far.max(spline.off(round.as_ref()?)?))
            });
            spline
        };
        let mut best = at(FEWEST);
        let mut had = best.gap;
        let mut spans = FEWEST;
        while spans < MOST {
            spans *= 2;
            let next = at(spans);
            let (Some(before), Some(has)) = (had, next.gap) else {
                break;
            };
            had = next.gap;
            if best.gap.is_some_and(|least| has < least) {
                best = next;
            }
            if has > before / 2.0 && best.gap <= Some(ROUNDING * best.spacing()) {
                break;
            }
        }
        best
    }

    /// The chain with its spans joined: its Bézier points where a knot's neighbours are the ends of
    /// one span, and between them the blossom at `i` times the knot before the joint and `k` times
    /// the one after, which either span carried on past the joint gives — the nearer is read.
    fn joined(fit: &PairFit) -> PairSpline {
        let points: Vec<[f64; 3]> = fit.control_points.iter().map(|p| p.as_array()).collect();
        let spans = (points.len() - 1) / DEGREE;
        // With `c = 2b − a`, `f(…, c) = 2 f(…, b) − f(…, a)`, once for each of the `k`.
        let past = |joint: usize, before: bool, near: usize, k: usize| {
            let mut sum = [0.0; 3];
            for s in 0..=k {
                let sign = if (k - s).is_multiple_of(2) { 1.0 } else { -1.0 };
                let weight = sign * binomial(k, s) * (1u64 << s) as f64;
                let away = near + k - s;
                let p = points[if before { joint - away } else { joint + away }];
                sum = core::array::from_fn(|c| sum[c] + weight * p[c]);
            }
            sum
        };
        let mut out = points[..=PAIR_FIT_ORDER].to_vec();
        for joint in (1..spans).map(|s| s * DEGREE) {
            for k in 0..=PAIR_FIT_ORDER {
                let i = PAIR_FIT_ORDER - k;
                out.push(if k <= i {
                    past(joint, true, i, k)
                } else {
                    past(joint, false, k, i)
                });
            }
        }
        out.extend_from_slice(&points[points.len() - 1 - PAIR_FIT_ORDER..]);
        PairSpline {
            spans,
            control_points: out,
            gap: None,
        }
    }

    /// Half the spacing of the numbers at the largest coordinate written.
    fn spacing(&self) -> f64 {
        let written = self.control_points.iter().flatten();
        half_ulp(written.fold(0.0, |most, c| c.abs().max(most)))
    }

    /// The knots, and how often each repeats.
    pub(crate) fn knots(&self) -> (Vec<f64>, Vec<usize>) {
        let knots = (0..=self.spans).map(|k| k as f64).collect();
        let mut times = vec![INNER; self.spans + 1];
        times[0] = DEGREE + 1;
        times[self.spans] = DEGREE + 1;
        (knots, times)
    }

    /// **How far any point of the spline stands from a round surface, at most.**
    ///
    /// Over one span the point is a polynomial `P(t)` of [`DEGREE`], so
    /// `|(P − o) × a|² − r²|a|²` is one of twice that, and lies between the least and the greatest of
    /// its Bernstein coefficients, which are read off the span's Bézier points. Over `|a|²·r` that
    /// bounds the distance, as `off_round` has it for a point.
    pub(crate) fn off(&self, round: &Round) -> Option<f64> {
        let level = round.level();
        let points: Vec<V3> = self
            .control_points
            .iter()
            .map(|p| v3(*p))
            .collect::<Option<_>>()?;
        // `(P − o) × a` is linear in `P`, so it is taken once a control point and blended after.
        let arms: Vec<V3> = points.iter().map(|p| round.arm(p)).collect();
        let weights = product_weights()?;
        let [first, inner, last] = [0, 1, self.spans - 1].map(|s| self.bezier_of(s));
        let mut worst = 0.0f64;
        for span in 0..self.spans {
            let blend = match span {
                0 => &first,
                s if s + 1 == self.spans => &last,
                _ => &inner,
            };
            let local = &arms[span * INNER..=span * INNER + DEGREE];
            let bezier: Vec<V3> = blend
                .iter()
                .map(|row| blended(row, local))
                .collect::<Option<_>>()?;
            for (k, terms) in weights.iter().enumerate() {
                let mut c = hp(0.0)?;
                for (i, w) in terms {
                    c = c.add(&w.mul(&dot(&bezier[*i], &bezier[k - i]), PREC), PREC);
                }
                let c = c.div(&hp(binomial(2 * DEGREE, k))?, PREC)?;
                worst = worst.max(upper(&c.sub(&level, PREC))?);
            }
        }
        round.over(worst)
    }

    /// The knot at an index of the whole knot row, every repeat counted.
    fn knot(&self, i: usize) -> f64 {
        match i.checked_sub(DEGREE + 1) {
            None => 0.0,
            Some(past) => (past / INNER + 1).min(self.spans) as f64,
        }
    }

    /// The Bézier points of a span over its [`DEGREE`]` + 1` control points: row `j` the blossom at
    /// `j` times the span's end and the rest its start, by de Boor's recursion. Two knots of the
    /// recursion are one or two apart, so every number here is a dyadic fraction and exact.
    fn bezier_of(&self, span: usize) -> [[f64; DEGREE + 1]; DEGREE + 1] {
        core::array::from_fn(|j| {
            let mut rows: [[f64; DEGREE + 1]; DEGREE + 1] =
                core::array::from_fn(|a| core::array::from_fn(|b| f64::from(u8::from(a == b))));
            for r in 1..=DEGREE {
                let t = (span + usize::from(r <= j)) as f64;
                for a in (r..=DEGREE).rev() {
                    let i = span * INNER + a;
                    let (low, high) = (self.knot(i), self.knot(i + DEGREE + 1 - r));
                    let to = (t - low) / (high - low);
                    let before = rows[a - 1];
                    for (x, b) in rows[a].iter_mut().zip(before) {
                        *x = (1.0 - to) * b + to * *x;
                    }
                }
            }
            rows[DEGREE]
        })
    }
}

const PREC: usize = crate::uncertainty::PREC;

/// `Σ row[i]·points[i]`, each weight exact.
fn blended(row: &[f64; DEGREE + 1], points: &[V3]) -> Option<V3> {
    let mut sum = v3([0.0; 3])?;
    for (w, p) in row.iter().zip(points) {
        if *w == 0.0 {
            continue;
        }
        let w = hp(*w)?;
        sum = core::array::from_fn(|c| sum[c].add(&w.mul(&p[c], PREC), PREC));
    }
    Some(sum)
}

/// For each Bernstein coefficient `k` of a span's `q·q`, the `i ≤ k − i` and what `qᵢ·q₍ₖ₋ᵢ₎` is
/// taken with, over `C(2·DEGREE, k)`.
fn product_weights() -> Option<Vec<Vec<(usize, HpBounded)>>> {
    (0..=2 * DEGREE)
        .map(|k| {
            (k.saturating_sub(DEGREE)..=k / 2)
                .map(|i| {
                    let twice = if 2 * i == k { 1.0 } else { 2.0 };
                    Some((
                        i,
                        hp(twice * binomial(DEGREE, i) * binomial(DEGREE, k - i))?,
                    ))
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
