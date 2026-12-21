//! The curve two cylinders share by themselves ([`pair_curve`]).

use super::plane::{PairMeet, meet_on};
use super::{Pair, Q, cross, dot, rat_leaf};
use crate::{CylinderRat, NumDef, Orient};
use num_traits::{One, Zero};

/// **How two cylinders meet**, read on the first one.
///
/// A ruling of the first cylinder at `(a, b)` meets the second in the roots of a quadratic in
/// the height, and that quadratic's discriminant is `4|m′|²·(K² − L²)`: `L(a, b) = u·(m × m′)`
/// for the ruling's foot `u` from the second origin — linear in `a` and `b`, rational — and
/// `K² = r′²·|m × m′|²`. `|L|/|m × m′|` is the ruling's distance from the second axis. So on
/// the first cylinder's circle:
/// - the rulings that touch the second cylinder are on two parallel lines, `L = K` and
///   `L = −K`, each a quadratic over `K` to solve, and a point is a radical over `K`;
/// - `L` is a cosine about the circle, with one highest and one lowest ruling, and the rulings
///   that cut the second cylinder twice are those with `|L| < K`. Going about the axis from the
///   highest, the circle falls through `K`, then through `−K`, and rises through `−K`, then
///   through `K` — whichever of the four are there — and a line that touches the circle touches
///   it at the highest or the lowest ruling;
/// - so the order of the points about the axis, and which arcs between them carry the curve,
///   are read from which crossing each is. Where the seam falls among them is the side of the
///   cosine it is on (the sign of `L`'s coefficient of `b`) and its `L` against `K` and `−K`.
///   No two points are compared, and no arc is sampled.
#[derive(Clone, Debug)]
pub enum PairCurve {
    /// Two statements of one surface.
    OneSurface,
    /// Parallel axes: the rulings the two share — none, one where they touch, or two — as their
    /// feet on the plane across the first axis through its origin, in its chart order.
    Lines(Vec<[NumDef; 3]>),
    /// Axes that are not parallel. All three lists are empty where the two do not meet.
    Curve {
        /// The points that are vertices, in the first cylinder's chart order.
        points: Vec<CurvePoint>,
        /// Two for each arc of the circle whose rulings cut the second cylinder twice: the lower
        /// crossing and the upper, along the first axis. The arcs are numbered from the seam by
        /// where they start.
        branches: Vec<Branch>,
        /// The smooth pieces of the curve, each the edge it will be.
        pieces: Vec<Piece>,
    },
}

/// A point of the curve that is a vertex.
#[derive(Clone, Debug)]
pub struct CurvePoint {
    pub at: [NumDef; 3],
    pub kind: PointKind,
}

/// Why a point of the curve is a vertex.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointKind {
    /// The two cylinders touch from outside: the point is all there is of the curve near it.
    Isolated,
    /// The two cylinders touch and cross: four branch ends meet.
    Singular,
    /// The first point, in the chart order, of a closed piece through no singular point — the
    /// one vertex such a piece is given. On the seam it is the lowest point the piece has
    /// there; off it, the ruling the piece starts at.
    Anchor,
}

/// One crossing of the rulings over one arc.
#[derive(Clone, Debug)]
pub struct Branch {
    pub arc: usize,
    /// The upper crossing along the first axis, or the lower.
    pub upper: bool,
    /// Where the arc starts and where it ends, going about the axis.
    pub ends: [BranchEnd; 2],
}

/// What a branch comes to at an end of its arc.
#[derive(Clone, Debug)]
pub enum BranchEnd {
    /// The ruling touches the second cylinder: the arc's other branch goes on from this point.
    /// It cuts nothing, and is a vertex only where it is a piece's anchor.
    Turn([NumDef; 3]),
    /// A singular point, by its index in the points.
    Singular(usize),
    /// The arc is the whole circle: the branch closes on itself.
    Winds,
}

/// A smooth piece of the curve: branches joined at their turns, cut at singular points.
#[derive(Clone, Debug)]
pub struct Piece {
    /// The branches in the order the piece runs through them, each with whether it is run in
    /// the direction of its arc.
    pub branches: Vec<(usize, bool)>,
    /// The singular points it runs from and to, by index — one twice where it comes back to the
    /// point it left. `None`: a closed piece through no singular point.
    pub ends: Option<[usize; 2]>,
    /// The anchor of a closed piece through no singular point, by its index in the points.
    pub anchor: Option<usize>,
}

/// The places a ruling can touch at, in the round about the axis from the highest ruling, two
/// apart: the highest, falling through `K` and through `−K`, the lowest, rising through `−K` and
/// through `K`. The place between two of them is one past the first.
const HIGHEST: u8 = 0;
const FALLS_OVER: u8 = 2;
const FALLS_UNDER: u8 = 4;
const LOWEST: u8 = 6;
const RISES_UNDER: u8 = 8;
const RISES_OVER: u8 = 10;
const ROUND: u8 = 12;

/// A ruling of the first cylinder that touches the second.
struct Touch {
    /// Its place in the round.
    place: u8,
    at: [NumDef; 3],
    /// A line touching the circle here, where two rulings would cross it.
    tangent: bool,
    /// The arc that starts here has `|L| < K`.
    opens: bool,
}

/// **The curve two cylinders share**: what it is made of, and where it gets its vertices.
/// Exact and total.
pub fn pair_curve(c0: &CylinderRat, c1: &CylinderRat) -> PairCurve {
    let pair = Pair::new(c0, c1);
    let (ee1, ee2, cc) = (&pair.ee1, &pair.ee2, &pair.form[3][3]);
    if cc.is_zero() {
        // Any plane across the axes gives the shared rulings; `z = 0` the pair alone states.
        let across = [Q::zero(), Q::zero(), Q::zero(), Q::one()];
        return match meet_on(&pair, &across) {
            PairMeet::Points(feet) => PairCurve::Lines(feet),
            PairMeet::Curve => PairCurve::OneSurface,
        };
    }
    let c = cross(&pair.m, &pair.mb);
    let (l0, l1, l2) = (dot(&pair.w0, &c), dot(&pair.e1, &c), dot(&pair.e2, &c));
    // `L` on the circle is `l₀ ± ρ` at its ends, `ρ² = r²·(l₁²/E₁ + l₂²/E₂)`.
    let spread = &l1 * &l1 / ee1 + &l2 * &l2 / ee2;
    let rho2 = &pair.r2 * &spread;
    let k2 = &c1.r2().0 * cc;
    let k = rat_leaf(&k2)
        .sqrt()
        .expect("a positive rational has a root");

    let touching = |a: &NumDef, b: &NumDef| pair.point(a, b, &pair.middle(a, b));

    // A line `L = ±K` over the circle: its nearest point to the centre is `κ·(l₁/E₁, l₂/E₂)`
    // for `κ = (±K − l₀)/spread`, and its two points are that `∓ τ·(l₂, −l₁)`.
    let (toward_a, toward_b) = (
        rat_leaf(&(&l1 / ee1 / &spread)),
        rat_leaf(&(&l2 / ee2 / &spread)),
    );
    let along = rat_leaf(&(&spread * (ee1 * &l2 * &l2 + ee2 * &l1 * &l1)).recip());
    let (l1n, l2n) = (rat_leaf(&l1), rat_leaf(&l2));
    let mut touches: Vec<Touch> = Vec::new();
    for upper_line in [true, false] {
        let level = if upper_line {
            k.sub(&rat_leaf(&l0))
        } else {
            k.neg().sub(&rat_leaf(&l0))
        };
        let reach = rat_leaf(&rho2).sub(&level.mul(&level));
        let (fa, fb) = (level.mul(&toward_a), level.mul(&toward_b));
        match reach.sign() {
            Orient::Negative => {}
            Orient::Zero => {
                // The line touches the circle at the highest ruling or the lowest, and the
                // curve crosses itself there exactly where `|L| < K` on both sides.
                let highest = level.sign() == Orient::Positive;
                touches.push(Touch {
                    place: if highest { HIGHEST } else { LOWEST },
                    at: touching(&fa, &fb),
                    tangent: true,
                    opens: upper_line == highest,
                });
            }
            Orient::Positive => {
                let tau = reach
                    .mul(&along)
                    .sqrt()
                    .expect("decided positive just above");
                // `L` falls about the axis at the point `−τ·(l₂, −l₁)` from the foot and rises
                // at the other.
                let (ta, tb) = (tau.mul(&l2n), tau.mul(&l1n));
                touches.push(Touch {
                    place: if upper_line { FALLS_OVER } else { FALLS_UNDER },
                    at: touching(&fa.sub(&ta), &fb.add(&tb)),
                    tangent: false,
                    opens: upper_line,
                });
                touches.push(Touch {
                    place: if upper_line { RISES_OVER } else { RISES_UNDER },
                    at: touching(&fa.add(&ta), &fb.sub(&tb)),
                    tangent: false,
                    opens: !upper_line,
                });
            }
        }
    }

    // The seam's place in the same round.
    let seam_a = rat_leaf(&(&pair.r2 / ee1))
        .sqrt()
        .expect("a positive rational has a root");
    let at_seam = rat_leaf(&l0).add(&l1n.mul(&seam_a));
    let (over, under) = (at_seam.sub(&k).sign(), at_seam.add(&k).sign());
    let seam: u8 = match l2n.sign() {
        Orient::Negative => match (over, under) {
            (Orient::Positive, _) => HIGHEST + 1,
            (Orient::Zero, _) => FALLS_OVER,
            (Orient::Negative, Orient::Positive) => FALLS_OVER + 1,
            (Orient::Negative, Orient::Zero) => FALLS_UNDER,
            (Orient::Negative, Orient::Negative) => FALLS_UNDER + 1,
        },
        Orient::Positive => match (over, under) {
            (_, Orient::Negative) => LOWEST + 1,
            (_, Orient::Zero) => RISES_UNDER,
            (Orient::Negative, Orient::Positive) => RISES_UNDER + 1,
            (Orient::Zero, Orient::Positive) => RISES_OVER,
            (Orient::Positive, Orient::Positive) => RISES_OVER + 1,
        },
        Orient::Zero if l1n.sign() == Orient::Positive => HIGHEST,
        Orient::Zero => LOWEST,
    };
    touches.sort_by_key(|t| (t.place + ROUND - seam) % ROUND);

    // The two points of the curve on the seam ruling, the lower first, where it cuts twice.
    let on_seam = || -> Vec<[NumDef; 3]> {
        let zero = rat_leaf(&Q::zero());
        pair.heights(&seam_a, &zero)
            .expect("the axes are not parallel")
            .iter()
            .map(|z| pair.point(&seam_a, &zero, z))
            .collect()
    };
    let anchor = |at: [NumDef; 3]| CurvePoint {
        at,
        kind: PointKind::Anchor,
    };

    let count = touches.len();
    if count == 0 {
        // No ruling touches: every one cuts twice or none does, and `L` is `l₀` somewhere.
        if rat_leaf(&(&k2 - &l0 * &l0)).sign() != Orient::Positive {
            return PairCurve::Curve {
                points: Vec::new(),
                branches: Vec::new(),
                pieces: Vec::new(),
            };
        }
        let winds = |upper: bool| Branch {
            arc: 0,
            upper,
            ends: [BranchEnd::Winds, BranchEnd::Winds],
        };
        let piece = |branch: usize| Piece {
            branches: vec![(branch, true)],
            ends: None,
            anchor: Some(branch),
        };
        return PairCurve::Curve {
            points: on_seam().into_iter().map(anchor).collect(),
            branches: vec![winds(false), winds(true)],
            pieces: vec![piece(0), piece(1)],
        };
    }

    // An arc from touch `i` to the next is a closed piece of its own where both are turns.
    let first_on_seam = touches[0].place == seam;
    let closes =
        |i: usize| touches[i].opens && !touches[i].tangent && !touches[(i + 1) % count].tangent;
    // Its anchor is the turn it starts at — the first in the chart order — but for the arc
    // that runs across the seam, which is anchored on it: at the turn that is the seam, or at
    // the lower of the piece's two points there.
    let anchored_at = |i: usize| -> Option<usize> {
        if i + 1 < count {
            Some(i)
        } else {
            first_on_seam.then_some(0)
        }
    };
    let mut points: Vec<CurvePoint> = Vec::new();
    let across_seam = closes(count - 1) && !first_on_seam;
    if across_seam {
        points.extend(on_seam().into_iter().next().map(anchor));
    }
    // Per touch: the point it is, if it is one.
    let mut point_of: Vec<Option<usize>> = Vec::with_capacity(count);
    for (e, touch) in touches.iter().enumerate() {
        let kind = if touch.tangent && touch.opens {
            PointKind::Singular
        } else if touch.tangent {
            PointKind::Isolated
        } else if (0..count).any(|i| closes(i) && anchored_at(i) == Some(e)) {
            PointKind::Anchor
        } else {
            point_of.push(None);
            continue;
        };
        point_of.push(Some(points.len()));
        points.push(CurvePoint {
            at: touch.at.clone(),
            kind,
        });
    }

    let end = |e: usize| match point_of[e] {
        Some(index) if touches[e].tangent => BranchEnd::Singular(index),
        _ => BranchEnd::Turn(touches[e].at.clone()),
    };
    let singular = |e: usize| point_of[e].filter(|_| touches[e].tangent);
    let (mut branches, mut pieces): (Vec<Branch>, Vec<Piece>) = (Vec::new(), Vec::new());
    for i in (0..count).filter(|&i| touches[i].opens) {
        let (next, arc, lower) = ((i + 1) % count, branches.len() / 2, branches.len());
        let upper = lower + 1;
        for upper in [false, true] {
            branches.push(Branch {
                arc,
                upper,
                ends: [end(i), end(next)],
            });
        }
        match (singular(i), singular(next)) {
            (None, None) => pieces.push(Piece {
                branches: vec![(lower, true), (upper, false)],
                ends: None,
                anchor: match anchored_at(i) {
                    Some(e) => point_of[e],
                    None => Some(0),
                },
            }),
            (Some(s), None) => pieces.push(Piece {
                branches: vec![(lower, true), (upper, false)],
                ends: Some([s, s]),
                anchor: None,
            }),
            (None, Some(s)) => pieces.push(Piece {
                branches: vec![(lower, false), (upper, true)],
                ends: Some([s, s]),
                anchor: None,
            }),
            (Some(from), Some(to)) => {
                for branch in [lower, upper] {
                    pieces.push(Piece {
                        branches: vec![(branch, true)],
                        ends: Some([from, to]),
                        anchor: None,
                    });
                }
            }
        }
    }
    PairCurve::Curve {
        points,
        branches,
        pieces,
    }
}
