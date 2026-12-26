//! The curve two cylinders share by themselves ([`pair_curve`]).

use super::height::Conic;
use super::plane::{PairMeet, meet_on};
use super::{Pair, Q, Ruling, rat_leaf};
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
        /// The arcs of the circle whose rulings cut the second cylinder twice, numbered from the
        /// seam by where they start.
        arcs: Vec<Arc>,
        /// The smooth pieces of the curve, each the edge it will be.
        pieces: Vec<Piece>,
    },
}

/// A point of the curve that is a vertex.
#[derive(Clone, Debug)]
pub struct CurvePoint {
    pub at: [NumDef; 3],
    /// The ruling of the first cylinder it is on.
    pub ruling: Ruling,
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

/// The rulings between two that touch, going about the axis; each cuts the second cylinder twice.
#[derive(Clone, Debug)]
pub enum Arc {
    /// Every ruling: none touches.
    Round,
    /// From where the arc starts to where it ends — one ruling twice where the arc is the circle
    /// but for that ruling.
    Between([ArcEnd; 2]),
}

impl Arc {
    /// The rulings it starts and ends at, among the curve's points where it ends at one; `None`
    /// where it is every ruling.
    pub fn ends<'a>(&'a self, points: &'a [CurvePoint]) -> Option<[&'a Ruling; 2]> {
        let ruling = |end: &'a ArcEnd| match end {
            ArcEnd::Turn { ruling, .. } => ruling,
            ArcEnd::Singular(i) => &points[*i].ruling,
        };
        match self {
            Arc::Round => None,
            Arc::Between([from, to]) => Some([ruling(from), ruling(to)]),
        }
    }
}

/// The ruling an arc comes to at an end: it touches the second cylinder.
#[derive(Clone, Debug)]
pub enum ArcEnd {
    /// The arc's two crossings go on into each other from this point. It cuts nothing, and is a
    /// vertex only where it is a piece's anchor.
    Turn { at: [NumDef; 3], ruling: Ruling },
    /// A singular point, by its index in the points.
    Singular(usize),
}

/// One crossing of the rulings over one arc: the upper along the first axis, or the lower.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Branch {
    /// The arc, by its index.
    pub arc: usize,
    pub upper: bool,
}

/// A smooth piece of the curve: branches joined at their turns, cut at singular points.
#[derive(Clone, Debug)]
pub struct Piece {
    /// The branches in the order the piece runs through them, each with whether it is run in
    /// the direction of its arc.
    pub branches: Vec<(Branch, bool)>,
    pub ends: PieceEnds,
}

/// Where a piece starts and ends. The points are named by their index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PieceEnds {
    /// From one singular point to the other.
    Open { from: usize, to: usize },
    /// From a singular point back to it.
    Returns(usize),
    /// Closed through no singular point, and given one vertex.
    Closed { anchor: usize, at: AnchorAt },
}

/// Where on a closed piece its anchor is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnchorAt {
    /// The turn the piece's arc starts at.
    ArcStart,
    /// The turn the piece's arc ends at.
    ArcEnd,
    /// Inside the piece's first branch, where that crosses the seam.
    Seam,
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
    ruling: Ruling,
    /// A line touching the circle here, where two rulings would cross it.
    tangent: bool,
    /// The arc that starts here has `|L| < K`.
    opens: bool,
}

/// **The curve two cylinders share**: what it is made of, and where it gets its vertices.
/// Exact and total.
pub fn pair_curve(c0: &CylinderRat, c1: &CylinderRat) -> PairCurve {
    Pair::new(c0, c1).curve()
}

impl Pair {
    /// **Whether piece `local` of `curve`, this pair's, runs along the cross product of the two
    /// outward normals** — this cylinder's first — or against it. A ruling of a parallel pair runs up
    /// the first axis. `Zero` on the one ruling two parallel cylinders touch along, where the two
    /// normals are on one line. `None` for one surface, or a piece the curve does not have.
    ///
    /// Up the axis `m` the product is `(n₀ × n₁)·m`, and about it `−|n₀|²·(n₁·m)`: it goes about the
    /// axis where the second normal looks down it, which is on the lower crossing.
    pub fn runs(&self, curve: &PairCurve, local: usize) -> Option<Orient> {
        match curve {
            PairCurve::OneSurface => None,
            PairCurve::Curve { pieces, .. } => {
                let (branch, along) = pieces.get(local)?.branches[0];
                Some(Orient::from_positive(along != branch.upper))
            }
            // `((p − o) × (p − o′))·m = (p − o)·((o − o′) × m)`.
            PairCurve::Lines(feet) => {
                let n = super::cross(&self.w0, &self.frame.m);
                let from_origin = rat_leaf(&-super::dot(&n, &self.frame.o));
                let product = (n.iter().zip(feet.get(local)?))
                    .fold(from_origin, |sum, (n, p)| sum.add(&rat_leaf(n).mul(p)));
                Some(product.sign())
            }
        }
    }

    /// [`pair_curve`] of the two.
    pub fn curve(&self) -> PairCurve {
        curve_of(self)
    }
}

/// [`pair_curve`] for a pair already read.
fn curve_of(pair: &Pair) -> PairCurve {
    let frame = &pair.frame;
    let (ee1, ee2, cc) = (&frame.ee1, &frame.ee2, &pair.form[3][3]);
    if cc.is_zero() {
        // Any plane across the axes gives the shared rulings; `z = 0` the pair alone states.
        let across = [Q::zero(), Q::zero(), Q::zero(), Q::one()];
        return match meet_on(pair, &across) {
            PairMeet::Points(feet) => PairCurve::Lines(feet),
            PairMeet::Curve => PairCurve::OneSurface,
        };
    }
    let Conic([l0, l1, l2, ..]) = pair.offset();
    // `L` on the circle is `l₀ ± ρ` at its ends, `ρ² = r²·(l₁²/E₁ + l₂²/E₂)`.
    let spread = &l1 * &l1 / ee1 + &l2 * &l2 / ee2;
    let rho2 = &frame.r2 * &spread;
    let k2 = &pair.rb2 * cc;
    let k = rat_leaf(&k2)
        .sqrt()
        .expect("a positive rational has a root");

    let touching = |a: NumDef, b: NumDef| {
        let ruling = Ruling::new(a, b);
        (frame.point(&ruling, &pair.middle(&ruling)), ruling)
    };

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
                let (at, ruling) = touching(fa, fb);
                touches.push(Touch {
                    place: if highest { HIGHEST } else { LOWEST },
                    at,
                    ruling,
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
                let (at, ruling) = touching(fa.sub(&ta), fb.add(&tb));
                touches.push(Touch {
                    place: if upper_line { FALLS_OVER } else { FALLS_UNDER },
                    at,
                    ruling,
                    tangent: false,
                    opens: upper_line,
                });
                let (at, ruling) = touching(fa.add(&ta), fb.sub(&tb));
                touches.push(Touch {
                    place: if upper_line { RISES_OVER } else { RISES_UNDER },
                    at,
                    ruling,
                    tangent: false,
                    opens: !upper_line,
                });
            }
        }
    }

    // The seam's place in the same round.
    let seam_ruling = frame.seam();
    let at_seam = rat_leaf(&l0).add(&l1n.mul(seam_ruling.a()));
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
    let on_seam = || -> Vec<CurvePoint> {
        pair.heights(&seam_ruling)
            .expect("the axes are not parallel")
            .iter()
            .map(|z| CurvePoint {
                at: frame.point(&seam_ruling, z),
                ruling: seam_ruling.clone(),
                kind: PointKind::Anchor,
            })
            .collect()
    };

    let count = touches.len();
    if count == 0 {
        // No ruling touches: every one cuts twice or none does, and `L` is `l₀` somewhere.
        if rat_leaf(&(&k2 - &l0 * &l0)).sign() != Orient::Positive {
            return PairCurve::Curve {
                points: Vec::new(),
                arcs: Vec::new(),
                pieces: Vec::new(),
            };
        }
        let piece = |upper: bool| Piece {
            branches: vec![(Branch { arc: 0, upper }, true)],
            ends: PieceEnds::Closed {
                anchor: usize::from(upper),
                at: AnchorAt::Seam,
            },
        };
        return PairCurve::Curve {
            points: on_seam(),
            arcs: vec![Arc::Round],
            pieces: vec![piece(false), piece(true)],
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
        points.extend(on_seam().into_iter().next());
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
            ruling: touch.ruling.clone(),
            kind,
        });
    }

    let singular = |e: usize| point_of[e].filter(|_| touches[e].tangent);
    let end = |e: usize| match singular(e) {
        Some(index) => ArcEnd::Singular(index),
        None => ArcEnd::Turn {
            at: touches[e].at.clone(),
            ruling: touches[e].ruling.clone(),
        },
    };
    let (mut arcs, mut pieces): (Vec<Arc>, Vec<Piece>) = (Vec::new(), Vec::new());
    for i in (0..count).filter(|&i| touches[i].opens) {
        let next = (i + 1) % count;
        let [lower, upper] = [false, true].map(|upper| Branch {
            arc: arcs.len(),
            upper,
        });
        arcs.push(Arc::Between([end(i), end(next)]));
        let (out, back) = (
            vec![(lower, true), (upper, false)],
            vec![(lower, false), (upper, true)],
        );
        match (singular(i), singular(next)) {
            (None, None) => {
                let (anchor, at) = match anchored_at(i) {
                    Some(e) if e == i => (point_of[e], AnchorAt::ArcStart),
                    Some(e) => (point_of[e], AnchorAt::ArcEnd),
                    None => (Some(0), AnchorAt::Seam),
                };
                let anchor = anchor.expect("the turn a closed piece is anchored at is a point");
                pieces.push(Piece {
                    branches: out,
                    ends: PieceEnds::Closed { anchor, at },
                });
            }
            (Some(s), None) => pieces.push(Piece {
                branches: out,
                ends: PieceEnds::Returns(s),
            }),
            (None, Some(s)) => pieces.push(Piece {
                branches: back,
                ends: PieceEnds::Returns(s),
            }),
            (Some(from), Some(to)) => {
                let ends = if from == to {
                    PieceEnds::Returns(from)
                } else {
                    PieceEnds::Open { from, to }
                };
                pieces.extend([lower, upper].map(|branch| Piece {
                    branches: vec![(branch, true)],
                    ends,
                }));
            }
        }
    }
    PairCurve::Curve {
        points,
        arcs,
        pieces,
    }
}
