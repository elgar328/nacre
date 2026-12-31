//! **One thing under two statements**: the places a list of points takes on another cylinder
//! ([`chart_ranks`]), and the pieces and points of one curve in two readings of it ([`restate`]).

use super::chart::NEAR_WORK_BITS;
use super::height::Conic;
use super::{Arc, Branch, CurvePoint, Frame, Pair, PairCurve, PieceEnds, PointKind, Ruling, dot};
use crate::{Cylinder, Num, NumDef, Orient};

/// **The place of each point in `c`'s chart order** — the angle about its axis, the seam first,
/// and on one ruling the height along its stated axis direction. The points are on `c`, no two
/// the same.
///
/// The points a plane shares with two cylinders are ranked by the first of the two; asked of the
/// second cylinder, or of another statement of the first, this is where each goes in the list
/// [`super::plane_cylinder_pair`] gives there. So it is for the feet of the rulings a parallel
/// pair shares. Exact and total.
pub fn chart_ranks<N: Num>(c: &Cylinder<N>, points: &[[NumDef; 3]]) -> Vec<usize> {
    let frame = Frame::new(c);
    let read: Vec<(Ruling, NumDef)> = points.iter().map(|p| frame.ruling_of(p)).collect();
    let heights = Ruling::read_together(&read);
    let above = |i: usize, j: usize| {
        let near = heights.as_ref()?;
        near[i].sub(&near[j], NEAR_WORK_BITS).sign()
    };
    let mut order: Vec<usize> = (0..points.len()).collect();
    order.sort_by(|&i, &j| {
        let ((at, z), (at_j, z_j)) = (&read[i], &read[j]);
        at.about_seam(at_j).then_with(|| {
            above(i, j).map_or_else(
                || z.cmp_value(z_j),
                |above| Orient::from_positive(above).into(),
            )
        })
    });
    let mut ranks = vec![0; points.len()];
    for (rank, i) in order.into_iter().enumerate() {
        ranks[i] = rank;
    }
    ranks
}

/// How the pieces and the points of one curve are named in another reading of it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Restated {
    /// For each piece, the piece it is in the other reading, and whether the two run the same way.
    pub pieces: Vec<(usize, bool)>,
    /// For each point, the point it is in the other reading. `None` for an anchor: each reading
    /// puts its own on a closed piece, by its own seam.
    pub points: Vec<Option<usize>>,
}

/// **The curve of `from` in the reading of `to`** — [`super::pair_curve`]'s answer for the two cylinders
/// in one order and stated one way, against its answer for the same two surfaces in either order
/// and stated any way. `None` where the two are not the same two surfaces; both lists are empty
/// where the two do not meet. Exact and total. A point several pieces end at is named once: were two
/// of them to name it differently, the answer would be `None` rather than either.
///
/// Parallel axes share rulings: each is a piece, in the order of the feet ([`PairCurve::Lines`]),
/// found in the other reading by its angle there and run the same way where the two first cylinders'
/// directions agree. No point of a ruling is the curve's own, so there is none to name. The rest is
/// of the other curves.
///
/// **A piece is found by one point of it.** Over `to`'s first cylinder the curve has two crossings
/// a ruling, told apart by the sign of `∂F/∂z`, and an arc or two. Two arcs are there only where
/// `L` reaches both `K` and `−K` ([`PairCurve`]): it falls all along the one and rises all along
/// the other, and the one it falls along is the one that starts at `L = K`. Any point inside a
/// branch will do: `L` turns inside neither of two arcs, and where `∂F/∂z` is zero the point is a
/// turn of the other reading, on both its crossings — one piece, run opposite ways along the arc —
/// so either name gives the same answer.
///
/// **The way a piece runs needs no sign of its own.** With `n` the normal of each cylinder at a
/// point and `m` its axis, `(n_A × n_B)·(m_A × n_A) = −|n_A|²·(n_B·m_A)`: whether the tangent
/// `n_A × n_B` runs right-handed about `A` is the sign of `n_B·m_A`, which is that of `∂F/∂z` —
/// the upper crossing or the lower. Exchanging the two cylinders turns the tangent round. So the
/// two readings count the angle the same way along the curve where the crossings are alike,
/// unless the two are exchanged.
pub fn restate<N: Num>(from: [&Cylinder<N>; 2], to: [&Cylinder<N>; 2]) -> Option<Restated> {
    let same = |i: usize, j: usize| from[i].same_surface(to[j]);
    let swapped = if same(0, 0) && same(1, 1) {
        false
    } else if same(0, 1) && same(1, 0) {
        true
    } else {
        return None;
    };
    let [pair, pair_to] = [from, to].map(|[a, b]| Pair::new(a, b));
    let (curve, curve_to) = (pair.curve(), pair_to.curve());
    restated((&pair, &curve), (&pair_to, &curve_to), swapped)
}

/// **[`restate`] between two readings already made**, of the same two cylinders as stated in one
/// order and in the other: each a pair and its curve.
pub fn exchanged<N: Num>(
    from: (&Pair<N>, &PairCurve),
    to: (&Pair<N>, &PairCurve),
) -> Option<Restated> {
    restated(from, to, true)
}

fn restated<N: Num>(
    (pair, curve): (&Pair<N>, &PairCurve),
    (pair_to, curve_to): (&Pair<N>, &PairCurve),
    swapped: bool,
) -> Option<Restated> {
    if let (PairCurve::Lines(feet), PairCurve::Lines(feet_to)) = (curve, curve_to) {
        let same_way = dot(&pair.frame.m, &pair_to.frame.m).orient() == Orient::Positive;
        let ruling = |p: &[NumDef; 3]| pair_to.frame.ruling_of(p).0;
        let there: Vec<Ruling> = feet_to.iter().map(ruling).collect();
        let pieces = feet
            .iter()
            .map(|f| {
                let at = ruling(f);
                let k = there.iter().position(|r| r.about_seam(&at).is_eq())?;
                Some((k, same_way))
            })
            .collect::<Option<_>>()?;
        return Some(Restated {
            pieces,
            points: Vec::new(),
        });
    }
    let (
        PairCurve::Curve {
            points,
            arcs,
            pieces,
        },
        PairCurve::Curve {
            points: points_to,
            arcs: arcs_to,
            pieces: pieces_to,
        },
    ) = (curve, curve_to)
    else {
        return None;
    };
    let finder = Finder::new(pair_to, arcs_to, points_to);

    let isolated = |p: &CurvePoint| p.kind == PointKind::Isolated;
    let mut points_out: Vec<Option<usize>> = points
        .iter()
        .map(|p| points_to.iter().position(isolated).filter(|_| isolated(p)))
        .collect();
    let mut pieces_out = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let (branch, forward) = piece.branches[0];
        let ruling = pair.frame.ruling_between(arcs[branch.arc].ends(points));
        let heights = pair.heights(&ruling).expect("the axes are not parallel");
        let z = &heights[usize::from(branch.upper)];
        let there = finder.branch_of(&pair.frame.point(&ruling, z));
        let (index, forward_to) = pieces_to
            .iter()
            .enumerate()
            .find_map(|(k, p)| {
                let run = p.branches.iter().find(|(b, _)| *b == there)?;
                Some((k, run.1))
            })
            .expect("every branch is in a piece");
        let same_turn = (branch.upper == there.upper) != swapped;
        let same_way = same_turn == (forward == forward_to);
        match (piece.ends, pieces_to[index].ends) {
            (PieceEnds::Open { from, to }, PieceEnds::Open { from: f, to: t }) => {
                let (f, t) = if same_way { (f, t) } else { (t, f) };
                same_point(&mut points_out[from], f)?;
                same_point(&mut points_out[to], t)?;
            }
            (PieceEnds::Returns(p), PieceEnds::Returns(q)) => same_point(&mut points_out[p], q)?,
            (PieceEnds::Closed { .. }, PieceEnds::Closed { .. }) => {}
            _ => unreachable!("one piece, ending in two ways"),
        }
        pieces_out.push((index, same_way));
    }
    Some(Restated {
        pieces: pieces_out,
        points: points_out,
    })
}

/// Record that a point is `to` in the other reading; `None` where another of its pieces said otherwise.
fn same_point(slot: &mut Option<usize>, to: usize) -> Option<()> {
    (*slot.get_or_insert(to) == to).then_some(())
}

/// The branches of one reading, to be found by a point.
struct Finder<'a, N: Num> {
    pair: &'a Pair<N>,
    /// Where `L` rises and falls about the axis.
    slope: Conic<N>,
    /// Where there are two arcs: the one `L` falls along, and the other.
    falls_and_rises: Option<[usize; 2]>,
}

impl<'a, N: Num> Finder<'a, N> {
    fn new(pair: &'a Pair<N>, arcs: &[Arc], points: &[CurvePoint]) -> Finder<'a, N> {
        let l = pair.offset();
        let falls_and_rises = (arcs.len() == 2).then(|| {
            let [start, _] = arcs[0].ends(points).expect("one of two arcs has ends");
            match l.at(start).sign() {
                Orient::Positive => [0, 1],
                _ => [1, 0],
            }
        });
        Finder {
            pair,
            slope: l.turned(&pair.frame),
            falls_and_rises,
        }
    }

    /// The branch a point of the curve is on, the point not singular. A turn is on two, and the
    /// lower is named.
    fn branch_of(&self, p: &[NumDef; 3]) -> Branch {
        let (ruling, z) = self.pair.frame.ruling_of(p);
        let arc = match self.falls_and_rises {
            None => 0,
            Some([falls, rises]) => match self.slope.at(&ruling).sign() {
                Orient::Negative => falls,
                Orient::Positive => rises,
                Orient::Zero => unreachable!("`L` turns inside neither of two arcs"),
            },
        };
        let upper = self.pair.steepness(&ruling, &z).sign() == Orient::Positive;
        Branch { arc, upper }
    }
}
