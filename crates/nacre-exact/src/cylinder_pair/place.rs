//! **Where on a piece a point of the curve is** ([`PairCurve::place`]), and what a piece runs
//! through between two of its points ([`PairCurve::stretch`]).
//!
//! **A piece is run in legs.** `Piece::branches` lists each branch once, but a piece starts where
//! its ends say, and that need not be where the list does. So its legs, in order, are:
//! - the list itself, for a piece that starts at a singular point or at the turn its arc starts
//!   at;
//! - the list from its second branch round, for a closed piece anchored at the turn its arc ends
//!   at: that turn is where the first branch goes on into the second;
//! - the list and then its first branch again, for a closed piece anchored inside that branch —
//!   entered at the anchor, and come back to up to it.
//!
//! A place is a leg and how far along it, so places are ordered by the leg and then by their
//! rulings, the way the leg is run.
//!
//! **One point, one place.** A turn ends one leg and starts the next, and the point a closed or a
//! returning piece comes back to starts its first leg and ends its last. Each is placed where it
//! starts a leg; the one point of a piece that starts none is the far end of an open one.

use super::{AnchorAt, Arc, ArcEnd, Pair, PairCurve, Piece, PieceEnds, Ruling, as_def};
use crate::{Num, NumDef, Orient};
use core::cmp::Ordering;

/// The place of a point on one piece of a [`PairCurve`]: which of its branches, and which ruling.
#[derive(Clone, Debug)]
pub struct PiecePlace {
    /// The piece, by its index.
    pub piece: usize,
    /// The branch, by its index in the piece's branches. At a turn, the one the piece goes on
    /// into; at a singular point, the one it starts with, or ends with where it ends elsewhere
    /// than it starts.
    pub branch: usize,
    pub kind: PlaceKind,
    leg: usize,
    /// Is this the turn or the singular point the leg starts at? A leg that starts at an anchor
    /// inside its branch starts at neither.
    starts: bool,
    along: Along,
}

/// What the curve does at a place.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlaceKind {
    /// The ruling cuts the second cylinder twice: the point is inside the branch.
    Inside,
    /// The ruling touches, and the piece goes on from one branch into another.
    Turn,
    /// The ruling touches at a singular point: the piece starts or ends here.
    Singular,
}

/// How far along a leg a ruling is.
#[derive(Clone, Debug)]
struct Along {
    /// Is the seam between the start of the arc and here?
    past_seam: bool,
    ruling: Ruling,
    /// Is the leg run in the direction of its arc?
    forward: bool,
}

impl Along {
    /// The order of two rulings on one leg.
    fn order(&self, other: &Along) -> Ordering {
        let about = self
            .past_seam
            .cmp(&other.past_seam)
            .then_with(|| self.ruling.about_seam(&other.ruling));
        if self.forward { about } else { about.reverse() }
    }
}

impl PiecePlace {
    /// **The order of two places the way their piece runs**, `Equal` exactly where they are one
    /// point. `None` for places on two pieces. The two are read from one curve. Exact.
    ///
    /// A closed or a returning piece is ordered from the point it comes back to, which is first.
    pub fn order(&self, other: &PiecePlace) -> Option<Ordering> {
        (self.piece == other.piece).then(|| {
            self.leg
                .cmp(&other.leg)
                .then_with(|| self.along.order(&other.along))
        })
    }
}

/// What a piece runs through from one of its points to another.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stretch {
    /// The branches in the order they are run through, by their index in the piece's branches.
    /// Each goes on into the next at a turn, the first is entered at the first point and the last
    /// left at the second. One branch is listed twice where the stretch leaves it and comes back.
    pub branches: Vec<usize>,
    /// Is it the whole piece: from a point back to it, or from one end of an open piece to the
    /// other?
    pub whole: bool,
}

impl Piece {
    /// The branch each leg is on, by its index in the piece's branches. A branch with the anchor
    /// inside it is listed last too: the piece comes back on it, up to the anchor.
    fn legs(&self) -> Vec<usize> {
        let mut legs: Vec<usize> = (0..self.branches.len()).collect();
        if let PieceEnds::Closed { at, .. } = self.ends {
            match at {
                AnchorAt::ArcStart => {}
                AnchorAt::ArcEnd => legs.rotate_left(1),
                AnchorAt::Seam => legs.push(0),
            }
        }
        legs
    }
}

impl PairCurve {
    /// **The place of the point `p` on the piece of index `piece`**; `None` where the point is
    /// not on that piece, on the curve or off it, or there is no such piece. A singular point is
    /// on every piece that ends there. Exact and total.
    ///
    /// `pair` is the pair this is the curve of, as stated for it, and `p` is in the frame the two
    /// cylinders are stated in.
    ///
    /// The branch is read, not sought: the arc from the ruling's place between the arc's ends, and
    /// the crossing from the sign of the form's derivative along the ruling, which is zero exactly
    /// where the ruling touches.
    pub fn place<N: Num>(
        &self,
        pair: &Pair<N>,
        piece: usize,
        p: &[NumDef; 3],
    ) -> Option<PiecePlace> {
        let (ruling, z) = pair.frame.ruling_of(p);
        // What is read of a place asks the ruling's place about the axis, which only a ruling of
        // the cylinder has.
        if !pair.shares(&ruling, &z) {
            return None;
        }
        self.place_at(pair, piece, ruling, z)
    }

    /// [`PairCurve::place`] of a point the caller has by its construction on both cylinders — a
    /// point that names where a plane cuts the curve, or an end of a stretch of it. It is not
    /// asked again: for turned cylinders that is a proof of zero, and the dearest question there is.
    pub fn place_on_curve<N: Num>(
        &self,
        pair: &Pair<N>,
        piece: usize,
        p: &[NumDef; 3],
    ) -> Option<PiecePlace> {
        let (ruling, z) = pair.frame.ruling_of(p);
        self.place_at(pair, piece, ruling, z)
    }

    fn place_at<N: Num>(
        &self,
        pair: &Pair<N>,
        piece: usize,
        ruling: Ruling,
        z: NumDef,
    ) -> Option<PiecePlace> {
        let PairCurve::Curve {
            points,
            arcs,
            pieces,
        } = self
        else {
            return None;
        };
        let run = pieces.get(piece)?;
        // The branches of one piece are over one arc.
        let arc = &arcs[run.branches.first()?.0.arc];
        let ends = arc.ends(points);
        let past_seam =
            |r: &Ruling| ends.is_some_and(|[from, _]| r.about_seam(from) == Ordering::Less);

        let (branch, kind, starts) = match pair.steepness(&ruling, &z).sign() {
            Orient::Zero => {
                let Arc::Between(stated) = arc else {
                    return None;
                };
                let at = ends?.map(|end| ruling.about_seam(end) == Ordering::Equal);
                // The end of the arc a branch starts at, and the one it ends at.
                let starting = run.branches.iter().position(|b| at[usize::from(!b.1)]);
                let ending = run.branches.iter().position(|b| at[usize::from(b.1)]);
                let kind = match stated[usize::from(!at[0])] {
                    ArcEnd::Turn { .. } => PlaceKind::Turn,
                    ArcEnd::Singular(_) => PlaceKind::Singular,
                };
                (starting.or(ending)?, kind, starting.is_some())
            }
            side => {
                let inside = ends.is_none_or(|[from, to]| {
                    let after = from.about_seam(&ruling) == Ordering::Less;
                    let before = ruling.about_seam(to) == Ordering::Less;
                    // An arc that runs across the seam, or all the way round to its one end.
                    if from.about_seam(to) == Ordering::Less {
                        after && before
                    } else {
                        after || before
                    }
                });
                let upper = side == Orient::Positive;
                let branch = run.branches.iter().position(|b| b.0.upper == upper)?;
                (inside.then_some(branch)?, PlaceKind::Inside, false)
            }
        };

        let along = |ruling: &Ruling| Along {
            past_seam: past_seam(ruling),
            ruling: ruling.clone(),
            forward: run.branches[branch].1,
        };
        let here = along(&ruling);
        let legs = run.legs();
        // The branch an anchor is inside is the first leg from it and the last one up to it.
        let comes_back = match run.ends {
            PieceEnds::Closed {
                anchor,
                at: AnchorAt::Seam,
            } if branch == 0 => here.order(&along(&points[anchor].ruling)) == Ordering::Less,
            _ => false,
        };
        let leg = if comes_back {
            legs.iter().rposition(|&b| b == branch)?
        } else {
            legs.iter().position(|&b| b == branch)?
        };
        Some(PiecePlace {
            piece,
            branch,
            kind,
            leg,
            starts,
            along: here,
        })
    }

    /// **What the piece runs through from one place to another, the way it runs.** The places are
    /// read from this curve.
    ///
    /// On a closed piece every two places have a stretch: from the later to the earlier it goes on
    /// through the anchor, so the two orders are each other's remainder, and from a place to
    /// itself it is the whole piece. A piece that ends at a singular point is not run past it: a
    /// returning piece is whole from its singular point back to it, and there is a stretch up to
    /// that point as well as one from it.
    ///
    /// `None` where the piece does not run from the one to the other: places on two pieces, or,
    /// on a piece that ends at a singular point, a place and one before it or itself.
    pub fn stretch(&self, from: &PiecePlace, to: &PiecePlace) -> Option<Stretch> {
        let PairCurve::Curve { pieces, .. } = self else {
            return None;
        };
        let order = from.order(to)?;
        let run = pieces.get(from.piece)?;
        let legs = run.legs();
        // A place that starts a leg is reached at the end of the one before.
        let reached = if to.starts { to.leg } else { to.leg + 1 };
        let mut branches = match (order, run.ends) {
            (Ordering::Less, _) => legs.get(from.leg..reached)?.to_vec(),
            (_, PieceEnds::Closed { .. }) => [legs.get(from.leg..)?, legs.get(..reached)?].concat(),
            (_, PieceEnds::Returns(_)) if to.kind == PlaceKind::Singular => {
                legs.get(from.leg..)?.to_vec()
            }
            _ => return None,
        };
        // Two legs on one branch, one after the other, meet at an anchor inside it.
        branches.dedup();
        let whole = match run.ends {
            PieceEnds::Open { .. } => [from, to].iter().all(|p| p.kind == PlaceKind::Singular),
            PieceEnds::Returns(_) | PieceEnds::Closed { .. } => order == Ordering::Equal,
        };
        Some(Stretch { branches, whole })
    }
}

impl<N: Num> Pair<N> {
    /// Is the point at `(a, b, z)` of the frame on both cylinders?
    fn shares(&self, at: &Ruling, z: &NumDef) -> bool {
        let square = |x: &NumDef, over| x.mul(x).mul(&as_def(over));
        let circle = square(at.a(), &self.frame.ee1)
            .add(&square(at.b(), &self.frame.ee2))
            .sub(&as_def(&self.frame.r2));
        let form = || {
            let slope = self.row(3, at).add(&self.steepness(at, z));
            self.at_zero().at(at).add(&slope.mul(z))
        };
        circle.sign() == Orient::Zero && form().sign() == Orient::Zero
    }
}
