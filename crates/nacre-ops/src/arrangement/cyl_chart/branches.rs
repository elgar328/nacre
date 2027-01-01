//! **The other cylinders' curves, as lines of a chart** — where another cylinder's lateral faces meet
//! this class's ([`LateralCrossing`]), each leg of a stretch both have a face on is a line of the chart
//! over the slabs between its two ends.
//!
//! A stretch ends at a named point: a point a plane class holds — where it meets that class's section
//! or ruling, cut at the same point — or one the curve crosses itself at. Two crossings with
//! different cylinders meet at a point of three, which is one row of the operation's table
//! (`pair_contact`) and an end of both legs where a plane class holds it; where none does
//! `own_pairs::no_three` refuses it. So a leg is met at its ends alone.

use super::*;
use crate::planes::{Leg, WorldNum};
use nacre_exact::Num;
use nacre_exact::cylinder_pair::{Frame, Ruling};
use std::cell::OnceCell;

/// Whether going round from `from` to `to` passes `e`, the ends included; from an event to itself is
/// once round. `slab` asks of the slab after event `e`, which `to` ends before.
pub(super) fn passes([from, to]: [usize; 2], e: usize, n: usize, slab: bool) -> bool {
    let d = (e + n - from) % n;
    let len = if from == to { n } else { (to + n - from) % n };
    if slab { d < len } else { d <= len }
}

/// A generator of the cylinder the lines are compared on.
pub(super) struct Generator<N: Num = nacre_exact::Rat> {
    pub(super) at: Option<EventAt<N>>,
    ruling: OnceCell<Ruling>,
}

impl<N: WorldNum> Generator<N> {
    pub(super) fn new(at: Option<EventAt<N>>) -> Generator<N> {
        Generator {
            at,
            ruling: OnceCell::new(),
        }
    }

    pub(super) fn ruling(&self, frame: &Frame<N>) -> &Ruling {
        self.ruling.get_or_init(|| match &self.at {
            Some(at) => ruling_at(frame, at),
            None => frame.ruling_between(None),
        })
    }
}

/// **Which of two lines of the chart is higher** — the one comparator every order of the chart is
/// asked of.
pub(super) struct Heights<'a, 'j, N: Num = nacre_exact::Rat> {
    pub(super) jd: &'a Judge<'j, WorkingPlane<N>>,
    pub(super) cyl: &'a WorkingCyl<N>,
    pub(super) lines: &'a [Line],
    pub(super) frame: Frame<N>,
}

impl<N: WorldNum> Heights<'_, '_, N> {
    pub(super) fn leg(&self, l: usize) -> Option<(&LateralCrossing<N>, &Leg)> {
        let Line::Branch {
            crossing,
            piece,
            leg,
        } = self.lines[l]
        else {
            return None;
        };
        let x = &self.cyl.crossings[crossing];
        Some((x, &x.pieces[piece].run.legs()[leg]))
    }

    /// Lines `a` and `b` on the generator `g`, or just after it: `Equal` where they meet. At no
    /// event, on every generator.
    pub(super) fn order(
        &self,
        a: usize,
        b: usize,
        g: &Generator<N>,
        toward: Toward,
    ) -> Result<Ordering, RejectReason> {
        let stages = RejectReason::CylinderStagesDisagree;
        let world = |c: usize| self.jd.world_rat(c).ok_or(RejectReason::WitnessNotRational);
        let against = |c: usize, (x, leg): (&LateralCrossing<N>, &Leg), toward| {
            x.pair
                .section_beside_branch(&world(c)?, leg.branch.upper, g.ruling(&self.frame), toward)
                .ok_or(stages)
        };
        if a == b {
            return Ok(Ordering::Equal);
        }
        match (self.lines[a], self.lines[b]) {
            (Line::Section(p), Line::Section(q)) => match &g.at {
                Some(EventAt::Turn(r)) => {
                    let h = |c: usize| self.frame.height_of(&world(c)?, r).ok_or(stages);
                    let (p, q) = (h(p)?, h(q)?);
                    match p.cmp_value(&q) {
                        // Two sections meet at a node of their own.
                        Ordering::Equal => Err(stages),
                        o => Ok(o),
                    }
                }
                Some(EventAt::Node(at)) => {
                    combinatorics::line_order(self.jd, &self.cyl.def, p, q, Some(at), toward)
                }
                None => {
                    combinatorics::line_order(self.jd, &self.cyl.def, p, q, None, Toward::After)
                }
            },
            (Line::Section(c), Line::Branch { .. }) => {
                against(c, self.leg(b).expect("a branch"), toward)
            }
            (Line::Branch { .. }, Line::Section(c)) => {
                against(c, self.leg(a).expect("a branch"), toward).map(Ordering::reverse)
            }
            (Line::Branch { .. }, Line::Branch { .. }) => {
                let ((x, p), (y, q)) = (self.leg(a).expect("a branch"), self.leg(b).expect("one"));
                let (up, uq) = (p.branch.upper, q.branch.upper);
                let at = x
                    .pair
                    .branch_beside_branch(up, &y.pair, uq, g.ruling(&self.frame))
                    .ok_or(stages)?;
                if at.is_ne() {
                    return Ok(at);
                }
                // Two branches at one height are one curve's: at a turn, at a point the curve crosses
                // itself at, or where a stretch ends.
                if x.other != y.other {
                    return Err(RejectReason::CylinderPairContact);
                }
                match toward {
                    Toward::At => Ok(at),
                    _ => match up.cmp(&uq) {
                        Ordering::Equal => Err(stages),
                        o => Ok(o),
                    },
                }
            }
        }
    }
}

/// The generator an event is.
pub(crate) fn ruling_at<N: WorldNum>(frame: &Frame<N>, at: &EventAt<N>) -> Ruling {
    match at {
        EventAt::Node(at) => frame.ruling_of(&at.0.stated_at(&at.1)).0,
        EventAt::Turn(r) => r.clone(),
    }
}

/// **The generators the crossings make events of**: every end of a leg, and every point of two or more
/// cylinders on class `k` a plane class has something at.
pub(super) fn rulings_of<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    k: usize,
    cyl: &WorkingCyl<N>,
    frame: &Frame<N>,
) -> Vec<Ruling> {
    cyl.crossings
        .iter()
        .flat_map(|x| {
            let ends = x.pieces.iter().flat_map(|p| p.run.legs());
            ends.filter_map(|l| l.ends.clone()).flatten()
        })
        .chain(
            jd.shared_points()
                .iter()
                .filter(|p| !p.planes.is_empty() && p.on.contains(&k))
                .map(|p| frame.ruling_of(&p.at).0),
        )
        .collect()
}

#[cfg(test)]
#[path = "../../tests/branches.rs"]
mod tests;
