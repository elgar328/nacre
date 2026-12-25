//! **The other cylinders' curves, drawn into a chart** — where another solid's lateral face crosses
//! this class's ([`LateralCrossing`]), each branch of the curve the two share is a line of the
//! chart over the slabs its arc covers.
//!
//! The chart of the sections and the rulings is made first ([`super::chart_of`]) and the branches
//! are put into it. A crossing meets none of the chart's sections (`pair_contact` refuses one that
//! does) and no other crossing: at such a point two faces of one solid stand on two cylinders, so it
//! is on an edge or a vertex they share — an edge the boolean's door refuses
//! ([`RejectReason::CylinderPairEdge`]), and a vertex is on a plane class, which no crossing meets. So a branch adds no point
//! to a line that was there: what it adds is the event at each of its ends — a turn, where two
//! branches of one piece meet, or a point the curve crosses itself at, where four meet — and its
//! place in the order of the slabs between.

use super::*;
use nacre_exact::cylinder_pair::{Branch, Frame, Ruling};

/// One branch on this chart: its line, and the first and last events of its arc — `None` over every
/// ruling.
struct Drawn<'c> {
    line: usize,
    crossing: &'c LateralCrossing,
    branch: Branch,
    span: Option<[usize; 2]>,
}

/// Whether going round from `from` to `to` passes `e`, the ends included; from an event to itself is
/// once round. `slab` asks of the slab after event `e`, which `to` ends before.
fn passes([from, to]: [usize; 2], e: usize, n: usize, slab: bool) -> bool {
    let d = (e + n - from) % n;
    let len = if from == to { n } else { (to + n - from) % n };
    if slab { d < len } else { d <= len }
}

pub(super) fn draw(
    jd: &Judge<'_, WorkingPlane>,
    cyl: &WorkingCyl,
    chart: &mut Chart,
) -> Result<(), BoolError> {
    if cyl.crossings.is_empty() {
        return Ok(());
    }
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let frame = Frame::new(&cyl.def);
    let sections = chart.lines.len();
    // The generator of each event.
    let mut at: Vec<Ruling> = chart.events.iter().map(|e| ruling_at(&frame, e)).collect();

    let mut lines = Vec::new();
    for (x, crossing) in cyl.crossings.iter().enumerate() {
        for piece in &crossing.pieces {
            for &(branch, _) in &crossing.piece(piece.local).branches {
                lines.push((x, branch));
            }
        }
    }
    for &(x, b) in &lines {
        for r in cyl.crossings[x].ends(b).into_iter().flatten() {
            turn(chart, &mut at, r);
        }
    }
    let event = |r: &Ruling| at.iter().position(|x| x.about_seam(r) == Ordering::Equal);
    let mut drawn = Vec::with_capacity(lines.len());
    for &(x, branch) in &lines {
        let crossing = &cyl.crossings[x];
        let span = match crossing.ends(branch) {
            None => None,
            Some([from, to]) => Some([
                event(from).ok_or_else(stages)?,
                event(to).ok_or_else(stages)?,
            ]),
        };
        drawn.push(Drawn {
            line: chart.lines.len(),
            crossing,
            branch,
            span,
        });
        chart.lines.push(Line::Branch {
            crossing: x,
            branch,
        });
    }

    let n = chart.events.len();
    let anywhere = [frame.ruling_between(None)];
    for (e, r) in (if n == 0 { &anywhere[..] } else { &at[..] })
        .iter()
        .enumerate()
    {
        // The lines over this generator, by height: the sections as they stood, each branch against
        // each section and against each other branch.
        let was = chart.slabs[e].clone();
        let stood = |l: usize| match chart.events.get(e) {
            Some(ev) => ev.height[l],
            None => was.iter().position(|&x| x == l),
        };
        let mut here: Vec<usize> = (0..sections).collect();
        here.extend(
            drawn
                .iter()
                .filter(|d| d.span.is_none_or(|s| passes(s, e, n, false)))
                .map(|d| d.line),
        );
        let of = |l: usize| l.checked_sub(sections).map(|i| &drawn[i]);
        let height_order = |&a: &usize, &b: &usize| -> Result<Ordering, RejectReason> {
            let against = |l: usize, d: &Drawn<'_>| {
                let w = chart.section(l).and_then(|c| jd.world_rat(c))?;
                let order =
                    d.crossing
                        .pair
                        .section_beside_branch(&w, d.branch.upper, r, Toward::At)?;
                // A crossing meets no section.
                order.is_ne().then_some(order)
            };
            match (of(a), of(b)) {
                (None, None) => Some(stood(a).cmp(&stood(b))),
                (None, Some(d)) => against(a, d),
                (Some(d), None) => against(b, d).map(Ordering::reverse),
                (Some(x), Some(y)) => x
                    .crossing
                    .pair
                    .branch_beside_branch(x.branch.upper, &y.crossing.pair, y.branch.upper, r)
                    // Two branches at one height are one curve's, at a turn or where it crosses
                    // itself.
                    .filter(|o| o.is_ne() || std::ptr::eq(x.crossing, y.crossing)),
            }
            .ok_or(RejectReason::CylinderStagesDisagree)
        };
        combinatorics::try_sort_by(&mut here, height_order).or_reject()?;
        let mut height = vec![None; chart.lines.len()];
        let mut rank = 0;
        for (i, l) in here.iter().enumerate() {
            if i > 0 && height_order(&here[i - 1], l).or_reject()?.is_ne() {
                rank += 1;
            }
            height[*l] = Some(rank);
        }
        // The slab after: of the lines that meet here, the sections keep the order they had there
        // and the lower of a crossing's two branches comes first.
        let mut order: Vec<usize> = was.clone();
        order.extend(
            drawn
                .iter()
                .filter(|d| d.span.is_none_or(|s| passes(s, e, n, true)))
                .map(|d| d.line),
        );
        order.sort_by_key(|&l| (height[l], of(l).is_some_and(|d| d.branch.upper)));
        chart.slabs[e] = order;
        if let Some(ev) = chart.events.get_mut(e) {
            ev.height = height;
        }
    }
    Ok(())
}

/// The generator an event is.
pub(crate) fn ruling_at(frame: &Frame, e: &Event) -> Ruling {
    match &e.at {
        EventAt::Node(at) => frame.ruling_of(&at.0.stated_at(&at.1)).0,
        EventAt::Turn(r) => r.clone(),
    }
}

/// The event at a turn's generator, made where the chart has none there: it splits the slab it is
/// in, whose sections keep their order through it.
fn turn(chart: &mut Chart, at: &mut Vec<Ruling>, r: &Ruling) {
    let mut p = at.len();
    for (e, x) in at.iter().enumerate() {
        match x.about_seam(r) {
            Ordering::Less => {}
            Ordering::Equal => return,
            Ordering::Greater => {
                p = e;
                break;
            }
        }
    }
    let n = at.len();
    let order = if n == 0 {
        chart.slabs[0].clone()
    } else {
        let order = chart.slabs[(p + n - 1) % n].clone();
        chart.slabs.insert(p, order.clone());
        order
    };
    let mut height = vec![None; order.len()];
    for (h, &l) in order.iter().enumerate() {
        height[l] = Some(h);
    }
    at.insert(p, r.clone());
    chart.events.insert(
        p,
        Event {
            at: EventAt::Turn(r.clone()),
            rulings: Vec::new(),
            height,
        },
    );
    for e in chart.rim_events.values_mut().flatten() {
        *e += usize::from(*e >= p);
    }
}

#[cfg(test)]
#[path = "../../tests/branches.rs"]
mod tests;
