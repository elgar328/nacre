//! **A lateral's result faces are the regions of its chart.**
//!
//! The plane side's stages, on the chart: cells → labels (read off the neighbouring classes)
//! → emitted cells → **connected components** → the boundary of each component → the boundary's
//! runs cut into the **neighbouring class's own pieces** (a rim's arcs between its cut nodes, a
//! wall's ruling pieces) → cycles → a `Bound`. A cycle along another cylinder's curve is whole
//! stretches of it, each from one named point to the next ([`along_stretch`]; on a parallel axis a
//! ruling, [`Vertical::Stretch`]). A band, a panel, a
//! chain rim, a hole and a notched panel are one thing here: a component and its boundary cycles.
//! There is no band / panel dispatch, no both-rims-cut rule and no run ladder — a per-interval
//! vocabulary cannot spell a region that crosses a line transversally in one slab and ends on it in
//! another: the corner it asks for is a node no class has.
//!
//! **Two cells are neighbours across an event where they share more than a point of its
//! generator** ([`across`]). A branch is over some slabs only, so a gap has no number that holds
//! from one slab to the next, and one cell may have several beside it.
//!
//! **«Same engine» is the same stages, not the same code.** The planar DCEL's `walk_cells`
//! orders half-edges by angle at a vertex, `nest_cells` asks `point_in_ring` on the plane and
//! `label_cells` propagates from an unbounded root; the chart is an annulus (no unbounded
//! region, wrapping cycles) whose cells are known by construction and whose ways out of a corner
//! are ordered by the slabs' height orders it already holds (`combinatorics::chart_way_out`), and its labels are
//! read rather than propagated — so it runs the stages on its own cells.
//!
//! **Vertices are where the neighbouring class has them.** A boundary run along a rim is cut
//! at the rim's nodes as the split placed them (`Curved::split_rims`) and a run along a ruling at
//! the wall class's piece ends (`Curved.rulings`) — the nodes the neighbouring faces were cut at
//! too; a station the boundary passes straight through gets no vertex unless that class split its
//! edge there. The result's one cleaning pass then drops a node no ring turns at from every ring
//! at once (`arrangement::whole_result_faces`), the lateral's with its neighbour's. That is what
//! keeps the lateral's edges welded to the faces beside them, and what the refused corner
//! violated.

use super::{Cell, CellRead, Chart, Vertical};
use crate::arrangement::Curved;
use crate::assembly::Pinch;
use crate::combinatorics::Wall;
use crate::combinatorics::{ChartWay, NodeId, chart_way_out};
use crate::draft::{Bound, LocalFace, Ring};
use crate::planes::{ClassIx, LateralCrossing, PieceName, WorkingPlane, WorldNum};
use crate::tolerant::Judge;
use crate::{BoolError, OrReject, RejectReason, reject};

/// A corner of the chart: `(event, height)` — a line's height on the event's generator
/// ([`super::Event::height`]), so lines that meet there share it.
type Corner = (usize, usize);

/// One directed boundary edge of the chart, with the region on its left.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Edge {
    /// Along line `line`, over slab `unit` (from event `unit` to `unit + 1`); `ccw` when the
    /// region lies above the line.
    Line { line: usize, unit: usize, ccw: bool },
    /// Along the ruling at event `station`, from height `lo` to `hi`; `up` when the region
    /// lies on the station's −θ side (the cell whose slab *ends* at the station).
    Ruling {
        station: usize,
        lo: usize,
        hi: usize,
        up: bool,
    },
}

/// One boundary piece in travel order: a neighbouring class's own edge.
struct Piece {
    wall: Wall,
    ends: (NodeId, NodeId),
}

/// The regions of a class's chart, each with the cells it covers, and every cell's neighbours (the
/// adjacency the components were joined on — across a wall that is not a slit, between cells
/// that keep the same side of the lateral — read back by the census).
pub(crate) struct Regions {
    pub(crate) cells_of: Vec<Vec<usize>>,
    /// Each region's boundary, as closed walks with the region on the left.
    cycles: Vec<Vec<Vec<Edge>>>,
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) neighbours: Vec<Vec<usize>>,
    /// The stretches, `(crossing, piece)`, where another cylinder touches this one and what is kept
    /// is the regions beyond the two surfaces alone ([`Chart::touch_pinch`]).
    pub(crate) lens_and_far: Vec<(usize, usize)>,
}

/// **An edge of the chart as a way out of the corner it leaves** — along a line over slab `unit`,
/// named by `(unit, line)` for the slab's height order ([`Chart::rank`]), or along the ruling.
fn way_of(e: Edge) -> ChartWay<(usize, usize)> {
    match e {
        Edge::Line {
            line,
            unit,
            ccw: true,
        } => ChartWay::East((unit, line)),
        Edge::Line {
            line,
            unit,
            ccw: false,
        } => ChartWay::West((unit, line)),
        Edge::Ruling { up: true, .. } => ChartWay::Up,
        Edge::Ruling { up: false, .. } => ChartWay::Down,
    }
}

/// **The way back along an edge arrived by** — `+θ` along a line over slab `unit` came in from
/// that slab, so back is `−θ` into it; and the other way round.
fn back_of(e: Edge) -> ChartWay<(usize, usize)> {
    match way_of(e) {
        ChartWay::East(k) => ChartWay::West(k),
        ChartWay::West(k) => ChartWay::East(k),
        ChartWay::Up => ChartWay::Down,
        ChartWay::Down => ChartWay::Up,
    }
}

/// **Which of `outs` the walk leaves a corner by, arriving by `came`** — [`chart_way_out`] with the
/// slabs' height orders the chart already holds as the angles. `None` where it names none.
fn way_out(chart: &Chart, came: Edge, outs: impl Iterator<Item = Edge>) -> Option<usize> {
    let ways: Vec<_> = outs.map(way_of).collect();
    chart_way_out(back_of(came), &ways, |_, (ua, la), (ub, lb)| {
        Some(chart.rank(ua, la).cmp(&chart.rank(ub, lb)))
    })
}

/// The walk's refusal where the split's own record is broken — the trace and the split disagree
/// about where a boundary runs: a run along a rim whose end is not one of the rim's nodes, a run
/// along a ruling the wall's pieces do not tile, a cycle whose pieces do not chain, a component
/// with no outer cycle, a run along an uncut rim — or a rim cut at one node — that is not the whole
/// circle, a cycle whose arc units are not a whole number of turns, the lateral kept on both sides
/// of a station it ends at (`ChordSays::NoPiece`), a cycle whose way out is an edge another cycle
/// already took. What the walk cannot spell is
/// named where it fires: wrapping cycles other than one lower and one upper (`ArcBoundNotYet`).
fn split_disagrees() -> BoolError {
    reject(RejectReason::CylinderStagesDisagree)
}

/// A cell the region goes on into across an event — `None` past the lines of the slab there, where no
/// lateral face is — over the heights `lo` to `hi` its side and the
/// other's share, and the ruling standing there.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Across {
    pub(crate) cell: Option<usize>,
    lo: usize,
    hi: usize,
    wall: Option<usize>,
}

/// **What lies across a cell's two events** — `[west, east]`: every cell of the slab beside whose
/// side shares more than a point with this one's on the generator between them, and what of this
/// one's side no cell there shares. A gap whose lines
/// meet there shares none. With one event the slab runs round to itself, and a cell lies across both
/// its own sides. Empty with no event.
pub(crate) fn across(
    chart: &Chart,
    cells: &[Cell],
    in_slab: &[Vec<usize>],
) -> Vec<[Vec<Across>; 2]> {
    let ns = chart.events.len();
    cells
        .iter()
        .map(|c| {
            if ns == 0 {
                return [Vec::new(), Vec::new()];
            }
            let side = |e: usize, slab: usize| {
                let at = |c: &Cell| c.lines.map(|l| chart.height(e, l));
                let [a, b] = at(c);
                let share = |cell: Option<usize>, [x, y]: [usize; 2]| {
                    let (lo, hi) = (a.max(x), b.min(y));
                    (lo < hi).then(|| Across {
                        cell,
                        lo,
                        hi,
                        wall: chart.wall_over(e, lo, hi),
                    })
                };
                // The slab's cells tile the heights between its first line and its last.
                let ends = in_slab[slab].iter().flat_map(|&cell| at(&cells[cell]));
                let past = match (ends.clone().min(), ends.max()) {
                    (Some(first), Some(last)) => [Some([a, first]), Some([last, b])],
                    _ => [Some([a, b]), None],
                };
                (in_slab[slab].iter())
                    .filter_map(|&cell| share(Some(cell), at(&cells[cell])))
                    .chain(
                        past.into_iter()
                            .flatten()
                            .filter_map(|ends| share(None, ends)),
                    )
                    .collect()
            };
            [
                side(c.slab, (c.slab + ns - 1) % ns),
                side((c.slab + 1) % ns, (c.slab + 1) % ns),
            ]
        })
        .collect()
}

/// The cells of each slab, lowest first.
pub(crate) fn by_slab(chart: &Chart, cells: &[Cell]) -> Vec<Vec<usize>> {
    let mut out = vec![Vec::new(); chart.slabs.len()];
    for (ci, c) in cells.iter().enumerate() {
        debug_assert_eq!(out[c.slab].len(), c.gap, "cells come gap by gap");
        out[c.slab].push(ci);
    }
    out
}

#[allow(clippy::too_many_lines)]
pub(crate) fn regions<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    k: usize,
    kind: crate::BoolKind,
    chart: &Chart,
    cells: &[Cell],
    reads: &[CellRead<'_>],
) -> Result<Regions, BoolError> {
    let def = &cyls[k].def;
    // ── 1. Events: the chart's, in θ order; a cell is a slab crossed with a gap. ──
    let ns = chart.events.len();
    let in_slab = by_slab(chart, cells);
    let across = across(chart, cells, &in_slab);

    // **Where the lateral ends although both sides keep it** — a ruling's station
    // ([`Chart::slit_at`]): on the lateral's material side, the result has nothing between two of
    // the half-faces round the line, so what is kept on the two sides meets on the line alone. The
    // lateral is cut there — no adjacency across, and a boundary on both sides even within one
    // component — so the line becomes an edge the walls' faces round it use too, and the
    // assembly sees the touch: four uses of one edge in one solid, or two solids apart. Run
    // through as one face, the lateral hides it under a shell every count calls closed.
    let mut slits: Vec<bool> = (0..chart.theta.len())
        .map(|j| chart.slit_at(jd, def, j, kind).or_reject())
        .collect::<Result<_, BoolError>>()?;

    // ── 2. Emitted cells and their components (4-adjacency, θ-periodic). ──
    let emitted: Vec<bool> = reads.iter().map(|r| r.emit == Some(true)).collect();
    // **One lateral face has one orientation.** A cell's material lies inside the cylinder where
    // its inside chamber is kept, and the face then looks away from the axis. A class carrying
    // both operands' faces can keep the inside on one side of a line and the outside on the other
    // (a notch's lateral beside the other solid's pin): the cells either side are two faces, and the
    // line between them is the boundary of both — as a coplanar class's cells of different `flip`
    // are different faces.
    let inside_kept: Vec<Option<bool>> = reads.iter().map(|r| r.inside_kept).collect();
    // A station with a wall that draws no piece is the lateral's own edge (`ChordSays::NoPiece`),
    // and `slit_at` reads it as one the lateral does not cross. Cells kept on both its sides at a
    // height they share would be the lateral crossing it after all — the premise broken, refused
    // rather than walked through. A cell whose two walls are this one station (the circle opened there
    // alone) lies on both its sides.
    let mut kept = vec![false; chart.theta.len()];
    // **At a line another cylinder touches this one along** the wedges kept alone are parted by the
    // same slit, and the regions beyond the two surfaces are named for the assembly
    // ([`Chart::touch_pinch`]). A stretch has one answer over all its cells: no plane crosses both
    // faces inside it.
    let mut touch: Vec<Option<Option<Pinch>>> = vec![None; chart.theta.len()];
    for ci in (0..cells.len()).filter(|&ci| emitted[ci]) {
        for x in &across[ci][1] {
            let (Some(j), Some(y)) = (x.wall, x.cell) else {
                continue;
            };
            if !emitted[y] {
                continue;
            }
            kept[j] = true;
            if let Vertical::Stretch { crossing, piece } = chart.theta[j].by {
                let how = chart
                    .touch_pinch(cyls, k, (crossing, piece), kind, [&reads[ci], &reads[y]])
                    .or_reject()?;
                if touch[j].replace(how).is_some_and(|other| other != how) {
                    return Err(reject(RejectReason::LabelConflict));
                }
            }
        }
    }
    let mut lens_and_far = Vec::new();
    for (j, how) in touch.into_iter().enumerate() {
        match (how.flatten(), &chart.theta[j].by) {
            (Some(Pinch::LensAndFar), &Vertical::Stretch { crossing, piece }) => {
                lens_and_far.push((crossing, piece));
            }
            (how, _) => slits[j] |= how == Some(Pinch::Wedges),
        }
    }
    let slit = |j: usize| slits.get(j).copied().unwrap_or(false);
    for j in (0..kept.len()).filter(|&j| kept[j]) {
        let one_sided = chart.theta[j].wall().is_some_and(|w| {
            w.station.as_ref().is_some_and(|st| {
                st.chords
                    .iter()
                    .any(|c| matches!(c.says, super::ChordSays::NoPiece))
            })
        });
        if one_sided {
            return Err(split_disagrees());
        }
    }
    let neighbours: Vec<Vec<usize>> = (0..cells.len())
        .map(|ci| {
            let c = &cells[ci];
            let mut out: Vec<usize> = across[ci]
                .iter()
                .flatten()
                .filter(|x| !x.wall.is_some_and(slit))
                .filter_map(|x| x.cell)
                .collect();
            let column = &in_slab[c.slab];
            out.extend(c.gap.checked_sub(1).map(|g| column[g]));
            out.extend(column.get(c.gap + 1));
            out.retain(|&y| inside_kept[y] == inside_kept[ci]);
            out
        })
        .collect();
    let mut comp: Vec<Option<usize>> = vec![None; cells.len()];
    let mut components: Vec<Vec<usize>> = Vec::new();
    for ci in 0..cells.len() {
        if !emitted[ci] || comp[ci].is_some() {
            continue;
        }
        let id = components.len();
        let mut stack = vec![ci];
        let mut members = Vec::new();
        comp[ci] = Some(id);
        while let Some(x) = stack.pop() {
            members.push(x);
            for &y in &neighbours[x] {
                if emitted[y] && comp[y].is_none() {
                    comp[y] = Some(id);
                    stack.push(y);
                }
            }
        }
        members.sort_unstable();
        components.push(members);
    }

    // ── 3–4. Per component: boundary edges → cycles. ──
    let mut cycles_of: Vec<Vec<Vec<Edge>>> = Vec::new();
    for (id, members) in components.iter().enumerate() {
        let in_c = |ci: usize| comp[ci] == Some(id);
        let mut edges: Vec<Edge> = Vec::new();
        for &ci in members {
            let c = &cells[ci];
            let u = c.slab;
            let below = c.gap.checked_sub(1).map(|g| in_slab[u][g]);
            if !below.is_some_and(in_c) {
                edges.push(Edge::Line {
                    line: c.lines[0],
                    unit: u,
                    ccw: true,
                });
            }
            let above = in_slab[u].get(c.gap + 1).copied();
            if !above.is_some_and(in_c) {
                edges.push(Edge::Line {
                    line: c.lines[1],
                    unit: u,
                    ccw: false,
                });
            }
            // With one event the slab runs round to where it started: the cell is its own
            // neighbour on both sides, and only a slit there bounds it.
            for (east, side) in [(true, &across[ci][1]), (false, &across[ci][0])] {
                // **The region ends at an event only on a ruling** — or at the point its gap
                // pinches to, which needs no edge. An event with no ruling across the gap (a rim
                // cut there, a ruling between other lines) carries no line the boundary could run
                // along — the chart has no vertical line for it.
                for x in side {
                    if x.cell.is_some_and(in_c) && !x.wall.is_some_and(slit) {
                        continue;
                    }
                    x.wall
                        .ok_or_else(|| reject(RejectReason::RulingBoundNotYet))?;
                    edges.push(Edge::Ruling {
                        station: if east { (u + 1) % ns } else { u },
                        lo: x.lo,
                        hi: x.hi,
                        up: east,
                    });
                }
            }
        }
        // Sorted by where each edge lies — a line's place in its slab, a ruling's lower height —
        // so the cycles start where they always have.
        edges.sort_by_key(|e| match *e {
            Edge::Line { line, unit, ccw } => (0, chart.rank(unit, line), unit, usize::from(ccw)),
            Edge::Ruling {
                station, lo, up, ..
            } => (1, lo, station, usize::from(up)),
        });
        edges.dedup();

        // ── cycles: each the orbit of `chart_way_out` from its first edge, closed when the rule
        //    leaves by that edge. Coming back to the first corner does not close it: where the
        //    region touches itself there (a hole touching the outer boundary at a corner), that is
        //    half the cycle, and closing on it would spell the corner's two sectors as two loops ──
        let mut used = vec![false; edges.len()];
        let mut cycles: Vec<Vec<Edge>> = Vec::new();
        for start in 0..edges.len() {
            if used[start] {
                continue;
            }
            let mut cyc = vec![edges[start]];
            used[start] = true;
            let mut at = ends(chart, edges[start]).1;
            let mut last = edges[start];
            loop {
                let outs: Vec<usize> = (0..edges.len())
                    .filter(|&j| ends(chart, edges[j]).0 == at)
                    .collect();
                let Some(j) = way_out(chart, last, outs.iter().map(|&j| edges[j])).map(|i| outs[i])
                else {
                    return Err(split_disagrees());
                };
                if j == start {
                    break;
                }
                if used[j] {
                    return Err(split_disagrees());
                }
                used[j] = true;
                cyc.push(edges[j]);
                last = edges[j];
                at = ends(chart, edges[j]).1;
            }
            cycles.push(cyc);
        }
        cycles_of.push(cycles);
    }
    Ok(Regions {
        cells_of: components,
        cycles: cycles_of,
        neighbours,
        lens_and_far,
    })
}

#[cfg(test)]
impl Regions {
    /// How often each boundary walk goes round the axis.
    pub(crate) fn windings(&self, chart: &Chart) -> Vec<Vec<i64>> {
        let turn = |cyc: &Vec<Edge>| {
            cyc.iter()
                .map(|e| match *e {
                    Edge::Line { ccw: true, .. } => 1,
                    Edge::Line { ccw: false, .. } => -1,
                    Edge::Ruling { .. } => 0,
                })
                .sum::<i64>()
                / chart.slabs.len() as i64
        };
        self.cycles
            .iter()
            .map(|r| r.iter().map(turn).collect())
            .collect()
    }
}

/// The corners a directed edge runs from and to.
fn ends(chart: &Chart, e: Edge) -> (Corner, Corner) {
    let (a, b, forward) = match e {
        Edge::Line { line, unit, ccw } => {
            let next = (unit + 1) % chart.slabs.len();
            (
                (unit, chart.height(unit, line)),
                (next, chart.height(next, line)),
                ccw,
            )
        }
        Edge::Ruling {
            station,
            lo,
            hi,
            up,
        } => ((station, lo), (station, hi), up),
    };
    if forward { (a, b) } else { (b, a) }
}

/// **The stretch of another cylinder's curve an edge is on** — its crossing and place among that
/// crossing's stretches, and whether it is walked the way the stretch runs.
fn stretch_of<N: WorldNum>(
    chart: &Chart,
    crossings: &[LateralCrossing<N>],
    e: Edge,
) -> Option<(usize, usize, bool)> {
    let Edge::Line { line, ccw, .. } = e else {
        return None;
    };
    let super::Line::Branch {
        crossing,
        piece,
        leg,
    } = chart.lines[line]
    else {
        return None;
    };
    let along = crossings[crossing].pieces[piece].run.legs()[leg].along;
    Some((crossing, piece, ccw == along))
}

/// **A run along a stretch of another cylinder's curve, as a wall** of class `k`'s face — the whole
/// stretch, walked once: a named point ends it, and nothing else leaves it.
fn along_stretch<N: WorldNum>(
    k: usize,
    chart: &Chart,
    crossings: &[LateralCrossing<N>],
    run: &[Edge],
) -> Result<(PieceName, bool), BoolError> {
    let (x, p, way) = stretch_of(chart, crossings, run[0]).ok_or_else(split_disagrees)?;
    let piece = &crossings[x].pieces[p];
    // A walk takes an edge once, so as many edges as the stretch has slabs are the stretch.
    let whole = chart
        .slabs
        .iter()
        .flatten()
        .filter(|&&l| {
            matches!(chart.lines[l], super::Line::Branch { crossing, piece, .. }
                if (crossing, piece) == (x, p))
        })
        .count();
    if run.len() != whole {
        return Err(split_disagrees());
    }
    let mut cyls = [k, crossings[x].other];
    cyls.sort_unstable();
    let name = PieceName::new(cyls, piece.place, piece.ends);
    Ok((name, way == piece.same))
}

/// **Each region as a face**: its cycles cut into the neighbouring classes' own pieces.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn faces<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    k: usize,
    def: &nacre_exact::Cylinder<N>,
    chart: &Chart,
    cells: &[Cell],
    reads: &[CellRead<'_>],
    curved: &Curved<N>,
    crossings: &[LateralCrossing<N>],
    found: &Regions,
) -> Result<Vec<LocalFace>, BoolError> {
    let ns = chart.events.len();
    let units = ns.max(1);
    let inside_kept: Vec<Option<bool>> = reads.iter().map(|r| r.inside_kept).collect();
    let same_run = |a: Edge, b: Edge| -> bool {
        let of = |e| stretch_of(chart, crossings, e);
        if of(a).is_some() || of(b).is_some() {
            return of(a) == of(b);
        }
        match (a, b) {
            (
                Edge::Line {
                    line: l1, ccw: c1, ..
                },
                Edge::Line {
                    line: l2, ccw: c2, ..
                },
            ) => l1 == l2 && c1 == c2,
            (
                Edge::Ruling {
                    station: s1,
                    up: u1,
                    ..
                },
                Edge::Ruling {
                    station: s2,
                    up: u2,
                    ..
                },
            ) => s1 == s2 && u1 == u2,
            _ => false,
        }
    };
    // The class of a section, where this cylinder marks a circle on it — cut or whole.
    let class_on = |line: usize| -> Option<usize> {
        let c = chart.section(line)?;
        (curved.split_rims.contains_key(&(k, c)) || curved.disk_labels.contains_key(&(k, c)))
            .then_some(c)
    };
    // A run along rim `c` ends at one of the rim's own nodes: every node it is cut at is an event
    // (`Chart::events`), and the run turns only where something cuts the rim.
    let rim_node_at = |c: usize, s: usize| -> Option<usize> {
        chart.rim_events.get(&c)?.iter().position(|&e| e == s)
    };

    let mut faces: Vec<LocalFace> = Vec::new();
    for (members, cycles) in found.cells_of.iter().zip(&found.cycles) {
        // ── runs → pieces → rings ──
        // **Each cycle's winding about the axis, by its arc units.** An arc edge covers one
        // slab, `+1` walked counter-clockwise (`ccw` — the face above it) and `−1` against, and
        // a ruling covers none; a closed cycle returns to its station, so the sum is a whole
        // number of turns — `+1` for the lower boundary of a face that wraps the axis, `−1` for
        // its upper one, `0` for a cycle that does not wrap. No seam is read: the count is the
        // chart's own, wherever `θ = 0` falls.
        let winding = |cyc: &[Edge]| -> Result<i64, BoolError> {
            let units_walked: i64 = cyc
                .iter()
                .map(|e| match *e {
                    Edge::Line { ccw: true, .. } => 1,
                    Edge::Line { ccw: false, .. } => -1,
                    Edge::Ruling { .. } => 0,
                })
                .sum();
            let per_turn = units as i64;
            if units_walked % per_turn != 0 {
                return Err(split_disagrees());
            }
            Ok(units_walked / per_turn)
        };
        let mut bounds: Vec<(Bound, i64)> = Vec::new();
        let mut lowest_bottom: Option<usize> = None;
        // The bottom of the component's first cell — the lowest of its slab — is a boundary.
        let bottom = Edge::Line {
            line: cells[members[0]].lines[0],
            unit: cells[members[0]].slab,
            ccw: true,
        };
        for cyc in cycles {
            let w = winding(cyc)?;
            // The outer cycle of a component that does not wrap the axis is the one holding the
            // bottom of its lowest cell in a slab — below it the slab runs on without the
            // component, so it is never a hole's side. Each cycle is one bound, in order.
            if cyc.contains(&bottom) && lowest_bottom.is_none() {
                lowest_bottom = Some(bounds.len());
            }
            let mut runs: Vec<Vec<Edge>> = Vec::new();
            for &e in cyc {
                match runs.last_mut() {
                    Some(r) if same_run(r[0], e) => r.push(e),
                    _ => runs.push(vec![e]),
                }
            }
            if runs.len() > 1 && same_run(runs[0][0], runs[runs.len() - 1][0]) {
                let last = runs.pop().expect("two runs at least");
                let first = std::mem::take(&mut runs[0]);
                runs[0] = last.into_iter().chain(first).collect();
            }
            let mut pieces: Vec<Piece> = Vec::new();
            let mut whole: Option<Bound> = None;
            for run in &runs {
                if stretch_of(chart, crossings, run[0]).is_some() {
                    let (name, forward) = along_stretch(k, chart, crossings, run)?;
                    match crate::combinatorics::piece_nodes(crossings, name, forward) {
                        Some([a, b]) => pieces.push(Piece {
                            wall: Wall::Piece { name, forward },
                            ends: (a, b),
                        }),
                        None => whole = Some(Bound::Piece { name, forward }),
                    }
                    continue;
                }
                let (ca, _) = ends(chart, run[0]);
                let (_, cb) = ends(chart, *run.last().expect("a run has an edge"));
                match run[0] {
                    Edge::Line { line, ccw, .. } => {
                        let c = class_on(line).ok_or_else(split_disagrees)?;
                        let full = ns == 0 || run.len() == ns;
                        // An uncut rim is the assembly's closed edge — whole or nothing.
                        let Some(rim) = curved.split_rims.get(&(k, c)) else {
                            if !full {
                                return Err(split_disagrees());
                            }
                            whole = Some(Bound::Rim { plane: c, ccw });
                            continue;
                        };
                        // A cut rim's pieces are the arcs between its consecutive nodes — the
                        // split's, which the cap's ring holds too; the result's one cleaning pass
                        // drops a node neither ring turns at from both. The arc labels are not
                        // consulted for the edges. Each piece carries the rim's plane `c`, which
                        // the assembly checks against the cap's.
                        let m = rim.nodes.len();
                        // No node at all is a rim the split never cut. A rim cut at **one** node — a
                        // vertex alone on its circle — is one piece, the arc from that node back to
                        // itself, and only a run the whole way round reaches it: the run's two ends
                        // are that node, so a run ending part way round is the stages disagreeing.
                        if m == 0 || (m == 1 && !full) {
                            return Err(split_disagrees());
                        }
                        // A run starts at its first corner's node, a whole turn too (both ends
                        // that node): between other runs it must, for the pieces to chain. A
                        // cycle that is the rim alone may start at an event the rim is not cut
                        // at, and any node gives the same circle.
                        let (pa, pb) = if full && runs.len() == 1 {
                            (0, 0)
                        } else {
                            (
                                rim_node_at(c, ca.0).ok_or_else(split_disagrees)?,
                                rim_node_at(c, cb.0).ok_or_else(split_disagrees)?,
                            )
                        };
                        let mut p = pa;
                        loop {
                            let q = if ccw { (p + 1) % m } else { (p + m - 1) % m };
                            let (from, to) = if ccw {
                                (rim.nodes[p], rim.nodes[q])
                            } else {
                                (rim.nodes[q], rim.nodes[p])
                            };
                            pieces.push(Piece {
                                wall: Wall::Arc {
                                    cyl: k,
                                    ccw,
                                    plane: c,
                                },
                                ends: if ccw { (from, to) } else { (to, from) },
                            });
                            p = q;
                            if p == pb {
                                break;
                            }
                        }
                    }
                    Edge::Ruling { station, up, .. } => {
                        // The run's two heights on the station's generator, lower first.
                        let (h_lo, h_hi) = if up { (ca.1, cb.1) } else { (cb.1, ca.1) };
                        // The station's rulings are the event's; each states what draws it.
                        let h = |l: usize| chart.height(station, l);
                        let mut segs: Vec<usize> = chart.events[station]
                            .rulings
                            .iter()
                            .copied()
                            .filter(|&j| {
                                let [a, b] = chart.theta[j].on;
                                h(a) >= h_lo && h(b) <= h_hi
                            })
                            .collect();
                        segs.sort_by_key(|&j| h(chart.theta[j].on[0]));
                        let tiled = !segs.is_empty()
                            && h(chart.theta[segs[0]].on[0]) == h_lo
                            && h(chart.theta[*segs.last().expect("non-empty")].on[1]) == h_hi
                            && segs.windows(2).all(|w| {
                                h(chart.theta[w[0]].on[1]) == h(chart.theta[w[1]].on[0])
                                    && chart.theta[w[0]].end[1] == chart.theta[w[1]].end[0]
                            });
                        if !tiled {
                            return Err(split_disagrees());
                        }
                        let ordered: Vec<usize> = if up {
                            segs
                        } else {
                            segs.into_iter().rev().collect()
                        };
                        for j in ordered {
                            let [e0, e1] = chart.theta[j].end;
                            if let Vertical::Stretch { crossing, piece } = chart.theta[j].by {
                                let x = &crossings[crossing];
                                let piece = &x.pieces[piece];
                                pieces.push(Piece {
                                    wall: Wall::Piece {
                                        name: piece.name([k, x.other]),
                                        forward: up == piece.same,
                                    },
                                    ends: if up { (e0, e1) } else { (e1, e0) },
                                });
                                continue;
                            }
                            let (wall, sd) = chart.ruling_name(jd, k, def, j).or_reject()?;
                            pieces.push(Piece {
                                wall: Wall::Ruling {
                                    cyl: k,
                                    side: sd,
                                    up,
                                    plane: wall,
                                },
                                ends: if up { (e0, e1) } else { (e1, e0) },
                            });
                        }
                    }
                }
            }
            // An uncut rim is a cycle by itself, and so is a closed piece nothing cuts: anything
            // else on its cycle meets it, and what something meets is cut — the stages disagree, and
            // the other runs would be dropped with the rim or the piece kept whole.
            if whole.is_some() && runs.len() > 1 {
                return Err(split_disagrees());
            }
            if let Some(whole) = whole {
                bounds.push((whole, w));
                continue;
            }
            // Two pieces close a cycle here, straight or not — a slit's two sides are a digon of
            // rulings, which the assembly's shell guard then names — and one piece does only as the
            // arc from a node back to itself. (Not `combinatorics::ring_floor`: its three for a
            // straight ring is the plane's fact, and would call the slit's digon a broken split.)
            let n = pieces.len();
            let self_loop = n == 1
                && matches!(pieces[0].wall, Wall::Arc { .. } | Wall::Piece { .. })
                && pieces[0].ends.0 == pieces[0].ends.1;
            if n < 2 && !self_loop {
                return Err(split_disagrees());
            }
            let mut nodes = Vec::with_capacity(n);
            let mut walls = Vec::with_capacity(n);
            for (p, piece) in pieces.iter().enumerate() {
                if piece.ends.1 != pieces[(p + 1) % n].ends.0 {
                    return Err(split_disagrees());
                }
                nodes.push(piece.ends.0);
                walls.push(piece.wall);
            }
            bounds.push((Bound::Ring(Ring::new(nodes, walls)), w));
        }
        let flip = !inside_kept[members[0]].expect("an emitted cell has a chamber");
        // **The outer bound: the lower rim of a face that wraps, or the lowest-bottom cycle of
        // one that does not.** A connected region of the band has either no wrapping boundary or
        // exactly one of each sense — a second lower rim would cut the region in two — so
        // anything else is a walk this chart does not arrange.
        let up: Vec<usize> = (0..bounds.len()).filter(|&i| bounds[i].1 == 1).collect();
        let down = bounds.iter().filter(|b| b.1 == -1).count();
        if bounds.iter().any(|b| b.1.abs() > 1) {
            return Err(reject(RejectReason::ArcBoundNotYet));
        }
        let o = match (&up[..], down) {
            ([o], 1) => *o,
            ([], 0) => lowest_bottom.ok_or_else(split_disagrees)?,
            _ => return Err(reject(RejectReason::ArcBoundNotYet)),
        };
        let mut bounds: Vec<Bound> = bounds.into_iter().map(|(b, _)| b).collect();
        let outer = bounds.remove(o);
        let face = LocalFace {
            surf: ClassIx::Cyl(k),
            outer,
            inner: bounds,
            flip,
        };
        faces.push(face);
    }
    Ok(faces)
}

#[cfg(test)]
#[path = "../../tests/regions.rs"]
mod tests;
