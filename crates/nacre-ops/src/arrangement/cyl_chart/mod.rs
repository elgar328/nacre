//! **The arrangement's second arm: a cylinder's own chart.**
//!
//! The plane side does not walk faces by hand: each plane class gets a **cell complex** (`super`'s
//! `walk_cells → nest_cells → label_cells → emit_faces`) in place of per-face case-work. The
//! cylinder side does the same on its own grid: the lateral has an **isometric
//! chart** `(z, r·θ)` where the seam is only the chart's cut line, so notches, holes and
//! θ-panels all become cells. This module runs the whole arm — the two axes, the cells
//! (`read_cell`), the regions walk (`regions`) and the emit (`emit`) — and a region's bounds are
//! its cycles as they stand, the outer one picked by its winding (its arc units), with no seam
//! edge written anywhere.
//!
//! **Same stages, not same code.** The chart is an annulus where the plane side is an unbounded
//! DCEL, so it runs the stages on its own cells rather than calling the plane side's — `regions`
//! states what that costs and why.
//!
//! ## What the lines are — a derivation, not a measurement
//!
//! A curve on the lateral is a ruling (θ fixed) or a graph over θ: a plane not along the axis
//! meets the cylinder in `z(θ) = a + b·cosθ + c·sinθ`, a circle at one height when it is across
//! the axis. A branch of the curve another cylinder shares with this one is a graph over the θ of
//! its arc, and where the two axes are parallel the curve is two rulings, or the one they touch along,
//! drawn by no plane ([`Vertical::Stretch`]). The chart's **lines** are the graphs, sections and branches ([`Line`]),
//! and all it asks of two of them is which is higher on a generator ([`combinatorics::line_order`]
//! for two sections, [`branches`] where one is a branch); a slab's order and a generator's heights
//! hold the answers ([`Chart::slabs`], [`Event::height`]). The population gate
//! (`planes`) sorts every `(plane class, cylinder class)` pair into five, and three leave a mark
//! on the lateral:
//!
//! | plane vs axis | distance | on the lateral | suite |
//! |---|---|---|---|
//! | `n ∥ m` | — | a **circle** — the chart's *horizontal* | 22,220 |
//! | `n ⊥ m` | `0 ≤ d < r` | **two rulings** — the chart's *vertical* | 4,616 |
//! | `n ⊥ m` | `d = r` | **no line** from another solid's plane where its tangency divides nothing; where the operation parts the material along it, the wall's knife — a ruling of `side = 0` with **no chord**, or on a secant wall's ruling, two spokes of that ruling's station ([`Station::tangent_rulings`]); where its face **ends** on a secant wall's ruling, a spoke of that ruling's station ([`Station::tangent`]); the face's **own** tangent wall is a ruling of `side = 0` with **no chord**, where the face ends | 2,062 |
//! | `n ⊥ m` | `d > r`, or no face reaching the lateral | nothing | 24,661 |
//! | oblique | — | a **section** — a line of the chart, crossing others, which the class draws on its own arrangement (`CylRecord::Sections`) wherever the plane touches none of the lateral's circles; a cell it bounds on one side only is a face with an elliptical edge | 298 |
//!
//! So the chart's lines are the sections the arrangement traced on this cylinder — every class with
//! a label or a cut rim of it — and the branches of the crossings recorded on it
//! ([`WorkingCyl::crossings`]); its events are the rulings' stations, the rims' cuts, the points two
//! lines cross or touch at and the turns of the crossings. Not a grid, though: a ruling exists
//! between two lines and a cut circle is arcs, so the cells are what those leave between the
//! lines — a slab crossed with a gap.
//!
//! The gate is the reason, so when the gate changes this does too. The counts above are the gate's
//! verdicts over the nacre-ops unit suite, one per (named plane class, cylinder) pair each
//! boolean's gate sorts — the oblique row's are sections, beside 115 oblique classes with no face
//! reaching the lateral and 16 the gate refuses as sections no road draws. The **offset** wall (`0
//! < d < r`) adds vertical lines at *irrational* θ; the chart never reads a θ **value**, only an
//! order, so nothing breaks. The **tangent** wall (`d = r`) adds no line of its own: a grazing
//! line stands at no event, so the gate records no crossing and this table's third row is «no
//! line», not «one vertical» — unless `keep` leaves only the two wedges beside it
//! (`WorkingCyl::parting`), where the wall's class draws it as a knife and the chart reads it as a
//! station of `side = 0`, like the face's own tangent wall below — or, where a secant wall's
//! ruling holds the line, as that ruling's station's two tangent halves. Where another solid's tangent face ends on the line a secant wall draws, it is an
//! edge there, not a contact: the station of that ruling reads it as one of the half-faces round
//! the line ([`Station::tangent`], off the gate's record of the pair). The row's other half: a fillet's or a slot's wall is tangent to its **own**
//! cylinder, and that ruling is not a crossing but the face's edge — a station of `side = 0`
//! carrying no label (the seated face states the piece itself, `SegKind::Tangent`), which the cell
//! reader takes as «the face ends here» and the vertical-answer assertion exempts. It has no
//! chord: the wall's halves along `±τ` are the spokes of its star, and beyond each half the cell
//! beside the line on that side (`WallRuling::beside`) says what the sector there holds — so two
//! laterals each ending on their own tangent wall from either side of one ruling are cut there
//! when the material meets on the line alone ([`Chart::slit_at`]). And a third
//! reading: when the *other* solid's plane runs through the axis, one of its two verticals **is**
//! that tangent ruling — a line two planes and the cylinder share. Its ends have one name (the
//! alias table's, seeded from the operands, which every name the chart reads already wears), and
//! the line is stated in the plane vocabulary by both faces that touch it — the tangent wall's run
//! and the lateral's own graze — so the ruling vocabulary states nothing there. Where a tangent
//! ruling piece and that vertical both stand over one stretch, they are one line under two names:
//! the tangent piece folds into the vertical's station ([`Station::tangent_rulings`]), its wall's
//! two halves spokes of the station's star. The same holds on
//! the *other* solid's tangent wall where the face's own edge lies on its tangent ruling (a half
//! cylinder's flat edge): the flat and the lateral each state their side of the plane-pair line on
//! that wall's class (`rulings::lateral_half_of_plane_pair_lines`), and the chart takes nothing
//! from it.
//!
//! ## What is here, and what is not
//!
//! The two axes, the **cells** they cut, the vertical lines' answers, the
//! **cell reader** ([`Chart::read_cell`]), which reads a cell's chamber off the lines at
//! its ends and walls (`DiskLabels`/`ArcLabels` and the rulings' labels, all through
//! `read_cell::read_bits`, which must agree) and its existence off the trace (`face_spans`), and
//! the **emitter**
//! ([`emit_lateral`]) — the **region walk** ([`regions`]): emitted cells → connected
//! components → each component's boundary on the chart's grid → runs cut into the neighbouring
//! class's own pieces → cycles → a `Bound`. The census holds the chart against its own rules
//! and the emitter's faces against the reads they came from (`census`).

use crate::arrangement::{ArcLabel, Curved, DiskLabel, Label, SegKind};
use crate::assembly::Pinch;
use crate::draft::LocalFace;
use crate::planes::{LateralCrossing, PieceName, SolidSide, WorkingCyl, WorkingPlane, WorldNum};
use crate::tolerant::Judge;
use crate::{BoolError, BoolKind, OrReject, RejectReason, combinatorics, reject};
use core::cmp::Ordering;
use nacre_exact::quad::Toward;
use nacre_exact::{Num, Orient, cylinder_radial_side_stated, dot_sign};

mod ask_cell;
pub(crate) mod branches;
#[cfg(test)]
#[path = "../../tests/probes/chart_census.rs"]
mod census;
mod emit;
#[cfg(test)]
#[path = "../../tests/probes/chart_probe.rs"]
pub(crate) mod probe;
mod read_cell;
pub(crate) mod regions;

#[cfg(test)]
pub(crate) use census::*;
pub(crate) use emit::*;
pub(crate) use read_cell::*;

/// One **vertical** segment: a ruling, and the axis interval it spans — by `L`, what draws it.
///
/// Decided before the chart, which must not decide it again: a wall's by the plane pass
/// ([`RulingExtent`](crate::arrangement::RulingExtent)), another cylinder's by the pair's record
/// ([`WorkingCyl::crossings`]).
#[derive(Clone, Debug)]
pub(crate) struct ThetaSeg<L = Vertical> {
    /// The piece's own two nodes, the lower first: the θ **order** is asked of these
    /// (`circular_order_about_seam` via `combinatorics::theta_groups`), never of a coordinate.
    pub(crate) end: [combinatorics::NodeId; 2],
    /// The chart lines its two ends lie on — indices into [`Chart::lines`], the lower first. Read
    /// off the ends' names: a ruling ends where a plane of its end's name meets it, and that plane
    /// is a line of the chart.
    pub(crate) on: [usize; 2],
    /// What draws it.
    pub(crate) by: L,
}

/// What draws a vertical segment.
#[derive(Clone, Debug)]
pub(crate) enum Vertical {
    /// A plane along the axis.
    Wall(WallRuling),
    /// Another cylinder, on a parallel axis: the stretch `piece` of the class's `crossing`
    /// ([`WorkingCyl::crossings`]). No plane holds it — a plane that does is refused with the pair —
    /// and which side faces are there the stretch says ([`crate::planes::Sheets`]). It
    /// states no label: what a cell beside it is, the lines at its ends say.
    Stretch { crossing: usize, piece: usize },
}

impl ThetaSeg {
    /// The wall whose ruling this is; `None` for another cylinder's stretch.
    pub(crate) fn wall(&self) -> Option<&WallRuling> {
        match &self.by {
            Vertical::Wall(w) => Some(w),
            Vertical::Stretch { .. } => None,
        }
    }
}

/// The ruling a plane along the axis draws.
#[derive(Clone, Debug)]
pub(crate) struct WallRuling {
    /// The plane's class.
    pub(crate) wall: usize,
    /// The ruling's side on its wall — `0` a **tangent** ruling: a line the wall's faces end on
    /// (its own tangent edge, or its knife where the operation parts the material there), with no
    /// chamber to read behind it, so no `label` (its cells are `beside`). Over a stretch a secant
    /// wall's ruling holds as well it folds into that ruling's station
    /// ([`Station::tangent_rulings`]) and is no segment of its own.
    pub(crate) side: i8,
    /// **The chart's vertical answer** — the label of the cell this ruling borders inside the
    /// cylinder, carried straight from [`RulingExtent::label`](crate::arrangement::RulingExtent::label). The horizontal lines' answers are
    /// `DiskLabels`/`ArcLabels`; this is the half they do not carry, and [`Chart::read_cell`] reads
    /// it beside them — the cell's chamber stands only where the two agree.
    pub(crate) label: Option<Label>,
    /// The label of the cell beside this ruling **outside** the cylinder — [`RulingExtent::outer`](crate::arrangement::RulingExtent::outer).
    /// A cell's chamber never reads it; [`Chart::slit_at`] does, where the lateral keeps the
    /// outside.
    pub(crate) outer: Option<Label>,
    /// A tangent ruling's two cells beside the line —
    /// [`RulingExtent::beside`](crate::arrangement::RulingExtent::beside).
    pub(crate) beside: Option<[Label; 2]>,
    /// Who traced this line — [`RulingExtent::marks`](crate::arrangement::RulingExtent::marks). Membership is `label`'s question; whether
    /// this lateral face is even here is this one's.
    #[cfg(test)]
    pub(crate) marks: Vec<(SolidSide, SegKind)>,
    /// **The half-faces with an edge on this very ruling** — every secant wall through it, in chord
    /// order (the line secant classes share on the cylinder, [`crate::planes::SharedRuling`], is one
    /// station, and the chamber beside the lateral on each side of it is closed by a different one
    /// of their planes — [`Station::chords`]), a tangent wall where it ends on the line
    /// against a lateral face of the other solid ([`Station::tangent`]), and a tangent wall whose
    /// ruling on the line folded in ([`Station::tangent_rulings`]). `None` exactly at a tangent
    /// ruling (`side == 0`): no chord runs through it, and [`Chart::slit_at`] reads its star
    /// (asserted by the chart census).
    pub(crate) station: Option<Station>,
}

/// **The secant walls of one station** — see [`WallRuling::station`].
#[derive(Clone, Debug)]
pub(crate) struct Station {
    /// **The walls in chord order.** Inside the cylinder every secant plane through the line runs
    /// from it as a chord, and all those chords enter the disk: turning from the lateral's `+θ`
    /// tangent `τ = m × r` inward (counter-clockwise about `m`, towards `−r`), they come one after
    /// another within a half turn, so the order is total ([`crate::planes::chord_before`]). The
    /// chord next to the lateral's half on a side round the ruling closes the chamber beside that
    /// half (`chord_beside_lateral`), and each two neighbours the chamber between them — OCCT's `GetFaceOff` picks the next face about an
    /// edge by the same angle, asked here as an exact sign. The station's own wall is one of them.
    ///
    /// Outside, the line cuts the cross-section into as many chambers again: the one between two
    /// neighbouring walls' outer halves is the vertically opposite angle of the one between their
    /// chords. Every chamber between chords `k` and `k + 1` lies on chord `k`'s far side from `τ`
    /// and on chord `k + 1`'s near side; its outer opposite the other way round.
    pub(crate) chords: Vec<Chord>,
    /// **Whether a tangent wall ends on the line on its `+τ` side, and on its `−τ` side** — over
    /// the station's axis interval, one solid's faces of that wall on that side of the line and
    /// none on the other, where a lateral face of a solid other than that wall face's lies on the
    /// line ([`crate::planes::SharedRuling::tangent_halves`], read off the gate's tangency rows per
    /// wall solid — a wall tangent to its own solid's lateral is that solid's smooth edge;
    /// [`spokes`]): the line is the face's edge, and the face a spoke of the line's star. Outside
    /// the cylinder it leaves along `±τ`, past the lateral's half on that side (the lateral bends
    /// to the axis) and before every chord's outer half, so it closes the sector beside the lateral
    /// there. One solid's wall on both sides runs through the line, with no edge there unless its
    /// class draws the line as a knife — where the lateral runs through the line, a folded tangent
    /// ruling ([`Station::tangent_rulings`]), and where it ends on the line, a plane segment beside
    /// the lateral's own edge, which the fold leaves a segment (`crossings::fold_onto_rulings`);
    /// without one the gate states the contact and the operation judges it
    /// (`assembly::TangentStretch`). Both entries are set where each of the two solids'
    /// walls ends on one side.
    pub(crate) tangent: [bool; 2],
    /// **The tangent rulings on the line over the station's stretch** — a tangent class's ruling
    /// piece (`side == 0`) of the same two ends, folded in rather than left as a second name for
    /// the stretch (`events_of` refuses that): the wall class's knife where the operation parts the
    /// material along the line, or its faces' own edge there. Either way the wall's faces have an
    /// edge on the line, so its two halves are spokes of the star ([`Chart::slit_at`]).
    pub(crate) tangent_rulings: Vec<TangentRuling>,
}

/// One tangent ruling folded into a [`Station`].
#[derive(Clone, Copy, Debug)]
pub(crate) struct TangentRuling {
    pub(crate) wall: usize,
    /// The wall's two cells beside the line ([`WallRuling::beside`]).
    pub(crate) beside: Option<[Label; 2]>,
}

/// One secant wall of a [`Station`].
#[derive(Clone, Copy, Debug)]
pub(crate) struct Chord {
    pub(crate) wall: usize,
    /// Which of the wall's two rulings the line is.
    pub(crate) side: i8,
    pub(crate) says: ChordSays,
}

/// **What a secant wall states on the station's line over the station's axis interval.**
#[derive(Clone, Copy, Debug)]
pub(crate) enum ChordSays {
    /// A ruling piece over the same interval, end for end: its labels inside and outside the
    /// cylinder — [`WallRuling::label`] and [`WallRuling::outer`] of that piece.
    Piece {
        label: Option<Label>,
        outer: Option<Label>,
    },
    /// **No piece over this interval.** The wall's class traces a lateral's ruling only where the
    /// lateral's boundary does not run along a plane pair it holds with another class; where it
    /// does, the line is the lateral's own edge at that height and the class states it in the
    /// plane vocabulary alone (`rulings::cycle_on_wall`'s `quiet` runs). A record is written only for a line
    /// on a lateral *face* (`ruling_on_a_face`), and a tangent class is no secant chord, so this is
    /// the one way a secant wall of a recorded line draws nothing there (measured: every one in the
    /// suite, the census and the ignored sweep). The chord still closes its chamber — the two
    /// planes and the axis say so — but no label of it can be read: the side it bounds is silent,
    /// and the lateral ends at the line there.
    NoPiece,
}

/// A line of a chart: a graph over θ.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Line {
    /// The section of a plane class, over every ruling.
    Section(usize),
    /// One leg of a stretch of the curve this cylinder shares with another
    /// ([`crate::planes::Run::Legs`]) — by the class's crossing ([`WorkingCyl::crossings`])
    /// and the stretch's place in it.
    Branch {
        crossing: usize,
        piece: usize,
        leg: usize,
    },
}

/// One cylinder class's chart: its lines, its rulings and events, and the slabs' orders.
#[derive(Clone, Debug, Default)]
pub(crate) struct Chart {
    /// **The lines**, the sections first. Ordered nowhere: their order is a slab's
    /// ([`Chart::slabs`]).
    pub(crate) lines: Vec<Line>,
    pub(crate) theta: Vec<ThetaSeg>,
    /// **Every θ something happens at, in θ order** ([`combinatorics::theta_groups`], the seam
    /// first): a ruling's station, a node a rim is cut at, a point two lines cross or touch at, a
    /// turn of a crossing. Between two consecutive events (a *slab*) no line is cut, starts or stops,
    /// no two lines meet and no ruling stands, so a slab of a gap is one cell, and a rim's arc covering it is one arc.
    pub(crate) events: Vec<Event>,
    /// Where each event stands: its ruling of the cylinder.
    pub(crate) at: Vec<nacre_exact::cylinder_pair::Ruling>,
    /// For each class whose rim the split cut on this cylinder, the event of each of its
    /// [`crate::draft::CutRim`] nodes, in the rim's own order.
    pub(crate) rim_events: std::collections::HashMap<usize, Vec<usize>>,
    /// **The lines over each slab, lowest first** — `slabs[u]` the order just after event `u`, which
    /// holds until the next event; one slab, asked at no generator, when there is no event. A
    /// section is over every slab, a branch over those of its arc.
    pub(crate) slabs: Vec<Vec<usize>>,
}

/// Where an event is.
#[derive(Clone, Debug)]
pub(crate) enum EventAt<N: Num = nacre_exact::Rat> {
    /// Through a node of a section or a ruling.
    Node(Box<combinatorics::ExactPoint<N>>),
    /// A turn of a crossing, on no section and no ruling. An event and never a vertex: the curve is
    /// smooth there, and only this cylinder's θ turns back.
    Turn(nacre_exact::cylinder_pair::Ruling),
}

/// **One event of the chart** — a generator of the cylinder where something happens
/// ([`Chart::events`]).
#[derive(Clone, Debug)]
pub(crate) struct Event {
    /// A node on the generator, `None` at a turn, and which generator — what the tests re-ask a
    /// slab's order between.
    #[cfg(test)]
    pub(crate) at: (
        Option<combinatorics::NodeId>,
        nacre_exact::cylinder_pair::Ruling,
    ),
    /// The rulings standing on it — indices into [`Chart::theta`], one name among them
    /// ([`Chart::ruling_name`]), between several pairs of lines.
    pub(crate) rulings: Vec<usize>,
    /// Each line's height on this generator, as a rank: lines that meet here share one. `None` for a
    /// branch whose arc does not reach it.
    pub(crate) height: Vec<Option<usize>>,
}

/// A ruling's **name**: the wall class that cut it, and which of the two roots it is.
///
/// One name, not two. `RulingExtent` also carries a `side`, but that is *derived* from the same
/// pair (`combinatorics::ruling_side_signed`); a second spelling of one identity is where two copies
/// drift apart.
type RulingName = (usize, i8);

/// **Which of a wall's two rulings a pierce node lies on** — [`combinatorics::node_ruling_side`], the
/// one spelling (`ruling_side` asked of a name) the chart's `Wall::Ruling { side, plane }` states,
/// `plane` the wall it was asked against. A copy of that function's body here (the same
/// `pierce_meet` + `ruling_side`) would be a second spelling one module apart.
///
/// **Not the node's `QuadRoot`.** A `Pierce` name's root is `Lo`/`Hi` along
/// `ℓ = n₁ × n₂` of *its own* plane pair, so the same physical ruling reads `Hi` where its node
/// pairs the wall with the plate's top and `Lo` where it pairs it with the boss's cap (the pair
/// order and the ⊥ normal's sense both reverse `ℓ` — `QuadRoot::canonical`'s doc). Measured on
/// the corner boss: two different rulings of one wall carried one name and
/// the panel join claimed the wrong sectors. The side is a fact about the *point*, so every piece
/// of one ruling answers alike, whatever its end nodes pair it with.
fn ruling_side_of<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    k: usize,
    def: &nacre_exact::Cylinder<N>,
    wall: usize,
    n: combinatorics::NodeId,
) -> Result<i8, RejectReason> {
    // A ruling piece's node is a pierce name of this chart's own cylinder, and every class has a
    // narrow world statement past the cylinder gate — so a node of another kind or another
    // cylinder (a cylinder pair, which no piece carries), or a class with none, is the split and
    // the chart disagreeing. What is left is `pierce_meet`'s and the side's `None`: an overflow.
    let stages = RejectReason::CylinderStagesDisagree;
    let on = match n.kind() {
        combinatorics::NodeKind::PairPoint(p) => jd.point_on(p, k),
        _ => combinatorics::pierce_name(n).ok_or(stages)?.1 == k,
    };
    if !on {
        return Err(stages);
    }
    jd.world_rat(wall).ok_or(stages)?;
    combinatorics::node_ruling_side(jd, def, wall, n).ok_or(RejectReason::WitnessNotRational)
}

/// **One cell of the chart** — an axis interval crossed with a slab, the θ between two
/// consecutive [`Chart::events`].
///
/// Addressed by `(slab, gap)` rather than kept as a flat list, because the region walk
/// ([`regions`]) asks for **neighbours**: crossing a line moves to the gap above or below,
/// crossing an event to the cells of the slab beside that share height with it. That adjacency is *derivable* from this address,
/// and deriving it is the reader's job — building it here would be a field with no consumer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Cell {
    /// The slab from event `slab` to the next one counter-clockwise; with no event at all, `0`
    /// and the whole circle. With one event the slab runs from it round to it again.
    pub(crate) slab: usize,
    /// The gap between the slab's lines `gap` and `gap + 1`, lowest first.
    pub(crate) gap: usize,
    /// The two lines bounding it, below and above — indices into [`Chart::lines`].
    pub(crate) lines: [usize; 2],
    /// The rulings standing at the slab's two events across this gap **as indices into
    /// [`Chart::theta`]** — `None` at an event where no ruling spans it (a rim cut there, or a
    /// ruling between other lines). With one event both sides are the same ruling.
    ///
    /// **Indices, not names.** Kept as `(wall, side)` names, the ruling's *label* could not be
    /// reached from a cell without searching for it. The name is one call away
    /// ([`Chart::ruling_name`]).
    pub(crate) walls: [Option<usize>; 2],
}

/// One way out of a cell along a ruling: the first section on it, and the branches before that one, each
/// as its crossing and the piece of it.
type Beyond = (Option<usize>, Vec<(usize, usize)>);

impl Chart {
    /// **The cells**: every slab crossed with every gap between its lines, gap by gap (lowest
    /// first), slab by slab within a gap.
    ///
    /// **Every ruling ends on a line** — a wall's ruling ends at a node named `[wall, other plane]`,
    /// another cylinder's at a point a plane holds, and that plane meets the lateral there, so it is a
    /// line ([`line_at`] reads which). So a ruling standing at an event spans a gap whole or not at
    /// all.
    pub(crate) fn cells(&self) -> Vec<Cell> {
        let n = self.events.len();
        let mut out = Vec::new();
        let gaps = self.slabs.iter().map(|s| s.len().saturating_sub(1));
        for g in 0..gaps.max().unwrap_or(0) {
            for u in (0..n.max(1)).filter(|&u| g + 1 < self.slabs[u].len()) {
                let lines = [self.slabs[u][g], self.slabs[u][g + 1]];
                let walls = if n == 0 {
                    [None, None]
                } else {
                    [self.wall_at(u, lines), self.wall_at((u + 1) % n, lines)]
                };
                out.push(Cell {
                    slab: u,
                    gap: g,
                    lines,
                    walls,
                });
            }
        }
        out
    }

    /// The ruling standing at event `e` across the gap between `lines` — one whose ends lie at or
    /// beyond both, on that generator; `None` where the two lines meet there (the gap pinches to
    /// a point) or no ruling spans them.
    pub(crate) fn wall_at(&self, e: usize, [lo, hi]: [usize; 2]) -> Option<usize> {
        self.wall_over(e, self.height(e, lo), self.height(e, hi))
    }

    /// The ruling standing at event `e` over the heights `lo` to `hi`, whole; `None` where the two
    /// are one height or no ruling spans them.
    pub(crate) fn wall_over(&self, e: usize, lo: usize, hi: usize) -> Option<usize> {
        if lo >= hi {
            return None;
        }
        self.events[e].rulings.iter().copied().find(|&j| {
            let [a, b] = self.theta[j].on;
            self.height(e, a) <= lo && hi <= self.height(e, b)
        })
    }

    /// The height of line `l` on event `e`'s generator, over which it runs; with no event, its
    /// place in the one slab.
    pub(crate) fn height(&self, e: usize, l: usize) -> usize {
        match self.events.get(e) {
            Some(ev) => ev.height[l].expect("the line runs over this generator"),
            None => self.rank(0, l),
        }
    }

    /// The plane class whose section line `l` is.
    pub(crate) fn section(&self, l: usize) -> Option<usize> {
        match self.lines[l] {
            Line::Section(c) => Some(c),
            Line::Branch { .. } => None,
        }
    }

    /// **The sections a cell lies between, and the branches between it and each** — below, above, a
    /// branch as its crossing and the piece of it. `None` past every section.
    fn bay(&self, cell: &Cell) -> [Beyond; 2] {
        let order = &self.slabs[cell.slab];
        let to = |mut it: Box<dyn Iterator<Item = usize> + '_>| {
            let mut crossed = Vec::new();
            let c = it.find_map(|l| match self.lines[l] {
                Line::Section(c) => Some(c),
                Line::Branch {
                    crossing, piece, ..
                } => {
                    crossed.push((crossing, piece));
                    None
                }
            });
            (c, crossed)
        };
        [
            to(Box::new(order[..=cell.gap].iter().rev().copied())),
            to(Box::new(order[cell.gap + 1..].iter().copied())),
        ]
    }

    /// Where line `l` stands in slab `u`'s order.
    pub(crate) fn rank(&self, u: usize, l: usize) -> usize {
        self.slabs[u]
            .iter()
            .position(|&x| x == l)
            .expect("the line runs over this slab")
    }

    /// A wall's ruling's **name** — `(wall class, side)`, the key the panel join on the other side of
    /// the census builds the same way ([`ruling_side_of`]). Derived from the segment rather than
    /// stored beside it.
    pub(crate) fn ruling_name<N: WorldNum>(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        k: usize,
        def: &nacre_exact::Cylinder<N>,
        i: usize,
    ) -> Result<RulingName, RejectReason> {
        let t = &self.theta[i];
        let wall = t.wall().ok_or(RejectReason::CylinderStagesDisagree)?.wall;
        Ok((wall, ruling_side_of(jd, k, def, wall, t.end[0])?))
    }
}

/// **Every section the arrangement traced on this cylinder, every ruling on it and every crossing
/// recorded on it** ([`WorkingCyl::crossings`]) — per cylinder *class*.
///
/// **No clip to a face.** Clipping the lines to a face's ends would answer about a face; a class
/// has no such ends — one lateral surface can carry several faces with gaps between them, which is
/// why `CylRow` is per-face. So there is no clip: `CylRow`'s own doc warns that merging the spans
/// into one `min..max` would **invent a band where the solid has no face at all**, and on a chart
/// that gap is simply a cell that keeps nothing — the argument the plane side already makes for its
/// unbounded cells.
///
/// A cylinder class is one cylinder surface, under however many handles its faces state it
/// (`planes::plane_classes`), read in its representative's statement; it carries the lateral faces
/// of one operand or of both: the plane classes the chart is made *of* see both operands, and so
/// does every cell's reading ([`Chart::read_cell`] — the chamber in the arrangement's `(A, B)`
/// order, existence per solid).
pub(crate) fn chart_of<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[WorkingCyl<N>],
    k: usize,
    curved: &Curved<N>,
) -> Result<Chart, BoolError> {
    let def = &cyls[k].def;
    // **The sections are the ones the arrangement traced on this cylinder** — every class with a
    // label or a cut rim of it. Not every class not along the axis: the chart reads a cell off the
    // traces at its ends («a face that is here has a circle at both its ends»), and a section no
    // class drew carries none. A class across the axis traces its circle within every face's span
    // (`circle_on_class`), so those are all there, a rim no face lands on included; an oblique class
    // traces its section where the gate recorded it (`CylRecord::Sections`). Measured: taking
    // every oblique class instead, a section the gate passed as clear of the lateral ran through a
    // fillet's span outside its quarter, and a cell between two such lines read present with no
    // side to say what it held.
    let mut lines: Vec<usize> = curved
        .disk_labels
        .keys()
        .chain(curved.arc_labels.keys())
        .chain(curved.split_rims.keys())
        .filter(|&&(kk, _)| kk == k)
        .map(|&(_, c)| c)
        .collect();
    lines.sort_unstable();
    lines.dedup();
    // A traced class with no world statement is width; one along the axis leaves rulings, never a
    // closed trace, so a label filed under it is the stages disagreeing.
    for &c in &lines {
        let Some(w) = jd.world_rat(c) else {
            return Err(reject(RejectReason::WitnessNotRational));
        };
        if nacre_exact::axis_relation(&[w[0].clone(), w[1].clone(), w[2].clone()], &def.dir())
            == nacre_exact::AxisRelation::Along
        {
            debug_assert!(
                false,
                "a label of cylinder {k} filed under class {c}, which runs along its axis"
            );
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
    }
    let sections = lines;
    let mut lines: Vec<Line> = sections.iter().copied().map(Line::Section).collect();
    for (crossing, x) in cyls[k].crossings.iter().enumerate() {
        for (piece, p) in x.pieces.iter().enumerate() {
            lines.extend((0..p.run.legs().len()).map(|leg| Line::Branch {
                crossing,
                piece,
                leg,
            }));
        }
    }
    let heights = branches::Heights {
        jd,
        cyl: &cyls[k],
        lines: &lines,
        frame: nacre_exact::cylinder_pair::Frame::new(def),
    };
    let height = |a: usize, b: usize, at: &branches::Generator<N>| {
        heights.order(a, b, at, Toward::At).or_reject()
    };
    let line_of = |n: combinatorics::NodeId| line_at(jd, (cyls, k), &lines, n);

    // **A ruling's ends are on lines, read off their names**: the plane of an end's name that is a
    // line is where the ruling stops. A ruling piece states its ends in ascending axis order, so
    // ends that are not — or are level — are the stages disagreeing.
    let mut walls: Vec<ThetaSeg<WallRuling>> = Vec::new();
    for r in curved.rulings.get(&k).map_or(&[][..], Vec::as_slice) {
        let on = [line_of(r.end[0])?, line_of(r.end[1])?];
        let at = generator(jd, &cyls[k], k, r.end)?;
        if height(on[0], on[1], &at)? != Ordering::Less {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
        walls.push(ThetaSeg {
            end: r.end,
            on,
            by: WallRuling {
                wall: r.wall,
                side: r.side,
                label: r.label,
                outer: r.outer,
                beside: r.beside,
                #[cfg(test)]
                marks: r.marks.clone(),
                station: None,
            },
        });
    }
    let mut theta: Vec<ThetaSeg> = stations_of_lines(jd, cyls, k, walls, &height)?
        .into_iter()
        .map(|ThetaSeg { end, on, by }| ThetaSeg {
            end,
            on,
            by: Vertical::Wall(by),
        })
        .collect();
    // The rulings another cylinder draws, each between the two named points the pair's record gives it,
    // the lower on this axis first — held to that as a wall's ends are.
    for (crossing, x) in cyls[k].crossings.iter().enumerate() {
        for (piece, p) in x.pieces.iter().enumerate() {
            let (Some(_), Some(ends)) = (p.run.upright(), p.ends) else {
                continue;
            };
            let [a, b] = ends.map(|r| combinatorics::NodeId::pair_point(x.points[r]));
            let end = if p.same { [a, b] } else { [b, a] };
            let on = [line_of(end[0])?, line_of(end[1])?];
            if height(on[0], on[1], &generator(jd, &cyls[k], k, end)?)? != Ordering::Less {
                return Err(reject(RejectReason::CylinderStagesDisagree));
            }
            theta.push(ThetaSeg {
                end,
                on,
                by: Vertical::Stretch { crossing, piece },
            });
        }
    }
    events_of(jd, k, theta, curved, &sections, &heights)
}

/// The generator a ruling between two nodes stands on.
fn generator<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyl: &WorkingCyl<N>,
    k: usize,
    ends: [combinatorics::NodeId; 2],
) -> Result<branches::Generator<N>, BoolError> {
    let at = match ends
        .iter()
        .find(|&&n| combinatorics::pierce_name(n).is_some())
    {
        Some(&n) => EventAt::Node(Box::new(
            combinatorics::exact_point(jd, k, &cyl.def, n).or_reject()?,
        )),
        None => {
            let at = combinatorics::pair_point_at(jd, ends[0])
                .ok_or_else(|| reject(RejectReason::CylinderStagesDisagree))?;
            let frame = nacre_exact::cylinder_pair::Frame::new(&cyl.def);
            EventAt::Turn(frame.ruling_of(at).0)
        }
    };
    Ok(branches::Generator::new(Some(at)))
}

/// **The line a ruling's end stops on** — the section of a plane through the point. A plane of its
/// name is asked first: that is the answer at the cost of a comparison. But a point has a name per
/// pair of planes through it, and which one a ring carries follows the class order, so where the name
/// has no section the point is asked of every section ([`combinatorics::side_of`]). Where two lines
/// meet at the point either is the place. A point on no line is width where a plane of its name has no
/// world statement and the stages disagreeing otherwise.
///
/// A point of two or more cylinders is on the section of a class with something there, or on the leg
/// of a stretch that ends at it. With neither, two side faces touch in the middle of the ruling, where
/// no line of the chart is: `CylinderPairContact`.
fn line_at<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    (cylinders, k): (&[WorkingCyl<N>], usize),
    lines: &[Line],
    n: combinatorics::NodeId,
) -> Result<usize, BoolError> {
    let cyl = &cylinders[k];
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    if let combinatorics::NodeKind::PairPoint(id) = n.kind() {
        let section = jd.pair_point(id).and_then(|p| {
            let on = |c: &usize| lines.iter().position(|&l| l == Line::Section(*c));
            p.planes.iter().find_map(on)
        });
        if let Some(l) = section {
            return Ok(l);
        }
        // Every leg that ends at the point stands at one height there.
        return lines
            .iter()
            .position(|&l| {
                let Line::Branch {
                    crossing,
                    piece,
                    leg,
                } = l
                else {
                    return false;
                };
                let (x, last) = (
                    &cyl.crossings[crossing],
                    &cyl.crossings[crossing].pieces[piece],
                );
                let Some(mut ends) = last.ends else {
                    return false;
                };
                if !last.same {
                    ends.reverse();
                }
                leg == 0 && x.points[ends[0]] == id
                    || leg + 1 == last.run.legs().len() && x.points[ends[1]] == id
            })
            .ok_or_else(|| reject(RejectReason::CylinderPairContact));
    }
    let (planes, _, _) = combinatorics::pierce_name(n).ok_or_else(stages)?;
    let line_of = |c: usize| lines.iter().position(|&x| x == Line::Section(c));
    #[expect(
        clippy::disallowed_methods,
        reason = "a point question: does a ruling's end lie on a section's class"
    )]
    let on = |c: usize| combinatorics::side_of(jd, cylinders, n, c) == Some(0);
    let holds = |l: &Line| matches!(*l, Line::Section(c) if on(c));
    let named = planes.iter().find_map(|&c| line_of(c));
    if let Some(l) = named.or_else(|| lines.iter().position(holds)) {
        return Ok(l);
    }
    Err(reject(
        if planes.iter().any(|&c| jd.world_rat(c).is_none()) {
            RejectReason::WitnessNotRational
        } else {
            RejectReason::CylinderStagesDisagree
        },
    ))
}

/// **The chart's events** — every ruling's station, every node a rim is cut at and every point two
/// lines cross or touch at, grouped by θ ([`combinatorics::theta_groups`]), each with the lines'
/// heights on it. A generator carries one
/// ruling name at a height: two names over one stretch are refused, as one point under two names
/// (`CoincidentNodes`) where they are not one name twice. A rim's nodes stand at distinct events in the rim's own order — two at
/// one event are that point again.
#[allow(clippy::too_many_lines)]
fn events_of<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    k: usize,
    theta: Vec<ThetaSeg>,
    curved: &Curved<N>,
    sections: &[usize],
    heights: &branches::Heights<'_, '_, N>,
) -> Result<Chart, BoolError> {
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let (cyl, lines, frame) = (heights.cyl, heights.lines, &heights.frame);
    let def = &cyl.def;
    // The points asked, each once: a ruling's end (a ruling is vertical, so one end states its θ),
    // and every cut rim's nodes.
    let mut nodes: Vec<combinatorics::NodeId> = Vec::new();
    let mut index = |n: combinatorics::NodeId| match nodes.iter().position(|&x| x == n) {
        Some(p) => p,
        None => {
            nodes.push(n);
            nodes.len() - 1
        }
    };
    let pierced = |n: &&combinatorics::NodeId| combinatorics::pierce_name(**n).is_some();
    let ruling_at: Vec<usize> = theta
        .iter()
        .map(|t| index(*t.end.iter().find(pierced).unwrap_or(&t.end[0])))
        .collect();
    let mut rims: Vec<(usize, Vec<usize>)> = curved
        .split_rims
        .iter()
        .filter(|((kk, _), _)| *kk == k)
        .map(|(&(_, c), rim)| (c, rim.nodes.iter().map(|&n| index(n)).collect()))
        .collect();
    rims.sort_unstable_by_key(|r| r.0); // a HashMap's order decides nothing; stated once
    // **Where two lines cross or touch** — the line of their two planes pierces the cylinder there,
    // twice or once ([`combinatorics::section_meets`]). Every line has a world statement, two
    // classes are two planes, and a line runs not along the axis, so its `None` is a stage that
    // disagrees.
    for a in 0..sections.len() {
        for b in a + 1..sections.len() {
            let meets = combinatorics::section_meets(jd, def, k, sections[a], sections[b])
                .ok_or_else(stages)?;
            for m in meets {
                index(m);
            }
        }
    }
    let (of_planes, of_pairs): (Vec<usize>, Vec<usize>) =
        (0..nodes.len()).partition(|&i| pierced(&&nodes[i]));
    let named: Vec<combinatorics::NodeId> = of_planes.iter().map(|&i| nodes[i]).collect();
    let groups = combinatorics::theta_groups(jd, k, def, &named).map_err(|e| reject(e.reason()))?;
    let mut at: Vec<(branches::Generator<N>, Vec<usize>)> = groups
        .iter()
        .map(|g| {
            let exact = combinatorics::exact_point(jd, k, def, named[g[0]]).or_reject()?;
            Ok((
                branches::Generator::new(Some(EventAt::Node(Box::new(exact)))),
                g.iter().map(|&i| of_planes[i]).collect(),
            ))
        })
        .collect::<Result<_, BoolError>>()?;
    for r in branches::rulings_of(jd, k, cyl, frame) {
        let place = at.binary_search_by(|(g, _)| g.ruling(frame).about_seam(&r));
        if let Err(p) = place {
            let turn = branches::Generator::new(Some(EventAt::Turn(r)));
            at.insert(p, (turn, Vec::new()));
        }
    }
    // The event of a generator the crossings put there.
    let event_at = |r: &nacre_exact::cylinder_pair::Ruling| {
        at.binary_search_by(|(g, _)| g.ruling(frame).about_seam(r))
            .map_err(|_| stages())
    };
    let mut event_of = vec![0usize; nodes.len()];
    for (e, (_, g)) in at.iter().enumerate() {
        for &i in g {
            event_of[i] = e;
        }
    }
    for i in of_pairs {
        let p = combinatorics::pair_point_at(jd, nodes[i]).ok_or_else(stages)?;
        event_of[i] = event_at(&frame.ruling_of(p).0)?;
    }
    // The first and last events of each leg — `None` over every ruling.
    let n = at.len();
    let mut span: Vec<Option<[usize; 2]>> = vec![None; lines.len()];
    for (l, span) in span.iter_mut().enumerate() {
        if let Some((_, leg)) = heights.leg(l)
            && let Some([from, to]) = &leg.ends
        {
            *span = Some([event_at(from)?, event_at(to)?]);
        }
    }
    let over = |e: usize, slab: bool| -> Vec<usize> {
        (0..lines.len())
            .filter(|&l| span[l].is_none_or(|s| branches::passes(s, e, n, slab)))
            .collect()
    };
    let mut events: Vec<Event> = Vec::with_capacity(n);
    let mut rulings_at = Vec::new();
    let mut slabs = Vec::with_capacity(n.max(1));
    for (e, (g, _)) in at.iter().enumerate() {
        let rulings: Vec<usize> = (0..theta.len())
            .filter(|&j| event_of[ruling_at[j]] == e)
            .collect();
        // The heights on this generator: the lines over it sorted by the comparator asked at it,
        // lines that meet here sharing a rank.
        let mut here = over(e, false);
        combinatorics::try_sort_by(&mut here, |&a, &b| heights.order(a, b, g, Toward::At))
            .or_reject()?;
        let mut h = vec![None; lines.len()];
        let mut rank = 0;
        for (i, &l) in here.iter().enumerate() {
            if i > 0
                && heights
                    .order(here[i - 1], l, g, Toward::At)
                    .or_reject()?
                    .is_ne()
            {
                rank += 1;
            }
            h[l] = Some(rank);
        }
        // **One stretch of a generator, one name.** Rulings of several walls may stand on one
        // generator between different lines; two over one stretch are one line under two names
        // (`CoincidentNodes`) — or, one wall's, a piece the split cut twice. A wall and another
        // cylinder over one stretch are two names too, and the pair rule refuses the plane first
        // ([`Vertical::Stretch`]).
        for (x, &i) in rulings.iter().enumerate() {
            for &j in &rulings[x + 1..] {
                let ([a0, a1], [b0, b1]) = (theta[i].on, theta[j].on);
                if h[a0] < h[b1] && h[b0] < h[a1] {
                    let one_name = match (&theta[i].by, &theta[j].by) {
                        (Vertical::Wall(a), Vertical::Wall(b)) => {
                            let name = |w: &WallRuling, t: &ThetaSeg| -> Result<_, BoolError> {
                                let side = ruling_side_of(jd, k, def, w.wall, t.end[0]);
                                Ok((w.wall, side.or_reject()?))
                            };
                            name(a, &theta[i])? == name(b, &theta[j])?
                        }
                        (
                            Vertical::Stretch { crossing: a, .. },
                            Vertical::Stretch { crossing: b, .. },
                        ) => {
                            // A length of a line three cylinders share: a vertical says one other.
                            if a != b {
                                return Err(reject(RejectReason::CylinderPairEdge));
                            }
                            // Another cylinder's stretch is recorded once, whatever side faces are
                            // about it.
                            true
                        }
                        _ => false,
                    };
                    return Err(reject(if one_name {
                        RejectReason::CylinderStagesDisagree
                    } else {
                        RejectReason::CoincidentNodes
                    }));
                }
            }
        }
        // Each slab's order, asked just after its event.
        let mut after = over(e, true);
        after.sort_by_key(|&l| h[l]);
        combinatorics::try_sort_by(&mut after, |&a, &b| match h[a].cmp(&h[b]) {
            Ordering::Equal if a != b => match heights.order(a, b, g, Toward::After)? {
                // Two lines level all along a slab are one curve.
                Ordering::Equal => Err(RejectReason::CylinderStagesDisagree),
                o => Ok(o),
            },
            o => Ok(o),
        })
        .or_reject()?;
        slabs.push(after);
        rulings_at.push(g.ruling(frame).clone());
        events.push(Event {
            #[cfg(test)]
            at: (
                at[e].1.first().map(|&i| nodes[i]),
                rulings_at[rulings_at.len() - 1].clone(),
            ),
            rulings,
            height: h,
        });
    }
    if events.is_empty() {
        // No event: one order over the whole circle.
        let anywhere = branches::Generator::new(None);
        let mut order: Vec<usize> = (0..lines.len()).collect();
        combinatorics::try_sort_by(&mut order, |&a, &b| {
            match heights.order(a, b, &anywhere, Toward::At)? {
                Ordering::Equal if a != b => Err(RejectReason::CylinderStagesDisagree),
                o => Ok(o),
            }
        })
        .or_reject()?;
        slabs.push(order);
    }
    let mut rim_events = std::collections::HashMap::new();
    for (c, idx) in rims {
        let evs: Vec<usize> = idx.iter().map(|&i| event_of[i]).collect();
        // The split ordered the rim's nodes by the same θ order, the seam first.
        if evs.windows(2).any(|w| w[0] == w[1]) {
            return Err(reject(RejectReason::CoincidentNodes));
        }
        if evs.windows(2).any(|w| w[0] > w[1]) {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
        rim_events.insert(c, evs);
    }
    Ok(Chart {
        lines: lines.to_vec(),
        theta,
        events,
        at: rulings_at,
        rim_events,
        slabs,
    })
}

/// **One line, one station** — read off the gate's records ([`crate::planes::SharedRuling`] with
/// two stating classes, one per pair of secant walls through the line): a piece of the chart's
/// rulings gathers every partner wall on its line, on the same side of its own class
/// ([`combinatorics::shared_line`]). A partner piece over the same axis interval, end for end,
/// folds into it ([`ChordSays::Piece`]) — the alias seed has given those points one name each, so
/// the pair is found by **name**, and left as two, the events would hold one stretch of a generator
/// under two names, which they refuse (`events_of`). A partner with no piece overlapping the interval states the line in
/// the plane vocabulary there ([`ChordSays::NoPiece`]); one overlapping it without matching cuts
/// the line elsewhere than this class does, which is the stages disagreeing. The walls are then put
/// in chord order ([`Station::chords`]). Every secant piece is a station, its own wall its only
/// chord where no partner shares the line; and on every station a tangent wall of a solid other
/// than the lateral face's is read off the gate's record of the line with it ([`tangent_ends`]).
/// That record's tangent class folds its own ruling piece of the same two ends in the same way
/// ([`Station::tangent_rulings`]) — one overlapping without matching is the stages disagreeing —
/// but as no chord and no member: the station stays a secant piece's.
///
/// The piece kept for the station is the one of the **smallest** class among those folded, so the
/// station's name ([`Chart::ruling_name`]) does not depend on the order the pieces arrive in.
fn stations_of_lines<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[WorkingCyl<N>],
    k: usize,
    theta: Vec<ThetaSeg<WallRuling>>,
    height: &impl Fn(usize, usize, &branches::Generator<N>) -> Result<Ordering, BoolError>,
) -> Result<Vec<ThetaSeg<WallRuling>>, BoolError> {
    let undecided = || reject(RejectReason::WitnessNotRational);
    let cyl = &cyls[k];
    let records: Vec<&crate::planes::SharedRuling<N>> = cyl
        .shared
        .iter()
        .filter(|sr| sr.stated_by.len() == 2)
        .collect();
    // Each record's two sides, read the first time a piece asks — only records a piece of the chart
    // reaches are read, as the ruling split reads only its own class's.
    let mut sides: Vec<Option<(i8, i8)>> = vec![None; records.len()];
    let mut side_of = |r: usize, t: usize| -> Result<i8, BoolError> {
        let sr = records[r];
        let (a, b) = match sides[r] {
            Some(s) => s,
            None => {
                let read = |t: usize| {
                    combinatorics::shared_line(jd, cyls, k, sr, t)
                        .map(|l| l.side)
                        .ok_or_else(|| {
                            reject(combinatorics::undecided_reason(
                                cyls,
                                &[sr.line.0, sr.line.1],
                            ))
                        })
                };
                let s = (read(sr.line.0)?, read(sr.line.1)?);
                sides[r] = Some(s);
                s
            }
        };
        Ok(if t == sr.line.0 { a } else { b })
    };
    let mut gone = vec![false; theta.len()];
    let mut stations: Vec<Option<Station>> = vec![None; theta.len()];
    for i in 0..theta.len() {
        if gone[i] || stations[i].is_some() {
            continue;
        }
        let (wall, side) = (theta[i].by.wall, theta[i].by.side);
        // A tangent ruling has no chord: the wall's faces end there, and no secant wall runs
        // through it — over a stretch one does, the secant's station folds it in below. Nor does a
        // two-secant record name its class — a class tangent to the cylinder is no secant of it.
        if side == 0 {
            debug_assert!(
                records
                    .iter()
                    .all(|sr| sr.line.0 != wall && sr.line.1 != wall),
                "a two-secant record names the tangent class {wall}"
            );
            continue;
        }
        // Every partner of this piece's line, with its own side of it and a record to read the
        // line's direction off.
        let mut partners: Vec<(usize, i8, &crate::planes::SharedRuling<N>)> = Vec::new();
        for (r, &sr) in records.iter().enumerate() {
            let other = match sr.line {
                (a, b) if a == wall => b,
                (a, b) if b == wall => a,
                _ => continue,
            };
            if side_of(r, wall)? == side && !partners.iter().any(|p| p.0 == other) {
                partners.push((other, side_of(r, other)?, sr));
            }
        }
        let mut members = vec![i];
        let mut chords = vec![Chord {
            wall,
            side,
            says: ChordSays::Piece {
                label: theta[i].by.label,
                outer: theta[i].by.outer,
            },
        }];
        // Two pieces on one line overlap where each starts below the other's top, on that generator
        // — asked only where no piece matches end for end.
        let overlapping = |on_line: &dyn Fn(usize) -> bool| -> Result<bool, BoolError> {
            let at = generator(jd, cyl, k, theta[i].end)?;
            let below = |a: usize, b: usize| -> Result<bool, BoolError> {
                Ok(height(a, b, &at)? == Ordering::Less)
            };
            for j in (0..theta.len()).filter(|&j| on_line(j)) {
                if below(theta[j].on[0], theta[i].on[1])? && below(theta[i].on[0], theta[j].on[1])?
                {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        for &(q, qs, _) in &partners {
            let on_line =
                |j: usize| !gone[j] && j != i && theta[j].by.wall == q && theta[j].by.side == qs;
            let says = match (0..theta.len()).find(|&j| on_line(j) && theta[j].end == theta[i].end)
            {
                Some(j) => {
                    members.push(j);
                    chords.push(Chord {
                        wall: q,
                        side: qs,
                        says: ChordSays::Piece {
                            label: theta[j].by.label,
                            outer: theta[j].by.outer,
                        },
                    });
                    continue;
                }
                None if overlapping(&on_line)? => {
                    return Err(reject(RejectReason::CylinderStagesDisagree));
                }
                None => ChordSays::NoPiece,
            };
            chords.push(Chord {
                wall: q,
                side: qs,
                says,
            });
        }
        // One chord has no order to take, and no partner's record to read the line's direction off.
        let mut ordered: Vec<(combinatorics::RulingSlot, usize, Chord)> = chords
            .into_iter()
            .map(|c| (combinatorics::RulingSlot::Inward, c.wall, c))
            .collect();
        if let Some(&(_, _, line)) = partners.first() {
            let r = line.radial(&cyl.def).ok_or_else(undecided)?;
            combinatorics::ruling_order(&mut ordered, |a, b| {
                crate::planes::chord_before(jd, &cyl.def, &r, a, b)
            })
            .or_reject()?;
        }
        // The tangent rulings on this line fold in the same way, by name over the same stretch,
        // but they are no chords and no members: a station is a secant piece's.
        let tangents = tangent_records(jd, cyls, k, wall, side)?;
        let mut tangent_rulings = Vec::new();
        for &(sr, _) in &tangents {
            let t = if sr.line.0 == wall {
                sr.line.1
            } else {
                sr.line.0
            };
            let on_line = |j: usize| !gone[j] && theta[j].by.wall == t && theta[j].by.side == 0;
            match (0..theta.len()).find(|&j| on_line(j) && theta[j].end == theta[i].end) {
                Some(j) => {
                    tangent_rulings.push(TangentRuling {
                        wall: t,
                        beside: theta[j].by.beside,
                    });
                    gone[j] = true;
                }
                None if overlapping(&on_line)? => {
                    return Err(reject(RejectReason::CylinderStagesDisagree));
                }
                None => {}
            }
        }
        let tangent = tangent_ends(jd, cyls, k, &tangents, theta[i].end)?;
        let keep = *members
            .iter()
            .min_by_key(|&&j| theta[j].by.wall)
            .expect("the piece itself is a member");
        debug_assert!(theta[keep].by.side != 0, "a station kept a tangent ruling");
        for &j in &members {
            gone[j] = j != keep;
        }
        stations[keep] = Some(Station {
            chords: ordered.into_iter().map(|(_, _, c)| c).collect(),
            tangent,
            tangent_rulings,
        });
    }
    Ok(theta
        .into_iter()
        .zip(stations)
        .zip(gone)
        .filter(|(_, g)| !g)
        .map(|((mut seg, st), _)| {
            seg.by.station = st;
            seg
        })
        .collect())
}

/// A gate's record of a line with a tangent class, and that record's halves ([`tangent_records`]).
type TangentRecord<'c, N = nacre_exact::Rat> = (
    &'c crate::planes::SharedRuling<N>,
    &'c [[Vec<[nacre_exact::QuadVal<N>; 2]>; 2]],
);

/// **[`Station::tangent`] of the piece between the nodes `end`** — read off the gate's records of
/// the line with a tangent wall ([`tangent_records`];
/// [`crate::planes::SharedRuling::tangent_halves`], one entry per solid with wall faces there):
/// on each side of the line, does **some one solid's** wall have a face over the whole piece and
/// none on the other side ([`spokes`]). A face side over part of the piece is the stages
/// disagreeing — the piece ends at every vertex on its line, and a face's end on the line is one.
fn tangent_ends<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[WorkingCyl<N>],
    k: usize,
    records: &[TangentRecord<'_, N>],
    end: [combinatorics::NodeId; 2],
) -> Result<[bool; 2], BoolError> {
    let cyl = &cyls[k];
    let undecided = || reject(RejectReason::WitnessNotRational);
    let mut out = [false; 2];
    for &(_, halves) in records {
        let at =
            |n| combinatorics::axis_param_on_cylinder(jd, cyls, n, &cyl.def).ok_or_else(undecided);
        let (mut lo, mut hi) = (at(end[0])?, at(end[1])?);
        if hi.cmp_value(&lo).ok_or_else(undecided)? == Ordering::Less {
            (lo, hi) = (hi, lo);
        }
        for (o, c) in out.iter_mut().zip(spokes(halves, &lo, &hi)?) {
            *o |= c;
        }
    }
    Ok(out)
}

/// **The gate's records of `wall`'s ruling `side` with a tangent class** — the pairs
/// [`crate::planes::SharedRuling`] writes for a tangent class and each secant class holding the
/// line (`stated_by` the secant alone), on this side of `wall`. Both readers of a station's tangent
/// walls take them from here: the wall faces ending on the line ([`tangent_ends`]) and the tangent
/// rulings folded into the station ([`Station::tangent_rulings`]). Each comes with its
/// [`crate::planes::SharedRuling::tangent_halves`], which a tangent class's record always has.
fn tangent_records<'c, N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &'c [WorkingCyl<N>],
    k: usize,
    wall: usize,
    side: i8,
) -> Result<Vec<TangentRecord<'c, N>>, BoolError> {
    let mut out = Vec::new();
    for sr in &cyls[k].shared {
        let Some(halves) = &sr.tangent_halves else {
            continue;
        };
        if sr.stated_by != [wall] {
            continue;
        }
        let on_line = combinatorics::shared_line(jd, cyls, k, sr, wall)
            .ok_or_else(|| reject(combinatorics::undecided_reason(cyls, &[wall])))?;
        if on_line.side == side {
            out.push((sr, halves.as_slice()));
        }
    }
    Ok(out)
}

/// **Which sides of the line a tangent wall ends on over the piece `[lo, hi]`** — the rule of
/// [`tangent_ends`], over the record's halves (one entry per wall solid). Each solid's faces are
/// read on their own: one solid covering both sides runs through the line, which has no edge there
/// unless its class draws the knife (where the lateral runs through the line,
/// [`Station::tangent_rulings`] says so; where it ends on the line, the knife is a plane segment
/// beside the lateral's own edge, which the fold leaves a segment, `crossings::fold_onto_rulings`),
/// while one solid ending on `+τ` and the other on `−τ` are two spokes — a union of the two would
/// read them as one face running through. A face side over part of the piece is the stages
/// disagreeing (`CylinderStagesDisagree`); `WitnessNotRational` where an end could not be compared.
fn spokes<N: WorldNum>(
    halves: &[[Vec<[nacre_exact::QuadVal<N>; 2]>; 2]],
    lo: &crate::planes::AxisParam<N>,
    hi: &crate::planes::AxisParam<N>,
) -> Result<[bool; 2], BoolError> {
    let undecided = || reject(RejectReason::WitnessNotRational);
    let mut out = [false; 2];
    for solid in halves {
        let mut covered = [false; 2];
        for (on, pieces) in covered.iter_mut().zip(solid) {
            for p in pieces {
                let p = p.clone().map(crate::planes::AxisParam::from);
                let starts_by = p[0].cmp_value(lo).ok_or_else(undecided)? != Ordering::Greater;
                let ends_after = p[1].cmp_value(hi).ok_or_else(undecided)? != Ordering::Less;
                let apart = p[1].cmp_value(lo).ok_or_else(undecided)? != Ordering::Greater
                    || p[0].cmp_value(hi).ok_or_else(undecided)? != Ordering::Less;
                if starts_by && ends_after {
                    *on = true;
                } else if !apart {
                    return Err(reject(RejectReason::CylinderStagesDisagree));
                }
            }
        }
        if covered[0] != covered[1] {
            for (o, c) in out.iter_mut().zip(covered) {
                *o |= c;
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
#[path = "../../tests/cyl_chart.rs"]
mod tests;
