//! The arrangement engine — the sole boolean path ([`boolean`](fn@boolean), which `crate::boolean`
//! delegates to). It has **two arms on one job**: every plane class here, and every cylinder
//! class on its own chart ([`cyl_chart`]). Both end at the same `LocalFace` list.
//!
//! The plane arm traces each face of both solids onto every plane class as **line segments**
//! (not closed loops), splits them at their crossings, extracts the cells, nests holes, labels
//! in/out per operand, and emits the result faces. Geometry lying in a plane is *input*, not a
//! degeneracy.
//!
//! Two face cases feed the trace. **Seated** — a face whose own class is the cut class — lies wholly
//! in the plane, so its whole boundary is trace. **Transversal / mixed** — a face crossing the
//! plane, possibly with an edge lying in it — is 2D polygon-vs-line clipping on `L = W ∩ fp`, with
//! a three-valued (−/0/+) scan that collapses on-line edges instead of rejecting them, and a sweep
//! along the line ([`sweep_line`]) that reads what the face leaves there. Declining is a per-face
//! record, never a whole-solid abort — a non-empty `declined` means "this trace is incomplete, do not conclude
//! from it".

use super::*;
use crate::assembly::*;
use crate::combinatorics::{Canon3, NodeId, NodeKind, three_plane_name};
use crate::draft::*;
#[cfg(test)]
use crate::phase;
use crate::planes::WorldNum;
use crate::planes::*;
use crate::tolerant::Judge;
#[cfg(test)]
use crate::transform::transform;
use nacre_exact::Num;
use nacre_geom::intersect::three_planes;
use nacre_judge::predicate::Notes;

/// `phase::timed` where the counters exist, and a plain call where they do not.
macro_rules! timed {
    ($c:ident, $e:expr) => {{
        #[cfg(test)]
        {
            crate::phase::timed(&crate::phase::$c, || $e)
        }
        #[cfg(not(test))]
        {
            $e
        }
    }};
}

/// A `phase::Watch` over the rest of the enclosing scope, and nothing at all in a release build.
/// (The module is `cfg(test)`, so there is nothing to link to in a doc build.)
macro_rules! watch {
    ($c:ident) => {
        #[cfg(test)]
        let _w = crate::phase::Watch::new(&crate::phase::$c);
    };
}

mod aliases;
#[cfg(test)]
#[path = "../tests/probes/arc_probe.rs"]
pub(crate) mod arc_probe;
#[cfg(test)]
#[path = "../tests/arrangement/audits.rs"]
mod audits;
mod cells;
#[cfg(test)]
#[path = "../tests/probes/crossing_probe.rs"]
pub(crate) mod crossing_probe;
mod crossings;
pub(crate) mod cyl_chart;
mod cyl_trace;
#[cfg(test)]
#[path = "../tests/probes/disk_side_probe.rs"]
pub(crate) mod disk_side_probe;
mod emit;
mod line_sweep;
mod own_pairs;
mod pair_contact;
mod per_class;
mod result;
#[cfg(test)]
#[path = "../tests/probes/ruling_probe.rs"]
pub(crate) mod ruling_probe;
mod rulings;
mod setup;
mod sides;
mod split;
mod trace_class;
mod trace_plane;
mod traces;

pub(crate) use aliases::*;
#[cfg(test)]
pub(crate) use audits::*;
pub(crate) use cells::*;
pub(crate) use cyl_trace::*;
use emit::*;
use line_sweep::sweep_line;
// Not a glob, because the two names crossing here cross for different reasons. The stage
// entry is this module's own (`pub(super)`), so a plain `use` carries it to the children.
// The mixed-class audit leaves `arrangement` for exactly one reader -- a test, and one that
// only runs where `debug_assert!` does -- so it is re-exported under both conditions. A
// `pub(crate)` glob claimed both at the wider visibility, which made it claim nothing at all
// in a release build and say so.
use crossings::*;
#[cfg(all(test, debug_assertions))]
pub(crate) use per_class::MIXED_CLASS_AUDIT;
use per_class::{arrange_class, split_class_edges};
pub(crate) use result::*;
use rulings::*;
pub(crate) use setup::*;
use sides::*;
pub(crate) use split::*;
pub(crate) use trace_class::*;
use trace_plane::*;
pub(crate) use traces::*;

/// **What happens to a face at one station of a line it is traced onto** — the vocabulary of
/// [`sweep_line`], spoken by both roads that trace a face onto a line: a plane face onto a class
/// line (`trace_plane::trace_transversal_face`) and a lateral face onto one of a wall's rulings
/// ([`rulings_on_class`]).
///
/// The variant order is the order the events apply at one station — a run ends, the face toggles,
/// a run starts — so a run that ends where another starts, a crossing at a run's end, or the two
/// passes of a boundary through one point all read as one station, and the two roads, sorting by
/// `(position, event)`, read the same order from this one `Ord`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum LineEvent {
    /// An on-line run of the boundary ends here. `toggle` when what the face holds past the run's
    /// two ends differs: the face is present on one side of the run and not the other. Over a whole
    /// run that is the boundary going on to the far side of the line (its flanks differ — the plane
    /// road's reading); a stretch of a run on a ruling can end where another plane takes the run
    /// on, past which the face still holds one side (`rulings::cycle_on_wall`).
    GrazeEnd { toggle: bool },
    /// The face starts or stops holding both sides of the line here: the boundary crosses it, or
    /// leaves a run another plane holds to the side the face does not.
    Toggle,
    /// An on-line run starts here; along it the face lies on the `body_above` side of the class.
    GrazeStart { body_above: bool },
}

/// A station on a class line `L = W ∩ fp`: its event, and the point as its own name and what pins
/// it on `L` ([`combinatorics::EndPin`]) — the pair a segment's ends travel as, so a corner a
/// cylinder made can be one.
type ClassLineStation = (LineEvent, (NodeId, combinatorics::EndPin));

/// A lateral face as its cycles state it: its rims — closed, or split into arcs — each by its
/// plane class and whether the face lies above it along the axis (0, 1 or 2 of them), the classes
/// of every boundary section (`sections` — rims' and arcs' planes, each once), and every other
/// boundary cycle with whether it is an inner loop.
struct LateralShape {
    cyl: usize,
    rims: Vec<(usize, bool)>,
    sections: Vec<usize>,
    cycles: Vec<(bool, combinatorics::LoopRing)>,
}

/// One angular extent of a lateral face's mark on a ⊥ plane class — see [`circle_on_class`].
///
/// `arc` is `None` for the whole circle, and `Some([a, b])` runs **counter-clockwise** from `a`
/// to `b` about the cylinder's axis direction — an arc [`Piece`]'s convention, because these are
/// what that becomes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct CircleSpan {
    pub arc: Option<[NodeId; 2]>,
    pub on: CylOnClass,
}

/// What one hole ring takes away from the circle: an extent, and what is left there.
struct Carved {
    /// CCW `[from, to]`.
    arc: [NodeId; 2],
    /// `None` — the face is **absent** over this extent (the class runs through the hole's
    /// interior). `Some(g)` — the extent is one of the hole's own rims, so the face grazes.
    on: Option<CylOnClass>,
}

/// One wall of a class's arrangement: which plane class it is, the **direction family** its line on
/// that class falls in, and the segments riding it.
///
/// Two walls' lines meet in a point iff their families **differ**, which is why the crossing
/// collector compares `dir` instead of asking a predicate per pair (see [`split_at_crossings`]).
///
/// Everything a wall knows travels with it. The alternative — a `Vec<usize>` of classes beside a
/// `HashMap<class, Vec<usize>>` of segments beside a `Vec<usize>` of families indexed by *position* —
/// is two or three index spaces read in one breath, which is the shape this crate has been bitten by
/// four times (`combinatorics`'s "One `usize`, two meanings"). Same rule as `draft::Ring` carrying
/// the wall each edge rides rather than deriving it.
struct Wall {
    class: usize,
    dir: usize,
    segs: Vec<usize>,
}

/// **What one plane class's arrangement produced, before anything refuses it.**
///
/// **Pulling `emit_faces` in makes this *wider*: moving a stage in need not shrink the interface.**
/// Production reads `faces`, `disk_labels`, `arc_labels` and `ruling_extents`, but `frame_audit` is
/// a legitimate *second* consumer of `cells`, `nesting` and `labels` (the counts and the labels it
/// pins), so they stay. The test is not "did it shrink"
/// but **"does each field have a consumer"** — and the `cfg(test)` says which consumer, since that
/// second one is an instrument (`ClassAudit`, `#[cfg(test)]` like everything it touches).
struct Staged {
    #[cfg(test)]
    cells: Vec<Cell>,
    #[cfg(test)]
    nesting: Nesting,
    #[cfg(test)]
    labels: Vec<Label>,
    faces: Vec<LocalFace>,
    disk_labels: Vec<(usize, DiskLabel)>,
    arc_labels: Vec<(usize, ArcLabel)>,
    /// This class's ruling pieces, keyed by cylinder class — see [`RulingExtent`].
    ruling_extents: Vec<(usize, RulingExtent)>,
    /// Per knife the walk carried (`ClassEdges::knives_from` onward), whether it parts the kept
    /// material beside it (`per_class::knife_parts`) — what [`arrange_class`] keeps of them.
    knife_cuts: Vec<bool>,
}

/// **One edge of a plane class's arrangement** — a piece of one curve the class carries, between two
/// named points: a segment of a plane pair's line, an arc of a cylinder's circle (the class ⊥ its
/// axis), or a piece of one of its rulings (the class ∥ its axis). Every edge the walk, the labels
/// and the emitter read is one of these, so a question asked of every edge is asked of this type;
/// what differs by kind is [`OnCurve`].
///
/// `end` is in the piece's **own travel order**, and the half-edge numbering reads it one way
/// ([`ClassEdges`]: the even half-edge travels `end[0] → end[1]`, its twin the other):
/// - a segment travels the way its cutter stated (`OnCurve::Segment::sense`, or unstated);
/// - an arc runs **counter-clockwise** about the cylinder's axis direction. That is not a
///   convention this crate invents: STEP's `EDGE_CURVE` runs from `edge_start` to `edge_end` along
///   increasing parameter, and `nacre-step` already writes a circular edge that way — so the
///   exporter needs nothing, and the STEP round-trip measures it;
/// - a ruling piece ascends `+m`, the cylinder's axis direction — the straight reading of the arc's
///   convention.
///
/// `merged` is every `(solid, kind)` contribution that covers this piece — `edge_mask` reads it
/// unchanged, whatever the kind.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    pub on: OnCurve,
    pub end: [combinatorics::NodeId; 2],
    pub merged: Vec<(SolidSide, SegKind)>,
}

/// **Which curve a [`Piece`] lies on**, and what only that kind of piece carries.
#[derive(Clone, Debug)]
pub(crate) enum OnCurve {
    /// The line `wc ∩ wall`. `end_h` pins each end on that line (see [`Seg::end_h`]); `sense` is
    /// the travel sense from `end[0]` to `end[1]` stated by whoever cut the piece (see
    /// [`combinatorics::Carrier::Plane`]) — `None` everywhere except a sub-segment the arc or ruling
    /// split cut, whose ends it already knows the order of.
    Segment {
        wall: usize,
        end_h: [combinatorics::EndPin; 2],
        sense: Option<i8>,
    },
    /// The class's circle on cylinder class `cyl` (its statement is the class table's,
    /// `cyls[cyl].def` — see [`MergedCircle`]).
    Arc { cyl: usize },
    /// One of the class's two rulings on cylinder class `cyl`: `side` names which
    /// ([`combinatorics::RulingCarrier::side`] — the sign of `(x − o) · (m × n̂)` against the
    /// class's canonical coefficients), `0` the tangent one.
    Ruling {
        cyl: usize,
        side: i8,
        /// The lateral's `orient_sign` (`+1` material inside the cylinder, `−1` outside — a boss or
        /// a bore), for the vertical answer's content check; an instrument's field, like the label.
        #[cfg(test)]
        orient: i8,
    },
}

impl Piece {
    /// The ring-edge carrier of the half-edge that travels `end[0] → end[1]` when `forward`, and
    /// the other way otherwise, on class `wc` — the one place the travel convention above is read.
    pub(super) fn carrier<N: WorldNum>(
        &self,
        cyls: &[crate::planes::WorkingCyl<N>],
        forward: bool,
        wc: usize,
    ) -> combinatorics::Carrier<N> {
        match &self.on {
            OnCurve::Segment { wall, sense, .. } => combinatorics::Carrier::Plane {
                wall: *wall,
                sense: sense.map(|s| if forward { s } else { -s }),
            },
            OnCurve::Arc { cyl } => {
                combinatorics::Carrier::Arc(Box::new(combinatorics::ArcCarrier {
                    cyl: *cyl,
                    def: cyls[*cyl].def.clone(),
                    plane: wc,
                    ccw: forward,
                }))
            }
            OnCurve::Ruling { cyl, side, .. } => {
                combinatorics::Carrier::Ruling(Box::new(combinatorics::RulingCarrier {
                    cyl: *cyl,
                    def: cyls[*cyl].def.clone(),
                    side: *side,
                    up: forward,
                    plane: wc,
                }))
            }
        }
    }

    /// The same half-edge as a ring wall ([`combinatorics::Wall`]) — what the emitted ring carries,
    /// and the assembly mints the edge by.
    pub(super) fn wall(&self, forward: bool, wc: usize) -> combinatorics::Wall {
        match &self.on {
            OnCurve::Segment { wall, .. } => combinatorics::Wall::Plane(*wall),
            OnCurve::Arc { cyl, .. } => combinatorics::Wall::Arc {
                cyl: *cyl,
                ccw: forward,
                plane: wc,
            },
            OnCurve::Ruling { cyl, side, .. } => combinatorics::Wall::Ruling {
                cyl: *cyl,
                side: *side,
                up: forward,
                plane: wc,
            },
        }
    }

    /// What pins each end on the piece's line, in `end` order. An arc's or a ruling's ends are pierce
    /// points by construction, which is what [`combinatorics::EndPin::Cylinder`] says.
    pub(super) fn pins(&self) -> [combinatorics::EndPin; 2] {
        match &self.on {
            OnCurve::Segment { end_h, .. } => *end_h,
            OnCurve::Arc { .. } | OnCurve::Ruling { .. } => [combinatorics::EndPin::Cylinder; 2],
        }
    }
}

impl From<MergedSeg> for Piece {
    fn from(s: MergedSeg) -> Self {
        Piece {
            on: OnCurve::Segment {
                wall: s.wall,
                end_h: s.end_h,
                sense: s.sense,
            },
            end: s.end,
            merged: s.merged,
        }
    }
}

impl From<MergedRuling> for Piece {
    fn from(r: MergedRuling) -> Self {
        Piece {
            on: OnCurve::Ruling {
                cyl: r.cyl,
                side: r.side,
                #[cfg(test)]
                orient: r.orient,
            },
            end: r.end,
            merged: r.merged,
        }
    }
}

/// **One plane class's edges, split** — pass A's product ([`split_class_edges`], the last step of
/// [`class_split`]): every two-ended edge ([`Piece`] — the segments, then the arcs, then the
/// ruling pieces), the circles nothing cut, each cut circle's rim, and the knives. Made inside the
/// alias rounds, so every name in it was born where a round could record its other names; the kept
/// one is the round whose table did not grow.
///
/// **A knife** is a straight piece no label flips across ([`is_knife`]): an edge of one solid
/// lying in the class's plane with both its faces leaving to one side. It cut every curve it meets
/// in the splits, as any segment does — the curves are cut at every vertex on them — and is kept
/// apart because whether it is an edge of the class's faces is not a question of labels:
/// [`arrange_class`] asks it of the material beside it.
struct ClassSplit {
    pieces: Vec<Piece>,
    circles: Vec<MergedCircle>,
    cut_rims: Vec<(usize, CutRim)>,
    knives: Vec<Piece>,
}

/// **One plane class's edges, after the splits — and the only thing that knows the half-edge
/// numbering.**
///
/// Half-edge encoding: piece `i` gives `he = 2i` (forward, `end[0]→end[1]`) and `2i+1` (reverse);
/// `twin(he) = he ^ 1`. The ranges are, in order:
///
/// - **pieces** `[0, 2·np)` — every two-ended edge ([`Piece`]): the segments, then the arcs, then the
///   ruling pieces, each kind in the order its split emitted it (the walk and the emitter visit
///   edges in this order, and the handles the assembly mints follow it);
/// - **uncut circles**, on pseudo-half-edges `2·np + 2i` — a closed curve with no vertex is not an
///   orbit the walk can express, so [`walk_cells`] appends those cells *after* the walk.
///
/// **The kind is a `match`, not an arithmetic comparison each reader restates** — one type owns the
/// numbering ([`ClassEdges::kind`]).
///
/// **It borrows the split** ([`ClassSplit`]) — pass A made it, in the alias rounds, and every
/// reader of the class's edges (the cells, the emitter, `frame_audit`) reads that one product.
struct ClassEdges<'a, N: Num = nacre_exact::Rat> {
    pieces: &'a [Piece],
    /// The cylinder class table the pieces' `cyl` index — where an arc's or a ruling's statement
    /// is read.
    cyls: &'a [crate::planes::WorkingCyl<N>],
    circles: &'a [MergedCircle],
    /// The class arranged — the plane every ruling here lies in, and so the one its side was
    /// measured against.
    wc: usize,
    /// Where the knives the walk carries begin among `pieces` — all of `pieces` past it are knives
    /// ([`ClassSplit::knives`]); `pieces.len()` when it carries none.
    knives_from: usize,
}

/// Which of the two ranges a half-edge is in, and its index within that range.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum HalfEdgeKind {
    Piece(usize),
    Circle(usize),
}

/// The nesting of an arrangement's cells: which winding `-1` contour is the unbounded root, and
/// which are holes of a `+1` cell. A `+1` cell and its holes form one **group** (a face with
/// holes); every other `+1` cell and the root are singleton groups.
///
/// A contour `c` (winding `-1`) is a **hole** of a `+1` cell `r` iff `c` lies inside `r`, tested
/// only against an `r` it shares **no** node with. A shared node means `c` bounds `r` from the
/// other side (they are adjacent, not nested) — this also excludes `c`'s own `+1` partner, which
/// carries the same ring. Two vertex-disjoint simple loops are nested-or-separate (a crossing
/// would be a shared split node), so one representative vertex settles containment via
/// [`combinatorics::point_in_ring`]. A `c` inside no `+1` cell bounds the unbounded region: the root.
///
/// `c` may lie inside **several** `+1` rings at once, and that is not a degeneracy: nesting two
/// levels deep (`A⁺ ⊃ D⁻ ⊃ B⁺ ⊃ c⁻`) puts `c` inside `B`'s ring *and* `A`'s, because
/// [`combinatorics::point_in_ring`] asks about a ring, not about the material it bounds. The owner is the
/// **innermost** candidate (`cells::innermost_host`).
struct Nesting {
    /// `group_of[cell]` = the cell's group representative (the `+1` host for a hole group, else
    /// the cell itself).
    group_of: Vec<usize>,
    /// The groups of the unbounded contours — `label_cells`' seeds. There can be **several**: one
    /// outside region may be bounded by more than one cycle (two boxes side by side on the plane
    /// give `0:A⁺ 1:A⁻ 2:B⁺ 3:B⁻`, and `1` and `3` bound the same outside). Every one of them is
    /// void, so every one seeds.
    root_groups: Vec<usize>,
    /// `holes[host]` = the `-1` cells nested in that `+1` host, emitted as its inner rings.
    holes: HashMap<usize, Vec<usize>>,
}

/// Drive the arrangement pipeline over **every** plane class and assemble the result solid — the
/// engine the public `crate::boolean` delegates to.
///
/// Vertex welding is automatic: every result vertex is a sorted triple of three canon plane
/// classes, so a corner shared by three planes gets one identical [`combinatorics::NodeId`]
/// regardless of which plane was the cut class W — `assemble_fuse_cut` welds them to one vertex.
/// A four-plane concurrency would name it inconsistently, which is what the alias table settles
/// and what `draft::Ring`'s carried walls keep out of the naming in the first place.
///
/// A class that declines (holes, degenerate) aborts the whole boolean: skipping it would drop real
/// faces and silently produce a non-manifold or wrong-volume solid.
///
/// **The answer does not depend on the number it is counted in.** `Rat` is the quick one, and its
/// count is used only where it builds a solid that passes the check: a value past `i128`, or an
/// irrational one where a reader needs the number, is unread, and what was unread leaves under any
/// name — the width's own, another coverage name, or an impossible result, where a reader took «not
/// read» for «no». So nothing but a solid is believed of it, and every refusal of a boolean with a
/// cylinder among its faces is the count in `NumDef`, which reads every value the model states.
pub(crate) fn boolean(
    model: &mut Model,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<(Vec<Handle<Solid>>, Notes), BoolError> {
    if !has_cylinder(model, [a, b]) {
        return counted::<nacre_exact::Rat>(model, kind, a, b);
    }
    if !states_past_rationals(model, [a, b])
        && let Ok(built) = counted::<nacre_exact::Rat>(model, kind, a, b)
    {
        return Ok(built);
    }
    counted::<nacre_exact::NumDef>(model, kind, a, b)
}

/// [`boolean_in`], with what it built checked: **a refusal leaves the live solids as they stood**,
/// wherever it is raised. The engine retires the operands once it has assembled a result, and both
/// the check below and an undecided judgement (`undecided_reject`) refuse after that; the next
/// count, and the caller, need the operands live. The cells it pushed stay in the append-only
/// arena, unreachable, as a superseded solid's do.
fn counted<N: WorldNum>(
    model: &mut Model,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<(Vec<Handle<Solid>>, Notes), BoolError> {
    #[cfg(test)]
    count_probe::COUNTS.push(std::any::type_name::<N>());
    let live = model.live_solids().to_vec();
    // The check is the kernel's last word on a result: never a malformed solid. A valid one passes:
    // the arrangement and the coplanar merge emit a face that passes one vertex twice as one loop,
    // the premise the pinch check reads loops under (`nacre_topo::nonmanifold_vertices`) — a bored
    // plate whose top ring passes a boss's corner on the rim twice is read manifold
    // (`a_crossing_on_a_segments_endpoint_is_inside_it`).
    let out =
        boolean_in::<N>(model, kind, a, b).and_then(|(solids, notes)| match check_result_topology(
            model, &solids,
        ) {
            None => Ok((solids, notes)),
            Some((reason, Some(at))) => Err(crate::reject_at(reason, at)),
            Some((reason, None)) => Err(reject(reason)),
        });
    if out.is_err() {
        model.restore_live(live);
    }
    out
}

/// One row per count of a boolean: the number it was counted in.
#[cfg(test)]
pub(crate) mod count_probe {
    pub(crate) static COUNTS: crate::ledger::Ledger<&'static str> = crate::ledger::Ledger::new();
}

/// [`boolean`](fn@boolean) counted in `N`.
pub(crate) fn boolean_in<N: WorldNum>(
    model: &mut Model,
    kind: BoolKind,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<(Vec<Handle<Solid>>, Notes), BoolError> {
    let PlaneSetup::<N> {
        planes: faces_tab,
        surf_ix,
        inc_a,
        inc_b,
        n_a,
        geom,
        plane_ix,
        class_owner,
        mut cyls,
        tangencies,
        points,
        standard,
        notes,
        ..
    } = timed!(SETUP, plane_index_setup(model, a, b))?;
    // **The tangent lines this operation parts the material at** — the gate states each row's
    // geometry and the operation reads it, once, for this and for the verdict
    // ([`Tangencies::pinches`], [`WorkingCyl::parting`]): on a stretch where the wedges alone are
    // kept.
    let stretches = crate::assembly::tangent_stretches(&tangencies)?;
    let tg = Tangencies {
        kind,
        stretches: &stretches,
        sides: &[],
    };
    for (t, shape) in tg.pinches() {
        if shape == Pinch::Wedges && !cyls[t.cyl].parting.contains(&t.wall) {
            cyls[t.cyl].parting.push(t.wall);
        }
    }
    // The operation's judging, made once: the dense plane table, the standard it is held to, and
    // the collector. Everything below reaches predicates through this, so there is exactly one
    // place where "how this boolean judges" is decided.
    let jd = Judge::new(&geom, standard, &notes).stating(&points);
    // The plane classes are already decided at this point — `plane_index_setup` runs
    // `Judge::planes_coplanar` to build them — so a judgement that could not be made has already
    // shaped everything downstream. Say so before doing the work it would invalidate.
    undecided_reject(&notes)?;
    // **A closure so a `?` inside cannot skip the evidence check below.** Everything from here on
    // may reject, and every one of those rejects has to pass through `undecided_reject` first —
    // otherwise a symptom is reported where a precision failure is the cause. Returning early from
    // the function body would be exactly that bug.
    let run = |model: &mut Model| -> Result<Vec<Handle<Solid>>, BoolError> {
        let trace_in = timed!(
            TRACE_IN,
            combinatorics::trace_input(
                model,
                [(a, &inc_a), (b, &inc_b)],
                &surf_ix,
                faces_tab.len(),
                &jd,
                &plane_ix,
                &cyls,
            )
        );
        // `disk_labels`: per (cylinder class, plane class), the four bits of that circle's disk
        // cell — what the band pass reads instead of casting a witness ray.
        let (faces, curved, _reused) = trace_result_faces(
            model,
            kind,
            a,
            b,
            &jd,
            &faces_tab,
            &plane_ix,
            &cyls,
            n_a,
            &class_owner,
            crate::reuse::ClassReuse::Proved,
            &trace_in,
        )?;
        // **A debug build answers a boolean twice when reuse had a hand in it, and requires the
        // same answer.**
        //
        // Both runs trace and split every class (pass A does not read the plans), so they build
        // the same alias table and the same splits and part only in pass B: under
        // `ClassReuse::Proved` a class `reuse::class_plans` proves the other operand cannot reach
        // is restated by `reuse::pass_through`, or emits nothing (`ClassPlan::Empty`); under
        // `ClassReuse::Off` every class is arranged. That the restatement is the face list the
        // arrangement would emit is an argument, so it is checked rather than believed. Where every
        // class was planned `ClassPlan::Arrange` — always, with a cylinder in the operands — the
        // two runs are one computation and the second says nothing. That one input gives one
        // model is the replay contract's to check (`tests/invariants/replay.rs`). The check runs
        // only when the reused run answers: its reject leaves through the `?` above.
        //
        // The reference gets its own `Notes`: evidence is a side effect `undecided_reject` reads,
        // and a second run must not double it.
        #[cfg(debug_assertions)]
        if _reused {
            #[cfg(test)]
            reference_probe::RAN.push(());
            let plain_notes = Notes::new();
            let plain_jd = Judge::new(&geom, standard, &plain_notes).stating(&points);
            let plain_in = combinatorics::trace_input(
                model,
                [(a, &inc_a), (b, &inc_b)],
                &surf_ix,
                faces_tab.len(),
                &plain_jd,
                &plane_ix,
                &cyls,
            );
            let plain = trace_result_faces(
                model,
                kind,
                a,
                b,
                &plain_jd,
                &faces_tab,
                &plane_ix,
                &cyls,
                n_a,
                &class_owner,
                crate::reuse::ClassReuse::Off,
                &plain_in,
            );
            match &plain {
                // **Faces only.** The disk labels are the same arrangement's product, so
                // comparing them would widen this differential's proposition ("reuse does not
                // change the faces") into one it was not built to make.
                Ok((p, ..)) => assert_eq!(
                    crate::reuse::canonical(&faces),
                    crate::reuse::canonical(p),
                    "reuse changed the faces this boolean emits"
                ),
                // A reject only the reference reaches means reuse skipped the class that could not
                // be judged. Arguably better, definitely a change — so it fails here rather than
                // passing quietly.
                Err(e) => panic!("reuse turned a {e:?} into a result"),
            }
        }
        // One result's carrier planes are realized once for the corners (the seam table) and the
        // edges (`reconstruct`) alike (`realize::PlaneMemo`).
        let mut memo = crate::realize::PlaneMemo::default();
        // **The lateral bands join the face list after the differential above**: reuse can only
        // change what the *plane* arrangement emits, so the two routes are compared on that list;
        // the bands are a separate pass over the same operands and belong to neither route. From
        // here on there is one face list — the grouping, the closed-shell guard and the assembly
        // all read it.
        let (faces, rims, sides) =
            whole_result_faces(kind, &jd, &cyls, faces, &curved, &faces_tab, &plane_ix)?;
        let tg = Tangencies {
            sides: &sides,
            ..tg
        };
        let seam = seam_table(model, &faces, &cyls, &jd, &mut memo)?;

        timed!(
            ASSEMBLE,
            assemble_fuse_cut(model, a, b, &jd, &seam, &faces, &cyls, &rims, tg, &mut memo,)
        )
    };
    let out = run(model);
    // **The cause outranks the symptom, on both paths.** An undecided judgement has already been
    // read as a `0` by everything downstream, so whatever the engine then complains about — a
    // loop that will not orient, a trace that will not close — is a consequence being reported as
    // if it were the problem — a precision shortage hiding behind a ring-orientation symptom — and
    // checking the evidence *before* returning the symptom is what keeps it shut.
    undecided_reject(&notes)?;
    out.map(|solids| (solids, notes))
}

/// **A judgement that could not be made is a reject, not a zero.**
///
/// `Decision::orient` collapses every inconclusive outcome to `Zero`, which the arrangement reads
/// as "these are the same thing" — so an undecided judgement that reaches the geometry has
/// already merged something the kernel never established. Each refuses under its outcome's name
/// ([`crate::abstention_reason`]).
fn undecided_reject(notes: &Notes) -> Result<(), BoolError> {
    for e in notes.sorted() {
        if let Some(reason) = crate::abstention_reason(&e.outcome) {
            return Err(reject(reason));
        }
    }
    Ok(())
}

/// One row per boolean whose reuse-off reference ran.
#[cfg(all(test, debug_assertions))]
pub(crate) mod reference_probe {
    pub(crate) static RAN: crate::ledger::Ledger<()> = crate::ledger::Ledger::new();
}

#[cfg(test)]
#[path = "../tests/arrangement/mod.rs"]
mod tests;
