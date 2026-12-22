//! Feature operations: the public sketch/extrude API and the `apply`/`replay` driver. The top
//! layer — it composes the boolean engine ([`crate::boolean`](fn@crate::boolean)) and rigid
//! transform ([`crate::transform`]) over the plane substrate below.

use crate::BoolError;
use crate::BoolKind;
use crate::boolean::boolean;
use crate::construct::{Seg3, Swept};
use crate::transform::transform;
use nacre_exact::{Axis, Isometry, NumDef, Rat};
use nacre_geom::Plane;
use nacre_geom::intersect::RingSide;
use nacre_geom::mixed::{
    Edge2d, MixedRing, flat_corner_stated, mixed_ring_self_intersection, mixed_rings_cross,
    point_in_mixed_ring, same_point, stated_point,
};
use nacre_math::{Point2, Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::CylinderDef;
use nacre_topo::PointCache;
use nacre_topo::{Edge, Face, HalfEdge, Loop, Model, Orientation, Shell, Solid, Surface, Vertex};
use std::borrow::Cow;

mod apply;
mod datum;
mod fillet;
/// Solids built through the product's own operations — see the module doc.
#[cfg(any(test, feature = "test-util"))]
pub mod fixtures;
mod frame;
#[cfg(any(test, feature = "test-util"))]
mod pair_fixtures;
mod plane;
mod prism;
mod profile;

pub use apply::*;
use datum::*;
pub use fillet::FilletRefusal;
pub use frame::*;
pub use plane::*;
pub(crate) use prism::*;
pub use profile::*;

/// A modelling operation.
// **`DatumPlane` is the large variant and it is not boxed.** It carries a `SketchPlane` in
// its `Stated` arm, which holds a plane's exact rational definition (~400 bytes). An op log is
// tens of entries long and is walked once per replay, so the wasted space is measured in
// kilobytes; boxing would buy that back at the cost of an indirection on the one type a caller
// constructs by hand. (`Extrude` names its plane by handle, inside its `SketchFrame`, which
// keeps it small.)
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum Operation {
    /// **Put a plane in the model because the caller named it** — not because a face lies on it.
    ///
    /// Without it a log could name only two kinds of plane: the three seeded world planes and the
    /// plane of a face it had already built ([`face_sketch_frame`]); every other plane would have
    /// to travel by value. This is the one variant that carries a plane's statement (`Stated`).
    ///
    /// **It is an operation, not a plain function, because `replay` must reproduce the handle.**
    /// A plane minted outside the log leaves a model that is not self-contained, and the
    /// "handles in a log are index vocabulary" contract ([`replay`]) is false for it.
    ///
    /// The plane may already exist, in which case this returns the handle that exists and the
    /// arena does not grow. That is the intended answer, not a special case: *same plane, same
    /// handle*.
    // It can already exist because planes are the one thing interned at construction.
    DatumPlane { def: DatumDef },
    /// Extrude `profile`, drawn in `frame`, by `dist` along that frame's `ŵ` — or against it when
    /// `dist` is negative.
    ///
    /// **The plane is named, not carried.** `frame` holds a `Handle<Surface>`, so the plane it
    /// sketches on is one the model already has — a seeded world plane
    /// ([`SketchFrame::world`]), the plane of a face ([`face_sketch_frame`]), or one a
    /// [`Operation::DatumPlane`] put there. That is what makes the base cap a *shared* handle
    /// rather than a second statement of the same plane, whichever way the prism runs.
    ///
    /// **The frame says where `ŵ` points and where the sketch's `+u` lies; the sign says which
    /// side of the plane the body takes.** `flip` is the frame maker's, decided from the truth, so
    /// a face's frame always faces outward — and turning the frame over would re-derive its axes
    /// and land the same sketch mirrored. Sweeping against `ŵ` keeps the axes and is the only
    /// spelling of «drawn on this face, cut into it». `0` names no body
    /// ([`OpError::ZeroDistance`]).
    Extrude {
        frame: SketchFrame,
        profile: Profile2d,
        dist: f64,
    },
    /// Boolean of two live solids. Inputs it cannot answer are rejected with [`BoolError`].
    Boolean {
        kind: BoolKind,
        a: Handle<Solid>,
        b: Handle<Solid>,
    },
    /// Rigid-body transform: supersede `solid` by its image under `isometry` — a rotation, then
    /// a translation. The `Isometry` is the exact definition (op-log truth); the geometry is a
    /// realized cache.
    Transform {
        solid: Handle<Solid>,
        isometry: Isometry,
    },
    /// Reflect `solid` in the coordinate plane `axis = offset`, superseding it (pair with
    /// [`Operation::Copy`] to keep the original — the usual move, since mirroring exists to build
    /// the other half of a symmetric part). Lengths are preserved and handedness is reversed:
    /// this is a reflection, not a negative scale.
    Mirror {
        solid: Handle<Solid>,
        axis: Axis,
        offset: Rat,
    },
    /// Duplicate `solid` in place, keeping the original live — **the only operation that adds to
    /// `live_solids` without removing anything**. Every other edit supersedes its
    /// input, so this is what makes "cut with the same tool twice", "keep the original and a moved
    /// copy", and patterns and mirrored halves expressible at all.
    Copy { solid: Handle<Solid> },
    /// **Round `edges` of `solid` to `radius`**, superseding it: a convex edge loses the material
    /// between its two faces and a quarter cylinder tangent to both, a concave edge gains it.
    ///
    /// The edges this builds are straight, between two plane faces meeting at a right angle, each
    /// end bounded by faces square to the edge; each face's band of width `radius` beside the edge
    /// lies on that face; what the rounding removes is all material (convex) or what it fills all
    /// void (concave) — walls at the corner thinner than `radius·(1 − 1/√2)` are not rounded
    /// through; and the edges' radius neighbourhoods do not meet. What it cannot build it refuses
    /// by name, never building it some other way (a radius wider than its face is refused): a
    /// reason particular to the fillet as a [`FilletRefusal`] under [`OpError::Fillet`], a refusal
    /// of the boolean engine as [`OpError::Boolean`], and the refusals other operations give too —
    /// [`OpError::SolidNotLive`], or [`OpError::PlaneWithoutExactForm`] when an exact step of the
    /// construction overflows.
    ///
    /// `radius` is the written decimal, lifted once (`Rat::from_decimal`), as
    /// [`Operation::Extrude`]'s `dist` is.
    ///
    /// A refusal can come after cells were pushed, as a boolean's late reject does ([`replay`]'s
    /// note on self-containment); the live set is put back either way.
    Fillet {
        solid: Handle<Solid>,
        edges: Vec<Handle<Edge>>,
        radius: f64,
    },
}

/// A failure while applying an operation.
#[derive(Debug, PartialEq)]
pub enum OpError {
    /// A profile ring that encloses no area: an empty ring, a straight polygon of fewer than three
    /// points, or a ring whose exact winding is zero.
    DegenerateProfile,
    /// A profile coordinate outside the decimal window (`Rat::from_decimal` — `~1e38` above,
    /// `~1e-22` below for a full-width value), so it has no rational truth for the kernel to keep.
    /// Named **at construction** of the profile. CAD dimensions live nowhere near the window's
    /// edges; reaching this is an input mistake.
    // The alternative to naming it at construction would be a silent fall to an f64 prism, which
    // would record no exact points and whose surfaces could not survive a motion undemoted.
    ProfileOutsideDecimalWindow {
        /// Which ring of the profile.
        ring: ProfileRing,
        /// The offending point's index within that ring, as given.
        point: usize,
    },
    /// A profile ring meets itself — it crosses, touches, or doubles back over one of its own
    /// edges. Such a ring has no unambiguous inside, so the region it is supposed to bound is
    /// undefined. `edges` are the two offending edge indices within that ring. The input is wrong;
    /// this is not a missing capability.
    SelfIntersectingProfile {
        /// Which ring of the profile.
        ring: ProfileRing,
        /// The offending pair of edge indices within that ring.
        edges: (usize, usize),
    },
    /// A profile ring repeats a point, so one of its edges has zero length. It would leave a
    /// degenerate edge in the topology. (Reported apart from
    /// [`OpError::SelfIntersectingProfile`] because "you typed the same point twice" and "your
    /// outline crosses itself" are different mistakes to the author.)
    // The same predicate finds both.
    ZeroLengthProfileEdge {
        /// Which ring of the profile.
        ring: ProfileRing,
        /// The zero-length edge's index within that ring.
        edge: usize,
    },
    /// Two rings of a profile touch or cross. A hole must lie strictly inside the outer ring and
    /// strictly outside its siblings; anything else has no unambiguous inside.
    ProfileRingsMeet {
        /// The first ring.
        a: ProfileRing,
        /// The second ring.
        b: ProfileRing,
    },
    /// A hole ring lies outside the outer ring, so it cuts nothing.
    // Left unchecked this would be a *silent* wrong: the prism would build, `validate` would be
    // clean, and the volume would come out reduced by a hole that is not there.
    HoleNotInsideOuter {
        /// The index in [`Profile2d::holes`].
        hole: usize,
    },
    /// A hole ring lies inside another hole. That region is material again — an island — and
    /// belongs to a profile of its own; [`from_rings`](crate::from_rings) splits those out by
    /// nesting depth.
    NestedHole {
        /// The containing hole's index.
        outer: usize,
        /// The contained hole's index.
        inner: usize,
    },
    /// A step of a ring with corners ends at a point an extrude cannot place: a coordinate of it
    /// is written with a radical, or is a rational too wide. The sketch reads such a ring exactly
    /// ([`Profile2d::check`] passes it); it is the solid's straight walls and the corners on its
    /// arc walls that are stated through rational points. A whole circle has no corner and
    /// extrudes as stated.
    ProfileStepNotRational {
        /// The ring the step belongs to.
        ring: ProfileRing,
        /// The step's index in that ring — the vertex it leaves.
        step: usize,
    },
    /// An arc in the profile that is not a whole number of quarter turns. Such an arc is stated
    /// exactly (a `3-4-5` lens is a valid region), but an extrude builds only arcs whose angle is a
    /// multiple of `π/2`, as [`arc_turns`](crate::arc_turns) and [`Ring2d::circle`] make them.
    // The builder's exact winding reads a ring's area as `a + b·π`, which needs every arc's angle
    // to be a multiple of `π/2`; the builder does not stand other arcs, and that family needs
    // named points.
    ArcSweepNotQuarterTurn,
    /// An extrusion distance of zero: a prism of no thickness. Either sign is a side
    /// ([`Operation::Extrude`]); zero is neither.
    ZeroDistance,
    /// An extrusion distance outside the decimal window (`Rat::from_decimal` — `~1e38` above,
    /// `~1e-22` below for a full-width value): it has no rational truth for the sweep to be
    /// computed in. The sibling of [`OpError::ProfileOutsideDecimalWindow`], refused when the
    /// operation runs.
    // Named at the operation's door rather than falling silently to a point-less f64 prism.
    DistOutsideDecimalWindow,
    /// A plane the operation builds on or through has no exact form to build in: the sketch plane
    /// or the frame chain carrying it (its axes fell outside the decimal window or were
    /// degenerate, or the placement arithmetic overflowed `i128`), a datum's plane or a vertex it
    /// is built through, or a corner a prism names on an arc wall; for
    /// [`Operation::Fillet`], a step of its exact arithmetic (the radius squared among them) that
    /// has no `Rat` value.
    // A prism built silently in f64 instead would record no exact points and could not survive a
    // motion — a named reject is the honest answer.
    PlaneWithoutExactForm,
    /// A corner a prism names on an arc wall — where the arc meets a straight wall or another
    /// arc — stands on a cylinder whose statement is not in rationals: its centre or its squared
    /// radius is written with a radical, or its centre is wider than `Rat`. Such a cylinder is a
    /// cylinder like any other (a whole circle of it extrudes); the corner's place about its axis
    /// is ranked on rationals.
    CylinderWithoutRationalForm,
    /// A [`SketchFrame::named`] coordinate (origin or `ref_dir`) outside the decimal window
    /// (`Rat::from_decimal`), so the frame claim has no exact statement to check. The frame
    /// sibling of [`OpError::ProfileOutsideDecimalWindow`] and [`OpError::DistOutsideDecimalWindow`].
    FrameOutsideDecimalWindow,
    /// A [`SketchFrame::named`] origin whose exact residual against the plane's name is nonzero —
    /// the stated sketch origin does not lie on the stated plane. Rejected at construction:
    /// silently projecting it (or falling back to `Canonical`) would move the caller's sketch.
    OriginNotOnPlane,
    /// A [`SketchFrame::named`] `ref_dir` whose projection into the plane vanishes (parallel to
    /// the normal, or zero), so it names no `+u` direction.
    RefDirParallelToNormal,
    /// A curve/surface construction collapsed (collinear/coincident points, a
    /// zero-length profile edge).
    DegenerateGeometry,
    /// A sketch asked to stand on a face or surface that is not planar (only planar faces carry a
    /// sketch frame).
    NonPlanarFace,
    /// A face asked for its sketch frame belongs to no live solid's outer shell (a stale or
    /// non-live handle).
    FaceNotInLiveSolid,
    /// A boolean operation failed.
    Boolean(BoolError),
    /// A fillet was refused, for one of its own reasons.
    Fillet(FilletRefusal),
    /// The solid an [`Operation::Transform`], [`Operation::Mirror`], [`Operation::Copy`] or
    /// [`Operation::Fillet`] acts on is not live (a stale or non-live handle).
    SolidNotLive,
    /// A vertex of an [`Operation::Transform`], [`Operation::Copy`] or [`Operation::Mirror`] input
    /// whose definition names a surface that is not the surface of any of that solid's faces, so
    /// the definition cannot be carried onto the result. The solid's provenance is inconsistent —
    /// declined rather than aborting the kernel.
    // Expected never to fire: why, and the positive control, at `transform::defs_are_remappable`.
    OriginNotOnSolid,
    /// A `Mirror` input carries curved geometry (a cylindrical face, a circular edge). Mirroring
    /// curved geometry is not supported.
    // A reflection reverses a circle's parametrisation, and which convention a mirrored curved
    // surface should take is not decided, so it is declined rather than guessed.
    MirrorNotPlanar,
    /// A datum offset of zero. **It is a reject, not a no-op**: the plane it names is one the
    /// model already holds, but stated in a different coordinate system, and accepting it would
    /// hand that plane a *second* handle.
    // It would mint a second handle because a plane is interned on `(name, motion)`. Planes are the
    // one thing interned at construction precisely so that cannot happen, and flush contact is
    // decided by comparing handles. Every nonzero offset of a tilted plane is irrational in the
    // world and therefore has no rival statement; zero is the only case that collides.
    ZeroOffset,
    /// A datum named the same vertex twice — two points do not fix a plane. Distinct from
    /// [`OpError::CollinearVertices`]: three different points on a line is a different mistake from
    /// two points and a typo.
    // Sorting the three reveals it.
    DuplicateVertex,
    /// A datum named three vertices that lie on one line — no unique plane through them.
    CollinearVertices,
    /// A datum named a vertex that is not a three-plane point — a cylinder's seam vertex, a point
    /// where a straight wall meets an arc wall, or a corner where two arcs meet. A datum through
    /// vertices is built from the planes that meet at each one, and these have none to give.
    VertexNotThreePlane,
    /// A datum named a vertex that lies on a **nameless datum**: one of the vertex's three planes
    /// has no exact name, so the datum asked for would be judged on a plane that is itself judged.
    ///
    /// Frames alone do not refuse. Three vertices exact in different frames, or a vertex whose own
    /// planes lie in two frames (a cut between a turned operand and a still one leaves such
    /// corners), give a datum with no name whose frame is judged from the vertices' planes. A
    /// vertex on such a datum is one judged level deeper, and that depth is refused here.
    // It is named separately so that "how much does this cost us today" stays countable.
    VerticesInMixedFrames,
    /// A mixed-frame datum's **judged frame could not be decided** at the fixed precision it is
    /// judged at: no arbitrary-axis branch's squared length — or the normal's, or the origin's
    /// denominator — could be bounded away from zero.
    ///
    /// Deliberately **not** [`OpError::CollinearVertices`] and not
    /// [`OpError::DegenerateGeometry`]: both claim the construction *is* degenerate, and an
    /// interval that fails to clear zero proves nothing of the kind — the points may be exactly
    /// collinear or merely too close to call. Failing to prove health is its own cause, and a
    /// refusal is named by its cause.
    // Decided by `nacre_judge::FrameThrough::of`.
    ThroughFrameUndecided,
    /// The log names a cell this model does not have. A log's handles are an **index
    /// vocabulary**: [`replay`] re-anchors each one onto the model it is
    /// building, and an index past the end of the store means the log is not the one that built
    /// this arena — a hand-written handle, a truncated log, a log spliced from another session,
    /// or a session that kept recording after a *late* reject left arena cells the log does not
    /// account for (see [`replay`]'s note on self-containment).
    ///
    /// **Existence, not legality.** Whether the cell is a *legal target* is still the
    /// operation's own question — [`OpError::SolidNotLive`] / [`OpError::FaceNotInLiveSolid`].
    /// And an index that is merely *wrong* rather than out of range cannot be caught here at
    /// all: it names a real cell, just not the intended one. That is why re-anchoring requires
    /// the self-containment premise rather than replacing it.
    LogHandleOutOfRange {
        /// Which store the index was meant for.
        cell: LogCell,
        /// The index the log named.
        index: u32,
    },
}

impl std::fmt::Display for OpError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let ring = |r: &ProfileRing| match r {
            ProfileRing::Outer => "the outer ring".to_string(),
            ProfileRing::Hole(i) => format!("hole {i}"),
        };
        match self {
            Self::DegenerateProfile => f.write_str("a profile ring encloses no area"),
            Self::ProfileOutsideDecimalWindow { ring: r, point } => {
                write!(
                    f,
                    "point {point} of {} is outside the decimal window",
                    ring(r)
                )
            }
            Self::SelfIntersectingProfile {
                ring: r,
                edges: (a, b),
            } => write!(f, "{} meets itself at edges {a} and {b}", ring(r)),
            Self::ZeroLengthProfileEdge { ring: r, edge } => {
                write!(f, "edge {edge} of {} has zero length", ring(r))
            }
            Self::ProfileRingsMeet { a, b } => {
                write!(f, "{} and {} touch or cross", ring(a), ring(b))
            }
            Self::HoleNotInsideOuter { hole } => {
                write!(f, "hole {hole} lies outside the outer ring")
            }
            Self::NestedHole { outer, inner } => write!(f, "hole {inner} lies inside hole {outer}"),
            Self::ProfileStepNotRational { ring: id, step } => write!(
                f,
                "step {step} of {} is stated in numbers an extrude cannot place",
                ring(id)
            ),
            Self::ArcSweepNotQuarterTurn => {
                f.write_str("an arc is not a whole number of quarter turns")
            }
            Self::ZeroDistance => f.write_str("the extrusion distance is zero"),
            Self::DistOutsideDecimalWindow => {
                f.write_str("the extrusion distance is outside the decimal window")
            }
            Self::PlaneWithoutExactForm => {
                f.write_str("a plane or a point on it has no exact form to build in")
            }
            Self::CylinderWithoutRationalForm => f.write_str(
                "a corner on an arc wall stands on a cylinder whose statement is not in rationals",
            ),
            Self::FrameOutsideDecimalWindow => {
                f.write_str("a sketch frame coordinate is outside the decimal window")
            }
            Self::OriginNotOnPlane => f.write_str("the sketch frame's origin is not on its plane"),
            Self::RefDirParallelToNormal => {
                f.write_str("the sketch frame's reference direction has no component in its plane")
            }
            Self::DegenerateGeometry => f.write_str("a curve or surface could not be constructed"),
            Self::NonPlanarFace => f.write_str("the sketch face or surface is not planar"),
            Self::FaceNotInLiveSolid => {
                f.write_str("the face belongs to no live solid's outer shell")
            }
            // A wrapper has nothing to add to the boolean's own line, so it says that line and
            // passes on its source: saying it and also returning it would print it twice.
            Self::Boolean(e) => std::fmt::Display::fmt(e, f),
            Self::Fillet(r) => std::fmt::Display::fmt(r, f),
            Self::SolidNotLive => f.write_str("the input solid is not live"),
            Self::OriginNotOnSolid => f.write_str(
                "a vertex of the input names a surface that is not the surface of any of the solid's faces",
            ),
            Self::MirrorNotPlanar => f.write_str("the mirrored solid carries curved geometry"),
            Self::ZeroOffset => f.write_str("the datum offset is zero"),
            Self::DuplicateVertex => f.write_str("the datum names one vertex twice"),
            Self::CollinearVertices => f.write_str("the datum's three vertices lie on one line"),
            Self::VertexNotThreePlane => {
                f.write_str("the datum names a vertex that is not a three-plane point")
            }
            Self::VerticesInMixedFrames => {
                f.write_str("the datum names a vertex on a nameless datum")
            }
            Self::ThroughFrameUndecided => f.write_str("the datum's frame could not be decided"),
            Self::LogHandleOutOfRange { cell, index } => {
                let cell = match cell {
                    LogCell::Solid => "solid",
                    LogCell::Surface => "surface",
                    LogCell::Vertex => "vertex",
                    LogCell::Edge => "edge",
                };
                write!(
                    f,
                    "the log names {cell} {index}, which this model does not have"
                )
            }
        }
    }
}

impl std::error::Error for OpError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Boolean(e) => e.source(),
            Self::Fillet(r) => r.source(),
            _ => None,
        }
    }
}

/// Which store an operation-log handle indexes. (`Surface` is what datum ops name, `Edge` what a
/// fillet does.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogCell {
    Solid,
    Surface,
    Vertex,
    Edge,
}

/// **How a datum plane is stated** — the variant is the kind of statement, the way
/// `PlanePoints` splits truth into what is written and what is pointed at.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum DatumDef {
    /// **Stated in world coordinates.** Every [`SketchPlane`] constructor produces this, so the
    /// vocabulary a caller already has — `world_xy`, `from_origin_normal`, `through_points`,
    /// `from_axes`, `with_origin` — is the vocabulary of a datum, unchanged.
    ///
    /// [`OpError::PlaneWithoutExactForm`] when the plane carries no exact statement (a coordinate
    /// outside the decimal window, a zero normal) — the same proposition that error already names.
    // It is also the whole of today's population: every plane any operation states is a rational
    // point triple.
    Stated(SketchPlane),
    /// **The plane through three vertices the model already holds** — named, not measured.
    ///
    /// This is the one thing the stated vocabulary cannot say. A caller who wants "the plane
    /// through those three corners" can only read their coordinates otherwise, and a discovered
    /// vertex's coordinates are rounded, so on tilted geometry a plane through the read-back
    /// coordinates is generally not the plane through the vertices. Naming the vertices keeps the
    /// statement exact.
    ///
    /// **The order is the direction.** The three are sorted before they are stored — the same
    /// vertices are the same plane in any order — but the caller's order fixes a normal by the
    /// right-hand rule, and `flip` is measured against it exactly as it is for a stated plane.
    /// Reversing two of them returns *the same handle with the opposite frame*: the order chooses
    /// which way the frame's `ŵ` faces, and the sign of a later `dist` chooses the side
    /// ([`Operation::Extrude`]).
    ///
    /// Rejects by cause: [`OpError::VerticesInMixedFrames`] and [`OpError::ThroughFrameUndecided`]
    /// are limits of what the kernel decides, and the rest are the caller's. (Width is not a cause:
    /// a meet wider than `Rat` still names its plane.)
    // By cause rather than by one blanket failure, because the causes have different futures:
    // `VerticesInMixedFrames` waits on judging a datum through a vertex of a nameless datum,
    // `ThroughFrameUndecided` on the judged frame's fixed precision.
    // Measured on tilted geometry: every one of 220 triples produced a plane with a different name
    // than the plane actually through them (`tests/instruments/point_width.rs`).
    ThroughVertices([Handle<Vertex>; 3]),
    /// **`dist` away from a plane the model already holds**, stated inside that plane's own frame
    /// as the rational triple `(0,0,d), (1,0,d), (0,1,d)`.
    ///
    /// **This is the exact form of an offset, and the frame is why.** In the world, "d along the
    /// normal" of a tilted plane is `p + d·n̂` — irrational, because `n̂` carries a square root.
    /// Inside the frame the same plane is `w = d` and every coordinate is a written decimal.
    ///
    /// `frame` is taken rather than a bare handle so a caller can say **which side**: `+dist` runs
    /// along the frame's `ŵ`, which for a face's frame is its outward normal. The plane's
    /// *identity*, though, depends only on `(plane, signed distance)` — an origin and a `+u` do not
    /// move a parallel plane — so the operation normalizes to the plane's canonical frame and
    /// folds `flip` into the sign. Two callers holding different frames of one plane and meaning
    /// the same side get **one handle**.
    ///
    /// Rejects: [`OpError::ZeroOffset`] (`dist == 0` names the plane you already hold),
    /// [`OpError::DistOutsideDecimalWindow`], [`OpError::PlaneWithoutExactForm`] (the frame cannot
    /// be realized exactly, or its world form overflows).
    // The irrationality lives in the frame's realization, which is machinery the kernel already
    // has. This is also the alternative to floating a sketch origin off its plane.
    Offset { frame: SketchFrame, dist: f64 },
}

/// The handles an operation produced. Not `Copy`: `Extrude` carries a `Vec`.
// `DatumPlane` is the large variant and it is not boxed, for the same reason `Operation`'s
// large variant is not: it carries a `SketchFrame`, whose `Named` placement is six `Rat`s. An
// `OpOutput` is a return value — one per `apply`, read and dropped, never accumulated — so the
// width costs a stack copy, and boxing would buy that back by putting an indirection on the
// value every caller destructures.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum OpOutput {
    /// The created solid and its faces in push order: `faces[0]` base cap,
    /// `faces[1]` top cap, then one side face per profile edge.
    Extrude {
        solid: Handle<Solid>,
        faces: Vec<Handle<Face>>,
    },
    /// The boolean result solids (supersede both inputs). Usually one; a boolean that severs the
    /// body yields several, and one that leaves no material (a `Common` of solids that do not
    /// meet) yields none.
    // `Cut(A, A)` (deferred) would yield none.
    Boolean { solids: Vec<Handle<Solid>> },
    /// The transformed solid (supersedes the input).
    Transform { solid: Handle<Solid> },
    /// The duplicate. Unlike every other output, the input stays live alongside it.
    Copy { solid: Handle<Solid> },
    /// The reflected solid (supersedes the input).
    Mirror { solid: Handle<Solid> },
    /// The filleted solid (supersedes the input).
    Fillet { solid: Handle<Solid> },
    /// The datum plane, and **the frame the caller's statement implies**.
    ///
    /// The frame is not a convenience. A caller who had to rebuild it with
    /// [`SketchFrame::named`] would hand back `f64`, taking `Rat::from_decimal` a second time —
    /// and a computed value can lift to a different rational than the one the statement already
    /// holds. Returning it keeps the caller's sketch origin and `+u` exact, as an
    /// [`Operation::Extrude`] keeps its own.
    ///
    /// `flip` makes `ŵ` face the normal the statement names — a stated plane's normal, the
    /// right-hand turn of the caller's vertex order — so a frame is returned facing the way its
    /// author said even when the plane interned onto a handle facing the other way. An offset
    /// returns its plane's canonical frame (`flip` false).
    DatumPlane {
        plane: Handle<Surface>,
        frame: SketchFrame,
    },
}

/// **Which frame a sketch lives in** — the plane (a handle: one statement of the plane, shared
/// with every face on it), its [`FramePlacement`](nacre_topo::FramePlacement), and whether `ŵ`
/// runs against the plane's normal — its own name's, as its chain carries it — to face the way
/// the sketch does. Everything a [`Motion::Frame`](nacre_topo::Motion::Frame) node needs, before
/// the model has one.
///
/// **The fields are private and the constructors validate.** A `Named` placement is a *claim*:
/// "this origin lies on that plane, this direction crosses its normal". [`SketchFrame::named`]
/// checks the claim exactly, at construction, and rejects by name — silently substituting
/// `Canonical` would move a caller's sketch and answer a question they did not ask.
///
/// **`flip` is not the caller's to state** — the canonical coefficients carry no direction, so
/// which way `ŵ` must face is a fact about the *use* (a sweep's sense, a face's outward normal),
/// decided by the consuming operation from the truth: which way that use faces against the
/// plane's own facing. Constructors set `false`.
// The validation is the reason this type is not a plain record: a public field would let a
// literal walk around the check.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SketchFrame {
    plane: Handle<Surface>,
    placement: nacre_topo::FramePlacement,
    flip: bool,
}

impl SketchFrame {
    /// The frame nobody named: origin at the world origin's projection, axes by the
    /// arbitrary-axis convention — derived from the plane, stored nowhere. No claim is made, so
    /// there is nothing to validate.
    // It is derived when the chain is flattened.
    pub fn canonical(plane: Handle<Surface>) -> SketchFrame {
        SketchFrame {
            plane,
            placement: nacre_topo::FramePlacement::Canonical,
            flip: false,
        }
    }

    /// **One of the three world planes, framed the way the convention names them** — the frame
    /// twin of [`SketchPlane::world_xy`] / [`world_yz`](SketchPlane::world_yz) /
    /// [`world_zx`](SketchPlane::world_zx), and the door most sketches come through.
    ///
    /// **XY and YZ take `Canonical`; ZX must take `Named`.** The arbitrary-axis rule gives the
    /// ZX plane `+u = −x̂`, while the convention — and `SketchPlane::world_zx` — says `+u = +ẑ`.
    /// Derived and stated differ there and only there, so a caller who reached for
    /// [`SketchFrame::canonical`] on the ZX seed would find their sketch a quarter turn from where
    /// they asked.
    ///
    /// **`flip` is `false`**: each frame's `ŵ` is its plane's positive axis (`+ẑ` for XY, `+x̂` for
    /// YZ, `+ŷ` for ZX).
    ///
    /// To sketch facing the *other* way, state a plane facing that way
    /// ([`Operation::DatumPlane`] turns `flip` to face the normal you state) — the same move as
    /// writing `SketchPlane::from_origin_normal(o, -ẑ)`.
    // This function is where that one exception lives, spelled once. `flip` being `false` is a
    // measurement, not a derivation: each seed's canonical `ŵ` realizes to `+axis` because of how
    // `Model::new` writes the seeds' points and how the canonical name normalizes.
    pub fn world(model: &Model, axis: nacre_exact::Axis) -> SketchFrame {
        // `flip` is pinned by `a_world_frame_faces_its_axis`, and by
        // `a_seeded_planes_canonical_frame_is_the_world_basis_exactly` underneath it. Re-seed the
        // world planes differently and this turns silently; the tests are what stop that.
        let plane = model.seeded_plane(axis);
        match axis {
            // The two whose derived frame already is the convention.
            nacre_exact::Axis::Z | nacre_exact::Axis::X => SketchFrame::canonical(plane),
            // ZX: `+u = +ẑ`, stated because it cannot be derived.
            nacre_exact::Axis::Y => SketchFrame {
                plane,
                placement: nacre_topo::FramePlacement::Named {
                    origin: [nacre_exact::Rat::from_int(0); 3],
                    ref_dir: [
                        nacre_exact::Rat::from_int(0),
                        nacre_exact::Rat::from_int(0),
                        nacre_exact::Rat::from_int(1),
                    ],
                },
                flip: false,
            },
        }
    }

    /// A frame whose origin and `+u` direction the caller states — validated **now**, against
    /// the plane's exact name, so a bad claim is a named reject at the door rather than a sketch
    /// somewhere else:
    ///
    /// * [`OpError::FrameOutsideDecimalWindow`] — a coordinate of `origin`/`ref_dir` has no
    ///   decimal truth (`Rat::from_decimal` — `~1e38` above, `~1e-22` below for a full-width
    ///   value); the claim cannot even be stated exactly.
    /// * [`OpError::PlaneWithoutExactForm`] — the plane carries no name: the same proposition as
    ///   everywhere this error fires, "there is no exact statement to check against".
    ///   [`SketchFrame::canonical`] makes no claim and so cannot answer here — the same plane
    ///   reaches this error one step later, inside the operation.
    /// * [`OpError::OriginNotOnPlane`] — the stated origin's residual against the plane's name
    ///   is nonzero. Exact and total: a `Wide` name checks through arbitrary precision, never a
    ///   shrug.
    /// * [`OpError::RefDirParallelToNormal`] — `ref_dir`'s projection into the plane vanishes
    ///   (parallel to the normal, or zero), so it picks no `+u`.
    ///
    /// `ref_dir` need not lie in the plane — its in-plane part is what names `+u` (projected
    /// exactly where the frame is built). It need not be unit either; only its direction speaks.
    pub fn named(
        model: &Model,
        plane: Handle<Surface>,
        origin: Point3,
        ref_dir: Vector3,
    ) -> Result<SketchFrame, OpError> {
        let lift = |v: [f64; 3]| -> Result<[nacre_exact::Rat; 3], OpError> {
            let mut out = [nacre_exact::Rat::from_int(0); 3];
            for (o, c) in out.iter_mut().zip(v) {
                *o = nacre_exact::Rat::from_decimal(c).ok_or(OpError::FrameOutsideDecimalWindow)?;
            }
            Ok(out)
        };
        let (origin, ref_dir) = (lift(origin.as_array())?, lift(ref_dir.as_array())?);
        // Not a test-only population: `Model::push_plane` is `pub` (though `#[doc(hidden)]`) and
        // leaves a nameless plane behind for a collinear triple, so a caller outside this crate can
        // reach it. Every production push passes a non-collinearity gate first, which is why
        // `every_plane_has_a_name_or_a_statement` holds; that is *we do not*, not *it cannot*.
        // `a_plane_with_no_name_cannot_host_a_sketch` pins that this door and `canonical`'s
        // operation agree.
        let name = model
            .surface_name(plane)
            .ok_or(OpError::PlaneWithoutExactForm)?;
        if nacre_exact::plane_residual_sign(name, origin) != 0 {
            return Err(OpError::OriginNotOnPlane);
        }
        // The existing frame machinery is the judge — `WideFrame::named_of` is total in width
        // (arbitrary precision), so its only `None` is the projected `u_raw` vanishing: exactly
        // the parallel-or-zero claim this constructor rejects. (The narrow `plane_frame_named`
        // is not consulted here: its `None` can mean `i128` overflow, which is a width fact,
        // not a defect in the claim.)
        if nacre_judge::WideFrame::named_of(name, &origin, &ref_dir, false).is_none() {
            return Err(OpError::RefDirParallelToNormal);
        }
        Ok(SketchFrame {
            plane,
            placement: nacre_topo::FramePlacement::Named { origin, ref_dir },
            flip: false,
        })
    }

    /// The same frame, with its plane re-anchored onto another model's arena — `replay`'s index
    /// vocabulary, and nothing else. Crate-private because it is not a claim a caller can make:
    /// only the code that owns the model being built knows the index means anything there.
    pub(crate) fn rebound(self, plane: Handle<Surface>) -> SketchFrame {
        SketchFrame { plane, ..self }
    }

    /// The plane this frame sketches on — one handle, shared with every face on that plane.
    pub fn plane(&self) -> Handle<Surface> {
        self.plane
    }

    /// Where the frame's origin and `+u` come from: `Canonical` (derived from the plane's own name),
    /// `Named` (stated), or `World` (derived from its world name — a face's frame,
    /// [`face_sketch_frame`]).
    pub fn placement(&self) -> &nacre_topo::FramePlacement {
        &self.placement
    }

    /// Whether `ŵ` runs against the plane's normal as its own name and chain carry it, to face the
    /// way the sketch does — one meaning on every placement
    /// ([`nacre::topo::Motion::Frame`](nacre_topo::Motion::Frame)), decided by the consuming
    /// operation, `false` as constructed.
    pub fn flip(&self) -> bool {
        self.flip
    }
}

/// **Which road a prism takes, and the frame its sketch is laid in.**
///
/// A plane whose basis is not rational is written inside a motion node with its points in frame
/// coordinates — a different but still valid model; every other plane the test states, tilted
/// ones included, builds with no node. And the ZX seed's derived frame is a quarter turn from the
/// convention, which is why [`SketchFrame::world`] exists; the negative control shows the trap is
/// real.
#[cfg(test)]
#[path = "../tests/ops_frame_differential.rs"]
mod frame_differential;
