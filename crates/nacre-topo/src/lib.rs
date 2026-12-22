//! b-rep topology and the [`Model`] that holds it.
//!
//! The cells (`Vertex`/`Edge`/`Face`/`Loop`/`HalfEdge`/`Shell`/`Solid`) refer to each other
//! and to their surfaces by `Handle`. A [`Model`] holds the **truth** — each surface's exact
//! statement, each vertex's definition, the motion history, the topology — and what derives
//! from it: each surface's, edge's and vertex's `f64` realization and the interning tables. It
//! holds no mesh, no operation log and no reverse index — a consumer that walks adjacency builds
//! its own index when it needs one. The model is what replaying an operation log builds: it is
//! built and edited through `ops`.
// The doors that write a model are the kernel's, `#[doc(hidden)]`.

#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]
// Test fixtures build models through the cache write doors directly; product code is linted
// without this (see clippy.toml).
#![cfg_attr(test, allow(clippy::disallowed_methods))]
mod adjacency;
mod model;
mod topology;

pub use adjacency::{Adjacency, nonmanifold_vertices};
pub use topology::{Edge, EdgeDecline, EdgePiece, Face, HalfEdge, Loop, Shell, Solid};

use nacre_exact::{Angle, Axis, HpBounded, Mag, MagLo, Rat};
use nacre_geom::{Curve, Cylinder, Ellipse, Line, Plane};
use nacre_math::{Point3, Vector3};
use nacre_store::{Handle, Store};
use std::collections::{HashMap, HashSet};

/// How a discovered vertex is *defined* — the primitives whose intersection it
/// is. This definition is the **truth**; the vertex's `f64` point is
/// a cache derived from it. Sign decisions (in/out, orientation) feed this
/// definition rather than the cached coordinate, so a discovered vertex must carry it.
///
/// **A 0-cell is its definition and nothing else.** The
/// coordinate, and what has been proven about it, live in the index-parallel point cache
/// ([`Model::vertex_point`] / [`Model::vertex_cache`]), filled as the vertex is built —
/// definition first, coordinate second.
// `Handle<Surface>` is `Copy` regardless of `Surface`, so this stays `Copy`. There is no origin
// tag (Constructed / Discovered / Moved): such a tag never means exactness, and a moved vertex's
// motion is always the *faces'* motion, which they record themselves. Nor is there a one-field
// `Vertex { def }` wrapper — it would make every reader write `.def` to reach the only thing
// there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Vertex {
    /// The intersection of three planes (their surface handles).
    ThreePlane([Handle<Surface>; 3]),
    /// A point on the intersection **curve** of two surfaces — a cylinder's seam vertex:
    /// the rim (lateral cylinder ∩ cap plane — a circle across the axis, an ellipse oblique to
    /// it) at parameter `θ = 0`.
    ///
    /// The pair pins a curve; what picks the point on it is the cylinder's `ref_dir`, which
    /// sits in the cylinder's truth ([`CylinderRat`]): `OnSeam([cylinder, cap])`
    /// **is** "the rim ∩ the generator through `origin + r·ê`" (`ê` the unit part of `ref_dir`
    /// across the axis) — a unique point, exactly designated. The
    /// definition is complete and `nacre::ops::realize_vertex` regenerates the coordinate from it.
    // That realization is the road the push funnel realizes the cache on. The vocabulary grows by
    // variants, each stating its own truth — the invariants are per-variant; `Vertex::Pierce` is the
    // first.
    OnSeam([Handle<Surface>; 2]),
    /// One of the (at most two) points where two planes' meet line crosses a cylinder's
    /// lateral surface.
    ///
    /// **`rank` picks the point**: its place in the order of angle about `cylinder`'s axis — the
    /// angle [`Vertex::CylinderPair`]'s `rank` reads first. Two crossings of one line never share
    /// an angle (a line through two points of one ruling is that ruling), and a tangent line
    /// crosses once, `rank: 0`. The rank reads only the cylinder's statement, so neither the
    /// order of the planes nor the way their normals point enters it, and moving the solid keeps
    /// it.
    ///
    /// Minted by the prism (a straight wall meeting an arc wall on a cap) and by the boolean (a
    /// wall or a cap crossing a lateral face); a transform carries it with its handles.
    // The structure says the carrier kinds, deliberately not an array of three lookalike handles
    // (validate's carrier check becomes structural). The name says what the point *is* — a line
    // piercing a cylinder — not which crossing was picked (that is `rank`); a name like "branch"
    // would say only the latter.
    Pierce {
        /// The two cutting planes, ascending handle order (the `ThreePlane` precedent).
        planes: [Handle<Surface>; 2],
        /// The cylinder whose lateral surface the meet line crosses.
        cylinder: Handle<Surface>,
        /// The point's place in the order of angle about `cylinder`.
        rank: u8,
    },
    /// One of the points where a plane meets two cylinders.
    ///
    /// **`rank` picks the point**: its place in the line the points stand in on `cylinders[0]` —
    /// first by angle, counter-clockwise about that cylinder's stated axis direction from its
    /// `ref_dir` ray (a point on the ray first), then, among points of one angle, by height along
    /// that stated direction. A point where the curves touch stands once. Where the plane holds a
    /// whole curve of the pair there is no point to name.
    ///
    /// The line reads only the three carriers' statements, so moving the solid keeps the rank.
    /// On parallel axes it is the order of the rulings the two cylinders share — at most two,
    /// one where they touch — and any plane across the axes meets each once, so there the rank
    /// does not read the plane: the corner where two arcs of different circles meet on a prism's
    /// cap. `cylinders` is in the order the rank is read in, not sorted.
    CylinderPair {
        /// The plane crossing both cylinders.
        plane: Handle<Surface>,
        /// The two cylinders; the rank is read about `cylinders[0]`.
        cylinders: [Handle<Surface>; 2],
        /// The point's place in the line of points on `cylinders[0]`.
        rank: u8,
    },
    /// One of the points two cylinders' curve has for vertices, with no plane through it — where
    /// the curve crosses itself, or the one point a closed piece of it is given.
    ///
    /// **`rank` picks the point**: its place in the line the points stand in on `cylinders[0]`, in
    /// the order [`Vertex::CylinderPair`]'s rank reads — first by angle about that cylinder's
    /// stated axis from its `ref_dir` ray, then by height along it. A point where the two
    /// cylinders only touch is not a vertex: no edge ends there. The line reads only the two
    /// statements, so moving the solid keeps the rank; `cylinders` is in the order the rank is
    /// read in, not sorted.
    PairCurve {
        /// The two cylinders; the rank is read about `cylinders[0]`.
        cylinders: [Handle<Surface>; 2],
        /// The point's place in the line of points on `cylinders[0]`.
        rank: u8,
    },
}

/// **What a [`Vertex::ThreePlane`] definition's plane names say about its point** — the answer of
/// [`Model::vertex_named_meet`] wherever the names speak one frame.
///
/// Two answers, not an `Option`: "the names meet in this point" and "the names meet in no point"
/// are both exact, and folding the second into "the names do not answer" is how a definition that
/// names no point passed for one whose point merely costs more to reach.
///
/// (Returned by value and destructured at once, never stored; boxing the point would add an
/// allocation to every vertex the push funnel realizes.)
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
#[doc(hidden)]
pub enum NamedMeet {
    /// The point, and the frame it is stated in — `None` the world, `Some(node)` a pre-motion
    /// frame ([`Model::vertex_meet`]).
    Point(nacre_exact::MeetPoint, Option<Handle<MotionNode>>),
    /// The three planes are parallel or share a line: the determinant is zero, so the definition
    /// names no point.
    NoPoint,
}

/// **What a [`Vertex::PairCurve`] definition names** — the answer of [`Model::pair_curve_point`]
/// where the pair is read in a frame.
///
/// Two answers, not an `Option`, for the reason [`NamedMeet`] gives. No `PartialEq`: the point is
/// in [`nacre_exact::NumDef`], which has none.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub enum PairPoint {
    /// The point as the pair's frame states it, and the chain that carries that frame to the world
    /// (`None`: it is the world).
    Point([nacre_exact::NumDef; 3], Option<Handle<MotionNode>>),
    /// The pair's curve has no vertex at the rank: the two are one surface, or run parallel, the
    /// rank is past the last point, or the point there is one where the two only touch.
    NoPoint,
}

impl Vertex {
    /// Every carrier handle the definition references, in stored order — the surfaces this
    /// vertex is defined by.
    // The one spelling of that question: reference integrity, the off-definition check and the
    // remappability gate all ask exactly this; carrier *kinds* stay per-variant checks.
    pub fn carriers(&self) -> impl Iterator<Item = Handle<Surface>> {
        let (arr, n): ([Handle<Surface>; 3], usize) = match *self {
            Vertex::ThreePlane(s) => (s, 3),
            Vertex::OnSeam([a, b]) => ([a, b, b], 2),
            Vertex::Pierce {
                planes: [a, b],
                cylinder,
                ..
            } => ([a, b, cylinder], 3),
            Vertex::CylinderPair {
                plane,
                cylinders: [a, b],
                ..
            } => ([plane, a, b], 3),
            Vertex::PairCurve {
                cylinders: [a, b], ..
            } => ([a, b, b], 2),
        };
        arr.into_iter().take(n)
    }
}

/// One motion in a history — what a [`MotionNode`] carries.
///
/// Motions do **not** commute, so a history is one ordered chain, never a store per kind: "turn
/// then place" and "place then turn" are different motions and must stay tellable apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Motion {
    /// One axis-aligned rotation about the line through the rational `pivot`.
    ///
    /// `Axis` gives only a direction, so a rotation needs *which line*, and `pivot` names it.
    Rotate {
        axis: Axis,
        pivot: [Rat; 3],
        angle: Angle,
    },
    /// One exact rational translation.
    Translate { offset: [Rat; 3] },
    /// One reflection in the coordinate plane `axis = offset` (`x ↦ 2·offset − x` on that axis).
    ///
    /// **Improper** — the only motion here with `det = −1`. It preserves lengths, distances and
    /// incidence like the others, but it *negates* every determinant of its images rather than
    /// leaving them alone. Judgments that answer a determinant question in a shared pre-motion
    /// frame must account for that.
    // `nacre-judge` does, in `name_stored_ints` (a plane's name) and `shared_base` (points).
    Mirror { axis: Axis, offset: Rat },
    /// A change of basis **into a plane's own frame** — what makes a sketch on a tilted face
    /// exact. Coordinates written against this node are read as `(u, v, w)` in that plane's
    /// frame. A `Canonical` or `Named` frame is stated where the plane's points are written, so
    /// the plane's own chain carries it on to the world; a `World` frame is stated in the world
    /// and nothing carries it further.
    ///
    /// **The normal is named, not spelled.** A wall raised on a tilted face has an
    /// irrational world normal — there is no `[Rat; 3]` for it — so the node points at the
    /// *plane*, whose data is rational **in its own frame**. The recursion terminates
    /// because it walks down to a plane with no frame, which is where the world is.
    ///
    /// **Where the frame sits on the plane is [`FramePlacement`]**: the derived `Canonical`
    /// convention by default, the caller's `Named` values, or the plane's world frame (`World`).
    /// See its own doc.
    ///
    /// **`flip` is what makes the node a whole frame and not half of one.** Canonical plane
    /// coefficients carry **no direction** — the first nonzero component is forced positive,
    /// because their question is *"are these the same plane"*. A frame's `ŵ` is a direction, and
    /// two faces of one plane can face opposite ways; `flip` says to negate the coefficients, so
    /// the node names the sense as well as the plane. Without it a sketch on a reversed face comes
    /// out mirrored in `u` with its sweep running inward. It is decided from the truth by the
    /// consuming operation (the plane's facing, the motion's handedness, the side the use faces),
    /// never chosen by a caller.
    ///
    /// **Every frame on one plane has the same `ŵ` before its `flip`** — the plane's normal as its
    /// own chain carries it — so `flip` means one thing whatever the placement, and a consumer
    /// reads the side a frame faces from `flip` alone (a sweep's caps, an offset's side). A
    /// `World` frame derives from the plane's world name, whose canonical normal can point
    /// against that carried normal; its derivation spends that sign before `flip`.
    ///
    /// **Proper** (`det = +1`) — `(u, v, w)` is right-handed by construction (`v = w × u`), so
    /// unlike [`Mirror`](Self::Mirror) it contributes nothing to a chain's parity. The coefficients
    /// are negated before the placement is read, so under `Canonical` and `World` (whose `+u` is
    /// derived from the normal) `ŵ` and `û` turn together and `v̂` stays, and under `Named` (whose
    /// `+u` is stated) `ŵ` and `v̂` turn and `û` stays — a half-turn either way: still proper.
    // Measured without `flip`: a tilted second boss missed its face.
    Frame {
        plane: Handle<Surface>,
        placement: FramePlacement,
        flip: bool,
    },
}

impl Motion {
    /// **This motion as an exact rational map**, where it is one — a translation, an axis mirror,
    /// a rotation by a quarter-turn multiple. `None` for a turn off the quarters and for a frame,
    /// whose basis is `1/√rational`.
    #[doc(hidden)]
    pub fn exact_affine(&self) -> Option<nacre_exact::AxisAffine> {
        match *self {
            Motion::Translate { offset } => Some(nacre_exact::AxisAffine::translation(offset)),
            Motion::Rotate { axis, pivot, angle } => {
                nacre_exact::AxisAffine::rotation(nacre_exact::Rotation { axis, pivot, angle })
            }
            Motion::Mirror { axis, offset } => Some(nacre_exact::AxisAffine::mirror(axis, offset)),
            Motion::Frame { .. } => None,
        }
    }
}

/// **Why a surface or a point has no exact statement in the world** — what the world-statement
/// doors ([`Model::world_plane_name`], [`Model::world_cylinder_rat`], [`Model::chain_point_rat`]
/// and their kin) answer instead of one.
///
/// Geometry is asked first: a statement the truth does not put on the rationals is `Unstated`
/// whatever its width.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WorldFail {
    /// The truth states no rational world image: a plane with no name, a chain with no fold (a
    /// turn off the quarters), or a statement its chain's fold carries off the rationals.
    ///
    /// A frame node gets no fold where the name its frame derives from is `Wide` or the narrow
    /// frame overflows, so its statements are `Unstated` there whatever their width — a width
    /// this enum does not tell apart from geometry.
    Unstated,
    /// The world image is rational and `Rat` cannot hold it — an overflow carrying, or an offset
    /// whose value an overflow composing the chain lost; and a moved `Wide` name whose image is
    /// rational, narrow or not ([`Model::world_plane_name`]).
    Width,
}

impl std::fmt::Display for WorldFail {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Unstated => "the truth states no rational world image",
            Self::Width => "the world image is rational and too wide for Rat",
        })
    }
}

impl std::error::Error for WorldFail {}

#[doc(hidden)]
impl From<nacre_exact::Carry> for WorldFail {
    fn from(c: nacre_exact::Carry) -> Self {
        match c {
            nacre_exact::Carry::Irrational => WorldFail::Unstated,
            nacre_exact::Carry::Width => WorldFail::Width,
        }
    }
}

/// Where a sketch frame sits on its plane — the derived convention, or the caller's values.
/// The dichotomy mirrors `PlanePoints`: state a value when it can
/// be written, derive when it cannot.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FramePlacement {
    /// **The default.** The frame is a pure function of the plane — origin at the world
    /// origin's projection (`(−d/n·n)·n`), axes by the arbitrary-axis convention (`u = ẑ × n`,
    /// `ŷ × n` when the normal is exactly vertical, where `n` is the normal the frame faces — the
    /// coefficients with the node's `flip` spent) — derived when the chain is flattened and
    /// stored nowhere. That is what lets a plane whose canonical values overflow `i128` (or
    /// whose name is `Wide`) take the **same convention through arbitrary-precision
    /// realization** instead of falling to f64. One plane, one node — sketches
    /// on one face share it automatically. The derivation convention is frozen spec (changing
    /// it would silently turn every stored sketch).
    Canonical,
    /// The caller's own origin and `+u` direction, stated in the frame the plane's data lives
    /// in — what a caller-named plane supplies, validated at its construction
    /// (origin on the plane, `ref_dir` not parallel to the normal). `ref_dir` need not be unit
    /// length nor exactly in-plane; the realization projects it exactly.
    Named { origin: [Rat; 3], ref_dir: [Rat; 3] },
    /// **The plane's world frame** — `Canonical`'s convention derived from the plane's world name
    /// ([`Model::world_plane_name`]) and stated in the world, so the plane's chain does not carry
    /// it: the frame of a face as it sits in the world, whatever motion put it there and however
    /// that motion is stored. Right-handed by construction, a reflection in the plane's chain
    /// included. A plane with no world name has no such frame.
    World,
}

impl FramePlacement {
    /// **Whether the plane's own chain carries this frame to the world** — `false` for `World`,
    /// which is stated there. The one spelling of what a frame node unfolds to: its frame, then
    /// its plane's chain when this holds ([`Model::frame_tail`]).
    pub(crate) fn carried_by_plane(&self) -> bool {
        match self {
            FramePlacement::Canonical | FramePlacement::Named { .. } => true,
            FramePlacement::World => false,
        }
    }

    /// The caller's stated origin and `+u`, for `Named`; the derived convention otherwise.
    pub(crate) fn stated(&self) -> Option<([Rat; 3], [Rat; 3])> {
        match *self {
            FramePlacement::Named { origin, ref_dir } => Some((origin, ref_dir)),
            FramePlacement::Canonical | FramePlacement::World => None,
        }
    }
}

/// A node in the motion-history forest: one [`Motion`] applied to a solid, with a
/// parent link so several points can share a history's tail.
///
/// Moved surfaces name their leaf node ([`Surface`]'s motion slot), read through
/// [`Model::motion`].
// The tol a motion contributes is application-point-dependent, so it is **not** stored here —
// judgment computes it by traversing to the root.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct MotionNode {
    pub motion: Motion,
    pub parent: Option<Handle<MotionNode>>,
}

/// **The key a surface interns under** — one table (`Model::interned`), three kinds, chosen by
/// the stated truth ([`Model::surface_key`]) and never by the door it arrived through. Every
/// kind carries **the motion the statement is written in**: a statement with no motion speaks
/// about the world and one with a motion about the pre-motion frame, so identical statements
/// under different motions are different surfaces.
///
/// **No kind carries a plane's `sense`.** A plane's identity has no direction — one plane
/// stated `+n` and `−n` is one handle — and the door reports `flipped` instead, so the face
/// records its own orientation against the survivor. A key that held the sense would make the
/// opposite statement of one plane a second handle.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
#[doc(hidden)]
pub enum SurfaceKey {
    /// A plane's canonical name ([`nacre_exact::PlaneName`] — `Narrow | Wide`): **derived**, so
    /// two statements of one plane merge whichever points they use.
    Name(nacre_exact::PlaneName, Option<Handle<MotionNode>>),
    /// A `Through` statement no one frame names — three vertices no frame solves rationally
    /// (mixed-frame datum): the sorted vertex triple itself. **Statement** identity, not
    /// geometric: two different triples on one plane are two handles by design, and the same
    /// plane may be named elsewhere — a nameless plane's geometric identity is the predicates'
    /// to answer, per question. What it guarantees is what construction-time sorting guarantees
    /// one level down — **the same statement never becomes two handles.**
    Through([Handle<Vertex>; 3], Option<Handle<MotionNode>>),
    /// A cylinder — **deliberately conservative**: the whole exact statement, `ref_dir`
    /// included. Two statements of one geometric cylinder with different `ref_dir`s stay two
    /// handles, because merging them would split the seam (seam vertices cite the surface as their
    /// carrier, at its `ref_dir`). A key this literal cannot merge wrongly; geometric identity
    /// across different statements is the predicates' to answer per question. No `flipped`
    /// report either — a literal-identical statement realizes to a literal-identical cache.
    ///
    /// Boxed because it is the **rare** kind and the large one (`CylinderRat` is ~2× a plane's
    /// name): unboxed, every name key in the table would be sized for it. The [`Surface`]
    /// precedent inverted — there the large variant is the common one, so it stays inline.
    Cylinder(Box<CylinderDef>, Option<Handle<MotionNode>>),
}

/// How many planes were named **`Wide`** — the canonical answer exceeded `i128` and took the
/// arbitrary-precision vessel. They intern
/// and carry identity like any other.
///
/// **What `Wide` cannot do**: ride the narrow shortcuts —
/// [`nacre_exact::PlaneName::narrow`] is `None`, so they decline exactly as they decline on a
/// missing name. It does host a sketch frame, through the arbitrary-precision frame road.
/// The non-rotated coplanarity test reads the faces' own triangles and never looks at a name.
///
/// **Bounded by the type, not by the corpus.** A canonical name is a product of two point
/// differences, so `Rat = Ratio<i128>` inputs admit answers to roughly `2^2291`; today's models
/// stay far inside `i128` because they are written in short decimals, and the count reflects that
/// rather than any guarantee.
#[cfg(any(test, feature = "test-util"))]
pub static WIDE_PLANES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// How many pushes interned onto a **seeded world plane** (handles 0–2) — the census stat that
/// explains a plane-digest diff the wide counter cannot: a seeding-shaped change moves
/// survivors by *name collision*, not by width, and a falsifiability bridge needs a number for
/// that population too.
#[cfg(any(test, feature = "test-util"))]
pub static SEEDED_HITS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// **How far the realization road reaches for surfaces** — the one road to a realization,
/// counted push by push. A vertex reaches it whole; a plane reaches it here wherever it has a world
/// name (anchor and unit normal from the truth), a cylinder wherever it is stated in the world
/// (origin, unit axis, unit `ref_dir`, radius), and elsewhere each keeps the cache its pusher
/// brought — `nacre-ops` realizes what the truth answers and hands over the producer's figure for
/// the rest, which these counters do not see.
///
/// `Model::apply_derivation` (private, so not a link) counts before it overwrites: `differs`
/// reads "how far the
/// producer's value was from the truth's", not "how far the cache moved after the fact".
///
/// Read through [`surface_derive_counts`]; the census prints them as `stat` rows, the same
/// falsifiability bridge [`WIDE_PLANES`] and [`SEEDED_HITS`] are. They are process-global and
/// never reset, so a number means "over everything this process built".
///
/// **A test build's instrument** (`test-util`), like the two counters beside it: a product
/// build pushes surfaces without counting, and computes no derivation it does not apply. It
/// has nothing left to count once `declined` is zero or justified and the producer's cache leaves
/// the push doors.
#[cfg(any(test, feature = "test-util"))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SurfaceDeriveCounts {
    /// Pushes whose cache the truth could derive (`Model::derive_surface_cache`, private — so
    /// this is deliberately not a link: a public field's doc cannot point inside the crate).
    pub derived: u64,
    /// Pushes where it declined — no world name (no name, a moved `Wide` name, a motion chain that
    /// does not carry it to the rationals — a turn off the quarters, a frame along an irrational
    /// axis length — or an overflow in the carry) or a moved cylinder. **This is the population that must reach zero (or be justified) before `figure`
    /// can leave the push doors' signatures.**
    pub declined: u64,
    /// `declined`, split by cause. The split is what says *which* work removing the parameter
    /// needs, and the causes are not interchangeable: an unnamed plane is a fixture door, a moved
    /// `Wide` name wants a carry wider than `Rat`, a motion that still declines carries the plane
    /// off the rationals (a turn off the quarters, a frame along an irrational axis length —
    /// `Model::chain_plane_coeffs` says `Unstated`), and arithmetic is an `i128` ceiling.
    pub declined_unnamed: u64,
    /// See [`SurfaceDeriveCounts::declined_unnamed`].
    pub declined_wide: u64,
    /// See [`SurfaceDeriveCounts::declined_unnamed`].
    pub declined_motion: u64,
    /// See [`SurfaceDeriveCounts::declined_unnamed`].
    pub declined_arith: u64,
    /// A cylinder whose statement is written before a motion — see
    /// [`SurfaceDeriveCounts::declined_unnamed`]. (A statement `Cylinder::from_axis` itself
    /// refuses would land here too; none has been seen.)
    pub declined_cylinder: u64,
    /// Of `derived`, how many differ bit-for-bit from what the producer stated — the census
    /// `in:` diff, predicted before it is caused.
    pub differs: u64,
}

#[cfg(any(test, feature = "test-util"))]
static SURFACE_DERIVED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DIFFERS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED_UNNAMED: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED_WIDE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED_MOTION: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED_ARITH: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(any(test, feature = "test-util"))]
static SURFACE_DECLINED_CYLINDER: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

/// A snapshot of [`SurfaceDeriveCounts`] — see its doc for what each number means.
#[cfg(any(test, feature = "test-util"))]
pub fn surface_derive_counts() -> SurfaceDeriveCounts {
    use std::sync::atomic::Ordering::Relaxed;
    SurfaceDeriveCounts {
        derived: SURFACE_DERIVED.load(Relaxed),
        declined: SURFACE_DECLINED.load(Relaxed),
        differs: SURFACE_DIFFERS.load(Relaxed),
        declined_unnamed: SURFACE_DECLINED_UNNAMED.load(Relaxed),
        declined_wide: SURFACE_DECLINED_WIDE.load(Relaxed),
        declined_motion: SURFACE_DECLINED_MOTION.load(Relaxed),
        declined_arith: SURFACE_DECLINED_ARITH.load(Relaxed),
        declined_cylinder: SURFACE_DECLINED_CYLINDER.load(Relaxed),
    }
}

/// A realized surface's bits, in one array, so "identical" means *identical* and not
/// `PartialEq`'s f64 equality (`-0.0 == 0.0`, and a `NaN` that never compares equal to itself).
/// A plane is its origin and unit normal — what the cache realizes, and all of it, so the last four
/// slots are zero; a cylinder is its axis origin and direction, its `ref_dir` and its radius.
#[cfg(any(test, feature = "test-util"))]
fn surface_bits(s: &nacre_geom::Surface) -> [u64; 10] {
    let pack = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: f64| {
        [
            a[0].to_bits(),
            a[1].to_bits(),
            a[2].to_bits(),
            b[0].to_bits(),
            b[1].to_bits(),
            b[2].to_bits(),
            c[0].to_bits(),
            c[1].to_bits(),
            c[2].to_bits(),
            d.to_bits(),
        ]
    };
    match s {
        nacre_geom::Surface::Plane(p) => {
            pack(p.origin().as_array(), p.normal().as_array(), [0.0; 3], 0.0)
        }
        nacre_geom::Surface::Cylinder(cy) => pack(
            cy.axis().origin().as_array(),
            cy.axis().direction().as_array(),
            cy.ref_dir().as_array(),
            cy.radius(),
        ),
    }
}

/// A sign against a reference direction: a face's against its surface's normal, and a plane's
/// ([`Surface::Plane::sense`]) against its points' direction. A pure tag — full derives.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Orientation {
    Forward,
    Reversed,
}

impl Orientation {
    /// The opposite orientation.
    #[inline]
    pub fn flipped(self) -> Orientation {
        match self {
            Orientation::Forward => Orientation::Reversed,
            Orientation::Reversed => Orientation::Forward,
        }
    }

    /// The flag as a sign: stored surface normal × `sign()` = the face's **stated outward**
    /// — the one reading props, STEP and the boolean engine all share.
    // One spelling: a ±1 map inline at each production site is a copy that can drift, which is
    // exactly how a face comes to lie about which way it faces.
    #[inline]
    pub fn sign(self) -> i8 {
        match self {
            Orientation::Forward => 1,
            Orientation::Reversed => -1,
        }
    }
}

/// **A surface's exact truth** — what the surface *is*, as opposed to the f64
/// [`SurfaceCache`] beside it, which is its realization.
///
/// The `motion` field says where the data is stated: `None` is the world, `Some` names the motion
/// history the data is stated *before*. Holding it inside the variant
/// is the point — a surface whose provenance is unrecorded, or whose exact form does not exist, is
/// **unrepresentable** here.
// **`Plane` is the large variant and it is not boxed** (the `Operation::Extrude`
// precedent): planes dominate the arena — a prism is all planes, a cylinder contributes one
// curved surface — so boxing the points would put an allocation and a pointer chase on the
// common case to shrink the rare one.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum Surface {
    Plane {
        /// The plane's three exact points, stated in the frame `motion` names (the world when
        /// `None`).
        points: PlanePoints,
        /// The motion history carrying the points out to the world; `None` = the world itself.
        motion: Option<Handle<MotionNode>>,
        /// **Which way the plane faces, against its points.** The points' own direction is the
        /// world image of `n = (p₁ − p₀) × (p₂ − p₀)` — `chain_parity · L(n)`, where `L` is the
        /// linear part of the unfolded motion chain and the parity is `−1` per reflection
        /// (a reflection carries points, so it reverses the cross product it does not reverse
        /// as a direction). `Forward` says the plane's normal is that direction, `Reversed` its
        /// negation; a face's outward is the plane's normal times the face's own
        /// [`Orientation`].
        ///
        /// **The sense is truth, not cache.** The faces' flags lean on it, and the producer states
        /// it exactly.
        ///
        /// **Not part of any interning key.** One plane is one handle whichever way it was
        /// asked for; the first statement's sense stands.
        // The sense cannot be read back off the f64 cache without an `f64 → truth` arrow. Later askers
        // learn how theirs relates through the `flipped` a push door returns.
        sense: Orientation,
    },
    /// A cylinder's exact truth: the rational statement of its lateral surface, beside
    /// the same motion slot a plane carries — a *moved* cylinder records its history.
    Cylinder {
        /// The exact statement, in the frame `motion` names (the world when `None`).
        def: CylinderDef,
        /// See [`Surface::Plane::motion`].
        motion: Option<Handle<MotionNode>>,
    },
}

/// A plane's three points — the kind of statement is the variant. `Known` carries values
/// (construction planes — walls, caps, caller-stated planes); `Through` points at model vertices
/// (datum planes).
// **`Known` is nine `Rat` (288 B) beside three handles (24 B), and it stays unboxed.** The
// size gap is not new — every plane already pays it — and `Known` is very nearly the whole
// population, so boxing it would put an allocation and an indirection on the common read in
// order to shrink the rare one. Same reasoning `PlaneName` records for keeping `Wide` inline.
// (Not measured; the shape of the trade is what decides it, as it did there.)
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum PlanePoints {
    /// Three exact rational points, non-collinear, in the pre-motion frame.
    Known([[nacre_exact::Rat; 3]; 3]),
    /// **Three model vertices the plane passes through.** What a caller means by "the plane
    /// through those corners" — a coordinate read off a discovered vertex is rounded, and the
    /// plane built from rounded coordinates is a *different* plane.
    ///
    /// **Sorted**, so that the same three vertices are the same statement whichever order they
    /// arrive in. Direction is *not* lost by sorting: a plane's canonical name carries none
    /// either, and the caller's order is measured into the frame's `flip` where every other
    /// producer already puts it.
    ///
    /// **The motion composes rather than replacing.** The vertices pin the plane in the frame
    /// they are stated in and `motion` carries it out — the two add, never multiply.
    // Measured on tilted geometry: the plane spelled through the rounded coordinates has a different
    // name in every one of 220 triples (`nacre-ops/tests/instruments/point_width.rs`). A mover must
    // keep these handles verbatim and record a node; transporting *and* keeping them would move the
    // plane twice, and doing neither would leave the truth behind while the cache moved.
    Through([nacre_store::Handle<Vertex>; 3]),
}

pub use nacre_exact::{CylinderDef, CylinderRat};

/// The truth and what derives from it: exact geometry and topology stores, each surface's, edge's
/// and vertex's realization and the interning tables. No mesh, no operation log.
#[derive(Debug)]
pub struct Model {
    // exact geometry (truth)
    /// **The truth, in the arena** — so a `Handle<Surface>` names what the surface *is*,
    /// not a realization of it. Total: a surface cannot enter without its truth, so there is no
    /// point-less surface.
    ///
    /// Private: a surface can only enter through
    /// [`Model::push_plane`]/[`Model::push_cylinder`], which state its truth —
    /// a surface **without** a record is unrepresentable from outside this crate. Read through
    /// [`Model::surface`]/[`Model::surface_cache`]/[`Model::surface_count`]; there is
    /// deliberately no whole-store iterator (the arena keeps superseded surfaces — consumers
    /// walk the live faces).
    surfaces: Store<Surface>,
    /// Per-surface f64 caches, index-parallel to `surfaces` — **cache, not truth**: the truth
    /// above decides the realization, and a refinement pass may discard and regenerate the lot.
    /// Filled eagerly by [`Model::push_plane_raw`]/[`Model::push_cylinder_raw`]; read through
    /// [`Model::surface_cache`].
    ///
    /// **Why this is a private `Vec` and not a second `Store`**: a `Store` is append-only and
    /// sealed, so nothing could ever rewrite a cache entry at a higher precision. The cache has
    /// to be writable to be a cache at all — `edge_cache` and its
    /// [`Model::rebuild_edge_cache`] set that precedent.
    surface_cache: Vec<SurfaceCache>,
    /// The three seeded world planes, in normal-axis order Z(XY)·X(YZ)·Y(ZX) — captured at
    /// [`Model::new`] so [`Model::seeded_plane`] needs no handle minting. Always length 3.
    world_planes: Vec<Handle<Surface>>,
    /// Per-edge curve caches, index-parallel to `edges` — **cache, not truth**: the
    /// carriers and endpoints decide the curve ([`Model::derive_edge_curve`], asking the pusher
    /// for what only a chain replay can realize — [`EdgeGiven`]), and
    /// [`Model::rebuild_edge_cache`] discards and regenerates the lot. Filled eagerly by
    /// [`Model::push_edge`]; read through [`Model::edge_cache`] (its curve piece
    /// [`Model::edge_curve`]). A raw `edges.push` without a
    /// cache entry desyncs the two — the accessor's debug_assert and validate's parallelism
    /// check watch for that.
    edge_cache: Vec<EdgeCache>,
    /// Per-vertex coordinate caches, index-parallel to `vertices` — the coordinate and what
    /// has been proven about it. Filled by [`Model::push_vertex`]; read through
    /// [`Model::vertex_cache`] or its coordinate piece [`Model::vertex_point`].
    vertex_cache: Vec<PointCache>,
    /// The motion-history forest: motion definitions named by moved surfaces. Not geometry — a
    /// definition store.
    ///
    /// **Interned** — private, so writing through [`Model::push_motion`] is enforced by the
    /// type, not by discipline. Read through [`Model::motion`].
    motions: Store<MotionNode>,
    /// Interning table for [`Model::push_motion`]: the handle already issued for a given
    /// `(motion, parent)`. Not iterated (a `HashMap`'s order must never reach a result).
    motion_ids: HashMap<MotionNode, Handle<MotionNode>>,
    /// **Each motion node's whole chain, folded** — index-parallel to `motions`, filled by
    /// [`Model::push_motion`] as the node is born (its parent's fold, then its own), so asking a
    /// chain what it amounts to costs one read at any depth. The fold is `None` where the chain
    /// holds a turn off the quarters, a frame with no fold of its own ([`Model::frame_fold`]), or a
    /// frame the fold's form cannot compose with what carries it ([`nacre_exact::ChainFold::then`]),
    /// and for every child after.
    ///
    /// A cache: derived from the nodes, never an interning key, and no node is made or merged for
    /// it. Read through `Model::chain_fold`.
    ///
    /// **Folded once, not walked per question** (measured): walking the chain at every question
    /// made 2,000 recorded quarter turns cost 6.7 s against 0.20 s, and a 4,200-turn irrational
    /// history 2.14 s against 1.44 s — the questions are asked per plane per transform, so a walk
    /// is quadratic in the history.
    chain_affines: Vec<Option<nacre_exact::ChainFold>>,
    /// **What pushers realized of an edge's truth, by carrier pair** ([`Edge::carrier_pair`]'s
    /// order) — every piece of [`EdgeGiven`] a pusher answered, kept so the next edge on the same
    /// two carriers reads it instead of realizing it again: the direction two planes meet in, the
    /// centre where a cylinder's axis crosses a plane, the tilt an oblique plane gives a rim. Read by
    /// the derivation after the world statements and before the pusher (`known_piece`, in
    /// [`Model::derive_edge_curve`]).
    ///
    /// A cache: each piece is a function of the two carriers' truths alone (correctly rounded, so
    /// whoever realized it, at whatever budget, wrote the same bits), and the truths are
    /// append-only, so an entry cannot go stale. Only realized pieces are kept. A piece's bound is
    /// half an ulp, or for a coordinate read as `+0.0` its interval's reach at the rung that
    /// decided — the same for every budget, since every budget climbs the same rungs from the
    /// bottom.
    ///
    /// **Measured**: a boolean re-mints every edge of its result, and a fold re-mints the
    /// accumulated body's edges each step — 45,888 edges with an unnamed plane over a fold of 80
    /// turned fins, on about a dozen new carrier pairs a step. Realizing each anew took the fold
    /// from 1.33 s to 1.94 s.
    given_by_pair: HashMap<[Handle<Surface>; 2], EdgeGiven>,
    /// **Two cylinders read together, by the order they are read in** — filled as an edge on
    /// their curve is pushed, so the next edge on the two does not read the curve again. A cache
    /// for the reason `given_by_pair` is one: it is a function of the two truths alone, and those
    /// are append-only. Read through `Model::pair_reading`.
    pair_readings: HashMap<[Handle<Surface>; 2], std::sync::Arc<model::PairReading>>,
    /// **The interning table** — the handle already issued for each [`SurfaceKey`]. The twin of
    /// [`Model::motion_ids`]; not iterated (a `HashMap`'s order must never reach a result). Its
    /// one writer is the private funnel every surface door calls (`intern`), and the key is
    /// [`Model::surface_key`]'s answer about the stated truth.
    ///
    /// **The witness is not in the key.** Faces of one plane share one witness —
    /// `plane_witness` reads it off the surface — and the judging table (`collect_planes`) winds
    /// it to *each* face's own outward normal, so it is not part of what makes two planes the
    /// same.
    interned: HashMap<SurfaceKey, Handle<Surface>>,
    // topology (references geometry by Handle only)
    vertices: Store<Vertex>,
    edges: Store<Edge>,
    faces: Store<Face>,
    shells: Store<Shell>,
    solids: Store<Solid>,
    /// The live solids — the "current model" (supersede semantics).
    /// Editing ops supersede topology by pushing new cells and updating this
    /// list; the old cells stay in the append-only arena but, unreferenced by
    /// any live solid, drop out of the reachable closure. Producers register
    /// through [`Model::push_solid`]; `validate`/`Adjacency`/`nacre-step`
    /// traverse [`Model::reachable`], not the whole store.
    live_solids: Vec<Handle<Solid>>,
    /// **A pure accelerator — the one thing here that is neither truth nor cache.**
    ///
    /// A vertex's coordinate is realized by folding its motion chain from its rational base, so a
    /// solid whose history is `n` deep pays `1 + 2 + … + n` to build: every generation re-walks the
    /// prefix the generation before it already walked. This table holds the high-precision value a
    /// chain reaches at one node, so the next motion can carry on from it instead of starting over.
    ///
    /// **The key is the definition** — `(base, leaf, prec)` — and everything else follows from
    /// that. The value is a pure function of the key, and motion nodes are interned append-only, so
    /// an entry **cannot go stale**: there is no invalidation rule to get wrong. A motion the
    /// statements absorbed moves the base, so it lands on a *different* key and simply misses; a
    /// motion that fixes its plane records no node; a world-stated triple has no leaf. All three
    /// "do not extend the prefix" cases fall out of the key rather than out of a test.
    ///
    /// **Empty is always correct.** Nothing here is needed for an answer — drop it, and the next
    /// realization folds from the base as it always did, to the same bits. That is what makes it
    /// safe to evict on a hit, and why `Model::clear_prefix_hp` owes no one an explanation.
    prefix_hp: HashMap<PrefixKey, PrefixValue>,
}

/// What a remembered prefix is filed under — the **definition**, never a vertex: the rational base,
/// the chain node it was folded to, and the precision it was folded at.
///
/// Spelled here rather than in `nacre-ops` because this is the table's own shape, and the reader
/// and the writer live in different crates. Two spellings of one key are two keys that drift.
#[doc(hidden)]
pub type PrefixKey = ([Rat; 3], Handle<MotionNode>, usize);

/// A remembered prefix: **how many chain nodes were folded to reach it**, and the point.
///
/// The count is not "how many motion nodes up". One `Motion::Frame` can expand into several
/// `MoveNode`s (`nacre_ops`'s `motion_chain` appends its plane's chain after it), so counting parent
/// steps would slice the wrong suffix the moment a frame is in the history — and a solid built on a
/// sketch frame and then moved has exactly that shape. The length is what the reader needs and what
/// the writer already knows, so it travels with the value.
#[doc(hidden)]
pub type PrefixValue = (usize, [HpBounded; 3]);

/// **What a cache knows about the value it holds** — one shape for every cache the kernel realizes
/// from a truth. The variant says what is known about `value`, never where it came from, and there
/// are only three things a cache can know: the value was realized from the truth, each number
/// rounded once, and `bound` proves how far each number sits from the truth's
/// ([`Cache::Realized`]); the cheap road stopped and a paid one can still answer
/// ([`Cache::Ceiling`]); no realization stands behind it ([`Cache::Unrealized`]).
///
/// The order is knowledge ([`CacheStanding`], [`Cache::standing`]), and a cache only moves up it.
/// A variant that knows no bound has no place for one, and the bound sits in one variant with the
/// value it bounds, so a value cannot be rewritten under a bound that spoke of another.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cache<V, B> {
    /// Realized from the truth: each number of the truth lies within that number of `value` ±
    /// the matching number of `bound`.
    Realized { value: V, bound: B },
    /// The cheap road stopped; a paid realization can still answer. Until one does, `value` is the
    /// producer's figure, in part or whole.
    Ceiling { value: V },
    /// No realization stands behind `value`: no road to it, or nobody asked.
    Unrealized { value: V },
}

impl<V, B> Cache<V, B> {
    /// The cached value, whichever of the three the cache knows about it.
    #[inline]
    pub fn value(&self) -> &V {
        match self {
            Cache::Realized { value, .. }
            | Cache::Ceiling { value }
            | Cache::Unrealized { value } => value,
        }
    }

    /// The proven bound, `None` unless the value was realized from the truth.
    #[inline]
    pub fn bound(&self) -> Option<&B> {
        match self {
            Cache::Realized { bound, .. } => Some(bound),
            Cache::Ceiling { .. } | Cache::Unrealized { .. } => None,
        }
    }

    /// The cache built from `value` and what the road to it came to: realized, `bound` bounds it.
    #[inline]
    #[doc(hidden)]
    pub fn known(value: V, road: Road<B>) -> Self {
        match road {
            Road::Realized(bound) => Cache::Realized { value, bound },
            Road::Ceiling => Cache::Ceiling { value },
            Road::Unrealized => Cache::Unrealized { value },
        }
    }

    /// What the cache knows of its value, without the value: its bound if realized.
    #[inline]
    pub fn road(&self) -> Road<B>
    where
        B: Copy,
    {
        match self {
            Cache::Realized { bound, .. } => Road::Realized(*bound),
            Cache::Ceiling { .. } => Road::Ceiling,
            Cache::Unrealized { .. } => Road::Unrealized,
        }
    }

    /// What the cache knows, as a tag.
    #[inline]
    pub fn standing(&self) -> CacheStanding {
        match self {
            Cache::Realized { .. } => CacheStanding::Realized,
            Cache::Ceiling { .. } => CacheStanding::Ceiling,
            Cache::Unrealized { .. } => CacheStanding::Unrealized,
        }
    }
}

/// One vertex's realized coordinate — a [`Cache`] beside the vertex store (index-parallel),
/// filled as the vertex is built, its bound per axis. What each variant knows of a coordinate:
///
/// - [`Cache::Realized`] — the coordinate was **realized from the definition** and rounded once
///   (`nacre::ops::realize_vertex`), so `bound` is a *proven* per-axis containment: the truth lies
///   within `value ± bound`. Every vertex an operation makes carries this unless the cheap road
///   declined.
/// - [`Cache::Ceiling`] — the cheap road **stopped**, and a road willing to pay more can still
///   answer. Two things stop it and they mean the same to a reader: the cheap road's precision
///   did not decide the coordinate, or the motion chain it would have to replay runs past its
///   cost cap (a chain whose fold answers is read at any depth). `nacre::ops::refine_caches` is
///   what lifts these.
/// - [`Cache::Unrealized`] — **no realization stands behind the coordinate**: the kernel has no road
///   to it (the realization declines by name), the definition names no point (three planes that
///   meet in none, two cylinders whose curve has no vertex at the rank — a producer's bug
///   `validate` reports). The figure is the construction's own,
///   and it states no bound to hold it to.
///
/// **There is no stored tolerance.** A residual is **not** a bound: it is one distance,
/// from the point to its carriers, and says nothing about how
/// far each coordinate sits from the truth — a near-degenerate crossing can be close to every
/// carrier and far from the exact corner. Nothing carries it: what a cache is for is saying what
/// has been **proven** about the coordinate.
///
/// Unlike [`EdgeCache`] there is no door that discards it and writes it again: a vertex is realized
/// when it is pushed, so the cache is the realization's memo from the start, and a rewrite would have
/// nothing to do — a `Realized` coordinate is what the definition answers again, and a `Ceiling` or
/// `Unrealized` one is the construction's figure, which only replaying the log produces again. What
/// can happen later is a **refinement** — `Ceiling` raised to `Realized` — which only ever makes a
/// coordinate more accurate.
// The cheap road's precision is the ladder's first two rungs; its cost cap is `nacre_ops`'s, on the
// chain the cache road would replay. A model pushed through the hidden test doors can also hold an
// `Unrealized` vertex nobody asked to realize (a hand-built fixture). The arrangement's self-touch
// sieve reads this bound too.
pub type PointCache = Cache<Point3, [Mag; 3]>;

/// **One edge's realized curve and what is known of it** — a **cache** beside the edge store
/// (index-parallel), derived from the edge's carriers and endpoints, read through
/// [`Model::edge_cache`]. One arm per kind of curve, each holding that kind's [`Cache`], so a
/// line's cache cannot carry an ellipse's bound. The derivation is its only writer.
///
/// `Realized` means what it means for a vertex and a surface: every number is a correct rounding
/// of the truth's, within its bound — a part read from a vertex's or a surface's cache brings that
/// cache's bound and standing, a part the truth answers is half an ulp. The curve knows what its
/// least-known part knows: a part only the caches' `f64` gave (a line's direction from its two
/// ends, a rim's centre from the caches' meet, a tilted rim's tilt from a plane cache's normal) has
/// no bound, and its standing says why — the cheap road stopped (`Ceiling`) or there is none
/// (`Unrealized`).
///
/// The geometry's own questions are [`Curve`]'s; ask them of [`EdgeCache::to_geom`].
// The cheap road is the pusher's.
#[derive(Clone, Debug, PartialEq)]
pub enum EdgeCache {
    /// A straight edge's cache: a point (its start vertex's) and a unit direction.
    Line { cache: LineCache },
    /// A rim's or an arc's cache: the circle or the tilted circle a plane meets a cylinder in.
    Ellipse { cache: EllipseCache },
    /// The cache of a stretch of the curve two cylinders share: the two realized cylinders, and
    /// which way the curve runs over them.
    PairArc { cache: Box<PairArcCache> },
}

impl EdgeCache {
    /// The realized line, or `None` for another curve.
    #[inline]
    pub fn line(&self) -> Option<&nacre_geom::Line> {
        match self {
            EdgeCache::Line { cache } => Some(cache.value()),
            EdgeCache::Ellipse { .. } | EdgeCache::PairArc { .. } => None,
        }
    }

    /// The realized ellipse, or `None` for another curve.
    #[inline]
    pub fn ellipse(&self) -> Option<&nacre_geom::Ellipse> {
        match self {
            EdgeCache::Ellipse { cache } => Some(cache.value()),
            EdgeCache::Line { .. } | EdgeCache::PairArc { .. } => None,
        }
    }

    /// What the cache knows about its curve ([`CacheStanding`]).
    #[inline]
    pub fn standing(&self) -> CacheStanding {
        match self {
            EdgeCache::Line { cache } => cache.standing(),
            EdgeCache::Ellipse { cache } => cache.standing(),
            EdgeCache::PairArc { cache } => cache.standing(),
        }
    }

    /// The realized curve as a [`Curve`].
    #[inline]
    pub fn to_geom(&self) -> Curve {
        match self {
            EdgeCache::Line { cache } => Curve::Line(*cache.value()),
            EdgeCache::Ellipse { cache } => Curve::Ellipse(*cache.value()),
            EdgeCache::PairArc { cache } => Curve::PairArc(Box::new(*cache.value())),
        }
    }

    /// **A point's distance from this curve, and how far it may be while the point is still on the
    /// true curve** — `(distance, allowance)` for `p` a point's realized cache and `beta` its
    /// per-axis bound, as [`SurfaceCache::distance_and_allowance`] reads a surface. A curve is
    /// read as the loci it lies on, each one-sided: a line as the round surface of radius `0`
    /// about it; a rim as the round surface of its radius about its axis through its centre and
    /// the plane through its centre it lies in — across the axis for a circle, along its plane
    /// normal ([`nacre_geom::Ellipse::plane_normal`]) for a tilted one; a stretch of two cylinders'
    /// curve as the two round surfaces — that a point is on the stretch and not elsewhere on their
    /// curve is exact ([`Model::edge_piece_stands`]). Of a curve's loci this
    /// gives the one whose distance is furthest past its allowance. A tilted rim whose plane normal
    /// cannot be bounded ([`tilted_normal`] is `None`) is read as its round surface alone. `None`
    /// unless the cache is realized.
    ///
    /// One-sided: `distance > allowance` proves the point's truth is not on this curve's truth.
    #[doc(hidden)]
    pub fn distance_and_allowance(&self, p: Point3, beta: &[Mag; 3]) -> Option<(f64, f64)> {
        match self {
            EdgeCache::Line {
                cache: Cache::Realized { value, bound },
            } => Some(axis_form(
                *value,
                0.0,
                [&bound.point, &bound.direction],
                Mag::ZERO,
                p,
                beta,
            )),
            EdgeCache::Ellipse {
                cache: Cache::Realized { value, bound },
            } => {
                let (centre, axis) = (value.center(), value.axis());
                let round = axis_form(
                    nacre_geom::Line::from_point_unit_direction(centre, axis),
                    value.radius(),
                    [&bound.centre, &bound.axis],
                    bound.radius,
                    p,
                    beta,
                );
                let (normal, nu) = match bound.tilt {
                    None => (axis, bound.axis),
                    Some(tilt) => match tilted_normal(value, bound, tilt) {
                        Some((normal, nu)) => (normal, [nu; 3]),
                        // No bound on the plane's normal: the round surface answers alone.
                        None => return Some(round),
                    },
                };
                let flat = plane_form(
                    nacre_geom::Plane::from_point_unit_normal(centre, normal),
                    &PlaneBound {
                        anchor: bound.centre,
                        normal: nu,
                    },
                    p,
                    beta,
                );
                Some(furthest_past([round, flat]))
            }
            EdgeCache::PairArc { cache } => {
                let bound = cache.bound()?;
                let cylinders = cache.value().cylinders();
                Some(furthest_past([0, 1].map(|i| {
                    let (c, b) = (cylinders[i], &bound.cylinders[i]);
                    axis_form(
                        c.axis(),
                        c.radius(),
                        [&b.origin, &b.axis],
                        b.radius,
                        p,
                        beta,
                    )
                })))
            }
            EdgeCache::Line { .. } | EdgeCache::Ellipse { .. } => None,
        }
    }
}

/// Of `(distance, allowance)` pairs, the one whose distance is furthest past its allowance. A pair
/// whose difference is NaN — both infinite, an overflowed reading — says nothing and loses to any
/// other: under `total_cmp` a positive NaN would beat every number.
fn furthest_past<const N: usize>(loci: [(f64, f64); N]) -> (f64, f64) {
    let past = |l: &(f64, f64)| {
        let k = l.0 - l.1;
        if k.is_nan() { f64::NEG_INFINITY } else { k }
    };
    loci.into_iter()
        .max_by(|a, b| past(a).total_cmp(&past(b)))
        .expect("a locus")
}

/// **A tilted rim's plane normal, and how far each component of it may be from the truth's** — the
/// curve's own [`nacre_geom::Ellipse::plane_normal`], the unit `m̂` along `n̂ = r̂·â − t̂₀û − t̂₁ŵ`
/// (`ŵ = â × û`), and one bound `ν` for every component.
///
/// The truth's `n = r·a − t₀u − t₁w` (its frame orthonormal) is the plane's normal scaled, with
/// `|n|² = r² + t₀² + t₁²`. Two steps, every upper bound rounding up (`Mag`) and every lower bound
/// down (`MagLo`):
/// - the curve's own rounding — `m̂` against `n̂/|n̂|` taken exactly on its `f64`s — is
///   [`nacre_geom::Ellipse::plane_normal_eps`], where the operations are;
/// - the numbers' distance from the truth's moves `n̂` by at most
///   `δᵢ = αᵢ(r̂ + ρ) + |âᵢ|ρ + υᵢ(|t̂₀| + τ₀) + |ûᵢ|τ₀ + ωᵢ(|t̂₁| + τ₁) + |ŵᵢ|τ₁` (`α`, `υ`, `ρ`, `τ` the
///   axis's, `ref_dir`'s, radius's and tilt's bounds; `ωᵢ = Σ α(|û| + υ) + |â|υ` over the binormal's
///   two products, and `|ŵᵢ| ≤ |âⱼûₖ| + |âₖûⱼ|`), so the unit normal by `2Σδ/|n|`
///   (`|x/|x| − y/|y|| ≤ 2|x − y|/|y|`), over the largest of the lower bounds `r̂ − ρ`, `|t̂₀| − τ₀`,
///   `|t̂₁| − τ₁` on `|n|`.
///
/// `None` for a circle, where the curve's own rounding is unbounded, or where none of the three
/// lower bounds is positive — the truth's normal may then be zero.
fn tilted_normal(
    e: &nacre_geom::Ellipse,
    b: &EllipseBound,
    tau: [Mag; 2],
) -> Option<(Vector3, Mag)> {
    let t = e.tilt()?;
    let rounding = e.plane_normal_eps();
    if !rounding.is_finite() {
        return None;
    }
    let (a, u, r) = (e.axis().as_array(), e.ref_dir().as_array(), e.radius());
    let (alpha, upsilon, rho) = (&b.axis, &b.ref_dir, b.radius);
    let both = |i: usize, f: &dyn Fn(usize, usize) -> Mag| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        f(j, k).plus(f(k, j))
    };
    let omega: [Mag; 3] = core::array::from_fn(|i| {
        both(i, &|x, y| {
            alpha[x]
                .times(Mag::of(u[y]).plus(upsilon[y]))
                .plus(Mag::of(a[x]).times(upsilon[y]))
        })
    });
    let w: [Mag; 3] = core::array::from_fn(|i| both(i, &|x, y| Mag::of(a[x] * u[y])));
    let delta = sum3(core::array::from_fn(|i| {
        alpha[i]
            .times(Mag::of(r).plus(rho))
            .plus(Mag::of(a[i]).times(rho))
            .plus(upsilon[i].times(Mag::of(t[0]).plus(tau[0])))
            .plus(Mag::of(u[i]).times(tau[0]))
            .plus(omega[i].times(Mag::of(t[1]).plus(tau[1])))
            .plus(w[i].times(tau[1]))
    }));
    let low = [
        MagLo::of(r).minus(rho),
        MagLo::of(t[0]).minus(tau[0]),
        MagLo::of(t[1]).minus(tau[1]),
    ]
    .into_iter()
    .flatten()
    .reduce(MagLo::max)?;
    Some((
        e.plane_normal(),
        delta.times(Mag::of(2.0)).over(low)?.plus(Mag::of(rounding)),
    ))
}

/// A straight edge's cache: the realized line, its bound when realized ([`LineBound`]).
pub type LineCache = Cache<nacre_geom::Line, LineBound>;

/// A rim's cache: the realized circle, tilted or not, its bound when realized ([`EllipseBound`]).
pub type EllipseCache = Cache<nacre_geom::Ellipse, EllipseBound>;

/// The cache of a stretch of two cylinders' curve, its bound when realized ([`PairArcBound`]).
pub type PairArcCache = Cache<nacre_geom::PairArc, PairArcBound>;

/// **How far each number a realized stretch is evaluated from sits from the truth's** — its two
/// cylinders' and its two ends'.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairArcBound {
    /// The cylinders' ([`CylinderBound`]), in the order
    /// [`nacre::geom::PairArc::cylinders`](nacre_geom::PairArc::cylinders) gives them.
    pub cylinders: [CylinderBound; 2],
    /// The ends', per axis — its vertices' bounds ([`PointCache`]).
    pub ends: [[Mag; 3]; 2],
}

/// **How far each number of a realized line cache sits from the truth's** — the truth's point lies
/// on the true line and its direction is a unit vector along it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LineBound {
    /// The point's, per axis — its start vertex's bound ([`PointCache`]).
    pub point: [Mag; 3],
    /// The unit direction's, per component.
    pub direction: [Mag; 3],
}

/// **How far each number of a realized rim cache sits from the truth's** — the truth's centre is
/// where the true axis meets the true plane, and the frame and radius are the cylinder's
/// ([`CylinderBound`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EllipseBound {
    /// The centre's, per axis.
    pub centre: [Mag; 3],
    /// The unit axis direction's, per component.
    pub axis: [Mag; 3],
    /// The unit `ref_dir`'s, per component.
    pub ref_dir: [Mag; 3],
    /// The radius's.
    pub radius: Mag,
    /// A tilted rim's tilt's, per component
    /// ([`nacre::geom::Ellipse::tilt`](nacre_geom::Ellipse::tilt)); `None` for a circle.
    pub tilt: Option<[Mag; 2]>,
}

/// **What a pusher realized of an edge's truth that this crate cannot** — asked of the pusher by
/// [`Model::derive_edge_curve`] (through [`Model::push_edge`] and [`Model::rebuild_edge_cache`]),
/// and only where this crate's own roads do not answer.
///
/// The curve's values are a function of the carriers' truths, and some of those truths are
/// carried by a motion chain that does not carry them to the rationals (a turn off the quarters, a
/// frame along an irrational axis length): reaching them
/// means replaying the chain at a precision, which is `nacre-ops`' work, not this crate's. So the
/// one who can realizes the value when asked — the plane cache's own arrangement (`push_plane`'s
/// `figure`, realized by the ops funnel). The derivation decides everything it can decide
/// itself first, so «the truth answers here» is spelled in this crate alone and a piece it answers
/// is never read from this.
#[derive(Clone, Copy, Debug, PartialEq)]
#[doc(hidden)]
pub struct EdgeGiven {
    /// The unit direction two planes meet in, for a line one of whose planes has no world name —
    /// the nearest `f64` of the truth's, unsigned, with its bound per component.
    pub direction: Road<([f64; 3], [Mag; 3])>,
    /// Where a cylinder's axis crosses a plane not along it — a rim's centre, the nearest `f64` of the
    /// truth's, with its bound per axis — for a cylinder without a world statement or a cap without
    /// a narrow world name.
    pub centre: Road<([f64; 3], [Mag; 3])>,
    /// The tilt a plane oblique to a cylinder's axis gives its circle — `[t₀, t₁]` as
    /// [`nacre_exact::rim_tilt_f64`] reads them, the nearest `f64`s of the truth's, with their
    /// bounds — for a cylinder without a world statement or a plane without a world name (a
    /// `Wide` name answers in the world, as it does not for `centre`).
    pub tilt: Road<([f64; 2], [Mag; 2])>,
}

impl EdgeGiven {
    /// Nothing given by this pusher: the derivation answers from what this crate can read — the
    /// truth's names and what earlier pushers gave for the same carrier pair — and where neither
    /// answers, from the caches, as `Unrealized` (nobody asked).
    pub const NONE: EdgeGiven = EdgeGiven {
        direction: Road::Unrealized,
        centre: Road::Unrealized,
        tilt: Road::Unrealized,
    };
}

/// One surface's cache — the f64 answer to what [`Model::surface`] states exactly, read through
/// [`Model::surface_cache`]. One arm per kind of surface, each holding that kind's [`Cache`] — its
/// realized geometry with what is known of it, the proven bound of each number when realized — and
/// for a plane its canonical name. The bound is its own kind's, so a plane's cache cannot carry a
/// cylinder's.
///
/// The geometry's own questions (`distance`, `normal_at`, …) are
/// [`nacre::geom::Surface`](nacre_geom::Surface)'s; ask them of [`SurfaceCache::to_geom`].
#[derive(Clone, Debug, PartialEq)]
pub enum SurfaceCache {
    /// A plane's cache.
    Plane {
        /// The plane realized — an anchor and a unit normal facing the way the truth's sense says
        /// — and what is known of it.
        cache: PlaneCache,
        /// The plane's canonical name — primitive integer coefficients with a fixed sign, the same
        /// for every statement of one plane ([`nacre::exact::PlaneName`](nacre_exact::PlaneName)),
        /// stated in the frame the plane's truth is written in (the world for an unmoved plane, the
        /// frame before its motion for a moved one). `None` for a plane through three vertices that
        /// no one frame places — vertices on parts moved differently.
        name: Option<nacre_exact::PlaneName>,
    },
    /// A cylinder's cache: a point and unit direction of its axis, a unit `ref_dir` across it, and
    /// its radius, and what is known of them.
    Cylinder { cache: CylinderCache },
}

impl SurfaceCache {
    /// The realized plane, or `None` for a cylinder.
    #[inline]
    pub fn plane(&self) -> Option<&nacre_geom::Plane> {
        match self {
            SurfaceCache::Plane { cache, .. } => Some(cache.value()),
            SurfaceCache::Cylinder { .. } => None,
        }
    }

    /// The realized cylinder, or `None` for a plane.
    #[inline]
    pub fn cylinder(&self) -> Option<&nacre_geom::Cylinder> {
        match self {
            SurfaceCache::Cylinder { cache } => Some(cache.value()),
            SurfaceCache::Plane { .. } => None,
        }
    }

    /// A plane's canonical name; `None` for a cylinder and for a plane that has none.
    #[inline]
    pub fn name(&self) -> Option<&nacre_exact::PlaneName> {
        match self {
            SurfaceCache::Plane { name, .. } => name.as_ref(),
            SurfaceCache::Cylinder { .. } => None,
        }
    }

    /// What the cache knows about its geometry ([`CacheStanding`]).
    #[inline]
    pub fn standing(&self) -> CacheStanding {
        match self {
            SurfaceCache::Plane { cache, .. } => cache.standing(),
            SurfaceCache::Cylinder { cache } => cache.standing(),
        }
    }

    /// **A point's distance from this cache, and how far it may be while the point is still on the
    /// true surface** — `(distance, allowance)` for `p` a point's realized cache and `beta` its
    /// per-axis bound ([`PointCache`]'s). `distance` is
    /// [`nacre::geom::Surface::distance`](nacre_geom::Surface::distance) on the cached numbers;
    /// `allowance` covers what this cache's bound ([`PlaneBound`], [`CylinderBound`]), `beta` and
    /// the distance's own `f64` rounding can account for, read as an `f64` no smaller than itself.
    /// `None` unless the cache is realized: an unrealized one states no bound.
    ///
    /// One-sided: `distance > allowance` proves the point's truth is not on this surface's truth.
    /// The converse proves nothing — the allowance can be up to about twice its exact sum. It
    /// scales with the coordinates and the cache's numbers, so it holds at any size.
    #[doc(hidden)]
    pub fn distance_and_allowance(&self, p: Point3, beta: &[Mag; 3]) -> Option<(f64, f64)> {
        match self {
            SurfaceCache::Plane {
                cache: Cache::Realized { value, bound },
                ..
            } => Some(plane_form(*value, bound, p, beta)),
            SurfaceCache::Cylinder {
                cache:
                    Cache::Realized {
                        value,
                        bound:
                            CylinderBound {
                                origin,
                                axis,
                                radius,
                                ..
                            },
                    },
            } => Some(axis_form(
                value.axis(),
                value.radius(),
                [origin, axis],
                *radius,
                p,
                beta,
            )),
            SurfaceCache::Plane { .. } | SurfaceCache::Cylinder { .. } => None,
        }
    }

    /// The realized geometry as a [`nacre::geom::Surface`](nacre_geom::Surface) — for its own
    /// questions (`distance`, `normal_at`, …) and for a consumer that takes any surface.
    #[inline]
    pub fn to_geom(&self) -> nacre_geom::Surface {
        match self {
            SurfaceCache::Plane { cache, .. } => nacre_geom::Surface::Plane(*cache.value()),
            SurfaceCache::Cylinder { cache } => nacre_geom::Surface::Cylinder(*cache.value()),
        }
    }

    /// **Replace the geometry and what is known of it, in place** — the writers that hold a
    /// realization or a derivation come through here, so a rewrite of the geometry cannot drop the
    /// plane's name: the name is not a parameter.
    ///
    /// # Panics
    ///
    /// If `cache` is not the kind of surface this cache is — a surface's cache keeps its kind, as
    /// its truth does.
    pub(crate) fn refigure(&mut self, cache: SurfaceKindCache) {
        match (self, cache) {
            (SurfaceCache::Plane { cache: slot, .. }, SurfaceKindCache::Plane(c)) => *slot = c,
            (SurfaceCache::Cylinder { cache: slot }, SurfaceKindCache::Cylinder(c)) => *slot = c,
            (slot, cache) => panic!("a surface's cache keeps its kind: {slot:?} <- {cache:?}"),
        }
    }
}

/// **The plane form** — a point's distance from a realized plane and how far it may be while the
/// point's truth lies on the plane's truth: `(distance, allowance)` for `p` within `beta` of its
/// truth, the plane's anchor and unit normal within `bound` of theirs. The one spelling of that
/// allowance — a plane's cache and a curve's plane read it.
///
/// The plane reads `n̂·(p̂ − ô)`, which is `0` on the truth (`n·(p − o)`, its anchor on the plane):
/// the difference is `n̂·((p̂ − p) − (ô − o)) + (n̂ − n)·(p − o)`, at most
/// `Σ(|n̂ᵢ| + νᵢ)(βᵢ + ωᵢ) + Σνᵢ(|p̂ᵢ| + |ôᵢ|)` — `ω` the anchor's bound, `ν` the normal's. Every sum
/// rounds up (`Mag`); the `f64` distance's own rounding ([`nacre_geom::Plane::distance_eps`]) is
/// added last, and the whole read as an `f64` no smaller than itself. One-sided: `distance >
/// allowance` proves the truths apart, and the allowance can be up to about twice its exact sum.
fn plane_form(
    plane: nacre_geom::Plane,
    bound: &PlaneBound,
    p: Point3,
    beta: &[Mag; 3],
) -> (f64, f64) {
    let PlaneBound { anchor, normal } = bound;
    let (n, o, c) = (
        plane.normal().as_array(),
        plane.origin().as_array(),
        p.as_array(),
    );
    let terms = sum3(core::array::from_fn(|i| {
        Mag::of(n[i])
            .plus(normal[i])
            .times(beta[i].plus(anchor[i]))
            .plus(normal[i].times(Mag::of(c[i]).plus(Mag::of(o[i]))))
    }));
    let allowance = terms.plus(Mag::of(plane.distance_eps(p))).upper_f64();
    (plane.distance(p), allowance)
}

/// **The axis form** — a point's distance from the round surface of `radius` about a realized line,
/// `||(p̂ − â) × d̂| − r̂|`, and how far it may be while the point's truth lies at the true radius from
/// the true line: `(distance, allowance)` for `p` within `beta` of its truth, the line's point and
/// unit direction within `bound`'s `[point, direction]` of theirs, the radius within `radius_bound`.
/// A cylinder's cache reads it, and a curve's line at radius `0`.
///
/// `|(p − a) × d|` is the radius on the truth (its unit direction `d`, its point `a` on the line):
/// the cross products differ by `((p̂ − â) − (p − a)) × d̂ + (p − a) × (d̂ − d)`, at most
/// `Σ(βᵢ + αᵢ)·‖d̂‖₁ + (‖p̂‖₁ + ‖â‖₁ + Σ(βᵢ + αᵢ))·Σνᵢ`, and the radii by `ρ` — `α`, `ν`, `ρ` the
/// point's, direction's and radius's bounds. Every sum rounds up (`Mag`); the `f64` distance's own
/// rounding ([`nacre_geom::Line::offset_distance_eps`]) is added last. One-sided, as
/// [`plane_form`].
fn axis_form(
    line: nacre_geom::Line,
    radius: f64,
    bound: [&[Mag; 3]; 2],
    radius_bound: Mag,
    p: Point3,
    beta: &[Mag; 3],
) -> (f64, f64) {
    let [origin, axis] = bound;
    let abs1 = |v: [f64; 3]| sum3(v.map(Mag::of));
    let (a, d, c) = (
        line.origin().as_array(),
        line.direction().as_array(),
        p.as_array(),
    );
    let moved = sum3(core::array::from_fn(|i| beta[i].plus(origin[i])));
    let terms = moved
        .times(abs1(d))
        .plus(abs1(c).plus(abs1(a)).plus(moved).times(sum3(*axis)))
        .plus(radius_bound);
    let allowance = terms
        .plus(Mag::of(line.offset_distance_eps(p, radius)))
        .upper_f64();
    ((line.distance(p) - radius).abs(), allowance)
}

/// A sum of three bounds, rounded up.
fn sum3(v: [Mag; 3]) -> Mag {
    v[0].plus(v[1]).plus(v[2])
}

/// **One kind of surface's [`Cache`], without a plane's name** — what a writer of the surface cache
/// hands over ([`Model::refine_surface_cache`]): the name is the truth's and stays where it is.
#[derive(Clone, Copy, Debug, PartialEq)]
#[doc(hidden)]
pub enum SurfaceKindCache {
    Plane(PlaneCache),
    Cylinder(CylinderCache),
}

impl SurfaceKindCache {
    /// The geometry, as [`SurfaceCache::to_geom`] reads it.
    #[inline]
    pub fn to_geom(&self) -> nacre_geom::Surface {
        match self {
            SurfaceKindCache::Plane(c) => nacre_geom::Surface::Plane(*c.value()),
            SurfaceKindCache::Cylinder(c) => nacre_geom::Surface::Cylinder(*c.value()),
        }
    }

    /// What is known of the geometry ([`CacheStanding`]).
    #[inline]
    pub fn standing(&self) -> CacheStanding {
        match self {
            SurfaceKindCache::Plane(c) => c.standing(),
            SurfaceKindCache::Cylinder(c) => c.standing(),
        }
    }
}

/// A plane's cache: the realized plane, its bound when realized ([`PlaneBound`]).
pub type PlaneCache = Cache<nacre_geom::Plane, PlaneBound>;

/// A cylinder's cache: the realized cylinder, its bound when realized ([`CylinderBound`]).
pub type CylinderCache = Cache<nacre_geom::Cylinder, CylinderBound>;

/// **How far each number of a realized plane cache sits from the truth's** — a proven bound per
/// component, the plane's twin of [`PointCache`]'s per-axis bound. The truth's anchor lies on the
/// true plane, and its normal is a unit vector.
///
/// Each number is a correct rounding of the truth's, so its bound is at least half an ulp of it,
/// and more where the truth is too near `0` to round and reads `+0.0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlaneBound {
    /// The anchor point's, per axis.
    pub anchor: [Mag; 3],
    /// The unit normal's, per component.
    pub normal: [Mag; 3],
}

/// **How far each number of a realized cylinder cache sits from the truth's** — as
/// [`PlaneBound`]. The truth's origin lies on the true axis, and its axis and `ref_dir` are unit
/// vectors. No distance from the surface depends on the `ref_dir`; a tilted rim's does, since its
/// curve is parameterized from it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylinderBound {
    /// The axis point's, per axis.
    pub origin: [Mag; 3],
    /// The unit axis direction's, per component.
    pub axis: [Mag; 3],
    /// The unit `ref_dir`'s, per component.
    pub ref_dir: [Mag; 3],
    /// The radius's.
    pub radius: Mag,
}

/// **What a cache knows, as a tag** — [`Cache`]'s three variants without their value and bound
/// ([`Cache::standing`]). A surface's is read through [`Model::surface_cache_standing`].
///
/// The order is knowledge, and a cache only moves up it (`nacre::ops::refine_caches`). For a
/// surface: `Unrealized` — nothing has realized it, the construction's own figure stands (no
/// realization was asked, or there is none: a chain that cannot be read); `Ceiling` — the cheap
/// road stopped (a history deeper than its cost cap, or undecided at its precision) and a paid
/// realization can still answer, so part or all of it is the figure; `Realized` — every part is
/// a correct rounding of the truth's, within its proven bound.
// The figure is the pusher's; the cheap road's precision is its two rungs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum CacheStanding {
    Unrealized,
    Ceiling,
    Realized,
}

/// **What a road to the truth came to** — a realized value, or why there is none, in the words of
/// [`CacheStanding`]: `Ceiling` — the road stopped (a history past the cheap budget's cost cap, or
/// its precision did not decide) and a paid realization can still answer; `Unrealized` — there is
/// no road to it, or nobody asked. The answer a cache's part is built from, before it is a
/// [`Cache`].
// The cheap budget's precision is its rungs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Road<T> {
    Realized(T),
    Ceiling,
    Unrealized,
}

impl<T> Road<T> {
    /// A road that answers or stops: `None` is `Ceiling`.
    #[inline]
    #[doc(hidden)]
    pub fn from_stopped(v: Option<T>) -> Self {
        v.map_or(Road::Ceiling, Road::Realized)
    }

    /// Its tag.
    #[inline]
    pub fn standing(&self) -> CacheStanding {
        match self {
            Road::Realized(_) => CacheStanding::Realized,
            Road::Ceiling => CacheStanding::Ceiling,
            Road::Unrealized => CacheStanding::Unrealized,
        }
    }

    /// The realized value mapped; a road that did not answer keeps its reason.
    #[inline]
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Road<U> {
        match self {
            Road::Realized(v) => Road::Realized(f(v)),
            Road::Ceiling => Road::Ceiling,
            Road::Unrealized => Road::Unrealized,
        }
    }

    /// **Two roads as one** — realized where both are, else the weaker reason (`Unrealized` before
    /// `Ceiling`): a value built from parts knows what its least-known part does.
    #[inline]
    pub fn and<U>(self, other: Road<U>) -> Road<(T, U)> {
        match (self, other) {
            (Road::Realized(a), Road::Realized(b)) => Road::Realized((a, b)),
            (Road::Unrealized, _) | (_, Road::Unrealized) => Road::Unrealized,
            _ => Road::Ceiling,
        }
    }

    /// The realized value, `None` for a road that did not answer.
    #[inline]
    pub fn realized(self) -> Option<T> {
        match self {
            Road::Realized(v) => Some(v),
            Road::Ceiling | Road::Unrealized => None,
        }
    }
}

/// The handles reachable from a model's live solids — the live model ([`Model::reachable`]) — or
/// from the solids a caller names ([`Model::reachable_from`]).
///
/// It holds vertices, edges, faces and shells; surfaces and curves are not tracked.
// Only the sets consumers need: `validate`'s Euler counts vertices/edges/faces/shells, loop and
// incidence walks read faces/edges, and the refine door and the mesher walk the cells of the
// solids they are given. Surfaces and curves are left out because the face operations never
// orphan a *used* one, and the three seeded world planes are deliberately face-less — traversal through
// definitions (world planes, datum references) is not built.
#[derive(Debug, Default)]
pub struct Reachable {
    pub vertices: HashSet<Handle<Vertex>>,
    pub edges: HashSet<Handle<Edge>>,
    pub faces: HashSet<Handle<Face>>,
    pub shells: HashSet<Handle<Shell>>,
}

/// Whether a handle indexes inside its store (guards the reachable traversal
/// against dangling/out-of-range handles).
#[inline]
fn in_bounds<T>(h: Handle<T>, store: &Store<T>) -> bool {
    (h.index() as usize) < store.len()
}

impl Loop {
    /// This loop with its winding reversed: half-edges in reverse order, each traversed the
    /// opposite way. Both parts matter — reversing the *order* flips the normal the winding
    /// implies, and flipping each `forward` keeps every edge used once in each direction, so two
    /// faces that share an edge stay opposed when both are reversed (still a valid 2-manifold).
    ///
    /// Two callers want it for opposite reasons. `Model::reversed_shell` (a `test-util` door)
    /// pairs it with an
    /// [`Orientation`] toggle to turn a boundary inward (a cavity). A **reflection** pairs it with
    /// nothing: mirroring negates the normal a winding implies, so rewinding restores it and the
    /// orientation flag stays as it was.
    #[doc(hidden)]
    pub fn reversed(&self) -> Loop {
        Loop {
            half_edges: self
                .half_edges
                .iter()
                .rev()
                .map(|he| HalfEdge {
                    edge: he.edge,
                    forward: !he.forward,
                })
                .collect(),
        }
    }
}

/// `Default` is [`Model::new`] — **seeded**. A derived `Default` would hand out an *empty* model —
/// one without the world planes: a public back door to the state the
/// seeding exists to remove. There is deliberately no unseeded constructor.
impl Default for Model {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
#[path = "tests/lib.rs"]
mod tests;
