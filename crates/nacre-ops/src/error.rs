//! What a refused boolean says: [`BoolError`], the reason, where the guard was looking, and
//! the one funnel ([`reject`] / [`reject_at`]) every guard raises through.

use super::*;
// The rule behind the honest reject: overview, the boolean strategy.
/// Why a boolean could not be computed. Input outside the kernel's coverage is refused rather than
/// answered with a plausibly wrong solid. Exhaustive on purpose: new failure modes become
/// [`RejectReason`] variants, not new variants here, so a consumer can handle this enum completely
/// and still not be broken by growth.
///
/// `Eq` is deliberately absent: [`RejectWhere`] carries `f64` coordinates, whose equality is not an
/// equivalence ([`Point3`]'s own rule). Compare rejects by projecting `reason` out — never by
/// comparing whole errors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BoolError {
    // The reason also travels in the value so the site that returned is the site that is
    // reported (guards that are raised and then swallowed by an alternative path cannot be
    // mistaken for the surfaced one).
    //
    // Not `Unsupported`: that name would assert every reject is a coverage limit, which is false
    // for two of the three `RejectClass`es — `Impossible` (no valid solid exists for this input)
    // and `SuspectedDefect` (ours, not the caller's).
    //
    // The engine declined to answer, and `RejectReason` names *which* guard spoke.
    /// The boolean was refused, and [`RejectReason`] says why.
    ///
    /// `at` is where the kernel found the problem — a witness for diagnostics ([`RejectWhere`]),
    /// `None` when the check that refused had no position to give. Most reasons never carry one,
    /// and a reason raised by several checks may carry one from some of them only.
    ///
    /// The variant states what happened; *what kind* of answer it is lives in
    /// [`RejectReason::class`].
    Rejected {
        reason: RejectReason,
        at: Option<RejectWhere>,
    },
    /// An input solid handle is not in [`Model::live_solids`].
    InputNotLive,
}

// The reason's categorical vocabulary is the census key, the thing tests name.
//
// There is no face variant: a reason that needs a face as its witness opens one here.
//
// A witness, not a census: one entity for a reject with several. The coordinates are a diagnostic
// realization, cache-grade, realized at the raise site.
/// Where a reject was looking — the location payload that rides **beside** the reason in
/// [`BoolError::Rejected`], for a consumer that wants to point at the failure (a viewer drawing a
/// marker), never inside [`RejectReason`] itself: the reason is categorical vocabulary, and a
/// coordinate is a measurement.
///
/// Two rules about what these values are:
/// - **One witness, not a list.** A reject with several offending entities carries one, chosen
///   deterministically (the minimum by the entity's own order), so identical inputs yield identical
///   errors in every build.
/// - **A rounded diagnostic position.** The coordinates are rounded `f64` world positions. Draw
///   with them, report them — never judge with them, and never compare them with `==` (use a
///   distance against a tolerance; this type has no `Eq` for the same reason [`Point3`] has none).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RejectWhere {
    /// A single point — e.g. the pinch vertex of a non-manifold result.
    Point(Point3),
    /// A segment between two points — e.g. the edge along which a result touches itself.
    Segment([Point3; 2]),
}

/// What kind of answer a rejection is — **the API a consumer should branch on**.
///
/// [`RejectReason`]'s variant names are engine vocabulary (plane triples, seam runs, ring
/// naming); they are stable identifiers for logs and bug reports, not something an
/// application author should have to understand. This classification is knowledge only the
/// kernel has, so it is exposed rather than left for every consumer to guess at.
///
/// Exhaustive on purpose — a consumer switching on it should be forced to decide about every
/// class, and the taxonomy is meant to stay this small (the reasons grow, not the classes).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RejectClass {
    // (The 45° fold is not an example of a `NotSupported` that later earns a precise rejection:
    // the whole-result judgement gives it its `Impossible` truth, `SelfTouchingResult`.)
    //
    // Not `NotSupportedYet`: a "Yet" reads as a prediction that support is coming, and a
    // deliberate refusal is not an unfinished feature. The name states the present fact.
    /// **The kernel's current coverage ends here** — a fact about the kernel, and nothing is
    /// judged about the input itself. Epistemically the same input *may* succeed once coverage
    /// grows (the kernel cannot rule it out from where this class is assigned), but that is
    /// a possibility, not a promise: some members will only ever earn a more precise rejection.
    NotSupported,
    /// No valid solid exists for this input: the operands are not valid 2-manifolds, or the
    /// requested combination pinches. A statement of fact, not advice
    /// ([`RejectReason::SelfTouchingResult`]'s doc says why).
    Impossible,
    // Tighten the provisional classification once the reason census says which are reachable.
    //
    // An engine invariant broke: the arrangement built something malformed, or a backstop that
    // should be unreachable spoke.
    /// The kernel's own consistency check failed: it built something malformed, or a check no input
    /// should reach refused. Reported rather than returned, and worth a bug report. Say "could not
    /// produce a valid result", not "your fault".
    ///
    /// The class of a reason no known input raises may still change.
    SuspectedDefect,
}

// Named so a guard and the test that asserts it share one identifier — a renamed reason then
// cannot silently drift out of a test's expectation. One label over several makes a reject name
// a dead end — it says the engine is unhappy without saying about what, and the census, which
// keys on the name, cannot tell two causes apart.
//
// Each name is one question.
/// Why a boolean was refused — the reason in [`BoolError::Rejected`].
///
/// `#[non_exhaustive]`: reasons are added and refined as coverage grows, so match with a wildcard
/// arm and branch on [`Self::class`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RejectReason {
    // An operand is read here through its plane table and its seam neighbours. Unfired across
    // the suite.
    /// An **operand** has an edge used by other than two face loops, so it is not a valid
    /// 2-manifold. `validate` calls this `NonManifoldEdge` too, and every shell the operations
    /// build is manifold — but `boolean` never runs `validate` on its inputs, so a direct caller could
    /// still hand one in. Raised only where an operand is read; the *result*-side closure check
    /// is [`Self::OpenResultShell`], which is a different situation.
    NonManifoldEdge,
    // The smallest example is `tests/probes/contact_separates.rs`. The grid proptest scores the
    // sampled boxes against inclusion-exclusion instead of skipping them.
    //
    // Handles are minted per output solid, so two bodies' contact along a line is two edges of two
    // uses each and there is nothing here to count. Two sampled boxes sharing exactly an edge are
    // not this: those are answers.
    /// One result solid uses an edge **more than twice**: its own surface meets itself along that
    /// line, so it would pinch there and no 2-manifold solid contains it. The edge twin of
    /// [`Self::NonManifoldVertex`].
    ///
    /// **It is about one solid, not two.** Two bodies that meet along a line are two bodies and
    /// come back as such, each with its own edge there. What is left is the case where the material
    /// **runs around** the contact: cut the pinch and one piece remains, so no pair of solids
    /// exists to hand back and the reject is `Impossible`. A square block with two square voids
    /// meeting along a line is the smallest example.
    NonManifoldResultEdge,
    // A curved contact splits nothing where the material does not part along it, so there is no
    // edge to count and no vertex to link — the topology sees a perfectly ordinary solid — and it
    // is caught instead by asking what the material near the line is: four regions (the lens inside
    // the cylinder, a wedge on each side of it, the far half-space), the lens and the far side each
    // beside both wedges and no other two beside each other, so the kept ones fall apart exactly
    // when they are the two wedges alone or the lens and the far side alone — and the pieces land
    // in one body. See `assembly::tangency_reject`. The second is *not* a defect on its own; under
    // the first the line is an edge wherever the arrangement can draw it (`WorkingCyl::parting`),
    // and the verdict asks only where it is not.
    //
    // Measured: on a tangent `Cut` the count alone returns `Ok` with `validate` clean and every
    // net silent, which is why the curved witness has a rule of its own. Both stay because each
    // states a different proposition about one solid's surface: a touch with no edge of the two
    // sides' own on it here, an edge used more than twice there.
    //
    // Suggesting a nudge would be guessing at the author's intent, and `crate::BoolReport` already
    // writes the rule this follows: a diagnosis, not a prompt.
    /// **The result's own surface touches itself.** An embedded boundary cannot do that — two
    /// pieces of it would occupy the same points — so what came back is not a solid, however
    /// plausible its volume.
    ///
    /// **One proposition: the solid's boundary lies on a face of that same solid that it does not
    /// bound.** An edge or a vertex of the solid meets the closed region — inside or on its boundary
    /// — of one of the solid's own faces, a plane face or a cylinder's side face (a wedge's apex
    /// edge along the solid's own bore wall, a corner pressed onto a far wall); or, with no edge
    /// at all, a **cylinder's side face touches another of the solid's own faces along a
    /// line**, a plane face or another cylinder's side. Two bodies touching along a line are two valid
    /// solids, and the kernel returns them.
    ///
    /// Some touches carry names of their own. Where an edge runs across a plane face from one side
    /// of its boundary to the other, the face is cut along it; where a side face touches a flat wall
    /// or another side face along a line and what is kept beside it is the two wedges between them,
    /// both faces are cut along it. The touch is then an edge the solid uses four times:
    /// [`Self::NonManifoldResultEdge`], whose proposition ("uses an edge more than twice") is
    /// **false** here. A vertex resting on a cylinder's rim becomes a vertex of
    /// both faces there, a pinch: [`Self::NonManifoldVertex`]. A face whose own boundary meets
    /// itself is [`Self::FaceBoundsMeet`]. All but the last are `Impossible`.
    ///
    /// What produces it is two surfaces of the model meeting exactly, leaving no thickness between
    /// them where they meet — a wall of material, or a gap, of zero width: a pocket whose wedge tip
    /// lands on the far wall, a boss flush with a neighbouring face. Parasolid refuses the same bodies (`PK_FACE_state_bad_face_face_c`);
    /// other kernels name the condition "zero thickness geometry".
    ///
    /// **This says what is wrong, not what to do about it.** Which coincidence was unintended — and
    /// whether the answer is a different dimension, a different operation, or two bodies instead of
    /// one — is the author's design intent, which the kernel cannot see, so it suggests no fix.
    SelfTouchingResult,
    // An edge used once is a dangling edge: the assembly dropped a face.
    /// A shell of the result is not closed: an edge used **once**, or an edge whose two uses fall
    /// in **two shells** of one solid, one closed boundary split between them. Unlike
    /// [`Self::NonManifoldResultEdge`] this says nothing bad about the input: it is ours to fix.
    OpenResultShell,
    /// A face of the result has a boundary that meets itself somewhere it may not: two of
    /// its edges cross, touch, or overlap away from a vertex they share, one of its vertices sits
    /// inside another of its edges, two of its loops pass one vertex, or a loop passing a vertex
    /// more than once crosses itself there or leaves the face in pieces meeting only there. A face is one connected region
    /// whose boundary meets itself only where one loop passes a vertex more than once. Like
    /// [`Self::OpenResultShell`] this says nothing bad about the input: it is ours to fix. The
    /// witness, when there is one, is the vertex or the edge where it was found.
    FaceBoundsMeet,
    // The assembly stated one surface pair and the faces kept another. A shipped check, because ops
    // cannot lean on `validate` and a release build would otherwise return that solid. No boolean
    // in the suite fires it; a planted edge does.
    //
    // It is `validate`'s `EdgeCarrierMismatch`, the half `Self::CoplanarMerge` does not ask (that
    // one is a plane stated twice). The carriers are stated, never derived.
    /// A result edge's **stated** surfaces are not the surfaces of the two faces that use it — or,
    /// where both faces lie on one surface, do not include it — what `validate` reports as
    /// `EdgeCarrierMismatch`. The edge's curve is derived from those
    /// surfaces, so the solid would be a closed, valid-looking shell with a wrong curve; the
    /// boolean refuses it.
    EdgeCarrierMismatch,
    // ---- the arrangement's own consistency checks ----
    //
    // In the alias rounds, a tie between two roots of one pair, which are two points, or an edge's
    // two ends at one place; after them, two names of one point the lateral chart meets.
    //
    // A road keys points by name, and with two names for one point the arrangement holds an edge
    // with no direction.
    /// **Two names came out at one place, and the kernel cannot hold them as one** — for example
    /// one point reached under two different names, two points it could not tell apart, or one
    /// stretch of a line named twice. Where both names of a point are three planes, a fourth plane
    /// passes through it — the limit [`Self::FourPlane`] names, met at a different step. Also an
    /// edge whose two ends are at one place, which has no direction.
    CoincidentNodes,
    /// **The names of a boundary's corners or crossings are inconsistent where the boolean reads
    /// them** — for example, a corner has no third plane, a corner is named by planes where a
    /// cylinder is expected or the reverse, the planes of a corner do not cross the line it lies on
    /// (an edge's own line, a ruling), a crossing counted along a line is not one the boundary's
    /// own curve has, or a face's boundary is of a kind that face cannot have.
    RingNaming,
    // Such a ring has no winding to read.
    /// A boundary the kernel built has too few edges to enclose anything — fewer than three when
    /// all are straight, or a single arc that does not close on itself — so it bounds nothing.
    DegenerateRing,
    // * `combinatorics::loop_winding` — every passage of the ring through its extreme node is an
    //   antenna (out and back along one carrier), so the region has no side there to read the
    //   winding from. The half-cylinder family of `tests/coverage/edge_on_a_ruling.rs` meets it (a
    //   wall ending on the flat's edge, inside `A`'s span and past its top).
    // * The assembly's vertex naming — a node that is a corner of one body and a straight run of
    //   the other. No fixture: with the naming scoped per solid, its one known subject (two
    //   overlapping unit boxes, one turned 60° about Z) does not reach it, and the sweep over that
    //   family — three axes, seventeen angles, four overlaps, all three kinds, 612 booleans —
    //   declines nowhere. The check stays wired, as `Self::DegenerateWitness`'s does.
    /// **A boundary corner with no side**: the edges meeting there run along one line, so the
    /// boundary has no left or right at it.
    StraightAngle,
    // At an arrangement vertex their lines are then identical (parallel plus a shared point), which
    // upstream is supposed to have already resolved: `merge_coincident` folds an edge traced twice, and `Aliases` folds two
    // walls that carry one line. Reaching here means one of those did not, and the honest answer is
    // that this arrangement cannot be ordered rather than an order picked arbitrarily — the
    // ordering feeds `next`, so a guess there is a wrong face, silently.
    //
    // The face walk is built from exactly the cyclic order around an arrangement vertex, and the
    // component join reads its pairs off a result curve's cyclic order.
    /// **The order of the edges leaving one vertex could not be decided** — and the faces of the
    /// result are found from that order. For example two edges leave at the same angle with
    /// nothing to tell them apart (two arcs of one circle leaving together). The same is said of
    /// the faces round one curve of the result when two of them leave it along one direction.
    ///
    /// A line and an arc **tangent** at the vertex are not this: leaving opposite ways they are a
    /// half turn apart (a fillet's smooth corner), and leaving the same way the arc's bending
    /// orders them.
    UnorderedEdges,
    /// **Two facts one solid gives about one edge disagree**: the solid both touching the edge and
    /// crossing it, two of its faces lying on the boolean's plane claiming opposite sides of it,
    /// the solid crossing it twice, or more than two of its faces touching it. Whichever is right, nothing on that edge says
    /// which.
    EdgeOccupancyConflict,
    // A lateral face with a hole marks a class over an *arc*, and `split_circles` feeds both ends
    // of every such extent into the split — so a partial contribution forces its own cut and this
    // cannot arise. It is checked where a whole-circle mask would otherwise be built from a partial
    // trace, because that mask is wrong in silence: the arc inside the hole would flip the bits of
    // a face that is not there.
    /// **A circle that an operand face meets over only part of its turn was not split at the ends
    /// of that part.**
    PartialCircleUncut,
    // Two things must hold and both are checked: exactly one outer boundary per component, and `V −
    // E + F = 2C` — the Euler relation the walk's own cell count must satisfy.
    //
    // The second is not a stricter reading of the first. A walk can attach the wrong edges to the
    // right number of contours: measured, one wrong sign in the arc turn merged four cells into one
    // eight-half-edge orbit and the contour count accepted it.
    /// **The boundaries on one of the boolean's planes could not be assembled into regions**,
    /// walked either way round.
    RingOrientation,
    // Crossings of a closed curve with a line come in pairs, so the alternation
    // `segment_meets_face` reads along that line — outside, inside, outside — has no consistent
    // end.
    //
    // Raised rather than assumed away: the leftover would otherwise be read as "outside", and this
    // judge's whole job is to notice a contact, so a wrong "outside" is a body whose surface meets
    // itself shipped in silence.
    /// **A closed boundary met a line an odd number of times.**
    ///
    /// The boundaries are the kernel's own, and nothing a user writes can make a closed one odd.
    RingParity,
    // Labels spread across shared edges, and a component sharing none is bridged by its nesting
    // host instead — so this says the host was not found, and the cell has no side.
    /// **A region the inside/outside classification never reached.**
    UnreachedCell,
    // On a plane class the flip relation does not hold across the whole complex; on a cylinder's
    // chart, where a cell's chamber is read off its four sides rather than propagated, two sides
    // that speak say different things (`cyl_chart::emit_lateral`). Round a curve of the result,
    // two neighbouring faces whose material sides do not alternate say it of the faces' flips
    // (`assembly::face_components`).
    /// **The inside/outside classification disagrees with itself**: a region reached two ways got
    /// two answers, or the faces round a curve of the result do not alternate between material and
    /// empty. The classification is the kernel's own.
    LabelConflict,
    // A consumer must not read "no segments" as "the plane misses the solid".
    //
    // A class can decline several faces; this names the first. The full list is the audit's
    // business, not the error's. A synthetic face is the cap a half-space clip puts on an operand.
    /// The kernel could not read one operand face where the boolean needs it — on one of the planes
    /// it works on, or along a cylinder side face's axis — so it cannot conclude. `kind` says what
    /// failed and `face` is that operand face (an *input* face: a rejected boolean restores the
    /// live set, so the handle stays valid). No boolean produces `None`: it is kept for a face the
    /// kernel would add to an operand itself, which would have no handle to give.
    ///
    /// When several faces fail, this names the first.
    TraceDeclined {
        kind: DeclineKind,
        face: Option<Handle<Face>>,
    },
    // Cavity ownership is otherwise decided exactly by `combinatorics::point_in_component`
    // containment.
    /// A surviving cavity that no material component contains, or that several contain with none
    /// of them inside all the others — geometrically impossible for a valid boolean result (a void
    /// belongs to the innermost piece around it). A defensive backstop.
    CavityNoOwner,
    // It has no firing test. Material or void is read from nesting depth, not from orientation.
    /// No result component counts as material: each lies inside an odd number of the others, so
    /// none encloses material. Geometrically impossible for a real solid result; a defensive
    /// backstop.
    NoOutwardShell,
    // Rotation-independent. Checked post-assembly in `arrangement::boolean`, per solid.
    /// The assembled result has an **odd Euler characteristic** (`V − E + F − L_i`), which no
    /// closed 2-manifold can have (it must equal the even `2(S − G)`) — so the kernel built a
    /// malformed solid (a dropped face, for example) and the boolean refuses rather than return it.
    /// A pinch is [`Self::NonManifoldVertex`].
    EulerParity,
    // Rotation-independent; checked per solid post-assembly via `nacre_topo::nonmanifold_vertices`.
    //
    // This reason, rather than the incidental `EulerParity`, which also misses an even number of
    // pinches.
    /// One result solid has a **non-manifold vertex** — a "pinch" where two or more of its
    /// face-fans meet at one point (a cutter's convex corner exactly on the target's concave
    /// corner; a shaft less a drill whose side touches the shaft's from inside at a point), even
    /// though every edge of it is manifold. No valid 2-manifold solid has one, so the boolean
    /// refuses with this reason.
    ///
    /// **Two solids touching only at a corner are not this.** They are two solids, and each gets
    /// its own copy of the point; what remains is a body whose material runs around the contact, so
    /// there is no pair to part into.
    NonManifoldVertex,
    // A count-based backstop below the pinch and parity checks; checked per solid post-assembly.
    /// The assembled result has an even Euler characteristic but a **negative genus** (`S − χ/2 <
    /// 0`) — more handles than a solid can have, so it is not a valid closed 2-manifold.
    NegativeGenus,
    // Its realization has no road, and the construction figure — the three classes' `f64` planes
    // solved as they stand — finds no point either (two of them are parallel in `f64`).
    /// **A point the boolean needs has no coordinate**: the kernel could not compute where the
    /// surfaces that should meet there meet.
    ThreePlanes,
    // Where the realization answers, a coordinate is the nearest `f64` of its truth, so this is one
    // point named twice — a defect upstream, whose known cause is a **split plane table** (one
    // geometric plane carried by two classes) — or two points closer than an `f64` can tell apart,
    // which is not a defect and is not told apart from it yet (measured population: none). Raised
    // where the seam table is built, while both names are still in hand; without it the coincidence
    // surfaces much later as a zero-length edge.
    //
    // A genuine 4-plane concurrency is a property of the input, and reporting it here would put it
    // under the class that says "report a bug". The arrangement folds those names — including a
    // plane which *carries* an arrangement line rather than crossing it (`Aliases::wall_family`,
    // and `tests/probes/concurrent_line.rs` for the shape) — so what reaches here is meant to be a
    // real defect.
    /// Two corners of the result, named apart, came out at the same coordinate — one point the
    /// kernel named twice, or two points closer than an `f64` can tell apart.
    SeamAlias,
    // Every ring node is a distinct arrangement vertex, so this cannot happen for well-named input
    // — it is what `Model::push_edge` refusing a zero-length line (`EdgeDecline::Coincident`)
    // becomes, so a degenerate one is reported rather than built. What is left is two handles at
    // one point, the cause `SeamAlias` catches earlier; this has no firing test.
    /// A result loop asked for an edge between two vertices at the same coordinate.
    ZeroLengthEdge,
    // **The model behind this builds, and this has no firing test.** That model — a bar spun
    // **45°** about an axis in the plane, whose bottom corner edge lands back in it because
    // half-width equals the pivot-to-bottom offset — is `nacre-oracle`'s
    // `the_four_plane_cut_matches_occt`, where OCCT scores the result and agrees on volume and
    // centroid. Vertex identity is normalised (names identify, structures carry geometry), and
    // `coverage/rotation.rs` keeps the near misses around it building.
    //
    // The guard remains where a run's candidate handles are all parallel to the line they must cut
    // (`arrangement`). It has no reproduction. It stays because a substrate that cannot name a
    // point must say so rather than pick one of the names — and because an unfired reject costs
    // nothing, while a missing one costs a wrong solid.
    //
    // A point's name is one function (`combinatorics::canonical_triple`), and an operand vertex
    // names itself from the classes its topology knows.
    //
    // Measured on that model: perturbing an operand coordinate by **one ULP** in either direction
    // removed the concurrency. The judgement returned zero because the determinant *is* zero at 200
    // bits, not because it fell below the coincidence limit (~55 orders of magnitude lower). Exact
    // rational construction is `crate::construct`.
    //
    // Two distinct plane triples name the same arrangement vertex, which the substrate cannot
    // express.
    //
    // What builds a four-plane point: a tool edge lying inside one of the target's planes —
    // tangential contact rather than a crossing. Three planes then share that edge's line (the
    // tool's two faces and the target's one), so every point of the line already lies on three
    // planes and a fourth turns it into a vertex: each plane crossing the line yields a four-plane
    // point. Such a point is recorded and renamed; the refusal is only where none of its planes
    // pins it on the line it is traced along (`combinatorics::pin_on_line`).
    /// **Four planes concurrent at one point, in a place the kernel could not resolve.** No known
    /// input raises it.
    ///
    /// There is no **operand**-side guard — a vertex found on more than three planes (a gusset's
    /// apex landing on a wall's top edge) is not refused.
    ///
    /// **Exact, not toleranced.** Exact rational construction would produce the same concurrency —
    /// it is not an artefact of `f64` construction.
    FourPlane,
    // The three-plane paths are the ring walks and the wall-and-handle derivation. The point is
    // exactly named; what is missing is that these paths have no other name to carry it by, and
    // dropping it from a ring would silently answer about a different polygon.
    //
    // `loop_winding` compares pierce coordinates through the quad tower
    // (`combinatorics::NodePoint`). The refusing arm (`combinatorics::winding::coord_key`: a pierce
    // node whose cylinder is missing from the gate's cylinder table) has no fixture and stays, as
    // `DegenerateWitness`'s guard does. The ray-cast one (`combinatorics::every_ray`) fires where
    // a ray's line cannot reckon a corner, an arc's crossing or departure, or a crossing's name
    // (`combinatorics::CrossingUnread::Unread`) — a ray plane with no narrow world statement, an
    // exact solve past `Rat` — and every reader takes it as that ray's circumstance
    // (`combinatorics::ray_refusal`): a witness further down answers, and this name never surfaces
    // from there. The chord test (`combinatorics::segment_meets_face`) raises it for the same causes.
    //
    // A ring holds a vertex the arrangement names as a `plane ∩ plane ∩ cylinder` pierce point, on
    // a path that speaks only three-plane names. Not `Self::RingNaming`: that one's sentence is
    // "these names do not chain" — a fact about a three-plane naming that came out degenerate; a
    // pierce point has no such name to begin with. The tracer's decline structure carries a face
    // handle, so the paths inside it say where instead of raising this. A ring may hold a pierce
    // node; this refuses one that a three-plane road can neither carry nor re-solve from its name.
    /// **A point where two planes meet a cylinder — a corner, or where an arc or a ruling edge
    /// crosses or touches a line the boolean reads along — could not be handled** by a step of the
    /// boolean that reads it.
    ///
    /// The same situation inside one operand face's trace is [`RejectReason::TraceDeclined`], which
    /// names the face: [`DeclineKind::PierceNode`] for a corner, [`DeclineKind::CurvedRingWall`]
    /// for an edge's crossing.
    PierceVertexUnnamed,
    /// A **result** vertex's definition names a surface none of the faces meeting at that vertex
    /// lies on — `validate`'s `VertexNamesAbsentSurface`. A vertex is where its faces meet, and
    /// its definition is how the kernel solves the point again (after a transform, on replay), so
    /// it is spelled by those faces' surfaces; a corner that merely lies on another face's
    /// unbounded surface is not named by it. The solid's volume would be right and its names
    /// wrong, so the boolean refuses rather than return it.
    VertexNamesAbsentSurface,
    /// **A plane meets a cylinder in a way the kernel does not build there** — mostly a plane
    /// neither perpendicular nor parallel to the axis, whose meet is an ellipse or arcs of one. A
    /// slanted plane that cuts a cylinder builds, and the result keeps the cut as elliptical edges: a rod's end cut
    /// obliquely, a gusset across a plate's bore, a tilted cylinder through a box. So does one that
    /// runs past every cylinder side face (a gusset beside a plate's holes) or whose faces only
    /// touch the cylinder's solid (a gusset standing on the plate over a hole), and a result
    /// bounded along such a section fed to a boolean again. Refused:
    /// - a plane touching a curve of a side face's boundary (a rim, or the arc of a hole in it — a
    ///   circle, or an ellipse a slanted cut left) at a single point — a slanted plane, or one
    ///   across the axis at a slanted rim's highest or lowest point — whose faces are not clear of
    ///   the cylinder's side, or touching a corner of a side face's boundary from inside the face;
    /// - a section in a shape the kernel does not read ([`DeclineKind::ObliqueSection`]).
    ObliqueCylinderCut,
    // `Self::ObliqueCylinderCut` says *the kernel's coverage ends here* and judges nothing about
    // the input; this says something stronger and different — the gate promised that no class
    // carries a closed trace it did not name (a circle across the axis, see
    // `crate::planes::class_carries_circle`, or an oblique section,
    // `crate::planes::CylRecord::Sections`), and the promise did not hold. The vessel-guard
    // precedent is `Self::PartialCircleUncut`, and it takes the same class.
    //
    // Nothing raises it today, and that is the point: the alternative at each of its sites in the
    // arrangement is not a refusal but a **silently wrong answer** — a wall meeting the class along
    // a line parallel to the axis read as «no crossing».
    //
    // The result assembly raises it too, at an edge: a rim, an arc or a ruling whose plane and
    // cylinder the truth cannot place in one frame (`nacre_topo::EdgeDecline::Unstated`), which the
    // gate admits not at all — a broken promise.
    /// **A cylinder's curve reached a step that an earlier check should have kept it from** — on a
    /// plane, a closed curve on a plane that runs along its axis; in the result, an edge whose plane
    /// and cylinder cannot be stated in one frame. A rule that reads such a section as a circle is
    /// wrong there.
    ///
    /// **A backstop**, classified `SuspectedDefect`.
    ObliqueCircleClass,
    // `nacre_topo::EdgeDecline::TwoCylinders` (two cylinders that do not meet on a line and no
    // piece of their curve named, or one cylinder on both sides — the `(C, C)` straight edge
    // `assembly::reconstruct` hands on), `nacre_topo::EdgeDecline::NoPiece` (a piece that is none
    // of the curve's) and `nacre_topo::EdgeDecline::Degenerate` (a rim the truth states and the
    // cache cannot build; two cylinders' curve it cannot build is `Self::CylinderPairContact`),
    // mapped by `assembly::reconstruct::edge_refused`. Nothing raises it.
    /// **The curve of a result edge could not be computed**, for a reason no earlier check names —
    /// for example two cylinders that do not meet on a line, one cylinder on both sides of the
    /// edge, or a rim (a circle or an ellipse) stated exactly whose `f64` curve cannot be built. A
    /// backstop.
    EdgeCurveUnderived,
    // A point's names are its surfaces', so two names on two cylinders put the point on both.
    /// **Two cylinders' side faces, one of each operand, share a point that is on no edge the kernel
    /// builds there.** A cylinder that passes through another's side face — a drill through a shaft, a
    /// branch on a pipe — leaves stretches of the curve the two cylinders share, and each is an edge of
    /// the result: a closed one, or one between two vertices — where the curve crosses itself (two equal
    /// cylinders on crossing axes, or one that touches the other's side from inside at a point and
    /// passes through it beside), and where the plane of a flat face cuts it, or the planes of several at
    /// one point (a drill across a key seat or a fillet, a branch cut short by a wall, a drill whose side
    /// meets the shaft's just where a flat ends at its cap). Two parallel cylinders share two straight lines, and
    /// the edges are the parts of them on both side faces: two rods side by side, a bore into another.
    /// Where they only touch along one — a rod just beside another, or against the wall of its bore —
    /// what is left is built, the line an edge of it where a side face ends there; one body that comes to
    /// the line from both sides is refused, by [`Self::NonManifoldResultEdge`] where the line is its edge
    /// and by [`Self::SelfTouchingResult`] where it is none.
    /// What is refused:
    ///
    /// - side faces that touch at a point where the two cylinders themselves only touch, whether or not
    ///   the faces share a stretch elsewhere; and a curve so near a touch that the cylinders' `f64`
    ///   numbers cannot tell the two apart;
    /// - parallel cylinders that are one in their `f64` numbers, one radius on one axis: what stands
    ///   between them has no width there;
    /// - a round flat face, parallel to the other cylinder's axis, whose circle just reaches that
    ///   one's side, from inside or out — a boss on a shaft's flat, as wide as the flat; a pin inside a
    ///   bore with its end's rim on the bore's side — or ends on a line its plane touches the side
    ///   along, for some operations: a hole drilled from outside up to a bore's wall.
    ///
    /// Side faces that meet only at other points a flat face's plane cuts — a pin that just touches the
    /// edges of a window in a boss's side, tangent rods one on the other — build, unless the result
    /// touches itself there ([`Self::SelfTouchingResult`], [`Self::NonManifoldVertex`]).
    ///
    /// Side faces on one cylinder surface are no pair, whichever operands have them and however each
    /// states the surface — another origin on the axis line, another axis sign or seam direction, a
    /// motion that carried it there: two identical circle prisms, stacked or not, a circle swept
    /// both ways, a pin in its own bore — and build.
    ///
    /// What clears a pair: axes further apart than the two radii (skew or parallel — a drill
    /// crossing a bore with room to spare passes); for parallel axes, one cylinder strictly inside
    /// the other; otherwise the **faces**, not the infinite surfaces — a stud fused through a cube
    /// and a second stud across it have crossing axes, though no face of one reaches the other; a
    /// filleted plate and a drill laid across it are apart along the rulings' cross product; a pin
    /// nested crosswise inside a larger cylinder is apart along no direction at all, its face lying
    /// inside the other cylinder. What none of these clears is asked on the curve the two cylinders
    /// share: a pin standing in a window cut through a larger cylinder's side touches nothing of
    /// it. Two faces of one solid (a plate's two fillets, a slot's two half cylinders) are not asked
    /// against each other.
    ///
    /// Also the refusal of a pair the question cannot answer: a flat face whose plane holds a whole curve
    /// the two cylinders share, or a line parallel ones cross or touch along, wherever on its plane the
    /// face lies; or a flat face whose plane the kernel has no exact statement of in the world and
    /// cannot show apart from either cylinder.
    ///
    /// Also raised where a point the boolean computes is proved to stand on two cylinders' surfaces
    /// and is none of the points it named as standing on both, or a straight edge to run along a line
    /// of both: the two surfaces meet there, though the faces need not reach it.
    CylinderPairContact,
    // Raised by `arrangement::own_pairs::no_three`, whose doc says what leans on it, and for a length
    // of a line by the chart (`cyl_chart::events_of`).
    /// **A side face of one operand passes through an edge or a vertex where two cylinders of the other
    /// meet** — so three cylinders share a point there, on a side face of each: three bores of a block
    /// that meet in one place, a drill through the curve where a branch leaves its pipe. The result has
    /// no way to state such a point where no flat face's plane goes through it, and every one is refused.
    /// The same where three parallel cylinders share a line and a length of it is on a side face of each:
    /// an edge states two cylinders. Where one of the three side faces does not reach the point there is no such refusal.
    CylinderPairEdge,
    // The gate's own name, and past the gate only where its record reaches: a class with no world
    // name that the gate passed as silent about the cylinders (`WorkingCyl::is_silent`) and that a
    // later road meets without the description it needs — the circle nesting, the ray that decides
    // which result body lies inside which — refuses there by this name once no other witness can
    // answer, because the cause is the gate's. What the chart cannot read it names by cause — two
    // sides that disagree are `Self::LabelConflict`, a silent cell takes why its ends are silent
    // (`cyl_chart::read_cell`), and a class table and face rows that disagree are
    // `Self::CylinderStagesDisagree`.
    //
    // The placements are a class with no world name (on a chain nothing states) the gate could not
    // prove clear of the cylinder, a cylinder on such a chain (its def is pre-motion), and a tangent line where the gate could not read which side of it a face lies on
    // (`planes::TangentReading`), or where the four half-faces on it are no two valid solids'
    // (`assembly::tangent_stretches`), or where which body's wall face lies on it hangs on a face
    // with such a class on its boundary (`assembly::one_body`) — none in the suite, the ignored sweep, the census or kit.
    /// The kernel could not decide where a plane and a cylinder stand relative to each other
    /// **exactly** because one of them is placed by motions it cannot state in numbers (some
    /// angles that are no decimal number of degrees, more turns in a row than it follows, or a plane
    /// through points that moved apart), because a plane's coefficients miss its own face, or because along a line where a plane
    /// touches a cylinder it could not read which side of the line a face lies on.
    ///
    /// **Geometry, not width**: digits are not in doubt here. A plane through three points of many
    /// decimals has no such statement either — a sketch on one raises walls this cannot place.
    CylinderGateUndecided,
    // A cell label says where *material* is; whether the cylinder's own face bounds it there is a
    // different proposition, answered by the marks on the rim — an arc's, or a whole circle's
    // (`cyl_chart::read_cell`'s `face_spans`). This name is what that answer being *contradictory*
    // is called, and it has two spellings — both of them "the evidence points both ways", which is
    // why they share one name rather than reporting the shape that produced it:
    //
    // - The interval's **two rims disagree.** Every rim is a band boundary, so a sector exists
    //   over an interval's whole height or over none of it; ends that disagree mean that is false
    //   here, and choosing an end to believe is a guess.
    // - **Two faces of one solid** mark the same rim and disagree about reaching in. That takes
    //   one cylinder class holding several faces which share a rim; the eventual answer is likely
    //   "any of them is enough", but it has never been measured.
    /// **Whether a cylinder's side face is present over a range of angles comes out both ways**:
    /// each piece was decided exactly, and the pieces contradict each other.
    ///
    /// Not [`Self::CylinderGateUndecided`]: nothing here failed to be *computed*.
    CylinderFaceUndecided,
    // (There is no zero-length-normal sibling: `n_out` is the plane's normal signed by the stored
    // orientation, not a triangle cross, so there is nothing to degenerate.)
    /// **An operand plane face spans no plane the kernel can state** — for example its outer loop
    /// has no curved edge and no three points off one line, a curved one lies on a plane whose
    /// points are not stated, or the three points that state its plane lie on one line.
    DegenerateFace,
    /// **An operand's plane cannot be stated exactly from what the model records**, so a face on
    /// it has no exact definition to judge from — for example its history passes through a sketch
    /// frame the kernel cannot build exactly (one standing on a plane with no exact name, or on a
    /// degenerate one), or it is a plane through vertices whose points cannot be judged.
    FrameOutOfRange,
    // A rotated point's realization carries an error `C · 2⁻ᵖʳᵉᶜ`, and `C` grows about one bit per
    // turn (measured).
    //
    // It exists so the cause has a name where it is known, rather than surfacing as a symptom three
    // layers away from the reason. The cap is `planes::JUDGE_PREC_CAP`.
    /// **The model's rotation history is longer than the judging budget.**
    ///
    /// The kernel sizes its working precision from the model, and this says that size exceeded the
    /// judging cap: `needed` bits to separate what the operation must separate, against a cap of
    /// `cap`.
    ///
    /// **Nothing is wrong with the model** — this is a cost limit, not a resolution one. The same
    /// solid turned fewer times builds, and raising the cap would build this one too, slowly.
    PrecisionBudget { needed: usize, cap: usize },
    /// **A judgement ran out of bits.** A determinant could not be separated from zero within the
    /// bits the kernel allows it — the model's own working precision plus a fixed margin — and the
    /// separation it did bound, where it could bound one, is wider than the coincidence limit — so
    /// calling the two things one would be a guess, and the kernel says so instead.
    ///
    /// Sibling of [`Self::PrecisionBudget`], which is the same shortage seen before any work
    /// starts: that one is the whole model being too deep, this one is a single judgement being
    /// harder than the model's own depth suggested (a very thin witness). More bits would answer
    /// it.
    JudgeExhausted,
    // Measured — the determinant was still bit-exactly zero 8192 bits deeper.
    //
    // **Unfired across the suite.** The outwardness label is nesting parity, which asks containment
    // — a question the substrate always answers. The one judgement the corpus has come back
    // degenerate on is the sign of a rotated plane's normal, which a material/void test would ask
    // and this label does not. A sweep over three rotation axes, ten angles, two operand shapes,
    // four overlaps and all three kinds (720 booleans) found none, and none of `JudgeExhausted`
    // either. `undecided_reject` is wired and the right shape — an undecided judgement must never
    // reach the geometry as a zero — and has no fixture, which is recorded rather than taken as
    // licence to delete the guard.
    //
    // What it stands between: a triple of three planes sharing a line (a four-plane operand vertex
    // named per face loop would produce one) makes the judge, asked that «point» for a side, come
    // back degenerate, and everything downstream would read the `0` as «on every class» — false
    // alias sets, parallel planes taken for a shared line, one merged wall family, every name
    // folded onto a corner elsewhere. This reject is the only thing between that and a solid with a
    // vertex in the wrong place. No producer mints such a dependent name.
    /// **A judgement had no distance to measure.** Turning a determinant into a length means
    /// dividing by a cofactor, and this one came out exactly zero: a witness triangle that has
    /// collapsed to a line, or three planes with no meeting point to speak of.
    ///
    /// **A different cause from [`Self::JudgeExhausted`], and the difference is what to do about
    /// it**: no amount of precision creates a distance that is not there. The boolean asked for a
    /// point that does not exist.
    DegenerateWitness,
    // `point_in_ring` casts along `P ∩ Q_a` for a node's own plane `Q_a`; a ring node on that line
    // is pinned there as a crossing point, and one that nothing of its own pins there leaves that
    // ray uncast (`combinatorics::rays`). Candidates are `2 · |loop|` lines and two directions,
    // and half of them can be spoiled at once — `l_and_staple`'s loop and arc share both `y`
    // planes, so only the `x` lines are clear there.
    //
    // **The population that can reach it.** A component's nesting depth is decided by
    // `point_in_component` from one of that component's own nodes. Contacts separate, so a touching
    // void and its host are two components, and a void whose *every* corner sits on a wall — a
    // diamond inscribed in a square block — leaves no candidate that does not graze. The retry over
    // the other nodes is what keeps ordinary contacts (a cube corner: one node of eight) clear.
    // Locked in `tests/probes/contact_separates.rs`.
    //
    // **Raised only where the retries actually run out.** A single node failing to decide is an
    // *abstention*, not an error — `point_in_component` answers it as one; saying it with this
    // reason instead measured 122 of the whole suite's 151 raises as that guard being caught and
    // swallowed by its own retry loop. What raises this reason is the caller whose node supply is
    // exhausted (the 3D depth/cavity classification in `boolean`) — and, same shape one dimension
    // down, `point_in_ring`'s rayless case, the nesting engine's exhausted offer, and the coplanar
    // cleaning pass's own mirror of that road (`boolean`, which names the empty list
    // `Self::RingHasNoWitness` and the exhausted one this, as the arrangement's `cell_in_cell`
    // does; neither has a population there).
    //
    // **What keeps its 3D population empty.** A wall boss's Common parted by a slab is two
    // components of half-disc caps, a panel and a lateral, with no vertex among them: reading a cut
    // cap as the disk it is (`combinatorics::face_circle`) gives every one of them a witness. The
    // **corner** families, whose axis stands on the plate's corner edge, have probes that meet a
    // **corner on the ray**: the half-open rule is spelled once and read by the mixed ring parity
    // as well as the planar roads, so their Fuse and Cut decide. In the corner Commons parted by a
    // slab, measured per attempt, two of each probe's three rays meet the other half's **lateral**;
    // a lateral's boundary loops answer whether the crossing is on it on the cylinder's own chart,
    // and the crossing census raises this reason nowhere. What can still exhaust a probe list is
    // the probe on a ring — a ray tangent to an arc's section touches it and decides, and a root on
    // the seam is the cyclic order's first point and decides like any other.
    //
    // **Exhaustion is not emptiness**: a probe list that starts **empty** — a ring cut out of a
    // cylinder names its corners with the quadric and `three_plane_probes` keeps only plane triples
    // — is not a list of rays that were cast and blocked, and has its own name
    // (`Self::RingHasNoWitness`, whose doc sets the refusals side by side).
    //
    // **A component is offered more than its corners.** A rounded outline under a quarter turn (six
    // of the motion group's rotations) and a void whose every corner rides a wall are the supply
    // being thin, not the geometry being hard: given the points its **edges** name
    // (`crate::combinatorics::edge_interior_points`) every one of those questions decides. The six
    // rotations **build**, with one body, a clean `validate` and the exact volume; the void gets
    // the name its shape has one grazing corner down (`Self::SelfTouchingResult`). The thin
    // circular segments a wide boss shares with a slotted block decide too — their probes' rays run
    // through the boss's seam plane, and a root there is the cyclic order's first point, not a tie
    // (`a_wide_boss_in_a_wall_gap_common_builds`). So does a cylinder's body whose every corner
    // lies on a line where it touches another body (a prism past both caps, tangent to it along a
    // ruling): its caps are each a closed arc from that corner back to itself, and the ring parity
    // reads a closed arc's span as the whole turn (`combinatorics::arc_span`).
    //
    // The tangency verdict asks one point a stretch (`assembly::one_body`), of faces only where
    // the bodies of the two classes' faces do not answer already; no input raised it there.
    /// **A point's position against a boundary could not be decided: every point tried
    /// abstained** — for example its ray met the boundary in a way the kernel could not count (the
    /// boundary lying along the ray's line, a point of the boundary on it the kernel could not
    /// place), the point lay on the boundary itself, or it could not be placed on its own ray's
    /// line; in 3D, every point offered abstained against the boundary it was classified against.
    NoClearRay,
    // The containment roads draw their witnesses from a ring's *corners*, and on a plane class
    // every corner is one — a pierce-named corner casts its ray along its pair's line; the 3D depth
    // classification draws them from a component's vertices, failing those from its cut caps'
    // interiors, and last from its edges and side faces.
    //
    // The one rule is `crate::nesting::cell_inside`. Reading `Self::NoClearRay` for this one sends
    // a diagnosis to the wrong layer.
    //
    // **Nothing in today's corpus raises it**, and there is one supply. On the **component** road,
    // an offset boss's Common is a 0.2-deep segment prism whose halves have pierce-named corners
    // only and no cap candidate from the centre inside — so the cut cap offers two points per
    // **chord** (`ring_interior_candidates`). What would still reach it is a segment cut again
    // along its chord's normal line, in a multi-body result, where its side face's arcs end at
    // points with no statement, which `combinatorics::lateral_probes` offers no ruling over. The
    // remedy for every such shape at once is to widen the probe's **type** so a pierce corner is
    // itself a witness, as the plane classes' nesting already does.
    //
    // **A disk answers the converse through its rim.** `crate::nesting`'s reverse pass skips an
    // interior witness without setting a flag, so a `Cell::Disk` whose whole supply is its centre
    // would offer nothing and fall straight to this name, every time. Nothing in the corpus walks
    // that road; the disk's rim witnesses close it, and
    // `a_disk_inside_a_disk_is_decided_by_its_rim` is that road's only coverage.
    /// **A boundary — or a body — offered no point this question could use** — not a ray that was
    /// blocked, and not a value that could not be formed.
    ///
    /// **The refusals of the inside-or-outside question say why no point answered**: a point whose
    /// question reads a plane the cylinder check left undecided is
    /// [`Self::CylinderGateUndecided`], a value that could not be **formed** exactly is
    /// [`Self::WitnessNotRational`], points every one of which **abstained** are
    /// [`Self::NoClearRay`], and no usable point at all is this one.
    RingHasNoWitness,
    // A name of the count in `Rat`, where a value past `i128` is unread: a boolean with a cylinder
    // that raises it is counted again in `NumDef` (`arrangement::boolean`), which has no such limit,
    // so what leaves the kernel under it is the rest — a value with no statement.
    //
    // Raised where the cylinder work needs a number rather than a sign: a plane's axis parameter
    // against a cylinder (`planes::axis_param_of_plane`, read by the band pass and the
    // transversal-circle test), the rational chart the circle nesting walks a ring with an arc or a
    // pierce corner in (`nesting::cell_inside`'s coordinate road), the order of two points on a
    // meet line when one of them has no exact description (`combinatorics::order_on`, and
    // `combinatorics::order_located` in the interval overlay), the arrangement's split passes and
    // the cylinder chart's stations, orders and ruling sides, where a point's own description — its
    // `(line, s)` or its `dir_sign` — could not be formed, and a ring's winding
    // (`combinatorics::arc_extremum_winding`), where an arc's minimum — the pierce point of its cap
    // plane, a plane through the axis, and the cylinder — could not be solved.
    //
    // **The arc split asks for an order, not for its endpoints' coordinates**, so what this name
    // means there is the honest cause — a description past `Rat` — and not a shape the road cannot
    // spell. A chained cylinder operand does not stop here.
    //
    // **A polygon of rational corners does not meet that wall**: it is read in its plane's own
    // coordinates (`combinatorics::plane_polygon_side`), which form nothing. The chart is the
    // walk's, and it reads a **primitive** normal, so a plain sub-millimetre model does not meet
    // the width of its plane offset's denominator squared by the chart's second axis. What is left
    // under this name on that road is a ring the walk reads whose chart axis (a **primitive**
    // normal past ~2⁶³) or point is past `Rat`, and the corpus has none. It has raises but no
    // frozen *surfacing* fixture; `reject-trace` is what keeps it visible.
    //
    // The gate's signs over world-stated descriptions are total (they clear denominators and answer
    // in `BigInt`); a class with no world statement is sided by the judge's filter, which proves or
    // abstains. So `Self::CylinderGateUndecided` means the geometry and this one the arithmetic: the
    // gate raises this where its descriptions are wider than `Rat` — a class whose world name is
    // `Wide`, a cylinder statement or a face corner that overflows on its way to the world, a meet
    // with another class that overflows, a tangency row's reading of the line that leaves `Rat` —
    // and the tangency verdict where two ends on that line do not compare, or a stretch of it holds
    // no point in `Rat` (`assembly::tangent_stretches`, `one_body`), or an edge on it has an end
    // with no height read (`assembly::line_is_an_edge`).
    //
    // Sharing one name with `Self::CylinderGateUndecided` would tell the user that the placement is
    // in doubt when the digits are. One reader is wider: `assembly::face_bounds_meet` names a
    // reading it held unread this, whatever kept it unread.
    /// **An exact *value* a question needs could not be formed** — for example, where a face of the
    /// result is checked for a boundary that meets itself, a statement the check needed that is not
    /// there. Long decimals are no cause of it: a boolean with a cylinder among its faces whose
    /// numbers outgrow the quick arithmetic is counted again in one that has no such limit.
    WitnessNotRational,
    // The arc population builds (the straddling boss — `bands`' fences). The region case is `cyl_chart::regions` — measured 0 across the suite, the census and
    // the ignored sweep. The one-node reading is `Chart::arc_over`, `cyl_chart::regions`.
    //
    // An arc-bounded boundary this assembly cannot spell yet — a backstop: the shapes the lateral's
    // walk and assembly do not arrange. Where the walk and the assembly find an earlier stage's
    // record broken — a cut circle spelled whole, an arc two faces put on different rims — the name
    // is `Self::CylinderStagesDisagree`.
    /// **A cylinder side face of the result with a boundary the kernel does not build**: a region
    /// whose boundaries wrap the axis other than as one lower and one upper rim, or more than once.
    ///
    /// A rim cut at **one** vertex — a vertex alone on its circle — is not refused under this name:
    /// it is read as the arc from that vertex back to itself.
    ArcBoundNotYet,
    // The tracer reads each operand face's loops as three-plane triples with a carried wall class
    // beside each edge (`combinatorics::loop_triples`). Both of those are plane-only, and both are
    // total until a boolean's *result* is fed back in as an operand: a boss standing on a wall
    // leaves the plate's caps bitten by an arc and the wall split by two rulings, so those faces'
    // rings run along the boss's lateral surface. There is exactly one such loop the road already
    // speaks — a **full circle**, one rim edge whose far face is the cylinder, which is named by
    // that cylinder's class — and everything else lands here.
    //
    // The gate raises it on a wall face bitten by a slanted bore
    // (`an_unread_wall_face_refuses_through_its_tangency_row`).
    //
    // * `planes::face_clears_footprint` — the population **gate**, asked of a class tangent to a
    //   cylinder, or within the radius of one whose lateral faces have no span to state. A corner a cylinder makes is **read exactly** (a pierce point carries one radicand
    //   and everything it is measured against is rational) and an arc whose ends are not rational
    //   answers as its circle's disk, so what this name covers is only a curved piece with no
    //   disk — an arc of an **ellipse** — or a corner no box is proven for. The gate's other failures are not
    //   this name: a statement it cannot put in the world wears `Self::CylinderGateUndecided`, a
    //   width `Self::WitnessNotRational`.
    // * `planes::line_runs_through_face` — the tangent row's reading of a wall face that did not clear.
    //   There a disk says only that the line is off the arc: an arc with an end that is not rational,
    //   near the line, is refused by this name.
    // * `combinatorics::loop_triples` — the road itself, **swallowed**: `trace_input` maps a loop
    //   it cannot name to `None` and the tracer reports which *loop* failed
    //   (`DeclineKind::OuterRing` / `DeclineKind::HoleRing`), which is the finer fact when a face
    //   has several. A test build's reject census still records the raise, so the cause is in the
    //   ledger even where the surfaced label is the loop's.
    //
    //   **That second site is a deliberate backstop.** The ring naming restates an operand's pierce
    //   corner (`combinatorics::pierce_name_from_def`) and writes a curved carrier, so the curved
    //   rings of the corpus are **described** rather than declined. What can reach it: a corner
    //   whose def names no cylinder, a plane with no *narrow* world description (a wide or rotated
    //   chain), a definition plane that is none of the corner's incident classes, a lateral of a
    //   cylinder other than the corner's own, and an arc two laterals of one cylinder share.
    //   Measured with the restatement switched off: the ring **declines by this name** and nothing
    //   panics, which is the whole reason the backstop is under the road rather than trusted away.
    //
    // The two name such a face in two vocabularies — the gate reads the edge's
    // **carriers** from the model, the road reads the far face's **class** — and each asks its own
    // question: the gate whether the face is near, of a face it needs the answer for; the road what
    // the ring is, of every one it walks. The road's side is `an_operand_bounded_by_a_cylinder_is_named_in_class_space`, which
    // locks the naming rather than the decline.
    //
    // An operand face is bounded by a cylinder, and the tracer names rings by planes.
    /// **An operand face bounded by a cylinder could not be read.**
    ///
    /// **Distinct from [`Self::ArcBoundNotYet`] and [`Self::RulingBoundNotYet`]**: those two are
    /// shapes of the *result* the kernel does not build; this one is an *operand* it could not
    /// read.
    CurvedOperandBoundary,
    // The ruling machinery is `arrangement::rulings`. The assembly's edge road is open (a ruling
    // edge is a straight edge, keyed by its two ends, its carriers read off the faces using it) and
    // so is the gate's record of a plane that cuts a cylinder, so this name is **reachable from production**. A boss
    // whose **cap sits inside the other body's material** (the half-height variant) builds, and so
    // does the crossing census's whole column of 15 — a lateral region that crosses a z-line
    // transversally in one sector while ending on it in another (the emitter walks regions of the
    // chart; `cyl_chart::regions`).
    //
    // A line the gate records is a `planes::SharedRuling`. The vertical-line case is read in
    // `cyl_chart::regions`: the chart's vertical lines come from the ruling sweep, which states a
    // piece only where the lateral face is.
    //
    // **«A class carrying both circles and rulings» is not one of those guards**: it would refuse a
    // population it has no reason to — the two conflict only where they *meet*, and where they do is
    // a named point of the two cylinders' curve, a vertex of both.
    //
    // The ruling machinery's own refusal. The gate records the lines of two secant classes, of a
    // secant and a tangent one, or of a secant and a sectioned class whose hinge it is, that lie on
    // a lateral face. Where the walk or the reader finds an earlier record broken, the name is
    // `Self::CylinderStagesDisagree`.
    /// **A straight edge along a cylinder's side face that the kernel does not build** — for
    /// example a segment along the cylinder at an angle one of its side faces holds (on the face,
    /// or on the cylinder past the face's ends) on a line an earlier check did not record; a
    /// segment whose two planes are one plane or parallel; a segment that shares a stretch with a
    /// piece along a ruling without matching it end for end; or a side-face region whose boundary
    /// needs a line along the axis at an angle the kernel has none for over that interval — where
    /// a rim is cut, or a ruling stands only between other lines. [`Self::ArcBoundNotYet`]'s
    /// straight sibling.
    RulingBoundNotYet,
    // A hole ring never touches the outer ring it sits in, and `point_in_ring` checks that exactly:
    // the ray's line meets an edge at `X`, and `X == v` strictly inside that edge means `v` is on
    // the ring. Raised about 32,000 times across the suite, nearly all at the run check of
    // `every_ray`; the per-witness door (`nesting::ask`) reads it as that witness abstaining and
    // asks the next.
    /// A point being tested lies *on* the boundary it is tested against, or that boundary lies
    /// along the test line itself.
    PointOnRing,
    // `nest_cells` resolves any number of holes at any depth; what it cannot do is order candidates
    // that touch rather than nest. Distinct from `Self::HoleRoots` so a refactor cannot silently
    // merge the conditions. Not raised in the whole-suite or census `reject-trace` sweeps.
    /// **A hole's owner is not uniquely determined**: the boundaries that contain it do not nest
    /// into one chain, so there is no innermost one (two candidates each inside the other, or none
    /// found inside all the others). Nesting itself is not the limit.
    HoleDepth,
    // Not raised in the whole-suite or census `reject-trace` sweeps.
    /// The boundaries on one of the boolean's planes came out with **no unbounded contour**. A
    /// closed figure always has an outside, so this is the kernel's own inconsistency, never the
    /// input's. Several unbounded contours are fine — one per separate body on the plane.
    HoleRoots,
    // Something the assembly looks up is missing from what the arrangement left — a face's node not
    // welded into the seam table, a cylinder's rim on a class: a reconstruction dropped it. The
    // tracer's own raise (`combinatorics::loop_triples`) is swallowed by `trace_input`.
    /// **Something the kernel looks up while assembling the result is missing** — a corner, a
    /// cylinder's rim: an earlier step dropped it.
    MissingSeam,
    // The stages: the class table and the face rows (a cylinder or plane class no face row
    // names), the split and the chart (a rim station the run
    // cannot place, a ruling the wall's pieces do not tile, a cycle whose pieces do not chain or
    // whose arc units are not whole turns), the chart and the assembly (a cut circle spelled
    // whole), the cleaning pass and the assembly (a whole circle spelled for the other face kind —
    // a cap's circle on a lateral, a lateral's rim on a plane face), the two side faces of a piece of
    // two cylinders' curve (a third face on it, ends the second names unlike the first), a side
    // face's walk along such pieces (one left short, two that do not chain, a wall of another kind
    // between two), the split and the chart's
    // cell reader (a present cell with no circle at an end, a station the split placed that is no
    // crossing of its wall, two chart lines on one rim node), a stored pierce definition and its
    // own re-solved meet, the face reading and the self-touch check's lateral readers (a
    // lateral loop's curve along the axis or a plane carrier on it, an edge whose two planes are
    // parallel, a lateral face read with no lateral loops), the gate's half-faces on a tangent line
    // and the result's faces there (none on the stretch), the gate's
    // section records and the
    // circle–ruling net's class coefficients (a ruling on a class not parallel to its axis, an
    // ellipse on a class no record says sections its cylinder obliquely), the points the pair rule put
    // on a class and that class's edges (a circle and a ruling that meet where the table names no
    // point, an edge at such a point with no direction there, a ruling cut past its ends, two whole
    // rims that share a point), and the stage that put a
    // circle on a class and that class's coefficients (a circle on a class its axis runs along —
    // the disk nesting, the witness supply, an arc's direction, the circle–ruling net, a
    // whole-circle cap's probes).
    //
    // One name for the class rather than one per guard: a coverage name (`CylinderGateUndecided`,
    // `RulingBoundNotYet`, `ArcBoundNotYet`) would say something false of each, and none of the
    // existing defect names says it — they state the planar machine's own invariants. None has
    // fired in the suite, the ignored sweep or the census; a planted class with no face row does
    // (`bands`' tests).
    /// **Two steps of the kernel's cylinder handling state one fact differently.** Each check
    /// stands where an earlier step already settled the fact, so what reaches one is a kernel
    /// defect, never an input this kernel does not build.
    CylinderStagesDisagree,
    // The guards are in `assembly::coplanar`; the both-sides check is in `assembly::topology`.
    //
    // **Unfired across the suite (census).** A node the merged rings pass twice is threaded by
    // cyclic order, and an order the merge cannot read is an **abstention**, not this (the group is
    // emitted unmerged and the whole-result judgement, hoisted before minting, names the shape);
    // one arc from a node back to itself is a ring by the floor every ring reader shares
    // (`combinatorics::ring_floor`). What remains under this name are those guards, none with a
    // known input.
    /// **Coplanar faces of the result could not be merged into one** — a check inside the merge
    /// refused, or a result edge still has the same plane on both sides, which the merge should
    /// have folded.
    CoplanarMerge,
}

// They are kept apart so a refactor cannot silently merge two different degeneracies.
//
// These name arrangement steps, not user-facing situations.
/// What the kernel could not do while reading one operand face — the detail behind
/// [`RejectReason::TraceDeclined`], for logs and bug reports.
///
/// Branch on [`RejectReason::class`]; every kind means the same thing to a caller: this
/// configuration is beyond what the kernel traces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeclineKind {
    /// Two of the three planes that should name a corner of the face are one plane, so they name no
    /// point.
    CollapsedTriple,
    // **None exercised** — a walk with no exact side, a run whose body it cannot place, an order it
    // cannot form: measured **0** across the workspace suite and the ignored sweep, kept because
    // each can still say it.
    //
    // Distinct from `Self::CollapsedTriple` on purpose: that one's sentence is "two of its planes
    // coincide", which is simply not what happened here. The census keys its `detail` on this name,
    // so reusing the other would put a false cause in the ledger.
    /// The trace could not read the face's boundary where a cylinder shapes it: a corner or an arc
    /// crossing whose side of the plane it cannot state, a stretch in the plane whose side it
    /// cannot place, or points on the line it cannot order.
    PierceNode,
    // An arc's crossing waits on the lateral's ruling sweep — see
    // `combinatorics::crossing_on_ruling`.
    //
    // The two travel together on the population that produced them (a ruling's ends lie on the
    // cylinder, so they are pierce points), but a ring whose names are perfectly good while a
    // **carrier** is curved is a different fact.
    /// The face has an edge on a cylinder — an **arc** or a **ruling** — whose crossing with the
    /// plane the trace cannot state: for example the plane draws no section of the arc's cylinder,
    /// or the crossing has no exact statement (a plane with no exact world description, a plane along the axis, both roots on one side). A crossing it can
    /// state is taken as a `plane ∩ plane ∩ cylinder` corner and passes.
    ///
    /// Distinct from [`Self::PierceNode`], where the point is named and what the trace cannot read
    /// is its side or its order.
    CurvedRingWall,
    /// The face's outer boundary could not be named by the planes through its corners.
    OuterRing,
    // Not "no hole": swallowing it would trace the face as if it were solid.
    /// One of the face's hole boundaries could not be named or read — for example a circular hole
    /// whose chord on the line could not be stated.
    HoleRing,
    /// Every corner and every edge of a boundary lies on the plane — a boundary lying in the
    /// cutting plane.
    AllOnPlane,
    // The substrate limit is the cause and the naming failure only the symptom.
    /// A corner of the boundary lying on the plane — of a stretch along it, or touching it alone —
    /// is not named by the plane: four planes meet there, and none of the planes that name it pins
    /// it on the line it is traced along. Raised as [`RejectReason::FourPlane`] rather than as a `TraceDeclined`, since the
    /// four planes are the cause.
    FourPlane,
    // The record is `Aliases::record_same_point`. No trace in the suite or the census raises it.
    /// Two **different** points — corners or crossings — order as one point on a line or curve a
    /// face is traced onto — a line of the plane, a cylinder's ruling, or the circle or ellipse a
    /// plane cuts from a cylinder — and could not be recorded as one point: two different intersections of one pair of planes with a cylinder, two points the
    /// arithmetic tied. One corner twice at one place is one point (a face pinched there) and is
    /// read as one.
    CoincidentFeatures,
    /// **A point the trace found stands on two cylinders, and is none their side faces share** — two
    /// names it tied at one place, or a corner it learnt a fourth plane through, belong to two
    /// cylinders, and no point is recorded there. Raised as
    /// [`RejectReason::CylinderPairContact`], its cause.
    CylinderPair,
    /// A run of the boundary along the swept line is not one interval: a run ends with none open,
    /// or a crossing or a second run comes while one is open.
    RunSplit,
    /// The sweep along the line ended with the face present or a run open, which a closed boundary
    /// — leaving a line as often as it enters — cannot do.
    OddParity,
    // Measured unexercised (`unreachable!()`, whole suite and ignored sweep green). The case is
    // spellable only because the carrier is taken rather than derived from the endpoint names — a
    // derivation filters `c != fc` and cannot produce it.
    // The carrier meet `fc ∩ wall` is then the plane itself.
    //
    // A fact about the carrier the producer hands over, not about the endpoint names.
    /// **An edge of a face lying in the plane has that same plane on its other side as well**: the
    /// two meet in no line, so the edge cannot be named on it. The faces on both sides lie in one
    /// plane, which the coplanar merge should have folded.
    SeatedEdgeNaming,
    // The seated walk emits no segment for an arc or a ruling — a `Seg` is a straight edge on the
    // class, and that element is already there, contributed by the cylinder's own lateral face of
    // the same solid. This is the net under that sentence: a missing element does not decline
    // anywhere, it silently relabels every cell on the class.
    //
    // Measured unexercised — the population gate leaves only the two shapes that do produce one (a
    // ⊥ class cuts a circle, a class through the axis leaves two rulings).
    /// **A face lying in the plane has a boundary on a cylinder whose curve on this plane was never
    /// added.**
    SeatedCurveUnbacked,
    // See `combinatorics::pin_on_line`.
    //
    // Distinct from `Self::FourPlane`, which `third_on_l`'s alias arm raises for the same missing
    // pin: there the arm has *already* established a fourth plane through the point, so the
    // substrate limit is the cause and the missing pin only its symptom. Where no such fact is in
    // hand, saying the symptom is the honest answer.
    //
    // Raised by `trace_plane`: `third_on_l` for a three-plane name with `wc` among its planes none
    // of whose others cuts `L`, or a pierce corner whose name `pin_for` cannot pin (a pierce name
    // always has a pin, so that arm answers the `Option`, not a population), and the seated road.
    // A pencil `{p0, p1, wc}` names no point (`combinatorics::canonical_triple`), so it never
    // reaches the first. Measured 0 over the suite, the census and the ignored sweep.
    /// **None of the planes that name a point cuts the line it sits on**, so nothing in that name
    /// pins it there.
    NoPinOnLine,
    // A class has no exact station, or the rims (closed, or split into arcs) are more than two or
    // not at the ends of its range; a panel and a chain rim are stated, not declined.
    /// **A cylinder side face's shape could not be stated exactly** — for example: a loop of its
    /// boundary could not be named, a plane bounding it has no exact description in world
    /// coordinates, the order of its corners around the axis could not be decided, or a rim is not
    /// a whole rim with the face on one side of it (so a face has at most two rims, one at each
    /// end).
    CylSpan,
    // `circle_on_class` walks the hole and answers per angular extent.
    //
    // **The name exists because the alternative is silently wrong.** Read by its **outer** span, a
    // lateral with a hole answers "the class cuts a full circle" — false for the angles inside the
    // hole — and that falsehood does not fail where it is made: it flows on until `label_cells`
    // finds the flip relation broken and says `RejectReason::LabelConflict`, a symptom, not the
    // cause. The refusal belongs where the false sentence would be made, and it covers only what
    // the arc road cannot describe.
    //
    // The trace speaks in arcs, so what this name says is narrow; the band is read in the `(t, θ)`
    // chart, and the ring walk decides a node's side.
    /// **A cylinder side face has a hole, or an outline, here that the trace could not *read*.**
    ///
    /// A fuse can bury part of a side face in the other body — a boss straddling a plate's edge
    /// keeps its height but loses the angles inside the plate — and what is left is a side face
    /// with a hole. This name covers, for example: a loop of the boundary that is a single edge
    /// shared with a second cylinder, a hole lying wholly in the plane, or a corner of a hole
    /// whose side of the plane the trace could not name.
    ///
    /// A feature the trace *found* but has no arc for is [`Self::CylHoleFeature`], not this — the
    /// two say different things about the same face.
    CylFaceHole,
    // None is produced by today's population; the name is what will say so when one is.
    /// **A boundary on a cylinder side face — a hole's, a rim's, or the outline of a side face that
    /// does not go all the way round — met this plane in a shape the trace has no arc for.**
    ///
    /// Distinct from [`Self::CylFaceHole`], whose proposition is "the hole could not be *read*":
    /// here the boundary was read and its features came back, and turning one of them into an arc
    /// around the axis fails — for example a run of arcs that turns back, an arc of another
    /// cylinder, a crossing on an edge that is not a ruling or whose point could not be named, an
    /// odd number of crossings, an extent of no length or of the whole turn, two holes claiming one
    /// arc, two corners at one angle, or boundaries that do not alternate around the circle. Along
    /// a ruling where a plane meets the side face it says the same of a boundary's run of edges
    /// along that ruling: an edge of no length, or corners on two rulings.
    CylHoleFeature,
    // Not its population: a class plane that holds a **tangent ruling** together with the wall
    // tangent there — a gusset's side plane exactly through a fillet's axis (`arcwalls p1p3`), or a
    // box face coplanar with a slot's tangent wall and running past the tangent point
    // (`rrect-box`). One line on two planes and the cylinder: the corner's names are joined in the
    // alias table before any trace (`seed_from_operands` → `Aliases::record_on_cylinder`), the
    // lateral states its own side of the shared line as a graze segment in the plane vocabulary,
    // and a crossing with a class circle is a cut point only on an arc. Both populations build.
    //
    // Points the reading cannot name or place are such as a rim without a ⊥ class to name its ends,
    // an order the intervals of a nameless class cannot form, or a ring node the walk cannot name.
    // Declined whole rather than contributed partially: a half-contributed rectangle leaves the
    // class's 1-skeleton dangling.
    /// A plane runs **along a cylinder side face's axis** — through it, beside it within the
    /// radius, or touching it along one ruling — and the trace along the rulings could not be
    /// stated exactly: for example a point it cannot name or place, or a cycle lying wholly in
    /// the plane. Also the chord a plane cuts from a plane face
    /// bounded by a whole circle, where it could not be stated, whatever the plane's angle.
    Ruling,
    // The section the class draws is `crate::planes::CylRecord::Sections`.
    //
    // It is the oblique coverage's end, the sentence that name says. The section the class draws is
    // the cylinder's section on its own arrangement.
    /// A **slanted** section on a cylinder side face — cut by a plane oblique to the axis, or a
    /// boundary of the face that one left (an ellipse) met by a plane across the axis — has a
    /// shape the trace does not read: for example the section touches a boundary of the face, or a
    /// corner of it from inside the face, meets a corner the trace cannot read, crosses no boundary
    /// of a face whose angles go round the cylinder without two whole rims, the boundary crossings
    /// do not alternate, or a point of the section cannot be stated. Raised as [`RejectReason::ObliqueCylinderCut`] rather than as a
    /// `TraceDeclined`.
    ObliqueSection,
    /// A point the trace's question needs — a plane's section of a cylinder side face, met by a
    /// plane through the axis — could not be formed. Raised as
    /// [`RejectReason::WitnessNotRational`]; on an oblique plane, once the face's shape is read, a
    /// decline of the trace is [`Self::ObliqueSection`] instead. A point too wide for the quick
    /// arithmetic is this only inside the kernel: the boolean is counted again, and no boolean is
    /// known to refuse for it.
    Width,
}

impl DeclineKind {
    // The test build's reject census keys on it.
    /// The stable kebab-case identifier, for logs and bug reports.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CollapsedTriple => "collapsed-triple",
            Self::PierceNode => "pierce-node",
            Self::CurvedRingWall => "curved-ring-wall",
            Self::OuterRing => "outer-ring",
            Self::HoleRing => "hole-ring",
            Self::AllOnPlane => "all-on-plane",
            Self::FourPlane => "four-plane",
            Self::CoincidentFeatures => "coincident-features",
            Self::CylinderPair => "cylinder-pair",
            Self::RunSplit => "run-split",
            Self::OddParity => "odd-parity",
            Self::SeatedEdgeNaming => "seated-edge-naming",
            Self::NoPinOnLine => "no-pin-on-line",
            Self::SeatedCurveUnbacked => "seated-curve-unbacked",
            Self::CylSpan => "cyl-span",
            Self::CylFaceHole => "cyl-face-hole",
            Self::CylHoleFeature => "cyl-hole-feature",
            Self::Ruling => "ruling",
            Self::ObliqueSection => "oblique-section",
            Self::Width => "width",
        }
    }
}

impl std::fmt::Display for DeclineKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl RejectReason {
    /// The stable snake_case identifier, so logs and issue reports keep their meaning.
    ///
    /// [`Self::TraceDeclined`] answers `"trace_declined"`; its [`DeclineKind`] carries the
    /// detail (and `Display` prints both).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NonManifoldEdge => "non_manifold_edge",
            Self::NonManifoldResultEdge => "non_manifold_result_edge",
            Self::SelfTouchingResult => "self_touching_result",
            Self::OpenResultShell => "open_result_shell",
            Self::FaceBoundsMeet => "face_bounds_meet",
            Self::EdgeCarrierMismatch => "edge_carrier_mismatch",
            Self::CoincidentNodes => "coincident_nodes",
            Self::RingNaming => "ring_naming",
            Self::DegenerateRing => "degenerate_ring",
            Self::StraightAngle => "straight_angle",
            Self::UnorderedEdges => "unordered_edges",
            Self::EdgeOccupancyConflict => "edge_occupancy_conflict",
            Self::RingOrientation => "ring_orientation",
            Self::RingParity => "ring_parity",
            Self::UnreachedCell => "unreached_cell",
            Self::LabelConflict => "label_conflict",
            Self::TraceDeclined { .. } => "trace_declined",
            Self::CavityNoOwner => "cavity_no_owner",
            Self::NoOutwardShell => "no_outward_shell",
            Self::EulerParity => "euler_parity",
            Self::NonManifoldVertex => "non_manifold_vertex",
            Self::NegativeGenus => "negative_genus",
            Self::ThreePlanes => "three_planes",
            Self::SeamAlias => "seam_alias",
            Self::ZeroLengthEdge => "zero_length_edge",
            Self::FourPlane => "fourplane",
            Self::PierceVertexUnnamed => "pierce_vertex_unnamed",
            Self::VertexNamesAbsentSurface => "vertex_names_absent_surface",
            Self::ObliqueCylinderCut => "oblique_cylinder_cut",
            Self::ObliqueCircleClass => "oblique_circle_class",
            Self::EdgeCurveUnderived => "edge_curve_underived",
            Self::CylinderPairContact => "cylinder_pair_contact",
            Self::CylinderPairEdge => "cylinder_pair_edge",
            Self::CylinderGateUndecided => "cylinder_gate_undecided",
            Self::CylinderFaceUndecided => "cylinder_face_undecided",
            Self::DegenerateFace => "degenerate_face",
            Self::FrameOutOfRange => "frame_out_of_range",
            Self::PrecisionBudget { .. } => "precision_budget",
            Self::JudgeExhausted => "judge_exhausted",
            Self::DegenerateWitness => "degenerate_witness",
            Self::NoClearRay => "no_clear_ray",
            Self::RingHasNoWitness => "ring_has_no_witness",
            Self::WitnessNotRational => "witness_not_rational",
            Self::ArcBoundNotYet => "arc_bound_not_yet",
            Self::CurvedOperandBoundary => "curved_operand_boundary",
            Self::RulingBoundNotYet => "ruling_bound_not_yet",
            Self::PointOnRing => "point_on_ring",
            Self::HoleDepth => "hole_depth",
            Self::HoleRoots => "hole_roots",
            Self::MissingSeam => "missing_seam",
            Self::CylinderStagesDisagree => "cylinder_stages_disagree",
            Self::CoplanarMerge => "coplanar_merge",
            Self::PartialCircleUncut => "partial_circle_uncut",
        }
    }

    // The split follows what each guard's own documentation says it detects.
    /// What kind of answer this is — see [`RejectClass`]. **Branch on this, not on the variant.**
    ///
    /// Invalid operands, and combinations no valid solid can be, are `Impossible`; limits of the
    /// kernel's coverage are `NotSupported`; the kernel's own output found malformed, or a check no
    /// input should reach, is `SuspectedDefect`.
    pub fn class(self) -> RejectClass {
        match self {
            // The operands are not valid 2-manifolds, or the combination genuinely pinches.
            Self::NonManifoldEdge
            | Self::NonManifoldVertex
            | Self::NonManifoldResultEdge
            | Self::SelfTouchingResult
            | Self::DegenerateFace => RejectClass::Impossible,
            // Coverage limits: curved surfaces, deeper nesting, rotated-chain witnesses, degenerate
            // arrangements the substrate cannot name yet.
            Self::TraceDeclined { .. }
            | Self::ThreePlanes
            | Self::FourPlane
            | Self::PierceVertexUnnamed
            | Self::ObliqueCylinderCut
            | Self::CylinderPairContact
            | Self::CylinderPairEdge
            | Self::CylinderGateUndecided
            // A coordinate outside `Rat`'s range or a frame past `i128`: the *kernel* cannot
            // represent it exactly, not that no answer exists — a wider rational would lift it.
            | Self::FrameOutOfRange
            // A cost limit, not a resolution one: more bits would answer it.
            | Self::PrecisionBudget { .. }
            | Self::JudgeExhausted
            // The arrangement named a point that is not a point — a degenerate configuration the
            // substrate cannot describe, not a defect in the assembly.
            | Self::DegenerateWitness
            // The substrate cannot name what this configuration asks it to name: a point with
            // four planes through it, a ring it cannot chain, a corner with no turn, or an edge
            // two facts disagree about.
            | Self::CoincidentNodes
            | Self::RingNaming
            | Self::StraightAngle
            | Self::UnorderedEdges
            | Self::EdgeOccupancyConflict
            // Two exact facts about one lateral face's presence, pointing opposite ways: the
            // configuration is outside what this road covers, not a broken arrangement. Presence
            // is read off what the *operand* faces cover, so two faces disagreeing is an input this
            // road does not arrange; a lateral cell's *chamber* is read off labels the arrangement
            // wrote, so two of its sides disagreeing is `LabelConflict`, a defect.
            | Self::CylinderFaceUndecided
            | Self::NoClearRay
            | Self::RingHasNoWitness
            | Self::WitnessNotRational
            | Self::ArcBoundNotYet
            | Self::RulingBoundNotYet
            | Self::CurvedOperandBoundary
            | Self::PointOnRing
            | Self::HoleDepth => RejectClass::NotSupported,
            // An invariant broke: malformed assembly, or a backstop that should be unreachable.
            Self::OpenResultShell
            | Self::FaceBoundsMeet
            | Self::EdgeCarrierMismatch
            // The result breaks a rule the assembly keeps: a vertex named by a surface it is not
            // on, or a group of same-class faces the merge should have folded.
            | Self::VertexNamesAbsentSurface
            | Self::CoplanarMerge
            | Self::EulerParity
            | Self::NegativeGenus
            | Self::CavityNoOwner
            | Self::NoOutwardShell
            | Self::SeamAlias
            | Self::ZeroLengthEdge
            // The arrangement built something that is not a subdivision: a ring that bounds
            // nothing, an edge used once, faces that will not close, a cell with no side.
            | Self::DegenerateRing
            | Self::RingOrientation
            | Self::RingParity
            | Self::UnreachedCell
            | Self::LabelConflict
            | Self::HoleRoots
            | Self::PartialCircleUncut
            | Self::ObliqueCircleClass
            | Self::EdgeCurveUnderived
            | Self::MissingSeam
            // Two stages of the cylinder road disagree about a fact an earlier one settled.
            | Self::CylinderStagesDisagree => RejectClass::SuspectedDefect,
        }
    }
}

impl std::fmt::Display for RejectReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TraceDeclined { kind, .. } => write!(f, "{}({kind})", self.as_str()),
            _ => f.write_str(self.as_str()),
        }
    }
}

impl std::fmt::Display for BoolError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Rejected { reason, at } => {
                let class = match reason.class() {
                    RejectClass::NotSupported => "not supported",
                    RejectClass::Impossible => "impossible",
                    RejectClass::SuspectedDefect => "suspected defect",
                };
                write!(f, "boolean rejected, {class}: {reason}")?;
                match at {
                    None => Ok(()),
                    Some(RejectWhere::Point(p)) => write!(f, " at {}", Xyz(*p)),
                    Some(RejectWhere::Segment([a, b])) => {
                        write!(f, " along {} to {}", Xyz(*a), Xyz(*b))
                    }
                }
            }
            Self::InputNotLive => f.write_str("an input solid is not live"),
        }
    }
}

impl std::error::Error for BoolError {}

/// A world point as `(x, y, z)`, for an error's one line.
struct Xyz(Point3);

impl std::fmt::Display for Xyz {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "({}, {}, {})", self.0[0], self.0[1], self.0[2])
    }
}

/// Build an `Rejected` carrying *which* guard raised it.
///
/// Every `Rejected` in this crate is built here or in [`reject_at`] (this, with a location). Why
/// the reason rides in the returned value — several sites try another route on `Err` — is the
/// note above [`BoolError::Rejected`].
///
/// The pair being the only funnel is also what makes a test build's `reject_census` possible:
/// `#[track_caller]` here records *which* guard rang, at its own line, for every site that calls
/// it. A function handed on as a value is called by `core`, which the census would record in the
/// guard's place, so a reason carried in a `Result` is raised with [`OrReject::or_reject`], and
/// none of the funnel's names is handed on (`tests/instruments/reject_calls.rs`). A product build
/// carries neither the census nor the attribute.
#[inline]
#[cfg_attr(any(test, feature = "test-util"), track_caller)]
pub(crate) fn reject(reason: RejectReason) -> BoolError {
    #[cfg(any(test, feature = "test-util"))]
    reject_census::raised(reason, std::panic::Location::caller());
    #[cfg(test)]
    raise_probe::RAISED.push((reason, std::panic::Location::caller().file()));
    BoolError::Rejected { reason, at: None }
}

/// [`reject`], carrying where the guard was looking — same census instrumentation
/// (`#[track_caller]` sees through to the raise site).
#[inline]
#[cfg_attr(any(test, feature = "test-util"), track_caller)]
pub(crate) fn reject_at(reason: RejectReason, at: RejectWhere) -> BoolError {
    #[cfg(any(test, feature = "test-util"))]
    reject_census::raised(reason, std::panic::Location::caller());
    #[cfg(test)]
    raise_probe::RAISED.push((reason, std::panic::Location::caller().file()));
    BoolError::Rejected {
        reason,
        at: Some(at),
    }
}

/// A reason carried in a `Result`, raised through [`reject`] at the line that calls this — the
/// spelling for `.map_err(reject)`, which would record `core`'s line instead.
///
/// The attribute's condition must be `reject`'s: a narrower one records this function's line,
/// and the crate's unit tests, built with both `test` and `test-util`, would not see it. Never
/// handed on as a value either (`tests/instruments/reject_calls.rs`).
pub(crate) trait OrReject<T> {
    fn or_reject(self) -> Result<T, BoolError>;
}

impl<T> OrReject<T> for Result<T, RejectReason> {
    #[inline]
    #[cfg_attr(any(test, feature = "test-util"), track_caller)]
    fn or_reject(self) -> Result<T, BoolError> {
        match self {
            Ok(v) => Ok(v),
            Err(reason) => Err(reject(reason)),
        }
    }
}

/// **The name an undecided judgement refuses under** — `None` for an outcome that is an answer
/// (a proved sign, or a coincidence proved within the coincidence precision). The two causes get
/// their own names because they call for opposite responses: one is a budget (raise it, or
/// simplify the model), the other is the question itself (nothing to raise).
pub(crate) fn abstention_reason(outcome: &nacre_judge::Decision) -> Option<RejectReason> {
    match outcome {
        nacre_judge::Decision::Exhausted { .. } => Some(RejectReason::JudgeExhausted),
        nacre_judge::Decision::Degenerate => Some(RejectReason::DegenerateWitness),
        nacre_judge::Decision::Sign(_) | nacre_judge::Decision::Coincident { .. } => None,
    }
}

/// **Where the refusals were raised** — so a test can say a refusal came from the guard it
/// locks: every refusal raised through [`reject`] or [`reject_at`], with its file. Rows carry
/// their owner (`crate::ledger`); read `mine()`, and assert sets, not counts — the debug build's
/// reference run and the parallel build's evaluation past a first failure repeat raises.
#[cfg(test)]
pub(crate) mod raise_probe {
    use super::RejectReason;
    use crate::ledger::Ledger;
    /// Every refusal raised through [`super::reject`] or [`super::reject_at`], with its file.
    pub(crate) static RAISED: Ledger<(RejectReason, &'static str)> = Ledger::new();
}
