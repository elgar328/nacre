//! **Asking a vertex for its coordinate at a precision you choose.**
//!
//! Everything the kernel shows — the viewport, the tessellation, a report row, the STEP file —
//! reads the f64 point cache. The cache is this module's memo (`push_vertex_realized`: a vertex is
//! realized from its definition the moment an operation pushes it), so it *is* the nearest f64
//! wherever the first rung decides it; printing more digits of it would still print the rounding,
//! not the point, which is what `realize_vertex_decimal` is for.
//!
//! This module goes the other way: it takes the vertex's **definition** and realizes a coordinate
//! from it, rounding exactly once at the end. Two roads meet here and they are chosen by the
//! *value*, not by the `Vertex` variant:
//!
//! - **rational** — a three-plane meet is an exact ratio ([`nacre_topo::Model::vertex_meet`]), and
//!   so is that meet carried through a chain that folds (`Model::chain_point_rat`), so its decimals
//!   come out of one long division and every digit printed is a digit of the coordinate itself.
//!   There is no rounding question to get wrong.
//! - **realized** — anything a turn off the quarters, a frame or a radical reaches is approached at
//!   `prec` bits with the error the realization cost, and a digit is printed only once the interval
//!   decides it.
//!
//! **Where this sits.** `nacre-topo` does not depend on `nacre-judge`, so the composition
//! `vertex_meet → WitnessPoint::at → replay → realize` cannot live on `Model`; `nacre-ops` is the
//! first crate that sees both. The rounding itself lives one layer further down, in `nacre-exact`,
//! beside `round_to_f64` — `nacre-judge` realizes, `nacre-exact` rounds, this module composes.

#![expect(
    clippy::disallowed_methods,
    reason = "this module is the realization funnel: the one product caller of the cache write doors"
)]

use crate::rotated_vertex::{motion_chain, replay};
use nacre_exact::{HpBounded, Mag, MeetPoint};
use nacre_judge::WitnessPoint;
use nacre_math::Point3;
use nacre_store::Handle;
use nacre_topo::{
    Cache, CacheStanding, CylinderBound, Edge, EdgeGiven, Model, NamedMeet, PlaneBound, PointCache,
    PrefixKey, Road, Solid, Surface, SurfaceCache, SurfaceKindCache, Vertex,
};
use num_bigint::BigInt;

/// How precisely to realize — always stated, never defaulted.
///
/// There is no `Digits` here on purpose: the digit count belongs to
/// [`Realization::to_decimal`] alone. Carrying it in both places lets the two disagree, and the way
/// they disagree is by printing digits the realization never determined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Precision {
    /// Realize from the definition and read it out once ([`Realization::to_f64`] — the nearest
    /// `f64`, or `+0.0` within the coincidence limit), escalating until the interval names one.
    /// This is the value the cache *should* hold.
    NearestF64,
    /// An explicit working precision — for measurement, and for a caller driving its own ladder.
    Bits(usize),
}

/// A coordinate that has been realized — an exact rational, or intervals at the precision they were
/// realized at.
///
/// Opaque: the arms are an implementation detail, and a caller that could see them would be
/// coupled to astro-float's types through this crate as well as through `nacre-exact`.
#[derive(Clone, Debug)]
pub struct Realization(Arm);

#[derive(Clone, Debug)]
enum Arm {
    /// Exact: three numerators over one positive denominator ([`MeetPoint::lift`]'s shape, which
    /// is why a coordinate too wide for `Rat` is not a refusal here).
    Exact([BigInt; 3], BigInt),
    /// Approached: value and error radius per coordinate. The rounding predicates read the
    /// precision off the values themselves, so a climbed ladder cannot be rounded at a lower rung.
    Approached([HpBounded; 3]),
}

/// Why a vertex could not be realized. **Never falls back to the cache** — a measurement that
/// silently answers with the thing it is measuring reports nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RealizeError {
    /// A three-plane vertex no road reaches: its carriers share no frame the exact roads read
    /// ([`nacre_topo::Model::vertex_meet`] declines, or the meet is wider than `Rat` under a
    /// motion), **and** one of them has no witness triangle of its own for the mixed road
    /// (`rotated_vertex::surface_witness_triangle` — a chain outside the decimal window, or a
    /// judged frame that does not stand).
    NoMeet,
    /// A three-plane definition whose planes meet in **no point** — parallel, or sharing a line —
    /// decided exactly from their names ([`nacre_topo::NamedMeet::NoPoint`]). Not a cost and not
    /// a missing road: there is nothing to realize. `validate` reports the same definition
    /// (`VertexNoPoint`).
    NoPoint,
    /// The vertex's motion chain could not be rebuilt exactly.
    NoMotionChain,
    /// A curved definition (`OnSeam`, `Pierce`, `CylinderPair`) did not resolve into a point.
    ///
    /// **This is a bag, and saying so is the point.** It covers: a pierce corner whose wall
    /// cannot be read exactly where its cylinder is stated (a turn off the quarters that moves the
    /// wall, a node the wall recorded and the cylinder did not), a pierce definition whose planes
    /// are not one wall along the axis and one other plane, a cap plane parallel to the axis (so it
    /// bounds no rim), a `rank` past the crossings the carriers actually make, and rational
    /// overflow on the way. Each deserves its
    /// own name; none of them is [`Self::NoMeet`], which is a *different* function declining —
    /// `Model::vertex_meet` is never called on this road.
    NoCurvedPoint,
    /// The realization did not decide what was asked at the precision it reached: the ladder's
    /// last rung, or the one precision a caller named ([`Precision::Bits`]) or the cheap road
    /// ([`CacheDecline`]) pays.
    Undecided,
    /// The value is an exact rational, and **no `f64` names it**: it overflows. More bits cannot
    /// help — this is the one refusal a taller ladder does not answer.
    ///
    /// Measured (`nacre_exact`'s own lock): it refuses from `2^1024`, where the scaled value stops
    /// being finite. There is no small end — below the subnormals the nearest `f64` is `±0.0`, and
    /// its error says so. A carrier name cannot reach the overflow — the widest this repository has
    /// measured is 168 bits — so the population is zero today. It has a name anyway, because the
    /// branch is real and [`Self::Undecided`] would be a lie about it ("more bits would do it" —
    /// they would not).
    Unrepresentable,
}

impl std::fmt::Display for RealizeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NoMeet => "no exact road reaches the vertex",
            Self::NoPoint => "the vertex's three planes meet in no point",
            Self::NoMotionChain => "the vertex's motion chain could not be rebuilt exactly",
            Self::NoCurvedPoint => "the curved vertex definition did not resolve into a point",
            Self::Undecided => "the realization was not decided at the precision it reached",
            Self::Unrepresentable => "the exact value overflows every f64",
        })
    }
}

impl std::error::Error for RealizeError {}

/// Why the **cheap road** did not answer — two reasons, and only one of them is a failure.
///
/// Deliberately not a `RealizeError` variant. That enum's own doc says it answers *"why a vertex
/// could not be realized"*, and a chain refused for cost was never attempted: "did not" is not
/// "cannot". Folding the two together would also hand every caller of [`realize_vertex`] a variant
/// they can never receive.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CacheDecline {
    /// The motion history is deeper than [`CHEAP_REPLAY_COST_CAP`] — the road did not walk it.
    /// A paid realization still can, which is what [`refine_caches`] is for.
    CostCap,
    /// The realization itself declined, by name.
    Cannot(RealizeError),
}

impl std::fmt::Display for CacheDecline {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::CostCap => f.write_str("the motion history is deeper than the cheap road walks"),
            // The realization's own line, not a second one around it (`OpError::Boolean`'s rule).
            Self::Cannot(e) => std::fmt::Display::fmt(e, f),
        }
    }
}

impl std::error::Error for CacheDecline {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::CostCap => None,
            Self::Cannot(e) => e.source(),
        }
    }
}

/// The ladder. Doubling, so a value needing `n` bits pays at most `2n`; capped, because an
/// unbounded climb on an undecidable ask is a hang rather than an answer.
///
/// The last rung **is** the judgement's own cap ([`crate::planes::JUDGE_PREC_CAP`]) rather than
/// a second copy of the same digits: both name the precision this kernel is willing to pay for, so
/// they move together instead of agreeing by coincidence. The price of tying them, stated: a
/// model past the judging cap can still be *exported*, so a realization deeper than this is not
/// meaningless in principle — it is simply not offered, and the caller is told `Undecided` rather
/// than made to wait.
const LADDER: [usize; 6] = [128, 256, 512, 1024, 2048, crate::planes::JUDGE_PREC_CAP];

impl Realization {
    /// The nearest `f64` per coordinate, with the error each carries — **or `+0.0` where the
    /// coordinate is proven within the coincidence limit of zero**. `None` where the realization
    /// names neither.
    ///
    /// **The coincidence rule, as judging states it.** Two things proven closer than
    /// `2⁻¹⁸⁰` of the model's size are one ([`nacre_judge::coincidence_for`]: below that no split
    /// survives any output). A coordinate that is exactly `0` never decides by rounding — its interval
    /// straddles `0` at every rung, and `-tiny` and `+tiny` are different `f64`s — so an interval
    /// entirely inside `± max(1, largest |coordinate|) · 2⁻¹⁸⁰` is read as `+0.0`, with that
    /// interval's upper bound as its error, which keeps «the truth lies within `value ± bound`»
    /// true. The scale is the point's own, which is never larger than the model's: the limit errs
    /// strict, and erring strict only costs bits. It is asked **before** rounding, so every rung
    /// that decides gives the same answer — asked after, a true `1e-70` would read `0` where
    /// rounding fails and `1e-70` a rung later. An exact arm is not asked: a rational rounds.
    ///
    /// **A decided coordinate's error is half an ulp, on both arms**
    /// ([`nacre_exact::half_ulp`]). The realization's own radius bounds its *interval*, not the
    /// `f64` read out of it: the truth sits within `2⁻¹²⁸` of the interval's middle and still up
    /// to half an ulp from the value the readout reports. What makes half an ulp *proven* rather
    /// than typical is the rounding predicate itself — [`nacre_exact::round_to_f64`] answers only
    /// when both ends of the interval round to the same `f64`, so the truth, which lies between
    /// them, rounds there too. The ladder radius handed over as the bound instead leaves
    /// `value ± bound` short of the truth by up to half an ulp
    /// (`a_bounded_cache_contains_the_coordinate_its_definition_names`).
    ///
    /// **The error comes back as [`Mag`], not `f64`.** `nacre-exact`'s own test says why: *"a
    /// radius the ladder actually produces must not become zero. An `f64` cannot hold
    /// `2⁻²⁰⁴⁸`."* The coincidence arm carries exactly such a radius (an interval around `0` at
    /// 4096 bits); converted to `f64` it reads `0e0` — indistinguishable from the exact arm's
    /// honest zero.
    ///
    /// The *value* is an `f64` because that is what the caller asked for. The *bound* on it need
    /// not be one, and on the coincidence arm cannot be.
    pub fn to_f64(&self) -> Option<([f64; 3], [Mag; 3])> {
        self.read_f64(Mag::of(1.0))
    }

    /// [`Realization::to_f64`] with the coincidence scale's floor given. A point's is `1`: its
    /// own size can be zero (the origin), where no coordinate would ever read `+0.0`. A vector
    /// proven nonzero (a tilted rim's tilt) has none: its largest component then always
    /// decides, so the vector never reads as zero, and a component under `2⁻¹⁸⁰` of that one reads
    /// `+0.0`. A floor of `0` on a vector whose every component is zero never decides.
    fn read_f64(&self, floor: Mag) -> Option<([f64; 3], [Mag; 3])> {
        match &self.0 {
            Arm::Exact(n, d) => {
                let mut v = [0.0; 3];
                let mut e = [Mag::ZERO; 3];
                for k in 0..3 {
                    // **An exact realization is not an exact `f64`.** The rational is the truth;
                    // reading it out at 53 bits rounds, and a 59-bit coordinate does not fit —
                    // measured on the tilted-frame family, where the value is
                    // `0.130864196953086372` and its `f64` is `0.13086419695308637578…`. Reporting
                    // `[0.0; 3]` as the error here would be the cache's own lie in a new place.
                    let (val, no_loss) = nacre_exact::nearest_f64_big(&n[k], d)?;
                    v[k] = val;
                    e[k] = match no_loss {
                        true => Mag::ZERO,
                        false => nacre_exact::half_ulp(val),
                    };
                }
                Some((v, e))
            }
            Arm::Approached(p) => {
                let mut v = [0.0; 3];
                let mut e = [Mag::ZERO; 3];
                let scale = p.iter().fold(floor, |s, c| {
                    let m = Mag::above(&c.value);
                    if s.lt(m) { m } else { s }
                });
                let coincidence = nacre_judge::coincidence_for(scale);
                for k in 0..3 {
                    let reach = Mag::above(&p[k].value).plus(p[k].error);
                    if coincidence.exceeds(reach) {
                        e[k] = reach;
                        continue;
                    }
                    v[k] = nacre_exact::round_to_f64(&p[k].value, p[k].error)?;
                    e[k] = nacre_exact::half_ulp(v[k]);
                }
                Some((v, e))
            }
        }
    }

    /// `places` **decimal places** per coordinate, or `None` when this realization does not
    /// determine them — the signal to realize again at more bits.
    pub fn to_decimal(&self, places: usize) -> Option<[String; 3]> {
        match &self.0 {
            Arm::Exact(n, d) => Some(core::array::from_fn(|k| {
                nacre_exact::decimals_of_ratio(&n[k], d, places)
            })),
            Arm::Approached(p) => {
                let mut out = [const { String::new() }; 3];
                for k in 0..3 {
                    out[k] = nacre_exact::round_to_digits(&p[k].value, p[k].error, places)?;
                }
                Some(out)
            }
        }
    }

    /// The coordinate as high-precision values at `bits` — an exact rational divided out at `bits`,
    /// an approached one as it stands — for a caller that carries the point on before reading it out
    /// once. `None` where a division leaves no bounded value.
    pub(crate) fn hp(&self, bits: usize) -> Option<[HpBounded; 3]> {
        match &self.0 {
            Arm::Approached(p) => Some(p.clone()),
            Arm::Exact(n, d) => {
                let d = HpBounded::of_bigint(d, bits);
                let mut out = Vec::with_capacity(3);
                for k in n {
                    out.push(HpBounded::of_bigint(k, bits).div(&d, bits)?);
                }
                out.try_into().ok()
            }
        }
    }

    /// True when the coordinate is an exact rational — every digit [`Self::to_decimal`] prints is
    /// then a digit of the point, not of an approximation to it.
    pub fn is_exact(&self) -> bool {
        matches!(self.0, Arm::Exact(..))
    }
}

/// Realize one vertex's coordinate from its definition.
pub fn realize_vertex(
    model: &Model,
    v: Handle<Vertex>,
    p: Precision,
) -> Result<Realization, RealizeError> {
    realize_vertex_of(model, model.vertex(v), p)
}

/// [`realize_vertex`] on a definition that has not been pushed yet — the road every vertex an
/// operation makes takes *before* it exists, so its cache is the realization from the start.
pub(crate) fn realize_vertex_of(
    model: &Model,
    def: &Vertex,
    p: Precision,
) -> Result<Realization, RealizeError> {
    realize_vertex_of_accel(model, def, p, &mut Accel::default())
}

/// [`realize_vertex_of`] with the accelerators ([`Accel`]): what it may read to go faster, and what
/// it learned that they could keep.
///
/// Only the fixed-precision road fills the prefix. A climb asks the same definition at rung after
/// rung, so whatever it learned at 128 bits is not what it returns, and filing the rung it happened
/// to pass through would put a value under a key the next reader asks at a different precision.
pub(crate) fn realize_vertex_of_accel(
    model: &Model,
    def: &Vertex,
    p: Precision,
    acc: &mut Accel<'_>,
) -> Result<Realization, RealizeError> {
    match p {
        Precision::Bits(bits) => build(model, def, bits, acc),
        Precision::NearestF64 => climb(model, def, |r| r.to_f64().map(|_| r)),
    }
}

/// **How deep a motion history the cheap road replays — a `cost` limit, not a precision rule.**
///
/// **That distinction is the whole of this constant, and collapsing it cost a cell.** The
/// guard this replaces read as *"past here the arithmetic cannot decide anyway"*, and measured,
/// that is **false**: 150 rational translations and 80 turns of 7° decide perfectly at 128 bits,
/// while a single 37° turn stops deciding past the 63rd. What a node costs in bits depends on its
/// **angle** (`Angle::cos_sin_rat` answers only 0/90/180/270 — Niven, so those add no
/// radius), not on how many nodes came before it. Precision is decided by the first rung's own
/// verdict; this number decides only **how much work a push is willing to do**.
///
/// **Where the value comes from** (measured: one vertex realized at 128 bits, 200
/// repetitions). The replay is linear at ~1.35 µs per node:
///
/// | depth | 1 | 128 | 192 | 208 | 224 | 256 |
/// |---|---|---|---|---|---|---|
/// | ms per vertex | 0.014 | 0.180 | **0.264** | 0.291 | 0.314 | 0.355 |
///
/// The budget is **one vertex stays under 0.3 ms**, which lands between 208 and 224. 192 sits
/// inside it with room for the instrument's own 4 % spread, and is 18× what an ordinary vertex
/// (depth ≤ 2) pays. Change the budget and the number follows — that is why the formula is
/// written here and not just the digits.
///
/// **And the value carries no correctness load.** Real models measure depth ≤ 2 (census rows by
/// their deepest chain: 345 at 0, 53 at 1, 3 at 2), so every value above 2 behaves identically on
/// them; what this decides is how much is done *eagerly*, at push time. Past it, on a chain that
/// has to be replayed, the construction's own figure stands, and a caller who wants the point exactly still has
/// [`realize_vertex`], which climbs.
///
/// **Not derived from [`crate::planes::JUDGE_PREC_CAP`].** That one caps the precision a
/// *judgement* will pay for and bites at roughly four thousand turns; this one caps what a *cache*
/// will pay for and bites two orders of magnitude earlier. Same kind of limit, different scale.
///
/// **The value survives the prefix accelerator — measured, not assumed.**
/// The expectation would be that this constant loses its ground: if a realization can
/// resume from a remembered prefix, one step should cost the same at any depth, and a budget in
/// milliseconds would hold everywhere. Measured (release, timing **one** transform at depth rather
/// than averaging a build, which halves every figure):
///
/// | depth | 190 | 1000 | 3000 | 4200 |
/// |---|---|---|---|---|
/// | ms per vertex, prefix hit | 0.044 | 0.187 | 0.583 | 0.826 |
/// | ms per vertex, prefix miss | 0.247 | 1.285 | 3.937 | 5.375 |
///
/// The miss column agrees with the 0.264 row above to within about 5 % (0.247 at depth 190, ~0.250
/// scaled to 192), which is what says the two instruments measure the same thing — two different
/// rigs landing on one number, not a reproduction to the digit. But the hit is **not** constant —
/// it grows linearly too, at about a sixth of the slope, so the 0.3 ms budget merely moves from
/// depth ~192 to ~1540. And the guard runs on the chain's depth **before** anything knows whether
/// a prefix will be there to hit, so it must bound the road it cannot rule out — the miss, which
/// the accelerator does not touch. ⇒ the derivation stands and the number does not move. What the
/// accelerator changes is the common case, not the worst one.
///
/// **It bounds a replay, not a depth.** A vertex whose chain's fold answers
/// ([`read_without_replay`]) is read at any depth: the fold was composed as each node was born, so
/// reading it costs the same under two nodes and under two thousand. Measured on 2000 recorded
/// quarter turns (release, same session): the build goes 65 → 100 ms, and every vertex past the
/// cap is its exact point instead of the construction's figure.
const CHEAP_REPLAY_COST_CAP: usize = 192;

/// [`realize_vertex_cache_accel`] with no accelerator — the question the push funnel asks, for an
/// instrument to hold the cache to ([`audit_vertex_caches`]). Nothing in the product asks it.
///
/// The door stays narrow on purpose: that question is about a coordinate, not about a side
/// table. Only the funnel — which holds `&mut Model` and therefore can act on it — takes the wider
/// one.
#[cfg(any(test, feature = "test-util"))]
pub fn realize_vertex_cache(
    model: &Model,
    def: &Vertex,
) -> Result<([f64; 3], [Mag; 3]), CacheDecline> {
    realize_vertex_cache_accel(model, def, &mut Accel::default())
}

/// **The realization [`build_three_plane`] reaches without replaying a chain** — an unmoved meet,
/// or one whose chain's fold answers; [`CacheDecline::CostCap`] where only a replay would. Asked of
/// the fold itself, not of whether the chain folds: a fold whose offset or point overflowed answers
/// nothing, and a replay would walk the whole history — the cost [`CHEAP_REPLAY_COST_CAP`] exists
/// to bound. A definition that names no point is refused as such, at any depth.
fn read_without_replay(model: &Model, def: &Vertex) -> Result<Realization, CacheDecline> {
    let (meet, frame) = match model.vertex_named_meet(def) {
        Some(NamedMeet::Point(meet, frame)) => (meet, frame),
        Some(NamedMeet::NoPoint) => return Err(CacheDecline::Cannot(RealizeError::NoPoint)),
        None => return Err(CacheDecline::CostCap),
    };
    let lifted = match frame {
        None => Some(meet.lift()),
        Some(node) => meet
            .narrow()
            .and_then(|&p| model.chain_point_rat(node, p).ok())
            .map(|w| MeetPoint::Narrow(w).lift()),
    };
    let (n, d) = lifted.ok_or(CacheDecline::CostCap)?;
    Ok(Realization(Arm::Exact(n, d)))
}

/// **The cache's own road** — what [`Model::vertex_point`] holds for every vertex an operation
/// makes: the definition realized on the ladder's first two rungs (the second only where the
/// first does not decide) and read out by [`Realization::to_f64`], or `None` where neither names an
/// `f64` (a realization that declines by name, an interval too wide at 256 bits) — or where the
/// road did not even walk, because a replay is deeper than [`CHEAP_REPLAY_COST_CAP`] is willing
/// to pay for.
///
/// Two rungs, deliberately: a coordinate a low rung decides is the same answer any higher rung
/// would give, so where this answers it agrees with [`realize_vertex`] at `NearestF64` bit for
/// bit; where it does not, the cost of climbing on every push is not paid, and the cache says so
/// by carrying the construction's figure instead.
///
/// The `Err` says **which** of the two roads was not taken, and that is what lets the funnel
/// below sort a vertex into [`PointCache::Ceiling`] (ask again, pay more) or
/// [`PointCache::Unrealized`] (there is no road, or no point to reach).
///
/// `acc` reports what the accelerator could keep ([`Accel`]).
pub(crate) fn realize_vertex_cache_accel(
    model: &Model,
    def: &Vertex,
    acc: &mut Accel<'_>,
) -> Result<([f64; 3], [Mag; 3]), CacheDecline> {
    // A carrier costs its own replay depth (`Model::plane_replay_depth`) — a nameless datum's comes
    // from its vertices' chains, not from a motion of its own.
    let deep = def
        .carriers()
        .any(|h| model.plane_replay_depth(h, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP);
    // **For a vertex, the cap bounds the nodes a replay walks, whichever road walks them.** The
    // shared-frame road replays one point through one chain; the mixed road ([`build_meet`])
    // replays three witness points through each carrier's chain, so under the same budget it
    // counts their sum. (The plane funnel guards the chain's depth instead — `push_plane_realized`
    // — and so does a seam met in the world, [`seam_point_met`]: three points through the
    // cylinder's chain and, for a cap without a world name, three through the cap's; the
    // per-carrier depth test above is its guard, `deep` sending it to `CostCap`. A pierce or
    // cylinder-pair point on its ruling, [`ruling_point`], replays the ruling's foot and the
    // axis through the cylinder's chain and the plane as a seam's cap is: the same per-carrier
    // test, and `meet_road_over_cap` on their sum.)
    if !deep && meet_road_over_cap(model, def) {
        return Err(CacheDecline::CostCap);
    }
    let r = if deep {
        read_without_replay(model, def)?
    } else {
        // The cheap budget's two rungs — the ones a surface's and an edge's push pay too.
        let [first_rung, second_rung] = Budget::Cheap.rungs() else {
            unreachable!("the cheap budget is two rungs")
        };
        // A first rung that could not decide (`Undecided` — a seam met after a long chain) is the
        // second rung's business, as a first rung whose interval names no `f64` is.
        let first = match realize_vertex_of_accel(model, def, Precision::Bits(*first_rung), acc) {
            Err(RealizeError::Undecided) => None,
            other => Some(other.map_err(CacheDecline::Cannot)?),
        };
        // **A second rung, and why 256.** A coordinate that is not `0` loses about a bit per
        // turn off the quarters, and the cost cap stops the replay at 192 nodes, so 256 bits keep
        // more than an `f64`'s 53 inside the cap. A coordinate that is exactly `0` needs its radius
        // under the coincidence limit (`2⁻¹⁸⁰`), which 256 bits reach through some sixty to eighty such
        // turns (about 76 at a bit a turn; a 37°-and-back fixture decides at 60 and not at 80);
        // deeper, it stays `Ceiling` until the paid door climbs. The second rung files nothing
        // (`&mut None`): the first rung's prefix is the one the next generation asks for.
        if let Some(first) = first.filter(|f| f.is_exact() || f.to_f64().is_some()) {
            first
        } else {
            let mut second = Accel {
                prefix: None,
                planes: acc.planes.as_deref_mut(),
            };
            realize_vertex_of_accel(model, def, Precision::Bits(*second_rung), &mut second)
                .map_err(CacheDecline::Cannot)?
        }
    };
    r.to_f64().ok_or(CacheDecline::Cannot(match r.is_exact() {
        // An exact value no `f64` names: more bits are not the missing thing.
        true => RealizeError::Unrepresentable,
        // The interval was still too wide at the first rung: more bits are exactly the thing.
        false => RealizeError::Undecided,
    }))
}

/// Push a vertex whose cache is **realized from its definition** — the one road every vertex an
/// operation makes takes, so `Model::vertex_point` is the realization's memo from the moment the
/// vertex exists: the cache is what the realization produced, never a second truth.
///
/// `figure` is the coordinate the construction site computed, and it stands wherever
/// [`realize_vertex_cache_accel`] declines — but the *variant* is this funnel's to choose, not the
/// caller's ([`point_cache`]).
pub(crate) fn push_vertex_realized(
    model: &mut Model,
    def: Vertex,
    figure: PointCache,
    link: ChainLink,
) -> Handle<Vertex> {
    let mut acc = Accel::default();
    let Ok(cache) = point_cache_accel(
        model,
        &def,
        || Ok::<_, core::convert::Infallible>(*figure.value()),
        &mut acc,
    );
    // **Take what was used and leave what was made** — the handover that keeps the table at one
    // live generation. A vertex minted here rather than carried forward files nothing: nobody will
    // ever ask for its prefix, and an entry no reader can hit is a leak with a slow fuse.
    if let (ChainLink::Extends, Some(w)) = (link, acc.prefix) {
        model.hand_over_prefix_hp(w.used, w.key, w.value);
    }
    model.push_vertex(def, cache)
}

/// Push a vertex with the cache [`point_cache`] already chose **for this very definition** — the
/// funnel's answer, asked once by whoever needed the coordinate first (the seam table), so the
/// minting does not pay the realization a second time. Never a figure: a cache from anywhere else
/// goes through [`push_vertex_realized`].
pub(crate) fn push_vertex_prerealized(
    model: &mut Model,
    def: Vertex,
    cache: PointCache,
) -> Handle<Vertex> {
    model.push_vertex(def, cache)
}

/// **The cache a vertex with this definition receives** — asked before anything is pushed, by
/// whoever needs the coordinate first: the seam table realizes a node from the definition the
/// minting will push, so the arrangement's point and the model's cache are one answer.
///
/// `planes` is the batch's plane memo ([`PlaneMemo`]) — a caller asking this of many vertices on
/// one model holds one, so a carrier plane shared by many corners is realized once.
///
/// `figure` is asked only where the road declines, and its error is the caller's: a
/// construction figure the caller cannot produce either (the seam table's plane-cache solve on
/// planes whose caches are parallel) is a refusal of its own, not a cache.
///
/// **An exhaustive `match`, so a new reason cannot be folded silently into an old name.** The
/// two reasons that mean "ask again and pay more" become [`PointCache::Ceiling`]; everything else
/// means no realization can stand behind the coordinate, and becomes [`PointCache::Unrealized`] —
/// the kernel has no road, or the definition names no point at all ([`RealizeError::NoPoint`], a
/// producer's bug `validate` reports). That split exists for the reader: "this model is expensive"
/// and "this cannot be realized" are different reports, and a single label would hide the second
/// behind the first.
pub(crate) fn point_cache<E>(
    model: &Model,
    def: &Vertex,
    planes: &mut PlaneMemo,
    figure: impl FnOnce() -> Result<Point3, E>,
) -> Result<PointCache, E> {
    let mut acc = Accel {
        prefix: None,
        planes: Some(planes),
    };
    point_cache_accel(model, def, figure, &mut acc)
}

/// [`point_cache`] with the accelerators ([`Accel`]) — the funnel's form.
fn point_cache_accel<E>(
    model: &Model,
    def: &Vertex,
    figure: impl FnOnce() -> Result<Point3, E>,
    acc: &mut Accel<'_>,
) -> Result<PointCache, E> {
    Ok(match realize_vertex_cache_accel(model, def, acc) {
        Ok((coord, bound)) => PointCache::Realized {
            value: Point3::from_array(coord),
            bound,
        },
        // Bits or cost — either way a paid realization can still answer.
        Err(CacheDecline::CostCap | CacheDecline::Cannot(RealizeError::Undecided)) => {
            PointCache::Ceiling { value: figure()? }
        }
        Err(CacheDecline::Cannot(
            RealizeError::NoMeet
            | RealizeError::NoPoint
            | RealizeError::NoMotionChain
            | RealizeError::NoCurvedPoint
            | RealizeError::Unrepresentable,
        )) => PointCache::Unrealized { value: figure()? },
    })
}

/// Push a plane whose cache is **realized from its truth** where the model cannot derive one — the
/// plane twin of [`push_vertex_realized`], and the road every constructed plane takes.
///
/// The push door derives a plane's cache itself wherever the plane has a world name (unmoved, or
/// carried by a chain that folds) and its truth places its first point. What it cannot name is a
/// plane with no world name — under a turn off the quarters, or carried by a frame off the
/// rationals — and there `figure` — the construction's own `f64` — stands. So the figure is pushed as **not yet asked** ([`CacheStanding::Unrealized`]),
/// and whatever the door did not derive is realized from the pushed truth and raised
/// ([`raise_surface_cache`]) — the door decides what it can first, so «the truth answers here» is
/// spelled in `nacre-topo` alone. Each half on its own ([`plane_realization`]):
/// * **Anchor** — the truth's first point replayed through the chain: the same point the door
///   anchors a named plane at, so the two kinds of plane agree about where a cache is pinned.
/// * **Normal** — the pre-motion name's normal carried by the chain (the difference of the
///   replayed origin and name vector — the translation cancels) times the name's sense against
///   the points and the chain's parity, normalized. A pre-motion name wider than `Rat` has no
///   vector to replay, so its normal is the one the three replayed points span
///   ([`nacre_judge::plane_hp`]) — the same plane, and where both roads decide the same bits
///   (measured on 21,543 narrow names); not the road for every plane, because at 256 bits it
///   leaves undecided 226 normals the name road decides.
///
/// Both are read out by [`Realization::to_f64`] at 128 bits and then 256, so a component that is
/// exactly `0` is `+0.0`. Where a half does not answer, `figure`'s half stands, and the cache says
/// so ([`CacheStanding::Ceiling`]): a replay past [`CHEAP_REPLAY_COST_CAP`] (both halves),
/// undecided at 256 (that half). The refine door ([`refine_caches`]) pays for those.
///
/// **What the anchor buys** (measured over the suite, 21,769 planes whose normal this realizes):
/// the producer's anchor is more than an ulp off the true plane for 6,933 of them and up to 37 ulps
/// — a moved plane's figure is the previous cache moved in `f64`, so the rounding accumulates with
/// each generation — and the realized one is within an ulp for all of them.
///
/// Not the rejected road (design 「가지 말 것」: realizing such a plane by replaying its three
/// points in `f64`, which was measured further from the truth than the producer's figure): this
/// realizes at 128 or 256 bits and rounds once.
///
/// **The guard is the chain's depth, not the nodes replayed.** Three points walk the chain (the
/// anchor, the origin, the name vector — or the three stated points), so a plane under 192 nodes
/// costs up to three such
/// replays — where the vertex road's mixed arm counts the sum against the same cap
/// ([`meet_road_over_cap`]). Counting the sum here would send the 5,976 planes the suite realizes
/// at depths 65–192 back to `figure` (measured).
pub(crate) fn push_plane_realized(
    model: &mut Model,
    figure: nacre_geom::Plane,
    points: [[nacre_exact::Rat; 3]; 3],
    motion: Option<Handle<nacre_topo::MotionNode>>,
    sense: nacre_topo::Orientation,
) -> (Handle<Surface>, bool) {
    let out = model.push_plane(figure, points, motion, sense);
    raise_surface_cache(model, out.0, Budget::Cheap);
    out
}

/// [`push_plane_realized`] for a plane stated through three vertices: the door derives what the
/// vertices' rational meets let it; the rest is realized from the same meets (or, where they are
/// wider than `Rat`, from the first vertex's own realization and the plane's witness triangle).
pub(crate) fn push_plane_through_realized(
    model: &mut Model,
    figure: nacre_geom::Plane,
    vertices: [Handle<Vertex>; 3],
    motion: Option<Handle<nacre_topo::MotionNode>>,
    sense: nacre_topo::Orientation,
) -> (Handle<Surface>, bool) {
    let out = model.push_plane_through(figure, vertices, motion, sense);
    raise_surface_cache(model, out.0, Budget::Cheap);
    out
}

/// Push a cylinder whose cache is **realized from its truth** where the model cannot derive one —
/// the cylinder twin of [`push_plane_realized`], and the road every constructed cylinder takes.
///
/// The push door derives a cylinder's cache itself wherever the cylinder is stated in the world
/// (unmoved, or carried by a chain that folds). What it cannot state is a cylinder with no world
/// statement — under a turn off the quarters, or carried by a frame off the rationals; that cache
/// is realized from the chain ([`world_cylinder_hp`]): the
/// origin, the unit axis and the unit `ref_dir` replayed at 128 or 256 bits and each rounded once;
/// the radius is the statement's (the chain is an isometry). The same guard as the plane's: a chain
/// deeper than [`CHEAP_REPLAY_COST_CAP`] keeps `figure`, as does one the two rungs leave undecided,
/// and the cache says so.
pub(crate) fn push_cylinder_realized(
    model: &mut Model,
    figure: nacre_geom::Cylinder,
    def: nacre_topo::CylinderDef,
    motion: Option<Handle<nacre_topo::MotionNode>>,
) -> Handle<Surface> {
    let h = model.push_cylinder(figure, def, motion);
    raise_surface_cache(model, h, Budget::Cheap);
    h
}

/// **Realize what a surface's cache does not know yet, on `budget`, and raise it** — at birth (a
/// funnel's `Unrealized`, not yet asked) and at the refine door (`Ceiling`). A `Realized` cache is
/// left as it is; a cache only comes to know more ([`Model::refine_surface_cache`]).
///
/// Returns what the realization itself came to — `None` for no road at all. That is the honest
/// count for a caller: a cache whose standing could not rise (it never falls) still says by this
/// whether the paid road ran out or found no road.
pub(crate) fn raise_surface_cache(
    model: &mut Model,
    h: Handle<Surface>,
    budget: Budget,
) -> Option<CacheStanding> {
    let now = model.surface_cache_standing(h);
    if now == CacheStanding::Realized {
        return Some(now);
    }
    let realized = surface_realization(model, h, budget)?;
    let knew = realized.standing();
    let figure = realized.to_geom();
    if knew > now || surface_bits(&figure) != surface_bits(&model.surface_cache(h).to_geom()) {
        // A realization that knows less than the cache keeps the cache's own word on the new
        // figure. The cache is below `Realized` here, so that word is `Ceiling` over a realization
        // with no road, and no bound can be carried over to a figure it did not speak of.
        let cache = match (knew >= now, realized) {
            (true, realized) => realized,
            (false, SurfaceKindCache::Plane(c)) => {
                SurfaceKindCache::Plane(Cache::Ceiling { value: *c.value() })
            }
            (false, SurfaceKindCache::Cylinder(c)) => {
                SurfaceKindCache::Cylinder(Cache::Ceiling { value: *c.value() })
            }
        };
        model.refine_surface_cache(h, cache);
    }
    Some(knew)
}

/// A surface cache's bits, for «did it change» — `f64`'s `==` takes `-0.0` for `+0.0`, and a
/// realization's zero is `+0.0` on purpose.
fn surface_bits(s: &nacre_geom::Surface) -> Vec<u64> {
    let v = |x: [f64; 3]| x.map(f64::to_bits);
    match s {
        nacre_geom::Surface::Plane(p) => {
            [v(p.origin().as_array()), v(p.normal().as_array())].concat()
        }
        nacre_geom::Surface::Cylinder(c) => [
            v(c.axis().origin().as_array()).to_vec(),
            v(c.axis().direction().as_array()).to_vec(),
            v(c.ref_dir().as_array()).to_vec(),
            vec![c.radius().to_bits()],
        ]
        .concat(),
    }
}

/// **One part of a surface realized** — its `f64`, the proven bound of each component, and, in a
/// test build, the interval it was read out of (`None` where the part was read from a cache, not
/// realized here) — what `audit_surface_bound` holds a cache's bound to.
#[derive(Clone)]
struct Read {
    value: [f64; 3],
    bound: [Mag; 3],
    #[cfg(any(test, feature = "test-util"))]
    interval: Option<[HpBounded; 3]>,
}

/// **A surface's cache realized from its truth on `budget`**, the parts that do not answer kept
/// from the cache as it stands — with the standing that earns, and the bound of every part when
/// all of them answered. `None` where nothing can be realized at all (no road: an unreadable chain,
/// a witness that does not stand). A part's bound is the one [`Realization::to_f64`] proves, or a
/// vertex cache's where the plane's anchor is that vertex (`plane_realization`).
pub(crate) fn surface_realization(
    model: &Model,
    h: Handle<Surface>,
    budget: Budget,
) -> Option<SurfaceKindCache> {
    match (model.surface(h), model.surface_cache(h)) {
        (Surface::Plane { .. }, SurfaceCache::Plane { cache: now, .. }) => {
            let (anchor, normal) = plane_realization(model, h, budget)?;
            let now = now.value();
            let at = match &anchor {
                Road::Realized(a) => Point3::from_array(a.value),
                _ => now.origin(),
            };
            let along = match &normal {
                Road::Realized(n) => nacre_math::Vector3::from_array(n.value),
                _ => now.normal(),
            };
            let value = nacre_geom::Plane::from_point_unit_normal(at, along);
            let known = anchor.and(normal).map(|(a, n)| PlaneBound {
                anchor: a.bound,
                normal: n.bound,
            });
            Some(SurfaceKindCache::Plane(Cache::known(value, known)))
        }
        (Surface::Cylinder { def, motion }, SurfaceCache::Cylinder { cache: now }) => {
            match cylinder_realization(model, def, *motion, budget) {
                Road::Realized(c) => Some(SurfaceKindCache::Cylinder(Cache::Realized {
                    value: c.cylinder,
                    bound: c.bound,
                })),
                Road::Ceiling => Some(SurfaceKindCache::Cylinder(Cache::Ceiling {
                    value: *now.value(),
                })),
                Road::Unrealized => None,
            }
        }
        _ => None,
    }
}

/// **A surface's cache as the push funnel would leave it now** — the question the census asks of
/// every surface to hold the cache and its standing to the funnel's answer (the twin of
/// [`realize_vertex_cache`] for vertices). `None` where there is no road.
///
/// The funnel's first step is the push door's own derivation, which reads a chain that folds at
/// any depth, where the cheap road stops at its cost cap. So a cache the model calls `Realized` is
/// held to the paid realization — correctly rounded, so the same bits wherever both answer — and
/// only the rest to the cheap road.
#[cfg(any(test, feature = "test-util"))]
pub fn realize_surface_cache(
    model: &Model,
    h: Handle<Surface>,
) -> Option<(nacre_geom::Surface, CacheStanding)> {
    let budget = match model.surface_cache_standing(h) {
        CacheStanding::Realized => Budget::Paid,
        CacheStanding::Ceiling | CacheStanding::Unrealized => Budget::Cheap,
    };
    surface_realization(model, h, budget).map(|c| (c.to_geom(), c.standing()))
}

/// **Whether a realized surface cache's bound survives its truth** — the lock on [`PlaneBound`]
/// and [`CylinderBound`]: the surface's road is walked again at 1024 bits, and the cache fails
/// where a number of it is proven further from that interval than its bound says. `Some(true)` — no number
/// is; `Some(false)` — one is; `None` — nothing to hold it to (the cache is not realized, the road
/// does not answer at that rung, or a part was read from a vertex's cache rather than realized).
///
/// One-sided, as a violation in `nacre-validate` is: a bound wider than it needs to be passes.
/// Not equality with the funnel's own bound either — the push door's exact zero bounds to the
/// smallest normal and the funnel's to its interval's reach, both sound and different.
#[cfg(any(test, feature = "test-util"))]
pub fn audit_surface_bound(model: &Model, h: Handle<Surface>) -> Option<bool> {
    const BITS: usize = LADDER[3];
    let past = |v: f64, truth: &HpBounded, bound: Mag| -> Option<bool> {
        let gap = HpBounded::of_f64(v, BITS)?.sub(truth, BITS);
        Some(
            gap.abs_lower_f64()
                .is_some_and(|g| nacre_exact::MagLo::of(g).exceeds(bound)),
        )
    };
    let past3 = |v: [f64; 3], truth: &[HpBounded; 3], bound: &[Mag; 3]| -> Option<bool> {
        let mut any = false;
        for k in 0..3 {
            any |= past(v[k], &truth[k], bound[k])?;
        }
        Some(any)
    };
    match (model.surface(h), model.surface_cache(h)) {
        (
            Surface::Plane { .. },
            SurfaceCache::Plane {
                cache:
                    Cache::Realized {
                        value: plane,
                        bound: PlaneBound { anchor, normal },
                    },
                ..
            },
        ) => {
            let (Road::Realized(a), Road::Realized(n)) =
                plane_realization(model, h, Budget::Audit)?
            else {
                return None;
            };
            let off = past3(plane.origin().as_array(), a.interval.as_ref()?, anchor)?
                || past3(plane.normal().as_array(), n.interval.as_ref()?, normal)?;
            Some(!off)
        }
        (
            Surface::Cylinder { def, motion },
            SurfaceCache::Cylinder {
                cache:
                    Cache::Realized {
                        value: cylinder,
                        bound:
                            CylinderBound {
                                origin,
                                axis,
                                ref_dir,
                                radius,
                            },
                    },
            },
        ) => {
            let Road::Realized(c) = cylinder_realization(model, def, *motion, Budget::Audit) else {
                return None;
            };
            let (o, d, e, r) = &c.interval;
            let off = past3(cylinder.axis().origin().as_array(), o, origin)?
                || past3(cylinder.axis().direction().as_array(), d, axis)?
                || past3(cylinder.ref_dir().as_array(), e, ref_dir)?
                || past(cylinder.radius(), r, *radius)?;
            Some(!off)
        }
        _ => None,
    }
}

/// A cylinder realized: the cache, the proven bound of its parts, and — in a test build, for
/// `audit_surface_bound` — the intervals of its origin, unit axis, unit `ref_dir` and radius.
struct CylinderRead {
    cylinder: nacre_geom::Cylinder,
    bound: CylinderBound,
    #[cfg(any(test, feature = "test-util"))]
    interval: ([HpBounded; 3], [HpBounded; 3], [HpBounded; 3], HpBounded),
}

/// The cache [`push_cylinder_realized`] describes, on `budget`'s rungs.
fn cylinder_realization(
    model: &Model,
    def: &nacre_topo::CylinderDef,
    motion: Option<Handle<nacre_topo::MotionNode>>,
    budget: Budget,
) -> Road<CylinderRead> {
    // No road, read off the statement before any cost is weighed.
    let Some(statement) = CylinderStatement::read(def) else {
        return Road::Unrealized;
    };
    if budget == Budget::Cheap
        && motion.is_some_and(|leaf| model.chain_deeper_than(leaf, CHEAP_REPLAY_COST_CAP))
    {
        return Road::Ceiling;
    }
    let read = |v: [HpBounded; 3]| Realization(Arm::Approached(v)).to_f64();
    // The radius is the statement's (the chain is an isometry), its `f64` a correct rounding.
    let radius = def.radius_f64();
    for &bits in budget.rungs() {
        let Some(hp) = world_cylinder_hp(model, def, &statement, motion, bits) else {
            return Road::Unrealized;
        };
        let frame = (|| {
            let unit_axis = unit(hp.axis, bits)?;
            #[cfg(any(test, feature = "test-util"))]
            let kept = (hp.origin.clone(), unit_axis.clone());
            let (origin, origin_bound) = read(hp.origin)?;
            let (axis, axis_bound) = read(unit_axis)?;
            let unit_seam = unit(hp.seam, bits)?;
            #[cfg(any(test, feature = "test-util"))]
            let kept_seam = unit_seam.clone();
            let (ref_dir, ref_dir_bound) = read(unit_seam)?;
            let cylinder = nacre_geom::Cylinder::from_unit_frame(
                Point3::from_array(origin),
                nacre_math::Vector3::from_array(axis),
                nacre_math::Vector3::from_array(ref_dir),
                radius,
            )?;
            #[cfg(any(test, feature = "test-util"))]
            let interval = {
                let r2 = HpBounded::of_rat(def.r2().narrow()?, bits);
                (kept.0, kept.1, kept_seam, r2.mul(&r2.inv_sqrt(bits)?, bits))
            };
            Some(CylinderRead {
                cylinder,
                bound: CylinderBound {
                    origin: origin_bound,
                    axis: axis_bound,
                    ref_dir: ref_dir_bound,
                    radius: nacre_exact::half_ulp(radius),
                },
                #[cfg(any(test, feature = "test-util"))]
                interval,
            })
        })();
        if let Some(c) = frame {
            return Road::Realized(c);
        }
    }
    Road::Ceiling
}

/// **A cylinder in the world, carried by its motion chain at `bits`** — what both the cylinder
/// cache ([`push_cylinder_realized`]) and the seam vertex of a moved cylinder read.
#[derive(Clone)]
pub(crate) struct CylinderHp {
    /// The statement's origin, replayed.
    pub(crate) origin: [HpBounded; 3],
    /// The axis as replayed: `R(o + dir) − R(o)`, of the statement's length `|dir|`.
    pub(crate) axis: [HpBounded; 3],
    /// The seam direction scaled to the radius: `r·ê` for `ê` the unit part of `ref_dir` across
    /// the axis — so `origin + seam` is the seam's point on the rim through the origin.
    pub(crate) seam: [HpBounded; 3],
}

/// [`CylinderHp`] for the statement `def` under `motion` (`None`: the statement is the world).
///
/// **A direction is the difference of two replayed points.** The chain is affine — turns,
/// translations, reflections, frames — so the image of a direction `v` is `R(o + v) − R(o)`: the
/// translation cancels, which is how the plane funnel carries a name's normal
/// ([`carried_name_normal`]). Replaying `v` as if it were a point would carry the translation
/// into the direction.
///
/// `statement` is `def`'s rationals ([`CylinderStatement::read`]), so this refuses only where the
/// chain cannot be read — the caller keeps what it had.
fn world_cylinder_hp(
    model: &Model,
    def: &nacre_topo::CylinderDef,
    statement: &CylinderStatement,
    motion: Option<Handle<nacre_topo::MotionNode>>,
    bits: usize,
) -> Option<CylinderHp> {
    let chain = cylinder_chain(model, motion)?;
    let (origin, axis) = axis_hp(def, &statement.axis_tip, &chain, bits)?;
    let across = replayed_offset(&statement.seam_tip, &origin, &chain, bits)?;
    // `r / |e₁|` read as `√(r² / e₁·e₁)` — one rational under one root.
    let q = HpBounded::of_rat(statement.q, bits);
    let k = q.mul(&q.inv_sqrt(bits)?, bits);
    let seam = core::array::from_fn(|i| across[i].mul(&k, bits));
    Some(CylinderHp { origin, axis, seam })
}

/// A cylinder's motion chain, root to leaf (empty for a statement in the world) — `None` where it
/// cannot be read.
fn cylinder_chain(
    model: &Model,
    motion: Option<Handle<nacre_topo::MotionNode>>,
) -> Option<Vec<nacre_judge::MoveNode>> {
    match motion {
        Some(leaf) => motion_chain(model, leaf),
        None => Some(Vec::new()),
    }
}

/// **What a cylinder statement says in rationals, read before any chain is walked** — the tips
/// whose images give the axis and the seam direction, and the square of the factor that scales the
/// seam's direction to the radius. Every road asks it before weighing a cost, so a refusal the
/// statement alone shows is never filed as a cost, and [`world_cylinder_hp`] uses what was asked.
struct CylinderStatement {
    /// `o + dir` ([`axis_tip`]).
    axis_tip: [nacre_exact::Rat; 3],
    /// `o + e₁`, `e₁ = (dir·dir)·ref_dir − (ref_dir·dir)·dir` the part of `ref_dir` across the axis.
    seam_tip: [nacre_exact::Rat; 3],
    /// `r² / (e₁·e₁)`.
    q: nacre_exact::Rat,
}

impl CylinderStatement {
    /// `def`'s rationals — `None` where `e₁`, its square, `r² / e₁·e₁` or a tip leaves `Rat`, or
    /// `r²` is wider than `Rat`.
    fn read(def: &nacre_topo::CylinderDef) -> Option<Self> {
        let e1 = perp_component(&def.ref_dir(), &def.dir())?;
        let ee = nacre_exact::dot3_rat(&e1, &e1)?;
        let q = def
            .r2()
            .narrow()?
            .checked_mul(nacre_exact::Rat::new(ee.denom(), ee.numer())?)?;
        Some(CylinderStatement {
            axis_tip: axis_tip(def)?,
            seam_tip: tip(def, &e1)?,
            q,
        })
    }
}

/// `o + dir` — the tip [`axis_hp`] replays, `None` where it leaves `Rat`. The part of
/// [`CylinderStatement`] a road that reads only the axis asks before its cost.
fn axis_tip(def: &nacre_topo::CylinderDef) -> Option<[nacre_exact::Rat; 3]> {
    tip(def, &def.dir())
}

/// `o + v` for the statement's origin `o`.
fn tip(def: &nacre_topo::CylinderDef, v: &[nacre_exact::Rat; 3]) -> Option<[nacre_exact::Rat; 3]> {
    let o = def.origin();
    Some([
        o[0].checked_add(v[0])?,
        o[1].checked_add(v[1])?,
        o[2].checked_add(v[2])?,
    ])
}

/// **A cylinder's axis in the world at `bits`** — the statement's origin replayed through `chain`,
/// and the axis as replayed, `R(o + dir) − R(o)` ([`world_cylinder_hp`]'s rule for a direction),
/// `axis_tip` being `o + dir` ([`axis_tip`]).
fn axis_hp(
    def: &nacre_topo::CylinderDef,
    axis_tip: &[nacre_exact::Rat; 3],
    chain: &[nacre_judge::MoveNode],
    bits: usize,
) -> Option<([HpBounded; 3], [HpBounded; 3])> {
    let origin = replay(WitnessPoint::at(def.origin()), chain)?.coord_hp(bits);
    let axis = replayed_offset(axis_tip, &origin, chain, bits)?;
    Some((origin, axis))
}

/// The image of the direction `v` under `chain`, as the difference of two replayed points:
/// `R(o + v) − R(o)`, given the tip `o + v` and `R(o)` already in hand as `origin`.
fn replayed_offset(
    tip: &[nacre_exact::Rat; 3],
    origin: &[HpBounded; 3],
    chain: &[nacre_judge::MoveNode],
    bits: usize,
) -> Option<[HpBounded; 3]> {
    let p = replay(WitnessPoint::at(*tip), chain)?.coord_hp(bits);
    Some(core::array::from_fn(|k| p[k].sub(&origin[k], bits)))
}

/// **Where the line `point + s·dir` crosses the plane `n·x + c = 0`**, at `bits` — `None` where
/// `n·dir` is not apart from zero at these bits (a long chain spends a bit a turn, and the caller
/// climbs). The one spelling of a seam point's and a rim centre's meet with their cap.
fn line_meets_plane_hp(
    point: &[HpBounded; 3],
    dir: &[HpBounded; 3],
    plane: &[HpBounded; 4],
    bits: usize,
) -> Option<[HpBounded; 3]> {
    let [n @ .., c] = plane;
    // `point − s·dir` lies on the plane for `s = (n·point + c) / (n·dir)`.
    let s = nacre_exact::dot3_hp(n, point, bits)
        .add(c, bits)
        .div(&nacre_exact::dot3_hp(n, dir, bits), bits)?;
    Some(core::array::from_fn(|k| {
        point[k].sub(&s.mul(&dir[k], bits), bits)
    }))
}

/// A plane cache's two halves, realized on their own: the anchor, then the unit normal.
type PlaneHalves = (Road<Read>, Road<Read>);

/// The anchor and normal [`push_plane_realized`] describes, each half on its own — `None` where the
/// plane has no road at all (its points span nothing, or its chain cannot be read).
fn plane_realization(model: &Model, h: Handle<Surface>, budget: Budget) -> Option<PlaneHalves> {
    let Surface::Plane {
        points,
        motion,
        sense,
    } = model.surface(h)
    else {
        return None;
    };
    let (motion, sense) = (*motion, *sense);
    // The statement's points: a `Known` plane's own, a `Through` plane's vertex meets in the frame
    // they meet in (which the plane's motion continues). A mixed-frame `Through` has none, and no
    // name: its vertices are each placed by their own chain, and it takes its own road.
    let meets: [MeetPoint; 3] = match points {
        nacre_topo::PlanePoints::Known(p) => p.map(MeetPoint::Narrow),
        nacre_topo::PlanePoints::Through(vs) => match model.through_meets(*vs) {
            Some((m, _)) => m,
            None => return Some(nameless_halves(model, h, vs[0], motion, budget)),
        },
    };
    let name = model.surface_name(h);
    let narrow_meets = meets.each_ref().map(|m| m.narrow().copied());
    // Which halves have a road is read off the statement before any cost is weighed, so a cache
    // that stops on cost is one a paid realization can answer (`CacheStanding::Ceiling`'s word):
    // the anchor needs its first meet narrow, or — nothing having moved the plane since — the first
    // vertex itself; the normal needs a narrow name, or three narrow meets to span it.
    let anchor_road = narrow_meets[0].is_some()
        || (motion.is_none() && matches!(points, nacre_topo::PlanePoints::Through(_)));
    let normal_road = match name {
        Some(n) => n.narrow().is_some() || narrow_meets.iter().all(Option::is_some),
        None => false,
    };
    let road = |r: bool| if r { Road::Ceiling } else { Road::Unrealized };
    if budget == Budget::Cheap
        && model.plane_replay_depth(h, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP
    {
        return Some((road(anchor_road), road(normal_road)));
    }
    let chain = match motion {
        Some(leaf) => motion_chain(model, leaf)?,
        None => Vec::new(),
    };
    let rungs = budget.rungs();
    let realize_point = |p: &WitnessPoint| on_rungs(rungs, |bits| Some(p.coord_hp(bits)));
    let anchor = match (narrow_meets[0], points) {
        (Some(p0), _) => match replay(WitnessPoint::at(p0), &chain) {
            Some(p) => Road::from_stopped(realize_point(&p)),
            None => Road::Unrealized,
        },
        // A meet wider than `Rat` has no point to replay; where nothing moved the plane since,
        // the first vertex's own realization is that point.
        (None, nacre_topo::PlanePoints::Through(vs)) if motion.is_none() => {
            match model.vertex_cache(vs[0]) {
                PointCache::Realized {
                    value: coord,
                    bound,
                } => Road::Realized(Read {
                    value: coord.as_array(),
                    bound: *bound,
                    #[cfg(any(test, feature = "test-util"))]
                    interval: None,
                }),
                PointCache::Ceiling { .. } => Road::Ceiling,
                PointCache::Unrealized { .. } => Road::Unrealized,
            }
        }
        (None, _) => Road::Unrealized,
    };
    // The normal is the name's, carried — never a judging witness's span: a named plane's
    // witness may be its frame's probes, whose turn is the frame's and not the statement's.
    let Some(name) = name else {
        return Some((anchor, Road::Unrealized));
    };
    let normal = match name.narrow() {
        Some(&n) => carried_name_normal(name, n, &meets, sense, &chain, rungs),
        // A name wider than `Rat` has no vector to replay: the statement's own three points span
        // the normal, in their order, where they fit a witness base.
        None => match narrow_meets {
            [Some(a), Some(b), Some(c)] => {
                match crate::rotated_vertex::replayed_triangle([a, b, c], &chain) {
                    Some(tri) => Road::from_stopped(spanned_normal(&tri, sense, rungs)),
                    None => Road::Unrealized,
                }
            }
            _ => Road::Unrealized,
        },
    };
    Some((anchor, normal))
}

/// **A nameless `Through` plane's halves** — the plane its witness triangle spans
/// ([`crate::rotated_vertex::plane_witness`], the triangle the judging table winds), facing the way
/// that triangle's `turn` says, and anchored at its first defining point: `first`, realized from its
/// definition and carried through the plane's own chain (the producer anchors there too —
/// `FrameThrough::anchor_approx`).
///
/// Not the rejected «spread a judging witness into the cache's normal» (design 「가지 말 것」):
/// that draft multiplied `sense` onto a frame's probes, whose turn is the frame's, not the
/// statement's. `turn` is the sign the witness comes with — `sense` for the statement's own points,
/// the frame's relation to the facing for probes — the one the judging table winds by at every
/// boolean. A named plane carries its name's normal instead ([`carried_name_normal`]).
///
/// The cost cap counts what this replays: the plane's own chain and its vertices' carriers'
/// ([`Model::plane_replay_depth`]).
fn nameless_halves(
    model: &Model,
    h: Handle<Surface>,
    first: Handle<Vertex>,
    motion: Option<Handle<nacre_topo::MotionNode>>,
    budget: Budget,
) -> PlaneHalves {
    if budget == Budget::Cheap
        && model.plane_replay_depth(h, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP
    {
        return (Road::Ceiling, Road::Ceiling);
    }
    let (Some(w), Some(chain)) = (
        crate::rotated_vertex::plane_witness(model, h),
        match motion {
            Some(leaf) => motion_chain(model, leaf),
            None => Some(Vec::new()),
        },
    ) else {
        return (Road::Unrealized, Road::Unrealized);
    };
    let rungs = budget.rungs();
    let facing = if w.turn < 0 {
        nacre_topo::Orientation::Reversed
    } else {
        nacre_topo::Orientation::Forward
    };
    let normal = Road::from_stopped(spanned_normal(&w.points, facing, rungs));
    let anchor = Road::from_stopped(on_rungs(rungs, |bits| {
        let p = build(model, model.vertex(first), bits, &mut Accel::default())
            .ok()?
            .hp(bits)?;
        Some(nacre_judge::fold_suffix(p, &chain, bits))
    }));
    (anchor, normal)
}

/// The plane's unit normal from its (narrow) pre-motion name `n`, carried by `chain`.
fn carried_name_normal(
    name: &nacre_exact::PlaneName,
    n: [nacre_exact::Rat; 4],
    points: &[MeetPoint; 3],
    sense: nacre_topo::Orientation,
    chain: &[nacre_judge::MoveNode],
    rungs: &[usize],
) -> Road<Read> {
    let zero = [nacre_exact::Rat::from_int(0); 3];
    let Some(along) = nacre_exact::name_along_points(name, points.each_ref()) else {
        return Road::Unrealized;
    };
    // The way the plane faces, in the frame its points are written in: the name's normal when it
    // runs with the points' turn times the sense, and a reflection in the chain turns it again.
    let facing = if along { sense.sign() } else { -sense.sign() };
    let turned = facing * nacre_judge::chain_parity(chain) < 0;
    let tip = [n[0], n[1], n[2]];
    // `tail → head` is the carried normal; swapping them negates it exactly.
    let (tail, head) = if turned { (tip, zero) } else { (zero, tip) };
    let (Some(tail), Some(head)) = (
        replay(WitnessPoint::at(tail), chain),
        replay(WitnessPoint::at(head), chain),
    ) else {
        return Road::Unrealized;
    };
    Road::from_stopped(on_rungs(rungs, |bits| {
        let (t, h) = (tail.coord_hp(bits), head.coord_hp(bits));
        unit(core::array::from_fn(|k| h[k].sub(&t[k], bits)), bits)
    }))
}

/// The unit normal three replayed points span, facing the way `sense` says: the truth's sense is
/// against the points' world turn `(p₁−p₀)×(p₂−p₀)` — a reflection in the chain is already in the
/// replayed points — and swapping the two edges negates it exactly (multiplying the `f64` by `−1`
/// would turn a `+0.0` into `−0.0`).
fn spanned_normal(
    tri: &[WitnessPoint; 3],
    sense: nacre_topo::Orientation,
    rungs: &[usize],
) -> Option<Read> {
    let (p1, p2) = if sense.sign() < 0 {
        (&tri[2], &tri[1])
    } else {
        (&tri[1], &tri[2])
    };
    on_rungs(rungs, |bits| {
        let [a, b, c, _] = nacre_judge::plane_hp(&tri[0], p1, p2, bits);
        unit([a, b, c], bits)
    })
}

/// `d` scaled to unit length at `bits` — `None` where its squared length is not positive.
fn unit(d: [HpBounded; 3], bits: usize) -> Option<[HpBounded; 3]> {
    let nn = nacre_exact::dot3_hp(&d, &d, bits);
    let inv = nn.inv_sqrt(bits)?;
    Some(core::array::from_fn(|k| d[k].mul(&inv, bits)))
}

/// Read a realization out on `rungs` — each only where the one before does not name an `f64`
/// ([`Realization::to_f64`]) — the surface cache's copy of the rule [`realize_vertex_cache_accel`]
/// keeps for vertices ([`Budget::rungs`]).
fn on_rungs(rungs: &[usize], realize: impl Fn(usize) -> Option<[HpBounded; 3]>) -> Option<Read> {
    rungs.iter().find_map(|&bits| {
        let interval = realize(bits)?;
        #[cfg(any(test, feature = "test-util"))]
        let kept = interval.clone();
        let (value, bound) = Realization(Arm::Approached(interval)).to_f64()?;
        Some(Read {
            value,
            bound,
            #[cfg(any(test, feature = "test-util"))]
            interval: Some(kept),
        })
    })
}

/// What [`refine_caches`] did to one kind of cache, over the solids it was given.
///
/// `left_*` are not error counts. They are what the model keeps that no precision paid here
/// settled, split by name the way the cache variants are: `left_undecided` — the paid road ran out
/// of ladder (a `Ceiling` it could not raise) — and `left_unrealized` — there is no road (an
/// `Unrealized` cache: a vertex `NoMeet` or `NoCurvedPoint` reaches, a plane whose chain cannot be
/// read), or for a vertex `NoPoint`, a definition that names no point. "This model is expensive"
/// and "this cannot be realized" stay different reports.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Refined {
    pub refined: usize,
    pub left_undecided: usize,
    pub left_unrealized: usize,
}

/// What [`refine_caches`] or [`refine_caches_of`] did, per kind of cache, over the cells it walked —
/// for edges, as for the others, by what the curve's cache knows once the door has passed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RefineReport {
    pub vertices: Refined,
    pub surfaces: Refined,
    pub edges: Refined,
}

/// **The door before an export: pay for the realizations the cheap roads would not** — and report,
/// per kind of cache, what is left.
///
/// The cheap roads run on every push, so they take two rungs and refuse a history past their cost
/// cap; this door runs when a caller asks, so it climbs the whole ladder at any depth:
/// 1. every live vertex's `Ceiling` ([`PointCache`]) is realized from its definition;
/// 2. every live surface short of `Realized` ([`CacheStanding`]) is realized from its truth —
///    after the vertices, because a plane through vertices whose meets are wider than `Rat` anchors
///    at its first vertex's realization;
/// 3. every live edge is re-derived on the paid budget — last, because a curve reads both the
///    vertex caches (a line's anchor) and the surface caches (a rim's frame).
///
/// `Realized` caches are already the realization and are not touched. An `Unrealized`
/// vertex has no road (or no point); an `Unrealized` surface may have one to the half it still lacks, so it is
/// asked — what cannot be realized is counted by name. «Live» is what the live solids reach: a surface no live
/// face carries (a datum plane nothing was built on) is not walked, as an export does not write it.
///
/// **It changes caches, not truths — but it is the door at the end of a log.** No operation
/// decides a truth from a vertex cache (`refining_mid_log_leaves_every_later_truth_as_it_was`,
/// in `tests/invariants/replay.rs`, measured on a log the door raises surfaces on too). A plane
/// cache, though, is the construction figure a later boolean's seam table falls back on for a
/// `Ceiling` vertex, and that table refuses two names on one figure (`SeamAlias`) — so after a
/// mid-log refine such a boolean may answer otherwise. Export is where the precision is wanted.
///
/// Idempotent in effect: a second call raises nothing and moves no curve. It still re-derives every
/// live edge on the paid budget — a realized curve's parts are correct roundings, so it comes back
/// bit for bit — so its cost is the first call's edge pass again.
///
/// Every live solid; [`refine_caches_of`] pays for the ones about to be written only.
pub fn refine_caches(model: &mut Model) -> RefineReport {
    let live = model.live_solids().to_vec();
    refine_caches_of(model, &live)
}

/// **The cache a vertex holds once its realization is paid for** — a `Ceiling` realized from its
/// definition on the whole ladder ([`Precision::NearestF64`], read out by [`Realization::to_f64`])
/// is `Realized`; every other cache, and a `Ceiling` the ladder does not settle, is returned as it
/// stands. The one spelling of «what the paid road gives»: [`refine_caches_of`] writes it, and the
/// cylinder gate reads it for the operation without writing (`planes::PaidVertices`), so the
/// gate's answer is the same whether or not the model was refined first.
///
/// `Ok` from the realization is not enough on its own: `climb` returns early for an exact arm
/// without asking whether an `f64` names it, so the answer can still be unrepresentable. That
/// value cannot be a `Ceiling` (it is classified `Unrealized`), so that arm should not arrive —
/// but that is an agreement between two functions, not something the types promise, and it stays
/// a `Ceiling` here rather than a panic.
pub(crate) fn paid_point_cache(model: &Model, v: Handle<Vertex>) -> PointCache {
    let cache = *model.vertex_cache(v);
    if !matches!(cache, PointCache::Ceiling { .. }) {
        return cache;
    }
    match realize_vertex(model, v, Precision::NearestF64).map(|r| r.to_f64()) {
        Ok(Some((coord, bound))) => PointCache::Realized {
            value: Point3::from_array(coord),
            bound,
        },
        _ => cache,
    }
}

/// [`refine_caches`] over the cells `solids` (live solids) reach — **what an export writes, and
/// nothing else.**
///
/// An application's model holds more live solids than it shows: a script's every intermediate
/// value stays live when the layer above copies before each consumption. Measured, a box turned 7°
/// and moved 300 times keeps 302 live solids and shows one — the whole door raised 872 vertices
/// for the shown box's 8. The door is paid by depth, so its cost is the cells it is given.
///
/// Cells are not shared between solids, so a vertex or an edge outside `solids` keeps its cache.
/// Surfaces are — a copy restates its source's — and a surface any face of `solids` carries is
/// raised for every solid that carries it: the same truth, a closer `f64`. The report counts the
/// cells of `solids` only.
pub fn refine_caches_of(model: &mut Model, solids: &[Handle<Solid>]) -> RefineReport {
    let reach = model.reachable_from(solids);
    let mut out = RefineReport::default();

    let mut vertices: Vec<Handle<Vertex>> = reach.vertices.iter().copied().collect();
    vertices.sort_by_key(|v| v.index());
    for vh in vertices {
        match model.vertex_cache(vh) {
            PointCache::Realized { .. } => {}
            PointCache::Unrealized { .. } => out.vertices.left_unrealized += 1,
            PointCache::Ceiling { .. } => match paid_point_cache(model, vh) {
                PointCache::Realized {
                    value: coord,
                    bound,
                } => {
                    model.refine_vertex_cache(vh, coord, bound);
                    out.vertices.refined += 1;
                }
                _ => out.vertices.left_undecided += 1,
            },
        }
    }

    let mut surfaces: Vec<Handle<Surface>> =
        reach.faces.iter().map(|&f| model.face(f).surface).collect();
    surfaces.sort_by_key(|s| s.index());
    surfaces.dedup();
    // Every surface short of `Realized` is asked on the paid budget — an `Unrealized` one too: a
    // plane with no road to one half may still have a stopped other half to pay for. The count is
    // what the paid realization came to, since a standing never falls.
    for h in surfaces {
        if model.surface_cache_standing(h) == CacheStanding::Realized {
            continue;
        }
        match raise_surface_cache(model, h, Budget::Paid) {
            Some(CacheStanding::Realized) => out.surfaces.refined += 1,
            Some(CacheStanding::Ceiling) => out.surfaces.left_undecided += 1,
            Some(CacheStanding::Unrealized) | None => out.surfaces.left_unrealized += 1,
        }
    }

    let standings = |m: &Model, edges: &[Handle<Edge>]| -> Vec<CacheStanding> {
        edges.iter().map(|&e| m.edge_cache(e).standing()).collect()
    };
    let mut edges: Vec<Handle<Edge>> = reach.edges.iter().copied().collect();
    edges.sort_by_key(|e| e.index());
    let before = standings(model, &edges);
    rebuild_edges(model, solids, Budget::Paid);
    for (was, now) in before.into_iter().zip(standings(model, &edges)) {
        match now {
            CacheStanding::Realized if was != CacheStanding::Realized => out.edges.refined += 1,
            CacheStanding::Realized => {}
            CacheStanding::Ceiling => out.edges.left_undecided += 1,
            CacheStanding::Unrealized => out.edges.left_unrealized += 1,
        }
    }
    out
}

/// **How much a realization may spend** — the two budgets a cache is realized under, for a
/// vertex, a surface and an edge alike.
///
/// `Cheap` is what a push pays, on every push: the ladder's first two rungs, and no replay of a
/// chain deeper than [`CHEAP_REPLAY_COST_CAP`]. `Paid` is what the refine door pays when a caller
/// asks: the whole [`LADDER`], at any depth. Correct rounding makes the answer unique, so where
/// `Cheap` answers, `Paid` answers the same bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Budget {
    Cheap,
    Paid,
    /// One rung far above any cache's — the truth [`audit_surface_bound`] holds a bound to.
    #[cfg(any(test, feature = "test-util"))]
    Audit,
}

impl Budget {
    fn rungs(self) -> &'static [usize] {
        match self {
            Budget::Cheap => &LADDER[..2],
            Budget::Paid => &LADDER,
            #[cfg(any(test, feature = "test-util"))]
            Budget::Audit => &LADDER[3..4],
        }
    }
}

/// **What an edge's pusher realizes of its truth** ([`EdgeGiven`]) — the pieces `nacre-topo`
/// cannot, because they sit behind a motion chain only this crate replays: a line's direction
/// ([`line_direction`]), a rim's centre ([`rim_centre`]) and a tilted rim's tilt ([`rim_tilt`]).
/// `nacre-topo` asks only where its own
/// roads — the names ([`Model::world_line_direction_f64`]) and what pushers gave this pair
/// before — do not answer, so «the names answer» is spelled there alone.
pub(crate) fn edge_given(
    model: &Model,
    surfaces: [Handle<Surface>; 2],
    budget: Budget,
    memo: &mut PlaneMemo,
) -> EdgeGiven {
    EdgeGiven {
        direction: line_direction(model, surfaces, budget, memo),
        centre: rim_centre(model, surfaces, budget, memo),
        tilt: rim_tilt(model, surfaces, budget, memo),
    }
}

/// [`edge_given`]'s tilt arm: the tilt a plane oblique to a cylinder's axis gives its circle
/// ([`nacre_exact::rim_tilt_f64`]'s `[t₀, t₁]`), from the cylinder replayed through its chain and the
/// plane's coefficients as the line arm reads them, at `bits`: with `A` the replayed axis and
/// `e = r·ê` its seam scaled to the radius, `t₀ = −(n·e)·|A|/(n·A)` and `t₁ = −(n·(A×e))/(n·A)`.
/// `Unrealized` where the pair is not a cylinder and a plane oblique to its axis, the statement's
/// rationals leave `Rat` ([`CylinderStatement::read`]) or a chain cannot be read; `Ceiling` where the
/// budget does not walk it or no rung decides.
fn rim_tilt(
    model: &Model,
    s: [Handle<Surface>; 2],
    budget: Budget,
    memo: &mut PlaneMemo,
) -> Road<([f64; 2], [Mag; 2])> {
    let (cyl, cap) = match (model.surface(s[0]), model.surface(s[1])) {
        (Surface::Cylinder { .. }, Surface::Plane { .. }) => (s[0], s[1]),
        (Surface::Plane { .. }, Surface::Cylinder { .. }) => (s[1], s[0]),
        _ => return Road::Unrealized,
    };
    if model.plane_cylinder_relation(cap, cyl) != Some(nacre_exact::AxisRelation::Oblique) {
        return Road::Unrealized;
    }
    let Surface::Cylinder { def, motion } = model.surface(cyl) else {
        return Road::Unrealized;
    };
    // No road, read off the statement before any cost is weighed.
    let Some(statement) = CylinderStatement::read(def) else {
        return Road::Unrealized;
    };
    if budget == Budget::Cheap
        && (motion.is_some_and(|leaf| model.chain_deeper_than(leaf, CHEAP_REPLAY_COST_CAP))
            || (crate::planes::world_narrow(model, cap).is_err()
                && model.plane_replay_depth(cap, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP))
    {
        return Road::Ceiling;
    }
    for &bits in budget.rungs() {
        let Some(hp) = world_cylinder_hp(model, def, &statement, *motion, bits) else {
            return Road::Unrealized;
        };
        let Ok(plane) = plane_coeffs_hp(model, cap, bits, memo) else {
            return Road::Unrealized;
        };
        let [n @ .., _] = &plane;
        let na = nacre_exact::dot3_hp(n, &hp.axis, bits);
        let aa = nacre_exact::dot3_hp(&hp.axis, &hp.axis, bits);
        let Some(length) = aa.inv_sqrt(bits).map(|inv| aa.mul(&inv, bits)) else {
            continue;
        };
        let across = nacre_exact::cross3_hp(&hp.axis, &hp.seam, bits);
        let (Some(t0), Some(t1)) = (
            nacre_exact::dot3_hp(n, &hp.seam, bits)
                .mul(&length, bits)
                .div(&na, bits),
            nacre_exact::dot3_hp(n, &across, bits).div(&na, bits),
        ) else {
            continue;
        };
        let zero = HpBounded::of_rat(nacre_exact::Rat::from_int(0), bits);
        let negate = |x: HpBounded| zero.sub(&x, bits);
        // Read out as a vector proven nonzero (the pair is oblique), the third component exactly
        // `0`: coincidence zero at the tilt's own size, with no floor. A point's floor of `1`
        // reads a tilt under `2⁻¹⁸⁰` as `[0, 0]` — no tilt, no curve — where the world's road reads
        // its nearest `f64`s.
        if let Some((v, b)) =
            Realization(Arm::Approached([negate(t0), negate(t1), zero.clone()])).read_f64(Mag::ZERO)
        {
            return Road::Realized(([v[0], v[1]], [b[0], b[1]]));
        }
    }
    Road::Ceiling
}

/// [`edge_given`]'s circle arm: where the cylinder's axis, replayed through its chain, crosses the
/// cap's plane (its coefficients as the line arm reads them), at `bits` — the meet a seam point
/// makes with the seam's line instead ([`line_meets_plane_hp`]), with its bound. `Unrealized` where
/// the pair is not a cylinder and a plane, the statement's axis tip leaves `Rat` ([`axis_tip`]) or
/// a chain cannot be read; `Ceiling` where the budget does not walk it or no rung decides.
fn rim_centre(
    model: &Model,
    s: [Handle<Surface>; 2],
    budget: Budget,
    memo: &mut PlaneMemo,
) -> Road<([f64; 3], [Mag; 3])> {
    let (cyl, cap) = match (model.surface(s[0]), model.surface(s[1])) {
        (Surface::Cylinder { .. }, Surface::Plane { .. }) => (s[0], s[1]),
        (Surface::Plane { .. }, Surface::Cylinder { .. }) => (s[1], s[0]),
        _ => return Road::Unrealized,
    };
    let Surface::Cylinder { def, motion } = model.surface(cyl) else {
        return Road::Unrealized;
    };
    // No road, read off the statement before any cost is weighed.
    let Some(axis_tip) = axis_tip(def) else {
        return Road::Unrealized;
    };
    let deep = |leaf: Option<Handle<nacre_topo::MotionNode>>| {
        leaf.is_some_and(|leaf| model.chain_deeper_than(leaf, CHEAP_REPLAY_COST_CAP))
    };
    if budget == Budget::Cheap
        && (deep(*motion)
            || (crate::planes::world_narrow(model, cap).is_err()
                && model.plane_replay_depth(cap, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP))
    {
        return Road::Ceiling;
    }
    let Some(chain) = cylinder_chain(model, *motion) else {
        return Road::Unrealized;
    };
    for &bits in budget.rungs() {
        let Some((origin, axis)) = axis_hp(def, &axis_tip, &chain, bits) else {
            return Road::Unrealized;
        };
        let Ok(plane) = plane_coeffs_hp(model, cap, bits, memo) else {
            return Road::Unrealized;
        };
        let Some(c) = line_meets_plane_hp(&origin, &axis, &plane, bits) else {
            continue;
        };
        if let Some(read) = Realization(Arm::Approached(c)).to_f64() {
            return Road::Realized(read);
        }
    }
    Road::Ceiling
}

/// [`edge_given`]'s line arm, with its bound: where one of its two planes has no world name (a turn
/// off the quarters, a frame), the direction the two planes meet in is the cross product of their
/// normals, read off the planes' coefficients realized at `bits` — the world name's where the plane
/// has one, else the plane its witness triangle spans after its chain ([`PlaneMemo`], the seam
/// table's own road and memo) — scaled to a unit and read out once ([`Realization::to_f64`]),
/// unsigned: the derivation turns it toward the end vertex. `Unrealized` where a carrier is not a
/// plane or has no witness, `Ceiling` where the budget does not walk the chain or no rung decides.
fn line_direction(
    model: &Model,
    s: [Handle<Surface>; 2],
    budget: Budget,
    memo: &mut PlaneMemo,
) -> Road<([f64; 3], [Mag; 3])> {
    if !s
        .iter()
        .all(|&h| matches!(model.surface(h), Surface::Plane { .. }))
    {
        return Road::Unrealized;
    }
    // The guard runs before any chain is walked: the witness triangle replays its plane's whole
    // history, and a push must not pay for a history the cheap road would not.
    if budget == Budget::Cheap
        && s.iter().any(|&h| {
            crate::planes::world_narrow(model, h).is_err()
                && model.plane_replay_depth(h, CHEAP_REPLAY_COST_CAP) > CHEAP_REPLAY_COST_CAP
        })
    {
        return Road::Ceiling;
    }
    for &bits in budget.rungs() {
        let (Ok(a), Ok(b)) = (
            plane_coeffs_hp(model, s[0], bits, memo),
            plane_coeffs_hp(model, s[1], bits, memo),
        ) else {
            return Road::Unrealized;
        };
        let ([na @ .., _], [nb @ .., _]) = (&a, &b);
        // A cross whose length is not yet apart from zero at these bits climbs.
        let Some(u) = unit(nacre_exact::cross3_hp(na, nb, bits), bits) else {
            continue;
        };
        if let Some(read) = Realization(Arm::Approached(u)).to_f64() {
            return Road::Realized(read);
        }
    }
    Road::Ceiling
}

/// A plane's coefficients at `bits`: its narrow world name's, exactly, where it has one; else the
/// plane its witness triangle spans after its chain, once per batch ([`PlaneMemo`]). The cap's
/// fork in [`seam_point_met`], spelled once for the edge road.
fn plane_coeffs_hp(
    model: &Model,
    h: Handle<Surface>,
    bits: usize,
    memo: &mut PlaneMemo,
) -> Result<[HpBounded; 4], RealizeError> {
    match crate::planes::world_narrow(model, h) {
        Ok(c) => Ok(c.map(|r| HpBounded::of_rat(r, bits))),
        Err(_) => memo.plane(model, h, bits),
    }
}

/// **Push an edge whose cache is realized from its truth** — the edge twin of
/// [`push_vertex_realized`] and [`push_plane_realized`], and the road every edge an operation makes
/// takes: what `nacre-topo` cannot derive is realized here ([`edge_given`], [`Budget::Cheap`]) and
/// handed to [`Model::push_edge`].
pub(crate) fn push_edge_realized(
    model: &mut Model,
    surfaces: [Handle<Surface>; 2],
    vertices: [Handle<Vertex>; 2],
    memo: &mut PlaneMemo,
) -> Result<Handle<Edge>, nacre_topo::EdgeDecline> {
    model.push_edge(surfaces, vertices, |m| {
        edge_given(m, surfaces, Budget::Cheap, memo)
    })
}

/// Re-derive the curve of every edge `solids` reach with what `budget` realizes — the given pieces
/// computed against the model as it stands, handed to [`Model::rebuild_edge_cache`] as each edge
/// asks.
pub(crate) fn rebuild_edges(model: &mut Model, solids: &[Handle<Solid>], budget: Budget) {
    let mut memo = PlaneMemo::default();
    model.rebuild_edge_cache(solids, |m, e| {
        edge_given(m, m.edge(e).surfaces, budget, &mut memo)
    });
}

/// **The edge cache as a push would derive it now** — every live edge re-derived on the push's own
/// budget. The «discard and regenerate» lock's door: on a model nothing has refined it changes no
/// bit.
#[cfg(any(test, feature = "test-util"))]
pub fn rebuild_edges_cheap(model: &mut Model) {
    let live = model.live_solids().to_vec();
    rebuild_edges(model, &live, Budget::Cheap);
}

/// **The edge cache as the refine door derives it** — every live edge re-derived on the door's
/// budget, which walks any chain. After the door this changes no bit; the push's budget
/// ([`rebuild_edges_cheap`]) would, wherever the door realized a direction behind a chain deeper
/// than the push pays for.
#[cfg(any(test, feature = "test-util"))]
pub fn rebuild_edges_paid(model: &mut Model) {
    let live = model.live_solids().to_vec();
    rebuild_edges(model, &live, Budget::Paid);
}

/// What [`audit_vertex_caches`] found of the vertices it was given — each counted once, by what its
/// cache knows.
#[cfg(any(test, feature = "test-util"))]
#[derive(Clone, Debug, Default)]
pub struct VertexCacheAudit {
    /// `Realized`, bit for bit what the cheap road answers.
    pub realized: usize,
    /// `Ceiling`, where the cheap road stops for bits or cost.
    pub ceiling: usize,
    /// `Realized` where the cheap road stops — raised by the refine door, so bit for bit what the
    /// paid road answers.
    pub raised: usize,
    /// `Unrealized`, where the cheap road has no way.
    pub unrealized: usize,
    /// Coordinates of `realized` vertices read as `0.0` with a nonzero bound — the coincidence
    /// rule's answers ([`Realization::to_f64`]). An exact zero carries a zero bound.
    pub coincidence_zeros: usize,
    /// The vertices whose cache is not what their definition answers, with what was asked.
    pub mismatches: Vec<(Handle<Vertex>, String)>,
}

/// **The vertex cache regenerates from the definition** — the vertex lock's one rule, asked of
/// each vertex given: the cheap road ([`realize_vertex_cache`]) answers again and the cache is that
/// very answer, or the road stops and the cache says why. Compared bit for bit, so `-0.0` is not
/// `+0.0`.
///
/// There is no door that discards the vertex cache and writes it again, because there is nothing a
/// rewrite could do: a `Realized` cache is already this answer, and a `Ceiling` or `Unrealized` one
/// holds the construction's figure, which no realization produces — the log does, replayed. So
/// this only reads, and «discard and regenerate» is the claim that this finds nothing at any point
/// of a log, not only right after the operation that pushed the vertex.
///
/// A `Realized` vertex the cheap road stops on is one the refine door raised ([`refine_caches`]):
/// it must be what the paid road answers, and it is counted apart (`raised`) so a caller that never
/// opened that door can say none exists.
#[cfg(any(test, feature = "test-util"))]
pub fn audit_vertex_caches(
    model: &Model,
    vertices: impl IntoIterator<Item = Handle<Vertex>>,
) -> VertexCacheAudit {
    let bits = |c: [f64; 3]| c.map(f64::to_bits);
    let same = |coord: Point3, bound: [Mag; 3], (c, b): ([f64; 3], [Mag; 3])| {
        bits(coord.as_array()) == bits(c) && bound == b
    };
    let mut out = VertexCacheAudit::default();
    for vh in vertices {
        let cache = *model.vertex_cache(vh);
        let wrong = match realize_vertex_cache(model, model.vertex(vh)) {
            Ok(answer) => match cache {
                PointCache::Realized {
                    value: coord,
                    bound,
                } if same(coord, bound, answer) => {
                    out.realized += 1;
                    let (c, b) = answer;
                    out.coincidence_zeros +=
                        (0..3).filter(|&k| c[k] == 0.0 && !b[k].is_zero()).count();
                    None
                }
                _ => Some(format!("the cheap road answers {answer:?}")),
            },
            Err(CacheDecline::CostCap | CacheDecline::Cannot(RealizeError::Undecided)) => {
                match cache {
                    PointCache::Ceiling { .. } => {
                        out.ceiling += 1;
                        None
                    }
                    PointCache::Realized {
                        value: coord,
                        bound,
                    } => {
                        match realize_vertex(model, vh, Precision::NearestF64).map(|r| r.to_f64()) {
                            Ok(Some(paid)) if same(coord, bound, paid) => {
                                out.raised += 1;
                                None
                            }
                            paid => Some(format!(
                                "the cheap road stops, and the paid road answers {paid:?}"
                            )),
                        }
                    }
                    PointCache::Unrealized { .. } => {
                        Some("the cheap road stops for bits or cost".to_owned())
                    }
                }
            }
            Err(d) => match cache {
                PointCache::Unrealized { .. } => {
                    out.unrealized += 1;
                    None
                }
                _ => Some(format!("the cheap road has no way ({d:?})")),
            },
        };
        if let Some(asked) = wrong {
            out.mismatches
                .push((vh, format!("{asked}, and the cache is {cache:?}")));
        }
    }
    out
}

/// What [`audit_rim_centre`] found of a rim's cached centre against its truth.
#[cfg(any(test, feature = "test-util"))]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RimCentreAudit {
    /// The centre realized at the asked bits and read out by the one rule — `None` where those bits
    /// do not decide it.
    pub centre: Option<[f64; 3]>,
    /// Whether the cached centre lies within half an ulp per coordinate of the cap's plane:
    /// `(n·c + d)² ≤ (n·n)(h·h)`, `h` the cached centre's half ulps — `None` where undecided.
    pub on_cap: Option<bool>,
    /// The same of the cylinder's axis: `|(c − o) × a|² ≤ (a·a)(h·h)`.
    pub on_axis: Option<bool>,
}

/// **A rim's cached centre held to its truth** — the instrument for the centres
/// [`edge_given`] realizes. Two questions at `bits`: the realization itself (the edge road at more
/// bits — the rung it stopped on must agree with every higher one), and, by other arithmetic,
/// whether the **cached** point is where a nearest `f64` must be: within its half ulps of both the
/// cap's plane and the axis (a necessary condition, by Cauchy–Schwarz — a point off by more than an
/// ulp fails it unless the miss runs along the very line it is held to). `None` where the edge is
/// not a circle or a carrier cannot be read.
#[cfg(any(test, feature = "test-util"))]
pub fn audit_rim_centre(model: &Model, e: Handle<Edge>, bits: usize) -> Option<RimCentreAudit> {
    let nacre_geom::Curve::Ellipse(circle) = &model.edge_curve(e) else {
        return None;
    };
    let s = model.edge(e).surfaces;
    let (cyl, cap) = match model.surface(s[0]) {
        Surface::Cylinder { .. } => (s[0], s[1]),
        Surface::Plane { .. } => (s[1], s[0]),
    };
    let Surface::Cylinder { def, motion } = model.surface(cyl) else {
        return None;
    };
    let chain = cylinder_chain(model, *motion)?;
    let (o, a) = axis_hp(def, &axis_tip(def)?, &chain, bits)?;
    let n = plane_coeffs_hp(model, cap, bits, &mut PlaneMemo::default()).ok()?;
    let centre = line_meets_plane_hp(&o, &a, &n, bits)
        .and_then(|c| Realization(Arm::Approached(c)).to_f64())
        .map(|(v, _)| v);
    // The cached `f64`s, exactly.
    let exact = |v: f64| HpBounded::of_f64(v, bits);
    let c = circle.center().as_array();
    let ch: [HpBounded; 3] = [exact(c[0])?, exact(c[1])?, exact(c[2])?];
    // Half an ulp per coordinate; a coordinate read as `+0.0` stands within the coincidence limit
    // instead (`Realization::to_f64`: `max(1, the point's largest |coordinate|)·2⁻¹⁸⁰`).
    let scale = c.iter().fold(1f64, |m, v| m.max(v.abs()));
    // Floored at the smallest normal, as `nacre_exact::half_ulp` is: from the lowest normal binade
    // down the step is `2⁻¹⁰⁷⁴`, and halving it in `f64` rounds `2⁻¹⁰⁷⁵` to `0`.
    let half = |v: f64| -> f64 {
        if v == 0.0 {
            nacre_judge::coincidence_for(Mag::of(scale)).upper_f64()
        } else {
            ((f64::from_bits(v.abs().to_bits() + 1) - v.abs()) / 2.0).max(f64::MIN_POSITIVE)
        }
    };
    let h: [HpBounded; 3] = [exact(half(c[0]))?, exact(half(c[1]))?, exact(half(c[2]))?];
    let dot = |x: &[HpBounded; 3], y: &[HpBounded; 3]| nacre_exact::dot3_hp(x, y, bits);
    let [nn @ .., nd] = &n;
    let hh = dot(&h, &h);
    let r = dot(nn, &ch).add(nd, bits);
    let on_cap = dot(nn, nn)
        .mul(&hh, bits)
        .sub(&r.mul(&r, bits), bits)
        .sign();
    let d: [HpBounded; 3] = core::array::from_fn(|k| ch[k].sub(&o[k], bits));
    let cross = nacre_exact::cross3_hp(&d, &a, bits);
    let on_axis = dot(&a, &a)
        .mul(&hh, bits)
        .sub(&dot(&cross, &cross), bits)
        .sign();
    Some(RimCentreAudit {
        centre,
        on_cap,
        on_axis,
    })
}

/// **A line edge's direction from its two endpoints' definitions** — the instrument's independent
/// road to the truth the edge road realizes: both endpoints realized at `bits` from their own
/// definitions ([`realize_vertex`]'s road), their difference scaled to a unit at `bits` and read out
/// by the one rule ([`Realization::to_f64`]), run from `vertices[0]` to `vertices[1]`. `None` where
/// an endpoint does not realize or the rung does not decide.
///
/// The second value says whether both endpoints were met in a shared frame (an exact meet, folded
/// or replayed) — the road that shares nothing with the edge's plane coefficients. An endpoint
/// realized by the mixed road ([`build_meet`]) reads the same witness planes the edge road does.
#[cfg(any(test, feature = "test-util"))]
pub fn line_direction_from_endpoints(
    model: &Model,
    e: Handle<Edge>,
    bits: usize,
) -> Option<([f64; 3], bool)> {
    let ends = model.edge(e).vertices;
    let hp = |v: Handle<Vertex>| -> Option<[HpBounded; 3]> {
        build(model, model.vertex(v), bits, &mut Accel::default())
            .ok()?
            .hp(bits)
    };
    let (a, b) = (hp(ends[0])?, hp(ends[1])?);
    let u = unit(core::array::from_fn(|k| b[k].sub(&a[k], bits)), bits)?;
    let shared = ends.iter().all(|&v| {
        model
            .vertex_meet_of(model.vertex(v))
            .is_some_and(|(meet, _)| meet.narrow().is_some())
    });
    Some((Realization(Arm::Approached(u)).to_f64()?.0, shared))
}

/// `places` decimal places, escalating until the realization determines them.
///
/// This is the door the app and the kit call, and its contract is **"ask for `places`, get
/// `places`"**. The `None` on [`Realization::to_decimal`] is the rung-to-rung signal underneath,
/// not something a caller sees: the only ways this fails are a vertex that cannot be realized at
/// all and a ladder that ran out.
pub fn realize_vertex_decimal(
    model: &Model,
    v: Handle<Vertex>,
    places: usize,
) -> Result<[String; 3], RealizeError> {
    let out = climb(model, model.vertex(v), |r| r.to_decimal(places).map(|_| r))?;
    out.to_decimal(places).ok_or(RealizeError::Undecided)
}

/// Walk the paid budget's rungs ([`Budget::Paid`] — the whole [`LADDER`]) until `decided` accepts a
/// realization. The exact arm decides on the first rung whatever is asked, so a rational vertex
/// never climbs.
fn climb(
    model: &Model,
    def: &Vertex,
    decided: impl Fn(Realization) -> Option<Realization>,
) -> Result<Realization, RealizeError> {
    for &bits in Budget::Paid.rungs() {
        match build(model, def, bits, &mut Accel::default()) {
            Ok(r) => {
                if r.is_exact() {
                    return Ok(r);
                }
                if let Some(r) = decided(r) {
                    return Ok(r);
                }
            }
            // Not decided at these bits: more bits are exactly the thing (a seam met in the world
            // whose run into its cap is not yet apart from zero after a long chain).
            Err(RealizeError::Undecided) => continue,
            // A structural refusal does not improve with precision.
            Err(e) => return Err(e),
        }
    }
    // Every rung built, none decided — the only thing running out of ladder can mean.
    Err(RealizeError::Undecided)
}

/// One realization at `bits`, from the definition.
/// `out` is the accelerator's channel and only the three-plane road fills it — a curved definition
/// realizes from its own geometry, or (under a motion that does not fold) by replaying its
/// carriers' chains from their statements, never from a shared prefix, so it has none to hand on.
fn build(
    model: &Model,
    def: &Vertex,
    bits: usize,
    acc: &mut Accel<'_>,
) -> Result<Realization, RealizeError> {
    match *def {
        nacre_topo::Vertex::ThreePlane(_) => build_three_plane(model, def, bits, acc),
        nacre_topo::Vertex::OnSeam([cyl, cap]) => {
            seam_point(model, cyl, cap, bits).map(|p| Realization(Arm::Approached(p)))
        }
        nacre_topo::Vertex::Pierce {
            planes,
            cylinder,
            rank,
        } => pierce_point(model, planes, cylinder, rank, bits),
        nacre_topo::Vertex::CylinderPair {
            plane,
            cylinders,
            rank,
        } => pair_point(model, plane, cylinders, rank, bits),
    }
}

/// **The seam vertex is the rim's point on the `+ref` generator** — the ruling through
/// `origin + r·ê`, `ê` the reference direction's unit part perpendicular to the axis, met with the
/// cap; on a cap across the axis that is `centre + r·ê`. `Vertex::OnSeam`'s doc calls it *"a
/// unique point, exactly designated"*; this realizes that designation instead of reading the cache.
///
/// Two roads, one point: where the cylinder and its cap are stated in the world the rim's centre
/// is rational and only `r/|e₁|` is not ([`seam_point_stated`]); where either has no world
/// statement — a cylinder turned off the quarters, a circle off a frame's origin — the seam's line
/// is replayed and met with the cap in the world ([`seam_point_met`]).
fn seam_point(
    model: &Model,
    cyl: Handle<Surface>,
    cap: Handle<Surface>,
    bits: usize,
) -> Result<[HpBounded; 3], RealizeError> {
    match seam_point_stated(model, cyl, cap, bits) {
        Some(p) => Ok(p),
        None => seam_point_met(model, cyl, cap, bits),
    }
}

/// [`seam_point`] where the cylinder and the cap are stated in the world: the generator through
/// `origin + r·ê` met with the cap, exactly up to `r/|e₁|` — the axis meets the cap at a rational
/// centre, and `e₁` carried along the axis onto the cap is rational ([`seam_lift`]).
fn seam_point_stated(
    model: &Model,
    cyl: Handle<Surface>,
    cap: Handle<Surface>,
    bits: usize,
) -> Option<[HpBounded; 3]> {
    let def = model.world_cylinder_def(cyl).ok()?;
    let coeffs = crate::planes::world_narrow(model, cap).ok()?;
    let (o, m, r2, e) = (def.origin(), def.dir(), def.r2(), def.ref_dir());
    let centre = nacre_exact::axis_plane_meet(&coeffs, &o, &m)?;
    let e1 = perp_component(&e, &m)?;
    nacre_exact::seam_point_hp(centre, e1, seam_lift(&coeffs, &e1, &m)?, r2, bits)
}

/// **`e₁` carried along the axis `m` onto the plane `coeffs`** — `e₁ − (n·e₁)/(n·m)·m`, the step
/// from where the axis meets the plane to where the `+ref` generator does, per unit of `e₁`. On a
/// plane across the axis `n·e₁` is zero and the step is `e₁` itself, entry for entry, so a cap's
/// seam point is the circle's `centre + r·ê` to the bit. `None` for a plane along the axis (it
/// meets no generator once) or arithmetic that leaves `i128`.
fn seam_lift(
    coeffs: &[nacre_exact::Rat; 4],
    e1: &[nacre_exact::Rat; 3],
    m: &[nacre_exact::Rat; 3],
) -> Option<[nacre_exact::Rat; 3]> {
    let n = [coeffs[0], coeffs[1], coeffs[2]];
    let ne = nacre_exact::dot3_rat(&n, e1)?;
    if ne.numer() == 0 {
        return Some(*e1);
    }
    let nm = nacre_exact::dot3_rat(&n, m)?;
    let k = ne.checked_mul(nacre_exact::Rat::new(nm.denom(), nm.numer())?)?;
    let mut out = [nacre_exact::Rat::from_int(0); 3];
    for i in 0..3 {
        out[i] = e1[i].checked_sub(k.checked_mul(m[i])?)?;
    }
    Some(out)
}

/// [`seam_point`] met in the world: the seam's line — the cylinder's origin plus `r·ê`, along the
/// axis, both carried by the cylinder's own chain ([`world_cylinder_hp`]) — crossed with the cap's
/// plane in the world, at `bits`.
///
/// **The cap and the cylinder are often on different chains**, so the meet cannot be solved
/// before the motion: a cylinder turned about its own axis takes a node while its caps, fixed by
/// the turn, stay as stated; a circle extruded on a frame node stands on the frame's own plane.
/// So the cap answers for itself — its world name where it has one, else the plane its witness
/// triangle spans after its own chain ([`nacre_judge::plane_hp`]).
///
/// [`RealizeError::NoCurvedPoint`] where a chain or the statement cannot be read;
/// [`RealizeError::Undecided`] where the line's run into the cap is not decided away from zero at
/// `bits` (`HpBounded::div`) — a long chain spends a bit a turn, and the ladder climbs.
fn seam_point_met(
    model: &Model,
    cyl: Handle<Surface>,
    cap: Handle<Surface>,
    bits: usize,
) -> Result<[HpBounded; 3], RealizeError> {
    let Surface::Cylinder { def, motion } = model.surface(cyl) else {
        return Err(RealizeError::NoCurvedPoint);
    };
    let statement = CylinderStatement::read(def).ok_or(RealizeError::NoCurvedPoint)?;
    let hp = world_cylinder_hp(model, def, &statement, *motion, bits)
        .ok_or(RealizeError::NoCurvedPoint)?;
    let on_rim: [HpBounded; 3] = core::array::from_fn(|k| hp.origin[k].add(&hp.seam[k], bits));
    let plane = plane_coeffs_hp(model, cap, bits, &mut PlaneMemo::default())
        .map_err(|_| RealizeError::NoCurvedPoint)?;
    line_meets_plane_hp(&on_rim, &hp.axis, &plane, bits).ok_or(RealizeError::Undecided)
}

/// **The rulings two cylinders on parallel axes share, in rank order** — the one order
/// `Vertex::CylinderPair`'s `rank` is read in, by the prism that names a corner and by both roads
/// of the realization. Each ruling is given by its foot on the plane across `c0`'s axis through
/// `c0`'s origin, as a parameter on a rational line (the foot is rational where the ruling holds a
/// rational point).
///
/// The cylinders' radical plane ([`nacre_exact::quad::radical_plane`]) crosses that plane in a
/// line, the line crosses `c0`, and the crossings are ordered seam-first about `c0`
/// ([`nacre_exact::quad::seam_ranked`]). Empty where the two share no ruling (axes not
/// parallel, concentric, apart); `None` on overflow.
pub(crate) fn pair_rulings(
    c0: &nacre_topo::CylinderDef,
    c1: &nacre_topo::CylinderDef,
) -> Option<Vec<(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)>> {
    use nacre_exact::quad::RadicalPlane;
    let (o, m) = (c0.origin(), c0.dir());
    let RadicalPlane::Plane(radical) =
        nacre_exact::quad::radical_plane(&o, &m, c0.r2(), &c1.origin(), &c1.dir(), c1.r2())?
    else {
        return Some(Vec::new());
    };
    let across = pair_feet_plane(c0)?;
    nacre_exact::quad::seam_ranked(
        nacre_exact::quad::plane_plane_cylinder(&across, &radical, &o, &m, c0.r2())?,
        &o,
        &m,
        &c0.ref_dir(),
    )
}

/// The plane [`pair_rulings`] gives each ruling's foot on: across `c`'s axis, through its origin.
/// `None` on overflow.
pub(crate) fn pair_feet_plane(c: &nacre_topo::CylinderDef) -> Option<[nacre_exact::Rat; 4]> {
    let (o, m) = (c.origin(), c.dir());
    let k = nacre_exact::Rat::from_int(0).checked_sub(nacre_exact::dot3_rat(&m, &o)?)?;
    Some([m[0], m[1], m[2], k])
}

/// **Which of `rulings` passes through `foot`** — its place in the list, or `None` where none
/// does. Exact: the ruling's foot `base + s·dir` (one radical) against the rational `foot`, every
/// coordinate by the sign of the difference.
pub(crate) fn ruling_rank(
    rulings: &[(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)],
    foot: &[nacre_exact::Rat; 3],
) -> Option<usize> {
    use nacre_exact::quad::QuadVal;
    let on = |line: &nacre_exact::quad::MeetLine, s: &QuadVal, k: usize| -> Option<bool> {
        Some(
            QuadVal::from_rat(line.base()[k])
                .checked_add(&s.checked_mul_rat(line.dir()[k])?)?
                .checked_sub(&QuadVal::from_rat(foot[k]))?
                .sign()
                == nacre_exact::Orient::Zero,
        )
    };
    rulings
        .iter()
        .position(|(line, s)| (0..3).all(|k| on(line, s, k) == Some(true)))
}

/// **The rulings a wall shares with a cylinder, in rank order** — `Vertex::Pierce`'s `rank` as
/// the realization reads it. `wall` is a plane parallel to the axis, stated in the cylinder's own
/// frame; it cuts the lateral in up to two rulings (one where it touches), each given by its foot
/// on [`pair_feet_plane`] and ordered about the axis ([`nacre_exact::quad::seam_ranked`]). Every
/// crossing of a line on the wall with the cylinder lies on one of them, so a pierce point's place
/// about the axis is its ruling's. `None` on overflow.
pub(crate) fn wall_rulings(
    def: &nacre_topo::CylinderDef,
    wall: &[nacre_exact::Rat; 4],
) -> Option<Vec<(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal)>> {
    let (o, m) = (def.origin(), def.dir());
    nacre_exact::quad::seam_ranked(
        nacre_exact::quad::plane_plane_cylinder(&pair_feet_plane(def)?, wall, &o, &m, def.r2())?,
        &o,
        &m,
        &def.ref_dir(),
    )
}

/// **A plane's stored name, read in a cylinder's statement frame** — pulled back along the
/// cylinder's chain, leaf first, one node at a time. A node the plane recorded too (the same
/// motion at the end of the plane's own chain) leaves both statements in one frame; a node the
/// plane did not record is one its statement was carried through (an exact motion restates it) or
/// one that left it in place (the transform keeps a plane's statement through a motion only where
/// the motion fixes it). So an exact node is undone exactly ([`nacre_exact::AxisAffine`]), and any
/// other must fix the plane as it stands there. `None` for any other shape — a node the plane
/// recorded that the cylinder did not, or a turn off the quarters that moves the plane — since the
/// rank is never read from an approximation.
fn plane_in_cylinder_frame(
    model: &Model,
    plane: Handle<Surface>,
    cylinder_motion: Option<Handle<nacre_topo::MotionNode>>,
) -> Option<[nacre_exact::Rat; 4]> {
    use nacre_topo::Motion;
    let mut name = *model.surface_name(plane)?.narrow()?;
    let nodes = |leaf: Option<Handle<nacre_topo::MotionNode>>| {
        let mut out = Vec::new();
        let mut at = leaf;
        while let Some(h) = at {
            out.push(model.motion(h).motion);
            at = model.motion(h).parent;
        }
        out
    };
    let (cyl, mut own) = (nodes(cylinder_motion), nodes(model.surface_motion(plane)));
    own.reverse();
    for motion in cyl {
        if own.last() == Some(&motion) {
            own.pop();
            continue;
        }
        if !own.is_empty() {
            return None;
        }
        name = match (motion.exact_affine(), motion) {
            (Some(a), _) => a.inverse().plane_coeffs(name)?,
            (None, Motion::Rotate { axis, .. })
                if nacre_exact::axis_rotation_fixes_plane(axis, &name) =>
            {
                name
            }
            _ => return None,
        };
    }
    own.is_empty().then_some(name)
}

/// **A point on a cylinder's ruling, met with a plane** — the ruling's foot `(line, s)` stated in
/// the frame of `def` (the cylinder's world statement where `chain` is `None`, its own statement
/// before the motion `chain` ends at otherwise), carried into the world and met with `plane` along
/// the axis. The plane answers for itself ([`plane_coeffs_hp`] — the point does not read which way
/// its normal points), so it may sit on any chain: a cap turned about its own normal keeps its
/// statement while the walls take the node.
///
/// Two roads, as for a seam vertex ([`seam_point`]): where the chain folds, the plane has a world
/// name and the foot is rational, the foot carried exactly along the axis to the plane is the exact
/// point; otherwise the foot is replayed (its base and `base + dir` as points, the radical at
/// `bits`) and met in the world, which answers for itself.
fn ruling_point(
    model: &Model,
    def: &nacre_topo::CylinderDef,
    chain: Option<Handle<nacre_topo::MotionNode>>,
    plane: Handle<Surface>,
    (line, s): &(nacre_exact::quad::MeetLine, nacre_exact::quad::QuadVal),
    bits: usize,
) -> Result<Realization, RealizeError> {
    let folded = |p: [nacre_exact::Rat; 3], d: [nacre_exact::Rat; 3]| match chain {
        None => Some((p, d)),
        Some(leaf) => Some((
            model.chain_point_rat(leaf, p).ok()?,
            // The ruling's meet with the cap does not change with the length of its direction.
            model.chain_dir_along(leaf, d).ok()?,
        )),
    };
    if let (Some(cap), Some((foot, dir))) = (
        crate::planes::world_narrow(model, plane).ok(),
        s.as_rat()
            .and_then(|t| line.point_at(t))
            .and_then(|f| folded(f, def.dir())),
    ) {
        // A plane along the axis meets the ruling nowhere, at any precision: said here, where it
        // is decided, rather than left to the replay to report as undecided.
        let p =
            nacre_exact::axis_plane_meet(&cap, &foot, &dir).ok_or(RealizeError::NoCurvedPoint)?;
        let (n, d) = MeetPoint::Narrow(p).lift();
        return Ok(Realization(Arm::Exact(n, d)));
    }
    let chain = cylinder_chain(model, chain).ok_or(RealizeError::NoMotionChain)?;
    let (base, dir) = (line.base(), line.dir());
    let tip = [
        base[0].checked_add(dir[0]),
        base[1].checked_add(dir[1]),
        base[2].checked_add(dir[2]),
    ];
    let [Some(t0), Some(t1), Some(t2)] = tip else {
        return Err(RealizeError::NoCurvedPoint);
    };
    let carried = |p: [nacre_exact::Rat; 3]| {
        replay(WitnessPoint::at(p), &chain)
            .map(|w| w.coord_hp(bits))
            .ok_or(RealizeError::NoMotionChain)
    };
    let (b, t) = (carried(base)?, carried([t0, t1, t2])?);
    let s = nacre_exact::quad_hp(s, bits).ok_or(RealizeError::NoCurvedPoint)?;
    let on_ruling: [HpBounded; 3] =
        core::array::from_fn(|k| b[k].add(&t[k].sub(&b[k], bits).mul(&s, bits), bits));
    let axis_tip = axis_tip(def).ok_or(RealizeError::NoCurvedPoint)?;
    let (_, axis) = axis_hp(def, &axis_tip, &chain, bits).ok_or(RealizeError::NoCurvedPoint)?;
    let cap = plane_coeffs_hp(model, plane, bits, &mut PlaneMemo::default())
        .map_err(|_| RealizeError::NoCurvedPoint)?;
    line_meets_plane_hp(&on_ruling, &axis, &cap, bits)
        .map(|p| Realization(Arm::Approached(p)))
        .ok_or(RealizeError::Undecided)
}

/// **A cylinder-pair vertex is its ruling's point on its plane.** The ruling is the two
/// cylinders' alone ([`pair_rulings`], read where the two are stated — they share one motion, as
/// the walls of one prism do); the plane picks the point on it ([`ruling_point`]).
fn pair_point(
    model: &Model,
    plane: Handle<Surface>,
    cylinders: [Handle<Surface>; 2],
    rank: u8,
    bits: usize,
) -> Result<Realization, RealizeError> {
    let (
        Surface::Cylinder {
            def: c0,
            motion: m0,
        },
        Surface::Cylinder {
            def: c1,
            motion: m1,
        },
    ) = (model.surface(cylinders[0]), model.surface(cylinders[1]))
    else {
        return Err(RealizeError::NoCurvedPoint);
    };
    if m0 != m1 {
        return Err(RealizeError::NoCurvedPoint);
    }
    let rulings = pair_rulings(c0, c1).ok_or(RealizeError::NoCurvedPoint)?;
    let ruling = rulings
        .get(usize::from(rank))
        .ok_or(RealizeError::NoCurvedPoint)?;
    ruling_point(model, c0, *m0, plane, ruling, bits)
}

/// **A pierce vertex is a ruling's point on one of its planes.** The two planes' meet line crosses
/// the cylinder at most twice; the plane through that line parallel to the axis — the line swept
/// along the axis — is a wall, and each crossing lies on one of its two rulings, so the rank — the
/// point's place about the axis — is its ruling's ([`wall_rulings`], the order
/// `draft::Def::vertex` names the point by). Either plane then picks the point on the ruling
/// ([`ruling_point`]), which meets it in the world, so that plane's frame is not asked.
///
/// The wall is found where it is read: a plane of the pair that is itself parallel to the axis
/// holds the meet line and **is** the swept wall, so only it is read in the cylinder's frame and
/// the other may sit on any chain; with neither parallel, the wall is the pencil member
/// `(n_Q·m)·P − (n_P·m)·Q` ([`swept_wall`]), and both are read. The rulings are ranked exactly, in
/// one frame with the wall: the world, where the cylinder and the planes it needs have world
/// statements, else the cylinder's own statement frame ([`plane_in_cylinder_frame`]). A rigid
/// motion carries the cylinder with its `ref_dir`, so both frames give one order. A definition
/// whose planes are both parallel to the axis (their line is a ruling, crossing nothing once),
/// whose needed planes neither frame reads, or whose rank asks for a crossing the line does not
/// make, names no point here (`NoCurvedPoint`).
fn pierce_point(
    model: &Model,
    planes: [Handle<Surface>; 2],
    cylinder: Handle<Surface>,
    rank: u8,
    bits: usize,
) -> Result<Realization, RealizeError> {
    let Surface::Cylinder { def, motion } = model.surface(cylinder) else {
        return Err(RealizeError::NoCurvedPoint);
    };
    let wall_of = |read: [Option<[nacre_exact::Rat; 4]>; 2], m: [nacre_exact::Rat; 3]| {
        let along = |c: &[nacre_exact::Rat; 4]| {
            nacre_exact::dot3_rat(&[c[0], c[1], c[2]], &m).is_some_and(|d| d.numer() == 0)
        };
        match read.map(|c| c.map(|c| (along(&c), c))) {
            [Some((true, w)), Some((false, _)) | None] => Some((w, planes[1])),
            [Some((false, _)) | None, Some((true, w))] => Some((w, planes[0])),
            [Some((false, p)), Some((false, q))] => Some((swept_wall(&p, &q, &m)?, planes[0])),
            _ => None,
        }
    };
    let world = model.world_cylinder_def(cylinder).ok().and_then(|w| {
        let read = planes.map(|h| crate::planes::world_narrow(model, h).ok());
        Some((wall_of(read, w.dir())?, w))
    });
    let ((wall, other), frame, chain) = match world {
        Some((found, w)) => (found, w, None),
        None => {
            let read = planes.map(|h| plane_in_cylinder_frame(model, h, *motion));
            let found = wall_of(read, def.dir()).ok_or(RealizeError::NoCurvedPoint)?;
            (found, def.clone(), *motion)
        }
    };
    let rulings = wall_rulings(&frame, &wall).ok_or(RealizeError::NoCurvedPoint)?;
    let ruling = rulings
        .get(usize::from(rank))
        .ok_or(RealizeError::NoCurvedPoint)?;
    ruling_point(model, &frame, chain, other, ruling, bits)
}

/// **The plane through two planes' meet line, parallel to the axis `m`** — the pencil member
/// `(n_Q·m)·P − (n_P·m)·Q`, whose normal `(n_Q·m)·n_P − (n_P·m)·n_Q` has no component along `m`.
/// `None` where the two normals are parallel (no meet line — the member vanishes) or the
/// arithmetic leaves `i128`.
fn swept_wall(
    p: &[nacre_exact::Rat; 4],
    q: &[nacre_exact::Rat; 4],
    m: &[nacre_exact::Rat; 3],
) -> Option<[nacre_exact::Rat; 4]> {
    let pm = nacre_exact::dot3_rat(&[p[0], p[1], p[2]], m)?;
    let qm = nacre_exact::dot3_rat(&[q[0], q[1], q[2]], m)?;
    let mut w = [nacre_exact::Rat::from_int(0); 4];
    for k in 0..4 {
        w[k] = qm.checked_mul(p[k])?.checked_sub(pm.checked_mul(q[k])?)?;
    }
    (w[..3].iter().any(|c| c.numer() != 0)).then_some(w)
}

fn build_three_plane(
    model: &Model,
    def: &Vertex,
    bits: usize,
    acc: &mut Accel<'_>,
) -> Result<Realization, RealizeError> {
    let (meet, frame) = match model.vertex_named_meet(def) {
        Some(NamedMeet::Point(meet, frame)) => (meet, frame),
        Some(NamedMeet::NoPoint) => return Err(RealizeError::NoPoint),
        None => return build_meet(model, def, bits, acc.planes.as_deref_mut()),
    };
    let Some(node) = frame else {
        // No motion: the meet *is* the coordinate, and `lift` states it as integers whatever its
        // width — so `Wide` is not a refusal on this road.
        let (n, d) = meet.lift();
        return Ok(Realization(Arm::Exact(n, d)));
    };
    // Replaying a motion needs a rational base (`WitnessPoint::at` takes `[Rat; 3]`); a meet
    // wider than that takes the carriers' own witnesses instead.
    let Some(&base) = meet.narrow() else {
        return build_meet(model, def, bits, acc.planes.as_deref_mut());
    };
    // **A point its chain's fold carries is read, not replayed.** The fold is made once per node
    // as it is born (`Model::chain_point_rat`), so the meet carried through it is an exact rational
    // — the same point the replay approaches, stated outright. A replay cannot decide a coordinate
    // that is exactly `0` (its interval straddles it at every rung), and read from the fold it is
    // the integer `0`. Where the fold does not answer (a turn off the quarters, a frame along an
    // irrational axis length, an offset past `Rat`) the replay does.
    if let Ok(world) = model.chain_point_rat(node, base) {
        let (n, d) = MeetPoint::Narrow(world).lift();
        return Ok(Realization(Arm::Exact(n, d)));
    }
    let chain = motion_chain(model, node).ok_or(RealizeError::NoMotionChain)?;
    let (point, used) = match remembered_prefix(model, base, node, bits) {
        // The chain runs root-to-leaf, so what this point still owes is the tail past the prefix.
        Some((used, folded, prefix)) => (
            nacre_judge::fold_suffix(prefix, &chain[folded..], bits),
            Some(used),
        ),
        None => (
            replay(WitnessPoint::at(base), &chain)
                .ok_or(RealizeError::NoMotionChain)?
                .coord_hp(bits),
            None,
        ),
    };
    acc.prefix = Some(PrefixWrite {
        used,
        key: (base, node, bits),
        value: (chain.len(), point.clone()),
    });
    Ok(Realization(Arm::Approached(point)))
}

/// **A meet no shared frame states** — carriers whose motion histories differ (a turned block's
/// wall against an unturned one's), or a meet too wide to replay: each carrier's witness triangle
/// (`rotated_vertex::surface_witness_triangle`) is realized through its own chain into the plane's
/// coefficients ([`nacre_judge::plane_hp`]) and the three planes are met at `bits`
/// ([`nacre_judge::meet_hp`]), so the error is the realization's and the value is read out once.
/// A batch's [`PlaneMemo`] realizes each carrier plane once.
///
/// Not the rejected road of replaying three points in `f64` to state a plane (design 「가지 말
/// 것」): that rounds at every step of the chain, and this rounds once, at the end.
///
/// `Undecided` where `D` may be zero at this precision — which is also what three carriers
/// that truly meet in no point answer, rung after rung. Where the names speak one frame that
/// definition never arrives here ([`build_three_plane`] refuses it as `NoPoint`, and `validate`
/// reports it); this road is reached only where they do not, and there no exact question tells
/// "no point" from "not yet", so it stays `Undecided` and the cache a `Ceiling`.
fn build_meet(
    model: &Model,
    def: &Vertex,
    bits: usize,
    mut memo: Option<&mut PlaneMemo>,
) -> Result<Realization, RealizeError> {
    let nacre_topo::Vertex::ThreePlane(tri) = *def else {
        return Err(RealizeError::NoMeet);
    };
    let mut plane = |h: Handle<Surface>| match memo.as_deref_mut() {
        Some(m) => m.plane(model, h, bits),
        None => realize_witness_plane(model, h, bits),
    };
    let planes = [plane(tri[0])?, plane(tri[1])?, plane(tri[2])?];
    let p = nacre_judge::meet_hp(&planes, bits).ok_or(RealizeError::Undecided)?;
    Ok(Realization(Arm::Approached(p)))
}

/// One carrier plane's coefficients at `bits`, from its witness triangle. `NoMeet` for a carrier
/// that has none (a chain outside the decimal window, or a judged frame that does not stand).
fn realize_witness_plane(
    model: &Model,
    h: Handle<Surface>,
    bits: usize,
) -> Result<[HpBounded; 4], RealizeError> {
    let [p0, p1, p2] =
        crate::rotated_vertex::surface_witness_triangle(model, h).ok_or(RealizeError::NoMeet)?;
    Ok(nacre_judge::plane_hp(&p0, &p1, &p2, bits))
}

/// **Carrier planes realized at a precision, for one batch of realizations on one model** — the
/// accelerator of the mixed road ([`build_meet`]) and of the edge road ([`edge_given`]), one memo
/// per operation so a boolean's seam table and its edges realize a plane once between them. A
/// turned solid's wall is a carrier of every corner it makes, and the seam table asks the corners
/// of a whole result at once: realizing the wall's coefficients again for each corner was the whole
/// cost (a fold of 80 turned fins: 1.1 s → 1.8 s; with this memo 1.2 s).
///
/// It cannot change an answer: the value is a function of the plane's truth and the precision,
/// which is the key. Keyed by handle, so it lives no longer than one operation on one model.
#[derive(Default)]
pub(crate) struct PlaneMemo(std::collections::HashMap<(Handle<Surface>, usize), [HpBounded; 4]>);

impl PlaneMemo {
    fn plane(
        &mut self,
        model: &Model,
        h: Handle<Surface>,
        bits: usize,
    ) -> Result<[HpBounded; 4], RealizeError> {
        if let Some(p) = self.0.get(&(h, bits)) {
            return Ok(p.clone());
        }
        let p = realize_witness_plane(model, h, bits)?;
        self.0.insert((h, bits), p.clone());
        Ok(p)
    }
}

/// Whether the mixed road ([`build_meet`]) would replay more chain nodes than
/// [`CHEAP_REPLAY_COST_CAP`] pays for: three witness points through each carrier's chain. The road
/// is asked second, and only when the sum passes the cap — it is the same two branches
/// [`build_three_plane`] takes to `build_meet` (no shared frame, or a meet too wide to replay).
fn meet_road_over_cap(model: &Model, def: &Vertex) -> bool {
    let nodes: usize = def
        .carriers()
        .map(|h| 3 * model.plane_replay_depth(h, CHEAP_REPLAY_COST_CAP))
        .sum();
    nodes > CHEAP_REPLAY_COST_CAP
        && match model.vertex_named_meet(def) {
            None => true,
            Some(NamedMeet::Point(meet, frame)) => frame.is_some() && meet.narrow().is_none(),
            // No road walks: the definition is refused before any replay.
            Some(NamedMeet::NoPoint) => false,
        }
}

/// **The deepest remembered prefix of this vertex's chain, within two motion nodes of its leaf.**
///
/// Returns the key it hit (so the caller that owns `&mut Model` can consume it), how many chain
/// nodes that value already folded, and the value itself.
///
/// **Two steps, and the bound is the producer's, not a round number.** `chain_motion` in
/// `transform.rs` records at most two nodes for one call — a rotation and a translation — so two
/// steps always reach the previous generation and a third could only reach a generation that was
/// already consumed. Without a bound a miss would walk the whole history doing a failed lookup per
/// node, and the paid door would pay that on every rung of the ladder.
fn remembered_prefix(
    model: &Model,
    base: [nacre_exact::Rat; 3],
    leaf: Handle<nacre_topo::MotionNode>,
    bits: usize,
) -> Option<(PrefixKey, usize, [HpBounded; 3])> {
    let mut anc = model.motion(leaf).parent;
    for _ in 0..2 {
        let a = anc?;
        if let Some((folded, p)) = model.prefix_hp(base, a, bits) {
            return Some(((base, a, bits), *folded, p.clone()));
        }
        anc = model.motion(a).parent;
    }
    None
}

/// **The accelerators a realization may use** — what it may read to go faster ([`PlaneMemo`], for
/// a batch) and what it learned that the prefix table could keep ([`PrefixWrite`]). Neither
/// changes an answer; both are why this travels beside the definition instead of inside it.
#[derive(Default)]
pub(crate) struct Accel<'a> {
    pub(crate) prefix: Option<PrefixWrite>,
    pub(crate) planes: Option<&'a mut PlaneMemo>,
}

/// What a realization learned that the accelerator could keep: the entry it consumed (if any) and
/// the one it produced. Filled on the way down, acted on by whoever holds `&mut Model`.
pub(crate) struct PrefixWrite {
    pub(crate) used: Option<PrefixKey>,
    pub(crate) key: PrefixKey,
    pub(crate) value: (usize, [HpBounded; 3]),
}

/// **Whether this vertex continues a chain the accelerator is already following.**
///
/// Not a `bool`. At a call site `true` says nothing about what is being claimed, and the claim
/// here is specific: *the vertex being pushed is the image of one realized before, so its prefix is
/// worth keeping for the next motion*. Only `transform` can say that. An arrangement's result
/// vertex is nobody's prefix — remembering it would grow the table by an entry per boolean, for a
/// lookup that can never hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ChainLink {
    /// The image of a vertex that came before — file its prefix.
    Extends,
    /// Minted here. Read the table if it helps, but do not write to it.
    Fresh,
}

/// **`e₁ = (m·m)e − (e·m)m`** — the part of `e` perpendicular to `m`, unnormalized (the caller
/// divides by its length, which is the one radical).
///
/// **A no-op for every cylinder the kit builds today**, whose `ref_dir` is already perpendicular
/// to the axis — so no fixture can tell this from `mm·e`, and planting that very mutation left the
/// corpus green. It is kept, and unit-tested directly, because `CylinderDef::new` only requires
/// `ref_dir × dir ≠ 0`: a slanted reference direction is a *representable* statement, and this is
/// the step that stops it landing off the rim.
fn perp_component(
    e: &[nacre_exact::Rat; 3],
    m: &[nacre_exact::Rat; 3],
) -> Option<[nacre_exact::Rat; 3]> {
    let (mm, em) = (nacre_exact::dot3_rat(m, m)?, nacre_exact::dot3_rat(e, m)?);
    let mut out = [nacre_exact::Rat::from_int(0); 3];
    for k in 0..3 {
        out[k] = mm.checked_mul(e[k])?.checked_sub(em.checked_mul(m[k])?)?;
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nacre_exact::Rat;

    fn r(n: i128) -> Rat {
        Rat::from_int(n)
    }

    /// **The funnel's tilt is the truth's nearest `f64`s** — [`rim_tilt`] on the paid budget against
    /// [`nacre_exact::rim_tilt_f64`], bit for bit, on stated cylinders whose axis is not a unit
    /// (`|A| = 2, 3, √11`) and whose seam is off every plane's slope (`t₁ ≠ 0`), under planes that
    /// give irrational tilts. The fixtures of the boolean suite state unit axes and tilt along the
    /// seam, so this is where the `|A|` factor and `t₁`'s sign are held: dropping the one or turning
    /// the other turns it red.
    #[test]
    fn the_funnels_tilt_is_the_truths() {
        let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
        let mut m = Model::new();
        let planes: Vec<_> = [
            ([1.0, 3.0, 5.0], [[0, 0, 0], [5, 0, -1], [0, 5, -3]]),
            ([2.0, -1.0, 7.0], [[0, 0, 0], [1, 2, 0], [0, 7, 1]]),
            (
                [10_000.0, -1.0, 2.0],
                [[0, 0, 0], [1, 10_000, 0], [0, 2, 1]],
            ),
        ]
        .into_iter()
        .map(|(n, pts)| {
            m.push_plane(
                nacre_geom::Plane::from_point_normal(
                    Point3::origin(),
                    nacre_math::Vector3::from_array(n),
                )
                .unwrap(),
                pts.map(|p| p.map(r)),
                None,
                nacre_topo::Orientation::Forward,
            )
            .0
        })
        .collect();
        let mut asked = 0;
        for (dir, seam) in [
            ([0, 0, 2], [3, 4, 0]),
            ([1, 2, 2], [2, 1, -2]),
            ([1, 1, 3], [1, -1, 0]),
        ] {
            let def = nacre_topo::CylinderDef::new(
                [q(1, 4), q(-3, 2), r(2)],
                dir.map(r),
                seam.map(r),
                nacre_exact::BigRat::square_of(q(7, 10)),
            )
            .unwrap();
            let f = |v: [i128; 3]| nacre_math::Vector3::from_array(v.map(|x| x as f64));
            let figure = nacre_geom::Cylinder::from_axis(
                Point3::from_array([0.25, -1.5, 2.0]),
                f(dir),
                f(seam),
                0.7,
            )
            .unwrap();
            let cyl = m.push_cylinder(figure, def.clone(), None);
            for &plane in &planes {
                let name = m.world_plane_name(plane).unwrap();
                let truth = nacre_exact::rim_tilt_f64(&name, &def).expect("oblique");
                assert!(
                    truth[1] != 0.0,
                    "{dir:?} {name:?}: the seam is off the slope"
                );
                match rim_tilt(&m, [cyl, plane], Budget::Paid, &mut PlaneMemo::default()) {
                    Road::Realized((tilt, _)) => assert_eq!(tilt, truth, "{dir:?} {name:?}"),
                    other => panic!("{dir:?} {name:?}: {other:?}"),
                }
                asked += 1;
            }
        }
        assert_eq!(asked, 9);
    }

    /// **A tilt far under the coincidence limit is still a tilt.** The rod of radius `10⁻¹⁸` on
    /// the z axis under the plane `x + 10³⁷ z = 0` tilts by `t = [−10⁻⁵⁵, 0]` — below `2⁻¹⁸⁰`, so
    /// read with a point's floor of `1` it is `[0, 0]`, which is no tilt (`Ellipse::with_tilt`
    /// refuses it) and leaves the rim with no curve where the world's road builds one. The funnel
    /// reads it at its own size: the truth's nearest `f64`s, bit for bit.
    #[test]
    fn a_tilt_under_the_coincidence_limit_is_read_at_its_own_size() {
        let mut m = Model::new();
        let plane = m
            .push_plane(
                nacre_geom::Plane::from_point_normal(
                    Point3::origin(),
                    nacre_math::Vector3::from_array([-1.0, 0.0, -1e37]),
                )
                .unwrap(),
                [[0, 0, 0], [0, 1, 0], [10i128.pow(37), 0, -1]].map(|p| p.map(r)),
                None,
                nacre_topo::Orientation::Forward,
            )
            .0;
        let radius = Rat::new(1, 10i128.pow(18)).unwrap();
        let def = nacre_topo::CylinderDef::new(
            [r(0); 3],
            [r(0), r(0), r(1)],
            [r(1), r(0), r(0)],
            nacre_exact::BigRat::square_of(radius),
        )
        .unwrap();
        let figure = nacre_geom::Cylinder::from_axis(
            Point3::origin(),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
            1e-18,
        )
        .unwrap();
        let cyl = m.push_cylinder(figure, def.clone(), None);
        let name = m.world_plane_name(plane).unwrap();
        let truth = nacre_exact::rim_tilt_f64(&name, &def).expect("oblique");
        assert_eq!(
            truth.map(f64::to_bits),
            [(-1e-55f64).to_bits(), 0.0f64.to_bits()]
        );
        match rim_tilt(&m, [cyl, plane], Budget::Paid, &mut PlaneMemo::default()) {
            Road::Realized((tilt, _)) => {
                assert_eq!(tilt.map(f64::to_bits), truth.map(f64::to_bits));
            }
            other => panic!("{other:?}"),
        }
    }

    /// **A definition that names no point is refused as such, not stopped as a cost.** Three planes
    /// sharing a line and two parallel planes with a third: every road answers `NoPoint` — the
    /// cheap road, the paid road on the pushed vertex, and a cheap road stopped past the replay
    /// budget — and the funnel files the vertex `Unrealized`, so the refine door counts it as
    /// having no way rather than as undecided. Without reading the names, the mixed road would meet
    /// the planes rung after rung and the cache would say `Ceiling`.
    #[test]
    fn a_definition_that_names_no_point_is_refused_as_such() {
        let mut m = Model::new();
        let plane = |m: &mut Model, pts: [[Rat; 3]; 3], n: [f64; 3]| {
            m.push_plane(
                nacre_geom::Plane::from_point_normal(
                    Point3::origin(),
                    nacre_math::Vector3::from_array(n),
                )
                .unwrap(),
                pts,
                None,
                nacre_topo::Orientation::Forward,
            )
            .0
        };
        let diagonal = plane(
            &mut m,
            [[r(0), r(0), r(0)], [r(1), r(-1), r(0)], [r(0), r(0), r(1)]],
            [-1.0, -1.0, 0.0],
        );
        let lid = plane(
            &mut m,
            [[r(0), r(0), r(1)], [r(1), r(0), r(1)], [r(0), r(1), r(1)]],
            [0.0, 0.0, 1.0],
        );
        let w = |a| m.seeded_plane(a);
        let (x0, y0, z0) = (
            w(nacre_exact::Axis::X),
            w(nacre_exact::Axis::Y),
            w(nacre_exact::Axis::Z),
        );
        for (what, tri) in [("pencil", [x0, y0, diagonal]), ("parallel", [z0, lid, x0])] {
            let def = Vertex::ThreePlane(tri);
            assert_eq!(
                m.vertex_named_meet(&def),
                Some(NamedMeet::NoPoint),
                "{what}"
            );
            assert_eq!(
                realize_vertex_cache(&m, &def),
                Err(CacheDecline::Cannot(RealizeError::NoPoint)),
                "{what}: the cheap road"
            );
            assert_eq!(
                read_without_replay(&m, &def).err(),
                Some(CacheDecline::Cannot(RealizeError::NoPoint)),
                "{what}: the road past the budget"
            );
            let vh = push_vertex_realized(
                &mut m,
                def,
                PointCache::Unrealized {
                    value: Point3::origin(),
                },
                ChainLink::Fresh,
            );
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }),
                "{what}: {:?}",
                m.vertex_cache(vh)
            );
            assert_eq!(
                realize_vertex(&m, vh, Precision::NearestF64).err(),
                Some(RealizeError::NoPoint),
                "{what}: the paid road"
            );
        }
    }

    /// **A turned cylinder's cache is its chain realized and rounded once — the same `f64` at twice
    /// the precision.** A cylinder turned 37° about `x` and one turned 30° about `y`, both about
    /// pivots off the origin (so a direction replayed as a point would carry the pivot's
    /// translation and miss), have no world statement; the cache their push left is read against
    /// [`world_cylinder_hp`] at 512 bits, rounded the same way.
    #[test]
    fn a_turned_cylinder_cache_is_its_chain_rounded_once() {
        use nacre_exact::{Angle, Axis, Isometry, Rotation};
        for (axis, deg, pivot) in [
            (Axis::X, 37, [r(1), r(0), r(0)]),
            (Axis::Y, 30, [r(0), r(1), r(2)]),
        ] {
            let mut m = Model::new();
            let c = crate::fixtures::cylinder(
                &mut m,
                Point3::from_array([1.0, 2.0, 0.5]),
                nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
                1.5,
                2.0,
            );
            let Ok(crate::OpOutput::Transform { solid }) = crate::apply(
                &mut m,
                &crate::Operation::Transform {
                    solid: c.solid,
                    isometry: Isometry::rotation(Rotation {
                        axis,
                        pivot,
                        angle: Angle::from_deg(r(deg)).unwrap(),
                    }),
                },
            ) else {
                panic!("the turn")
            };
            let lateral = m
                .shell(m.solid(solid).outer)
                .faces
                .iter()
                .map(|&f| m.face(f).surface)
                .find(|&s| matches!(m.surface(s), Surface::Cylinder { .. }))
                .expect("a lateral face");
            let Surface::Cylinder { def, motion } = m.surface(lateral).clone() else {
                unreachable!()
            };
            assert!(
                motion.is_some() && m.world_cylinder_def(lateral).is_err(),
                "{axis:?}"
            );
            let statement = CylinderStatement::read(&def).expect("the statement");
            let hp = world_cylinder_hp(&m, &def, &statement, motion, 512).expect("the chain");
            let read = |v: [HpBounded; 3]| Realization(Arm::Approached(v)).to_f64().unwrap().0;
            let Some(cache) = m.surface_cache(lateral).cylinder() else {
                unreachable!()
            };
            assert_eq!(
                cache.axis().origin().as_array(),
                read(hp.origin),
                "{axis:?}"
            );
            assert_eq!(
                cache.axis().direction().as_array(),
                read(unit(hp.axis, 512).unwrap()),
                "{axis:?}"
            );
            assert_eq!(
                cache.ref_dir().as_array(),
                read(unit(hp.seam, 512).unwrap()),
                "{axis:?}"
            );
            assert_eq!(cache.radius(), 1.5);
            // And independently: the original cylinder's cache turned in `f64`.
            let pv = pivot.map(|r| r.to_f64());
            let deg = f64::from(deg as i32);
            let at = |p: [f64; 3]| turned_approx(p, axis, deg, pv);
            let dir = |v: [f64; 3]| {
                let (a, o) = (at(v), at([0.0; 3]));
                [a[0] - o[0], a[1] - o[1], a[2] - o[2]]
            };
            assert!(
                near(cache.axis().origin().as_array(), at([1.0, 2.0, 0.5])),
                "{axis:?}"
            );
            assert!(
                near(cache.axis().direction().as_array(), dir([0.0, 0.0, 1.0])),
                "{axis:?}"
            );
            assert!(
                near(cache.ref_dir().as_array(), dir([1.0, 0.0, 0.0])),
                "{axis:?}"
            );
        }
    }

    /// `p` turned `deg` degrees about `axis` through `pivot`, in `f64` — the independent reading the
    /// turned-cylinder locks hold the realizations to (a derivation that shares nothing with the
    /// chain replay it checks).
    fn turned_approx(p: [f64; 3], axis: nacre_exact::Axis, deg: f64, pivot: [f64; 3]) -> [f64; 3] {
        let (s, c) = deg.to_radians().sin_cos();
        let v = [p[0] - pivot[0], p[1] - pivot[1], p[2] - pivot[2]];
        let w = match axis {
            nacre_exact::Axis::X => [v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]],
            nacre_exact::Axis::Y => [c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2]],
            nacre_exact::Axis::Z => [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]],
        };
        [w[0] + pivot[0], w[1] + pivot[1], w[2] + pivot[2]]
    }

    fn near(a: [f64; 3], b: [f64; 3]) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12)
    }

    /// The seam vertices of `solid`'s faces, each with the `f64` of [`seam_point_met`] at 512 bits.
    fn seams_met(m: &Model, solid: Handle<nacre_topo::Solid>) -> Vec<(Handle<Vertex>, [f64; 3])> {
        let mut out = Vec::new();
        for &fh in &m.shell(m.solid(solid).outer).faces {
            let f = m.face(fh);
            for he in std::iter::once(&f.outer).flat_map(|lp| lp.half_edges.iter()) {
                for vh in m.edge(he.edge).vertices {
                    if let Vertex::OnSeam([cyl, cap]) = *m.vertex(vh)
                        && !out.iter().any(|&(v, _)| v == vh)
                    {
                        let p = seam_point_met(m, cyl, cap, 512).expect("the seam meets its cap");
                        out.push((vh, Realization(Arm::Approached(p)).to_f64().unwrap().0));
                    }
                }
            }
        }
        out
    }

    /// **Two roads, one point.** Where the cylinder and its caps are stated in the world, the seam
    /// realized on the rational road (`centre + r·ê`) and met in the world agree to the bit — an
    /// axis-aligned cylinder off the origin and a 3-4-5 tilted one.
    #[test]
    fn the_seam_met_in_the_world_is_the_stated_seam() {
        for axis in [[0.0, 0.0, 1.0], [0.0, 0.6, 0.8]] {
            let mut m = Model::new();
            let c = crate::fixtures::cylinder(
                &mut m,
                Point3::from_array([1.0, 2.0, 0.5]),
                nacre_math::Vector3::from_array(axis),
                1.5,
                2.0,
            );
            let seams = seams_met(&m, c.solid);
            assert!(!seams.is_empty(), "{axis:?}");
            for (vh, met) in seams {
                let Vertex::OnSeam([cyl, cap]) = *m.vertex(vh) else {
                    unreachable!()
                };
                assert!(
                    m.world_cylinder_def(cyl).is_ok(),
                    "{axis:?}: a stated cylinder"
                );
                let stated = seam_point_stated(&m, cyl, cap, 512).expect("the stated road");
                assert_eq!(
                    Realization(Arm::Approached(stated)).to_f64().unwrap().0,
                    met,
                    "{axis:?}"
                );
            }
        }
    }

    /// **A turned cylinder's seam is met in the world.** Three placements where the cap and the
    /// cylinder ride different chains or none of them folds — a cylinder turned about its own axis
    /// (its caps, fixed by the turn, stay as stated), one on an axis whose frame is a node (its
    /// base cap is the frame's plane), and one turned twice: every seam vertex is `Realized`, its
    /// cache the met point at 512 bits rounded the same way.
    #[test]
    fn a_turned_cylinder_seam_is_realized_where_it_meets_its_cap() {
        use nacre_exact::{Angle, Axis, Isometry, Rotation};
        let turn = |m: &mut Model, s, axis, deg: i128, pivot: [Rat; 3]| {
            let Ok(crate::OpOutput::Transform { solid }) = crate::apply(
                m,
                &crate::Operation::Transform {
                    solid: s,
                    isometry: Isometry::rotation(Rotation {
                        axis,
                        pivot,
                        angle: Angle::from_deg(r(deg)).unwrap(),
                    }),
                },
            ) else {
                panic!("the turn")
            };
            solid
        };
        let up = nacre_math::Vector3::from_array([0.0, 0.0, 1.0]);
        let base = Point3::from_array([1.0, 2.0, 0.5]);
        // The independent reading: the unturned seam points `(2.5, 2, 0.5)` and `(2.5, 2, 2.5)`
        // turned in `f64`; for the frame node, the cylinder's own definition.
        let seams_before = [[2.5, 2.0, 0.5], [2.5, 2.0, 2.5]];
        type Check = Box<dyn Fn([f64; 3]) -> bool>;
        let turned_from = |steps: Vec<(Axis, f64, [f64; 3])>| -> Check {
            Box::new(move |p| {
                seams_before.iter().any(|&q| {
                    let q = steps
                        .iter()
                        .fold(q, |q, &(a, d, pv)| turned_approx(q, a, d, pv));
                    near(p, q)
                })
            })
        };
        // The tilted circle is drawn off its frame's origin, at `0.5·û`: on the origin the
        // cylinder's world statement is rational (its axis runs along `ŵ`, its seam along `û`), and
        // `0.5·û` is not — no tilted axis here has a rational length.
        let tilted = nacre_math::Vector3::from_array([1.0, 1.0, 1.0]);
        let tilted_plane = crate::SketchPlane::from_origin_normal(base, tilted).expect("a normal");
        let centre = base + tilted_plane.x_axis * 0.5;
        let on_the_tilted_rim: Check = Box::new(move |p| {
            let k = 1.0 / 3f64.sqrt();
            let c = centre.as_array();
            let v = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            let h = (v[0] + v[1] + v[2]) * k;
            let radial = (v.iter().map(|c| c * c).sum::<f64>() - h * h).sqrt();
            (radial - 1.5).abs() < 1e-12 && (h.abs() < 1e-12 || (h - 2.0).abs() < 1e-12)
        });
        let cases: Vec<(&str, Model, Handle<nacre_topo::Solid>, Check)> = vec![
            {
                let mut m = Model::new();
                let c = crate::fixtures::cylinder(&mut m, base, up, 1.5, 2.0);
                let s = turn(&mut m, c.solid, Axis::Z, 37, [r(1), r(0), r(0)]);
                let check = turned_from(vec![(Axis::Z, 37.0, [1.0, 0.0, 0.0])]);
                ("about its own axis", m, s, check)
            },
            {
                let mut m = Model::new();
                let Ok(crate::OpOutput::DatumPlane { frame, .. }) = crate::apply(
                    &mut m,
                    &crate::Operation::DatumPlane {
                        def: crate::DatumDef::Stated(tilted_plane),
                    },
                ) else {
                    panic!("the tilted datum")
                };
                let ring = crate::Ring2d::circle(nacre_math::Point2::from_array([0.5, 0.0]), 1.5)
                    .expect("a circle");
                let Ok(crate::OpOutput::Extrude { solid, .. }) = crate::apply(
                    &mut m,
                    &crate::Operation::Extrude {
                        frame,
                        profile: crate::Profile2d::from_normalized_rings(ring, vec![]),
                        dist: 2.0,
                    },
                ) else {
                    panic!("the tilted cylinder")
                };
                ("on a frame node", m, solid, on_the_tilted_rim)
            },
            {
                let mut m = Model::new();
                let c = crate::fixtures::cylinder(&mut m, base, up, 1.5, 2.0);
                let s = turn(&mut m, c.solid, Axis::X, 37, [r(0), r(1), r(0)]);
                let s = turn(&mut m, s, Axis::Y, 30, [r(2), r(0), r(1)]);
                let check = turned_from(vec![
                    (Axis::X, 37.0, [0.0, 1.0, 0.0]),
                    (Axis::Y, 30.0, [2.0, 0.0, 1.0]),
                ]);
                ("turned twice", m, s, check)
            },
        ];
        for (what, m, solid, check) in cases {
            let seams = seams_met(&m, solid);
            assert!(!seams.is_empty(), "{what}");
            for (vh, met) in seams {
                let Vertex::OnSeam([cyl, _]) = *m.vertex(vh) else {
                    unreachable!()
                };
                assert!(
                    m.world_cylinder_def(cyl).is_err(),
                    "{what}: no world statement"
                );
                let PointCache::Realized { value: coord, .. } = m.vertex_cache(vh) else {
                    panic!("{what}: {:?}", m.vertex_cache(vh))
                };
                assert_eq!(coord.as_array(), met, "{what}");
                assert!(
                    check(met),
                    "{what}: {met:?} is not where the definition puts it"
                );
            }
        }
    }

    /// **A refusal the statement shows is no cost.** A cylinder statement whose rationals leave
    /// `Rat` — `e₁·e₁` past `i128`, or the tip `o + dir` — has no road at any depth, so on a chain
    /// one node past [`CHEAP_REPLAY_COST_CAP`] the cheap road answers `Unrealized`, not `Ceiling`
    /// (a promise that a paid realization can still answer); a rim's centre, which reads only the
    /// tip `o + dir`, and a tilted rim's tilt likewise. The fixture's own statement on that chain
    /// is the control: stopped by the cost.
    #[test]
    fn a_statement_with_no_road_is_refused_before_the_cost_is_weighed() {
        use nacre_exact::{Angle, Axis, Isometry, Rotation};
        let mut m = Model::new();
        let mut solid = crate::fixtures::cylinder(
            &mut m,
            Point3::from_array([1.0, 2.0, 0.5]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            1.5,
            2.0,
        )
        .solid;
        for _ in 0..=CHEAP_REPLAY_COST_CAP {
            let Ok(crate::OpOutput::Transform { solid: s }) = crate::apply(
                &mut m,
                &crate::Operation::Transform {
                    solid,
                    isometry: Isometry::rotation(Rotation {
                        axis: Axis::X,
                        pivot: [r(0); 3],
                        angle: Angle::from_deg(r(37)).unwrap(),
                    }),
                },
            ) else {
                panic!("the turn")
            };
            solid = s;
        }
        let def_cyl = m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .map(|&f| m.face(f).surface)
            .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
            .expect("a lateral face");
        let Surface::Cylinder { def, motion } = m.surface(def_cyl).clone() else {
            unreachable!()
        };
        assert!(motion.is_some_and(|leaf| m.chain_deeper_than(leaf, CHEAP_REPLAY_COST_CAP)));
        assert!(matches!(
            cylinder_realization(&m, &def, motion, Budget::Cheap),
            Road::Ceiling
        ));
        let z = [r(0), r(0), r(1)];
        for (what, origin, ref_dir) in [
            ("e₁·e₁", [r(0); 3], [r(1 << 64), r(0), r(0)]),
            ("o + dir", [r(0), r(0), r(i128::MAX)], [r(1), r(0), r(0)]),
        ] {
            let wide =
                nacre_topo::CylinderDef::new(origin, z, ref_dir, nacre_exact::BigRat::from(r(1)))
                    .unwrap();
            assert!(CylinderStatement::read(&wide).is_none(), "{what}");
            assert!(
                matches!(
                    cylinder_realization(&m, &wide, motion, Budget::Cheap),
                    Road::Unrealized
                ),
                "{what}"
            );
        }
        // A rim's centre reads only the axis tip, and reads it before its cost the same way.
        let cap = m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .map(|&f| m.face(f).surface)
            .find(|&h| matches!(m.surface(h), Surface::Plane { .. }))
            .expect("a cap");
        let tipless = nacre_topo::CylinderDef::new(
            [r(0), r(0), r(i128::MAX)],
            z,
            [r(1), r(0), r(0)],
            nacre_exact::BigRat::from(r(1)),
        )
        .unwrap();
        let figure = nacre_geom::Cylinder::from_axis(
            Point3::from_array([0.0, 0.0, 0.0]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
            1.0,
        )
        .unwrap();
        let cyl = push_cylinder_realized(&mut m, figure, tipless, motion);
        for pair in [[cyl, cap], [cap, cyl]] {
            assert!(matches!(
                rim_centre(&m, pair, Budget::Cheap, &mut PlaneMemo::default()),
                Road::Unrealized
            ));
        }
        assert!(matches!(
            rim_centre(&m, [def_cyl, cap], Budget::Cheap, &mut PlaneMemo::default()),
            Road::Ceiling
        ));
        // A tilted rim's tilt reads the whole statement before its cost the same way: an axis
        // `(0, 1, 1)` is oblique to the cap.
        let slant = [r(0), r(1), r(1)];
        for (what, origin, ref_dir, ceiling) in [
            ("control", [r(0); 3], [r(1), r(0), r(0)], true),
            ("e₁·e₁", [r(0); 3], [r(1 << 64), r(0), r(0)], false),
            (
                "o + dir",
                [r(0), r(0), r(i128::MAX)],
                [r(1), r(0), r(0)],
                false,
            ),
        ] {
            let def = nacre_topo::CylinderDef::new(
                origin,
                slant,
                ref_dir,
                nacre_exact::BigRat::from(r(1)),
            )
            .unwrap();
            let cyl = push_cylinder_realized(&mut m, figure, def, motion);
            assert_eq!(
                m.plane_cylinder_relation(cap, cyl),
                Some(nacre_exact::AxisRelation::Oblique),
                "{what}"
            );
            let road = rim_tilt(&m, [cyl, cap], Budget::Cheap, &mut PlaneMemo::default());
            match ceiling {
                true => assert!(matches!(road, Road::Ceiling), "{what}: {road:?}"),
                false => assert!(matches!(road, Road::Unrealized), "{what}: {road:?}"),
            }
        }
    }

    /// **Past the replay budget the seam waits for the paid door, and the door answers.** A cylinder
    /// turned 193 times — its chain one node past [`CHEAP_REPLAY_COST_CAP`] — keeps its seam
    /// vertices `Ceiling` (the cheap road declines by cost, not for want of a road), and
    /// [`refine_caches`] raises every one of them to `Realized` through the same meet.
    #[test]
    fn a_seam_past_the_replay_budget_waits_for_the_paid_door() {
        use nacre_exact::{Angle, Axis, Isometry, Rotation};
        let mut m = Model::new();
        let mut solid = crate::fixtures::cylinder(
            &mut m,
            Point3::from_array([1.0, 2.0, 0.5]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            1.5,
            2.0,
        )
        .solid;
        for _ in 0..=CHEAP_REPLAY_COST_CAP {
            let Ok(crate::OpOutput::Transform { solid: s }) = crate::apply(
                &mut m,
                &crate::Operation::Transform {
                    solid,
                    isometry: Isometry::rotation(Rotation {
                        axis: Axis::X,
                        pivot: [r(0); 3],
                        angle: Angle::from_deg(r(37)).unwrap(),
                    }),
                },
            ) else {
                panic!("the turn")
            };
            solid = s;
        }
        let seams: Vec<Handle<Vertex>> = m
            .reachable()
            .vertices
            .into_iter()
            .filter(|&v| matches!(*m.vertex(v), Vertex::OnSeam(_)))
            .filter(|&v| {
                m.shell(m.solid(solid).outer).faces.iter().any(|&f| {
                    m.face(f)
                        .outer
                        .half_edges
                        .iter()
                        .any(|he| m.edge(he.edge).vertices.contains(&v))
                })
            })
            .collect();
        assert!(!seams.is_empty());
        // On that chain the cylinder funnel leaves a new statement the figure it was handed, bit
        // for bit. This pins the outcome, not the cost guard: past 192 turns the 256-bit rung
        // cannot decide either (the cap is sized so it can inside it), so the funnel without its
        // depth test answers the same — measured, that plant stays green. The guard's effect is
        // the replay not paid, which no result shows.
        let Some(Surface::Cylinder { def, motion }) = m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .map(|&f| m.surface(m.face(f).surface).clone())
            .find(|s| matches!(s, Surface::Cylinder { .. }))
        else {
            panic!("a lateral face")
        };
        let wider = nacre_topo::CylinderDef::new(
            def.origin(),
            def.dir(),
            def.ref_dir(),
            nacre_exact::BigRat::from(r(4)),
        )
        .unwrap();
        let figure = nacre_geom::Cylinder::from_axis(
            Point3::from_array([0.1, 0.2, 0.3]),
            nacre_math::Vector3::from_array([0.0, 0.6, 0.8]),
            nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
            2.0,
        )
        .unwrap();
        let h = push_cylinder_realized(&mut m, figure, wider, motion);
        assert_eq!(m.surface_cache(h).cylinder(), Some(&figure));
        for &v in &seams {
            assert!(
                matches!(m.vertex_cache(v), PointCache::Ceiling { .. }),
                "{:?}",
                m.vertex_cache(v)
            );
        }
        let report = refine_caches(&mut m).vertices;
        assert!(report.refined >= seams.len(), "{report:?}");
        for &v in &seams {
            assert!(
                matches!(m.vertex_cache(v), PointCache::Realized { .. }),
                "{:?}",
                m.vertex_cache(v)
            );
        }
    }

    /// A reference direction that leans along the axis must lose exactly that lean.
    #[test]
    fn the_perpendicular_component_removes_the_axial_lean() {
        let axis = [r(0), r(0), r(1)];
        // Already perpendicular: unchanged up to the `m·m` scale (1 here).
        assert_eq!(
            perp_component(&[r(1), r(0), r(0)], &axis).unwrap(),
            [r(1), r(0), r(0)]
        );
        // Leaning: `(1,0,5)` against `+z` keeps only its `x`.
        assert_eq!(
            perp_component(&[r(1), r(0), r(5)], &axis).unwrap(),
            [r(1), r(0), r(0)]
        );
        // A non-unit axis scales but still projects: `(0,0,2)` gives `m·m = 4`.
        assert_eq!(
            perp_component(&[r(3), r(0), r(7)], &[r(0), r(0), r(2)]).unwrap(),
            [r(12), r(0), r(0)]
        );
    }

    /// **The rank is the order about the cylinder's axis from its `ref_dir`.**
    ///
    /// The oracle the integration test uses — "the point is on the cylinder" — is satisfied by
    /// *both* rulings, so swapping them leaves it green (planted and measured). This asks the
    /// question that actually distinguishes them. The wall `x = 0` cuts the cylinder about
    /// `(2, 2)` of radius 3 in the rulings `y = 2 ± √5`: from `+x` the upper one sits near 132°
    /// and the lower near 228°, so the upper is rank 0; from `(−1, −1, 0)` (225°) the lower sits
    /// near 3° and comes first.
    #[test]
    fn the_rank_runs_about_the_axis_from_the_seam() {
        let ys = |seam: [Rat; 3]| {
            let def = nacre_topo::CylinderDef::new(
                [r(2), r(2), r(0)],
                [r(0), r(0), r(1)],
                seam,
                nacre_exact::BigRat::from(r(9)),
            )
            .expect("a cylinder");
            wall_rulings(&def, &[r(1), r(0), r(0), r(0)])
                .expect("no overflow")
                .iter()
                .map(|(line, s)| nacre_exact::quad::branch_point_approx(line, s)[1])
                .collect::<Vec<_>>()
        };
        let (up, down) = (2.0 + 5f64.sqrt(), 2.0 - 5f64.sqrt());
        let near = |got: Vec<f64>, want: [f64; 2]| {
            got.len() == 2 && (0..2).all(|k| (got[k] - want[k]).abs() < 1e-12)
        };
        assert!(near(ys([r(1), r(0), r(0)]), [up, down]));
        assert!(near(ys([r(-1), r(-1), r(0)]), [down, up]));
    }

    /// **A read-out coordinate's error covers its rounding, at any size.** An exact arm whose
    /// coordinate is subnormal (`3·2⁻¹⁰⁷⁴ + 2⁻¹¹⁰⁰`) or rounds to `0.0` (`2⁻¹¹⁰⁰`) carries an error
    /// no smaller than its distance to the truth, as an ordinary one (`1/3`) does. The bound is
    /// read at its lower end — `Mag::exp2` is an upper exponent, and reading it there would pass a
    /// bound short of the gap.
    #[test]
    fn a_read_out_coordinate_s_error_covers_its_rounding_at_any_size() {
        // Over the common denominator `3·2¹¹⁰⁰`.
        let d = BigInt::from(3) << 1100usize;
        let n = [
            (BigInt::from(9) << 26usize) + 3,
            BigInt::from(3),
            BigInt::from(1) << 1100usize,
        ];
        let (v, e) = Realization(Arm::Exact(n.clone(), d.clone()))
            .to_f64()
            .expect("every coordinate names an f64");
        // `|n/d − v| ≤ 2^(x−1)`, cleared of denominators: `v = m·2^s` exactly from its bits.
        const A: usize = 2300;
        let mut wrong = Vec::new();
        for k in 0..3 {
            let b = v[k].to_bits();
            let raw = ((b >> 52) & 0x7ff) as i64;
            let frac = b & ((1u64 << 52) - 1);
            let (m, s) = match raw {
                0 => (frac, -1074),
                _ => (frac | (1u64 << 52), raw - 1075),
            };
            let gap = ((&n[k] << A) - ((BigInt::from(m) * &d) << (A as i64 + s) as usize))
                .magnitude()
                .clone();
            let ok = match e[k].exp2() {
                None => gap == num_bigint::BigUint::from(0u8),
                Some(x) => gap <= (d.magnitude() << (A as i64 + x - 1) as usize),
            };
            if !ok {
                wrong.push(format!("axis {k}: value {:e}, error {:?}", v[k], e[k]));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }
}
