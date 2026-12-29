//! The plane/face substrate: per-face (`FaceInfo`) and per-plane-class (`WorkingPlane`) tables and
//! their construction. Everything the boolean engine and its combinatorial queries build on.

use crate::{BoolError, OrReject, RejectReason, reject};
use nacre_exact::Mag;
use nacre_exact::cylinder_pair::PairCurve;
use nacre_geom::Plane;
use nacre_judge::predicate::Judge;
use nacre_judge::{ProofStandard, WitnessPoint};
use nacre_math::{Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::{Edge, Face, HalfEdge, Model, Shell, Solid, Surface, Vertex};
use std::collections::HashMap;

mod corners;
mod cyl_gate;
mod cyl_geom;
mod frames;
mod incidence;
mod pair_reading;
mod standard;
mod table;

pub(crate) use corners::*;
pub(crate) use cyl_gate::*;
pub(crate) use cyl_geom::*;
pub(crate) use frames::*;
pub(crate) use incidence::*;
pub(crate) use pair_reading::*;
pub(crate) use standard::*;
pub(crate) use table::*;

/// **The operands' vertex caches as a paid realization holds them** — for one operation, the
/// `Ceiling` vertices (the cheap road stopped: a history past its cost cap, or two rungs that did
/// not settle) with the cache `crate::realize::paid_point_cache` gives them; every other vertex
/// reads the model's own cache. The gate reads a vertex's proven box here ([`vertex_reach_rat`]),
/// because `Ceiling` means «ask again, pay more», not «nowhere».
///
/// Built by the setup before the gate runs, not by the gate: realization names this module
/// (`crate::realize` reads `JUDGE_PREC_CAP` and world names here), so a gate that realized would
/// close a cycle. Built eagerly over the `Ceiling` vertices only and read without writing — the
/// model stays as a refused boolean must leave it, and a vertex is realized once per operation.
#[derive(Default)]
pub(crate) struct PaidVertices(HashMap<Handle<Vertex>, nacre_topo::PointCache>);

impl PaidVertices {
    /// The table over the vertices `solids` reach whose cache is `Ceiling`, each as `paid`
    /// gives it.
    pub(crate) fn of(
        model: &Model,
        solids: &[Handle<Solid>],
        paid: impl Fn(&Model, Handle<Vertex>) -> nacre_topo::PointCache,
    ) -> Self {
        let reach = model.reachable_from(solids);
        Self(
            reach
                .vertices
                .iter()
                .filter(|&&v| {
                    matches!(
                        model.vertex_cache(v),
                        nacre_topo::PointCache::Ceiling { .. }
                    )
                })
                .map(|&v| (v, paid(model, v)))
                .collect(),
        )
    }

    /// The cache `v` holds once paid for: the table's where it has one, else the model's.
    pub(crate) fn cache<'m>(
        &'m self,
        model: &'m Model,
        v: Handle<Vertex>,
    ) -> &'m nacre_topo::PointCache {
        self.0.get(&v).unwrap_or_else(|| model.vertex_cache(v))
    }
}

/// One row of the boolean's face table — the face vocabulary the engine reads.
///
/// The row is an enum so a cylinder face can *sit in the table* (keeping the face-index space that
/// `surf_ix`/`EdgeFaces`/`plane_ix` share) while the plane data keeps its own struct — plane
/// consumers read through [`FaceRow::plane`], and the population gate decides what flows.
/// The size gap is the `Surface` trade taken again: planes dominate every table (a
/// prism is all planes; a cylinder contributes one lateral row), so boxing the plane data
/// would put an allocation and a pointer chase on the common row to shrink the rare one.
#[allow(clippy::large_enum_variant)]
#[derive(Clone)]
pub(crate) enum FaceRow {
    Plane(FaceInfo),
    Cylinder(CylFaceInfo),
}

impl FaceRow {
    /// The plane data of this row. **Panics on a cylinder row** — every caller sits behind the
    /// population gate or a kind filter (`loop_triples`/`trace_one` skip cylinder rows), so a
    /// cylinder here is an upstream filter bug, and a loud panic beats a silently wrong plane.
    #[inline]
    #[track_caller]
    pub(crate) fn plane(&self) -> &FaceInfo {
        match self {
            FaceRow::Plane(p) => p,
            FaceRow::Cylinder(c) => panic!(
                "a plane-only path reached a cylinder row (face {:?}) — upstream filter bug",
                c.face
            ),
        }
    }

    /// The row's surface, whichever kind it is. Only tests ask this of a row.
    #[cfg(test)]
    #[inline]
    pub(crate) fn surf(&self) -> Handle<Surface> {
        match self {
            FaceRow::Plane(p) => p.surf,
            FaceRow::Cylinder(c) => c.surf,
        }
    }

    /// The row's model face, whichever kind it is.
    #[inline]
    pub(crate) fn face(&self) -> Option<Handle<nacre_topo::Face>> {
        match self {
            FaceRow::Plane(p) => p.face,
            FaceRow::Cylinder(c) => c.face,
        }
    }
}

/// A cylinder face's table row: what `collect_planes` can state about a lateral face
/// without pretending it has a plane's four-piece description (`plane`/`tri`/`n_out`/`tri_pt3`
/// are constant-normal vocabulary — a dummy would be the type lying). The class index lives in
/// the class numbering (`ClassIx::Cyl`); the row carries its class's statement beside its own.
#[derive(Clone, Debug)]
pub(crate) struct CylFaceInfo {
    pub(crate) surf: Handle<Surface>,
    /// See [`FaceInfo::face`].
    pub(crate) face: Option<Handle<nacre_topo::Face>>,
    /// The `Orientation` flag as a sign — same reading as [`FaceInfo::orient_sign`]: `+1` when
    /// the stored surface normal (radially outward) is this face's outward.
    pub(crate) orient_sign: i8,
    /// The motion-history leaf of the cylinder's truth, `None` for a constructed one.
    pub(crate) motion: Option<Handle<nacre_topo::MotionNode>>,
    /// **This row's own statement of its cylinder, in the world** — what `surf` states, carried out
    /// by its chain ([`nacre_topo::Model::world_cylinder_rat`]). The model writes this face's
    /// corners and arcs in it: a pierce corner's `rank` counts from its seam, an arc's vertices
    /// run counter-clockwise about its axis. A reader of those reads them here, and restates
    /// what it read about the class's axis ([`RimArc::about`]). `None` when the truth is written
    /// in a frame its chain's fold does not carry out exactly (a turn off the quarters, a circle
    /// off a frame's origin along an irrational axis length, or overflow).
    pub(crate) stated: Option<nacre_topo::CylinderRat>,
    /// **The class's statement of this row's surface, in the world** — the class representative's,
    /// which is `stated` unless another handle states the same surface on a lower row
    /// ([`CylFaceInfo::restated_in`]). Every reading below it is in this statement, and so is every
    /// question the gate and the arrangement ask: the tracer (which works off the face table,
    /// never the `Model`) asks ⊥-ness and axis parameters of it. `None` where `stated` is;
    /// consumers decline by their own names, and the population gate refuses such a boolean before
    /// the arrangement runs.
    pub(crate) def: Option<nacre_topo::CylinderRat>,
    /// This lateral **face**'s range in the axis parameter `t` (of the raw `def.dir()`) **where every
    /// boundary section is a circle** — the least and greatest height of its rims, `t = −(n·o + d)/(n·m)`
    /// per cap plane (`cyl_geom::lateral_t_range`). `None` when a cap has no narrow rational name, the
    /// rims stand at fewer than two heights, or a boundary section is oblique: an ellipse has no one
    /// height. It is the face's ends **as heights**, for the readers that compare them with heights
    /// on a line (the graze fold, `cyl_gate::lateral_stretches`, and the tangency rows' fallback,
    /// `cyl_gate::tangency_rows`); the readers that need only how far the face reaches read the
    /// footprint's span.
    ///
    /// **This is a range, not a promise about the loop's shape.** The face's shape — its whole rims
    /// and every other cycle (a panel, a chain rim, a hole) — is
    /// `combinatorics::FaceLoops::cycles`' question (`arrangement::lateral_shape`), and the two
    /// lateral roads ask it there before they read anything.
    ///
    /// It is read from the ⊥ carriers' stations, not from "the face's two whole rims": a panel
    /// or a chain rim has no such pair.
    pub(crate) stretch: Option<[nacre_exact::Rat; 2]>,
    /// The face's [`Footprint`] on its own chart: how far it reaches along the axis — the hull of the
    /// bands its boundary sections sweep (`cyl_geom::lateral_axial_reach`), [`CylFaceInfo::stretch`]
    /// where every section is a circle — and its angular extent. The population gate's rectangle
    /// reads it (`lateral_spans`): a wider rectangle only refuses more.
    pub(crate) footprint: Footprint,
}

impl CylFaceInfo {
    /// **This row's readings moved into `class`'s statement of its surface** — the same surface
    /// (`stated.same_surface(class)`), so the two axes are one line: `m_own = λ·m_class` and
    /// `o_own − o_class = μ·m_class`, and a point at the own parameter `t` stands at the class
    /// parameter `λt + μ`. The axis ranges go through that map (their ends exchanged where
    /// `λ < 0`; an outward-rounded range stays outward), the angular extent turns about the
    /// class's axis ([`RimArc::about`]), and `def` becomes `class`. Arithmetic that runs out
    /// leaves a reading unstated (`None`, the whole circle is never narrower), as a face whose
    /// reading could not be made has it.
    pub(crate) fn restated_in(&mut self, class: &nacre_topo::CylinderRat) {
        use nacre_exact::dot_rat;
        let Some(own) = self.stated.clone() else {
            return;
        };
        let (m, mc) = (own.dir(), class.dir());
        let map = (|| {
            let mm = dot_rat(&mc, &mc)?;
            let inv = nacre_exact::Rat::new(mm.denom(), mm.numer())?;
            let lambda = dot_rat(&m, &mc)?.checked_mul(inv)?;
            let (o, oc) = (own.origin(), class.origin());
            let w = nacre_exact::vec_sub_rat(&o, &oc)?;
            Some((lambda, dot_rat(&w, &mc)?.checked_mul(inv)?))
        })();
        let moved = |range: Option<[nacre_exact::Rat; 2]>| {
            let ([lo, hi], (lambda, mu)) = (range?, map?);
            let at = |t: nacre_exact::Rat| lambda.checked_mul(t)?.checked_add(mu);
            let (a, b) = (at(lo)?, at(hi)?);
            Some(if a <= b { [a, b] } else { [b, a] })
        };
        self.stretch = moved(self.stretch);
        self.footprint.span = moved(self.footprint.span);
        if let Theta::Arc(arc) = self.footprint.theta {
            self.footprint.theta = Theta::Arc(arc.about(&m, &mc));
        }
        self.def = Some(class.clone());
    }
}

/// **A lateral face's footprint on its own chart `(t, θ)`** — the bounding rectangle of
/// the region the face occupies there (a lateral *is* a region of its chart). Conservative for
/// a chain rim or a notched face: wider, never narrower, so a clearance proved against it holds
/// for the face. It is also how an **edge** or a **line** on the cylinder is a piece
/// ([`pieces_clear`] says how). The one question asked of two of them is [`pieces_clear`]; a parallel
/// wall's faces
/// read only its span and take the angle as the whole circle ([`face_clears_footprint`]), which is
/// wider and so still sound. Where a tangency row can read the face's own stretches of the line
/// (`cyl_geom::lateral_sides_on_ruling`), it prefers them to the angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Footprint {
    /// The axis-parameter extent — [`CylFaceInfo::footprint`]'s doc says how it is read.
    pub(crate) span: Option<[nacre_exact::Rat; 2]>,
    /// The angular extent ([`Theta`]).
    pub(crate) theta: Theta,
}

/// **A piece's angular extent about its cylinder's axis.** Every variant is a set of radial
/// directions — the whole turn, an arc, one direction — so a reach or a clearance asked of a piece
/// reads one value whatever the piece is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Theta {
    /// The whole circle, or an extent this road could not state (an irrational corner, rims that
    /// do not chain into one arc) — read as the whole circle, which is conservative.
    Whole,
    /// The arc the face's rims trace ([`lateral_theta_extent`]), or one arc of a loop.
    Arc(RimArc),
    /// **One direction**: the radial vector, of the cylinder's radius, of a line along the axis
    /// that lies on the cylinder — a ruling. An arc with one end.
    At([nacre_exact::Rat; 3]),
}

impl Theta {
    /// **The angle of the line along the axis through `p`**, a point on the cylinder `(o, m)` —
    /// `p − o` off the axis ([`nacre_exact::off_axis_rat`]). A «not apart» answer leans on its
    /// length being the radius, so `p` is on the cylinder; an «apart» proof holds for any `p`, the
    /// line's own reach along it being exact. `None` is `Rat` overflow.
    pub(crate) fn at_line(
        p: &[nacre_exact::Rat; 3],
        o: &[nacre_exact::Rat; 3],
        m: &[nacre_exact::Rat; 3],
    ) -> Option<Self> {
        let w = nacre_exact::vec_sub_rat(p, o)?;
        Some(Self::At(nacre_exact::off_axis_rat(&w, m)?))
    }
}

/// An arc of a cylinder's cross-section, by two **radial vectors** of the cylinder's radius — a
/// rim point's direction off the axis — `from → to` counter-clockwise about the axis
/// direction. A whole circle is [`Theta::Whole`] and one direction [`Theta::At`]; a `from` and a
/// `to` pointing one way (two names of one corner) read as the whole circle ([`arc_contains`]),
/// which is that arc. Rational, as every corner a prism's rim has is: a seam point when the reference
/// direction's norm is (`inv_sqrt_rat`), a pierce corner when its root is
/// ([`nacre_exact::quad::QuadVal::as_rat`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct RimArc {
    pub(crate) from: [nacre_exact::Rat; 3],
    pub(crate) to: [nacre_exact::Rat; 3],
}

impl RimArc {
    /// **This arc — counter-clockwise about `own` — as the arc counter-clockwise about `other`**, a
    /// direction parallel to `own`: the same set of radial directions, its ends exchanged where the
    /// two point opposite ways. An arc is stated about the axis of the cylinder whose rim it is, and
    /// two statements of parallel axes may write them opposite ways; a reader that lays an arc in
    /// another statement's frame reads it through this.
    pub(crate) fn about(
        self,
        own: &[nacre_exact::Rat; 3],
        other: &[nacre_exact::Rat; 3],
    ) -> RimArc {
        if axes_oppose(own, other) {
            RimArc {
                from: self.to,
                to: self.from,
            }
        } else {
            self
        }
    }
}

/// **Are two parallel axis directions written opposite ways?** — then «counter-clockwise about the
/// axis» in the one is clockwise in the other.
pub(crate) fn axes_oppose(a: &[nacre_exact::Rat; 3], b: &[nacre_exact::Rat; 3]) -> bool {
    nacre_exact::dot_sign_rat(a, b) == nacre_exact::Orient::Negative
}

/// The sign of `(u × x)·m` ([`nacre_exact::turn_sign_rat`]) with the second direction `x` carrying one radical: `(u × x)·m = x·(m × u)` is
/// linear in `x`, so it is one [`nacre_exact::quad::QuadVal`] and its sign is exact.
fn turn_sign(
    u: &[nacre_exact::Rat; 3],
    x: &[nacre_exact::quad::QuadVal; 3],
    m: &[nacre_exact::Rat; 3],
) -> Option<nacre_exact::Orient> {
    let mu = nacre_exact::cross3_rat(m, u)?;
    let mut acc = nacre_exact::quad::QuadVal::from_rat(nacre_exact::Rat::from_int(0));
    for k in 0..3 {
        acc = acc.checked_add(&x[k].checked_mul_rat(mu[k])?)?;
    }
    Some(acc.sign())
}

/// Whether the radial direction `x` lies on the arc `from → to` (counter-clockwise about `m`,
/// ends included). The sign of `(u × v)·m` says whether `v` is counter-clockwise of `u` by less
/// than a half turn; an arc of more than a half turn is the complement of the shorter way round —
/// the same three-way reading `nacre_geom::mixed`'s arc containment makes in 2D. `x` may carry one
/// radical (a root of the arc's circle on a line): every question here is linear in it.
fn arc_contains(
    arc: &RimArc,
    x: &[nacre_exact::quad::QuadVal; 3],
    m: &[nacre_exact::Rat; 3],
) -> Option<bool> {
    use nacre_exact::Orient;
    let ft = nacre_exact::turn_sign_rat(&arc.from, &arc.to, m);
    // `(from × x)·m` and `(x × to)·m = −(to × x)·m`.
    let fx = turn_sign(&arc.from, x, m)?;
    let tx = turn_sign(&arc.to, x, m)?;
    Some(if ft == Orient::Positive {
        fx != Orient::Negative && tx != Orient::Positive
    } else if ft == Orient::Negative {
        !(tx == Orient::Positive && fx == Orient::Negative)
    } else if nacre_exact::dot_sign_rat(&arc.from, &arc.to) == Orient::Positive {
        true // `from` and `to` point the same way: the whole circle
    } else {
        fx != Orient::Negative // exactly a half turn
    })
}

/// A rational direction as [`arc_contains`] reads it.
fn rat_dir(x: &[nacre_exact::Rat; 3]) -> [nacre_exact::quad::QuadVal; 3] {
    x.map(nacre_exact::quad::QuadVal::from_rat)
}

/// **A plane's statement in the world: its canonical name there, and which way that name faces.**
///
/// The name answers «where» and carries no direction (its first nonzero component is positive);
/// `sense` answers «which way» against it, from the truth
/// ([`nacre_topo::Model::world_plane_name_sense`]). One value, so a row cannot hold a world name
/// without its sense — a reader that needs a direction asks this, never the plane cache.
#[derive(Clone, Debug)]
pub(crate) struct WorldName {
    pub(crate) name: nacre_exact::PlaneName,
    /// `Forward` when `name`'s normal points the way the plane faces (its truth's `sense`).
    pub(crate) sense: nacre_topo::Orientation,
}

impl WorldName {
    /// The surface's world statement, or why it has none (the door's own cause,
    /// [`nacre_topo::Model::world_plane_name`]).
    ///
    /// **The name is never dropped for want of a sense.** Both come from the same truth — the
    /// sense exists wherever the world name does (the name is derived from the plane's points, and
    /// collinear points have no name) — so a missing sense beside a present name is a broken door,
    /// not an input. Dropping the name there would silently move the class merge off its name road.
    pub(crate) fn of(
        model: &Model,
        surf: Handle<Surface>,
    ) -> Result<WorldName, nacre_topo::WorldFail> {
        let name = model.world_plane_name(surf)?;
        let sense = model
            .world_plane_name_sense(surf)
            .expect("a plane with a world name faces some way in the world");
        Ok(WorldName { name, sense })
    }
}

/// A face's supporting plane plus the exact in/out data the boolean needs.
///
/// An `orient3d` against a face answers `+1` when the implicit point lies on its **witness
/// triangle's right-hand-normal side** — the convention is tied to the triangle (`tri_pt3`), never
/// to `plane`. The triangle is wound to the face's *stated* outward — the way its plane faces (the
/// truth's `sense`) × `orientation`, the reading props and STEP trust — by those truth bits
/// (`collect_planes`), and `validate`'s `FaceMisoriented` holds the loop's winding to the same
/// statement at every op.
#[derive(Clone)]
pub(crate) struct FaceInfo {
    pub(crate) surf: Handle<Surface>,
    /// The face this plane came from. Distinguishes two coplanar faces that share one `Surface` (a
    /// Cut splits one face into disjoint pieces reusing its surface), which `surf` alone collapses.
    /// `surf_ix` keys on this.
    ///
    /// **`None` has no producer today.** It stands for a cap a half-space clip puts on an
    /// operand — a
    /// face that lives for one boolean and is never emitted — and nothing mints those.
    /// Every constructor writes `Some`, so every read `expect`s.
    /// Kept as an `Option` because the table is the natural home for a face the model does not own,
    /// and the next engine that needs one should not have to re-thread the type.
    pub(crate) face: Option<Handle<Face>>,
    pub(crate) plane: Plane,
    /// `+1` when this face's stored plane normal already points out of its solid, `-1` when the
    /// face is `Reversed` and the two oppose — the `Orientation` flag as a sign.
    ///
    /// **This face's**, not its plane class's. The class-frame twin is [`WorkingPlane::frame_sign`],
    /// and one function called with either kind of index would be the single place the
    /// face/plane convention cannot be asserted, because both readings are legitimate.
    /// Separate names, separate questions.
    pub(crate) orient_sign: i8,
    /// The witness: three exact points on the plane (**`WitnessPoint` definitions** — the plane's
    /// own points, or its frame's probes), wound to this face's outward by the truth's sense and
    /// the face's orientation. Built once here and borrowed by every predicate (`plane_def`) —
    /// rebuilt per judgment, it dominates the boolean's runtime.
    pub(crate) tri_pt3: [WitnessPoint; 3],
    /// The motion-history leaf this face's plane was moved by, or `None` for a constructed one.
    /// **The canonical identity of "which motion"** — see [`chain_id_of`].
    pub(crate) motion: Option<Handle<nacre_topo::MotionNode>>,
    /// The surface's plane as **exact rational coefficients in the frame its truth names**
    /// (`Model::surface_name`) — the world when unmoved, the pre-motion frame when moved.
    /// `None` when the producer had no rational description. The judge's pre-motion routes read it
    /// (`Witness::base_coeffs_rat` — the composed-rotation route), and so does the restatement
    /// mirror in `collect_planes`.
    pub(crate) base_rat: Option<[nacre_exact::Rat; 4]>,
    /// The same plane **in the world** — its canonical name there and which way that name faces,
    /// whatever frame the truth is written in ([`WorldName`]) — or why no exact world statement
    /// exists ([`nacre_topo::WorldFail`]: the truth puts it off the rationals, or `Rat` cannot hold
    /// it), so a reader that refuses for its absence refuses by its cause. The class table reads its narrow projection ([`Judge::world_rat`](crate::tolerant::Judge::world_rat)); `base_rat` above
    /// answers the *other* question (the description in the frame the provenance names, which is
    /// what the shared-motion shortcuts cancel).
    pub(crate) world: Result<WorldName, nacre_topo::WorldFail>,
    /// The surface's full canonical name (`Model::surface_name`), **any width** — what
    /// [`WorkingPlane::name_ints`] is folded from, which the judge's name-integer road reads for
    /// the world and for the pre-motion frame alike. `base_rat` above is its narrow projection, kept beside
    /// it because the narrow consumers (the composed-rotation route, the restatement mirror) read
    /// `[Rat; 4]` directly.
    pub(crate) name: Option<nacre_exact::PlaneName>,
    /// Whether this face's witness does not state its plane in the world (`plane_witness`'s
    /// `world_exact`, negated) — the predicate-routing signal, read from the surface's own truth
    /// (`Model::surface`).
    ///
    /// **Set together with `tri_pt3`, and only here.** The surface answers for itself, not its
    /// solid's vertices, and one solid can hold both kinds at once (fuse an axis-aligned hub with
    /// a turned fin).
    ///
    /// **Not a restatement of `world`.** This flag is the licence the exact shortcuts read before
    /// taking the plane's *name* as a world statement, and a moved plane's name speaks its
    /// pre-motion frame — so the flag stays set whatever `world` holds, and the world description
    /// rides *beside* it. Clearing the flag would send a merge through an exact-`f64` triangle
    /// test on the face corners — measured: two unit cubes shifted by `7/11` and `18/11`, sharing
    /// a wall whose two `f64` images differ in the last place, came back as two bodies; the class
    /// merge reads world names, never those corners.
    pub(crate) rotated: bool,
}

pub(crate) fn solid_shell_handles(model: &Model, solid: Handle<Solid>) -> Vec<Handle<Shell>> {
    let s = model.solid(solid);
    std::iter::once(s.outer)
        .chain(s.cavities.iter().copied())
        .collect()
}

/// **Twice the area vector of a face's outer loop** — which way the loop winds about the plane it
/// lies in, the one reading of that here.
///
/// A corner cannot say. At a *reflex* corner the local turn opposes the loop's winding; three
/// consecutive points on one straight line span only rounding, in a direction that is not the
/// plane's (measured 90° off it); and a half-disk's chord spans nothing however many vertices it
/// carries. The Newell sum has no single corner to be fooled by.
///
/// **And its arcs have to be read, or an arc fools it the way a corner fools a turn.** The chord
/// polygon alone winds backwards when an arc dominates the loop — a 270° sector's cap is three
/// points whose triangle turns the other way round, the region between the chords and the long arc
/// lying on the chords' other side. So every circle half-edge adds its **circular segment**'s area
/// vector: `Ellipse::segment_area` about its plane's normal, `Δθ` from the edge's stored `[from, to]`
/// order (counter-clockwise about the axis, the arc convention; `Ellipse::angle_of` is the one
/// spelling of the angle), signed by which way this loop walks it. The numbers are `nacre-geom`'s;
/// the fold is the one `nacre-validate`'s winding witness and `nacre-props`' integrals make on their
/// own, independently of this kernel — with their premise: an arc near zero length whose angle
/// difference rounds below zero reads as nearly a whole turn.
pub(crate) fn outer_area(model: &Model, face: &Face) -> Vector3 {
    let pts: Vec<Point3> = face
        .outer
        .half_edges
        .iter()
        .map(|&he| model.vertex_point(model.he_start(he)))
        .collect();
    let n = pts.len();
    let chords = (0..n).fold(Vector3::zero(), |acc, i| {
        acc + (pts[i] - pts[0]).cross(pts[(i + 1) % n] - pts[0])
    });
    face.outer.half_edges.iter().fold(chords, |acc, he| {
        let c = match model.edge_curve(he.edge) {
            // A pair's curve bounds no planar face: its two carriers are cylinders.
            nacre_geom::Curve::Line(_) | nacre_geom::Curve::PairArc(_) => return acc,
            nacre_geom::Curve::Ellipse(c) => c,
        };
        let [from, to] = model.edge(he.edge).vertices;
        // A closed edge `[v, v]` is the whole turn — its ends cannot say so.
        let dt = if from == to {
            std::f64::consts::TAU
        } else {
            (c.angle_of(model.vertex_point(to)) - c.angle_of(model.vertex_point(from)))
                .rem_euclid(std::f64::consts::TAU)
        };
        let sign = if he.forward { 1.0 } else { -1.0 };
        // The Newell fold is twice the area vector; the segment is scaled to match.
        acc + c.plane_normal() * (2.0 * sign * c.segment_area(dt))
    })
}

/// **Whether any three consecutive points of a face's outer loop turn** in `f64` — the gate
/// `collect_planes` reads before it refuses a loop as `DegenerateFace`. Rounding can make three
/// points on one line pass it, so nothing reads a direction from it: the winding is
/// [`outer_area`]'s.
pub(crate) fn outer_loop_turns(model: &Model, face: &Face) -> bool {
    let pts: Vec<Point3> = face
        .outer
        .half_edges
        .iter()
        .map(|&he| model.vertex_point(model.he_start(he)))
        .collect();
    let n = pts.len();
    (0..n).any(|i| {
        let (a, b, c) = (pts[i], pts[(i + 1) % n], pts[(i + 2) % n]);
        (b - a).cross(c - a).norm() > 0.0
    })
}

/// Which operand a face or segment came from — the boolean's per-cell label needs both solids'
/// material above and below, so provenance cannot be merged away.
///
/// It lives with the plane table rather than with the arrangement because it labels **an
/// operand**, not a segment: this is where the two solids first share one index space, so it is
/// where "whose is this?" first has an answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SolidSide {
    A,
    B,
}

impl SolidSide {
    /// The operand face row `i` belongs to: the face table lists `A`'s `n_a` rows first, then
    /// `B`'s.
    pub(crate) fn of_row(i: usize, n_a: usize) -> Self {
        if i < n_a { SolidSide::A } else { SolidSide::B }
    }

    /// This side's place in a per-solid pair — `A` first.
    pub(crate) fn ix(self) -> usize {
        match self {
            SolidSide::A => 0,
            SolidSide::B => 1,
        }
    }

    /// This side alone, as the presence bits a class carries ([`class_presence`]).
    pub(crate) fn bit(self) -> [bool; 2] {
        let mut out = [false; 2];
        out[self.ix()] = true;
        out
    }
}

/// **Which operands have a face in each class** — `[A, B]` per class of the index space `index`
/// picks out of the face table's classes (the plane classes, or the cylinder classes). A class
/// with no face row reads `[false, false]`.
pub(crate) fn class_presence(
    plane_ix: &[ClassIx],
    n_a: usize,
    n_class: usize,
    index: impl Fn(ClassIx) -> Option<usize>,
) -> Vec<[bool; 2]> {
    let mut out = vec![[false; 2]; n_class];
    for (fi, &ci) in plane_ix.iter().enumerate() {
        if let Some(c) = index(ci) {
            out[c][SolidSide::of_row(fi, n_a).ix()] = true;
        }
    }
    out
}

/// **The solids whose faces a face of a class can meet across the operands** — for a class whose
/// faces are of the solids `x` marks ([`class_presence`]), the other solid of each: `B` where `x`
/// holds `A`'s face, `A` where it holds `B`'s.
pub(crate) fn other_solids(x: [bool; 2]) -> [bool; 2] {
    [x[1], x[0]]
}

/// **Can a face of one class and a face of another be of different solids?** — the classes'
/// presence bits ([`class_presence`]) crossed: `y` marks a solid in [`other_solids`] of `x`. Two
/// faces of one valid solid meet only along their edges, so this is the pairs a contact between
/// the operands can be in — a single face asks it with its own solid's bit (`SolidSide::bit`).
pub(crate) fn across(x: [bool; 2], y: [bool; 2]) -> bool {
    let o = other_solids(x);
    (o[0] && y[0]) || (o[1] && y[1])
}

/// Whose faces each plane class carries: `Some(side)` when every face in the class is that
/// operand's, `None` when both operands have one there.
///
/// **A `None` class is a coplanar contact** — the two solids meet on that plane — so nothing may
/// treat it as belonging to one side.
pub(crate) fn class_owners(
    plane_ix: &[ClassIx],
    n_a: usize,
    n_class: usize,
) -> Vec<Option<SolidSide>> {
    class_presence(plane_ix, n_a, n_class, |ci| match ci {
        ClassIx::Plane(c) => Some(c),
        ClassIx::Cyl(_) => None,
    })
    .into_iter()
    .map(|present| {
        // `dense_planes` numbers a plane class from a face row, so every class has one.
        debug_assert_ne!(present, [false, false], "a plane class with no face row");
        match present {
            [true, false] => Some(SolidSide::A),
            [false, true] => Some(SolidSide::B),
            _ => None,
        }
    })
    .collect()
}

/// A face's class in the arrangement — **which index space the face's surface lives in**.
/// Not a `Vec<usize>`, which would presume every class is a plane: the enum makes a cylinder
/// class unrepresentable as a plane index instead of smuggling it through a sentinel.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub(crate) enum ClassIx {
    /// An index into the dense plane-class table (`arrangement::PlaneSetup::geom`).
    Plane(usize),
    /// An index into the cylinder-class table.
    Cyl(usize),
}

impl ClassIx {
    /// The plane-class index. **Panics on a cylinder class** — same contract as
    /// [`FaceRow::plane`]: plane-only paths sit behind kind filters, and a cylinder here is an
    /// upstream filter bug.
    #[inline]
    #[track_caller]
    pub(crate) fn plane(self) -> usize {
        match self {
            ClassIx::Plane(i) => i,
            ClassIx::Cyl(k) => panic!("a plane-only path got cylinder class {k}"),
        }
    }
}

/// A cylinder class of one boolean: the exact statement the population gate reasons
/// about, beside its f64 cache. One entry per distinct lateral surface, in [`ClassIx::Cyl`]
/// numbering order.
pub(crate) struct WorkingCyl {
    /// The class's representative handle — its lowest face row's. The class may hold faces on
    /// other handles stating the same surface (`plane_classes`); the result's faces and vertices
    /// name this one.
    pub(crate) surf: Handle<Surface>,
    /// The representative's world statement, which every row of the class is read in
    /// ([`CylFaceInfo::def`]).
    pub(crate) def: nacre_topo::CylinderRat,
    /// The f64 twin of `def` — its realization, what a construction figure reads (the rim table
    /// solves a seam vertex's figure on it), while every decision reads `def`. Not a cache of the
    /// model: it lives for one operation, like `WitnessPoint::coord_iv`.
    pub(crate) realized: nacre_geom::Cylinder,
    /// Which operands have a lateral face on this cylinder, `[A, B]` ([`class_presence`]) —
    /// both where two operands' faces lie on it, the cylinder's twin of a coplanar class. It
    /// answers only whether a face here can meet a face of another solid ([`across`]); every answer
    /// that needs a face's solid reads it off the face — the face table's row.
    pub(crate) solids: [bool; 2],
    /// **The lines of two plane classes that lie on this cylinder's lateral face** — the gate's
    /// record ([`SharedRuling`]), carried with the class like `solids` so every road that holds
    /// the table reads it rather than deciding it again.
    pub(crate) shared: Vec<SharedRuling>,
    /// **The lines a sectioned class shares with a class grazing this cylinder** — the gate's
    /// record ([`GrazeLine`]), proved before the two classes' common turn.
    pub(crate) grazed: Vec<GrazeLine>,
    /// **What the gate hands the arrangement about plane classes and this cylinder** — one entry
    /// per class with something to say ([`CylRecord`]), read through the methods below. Every
    /// nameless class of the boolean is here, or the gate refused.
    pub(crate) records: Vec<(usize, CylRecord)>,
    /// **The lateral faces' boxes**, one per face, each end stated exactly ([`lateral_box`]). The
    /// gate's silence is proved against them. A ray's miss is proved against the box of each arc
    /// it meets, which the same function builds for the arc's piece (`combinatorics::arc_box`),
    /// not against these. Built only when a nameless class asks; empty otherwise.
    pub(crate) boxes: Vec<LateralBox>,
    /// **The wall classes this boolean parts the material at along their tangent line** — not the
    /// gate's: the gate states a tangency's geometry ([`Tangency`]) and knows no operation; the
    /// boolean reads each stretch the rows make ([`crate::assembly::TangentStretch`]) under its own
    /// `kind` ([`crate::assembly::pinch`]) and lists here the walls with one that leaves the two
    /// wedges alone. That line is an edge of the result where it can
    /// be one: the wall's class draws it as a knife (`arrangement::rulings_on_class`).
    pub(crate) parting: Vec<usize>,
    /// **Where each lateral face runs through a tangent line** — the gate's record, one entry per
    /// (wall class, lateral face) for every wall class tangent here whose pair writes a row
    /// ([`LateralThrough`]). The knife a parting wall draws on a face is these stretches, read
    /// rather than decided again on the arrangement's rings.
    pub(crate) through: Vec<LateralThrough>,
    /// **Where other solids' lateral faces cross this class's** — `arrangement::pair_contact`'s
    /// record.
    pub(crate) crossings: Vec<LateralCrossing>,
}

/// **What this class and another share** — one record for the two, read with this cylinder first: the
/// stretches of the curve the two cylinders share where a lateral face lies on one or the other
/// about it, and which lie there.
#[derive(Clone, Debug)]
pub(crate) struct LateralCrossing {
    /// The other cylinder's class.
    pub(crate) other: usize,
    /// What the operands' own edges and vertices on the two are named.
    pub(crate) own: std::sync::Arc<OwnRuns>,
    /// The two cylinders, this one first.
    pub(crate) pair: nacre_exact::cylinder_pair::Pair,
    pub(crate) curve: PairCurve,
    /// The stretches of the curve lateral faces of the two classes share.
    pub(crate) pieces: Vec<CrossingPiece>,
    /// **What each solid (`[A, B]`) has about each stretch**, as `pieces` lists them.
    pub(crate) sheets: Vec<[Sheets; 2]>,
    /// **The named points of the curve**, by their rank: the vertices of the lower class's reading
    /// as it counts them, then the points the plane classes cut it at. One table for the two classes.
    pub(crate) named: std::sync::Arc<Vec<NamedPoint>>,
}

/// **What the operands' own edges and vertices on a pair of cylinder classes are named**
/// (`arrangement::own_pairs`).
#[derive(Clone, Debug, Default)]
pub(crate) struct OwnRuns {
    pub(crate) edges: std::collections::HashMap<Handle<nacre_topo::Edge>, OwnRun>,
    /// The rank of each vertex' point among the named ones.
    pub(crate) verts: std::collections::HashMap<Handle<nacre_topo::Vertex>, usize>,
}

/// One such edge: the stretches it runs over, the way the lower class's reading runs them, and whether
/// that is the edge's own way.
#[derive(Clone, Debug)]
pub(crate) struct OwnRun {
    pub(crate) names: Vec<PieceName>,
    pub(crate) same: bool,
}

/// The name of an operand's edge of two cylinders; `None` for another edge.
pub(crate) fn own_run(cyls: &[WorkingCyl], e: Handle<nacre_topo::Edge>) -> Option<&OwnRun> {
    (cyls.iter().flat_map(|c| &c.crossings)).find_map(|x| x.own.edges.get(&e))
}

/// The name of an operand's vertex of two cylinders: the two classes, the lower first, and the rank.
/// `None` for another vertex.
pub(crate) fn own_point(
    cyls: &[WorkingCyl],
    v: Handle<nacre_topo::Vertex>,
) -> Option<PairPointName> {
    cyls.iter().enumerate().find_map(|(k, c)| {
        c.crossings.iter().find_map(|x| {
            Some(PairPointName {
                cyls: [k.min(x.other), k.max(x.other)],
                rank: *x.own.verts.get(&v)?,
            })
        })
    })
}

/// **Which of the four sheets about a stretch of two cylinders' curve a solid's lateral faces are** —
/// each cylinder's surface, parted by the other: `[inside it, outside it]`. Two that touch along the
/// stretch do not part each other, and the halves are the ones on `+θ` and on `−θ` of it about that
/// cylinder's own axis. A face the stretch runs through the inside of is both of its cylinder's.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Sheets {
    /// This cylinder's, inside the other and outside it.
    pub(crate) here: [bool; 2],
    /// The other's, inside this one and outside it.
    pub(crate) there: [bool; 2],
}

impl Sheets {
    /// Whether any is there.
    pub(crate) fn any(self) -> bool {
        self != Sheets::default()
    }

    /// These and `more`.
    pub(crate) fn add(&mut self, more: Sheets) {
        for k in 0..2 {
            self.here[k] |= more.here[k];
            self.there[k] |= more.there[k];
        }
    }

    /// **Does this cylinder's lateral face end on the stretch?** — it lies on one side of it alone.
    pub(crate) fn ends_here(self) -> bool {
        self.here[0] != self.here[1]
    }

    /// The same sheets as the other class reads them.
    pub(crate) fn exchanged(self) -> Self {
        Sheets {
            here: self.there,
            there: self.here,
        }
    }
}

/// **A place along an axis** — one radical, or the stated number of a point of two cylinders' curve.
#[derive(Clone, Debug)]
pub(crate) enum AxisParam {
    Quad(nacre_exact::quad::QuadVal),
    Stated(Box<nacre_exact::NumDef>),
}

impl AxisParam {
    fn stated(&self) -> nacre_exact::NumDef {
        match self {
            AxisParam::Quad(v) => v.into(),
            AxisParam::Stated(v) => (**v).clone(),
        }
    }

    /// `None` where two radicals run out of width.
    pub(crate) fn cmp_value(&self, o: &AxisParam) -> Option<core::cmp::Ordering> {
        match (self, o) {
            (AxisParam::Quad(a), AxisParam::Quad(b)) => a.cmp_value(b),
            _ => Some(self.stated().cmp_value(&o.stated())),
        }
    }
}

impl From<nacre_exact::quad::QuadVal> for AxisParam {
    fn from(v: nacre_exact::quad::QuadVal) -> Self {
        AxisParam::Quad(v)
    }
}

/// **A named point of the curve two cylinders share** — a vertex of the curve, or a point a plane
/// class holds.
#[derive(Clone, Debug)]
pub(crate) struct NamedPoint {
    pub(crate) at: [nacre_exact::NumDef; 3],
    /// The plane classes through it, ascending.
    pub(crate) planes: Vec<usize>,
}

/// **One leg of a stretch**: a branch over the rulings of `ends`, going about the axis from the first
/// to the second — every ruling where there are none — run that way or back.
#[derive(Clone, Debug)]
pub(crate) struct Leg {
    pub(crate) branch: nacre_exact::cylinder_pair::Branch,
    pub(crate) ends: Option<[nacre_exact::cylinder_pair::Ruling; 2]>,
    pub(crate) along: bool,
}

/// **A part of a ruling two cylinders on parallel axes share**: the ruling, and the two heights along
/// this cylinder's stated axis it lies between, the lower first.
#[derive(Clone, Debug)]
pub(crate) struct Upright {
    pub(crate) at: nacre_exact::cylinder_pair::Ruling,
    pub(crate) heights: [nacre_exact::NumDef; 2],
}

/// **Do the two cylinders only touch along a line?** — parallel axes, and one ruling shared.
pub(crate) fn touch_along_a_line(curve: &PairCurve) -> bool {
    matches!(curve, PairCurve::Lines(feet) if feet.len() == 1)
}

/// What a stretch runs through, as one of the two classes reads it.
#[derive(Clone, Debug)]
pub(crate) enum Run {
    /// Axes that are not parallel: the legs, the way this reading runs the piece.
    Legs(Vec<Leg>),
    /// Parallel axes: one ruling, run up this class's axis.
    Upright(Upright),
}

impl Run {
    /// The legs; none on a ruling, which is over one angle alone.
    pub(crate) fn legs(&self) -> &[Leg] {
        match self {
            Run::Legs(l) => l,
            Run::Upright(_) => &[],
        }
    }

    pub(crate) fn upright(&self) -> Option<&Upright> {
        match self {
            Run::Legs(_) => None,
            Run::Upright(u) => Some(u),
        }
    }
}

/// **One stretch of the curve two classes share, as one of them reads it and by the name both use** —
/// the reading of the class with the lower index first is the name's.
#[derive(Clone, Debug)]
pub(crate) struct CrossingPiece {
    /// Its index in this reading's [`LateralCrossing::curve`].
    pub(crate) local: usize,
    /// Its index in the lower class's reading — [`PieceName::place`].
    pub(crate) place: usize,
    /// Whether the two readings run it the same way.
    pub(crate) same: bool,
    /// The points it starts and ends at, the way the lower reading runs it, by their rank —
    /// [`PieceName::ends`].
    pub(crate) ends: Option<[usize; 2]>,
    /// What it runs through, in this reading.
    pub(crate) run: Run,
}

impl CrossingPiece {
    /// Its name, of the two classes in either order.
    pub(crate) fn name(&self, mut cyls: [usize; 2]) -> PieceName {
        cyls.sort_unstable();
        PieceName::new(cyls, self.place, self.ends)
    }
}

/// **The name of a stretch of the curve two cylinder classes share** — a closed piece of it, or a
/// part between two of its named points — one for both their side faces, so that the two say the same
/// edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct PieceName {
    cyls: [u32; 2],
    place: u32,
    ends: Option<[u32; 2]>,
}

/// An index into a table, half as wide: a name is a wall's payload, held once an edge.
fn narrow(i: usize) -> u32 {
    u32::try_from(i).expect("a table in memory is shorter")
}

impl PieceName {
    pub(crate) fn new(cyls: [usize; 2], place: usize, ends: Option<[usize; 2]>) -> Self {
        PieceName {
            cyls: cyls.map(narrow),
            place: narrow(place),
            ends: ends.map(|e| e.map(narrow)),
        }
    }

    /// The two classes, the lower first.
    pub(crate) fn cyls(self) -> [usize; 2] {
        self.cyls.map(|k| k as usize)
    }

    /// Its index in the lower class's reading.
    pub(crate) fn place(self) -> usize {
        self.place as usize
    }

    /// The named points it runs between, the way the lower reading runs the piece; `None` for a
    /// closed piece nothing cuts.
    pub(crate) fn ends(self) -> Option<[usize; 2]> {
        self.ends.map(|e| e.map(|r| r as usize))
    }

    /// The piece run on from `self`'s end to `next`'s, or — `!forward` — back to `next`'s start.
    pub(crate) fn joined(self, next: PieceName, forward: bool) -> Self {
        let ends = match (self.ends, next.ends) {
            (Some([a, _]), Some([_, b])) if forward => Some([a, b]),
            (Some([_, b]), Some([a, _])) => Some([a, b]),
            _ => self.ends,
        };
        PieceName { ends, ..self }
    }

    /// The piece whole, with no end.
    pub(crate) fn closed(self) -> Self {
        PieceName { ends: None, ..self }
    }
}

impl WorkingCyl {
    /// The piece `name` as this class — one of its two — reads it, with the crossing it is of.
    pub(crate) fn piece_named(&self, name: PieceName) -> Option<(&LateralCrossing, CrossingPiece)> {
        let on = |x: &&LateralCrossing| name.cyls().contains(&x.other);
        let stretches: Vec<(&LateralCrossing, &CrossingPiece)> = self
            .crossings
            .iter()
            .filter(on)
            .flat_map(|x| x.pieces.iter().map(move |p| (x, p)))
            .filter(|(_, p)| p.place == name.place())
            .collect();
        if let Some(&(x, p)) = stretches.iter().find(|(_, p)| p.ends == name.ends()) {
            return Some((x, p.clone()));
        }
        // Stretches the cleaning joined, one after another the way the lower reading runs them.
        let from = match name.ends() {
            Some([a, _]) => a,
            None => stretches.first()?.1.ends?[0],
        };
        let to = name.ends().map_or(from, |[_, b]| b);
        let mut run = Vec::new();
        let mut at = from;
        while run.is_empty() || at != to {
            let next = stretches
                .iter()
                .find(|(_, p)| p.ends.is_some_and(|[a, _]| a == at))?;
            if run.len() == stretches.len() {
                return None;
            }
            run.push(*next);
            at = next.1.ends?[1];
        }
        let (x, first) = run[0];
        // The way this reading runs the piece.
        let mut parts: Vec<&Run> = run.iter().map(|(_, p)| &p.run).collect();
        if !first.same {
            parts.reverse();
        }
        let run = match (parts[0], parts[parts.len() - 1]) {
            (Run::Upright(a), Run::Upright(b)) => Run::Upright(Upright {
                at: a.at.clone(),
                heights: [a.heights[0].clone(), b.heights[1].clone()],
            }),
            _ => Run::Legs(parts.iter().flat_map(|r| r.legs()).cloned().collect()),
        };
        let whole = CrossingPiece {
            ends: name.ends(),
            run,
            ..*first
        };
        Some((x, whole))
    }
}

impl LateralCrossing {
    /// Piece `i` of the curve: asked of a stretch with no end, which no ruling is.
    pub(crate) fn piece(&self, i: usize) -> &nacre_exact::cylinder_pair::Piece {
        let PairCurve::Curve { pieces, .. } = &self.curve else {
            unreachable!("a crossing has pieces")
        };
        &pieces[i]
    }

    /// **Does piece `local` run along the cross product of the two cylinders' outward normals**, this
    /// one's first ([`nacre_exact::cylinder_pair::Pair::runs`])? `None` where the two are on one line,
    /// all along: the cylinders touch there.
    pub(crate) fn runs_along(&self, local: usize) -> Option<bool> {
        match self.pair.runs(&self.curve, local)? {
            nacre_exact::Orient::Zero => None,
            way => Some(way == nacre_exact::Orient::Positive),
        }
    }
}

/// **Where one lateral face runs through a tangent wall's line** — an entry of
/// [`WorkingCyl::through`]: the stretches over which the face holds the generators on both sides
/// of the line (`cyl_geom::lateral_sides_on_ruling`, the two sides met), or why the face could not
/// be read there. Each stretch end is the plane classes whose section of the cylinder stands at
/// that height on the line — every one names the point, with the wall, by the pair's tangent root;
/// a station where an arc ends on the line is on one side only, so an end can carry a plane from
/// either side.
///
/// Read face by face: two lateral faces of one solid on one cylinder share no edge (`push_edge`
/// refuses an edge whose two surfaces are one), so where the solid's side runs through the line, one
/// face of it does.
#[derive(Clone, Debug)]
pub(crate) struct LateralThrough {
    /// The tangent wall's plane class.
    pub(crate) wall: usize,
    /// The lateral face's row in the face table.
    pub(crate) face: usize,
    pub(crate) read: Result<Pieces, RejectReason>,
}

/// **What the gate tells the arrangement about one plane class and a cylinder** — an entry of
/// [`WorkingCyl::records`]. A pair with no entry has nothing to say downstream.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CylRecord {
    /// The class's plane runs within the radius and cuts a lateral face: the class's arrangement
    /// draws the cylinder's two rulings, and a disk of the cylinder on the class its chord. The
    /// class has world coefficients (the gate answers a cut only from them), and the readers lean
    /// on «within the radius» as their premise.
    Cuts,
    /// A class with no world statement the cylinder is silent about, with what the gate proved of
    /// it. Every arm proves that **no face of the class reaches this cylinder's lateral faces**, and
    /// that is what the roads asking only [`WorkingCyl::is_silent`] lean on (a segment of the class
    /// splits no ruling or circle of the cylinder, a corner of the class lies off its disks). The
    /// roads that would ask the class's coefficients about this cylinder answer from the record
    /// instead.
    Silent(Silence),
    /// A named class oblique to the axis whose plane touches none of the sections the lateral
    /// faces' boundaries ride ([`boundary_stand`]). The class's own arrangement draws the
    /// cylinder's section truly — the ellipse, whole between a band's rims or cut into arcs where a
    /// rim, a ruling or a segment of the class crosses it — and on the lateral chart the section is
    /// a line like any other (`arrangement::cyl_chart`'s module doc). A face of the class bounded
    /// along it keeps an elliptical edge. The named twin of [`Silence::Sectioned`]: the
    /// class has world coefficients, so the roads that answer a silent class from its record ask
    /// those instead.
    Sections,
    /// A named class whose plane stands exactly `r` from the axis and has a face that does not
    /// clear the lateral faces' strip (`cyl_gate::class_meet`'s tangent arm): it touches the
    /// cylinder along one ruling, and that ruling is a station of its own arrangement — `side = 0`.
    /// A solid's own fillet flat is one, as is another solid's wall tangent to the lateral. Not a
    /// cut: a cut's readers lean on «within the radius», which a tangent plane is not. The nameless
    /// twin is [`Silence::Grazes`].
    Touches,
}

/// **What the gate proved of a nameless class it passed as silent about a cylinder.**
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Silence {
    /// Every lateral face of the cylinder lies strictly on this side of the class's plane — in
    /// [`crate::combinatorics::side_of`]'s convention ([`WorkingPlane::misses`] mints it). A pierce
    /// point or an arc of the cylinder is on that side too, so the roads that side such a point
    /// against the class read it here.
    Beside(i8),
    /// The class's plane may cut the cylinder but is not shown to run along its axis within the
    /// radius (it is oblique to the axis, or the intervals and the reading before its turn cannot
    /// part it from the radius), or cuts it where another cylinder does; every face on it stands apart
    /// from every lateral face's box, and what the cylinder leaves on plane faces goes with it whole
    /// (`cyl_gate::rims_of`). On that class each solid with a lateral face here is
    /// sectioned as if the bore were filled or the boss removed. That reading and the true one
    /// answer alike where the class's faces are (`cyl_gate::fill_together`) — so the cylinder may
    /// carry other records as well, a sectioned class among them. A pierce point or an arc another record puts
    /// on the cylinder has no recorded side of this class: a road that asks one reads it on the
    /// interval road ([`crate::combinatorics::PiercePoint`]), as it does of a
    /// [`Silence::Sectioned`] class.
    ///
    /// Measured over the suite and the kit: of the sites that read such a point on the interval
    /// road, the two asking a pierce point's side (`PierceAt::side`, the pierce arm of
    /// [`crate::combinatorics::side_of`]) and the vertex-witness arm of `nesting`'s ring-box question
    /// answer 0 times, and the coordinate-witness arm (`outside_ring_box`) 28 times — all 28 from
    /// the shape where a filled reading and a true one stand on one cylinder (a bored plate with an
    /// oblique cube fused on, and a box whose wall runs through the bore —
    /// `a_plane_along_the_axis_sections_a_cylinder_with_a_whole_rim`). A class that reads one
    /// cylinder filled and another truly is built where the two stand apart
    /// (`cyl_gate::fill_together`).
    Apart,
    /// The class's plane runs along the axis and cuts the lateral in two rulings, every face on it
    /// stands apart from every lateral face's box, and no other cylinder bounds a lateral face. On that class's own arrangement the solid is
    /// sectioned truly — the rulings are drawn there, and a disk of the cylinder its chord, and
    /// they close the section (their pierce points are interval boxes,
    /// [`crate::combinatorics::PiercePoint`]) — and nowhere else: the lateral chart takes no ruling
    /// of it, since no face of the class reaches the lateral, and the other classes see the class's
    /// faces apart from the cylinder.
    Sectioned,
    /// The class's plane touches the cylinder along one ruling, proved exactly in the frame its
    /// statement is written in ([`Model::cylinder_before_chain`] — the plane's turn is about the
    /// cylinder's axis), and every face on it stands apart from every lateral face's box. A tangent
    /// plane divides nothing: the cylinder lies on one side of it but for that one line, so the
    /// filled reading and the true one are the same and no rim shape is asked. A line of the class
    /// crosses no arc of the cylinder. The ruling it touches along may be one a sectioned class
    /// draws — then the gate records the pair ([`GrazeLine`]) or refuses.
    Grazes,
}

impl WorkingCyl {
    /// The gate's record of the line plane classes `a` and `b` share on this cylinder's lateral
    /// face ([`SharedRuling`]), in either order; `None` where the gate recorded none.
    pub(crate) fn shared_of(&self, a: usize, b: usize) -> Option<&SharedRuling> {
        let line = (a.min(b), a.max(b));
        self.shared.iter().find(|sr| sr.line == line)
    }

    /// Whether class `wc` sections this cylinder along its axis ([`Silence::Sectioned`]) — its own
    /// arrangement draws the cylinder's rulings.
    pub(crate) fn sections_along(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Silent(Silence::Sectioned))
    }

    /// Whether class `wc` sections this cylinder obliquely ([`CylRecord::Sections`]) — its own
    /// arrangement draws the cylinder's ellipse.
    pub(crate) fn sections_oblique(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Sections)
    }

    /// Whether class `wc` touches this cylinder along one ruling ([`Silence::Grazes`]).
    pub(crate) fn grazes(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Silent(Silence::Grazes))
    }

    /// Whether named class `wc` touches this cylinder along one ruling ([`CylRecord::Touches`]).
    pub(crate) fn touches(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Touches)
    }

    /// Whether class `wc`'s own arrangement holds a ruling station of this cylinder — it cuts the
    /// lateral (two rulings) or sections it along the axis ([`Self::draws_rulings`]), or touches it
    /// along one ([`Self::touches`]). Not a [`Silence::Grazes`] class: its faces stand apart from
    /// the lateral, so its tangent line stations nothing.
    pub(crate) fn holds_ruling(&self, wc: usize) -> bool {
        self.draws_rulings(wc) || self.touches(wc)
    }

    /// Whether class `wc`'s plane cuts this cylinder's lateral faces ([`CylRecord::Cuts`]).
    pub(crate) fn cuts(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Cuts)
    }

    /// Whether class `wc`'s arrangement draws this cylinder's rulings — the class cuts the
    /// lateral ([`CylRecord::Cuts`]) or sections it along the axis on its own arrangement
    /// ([`Silence::Sectioned`]). An oblique section draws an ellipse, never a ruling.
    pub(crate) fn draws_rulings(&self, wc: usize) -> bool {
        self.cuts(wc) || self.sections_along(wc)
    }

    /// Whether class `wc`'s arrangement draws this cylinder's section at all — its rulings
    /// ([`Self::draws_rulings`]) or its ellipse ([`Self::sections_oblique`]): where a face of the
    /// class's own trace crosses an arc of the cylinder, the crossing is a point of the section,
    /// named on the cylinder.
    pub(crate) fn draws_section(&self, wc: usize) -> bool {
        self.draws_rulings(wc) || self.sections_oblique(wc)
    }

    /// Whether the gate proved class `wc` silent about this cylinder.
    pub(crate) fn is_silent(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && matches!(r, CylRecord::Silent(_)))
    }

    /// Whether class `wc` reads this cylinder filled ([`Silence::Apart`]).
    pub(crate) fn filled(&self, wc: usize) -> bool {
        self.records
            .iter()
            .any(|&(c, r)| c == wc && r == CylRecord::Silent(Silence::Apart))
    }

    /// Whether class `wc` may meet this cylinder and yet draws nothing of it: read filled, or touched
    /// along a ruling ([`Silence::Grazes`]).
    pub(crate) fn undrawn(&self, wc: usize) -> bool {
        self.records.iter().any(|&(c, r)| {
            c == wc && matches!(r, CylRecord::Silent(Silence::Apart | Silence::Grazes))
        })
    }

    /// Every class the gate proved this whole cylinder beside, with the side.
    pub(crate) fn beside_all(&self) -> impl Iterator<Item = (usize, i8)> + '_ {
        self.records.iter().filter_map(|&(c, r)| match r {
            CylRecord::Silent(Silence::Beside(side)) => Some((c, side)),
            CylRecord::Silent(Silence::Apart | Silence::Sectioned | Silence::Grazes)
            | CylRecord::Cuts
            | CylRecord::Sections
            | CylRecord::Touches => None,
        })
    }

    /// The side of class `wc`'s plane this whole cylinder lies on, when the gate proved one.
    pub(crate) fn beside(&self, wc: usize) -> Option<i8> {
        self.beside_all()
            .find_map(|(c, side)| (c == wc).then_some(side))
    }
}

/// **Whether the gate passed any of `classes` as silent about the cylinders** ([`WorkingCyl::is_silent`]).
/// Not «has no world statement»: a boolean with no cylinder has no gate record, so a nameless class
/// there is not silent.
pub(crate) fn silent_among(cyls: &[WorkingCyl], classes: &[usize]) -> bool {
    classes
        .iter()
        .any(|&k| cyls.iter().any(|cy| cy.is_silent(k)))
}

/// **The interval a lateral face reaches along a direction `d`**, in `d·p` units.
///
/// A point of the face is `p = o + s·m + r·u` with `u ⊥ m` a unit vector and `s` over the face's
/// own span, so `d·p = d·o + s·(d·m) + r·(d·u)` with `(d·u)² ≤ |d⊥|² = d·d − (d·m)²/(m·m)`: the
/// face's projected span widened by a radial reach `ρ = r·|d⊥|`, carried as its square so no root
/// is ever formed. Two clearances read it: a cylinder pair asks two of these against each other,
/// once per direction its shape can state (`cyl_gate::separating_dirs`, `cyl_gate::reaches_apart`
/// — one witness of `cyl_gate::pieces_clear`); a plane that is not across the axis reads `d = n` against its
/// single station (`cyl_gate::laterals_clear_plane`).
///
/// `span = None` is a face whose span could not be stated (`cyl_gate::lateral_spans` empty). The
/// reach is still bounded when `d·m = 0` — the projection is a point whatever `s` is — and
/// unbounded otherwise, which is `None`: nothing proved. That `d·m = 0` case is not a branch of its
/// own; it is the general formula with the `s` term vanishing — and it is what makes the **common
/// perpendicular** answerable at all (`d ⊥ m` for both cylinders, so neither needs a span). The
/// `d·m ≠ 0` arm is what the oblique plane arm reads (`d = n`) and what a cylinder reads along
/// **its own** axis, where the radial term vanishes instead and the reach is the span itself.
/// `None` is also `Rat` overflow. The reach is `[lo − √rho2_lo, hi + √rho2_hi]`: each end is a
/// rational base and a radical the arc may or may not add. With an angular extent the radial term
/// `r·(d·û)` over the face's arc peaks at the direction of `d⊥` when the arc holds it — `√ρ²`, as
/// before — and at an **end** of the arc otherwise, where it is `d·v` for the end's radial vector,
/// a rational folded into the base with a zero radical. One root at most on each end, and no new
/// arithmetic.
struct Reach {
    lo: nacre_exact::Rat,
    hi: nacre_exact::Rat,
    rho2_lo: nacre_exact::Rat,
    rho2_hi: nacre_exact::Rat,
}

#[cfg(test)]
#[path = "../tests/planes.rs"]
mod tests;
