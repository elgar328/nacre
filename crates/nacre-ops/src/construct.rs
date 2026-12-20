//! **Construction arithmetic in rationals**, so that dimensions which ought to
//! coincide actually do.
//!
//! A prism's corners come out of three multiplications and two additions —
//! `origin + x·u + y·v`, then `+ normal·dist` — and in f64 those do not associate.
//! Extruding `7.7` and extruding `1.1` then `6.6` from the same sketch put their top
//! caps one ulp apart, which is not enough to split the model and not little enough
//! to merge: the boolean fuses them into a solid carrying a face of area `9e-16`, and
//! every operation afterwards drags it along. Nothing rejects, nothing is wrong, and
//! nobody is told.
//!
//! Doing the same arithmetic in [`Rat`] fixes it — but only if the rationals are the
//! ones the dimensions were *written* as. Lifting the f64 with `try_from_f64` carries
//! the binary drift in exactly, and exact arithmetic then reproduces it perfectly;
//! [`Rat::from_decimal`] is what recovers `11/10 + 66/10 = 77/10`.
//! No new storage carries this: the two paths reach the same rationals, so their planes intern
//! by name onto one handle and their points realize to bit-identical `f64`s.
//!
//! **The frame has to be rational too, and often is not.** A world or axis-aligned
//! plane has axes in `{0, ±1}`, exactly representable. A plane at 45° does not: its
//! axes are irrational, and lifting their decimals would give vectors that are no
//! longer unit, so `normal·dist` would come out the wrong *length* — a worse error
//! than the one being fixed. So the frame's basis is asked in rationals, of the truth
//! ([`RatFrame::of_fold`] — what the frame node's fold carries to the world), and a frame without
//! one declines rather than approximating —
//! the sketch is then written inside the frame, behind a motion node. Every function here
//! returns `Option` for that reason, and for i128 overflow, which is the same answer for
//! the same reason.

#[cfg(test)]
use crate::ops::SketchPlane;
use crate::ops::{OpError, Profile2d, ProfileRing};
use nacre_exact::{NumDef, Orient, Rat, vec_add_rat, vec_neg_rat, vec_scale_rat};
use nacre_geom::mixed::Edge2d;
use nacre_math::{Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::{Model, MotionNode};

/// A sketch frame whose origin and axes are exact rationals, with the axes proved
/// orthonormal. The fields are private, so a frame comes only from a door that proves it
/// ([`RatFrame::of_fold`], [`RatFrame::identity`], [`RatFrame::orthonormal`]).
///
/// **A frame carried through a reflection is left-handed**, and `parity` says so: the motion
/// carries each axis as `L(·)`, and `L(u) × L(v) = det L · L(w)`. The frame's `ŵ` — the way a
/// sweep runs and the axis an arc wall stands on — is the carried `w`, so [`RatFrame::normal`] is
/// `parity · (x × y)`, and a ring read counter-clockwise in `(x, y)` turns about `ŵ` with the same
/// parity: the statement the frame-node road makes by reading its chain's parity.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RatFrame {
    origin: [Rat; 3],
    x: [Rat; 3],
    y: [Rat; 3],
    parity: i8,
}

#[cfg(test)]
fn lift(p: [f64; 3]) -> Option<[Rat; 3]> {
    Some([
        Rat::from_decimal(p[0])?,
        Rat::from_decimal(p[1])?,
        Rat::from_decimal(p[2])?,
    ])
}

/// The frame a caller *writes*, as `f64` axes, read in rationals — the decimals lifted with
/// `Rat::from_decimal`, orthonormality checked exactly. Test-only: it is the oracle for what a
/// caller's written frame means. The kernel never asks it of a realized frame — lifting a
/// realization reads a coordinate with no short decimal, or an axis that needed normalizing
/// (`0.6000000000000001`), as a different rational; frames are asked of the truth
/// (`ops::exact_frame`).
#[cfg(test)]
impl SketchPlane {
    /// This frame in exact rationals, or `None` if it does not have one.
    ///
    /// The test is orthonormality *of the lifted rationals*, checked exactly rather
    /// than within a tolerance. That is the whole condition: given `x·x = y·y = 1` and
    /// `x·y = 0` exactly, the cross product is a unit normal exactly, so `normal·dist`
    /// has exactly the length `dist` and the sweep lands where the dimension says.
    pub(crate) fn exact(&self) -> Option<RatFrame> {
        RatFrame::orthonormal(
            lift(self.origin().as_array())?,
            lift(self.x_axis().as_array())?,
            lift(self.y_axis().as_array())?,
        )
    }
}

impl RatFrame {
    /// **A frame's basis asked in rationals, never realized** — the origin and `û`, `v̂` a frame
    /// node's fold carries to the world ([`Model::frame_fold`]), each exactly or not at all; the
    /// fold's handedness is the parity.
    ///
    /// **Realizing the axes first and lifting them back does not answer it.** Measured
    /// (`ops::prism::frame_road`): `reduce_direction` turns a `(0.6, 0.8, 0)` axis into the
    /// primitive `(3, 4, 0)` with `|u|² = 25`, and a realization multiplies by a *numerically*
    /// computed `1/5`, landing on `0.6000000000000001`. `Rat::from_decimal` lifts that,
    /// orthonormality fails, and a plane that is perfectly rational takes the frame-node road — a
    /// different arena, not an ulp. The fold answers in `Rat`: an axis carried as a vector (its
    /// length kept) is rational exactly when it lands on a rational, which is the whole question.
    ///
    /// `None` when the fold carries the origin or an axis off the rationals or past `Rat` — all of
    /// which mean the same thing here: this frame has no exact rational basis in the world, so the
    /// sketch is written in the frame instead.
    pub(crate) fn of_fold(fold: &nacre_exact::ChainFold) -> Option<RatFrame> {
        let (zero, one) = (Rat::from_int(0), Rat::from_int(1));
        Some(RatFrame {
            origin: fold.point_rat([zero; 3]).ok()?,
            x: fold.dir_rat([one, zero, zero]).ok()?,
            y: fold.dir_rat([zero, one, zero]).ok()?,
            parity: fold.det(),
        })
    }

    /// This frame's basis as the nearest `f64` of each exact coordinate, `(origin, û, v̂, ŵ)` — the
    /// way the world road realizes the vertices it builds in it, so a report of the frame and the
    /// prism built in it are one rounding of one statement.
    pub(crate) fn basis_f64(&self) -> Option<crate::rotated_vertex::WorldBasis> {
        let f = |v: &[Rat; 3]| v.map(|x| x.to_f64());
        Some((f(&self.origin), f(&self.x), f(&self.y), f(&self.normal()?)))
    }

    /// The frame's handedness: `−1` when it was carried through a reflection.
    pub(crate) fn parity(&self) -> i8 {
        self.parity
    }

    /// **The sketch frame of a plane, read in that plane's own frame — where it is the
    /// identity.**
    ///
    /// This is what makes a sketch on a *tilted* face exact. In world coordinates that face's
    /// axes are irrational and the frame has no rational world basis; inside the frame the very same
    /// axes are `x̂` and `ŷ`, the origin is the origin, and orthonormality is not something to
    /// check but something to read off. The prism is then built by the arithmetic that was
    /// already here, on rationals that were already exact — the user's own profile decimals.
    ///
    /// What carries it back out to the world is the motion, not this frame: see
    /// [`nacre_topo::Motion::Frame`].
    pub(crate) fn identity() -> Self {
        let (one, zero) = (Rat::from_int(1), Rat::from_int(0));
        RatFrame {
            origin: [zero; 3],
            x: [one, zero, zero],
            y: [zero, one, zero],
            parity: 1,
        }
    }

    /// **A right-handed frame on axes stated in the world**, when they are orthonormal exactly —
    /// `x·x = y·y = 1` and `x·y = 0` in rationals, no tolerance. That is the whole condition: then
    /// `x × y` is a unit normal exactly, so `normal · dist` has exactly the length `dist`.
    ///
    /// `None` when they are not, or on `i128` overflow in the check.
    pub(crate) fn orthonormal(origin: [Rat; 3], x: [Rat; 3], y: [Rat; 3]) -> Option<RatFrame> {
        let one = Rat::from_int(1);
        (nacre_exact::dot_rat(&x, &x)? == one
            && nacre_exact::dot_rat(&y, &y)? == one
            && nacre_exact::dot_sign_rat(&x, &y) == nacre_exact::Orient::Zero)
            .then_some(RatFrame {
                origin,
                x,
                y,
                parity: 1,
            })
    }

    /// The frame's unit `ŵ`, exactly: `x × y`, turned by the frame's handedness.
    pub(crate) fn normal(&self) -> Option<[Rat; 3]> {
        let n = nacre_exact::cross3_rat(&self.x, &self.y)?;
        if self.parity > 0 {
            Some(n)
        } else {
            vec_neg_rat(&n)
        }
    }

    /// The three points of the parallel plane `d` along [`RatFrame::normal`], in the coordinates
    /// this frame is written in — the exact form of "d away, along `ŵ`". They span `x × y`, which
    /// is `parity · ŵ`.
    ///
    /// This is what a datum offset uses when the frame has a rational world basis: the plane can
    /// then be said in the world, so it interns with every other statement of it (`push_plane`
    /// keys on `(name, motion)`, and a frame node would put it under a different key). `None` on
    /// `i128` overflow — which the caller must turn into a named reject rather than quietly taking
    /// the frame-node road, because that road is where the duplicate would appear.
    pub(crate) fn offset_plane_points(&self, d: Rat) -> Option<[[Rat; 3]; 3]> {
        let w = self.normal()?;
        let p0 = vec_add_rat(&self.origin, &vec_scale_rat(&w, d)?)?;
        Some([p0, vec_add_rat(&p0, &self.x)?, vec_add_rat(&p0, &self.y)?])
    }

    /// The sweep vector for a signed distance along the normal — the second of the two
    /// arithmetic steps a prism is built from. The distance arrives as its rational truth: a
    /// written decimal is lifted once, at the operation's door.
    pub(crate) fn sweep(&self, dist: Rat) -> Option<[Rat; 3]> {
        vec_scale_rat(&self.normal()?, dist)
    }

    /// A ring's sketch coordinates placed in space: `origin + x·u + y·v`, the first of
    /// the two steps.
    ///
    /// The coordinates arrive as the profile's stored rational truth — the decimal lift
    /// happened once, in `Profile2d`'s constructor. `None` here is i128 overflow in the
    /// placement arithmetic only.
    pub(crate) fn ring(&self, ring: &[[Rat; 2]]) -> Option<Vec<[Rat; 3]>> {
        ring.iter()
            .map(|p| {
                let u = vec_scale_rat(&self.x, p[0])?;
                let v = vec_scale_rat(&self.y, p[1])?;
                vec_add_rat(&vec_add_rat(&self.origin, &u)?, &v)
            })
            .collect()
    }
}

/// A rational point of space as a stated one: each number a leaf.
pub(crate) fn stated3(p: [Rat; 3]) -> [NumDef; 3] {
    p.map(NumDef::from)
}

/// A stated point in `Rat`, where its three numbers are leaves `Rat` holds.
pub(crate) fn narrow3(p: &[NumDef; 3]) -> Option<[Rat; 3]> {
    Some([
        p[0].as_rat()?.narrow()?,
        p[1].as_rat()?.narrow()?,
        p[2].as_rat()?.narrow()?,
    ])
}

/// A stated point moved by a rational vector — the sweep, where the two dimensions have to
/// meet: the sum is exact, so `1.1` then `6.6` lands on the point `7.7` does.
fn moved(p: &[NumDef; 3], v: &[Rat; 3]) -> [NumDef; 3] {
    core::array::from_fn(|k| {
        // In `Rat` where the sum stays there: the same leaf, without the wide arithmetic.
        let narrow = p[k]
            .as_rat()
            .and_then(|x| x.narrow())
            .and_then(|x| x.checked_add(v[k]));
        match narrow {
            Some(sum) => NumDef::from(sum),
            None => p[k].add(&NumDef::from(v[k])),
        }
    })
}

/// A stated number's `f64`, down to the cache once, at the end: a leaf `Rat` holds reads as that
/// `Rat` does — equal rationals realize to equal bits, and `to_f64` being correctly rounded is
/// what lands each on the value its decimal named — and any other number as its nearest. `None`
/// for a number outside the normal range.
fn f64_of(x: &NumDef) -> Option<f64> {
    match x.as_rat().and_then(|r| r.narrow()) {
        Some(r) => Some(r.to_f64()),
        None => x.nearest_f64(),
    }
}

/// Stated points as their `f64`s ([`f64_of`]).
fn stated_f64(pts: &[[NumDef; 3]]) -> Option<Vec<Point3>> {
    pts.iter()
        .map(|p| {
            Some(Point3::from_array([
                f64_of(&p[0])?,
                f64_of(&p[1])?,
                f64_of(&p[2])?,
            ]))
        })
        .collect()
}

impl RatFrame {
    /// [`RatFrame::ring`] for a point whose numbers are stated: `origin + x·u + y·v` formed in
    /// the stated numbers, which holds whatever they are.
    fn point_stated(&self, p: &[NumDef; 2]) -> [NumDef; 3] {
        core::array::from_fn(|k| {
            NumDef::from(self.origin[k])
                .add(&NumDef::from(self.x[k]).mul(&p[0]))
                .add(&NumDef::from(self.y[k]).mul(&p[1]))
        })
    }

    /// A sketch point placed in space. In `Rat` where the point and the placement stay inside
    /// it — the road a drawn ring takes, whose numbers then are the leaves they always were —
    /// and in the stated numbers otherwise.
    fn place(&self, p: &[NumDef; 2]) -> [NumDef; 3] {
        let in_rat = || {
            let p = [p[0].as_rat()?.narrow()?, p[1].as_rat()?.narrow()?];
            self.ring(&[p])?.pop()
        };
        in_rat().map_or_else(|| self.point_stated(p), stated3)
    }
}

/// A ring and the ring it sweeps to.
///
/// The two travel together because the prism builder may **reverse** a ring to fix its
/// winding, and the top has to follow — computing the top afterwards is only safe while
/// the top is a pure function of the base, which is exactly what stops being true once the
/// sweep is exact.
#[derive(Clone, Debug)]
pub(crate) struct Swept {
    pub base: Vec<Point3>,
    pub top: Vec<Point3>,
    /// The frame's unit normal realized in **world** f64 — the direction "counter-clockwise" is
    /// about, where the vertices above are (a motion frame turns it with them). What the builder
    /// compares the sweep direction against.
    pub normal: Vector3,
    /// The same two rings **before** realization — the truth the f64 above is a cache of.
    /// Carried so the prism's planes can state themselves in rationals ([`SweptRat`]).
    /// Not optional: there is no f64 fallback — a prism the exact arithmetic cannot state is a
    /// named reject at the operation, not a point-less build.
    pub exact: SweptRat,
}

/// A swept ring still in rationals: what the prism's faces are, before they are rounded.
///
/// The f64 realization is a cache. These are the numbers the planes come from, and computing a
/// plane here rather than from the realized points is what makes two faces of one plane carry
/// **the same coefficients** — see [`nacre_exact::canonical_plane_coeffs`].
/// One step of a swept ring, `vertices[i] → vertices[i + 1]`: straight, or an arc around a point
/// of the base plane, counter-clockwise about the frame normal **as the ring stands in the world**
/// when `ccw` — the reading [`SweptRat::winding`] makes, and for the same reason: a reflection in
/// the frame's chain reverses the turn the 2-D profile states. Its readers (the prism's edge
/// direction and its lateral's `Orientation`) compare it with the world sweep. The `cache` is the f64
/// cylinder the arc's wall will be stored under — realized in world coordinates where the ring's
/// vertices were, so that a motion frame's arc walls sit where its vertices sit.
// The arc carries its f64 cylinder cache beside the straight variant's nothing: a per-step record,
// a handful per ring, read once by the builder — boxing would buy nothing here.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug)]
pub(crate) enum Seg3 {
    Line,
    Arc {
        center: [NumDef; 3],
        r2: NumDef,
        ccw: bool,
        /// The seam direction the wall is stated with: the frame's `x̂`, or for a whole circle the
        /// direction from the centre to its one vertex (which is then the seam, at `+ref_dir`).
        ref_dir: [NumDef; 3],
        cache: nacre_geom::Cylinder,
    },
}

impl Seg3 {
    /// The same step walked the other way.
    pub(crate) fn reversed(&self) -> Seg3 {
        match self {
            Seg3::Line => Seg3::Line,
            Seg3::Arc {
                center,
                r2,
                ccw,
                ref_dir,
                cache,
            } => Seg3::Arc {
                center: center.clone(),
                r2: r2.clone(),
                ccw: !ccw,
                ref_dir: ref_dir.clone(),
                cache: *cache,
            },
        }
    }

    pub(crate) fn is_arc(&self) -> bool {
        matches!(self, Seg3::Arc { .. })
    }
}

#[derive(Clone, Debug)]
pub(crate) struct SweptRat {
    /// The base ring's vertices as stated: rationals for a ring with corners, and whatever a
    /// whole circle's seam is.
    pub base: Vec<[NumDef; 3]>,
    pub top: Vec<[NumDef; 3]>,
    /// `segs[i]` is the step `base[i] → base[i + 1]` (and the same step on the top ring).
    pub segs: Vec<Seg3>,
    /// The frame's unit normal, exact and in the frame's own coordinates — the axis every arc
    /// wall is stated along.
    pub normal: [Rat; 3],
    /// Which way the base ring runs about that normal **as the ring stands in the world**,
    /// decided exactly on the profile's own 2-D coordinates ([`crate::Ring2d::winding_sign`]) —
    /// `Positive` is counter-clockwise — and carried through the frame's motion: a **reflection**
    /// in the chain reverses every loop's sense, so the 2-D reading is multiplied by the chain's
    /// parity ([`nacre_judge::chain_parity`]). Flipped by [`Swept::reversed`].
    ///
    /// Read in the frame's coordinates alone it would be wrong for every pad on a mirrored solid's
    /// tilted face: the ring realizes clockwise about its world normal while this would say
    /// counter-clockwise, and the prism would go up inside-out (measured on a generated session —
    /// rotate, mirror, pad; the f64 cross-check in `oriented_ring`, a `debug_assert` on arc-free
    /// rings, fires on it).
    pub winding: Orient,
    /// **Which frame the rationals above are written in.** `None` is the world. `Some` says they
    /// are the coordinates of a plane's own frame, and that this motion is what carries them out —
    /// so every plane derived from them states itself *in that frame* and every vertex is written
    /// against it (its planes record the motion).
    pub motion: Option<Handle<MotionNode>>,
    /// The sweep, in the frame the ring is written in: `top[k] − base[k]` for every `k`.
    pub sweep: [Rat; 3],
    /// Three points of the sketch plane — the frame's `[o, o + x̂, o + ŷ]` — which is the plane
    /// the base ring lies in.
    pub plane: [[Rat; 3]; 3],
}

impl Swept {
    /// Reverse both rings, keeping them paired.
    pub(crate) fn reversed(mut self) -> Self {
        self.base.reverse();
        self.top.reverse();
        self.exact.base.reverse();
        self.exact.top.reverse();
        // Step `k` of the reversed ring is old step `n − 2 − k` walked backwards.
        let n = self.exact.segs.len();
        let segs: Vec<Seg3> = (0..n)
            .map(|k| self.exact.segs[(2 * n - 2 - k) % n].reversed())
            .collect();
        self.exact.segs = segs;
        self.exact.winding = -self.exact.winding;
        self
    }
}

impl SweptRat {
    /// The sweep in this ring's own frame, exactly: `top[k] − base[k]`, the same for every `k`.
    /// A cap reads its sense against it.
    pub(crate) fn sweep(&self) -> [Rat; 3] {
        self.sweep
    }

    /// [`SweptRat::sweep`] reversed — the direction the base cap faces. `None` is overflow.
    pub(crate) fn sweep_back(&self) -> Option<[Rat; 3]> {
        vec_neg_rat(&self.sweep)
    }

    /// **Segment `i → i+1`'s wall, as the three points that define it** — `base[i]`, `base[j]`,
    /// `top[i]`, the same three `Plane::through_points` is given, so the exact record and the f64
    /// one describe the plane the same way round. `None` where one of them is not a rational
    /// `Rat` holds: a plane is stated through rational points.
    ///
    /// **There is no coefficient twin of this.** Coefficients `(b − a) × (c − a)`
    /// canonicalized overflow `i128` far sooner than the points themselves do (measured —
    /// coefficients to 213 bits, ring coordinates to 107) and would leave most walls unnamed. The
    /// name is derived from these points where it is needed, at whatever precision the derivation
    /// takes.
    pub(crate) fn wall_points(&self, i: usize) -> Option<[[Rat; 3]; 3]> {
        let j = (i + 1) % self.base.len();
        Some([
            narrow3(&self.base[i])?,
            narrow3(&self.base[j])?,
            narrow3(&self.top[i])?,
        ])
    }

    /// Three rational points spanning a cap — the base's when `top` is false, the top's
    /// otherwise: the ring's own where it has them ([`SweptRat::ring_cap_points`]), and the
    /// sketch plane's otherwise — the frame's `[o, o + x̂, o + ŷ]`, carried by the sweep for the
    /// top. Both state the one plane the ring lies in; a ring whose vertices are not rationals
    /// (a circle seamed at `(√2 + 1, 0)`) has only the second.
    pub(crate) fn cap_points(&self, top: bool) -> Option<[[Rat; 3]; 3]> {
        if let Some(points) = self.ring_cap_points(top) {
            return Some(points);
        }
        if !top {
            return Some(self.plane);
        }
        let [a, b, c] = &self.plane;
        Some([
            vec_add_rat(a, &self.sweep)?,
            vec_add_rat(b, &self.sweep)?,
            vec_add_rat(c, &self.sweep)?,
        ])
    }

    /// Three points of the ring spanning its cap, where the ring's points are rationals.
    ///
    /// **The indices are chosen on the f64 realization, and that is not a compromise.** Whichever
    /// three indices come out, the points recorded are the exact rationals; the realization only
    /// answers *"which three are spread out"*, and a ring whose f64 image has no spread has no
    /// plane in the first place (`Plane::through_points` would already have refused it). Picking
    /// exactly, by rational cross products, would risk an `i128` overflow to answer a question
    /// that does not need exactness.
    fn ring_cap_points(&self, top: bool) -> Option<[[Rat; 3]; 3]> {
        let stated = if top { &self.top } else { &self.base };
        let ring = stated.iter().map(narrow3).collect::<Option<Vec<_>>>()?;
        if ring.len() < 3 {
            // Fewer than three vertices: an arc names the plane instead — its centre (lifted to
            // this cap), its vertex, and the vertex's radius turned a quarter about the normal.
            // For a circle seamed at `+x̂` that is `[c, c + r·x̂, c + r·ŷ]`, the cylinder
            // primitive's own cap triple.
            let (k, seg) = self.segs.iter().enumerate().find(|(_, s)| s.is_arc())?;
            let Seg3::Arc { center, .. } = seg else {
                return None;
            };
            let center = narrow3(center)?;
            let lifted = if top {
                vec_add_rat(&center, &self.sweep)?
            } else {
                center
            };
            let v = ring[k];
            let radial = nacre_exact::vec_sub_rat(&v, &lifted)?;
            return Some([
                lifted,
                v,
                vec_add_rat(&lifted, &nacre_exact::cross3_rat(&self.normal, &radial)?)?,
            ]);
        }
        let f = |p: &[Rat; 3]| [p[0].to_f64(), p[1].to_f64(), p[2].to_f64()];
        let (a, b) = (f(&ring[0]), f(&ring[1]));
        let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        // The widest turn away from `ring[0] → ring[1]`, so a nearly-collinear pair is not chosen
        // when a better one exists.
        let (mut best, mut best_k) = (0.0f64, None);
        for (k, p) in ring.iter().enumerate().skip(2) {
            let c = f(p);
            let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let x = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            let n = x[0].abs() + x[1].abs() + x[2].abs();
            if n > best {
                (best, best_k) = (n, Some(k));
            }
        }
        best_k.map(|k| [ring[0], ring[1], ring[k]])
    }
}

/// Every ring of a prism — placed in the frame and swept along its `ŵ` — computed in exact
/// rationals and realized once, at the end. Returns the outer ring and then the holes.
///
/// **Two frames can serve, and `frame` picks which.** `None` means `f` is the frame's rational
/// world basis (`ops::exact_frame` — asked of the truth, never of a realization). `Some(motion)`
/// means the plane's **own** frame, where `f` is the identity ([`RatFrame::identity`]) and the
/// rationals below are its `(u, v, w)` — the same arithmetic, on numbers that are exact by
/// construction rather than by luck.
///
/// `Err` by name for a profile stated in numbers an extrude cannot place, and
/// [`OpError::PlaneWithoutExactForm`] on i128 overflow in the placement arithmetic. (A dimension
/// outside the decimal window is not a reason here: the profile constructor names it before it
/// gets here.)
pub(crate) fn prism_rings_in(
    model: &Model,
    f: RatFrame,
    profile: &Profile2d,
    dist: Rat,
    frame: Option<Handle<MotionNode>>,
) -> Result<(Swept, Vec<Swept>), OpError> {
    // What the profile's own numbers rule out is named here, before anything is built: a ring with
    // corners is placed only on rationals. Each arc of it stands on a cylinder whose rulings are
    // ranked in rationals — its centre is in `Rat` and its squared radius is a rational — and each
    // step of it, straight or arc, ends at points `Rat` holds: a straight wall is a plane stated
    // through them, and a corner on an arc wall is ranked at one. A whole circle has no corner —
    // its one vertex is the seam — and stands as stated.
    //
    // The cylinders are asked over the whole profile before any end is, as the corner's own
    // definition asks its cylinder first: asked step by step, the name would turn on which vertex
    // the ring was written from. Only the profile is read. Arithmetic that leaves `Rat` once the
    // ring is placed and swept is refused where it is done, by then past the first surface.
    let narrow = |p: &[NumDef; 2]| {
        p[0].as_rat().and_then(|x| x.narrow()).is_some()
            && p[1].as_rat().and_then(|y| y.narrow()).is_some()
    };
    let cornered = || {
        core::iter::once((ProfileRing::Outer, profile.outer()))
            .chain(
                profile
                    .holes()
                    .iter()
                    .enumerate()
                    .map(|(h, r)| (ProfileRing::Hole(h), r)),
            )
            .filter(|(_, r)| r.len() > 1)
    };
    let unranked = |edge: &Edge2d| {
        matches!(edge, Edge2d::Arc { center, r2, .. }
            if !(narrow(center) && r2.as_rat().is_some()))
    };
    if cornered().any(|(_, r)| r.edges().iter().any(unranked)) {
        return Err(OpError::CylinderWithoutRationalForm);
    }
    for (ring, r) in cornered() {
        let n = r.len();
        for step in 0..n {
            if !(narrow(&r.vertices()[step]) && narrow(&r.vertices()[(step + 1) % n])) {
                return Err(OpError::ProfileStepNotRational { ring, step });
            }
        }
    }
    placed_rings(model, f, profile, dist, frame).ok_or(OpError::PlaneWithoutExactForm)
}

/// [`prism_rings_in`] past its named refusals — `None` on `i128` overflow in the frame's own
/// arithmetic, for a ring whose winding has no answer, and for a number with no `f64`.
fn placed_rings(
    model: &Model,
    f: RatFrame,
    profile: &Profile2d,
    dist: Rat,
    frame: Option<Handle<MotionNode>>,
) -> Option<(Swept, Vec<Swept>)> {
    let sweep = f.sweep(dist)?;
    // **These rings are figures, not the truth.** The prism's vertices are defined by their
    // carrier planes and cached as that definition's realization (`push_vertex_realized`); the
    // f64 here is what a vertex keeps where the realization declines, and the figure its planes'
    // caches start from (`push_plane_realized`). On a frame node it is the frame coordinate carried
    // through the frame's chain by `replay`; in the world frame there is no motion and `to_f64` is
    // that road.
    let chain = match frame {
        Some(leaf) => Some(crate::rotated_vertex::motion_chain(model, leaf)?),
        None => None,
    };
    let out = |pts: &[[NumDef; 3]]| -> Option<Vec<Point3>> {
        match &chain {
            None => stated_f64(pts),
            Some(c) => stated_f64(pts)?
                .iter()
                .map(|f| {
                    // **Rounded to the frame's f64 first, then replayed** — a figure, so only
                    // nearness matters. The truth is the decimal rationals the planes state
                    // themselves in ([`SweptRat`]), so `7.7` and `1.1 + 6.6` name one plane however
                    // these round.
                    let b = crate::rotated_vertex::coord_rat(f.as_array()).ok()?;
                    let q = crate::rotated_vertex::replay(nacre_judge::WitnessPoint::at(b), c)?;
                    Some(Point3::from_array(q.coord_approx()))
                })
                .collect(),
        }
    };
    let normal = f.normal()?;
    let plane = [
        f.origin,
        vec_add_rat(&f.origin, &f.x)?,
        vec_add_rat(&f.origin, &f.y)?,
    ];
    // The frame's handedness: a reflection reverses the sense of every loop it carries, and the
    // exact winding below and every arc's turn are read on the profile's 2-D coordinates *before*
    // the reflection — so both are turned into the world's sense here, once. On the frame-node road
    // the reflection is in the chain; on the world road it is already in the carried axes, which
    // is what `f`'s parity says. An arc left in the profile's sense beside a winding in the
    // world's inverts a mirrored circle's prism: its caps' loops run the wrong way (measured,
    // `FaceMisoriented` on both caps and a volume of −π/12 where a disk of radius ½ swept 1 has π/4).
    let parity = chain
        .as_deref()
        .map_or(f.parity(), nacre_judge::chain_parity);
    let ring = |r: &crate::Ring2d| -> Option<Swept> {
        let base: Vec<[NumDef; 3]> = r.vertices().iter().map(|p| f.place(p)).collect();
        let top: Vec<[NumDef; 3]> = base.iter().map(|b| moved(b, &sweep)).collect();
        let base_f64 = out(&base)?;
        let normal_world = out(&[moved(&base[0], &normal)])?.pop()? - base_f64[0];
        let w = r.winding_sign()?;
        let winding = if parity == 1 { w } else { -w };
        let segs = r
            .edges()
            .iter()
            .enumerate()
            .map(|(i, seg)| match seg {
                Edge2d::Line => Some(Seg3::Line),
                Edge2d::Arc { center, r2, ccw } => {
                    let c = f.place(center);
                    // The seam reference: a whole circle seams at its one vertex, an arc's wall
                    // is stated with the frame's `x̂` so every arc of one circle interns to one
                    // surface. The circle's chord from centre to vertex is divided by the radius
                    // when there is a rational one (the unit-length statement the cylinder
                    // primitive makes, so the two roads intern alike); otherwise it stands raw —
                    // `ref_dir` is a direction, and the truth does not ask for its length.
                    let ref_dir: [NumDef; 3] = if r.len() == 1 {
                        let chord: [NumDef; 3] = core::array::from_fn(|k| base[i][k].sub(&c[k]));
                        match r2.sqrt().filter(|radius| radius.as_rat().is_some()) {
                            Some(radius) => {
                                let over = |x: &NumDef| x.div(&radius);
                                [over(&chord[0])?, over(&chord[1])?, over(&chord[2])?]
                            }
                            None => chord,
                        }
                    } else {
                        stated3(f.x)
                    };
                    // The f64 cache, realized where the vertices were realized: directions as
                    // differences of realized points, so a motion frame turns them too.
                    let at = |p: [NumDef; 3]| -> Option<Point3> { out(&[p])?.pop() };
                    let c_f64 = at(c.clone())?;
                    let axis = at(moved(&c, &normal))? - c_f64;
                    let tip: [NumDef; 3] = core::array::from_fn(|k| c[k].add(&ref_dir[k]));
                    let refd = at(tip)? - c_f64;
                    // The radius: a rational square's root as it always read, a stated one's
                    // nearest `f64`.
                    let radius = match r2.as_rat() {
                        Some(leaf) => nacre_exact::sqrt_f64(leaf)?,
                        None => r2.sqrt()?.nearest_f64()?,
                    };
                    let cache = nacre_geom::Cylinder::from_axis(c_f64, axis, refd, radius)?;
                    Some(Seg3::Arc {
                        center: c,
                        r2: r2.clone(),
                        ccw: *ccw == (parity == 1),
                        ref_dir,
                        cache,
                    })
                }
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Swept {
            base: base_f64,
            top: out(&top)?,
            normal: normal_world,
            exact: SweptRat {
                base,
                top,
                segs,
                normal,
                winding,
                motion: frame,
                sweep,
                plane,
            },
        })
    };
    let outer = ring(profile.outer())?;
    let holes = profile
        .holes()
        .iter()
        .map(ring)
        .collect::<Option<Vec<_>>>()?;
    Some((outer, holes))
}

#[cfg(test)]
#[path = "tests/construct.rs"]
mod tests;
