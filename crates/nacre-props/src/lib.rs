//! Derived properties of a nacre solid — volume, surface area, centroid, bounding box, and the
//! per-face facts ([`FaceProps`]) a caller needs to *name* a face from its geometry rather than
//! by an index that shifts under it.
//!
//! Computed **analytically** from the solid's surfaces (the divergence theorem), not from a
//! mesh, so the numbers carry the geometry's own precision rather than a mesh resolution's. The
//! arithmetic is `f64`, on the realized coordinates.
//!
//! Precondition: the solid is a valid closed, outward-oriented b-rep — what the operations
//! produce and `validate` accepts.

#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]
use nacre_geom::Curve;
use nacre_math::{Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::{Face, Loop, Model, Solid, SurfaceCache};

/// Volume and surface area of one solid. The centroid is [`centroid`]; inertia is not computed.
///
/// No `PartialEq`: the fields are `f64` — compare them with a tolerance.
// Inertia waits for a consumer that asks. Production geometry never compares coordinates with a
// bare `==`; tests use a tolerance.
#[derive(Clone, Copy, Debug)]
pub struct MassProps {
    pub volume: f64,
    pub area: f64,
}

/// A shape this analysis does not cover. [`mass_props`], [`centroid`], [`bounds`] and
/// [`face_props`] return it.
// Named for the crate, not for mass: an error type called `MassError` coming back from a
// bounding-box query would be a name that lies.
//
// There is deliberately no `UnsupportedSurface`: the surface `match` is exhaustive over
// `SurfaceCache`, so a new variant (NURBS, sphere…) is a compile error here until it is handled —
// the same "new variant forces handling" idiom `Surface::distance` and `to_step` use.
#[derive(Debug)]
pub enum PropsError {
    /// A boundary these properties have no value for: a solid with no vertex to bound, a face
    /// whose loop is empty or encloses no area, a solid of zero volume asked for its centroid, or
    /// a one-edge loop that is not a full circle, or an edge where two cylinders whose axes are not
    /// parallel meet.
    UnsupportedBoundary,
}

impl std::fmt::Display for PropsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::UnsupportedBoundary => {
                "a boundary is empty, encloses nothing, or is not a loop these properties read"
            }
        })
    }
}

impl std::error::Error for PropsError {}

/// Mass properties of one solid, computed analytically via the divergence theorem.
///
/// `V = (1/3) ∮ (r − R)·n̂ dA`, area `= Σ face area`, summed face by face, with `R` a vertex of
/// the solid.
// `R` is subtracted before the flux dot product: the closed-surface identity `∮ n̂ dA = 0` makes
// `V` independent of `R`, while choosing `R` near the solid removes the catastrophic cancellation
// a far-from-origin placement would otherwise cause.
pub fn mass_props(model: &Model, solid: Handle<Solid>) -> Result<MassProps, PropsError> {
    let reference = reference_point(model, solid)?;
    let solid = model.solid(solid);

    let mut volume_flux = 0.0;
    let mut area = 0.0;
    // Outer boundary, then each inner cavity shell. A cavity's faces are wound
    // with their outward normals pointing into the void
    // (containment), so its flux is negative and subtracts the void's volume;
    // its (unsigned) area adds — both surfaces bound material.
    for &sh in std::iter::once(&solid.outer).chain(solid.cavities.iter()) {
        for &face in &model.shell(sh).faces {
            let (a, flux, _) = face_integrals(model, model.face(face), reference)?;
            area += a;
            volume_flux += flux;
        }
    }
    Ok(MassProps {
        volume: volume_flux / 3.0,
        area,
    })
}

/// `R`, the point [`mass_props`] and [`centroid`] measure from: the first vertex the outer shell's
/// loops reach; `UnsupportedBoundary` when they reach none. Any vertex on the solid works — the
/// closed-surface identity `∮ n̂ dA = 0` holds over the *full* boundary, outer shell plus every
/// cavity shell, so `V` is `R`-independent; keeping `R` on the outer shell keeps the numbers small.
fn reference_point(model: &Model, solid: Handle<Solid>) -> Result<Point3, PropsError> {
    let outer = model.shell(model.solid(solid).outer);
    outer
        .faces
        .iter()
        .flat_map(|&f| {
            let f = model.face(f);
            std::iter::once(&f.outer).chain(f.inner.iter())
        })
        .find_map(|lp| lp.half_edges.first())
        .map(|&he| model.vertex_point(model.he_start(he)))
        .ok_or(PropsError::UnsupportedBoundary)
}

/// Area, centroid and outward normal of one face — the facts a caller filters on
/// when it has to *name* a face ("the one facing +Z, highest up") rather than
/// click it. Re-deciding it every run from geometry is what keeps a script from
/// depending on face indices that shift when the model upstream changes.
#[derive(Clone, Copy, Debug)]
pub struct FaceProps {
    /// The face's area, **holes subtracted**.
    pub area: f64,
    /// The area-weighted centroid of the face's region, holes subtracted.
    pub centroid: Point3,
    /// The outward normal — `None` for a **curved** face, which has no single
    /// one. A filter over every face of a solid can then skip those instead of
    /// failing, which is what "pick the face facing +Z" wants.
    pub normal: Option<Vector3>,
}

/// **The face's outward normal at one point of it** — [`FaceProps::normal`]'s answer for the
/// faces that have no single one.
///
/// A planar face faces the same way everywhere, so `p` changes nothing there; a cylindrical one
/// faces radially, so it changes everything. Both come back as the **outward** normal — the
/// surface's natural direction turned by the face's `orientation` — which is the sense a caller
/// means when it asks which way a face looks:
///
/// * a boss's wall points **away** from its axis, and
/// * a bore's wall points **toward** it, because the material is outside the wall.
///
/// `p` is taken on trust: it should lie on the face's surface, and a mesh corner or a sampled
/// point does. `None` only where the direction genuinely has no name — a point on a cylinder's
/// own axis.
// That flip is the kernel's convention (the boolean's `flip` is exactly it), so it lives here
// rather than in each caller that draws or measures a face.
pub fn face_normal_at(model: &Model, face: Handle<Face>, p: Point3) -> Option<Vector3> {
    let f = model.face(face);
    let sign = f64::from(f.orientation.sign());
    Some(model.surface_cache(f.surface).to_geom().normal_at(p)? * sign)
}

/// [`FaceProps`] of one face.
pub fn face_props(model: &Model, face: Handle<Face>) -> Result<FaceProps, PropsError> {
    let face = model.face(face);
    let sign = f64::from(face.orientation.sign());
    // The cache, because every answer below is an `f64` area or centroid: the integral is
    // evaluated numerically, and an exact normal would be rounded into the same product a line
    // later. Kind questions go to the truth; this one's answer is a number.
    match model.surface_cache(face.surface) {
        SurfaceCache::Plane { cache: plane, .. } => {
            let plane = plane.value();
            let (area, centroid) = planar_region(model, face)?;
            Ok(FaceProps {
                area,
                centroid,
                normal: Some(plane.normal() * sign),
            })
        }
        SurfaceCache::Cylinder { cache: cyl } => {
            let cyl = cyl.value();
            let m = lateral_moments(model, face, cyl)?;
            // The mean of `p = a₀ + z·axis + r·n̂(θ)` over the region: the axis point at the
            // mean axial station, plus `r·∬n̂ / ∬1` radially (exactly zero for a full band, whose
            // mean is on the axis). Every `sign` cancels in a ratio of two moments.
            Ok(FaceProps {
                area: cyl.radius() * sign * m.j1,
                centroid: cyl.axis().origin()
                    + cyl.axis().direction() * (m.jz / m.j1 + m.z0)
                    + m.jn * (cyl.radius() / m.j1),
                normal: None,
            })
        }
    }
}

/// The centroid of one solid — the mean point of its material, planar and cylindrical faces alike.
///
/// A measurement, like [`mass_props`]: computed analytically from the realized geometry in `f64`.
/// A solid's centroid is in general not a number the kernel's exact types hold (a half disk's sits
/// `4r/(3π)` off its chord), so it is a value to report, not a point to build on.
///
/// Refused (`UnsupportedBoundary`) where [`face_props`] refuses one of its faces, or where the
/// solid encloses no volume.
pub fn centroid(model: &Model, solid: Handle<Solid>) -> Result<Point3, PropsError> {
    let reference = reference_point(model, solid)?;
    let solid = model.solid(solid);

    let mut volume = 0.0;
    let mut moment = Vector3::zero();
    for &sh in std::iter::once(&solid.outer).chain(solid.cavities.iter()) {
        for &face in &model.shell(sh).faces {
            let (_, flux, m) = face_integrals(model, model.face(face), reference)?;
            volume += flux / 3.0;
            moment += m;
        }
    }
    if volume == 0.0 {
        return Err(PropsError::UnsupportedBoundary);
    }
    Ok(reference + moment * (1.0 / volume))
}

/// Axis-aligned bounding box of one solid, as `(min, max)`.
///
/// **Curve-aware, not a hull of the vertices.** A cylinder's lateral face bulges
/// past its two seam vertices, so a vertex sweep would report a box that is
/// silently too small. A full circle of radius `r` and normal `n̂` extends
/// `±r·√(1 − (n̂·e)²)` along each axis `e`, which is exact; a cylinder band is
/// bounded by its two rim circles, so walking every edge covers it.
///
/// **An arc counts as its whole circle** (or ellipse), so a solid with arcs can get
/// a box wider than itself, never a narrower one: the unit half disk `y ≥ 0` swept
/// along `z` gets `y ∈ [−1, 1]`. Where the side matters, ask [`centroid`] or the
/// faces ([`face_props`]).
pub fn bounds(model: &Model, solid: Handle<Solid>) -> Result<(Point3, Point3), PropsError> {
    let solid = model.solid(solid);
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut grow = |p: Point3, pad: [f64; 3]| {
        let c = p.as_array();
        for i in 0..3 {
            lo[i] = f64::min(lo[i], c[i] - pad[i]);
            hi[i] = f64::max(hi[i], c[i] + pad[i]);
        }
    };
    // The outer shell bounds the solid; a cavity lies inside it by construction.
    for &face in &model.shell(solid.outer).faces {
        let f = model.face(face);
        for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
            for &he in &lp.half_edges {
                match &edge_curve(model, he) {
                    Curve::Line(_) => grow(model.vertex_point(model.he_start(he)), [0.0; 3]),
                    Curve::Ellipse(curve) => {
                        // The whole curve's extent, not the arc's span: a bound that errs outward
                        // is still a bound.
                        grow(curve.center(), curve.half_extent());
                    }
                    Curve::PairArc(_) => return Err(PropsError::UnsupportedBoundary),
                }
            }
        }
    }
    if lo[0] > hi[0] {
        return Err(PropsError::UnsupportedBoundary);
    }
    Ok((Point3::from_array(lo), Point3::from_array(hi)))
}

/// `(area, raw volume flux, first moment)` of one face — the face's part of the solid's area, of
/// `∮ (p − R)·n̂ dA` (three times its volume share), and of `∫_V (p − R) dV`. Outward normal =
/// surface natural normal × orientation sign.
///
/// **One field for the first moment.** With `q = p − R`, `∂ⱼ(qᵢ qⱼ) = 4 qᵢ`, so the divergence
/// theorem gives `∫_V q dV = ¼ ∮ q (q·n̂) dA` — and any face may be integrated by its own closed
/// form, because the faces of one closed surface share the field.
///
/// - **A plane** has `q·n̂ = h` constant, so its term is `¼·h·A·(c − R) = ¾·vᵢ·(c − R)`: the cone over
///   the face from `R`, whose centroid sits three quarters of the way from apex to base for any
///   outline. Holes need no case of their own — `A` and `c` are the region's.
/// - **A lateral**, `q = b + z·â + r·n̂(θ)` with `b` the axis point at the moments' `z0` less `R`, has
///   `q·n̂ = r + b·n̂` and `dA = r dθ dz`, so its term is
///   `¼·r·[ r·b·j1 + r·â·jz + r²·jn + b·(b·jn) + â·(b·jzn) + r·(jnn·b) ]` over [`LateralMoments`],
///   whose `sign` cancels the outward normal's as in the flux. `b` is taken at `z0`, not at the
///   axis origin, because `jzn` moves when `z` is shifted and the moments measure `z` from `z0`.
fn face_integrals(
    model: &Model,
    face: &Face,
    reference: Point3,
) -> Result<(f64, f64, Vector3), PropsError> {
    let sign = f64::from(face.orientation.sign());
    // The cache, for the same reason as `face_props`: the divergence theorem is being
    // evaluated in `f64`, so the realization is the right description to read.
    match model.surface_cache(face.surface) {
        SurfaceCache::Plane { cache: plane, .. } => {
            let plane = plane.value();
            // Outer boundary, minus each inner loop (a hole): area and first
            // moment are additive, so both the area and the flux subtract the
            // hole's contribution (divergence theorem, n̂ constant on a plane).
            let normal = plane.normal() * sign;
            let (area, centroid) = planar_region(model, face)?;
            let arm = centroid - reference;
            let flux = normal.dot(arm) * area;
            Ok((area, flux, arm * (0.75 * (flux / 3.0))))
        }
        SurfaceCache::Cylinder { cache: cyl } => {
            let cyl = cyl.value();
            // With `p = a₀ + z·axis + r·n̂(θ)` and outward `sign·n̂`, `(p−R)·n̂ = r + (a₀−R)·n̂`
            // (the axial term drops: `axis·n̂ = 0`), so over the region
            //   ∮(p−R)·n̂_out dA = sign·r·( r·∬1 + (a₀−R)·∬n̂ ).
            // The moments below are already `sign`-carrying, so the two signs **cancel** and
            // none is written here; the area, which must come out positive, keeps one.
            let m = lateral_moments(model, face, cyl)?;
            let r = cyl.radius();
            let axis = cyl.axis().direction();
            let a0 = cyl.axis().origin();
            let flux = r * (r * m.j1 + (a0 - reference).dot(m.jn));
            let b = (a0 + axis * m.z0) - reference;
            let (u, w) = (cyl.ref_dir(), axis.cross(cyl.ref_dir()));
            let (bu, bw) = (b.dot(u), b.dot(w));
            let [cc, cs, ss] = m.jnn;
            let nn_b = u * (bu * cc + bw * cs) + w * (bu * cs + bw * ss);
            let moment = (b * (r * m.j1)
                + axis * (r * m.jz)
                + m.jn * (r * r)
                + b * b.dot(m.jn)
                + axis * b.dot(m.jzn)
                + nn_b * r)
                * (0.25 * r);
            Ok((r * sign * m.j1, flux, moment))
        }
    }
}

/// Area and area-weighted centroid of a planar face's **region** — its outer
/// loop with every hole removed. Area and first moment are both additive, so a
/// hole subtracts each.
fn planar_region(model: &Model, face: &Face) -> Result<(f64, Point3), PropsError> {
    let (mut area, c_out) = planar_face(model, &face.outer)?;
    let mut moment = Vector3::zero();
    for hole in &face.inner {
        let (a_in, c_in) = planar_face(model, hole)?;
        area -= a_in;
        moment -= (c_in - c_out) * a_in;
    }
    if area == 0.0 {
        return Err(PropsError::UnsupportedBoundary);
    }
    Ok((area, c_out + moment * (1.0 / area)))
}

/// Area and area-weighted centroid of one planar loop: a straight polygon, or a
/// single full circle (a cylinder cap).
fn planar_face(model: &Model, outer: &Loop) -> Result<(f64, Point3), PropsError> {
    let all_lines = outer
        .half_edges
        .iter()
        .all(|he| match edge_curve(model, *he) {
            Curve::Line(_) => true,
            Curve::Ellipse(_) | Curve::PairArc(_) => false,
        });

    if all_lines {
        let points = loop_points(model, outer);
        // The signed-area-weighted centroid lives in `nacre-geom` (pure geometry, and
        // `nacre-ops` needs the same computation for its sketch frames).
        nacre_geom::planar_region_area_centroid(&points, &[]).ok_or(PropsError::UnsupportedBoundary)
    } else if outer.half_edges.len() == 1 {
        // **`len() == 1` is what makes the whole-circle formula safe when arcs arrive**, and the
        // reason is structural rather than a check: an arc has two *different* endpoints, so it
        // cannot close a loop alone — the smallest arc-bounded loop is an arc plus a chord, two
        // half-edges, which lands in the `else` and declines. Written down so the next reader does
        // not "fix" a formula that is not wrong. (A loop *mixing* arcs with lines is the same
        // decline, and `nacre-validate::loop_winding` names it as its own landing site.)
        match &edge_curve(model, outer.half_edges[0]) {
            Curve::Ellipse(curve) => Ok((curve.area(), curve.center())),
            Curve::Line(_) | Curve::PairArc(_) => Err(PropsError::UnsupportedBoundary),
        }
    } else {
        // **The mixed arm**: a loop of chords and circular arcs. The chord polygon is
        // a signed fan from the first vertex; each arc half-edge then adds or removes its
        // **circular segment** — area `r²(Δθ − sin Δθ)/2`, centroid `4r·sin³(Δθ/2) /
        // (3(Δθ − sin Δθ))` out along the bisector — with Δθ read from the edge's stored
        // `[from, to]` order (**CCW about the axis**, the arc convention;
        // [`Ellipse::angle_of`] is the one spelling of the angle; a closed edge `[v, v]` is the
        // whole turn) and the sign from which way this traversal walks it. A digon (chord + arc)
        // is the degenerate case the fan contributes nothing to: one segment is the whole answer.
        //
        // Every contribution is scalarized on one reference normal — the first arc's plane
        // normal ([`Ellipse::plane_normal`], the face's plane either way up; a circle's is the
        // cylinder axis) — so segments, which are areas in that plane, and the fan's true areas
        // combine by plain signs, and the signs cancel out of `moment / area` (the centroid is
        // winding-independent, like the polygon road's).
        let points = loop_points(model, outer);
        let n_ref = outer
            .half_edges
            .iter()
            .find_map(|&he| match &edge_curve(model, he) {
                Curve::Ellipse(c) => Some(c.plane_normal()),
                Curve::Line(_) | Curve::PairArc(_) => None,
            })
            .ok_or(PropsError::UnsupportedBoundary)?;
        let base = points[0];
        let mut area = 0.0;
        let mut moment = Vector3::zero(); // Σ aᵢ·(cᵢ − base)
        for i in 1..points.len().saturating_sub(1) {
            let (u, v) = (points[i] - base, points[i + 1] - base);
            let a = 0.5 * u.cross(v).dot(n_ref);
            area += a;
            // (base + pᵢ + pᵢ₊₁)/3 − base = (u + v)/3.
            moment += (u + v) * (a / 3.0);
        }
        for he in &outer.half_edges {
            let c = match edge_curve(model, *he) {
                Curve::Line(_) => continue,
                Curve::Ellipse(c) => c,
                Curve::PairArc(_) => return Err(PropsError::UnsupportedBoundary),
            };
            let [va, vb] = model.edge(he.edge).vertices;
            let t0 = c.angle_of(model.vertex_point(va));
            let t1 = c.angle_of(model.vertex_point(vb));
            // A closed edge `[v, v]` is the whole turn — its ends cannot say so.
            let dt = if va == vb {
                std::f64::consts::TAU
            } else {
                (t1 - t0).rem_euclid(std::f64::consts::TAU)
            };
            let seg = c.segment_area(dt);
            if seg <= 0.0 {
                continue; // a zero span contributes nothing
            }
            let sign = if he.forward { 1.0 } else { -1.0 } * c.plane_normal().dot(n_ref).signum();
            let c_seg = c.segment_centroid(t0, dt);
            area += sign * seg;
            moment += (c_seg - base) * (sign * seg);
        }
        if area == 0.0 {
            return Err(PropsError::UnsupportedBoundary);
        }
        let centroid = base + moment * (1.0 / area);
        Ok((area.abs(), centroid))
    }
}

/// The `(θ, z)` moments of a lateral face's **region**, read off its boundary.
///
/// Each is carried with the sign of the walk's sense in the chart, which is the face's
/// `Orientation::sign()` (see [`lateral_moments`]); consumers either multiply it back in (the
/// area) or take a ratio of two moments (the face's centroid) or have it cancel against the
/// outward normal's own sign (the flux, and the solid's first moment in [`face_integrals`]).
struct LateralMoments {
    /// `∬ dθ dz` — the chart area.
    j1: f64,
    /// `∬ n̂(θ) dθ dz`, in world coordinates.
    jn: Vector3,
    /// `∬ (z − z0) dθ dz`.
    jz: f64,
    /// `∬ (z − z0)·n̂(θ) dθ dz`, in world coordinates.
    jzn: Vector3,
    /// `∬ n̂n̂ᵀ dθ dz` in the face's `(ref_dir, axis × ref_dir)` frame: `[∬cos², ∬cos·sin, ∬sin²]`.
    jnn: [f64; 3],
    /// The axial station, from the axis origin, that `jz` measures `z` from.
    z0: f64,
}

/// A lateral face's moments, by **one line integral over every loop it has**.
///
/// **No rectangle assumption.** Reading one `Δθ` and one height off the loop's two rims and
/// multiplying holds only for a `(θ, z)` *rectangle*, so a face with a hole, or one whose outer
/// walk detours around a notch, would have to be refused. Green's theorem asks the boundary
/// instead: for any region `R` in the chart and any `g` with `∂G/∂z = g`,
///
/// ```text
///     ∬_R g dθ dz  =  ∮_∂R −G dθ        (∂R walked CCW in the chart)
/// ```
///
/// and the `g` this crate needs — `1`, `cos θ`, `sin θ` (area and flux), `z` (the face's centroid),
/// and `z·cos θ`, `z·sin θ`, `cos²θ`, `cos θ·sin θ`, `sin²θ` (the solid's first moment) — all have
/// closed-form `G`. Three consequences carry the curved arms:
///
/// - **Inner loops are not a special case.** The identity sums over *every* boundary component in
///   the sense it is wound, so a hole subtracts itself.
/// - **A straight edge contributes nothing**: a ruling sits at one θ, so `dθ = 0`.
/// - **The sign is the walk's.** `θ̂ × ẑ = r̂`, so the chart is right-handed about the *surface's*
///   normal; a loop is CCW about its *face's* outward normal, which is `sign · r̂`. Hence every
///   moment carries `sign`, and the area's `sign · j1` must come out **positive** — it is not
///   wrapped in `abs()`, because a mis-threaded walk showing up as a negative area is the only
///   cheap net for one.
///
/// Honest declines (`UnsupportedBoundary`): an empty loop, or a region whose chart area is not
/// positive.
///
/// **A rim's height along an arc is `z(θ) = Z + B cos θ + C sin θ`** — constant on a circle (a
/// plane across the axis), the ellipse's [`nacre_geom::Ellipse::axial_trig`] on a plane oblique to
/// it — so every `G` above is a trigonometric polynomial of degree three at most and closed-form
/// ([`TiltTerms`]). A circle's terms are the constant-`z` ones alone, computed as they always were;
/// the tilt adds its own.
fn lateral_moments(
    model: &Model,
    face: &Face,
    cyl: &nacre_geom::Cylinder,
) -> Result<LateralMoments, PropsError> {
    let axis = cyl.axis().direction();
    let a0 = cyl.axis().origin();
    let (u, w) = (cyl.ref_dir(), axis.cross(cyl.ref_dir()));
    let theta_of = |p: Point3| -> f64 {
        let rel = p - a0;
        let q = rel - axis * rel.dot(axis);
        q.dot(w).atan2(q.dot(u))
    };
    let axial_of = |p: Point3| (p - a0).dot(axis);
    // `z` is measured from the face's first vertex, to keep the magnitudes small wherever the
    // solid sits. It is legal because `∮cos θ dθ` and `∮sin θ dθ` vanish over every closed loop
    // and `∮dθ` over the face's loops together (a rim loop alone turns ±2π; the two rims turn
    // opposite ways), so `z → z + c` moves neither `j1` nor `jn`; only `jz` shifts, and `z0`
    // travels with it to the one place it is read.
    let first = *face
        .outer
        .half_edges
        .first()
        .ok_or(PropsError::UnsupportedBoundary)?;
    let z0 = axial_of(model.vertex_point(model.he_start(first)));
    let (mut j1, mut jz, mut jc, mut js) = (0.0, 0.0, 0.0, 0.0);
    let (mut cc, mut cs, mut ss, mut zc, mut zs) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
        for &he in &lp.half_edges {
            let c = match edge_curve(model, he) {
                Curve::Line(_) => continue, // straight: a ruling, at one θ ⇒ dθ = 0
                Curve::Ellipse(c) => c,
                Curve::PairArc(_) => return Err(PropsError::UnsupportedBoundary),
            };
            let z = axial_of(c.center()) - z0;
            let [tb, tc] = c.axial_trig();
            let [start, end] = model.he_ends(he);
            // **The travel comes from the edge's own stored order, never from a wrapped
            // angle difference.** An arc edge stores `[from, to]` **CCW about the axis**
            // (the boolean's arc key, `nacre_ops`'s `NodeEdge::Arc`), and `he.forward` says
            // whether this face walks it that way. A wrapped `θ_end − θ_start` is `±π` for a
            // **half-turn** arc with no way to tell which — and a boss standing on a wall cuts its
            // own rim into exactly two half turns, so the ambiguous case is not a corner of the
            // population, it *is* the population. So the span is measured CCW, from the walked
            // start forward and from the walked end back, and `he.forward` is its sign.
            let closed = start == end;
            let (travel, t_start, t_end) = if closed {
                // A closed rim: one full turn, and its trig moments are **exactly** zero — written
                // as zero rather than differenced, so a full band carries no differencing error.
                let turn = std::f64::consts::TAU;
                (if he.forward { turn } else { -turn }, 0.0, 0.0)
            } else {
                let (t_start, t_end) = (
                    theta_of(model.vertex_point(start)),
                    theta_of(model.vertex_point(end)),
                );
                let travel = if he.forward {
                    (t_end - t_start).rem_euclid(std::f64::consts::TAU)
                } else {
                    -(t_start - t_end).rem_euclid(std::f64::consts::TAU)
                };
                (travel, t_start, t_end)
            };
            j1 -= z * travel;
            jz -= 0.5 * z * z * travel;
            cc -= 0.5 * z * travel;
            ss -= 0.5 * z * travel;
            if !closed {
                // `sin`/`cos` are periodic, so these need no unwrapping.
                jc -= z * (t_end.sin() - t_start.sin());
                js += z * (t_end.cos() - t_start.cos());
                let d2 = 0.25 * ((2.0 * t_end).sin() - (2.0 * t_start).sin());
                cc -= z * d2;
                ss += z * d2;
                cs -= 0.5 * z * (t_end.sin().powi(2) - t_start.sin().powi(2));
                zc -= 0.5 * z * z * (t_end.sin() - t_start.sin());
                zs += 0.5 * z * z * (t_end.cos() - t_start.cos());
            }
            if tb != 0.0 || tc != 0.0 {
                // The tilt's part of every integral above: `z` gains `B cos θ + C sin θ`.
                let i = TiltTerms::over(t_start, t_end, travel, closed);
                let (lin, lc, ls, lcc, lcs, lss) = (
                    tb * i.c + tc * i.s,
                    tb * i.cc + tc * i.cs,
                    tb * i.cs + tc * i.ss,
                    tb * i.ccc + tc * i.ccs,
                    tb * i.ccs + tc * i.css,
                    tb * i.css + tc * i.sss,
                );
                let (b2, bc2, c2) = (tb * tb, 2.0 * tb * tc, tc * tc);
                j1 -= lin;
                jz -= z * lin + 0.5 * (b2 * i.cc + bc2 * i.cs + c2 * i.ss);
                jc -= lc;
                js -= ls;
                cc -= lcc;
                cs -= lcs;
                ss -= lss;
                zc -= z * lc + 0.5 * (b2 * i.ccc + bc2 * i.ccs + c2 * i.css);
                zs -= z * ls + 0.5 * (b2 * i.ccs + bc2 * i.css + c2 * i.sss);
            }
        }
    }
    if j1 == 0.0 {
        return Err(PropsError::UnsupportedBoundary);
    }
    Ok(LateralMoments {
        j1,
        jn: u * jc + w * js,
        jz,
        jzn: u * zc + w * zs,
        jnn: [cc, cs, ss],
        z0,
    })
}

/// **The trigonometric integrals over one arc's travel** — `∫ f(θ) dθ` from `start` to `end` for
/// each product of `cos θ` and `sin θ` up to degree three, walked `travel` (signed; `±2π` for a
/// closed rim). Antiderivatives: `cos → sin`, `sin → −cos`, `cos² → θ/2 + sin 2θ/4`, `sin² → θ/2 −
/// sin 2θ/4`, `cos·sin → sin²/2`, `cos³ → sin − sin³/3`, `sin³ → −cos + cos³/3`, `cos²·sin →
/// −cos³/3`, `cos·sin² → sin³/3`. The `θ` parts read `travel`, the periodic parts the two ends —
/// exactly zero over a closed rim, where the ends are one angle.
struct TiltTerms {
    c: f64,
    s: f64,
    cc: f64,
    cs: f64,
    ss: f64,
    ccc: f64,
    ccs: f64,
    css: f64,
    sss: f64,
}

impl TiltTerms {
    fn over(start: f64, end: f64, travel: f64, closed: bool) -> TiltTerms {
        let d = |f: fn(f64) -> f64| if closed { 0.0 } else { f(end) - f(start) };
        let half = 0.5 * travel;
        TiltTerms {
            c: d(f64::sin),
            s: d(|t| -t.cos()),
            cc: half + d(|t| 0.25 * (2.0 * t).sin()),
            cs: d(|t| 0.5 * t.sin().powi(2)),
            ss: half - d(|t| 0.25 * (2.0 * t).sin()),
            ccc: d(|t| t.sin() - t.sin().powi(3) / 3.0),
            ccs: d(|t| -t.cos().powi(3) / 3.0),
            css: d(|t| t.sin().powi(3) / 3.0),
            sss: d(|t| -t.cos() + t.cos().powi(3) / 3.0),
        }
    }
}

/// The ordered start vertices of a loop's half-edges (the boundary polyline).
fn loop_points(model: &Model, outer: &Loop) -> Vec<Point3> {
    outer
        .half_edges
        .iter()
        .map(|&he| model.vertex_point(model.he_start(he)))
        .collect()
}

/// The `Curve` carried by a half-edge's edge.
fn edge_curve(model: &Model, he: nacre_topo::HalfEdge) -> Curve {
    model.edge_curve(he.edge)
}

#[cfg(test)]
#[path = "tests/lib.rs"]
mod tests;
