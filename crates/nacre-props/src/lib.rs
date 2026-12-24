//! Derived properties of a nacre solid — volume, surface area, centroid, bounding box, and the
//! per-face facts ([`FaceProps`]) a caller needs to *name* a face from its geometry rather than
//! by an index that shifts under it.
//!
//! Computed from the solid's surfaces and the curves that bound them (the divergence theorem), not
//! from a mesh, so the numbers carry the geometry's own precision rather than a mesh resolution's.
//! The arithmetic is `f64`, on the realized coordinates.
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

/// Mass properties of one solid, by the divergence theorem over its faces.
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
            let m = lateral_integrals(model, face, cyl, cyl.axis().origin())?;
            Ok(FaceProps {
                area: sign * m.area,
                centroid: m.centroid,
                normal: None,
            })
        }
    }
}

/// The centroid of one solid — the mean point of its material, planar and cylindrical faces alike.
///
/// A measurement, like [`mass_props`]: computed from the realized geometry in `f64`.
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
/// `±r·√(1 − (n̂·e)²)` along each axis `e`, which is exact. Walking every edge
/// covers the faces too: where a cylinder's side is farthest out it is so along a
/// whole ruling, and a ruling runs to the face's boundary.
///
/// **An arc counts as its whole circle** (or ellipse), so a solid with arcs can get
/// a box wider than itself, never a narrower one: the unit half disk `y ≥ 0` swept
/// along `z` gets `y ∈ [−1, 1]`. Where the side matters, ask
/// [`centroid`] or the faces ([`face_props`]).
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
/// theorem gives `∫_V q dV = ¼ ∮ q (q·n̂) dA` — and any face may be integrated in its own
/// way, because the faces of one closed surface share the field.
///
/// - **A plane** has `q·n̂ = h` constant, so its term is `¼·h·A·(c − R) = ¾·vᵢ·(c − R)`: the cone over
///   the face from `R`, whose centroid sits three quarters of the way from apex to base for any
///   outline. Holes need no case of their own — `A` and `c` are the region's.
/// - **A lateral** is summed along its boundary ([`LateralIntegrals`]); the sense its loops are
///   walked in is the outward normal's, so only the area needs `sign`.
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
            let first = *(face.outer.half_edges.first()).ok_or(PropsError::UnsupportedBoundary)?;
            // The plane's height off `reference`, from a corner: the centroid is a rounded point.
            let height = normal.dot(model.vertex_point(model.he_start(first)) - reference);
            let flux = height * area;
            Ok((area, flux, (centroid - reference) * (0.25 * flux)))
        }
        SurfaceCache::Cylinder { cache: cyl } => {
            let cyl = cyl.value();
            let m = lateral_integrals(model, face, cyl, reference)?;
            Ok((sign * m.area, m.flux, m.moment * 0.25))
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

/// Area and area-weighted centroid of one planar loop: a straight polygon, one whole circle or
/// ellipse (a cylinder's cap), or a loop with arcs in it.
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
        // One edge closes a loop alone only as a whole turn: an arc has two different ends.
        match &edge_curve(model, outer.half_edges[0]) {
            Curve::Ellipse(curve) => Ok((curve.area(), curve.center())),
            Curve::Line(_) | Curve::PairArc(_) => Err(PropsError::UnsupportedBoundary),
        }
    } else {
        // **The mixed arm**: a loop of straight and curved edges, summed as signed triangles from
        // the first vertex — a straight edge's is `½ p × q` with its middle a third of `p + q`, and
        // each small step `dq` of a curve ([`edge_steps`]) gives the sliver `½ q × dq` with its
        // middle at `⅔ q`. All are taken on one normal, the first arc's plane's
        // ([`Ellipse::plane_normal`], the face's plane either way up), and which way up cancels out
        // of `moment / area`.
        //
        // A curve two cylinders share is in no flat face: it is in a plane only as an ellipse, and
        // an edge lies on both its faces' surfaces.
        let mut n_ref = None;
        for &he in &outer.half_edges {
            match edge_curve(model, he) {
                Curve::Line(_) => {}
                Curve::Ellipse(c) => n_ref = n_ref.or(Some(c.plane_normal())),
                Curve::PairArc(_) => return Err(PropsError::UnsupportedBoundary),
            }
        }
        let n_ref = n_ref.ok_or(PropsError::UnsupportedBoundary)?;
        let base = model.vertex_point(model.he_start(outer.half_edges[0]));
        let mut area = 0.0;
        let mut moment = Vector3::zero(); // `∬ (p − base) dA`
        for &he in &outer.half_edges {
            match edge_steps(model, he) {
                None => {
                    let [p, q] = model.he_ends(he).map(|v| model.vertex_point(v) - base);
                    let a = 0.5 * p.cross(q).dot(n_ref);
                    area += a;
                    moment += (p + q) * (a / 3.0);
                }
                Some((start, steps)) => {
                    for (q, dq) in steps {
                        let q = (start - base) + q;
                        let a = 0.5 * q.cross(dq).dot(n_ref);
                        area += a;
                        moment += q * (a * 2.0 / 3.0);
                    }
                }
            }
        }
        if area == 0.0 {
            return Err(PropsError::UnsupportedBoundary);
        }
        let centroid = base + moment * (1.0 / area);
        Ok((area.abs(), centroid))
    }
}

/// What one side face gives, over its region. All but the centroid carry the face's
/// `Orientation::sign()`, the sense its loops are walked in.
///
/// With `q = (x, y, z)` a point measured from a corner of the face, `z` along the axis, Green's
/// theorem turns each integral into one along the boundary:
///
/// ```text
/// area    −∮ z ds,              ds = ((x − cx) dy − (y − cy) dx) / r
/// mean    −∮ (x, y, z/2) z ds
/// flux    −∮ z ω,               ω  = (x + Rx) dy − (y + Ry) dx
/// moment  −∮ (x, y, z/2) z ω + (at − R) flux
/// ```
///
/// `at` is that corner, `R` the reference, `(cx, cy)` the axis and `−(Rx, Ry)` the reference from
/// the corner. A ruling gives
/// nothing. Only `ds` holds the axis, and it is divided by the radius, so a small face of a large
/// cylinder is measured at its own size: no two terms the size of `r²` are taken from each other.
struct LateralIntegrals {
    /// `∬ dA`.
    area: f64,
    /// The mean of `p`.
    centroid: Point3,
    /// `∬ (p − R)·n̂ dA`, with `n̂` the surface's own normal.
    flux: f64,
    /// `∬ (p − R) (p − R)·n̂ dA`.
    moment: Vector3,
}

fn lateral_integrals(
    model: &Model,
    face: &Face,
    cyl: &nacre_geom::Cylinder,
    reference: Point3,
) -> Result<LateralIntegrals, PropsError> {
    let axis = cyl.axis().direction();
    let (u, w) = (cyl.ref_dir(), axis.cross(cyl.ref_dir()));
    let across = |v: Vector3| [v.dot(u), v.dot(w)];
    let first = *(face.outer.half_edges.first()).ok_or(PropsError::UnsupportedBoundary)?;
    let at = model.vertex_point(model.he_start(first));
    let center = across(cyl.axis().origin() - at);
    let from_reference = across(at - reference);
    let (mut area, mut flux) = (0.0, 0.0);
    let (mut mean, mut moment) = ([0.0; 3], [0.0; 3]);
    for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
        for &he in &lp.half_edges {
            if let Curve::PairArc(_) = edge_curve(model, he) {
                return Err(PropsError::UnsupportedBoundary);
            }
            let Some((start, steps)) = edge_steps(model, he) else {
                continue; // a ruling: nothing across the axis
            };
            let base = start - at;
            let ([bx, by], bz) = (across(base), base.dot(axis));
            for (q, dq) in steps {
                let ([x, y], [dx, dy]) = (across(q), across(dq));
                let (x, y, z) = (bx + x, by + y, bz + q.dot(axis));
                // `−z r dθ`, and `(p − R)·n̂` of it.
                let strip = -z * ((x - center[0]) * dy - (y - center[1]) * dx) / cyl.radius();
                let swept = -z * ((x + from_reference[0]) * dy - (y + from_reference[1]) * dx);
                area += strip;
                flux += swept;
                for (i, c) in [x, y, 0.5 * z].into_iter().enumerate() {
                    mean[i] += strip * c;
                    moment[i] += swept * c;
                }
            }
        }
    }
    if area == 0.0 {
        return Err(PropsError::UnsupportedBoundary);
    }
    let world = |[x, y, z]: [f64; 3]| u * x + w * y + axis * z;
    Ok(LateralIntegrals {
        area,
        centroid: at + world(mean) * (1.0 / area),
        flux,
        moment: world(moment) + (at - reference) * flux,
    })
}

/// A curved edge's stored start and its steps from there, walked the way `he` runs; `None` for a
/// straight one.
fn edge_steps(
    model: &Model,
    he: nacre_topo::HalfEdge,
) -> Option<(Point3, Vec<(Vector3, Vector3)>)> {
    let vertices = model.edge(he.edge).vertices;
    let ends = vertices.map(|v| model.vertex_point(v));
    let mut steps = match edge_curve(model, he) {
        Curve::Line(_) => return None,
        Curve::Ellipse(c) => c.steps(ends, vertices[0] == vertices[1]),
        Curve::PairArc(arc) => arc.steps(),
    };
    if !he.forward {
        steps.iter_mut().for_each(|(_, dq)| *dq *= -1.0);
    }
    Some((ends[0], steps))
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
