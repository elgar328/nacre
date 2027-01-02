//! STEP (AP242) export for the nacre kernel.
//!
//! [`write_step`] is a thin **adapter**: it translates a kernel [`Model`] into
//! AP242 entities and delegates serialization to `brep-to-step`, a shape-only
//! STEP writer that streams the file to any [`std::io::Write`]; [`to_step`] and
//! [`to_step_solids`] return the file as text.
//!
//! Coverage: planar + cylindrical b-rep — `Surface::{Plane, Cylinder}` bounded by
//! `Curve::{Line, Ellipse, PairArc}`, the last as a B-spline (a whole cylinder: two seam vertices,
//! two full-circle rims, and a lateral bounded by those two rims — one its outer bound, the other
//! an inner one). AP242 Edition 4 is stamped by the writer.

// The writer is confined to this crate; the rest of the kernel knows no STEP.

#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]
use brep_to_step::{
    Bound, Curve as StepCurve, Edge as StepEdge, Face, Frame, Header, NurbsCurve,
    Orientation as StepOrientation, StepWriter, Surface as StepSurface, Units,
    Vertex as StepVertex, VoidShellNormals,
};
use nacre_geom::Curve;
use nacre_math::{Point3, Vector3};
use nacre_store::Handle;
use nacre_topo::{Edge, Model, Orientation, Shell, Solid, SurfaceCache, Vertex};
use std::collections::HashMap;
use std::io::{self, Write};

mod pair_spline;
mod uncertainty;
use pair_spline::{Fits, PairSpline};
use uncertainty::uncertainty_with;
pub use uncertainty::{NotProven, Uncertainty, uncertainty};

/// A failure while translating a [`Model`] to STEP.
#[derive(Debug)]
#[non_exhaustive]
pub enum StepError {
    /// The writer refused an input; the string is its message.
    // Its `brep_to_step::Error`, as text, so the writer's type does not leak into the public API.
    Backend(String),
    /// Writing to the output of [`write_step`] failed. The output holds an incomplete file.
    Io(io::Error),
}

impl std::fmt::Display for StepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Backend(msg) => write!(f, "the STEP writer refused an input: {msg}"),
            // The cause travels as `source`, so the line names only what failed.
            Self::Io(_) => f.write_str("writing the STEP output failed"),
        }
    }
}

impl std::error::Error for StepError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Backend(_) => None,
            Self::Io(e) => Some(e),
        }
    }
}

#[doc(hidden)]
impl From<brep_to_step::Error> for StepError {
    fn from(e: brep_to_step::Error) -> Self {
        match e {
            brep_to_step::Error::Io(e) => StepError::Io(e),
            e => StepError::Backend(e.to_string()),
        }
    }
}

/// Export every live solid in `model` to AP242 STEP text.
///
/// Planar and cylindrical faces (`Surface::{Plane, Cylinder}`) bounded by lines, circles and
/// ellipses, whole or in arcs (`Curve::{Line, Ellipse}`), and by the curve two cylinders share
/// (`Curve::PairArc`), which the format has no name for: it is written as a B-spline of degree 5,
/// each piece cut finer until its written numbers get no nearer to the two cylinders and it is
/// beside the curve itself.
/// A whole rim is a closed edge
/// (`vertices: [v, v]`, start == end, `v` its seam vertex) that emits a closed STEP `CIRCLE` or
/// `ELLIPSE`. A solid with cavity shells is exported as a `BREP_WITH_VOIDS`. Coordinates are
/// emitted in millimetres (nacre is unitless; STEP needs a unit). Each solid is one STEP part,
/// named `Part 1`, `Part 2`, … in order, and the header's originating system is `nacre` and the
/// kernel's version.
///
/// Every value is written from the model's caches as they stand. An operation realizes them as it
/// builds — each the nearest `f64` of the exact geometry — except behind a history longer than the
/// caches pay for at build time (a chain of more than 192 recorded motions, or a coordinate the
/// build-time realization does not settle), where the construction's own figure stands.
/// `nacre::ops::refine_caches` pays for those and reports what it
/// could not settle; call it before exporting such a model. It takes `&mut Model`, which an export
/// does not.
///
/// The file's uncertainty (`UNCERTAINTY_MEASURE_WITH_UNIT`, the distance below which two points
/// are one) is [`uncertainty`](fn@uncertainty)'s: proven on the numbers written, so it says how
/// well the file holds together, and comes to about the spacing of `f64`s at the largest
/// coordinate written. The writer's convention, `1e-7` mm, stands only where nothing was proven.
///
/// **`timestamp` is the header's `FILE_NAME` time stamp, written verbatim** (an ISO 8601 string
/// such as `2026-10-05T12:00:00Z`; `""` leaves the field blank). The caller gives it because the
/// kernel reads no clock: the same model and the same time stamp give the same bytes, and
/// `wasm32-unknown-unknown` has no clock to read — asking the system for the time there panics.
/// Part 21 caps a header string at 256 characters — a longer stamp is [`StepError::Backend`] —
/// and writes a character outside ASCII as an `\X2\` escape, so verbatim means verbatim ASCII.
// The build-time realization takes two rungs of the precision ladder.
pub fn to_step(model: &Model, timestamp: &str) -> Result<String, StepError> {
    to_step_solids(model, model.live_solids(), timestamp)
}

/// Export the given solids to AP242 STEP text, one STEP part each, in the order given.
/// Same coverage, time stamp and errors as [`to_step`].
///
/// For a caller that holds more live solids than it means to write — an application exporting
/// what it shows, while copies and unconsumed intermediates stay live in the model — or that
/// writes one solid per file (`&[solid]`). Each solid is written as the stores hold it: the live
/// set is the current model, and a superseded solid, whose cells are never edited, is a shape of
/// its history.
// The boolean oracle is such a caller: OCCT's `fuse`/`cut`/`common` take single-solid files.
pub fn to_step_solids(
    model: &Model,
    solids: &[Handle<Solid>],
    timestamp: &str,
) -> Result<String, StepError> {
    Ok(build_step(Vec::new(), model, solids, timestamp)?.finish_to_string()?)
}

/// Write the given solids to `out` as an AP242 STEP file, one STEP part each, in the order
/// given, and return `out`. Same coverage, time stamp and errors as [`to_step`], which returns the
/// same file as text.
///
/// The file goes to `out` as it is written, in chunks of 64 KiB, so it is never held in memory
/// whole — for a caller writing to a file or a socket. A `File` needs no `BufWriter`.
///
/// # Errors
///
/// [`StepError::Backend`] for an input the writer refuses, and [`StepError::Io`] if writing to
/// `out` fails. Either way `out` may already hold the start of the file, and it is not returned;
/// to keep the handle, pass `&mut out`.
pub fn write_step<W: Write>(
    out: W,
    model: &Model,
    solids: &[Handle<Solid>],
    timestamp: &str,
) -> Result<W, StepError> {
    Ok(build_step(out, model, solids, timestamp)?.finish()?)
}

/// The shared body of [`write_step`], [`to_step`] and [`to_step_solids`]: every entity written,
/// the file not yet closed.
fn build_step<W: Write>(
    out: W,
    model: &Model,
    solids: &[Handle<Solid>],
    timestamp: &str,
) -> Result<StepWriter<W>, StepError> {
    let header = Header {
        timestamp: timestamp.to_owned(),
        originating_system: concat!("nacre ", env!("CARGO_PKG_VERSION")).to_owned(),
        ..Header::default()
    };
    let mut fits = Fits::new();
    let units = match uncertainty_with(model, solids, &mut fits) {
        Uncertainty::Proven(u) => Units {
            uncertainty: u,
            ..Units::default()
        },
        Uncertainty::NotProven(_) => Units::default(),
    };
    let mut b = StepWriter::new(out, &header, units)?;

    // Only the solids given, never the whole append-only store: the arena keeps
    // every superseded solid (`to_step` passes the live set).
    for (i, &solid_h) in solids.iter().enumerate() {
        let solid = model.solid(solid_h);
        let part = b.part(&format!("Part {}", i + 1));

        // Deduped per solid: a vertex/edge its faces share becomes one STEP entity
        // (two solids share no topology in the file).
        let mut vmap: HashMap<Handle<Vertex>, StepVertex> = HashMap::new();
        let mut emap: HashMap<Handle<Edge>, StepEdge> = HashMap::new();

        let outer = build_shell_faces(&mut b, model, solid.outer, &mut vmap, &mut emap, &mut fits)?;
        if solid.cavities.is_empty() {
            b.solid(part, &outer)?;
        } else {
            // A hollow solid → BREP_WITH_VOIDS. Each cavity shell is built the
            // same way as the outer shell: nacre stores a cavity with its face
            // normals pointing into the void (away from the material, like the
            // outer shell points outward), which is exactly `AwayFromMaterial`
            // — the writer keeps the authored orientation (no reversal).
            let mut voids = Vec::with_capacity(solid.cavities.len());
            for &cavity in &solid.cavities {
                voids.push(build_shell_faces(
                    &mut b, model, cavity, &mut vmap, &mut emap, &mut fits,
                )?);
            }
            b.solid_with_voids(part, &outer, &voids, VoidShellNormals::AwayFromMaterial)?;
        }
    }

    Ok(b)
}

/// Build every face of one shell as STEP faces, deduping shared
/// vertices/edges through `vmap`/`emap`. Used for both the outer shell and each
/// cavity shell of a solid (a cavity is emitted identically — its faces already
/// carry the correct inward orientation).
fn build_shell_faces<W: Write>(
    b: &mut StepWriter<W>,
    model: &Model,
    shell: Handle<Shell>,
    vmap: &mut HashMap<Handle<Vertex>, StepVertex>,
    emap: &mut HashMap<Handle<Edge>, StepEdge>,
    fits: &mut Fits,
) -> Result<Vec<Face>, StepError> {
    let mut face_ids = Vec::new();
    for &fh in &model.shell(shell).faces {
        let face = model.face(fh);

        // Surface → the writer's surface. Exhaustive match: future variants
        // (sphere, NURBS) must be handled here (else compile error).
        let surface = match model.surface_cache(face.surface) {
            // ref_dir is cosmetic for a bounded planar face — any perpendicular.
            SurfaceCache::Plane { cache: p, .. } => StepSurface::Plane(frame(
                p.value().origin(),
                p.value().normal(),
                p.value()
                    .normal()
                    .any_perpendicular()
                    .expect("unit normal has a perpendicular"),
            )),
            SurfaceCache::Cylinder { cache: c } => StepSurface::Cylinder {
                frame: frame(
                    c.value().axis().origin(),
                    c.value().axis().direction(),
                    c.value().ref_dir(),
                ),
                radius: c.value().radius(),
            },
        };
        let orientation = step_orientation(face.orientation);

        let mut bounds = Vec::with_capacity(1 + face.inner.len());
        bounds.push(Bound::outer(build_loop(
            b,
            model,
            &face.outer,
            vmap,
            emap,
            fits,
        )?));
        for inner in &face.inner {
            bounds.push(Bound::inner(build_loop(b, model, inner, vmap, emap, fits)?));
        }

        face_ids.push(b.face(surface, orientation, &bounds)?);
    }
    Ok(face_ids)
}

/// Build a loop's edges, each with the way the loop runs along it, for a [`Bound`].
fn build_loop<W: Write>(
    b: &mut StepWriter<W>,
    model: &Model,
    lp: &nacre_topo::Loop,
    vmap: &mut HashMap<Handle<Vertex>, StepVertex>,
    emap: &mut HashMap<Handle<Edge>, StepEdge>,
    fits: &mut Fits,
) -> Result<Vec<(StepEdge, StepOrientation)>, StepError> {
    let mut edges = Vec::with_capacity(lp.half_edges.len());
    for he in &lp.half_edges {
        let along = if he.forward {
            StepOrientation::Forward
        } else {
            StepOrientation::Reversed
        };
        edges.push((build_edge(b, model, he.edge, vmap, emap, fits)?, along));
    }
    Ok(edges)
}

fn build_edge<W: Write>(
    b: &mut StepWriter<W>,
    model: &Model,
    eh: Handle<Edge>,
    vmap: &mut HashMap<Handle<Vertex>, StepVertex>,
    emap: &mut HashMap<Handle<Edge>, StepEdge>,
    fits: &mut Fits,
) -> Result<StepEdge, StepError> {
    if let Some(&id) = emap.get(&eh) {
        return Ok(id);
    }
    let edge = model.edge(eh);
    let [v0, v1] = edge.vertices;
    // A line carries its cached direction — the truth's where the truth names one
    // (`Model::derive_edge_curve`) — written bit for bit; a circle or an ellipse carries its own
    // frame. A whole rim has v0 == v1, giving a closed STEP curve. Exhaustive like the surface
    // match: a new curve variant is a compile error here.
    let curve = match &model.edge_curve(eh) {
        Curve::Line(l) => StepCurve::LineAlong(l.direction().as_array()),
        Curve::Ellipse(c) => {
            // The numbers the file writes are the curve's own `written` — the one the uncertainty
            // proof reads too. A circle is a `CIRCLE`; an ellipse an `ELLIPSE` whose placement
            // turns the same way about its plane's normal as θ about the axis.
            let w = c.written();
            if c.is_circle() {
                StepCurve::Circle {
                    frame: frame(w.center, w.normal, w.ref_dir),
                    radius: w.semi_1,
                }
            } else {
                StepCurve::Ellipse {
                    frame: frame(w.center, w.normal, w.ref_dir),
                    semi_axis_1: w.semi_1,
                    semi_axis_2: w.semi_2,
                }
            }
        }
        // The spline the uncertainty was proven on, fitted from one vertex's written point to the
        // other's.
        Curve::PairArc(arc) => {
            let spline = fits.entry(eh).or_insert_with(|| PairSpline::of(arc));
            let (knots, multiplicities) = spline.knots();
            StepCurve::Nurbs(NurbsCurve {
                degree: nacre_geom::PAIR_FIT_DEGREE,
                control_points: spline.control_points.clone(),
                weights: None,
                knots,
                multiplicities,
            })
        }
    };
    let sv0 = build_vertex(b, model, v0, vmap)?;
    let sv1 = build_vertex(b, model, v1, vmap)?;
    let id = b.edge(sv0, sv1, curve)?;
    emap.insert(eh, id);
    Ok(id)
}

fn build_vertex<W: Write>(
    b: &mut StepWriter<W>,
    model: &Model,
    vh: Handle<Vertex>,
    vmap: &mut HashMap<Handle<Vertex>, StepVertex>,
) -> Result<StepVertex, StepError> {
    if let Some(&v) = vmap.get(&vh) {
        return Ok(v);
    }
    let v = b.vertex(model.vertex_point(vh).as_array())?;
    vmap.insert(vh, v);
    Ok(v)
}

/// A face's orientation in the writer's terms: `Forward` when its outward normal is its surface's.
fn step_orientation(o: Orientation) -> StepOrientation {
    match o {
        Orientation::Forward => StepOrientation::Forward,
        Orientation::Reversed => StepOrientation::Reversed,
    }
}

/// The writer's [`Frame`] (an `AXIS2_PLACEMENT_3D`) from kernel vectors.
fn frame(origin: Point3, axis: Vector3, ref_dir: Vector3) -> Frame {
    Frame {
        origin: origin.as_array(),
        axis: axis.as_array(),
        ref_dir: ref_dir.as_array(),
    }
}

#[cfg(test)]
#[path = "tests/lib.rs"]
mod tests;
