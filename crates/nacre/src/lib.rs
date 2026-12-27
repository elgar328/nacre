//! # nacre
//!
//! A pure-Rust CAD kernel that keeps an exact b-rep as the source of truth: analytic
//! surfaces and curves are never discretized into the model, meshes are derived, and a
//! tolerance is attached only to geometry the kernel *discovered* by intersection —
//! never to what a caller constructed.
//!
//! This is the **facade**. The kernel is built as one crate per layer so the layers
//! cannot reach into each other (geometry knows nothing of topology; topology holds the
//! exact truth and the geometry realized from it), and this crate re-exports them so a
//! consumer depends on one name instead of ten.
//!
//! ## The layers
//!
//! | module | what lives there |
//! |---|---|
//! | [`store`] | `Store<T>` / `Handle<T>` — append-only typed arenas |
//! | [`math`] | `Point<D>` / `Vector<D>` — plain f64 linear algebra |
//! | [`exact`] | `Rat` / `Angle` / `Isometry` / `PlaneName` — what is answered exactly in rationals |
//! | [`geom`] | `Plane` / `Line` / `Ellipse` / `Cylinder`, exact ring predicates for sketches |
//! | [`topo`] | `Model` and the b-rep cells — the truth and its realization |
//! | [`ops`] | `Operation` / `apply` / `replay`, sketch profiles, extrude, boolean |
//! | [`props`] | volume, area, centroid, bounding box, per-face facts |
//! | [`validate`] | b-rep invariant checking |
//! | [`tess`] | triangle meshes |
//! | [`step`] | STEP (AP242) export |
//!
//! Two names need care:
//!
//! - **`Surface` exists twice.** `topo::Surface` is the *truth* — the exact definition a
//!   face's handle points at; `geom::Surface` is its f64 *realization*, the cache the
//!   numeric layers read. The [`prelude`] carries neither; name the module.
//! - **`validate` is both a module and a function.** [`validate`] is the layer, so the
//!   checker is `validate::validate`. The [`prelude`] carries the function.
//!
//! ## Example
//!
//! ```
//! use nacre::prelude::*;
//!
//! // A square profile, as a closure so the example can make two of them.
//! let square = |a: f64, b: f64| {
//!     Profile2d::polygon(vec![
//!         Point2::from_array([a, a]),
//!         Point2::from_array([b, a]),
//!         Point2::from_array([b, b]),
//!         Point2::from_array([a, b]),
//!     ]).unwrap()
//! };
//! // An extrude *names* the plane it sketches on — `SketchFrame::world` is the frame twin of
//! // `SketchPlane::world_xy`, reading the plane `Model::new` already seeded.
//! let extrude = |m: &mut Model, profile, dist| {
//!     let frame = SketchFrame::world(m, Axis::Z);
//!     match apply(m, &Operation::Extrude { frame, profile, dist }) {
//!         Ok(OpOutput::Extrude { solid, .. }) => solid,
//!         other => panic!("{other:?}"),
//!     }
//! };
//!
//! // Sweep a 4x4 plate 1 tall, then a 2x2 post 3 tall standing in the middle of it.
//! let mut model = Model::new();
//! let plate = extrude(&mut model, square(0.0, 4.0), 1.0);
//! let post = extrude(&mut model, square(1.0, 3.0), 3.0);
//!
//! // Union them. Both operands are consumed; the result is the new live solid.
//! let joined = boolean(&mut model, BoolKind::Fuse, plate, post).unwrap();
//!
//! // The result is a valid closed b-rep, and its volume is the plate plus the part of
//! // the post standing above it: 4*4*1 + 2*2*2.
//! assert!(validate(&model).is_empty());
//! let volume = mass_props(&model, joined[0]).unwrap().volume;
//! assert!((volume - 24.0).abs() < 1e-9, "{volume}");
//! ```
//!
//! Errors are named, never silent: an operation the kernel cannot compute *correctly*
//! returns a reason (`ops::RejectReason`, classified by `ops::RejectClass`) rather than
//! a plausible-looking wrong answer. Every error type is a `std::error::Error` and
//! `Send + Sync`, so `?` carries it into a `Box<dyn std::error::Error>`; its `Display`
//! is one line for a log.
//!
//! ## Writing a mesh file
//!
//! Nacre writes STEP and no mesh file. The `nacre-kit` crate of the same version writes a mesh as
//! OBJ, and an application writes any other format itself: a [`tess::Tessellation`] holds what a
//! mesh file is written from — points, triangles as three vertex numbers, the face each came from —
//! and its docs say which way a triangle runs. Here is binary STL, which numbers no vertices and has
//! one normal to a triangle; a format with a normal at each corner takes them from
//! [`tess::Tessellation::corner_normals`]. STL's coordinates are `f32`, so move a part that lies far
//! from the origin near it first, or close points merge.
//!
//! ```
//! use nacre::prelude::*;
//!
//! fn stl(mesh: &Tessellation) -> Vec<u8> {
//!     let mut out = vec![0; 80]; // a header: free text that must not begin with `solid`
//!     out.extend((mesh.triangles.len() as u32).to_le_bytes());
//!     for (_, triangle) in mesh.triangles.iter() {
//!         let [a, b, c] = triangle.vertices.map(|v| mesh.vertices.get(v).pos);
//!         let normal = (b - a).cross(c - a).normalize().unwrap_or(Vector3::zero());
//!         for row in [normal.as_array(), a.as_array(), b.as_array(), c.as_array()] {
//!             for x in row {
//!                 out.extend((x as f32).to_le_bytes());
//!             }
//!         }
//!         out.extend([0; 2]); // no attribute bytes
//!     }
//!     out
//! }
//!
//! // A disk of radius 3, 2 thick.
//! let mut model = Model::new();
//! let circle = Ring2d::circle(Point2::from_array([0.0, 0.0]), 3.0)?;
//! let profile = from_paths(vec![circle])?.remove(0);
//! let frame = SketchFrame::world(&mut model, Axis::Z);
//! apply(&mut model, &Operation::Extrude { frame, profile, dist: 2.0 })?;
//!
//! let mesh = tessellate(&model, &TessConfig::default())?;
//! let file = stl(&mesh);
//! assert_eq!(file.len(), 84 + 50 * mesh.triangles.len());
//! # // Read back: the count, each normal along its triangle, and the volume the triangles enclose.
//! # let n = u32::from_le_bytes(file[80..84].try_into()?) as usize;
//! # assert_eq!(n, mesh.triangles.len());
//! # let mut volume = 0.0;
//! # for record in file[84..].chunks_exact(50) {
//! #     let x: Vec<f64> = record[..48]
//! #         .chunks_exact(4)
//! #         .map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64)
//! #         .collect();
//! #     let [n, a, b, c] = [0, 3, 6, 9].map(|i| Vector3::from_array([x[i], x[i + 1], x[i + 2]]));
//! #     let across = (b - a).cross(c - a);
//! #     assert!((n.dot(across) - across.norm()).abs() < 1e-5);
//! #     volume += a.dot(b.cross(c)) / 6.0;
//! # }
//! # let exact = 18.0 * std::f64::consts::PI;
//! # assert!(volume < exact && volume > 0.99 * exact, "{volume}");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Features
//!
//! - **`parallel`** (on by default) runs a boolean's independent judgements on rayon threads.
//!   With `default-features = false` the kernel is serial, and it builds for
//!   `wasm32-unknown-unknown`.
//! - **`test-util`** (off by default) opens doors for tests that plant a model at the topology
//!   layer and count what it stores. They are not part of the promised API: these pages do not
//!   show them, and any release may change them.
#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]

pub use nacre_exact as exact;
pub use nacre_geom as geom;
pub use nacre_math as math;
pub use nacre_ops as ops;
pub use nacre_props as props;
pub use nacre_step as step;
pub use nacre_store as store;
pub use nacre_tess as tess;
pub use nacre_topo as topo;
pub use nacre_validate as validate;

/// The names a modelling script reaches for constantly, in one import.
///
/// Everything else is a module path away (`nacre::geom`, `nacre::step`, the error
/// detail types). It names **every type an `ops::Operation` carries** — in its variants, and in
/// what those hold — so `use nacre::prelude::*` is enough to write any operation down and drive the
/// kernel.
// The bar for being in here is empirical: it covers what a real consumer imported, plus every type
// an `ops::Operation` carries (`tools/public_api.py` checks the second).
pub mod prelude {
    pub use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};
    pub use nacre_math::{Point2, Point3, Vector3};
    pub use nacre_ops::{
        BoolError, BoolKind, DatumDef, Edge2d, FilletRefusal, OpError, OpOutput, Operation,
        Profile2d, RejectClass, RejectReason, RejectWhere, Ring2d, SketchError, SketchFrame,
        SketchPlane, apply, arc_to_rat, arc_turns, arc_turns_rat, boolean, face_plane,
        face_sketch_frame, from_paths, from_rings, replay,
    };
    pub use nacre_props::{
        FaceProps, MassProps, bounds, centroid, face_normal_at, face_props, mass_props,
    };
    pub use nacre_store::Handle;
    pub use nacre_tess::{TessConfig, Tessellation, tessellate};
    pub use nacre_topo::{Edge, Face, FramePlacement, Model, Solid, Vertex};
    pub use nacre_validate::validate;
}
