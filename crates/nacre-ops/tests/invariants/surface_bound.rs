//! **A realized surface cache's bound survives its truth** — on both roads that realize one: the push
//! door's derivation from a world name or statement, and the funnel's replay of a chain the door
//! cannot carry to the rationals (a turn off the quarters).

use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};
use nacre_math::{Point3, Vector3};
use nacre_ops::{OpOutput, Operation, apply, audit_surface_bound};
use nacre_store::Handle;
use nacre_topo::{CacheStanding, Model, Solid, Surface};

fn turned(m: &mut Model, solid: Handle<Solid>, axis: Axis, deg: i128) -> Handle<Solid> {
    let isometry = Isometry::rotation(Rotation {
        axis,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(deg)).expect("a whole-degree angle"),
    });
    match apply(m, &Operation::Transform { solid, isometry }) {
        Ok(OpOutput::Transform { solid }) => solid,
        other => panic!("transform: {other:?}"),
    }
}

/// Every realized surface of `solid`'s faces held to its truth: `(planes, cylinders)` held, and of
/// those, how many have no world statement — the ones only the funnel realizes.
fn hold(m: &Model, solid: Handle<Solid>) -> [usize; 4] {
    let mut held = [0; 4];
    let mut seen = std::collections::HashSet::new();
    for f in m.reachable_from(&[solid]).faces {
        let h = m.face(f).surface;
        if !seen.insert(h) || m.surface_cache_standing(h) != CacheStanding::Realized {
            continue;
        }
        assert_eq!(
            audit_surface_bound(m, h),
            Some(true),
            "surface {} {:?}: its bound does not cover its truth",
            h.index(),
            m.surface(h)
        );
        let (kind, unstated) = match m.surface(h) {
            Surface::Plane { .. } => (0, m.world_plane_name(h).is_err()),
            Surface::Cylinder { .. } => (1, m.world_cylinder_def(h).is_err()),
        };
        held[kind] += 1;
        held[2 + kind] += usize::from(unstated);
    }
    held
}

#[test]
fn a_realized_surface_bound_covers_its_truth_on_both_roads() {
    let mut m = Model::new();
    let block = nacre_ops::fixtures::cuboid(&mut m, [0.1, -0.3, 0.7], [1.3, 2.9, 1.9]);
    let rod = nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array([0.25, 0.5, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        // Its `f64` sits 0.86 of its bound (`|r|·2⁻⁵³`) from the truth, so a bound half as wide
        // is caught; 0.3's sits within a third of it.
        0.28,
        2.5,
    )
    .solid;
    let [planes, cylinders, ..] = hold(&m, block);
    assert_eq!((planes, cylinders), (6, 0), "the stated block");
    let [planes, cylinders, ..] = hold(&m, rod);
    assert_eq!((planes, cylinders), (2, 1), "the stated rod");
    // A seam off the coordinate axes: `0.6` and `0.8` have no exact `f64`, so the `ref_dir`'s bound
    // is asked on the door's road too.
    let seamed = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([3.0, 0.5, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.6, 0.8, 0.0]),
        0.5,
        2.0,
    )
    .solid;
    let [planes, cylinders, _, unstated] = hold(&m, seamed);
    assert_eq!(
        (planes, cylinders, unstated),
        (2, 1, 0),
        "the stated rod with its seam off the axes"
    );

    // Off the quarters, so no world name or statement: the funnel realizes these.
    let block = turned(&mut m, block, Axis::Z, 30);
    let block = turned(&mut m, block, Axis::X, 37);
    // About its own axis first, so its `ref_dir` leaves the coordinate axes and its bound is asked.
    let rod = turned(&mut m, rod, Axis::Z, 30);
    let rod = turned(&mut m, rod, Axis::X, 30);
    let [planes, _, unnamed, _] = hold(&m, block);
    assert!(
        planes == 6 && unnamed > 0,
        "the turned block: {planes} held, {unnamed} without a world name"
    );
    let [_, cylinders, _, unstated] = hold(&m, rod);
    assert!(
        cylinders == 1 && unstated == 1,
        "the turned rod: {cylinders} held, {unstated} without a world statement"
    );
}
