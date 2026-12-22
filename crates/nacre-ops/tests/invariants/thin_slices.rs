//! Pieces thinner than a chord sags: where an arc and its one chord have another edge, a corner or
//! a hole between them, and where two faces hold the same samples. No curve of two cylinders here.

use crate::fixtures::{drawn, volume, xf};
use nacre_exact::{Axis, Isometry, Rat};
use nacre_math::{Point2, Point3, Vector3};
use nacre_ops::fixtures::{cuboid, cylinder_with_seam};
use nacre_ops::{
    BoolKind, Edge2d, OpOutput, Operation, Ring2d, SketchFrame, apply, boolean, from_paths,
};
use nacre_store::Handle;
use nacre_tess::{TessConfig, drawing_faults, tessellate};
use nacre_topo::{Model, Solid};

/// A rod about `+z` from `z0`, its seam at `seam`.
fn rod(m: &mut Model, seam: [f64; 2], r: f64, z0: f64, h: f64) -> Handle<Solid> {
    cylinder_with_seam(
        m,
        Point3::from_array([0.0, 0.0, z0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([seam[0], seam[1], 0.0]),
        r,
        h,
    )
    .solid
}

/// The polygon `pts` of the world sketch on `axis`, swept `dist` and moved by `by`. The sketch on
/// `Y` reads its points as `(z, x)`.
fn prism(m: &mut Model, axis: Axis, pts: &[[f64; 2]], dist: f64, by: [i128; 3]) -> Handle<Solid> {
    let short = |x: f64| (x * 1e12).round() / 1e12;
    let ring = pts.iter().map(|p| Point2::from_array(p.map(short)));
    let ring = Ring2d::polygon_decimal(ring.collect()).expect("a ring");
    swept(m, axis, ring, dist, by)
}

/// The region inside `ring` of the world sketch on `axis`, swept `dist` and moved by `by`.
fn swept(m: &mut Model, axis: Axis, ring: Ring2d, dist: f64, by: [i128; 3]) -> Handle<Solid> {
    let profile = from_paths(vec![ring]).expect("a profile").remove(0);
    let frame = SketchFrame::world(m, axis);
    let sweep = Operation::Extrude {
        frame,
        profile,
        dist,
    };
    let OpOutput::Extrude { solid, .. } = apply(m, &sweep).expect("a prism") else {
        unreachable!()
    };
    xf(m, solid, Isometry::translation(by.map(Rat::from_int)))
}

/// `a` and `b` combined, and the result drawn: no leak, no triangle facing in, no edge or facet
/// past the budget, its volume the solids' up to the chords.
fn combined(name: &str, m: &mut Model, kind: BoolKind, a: Handle<Solid>, b: Handle<Solid>) {
    let solids = boolean(m, kind, a, b).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(!solids.is_empty(), "{name}: nothing is left");
    let volume = solids.iter().map(|&s| volume(m, s)).sum();
    drawn(&name, m, &solids, volume);
}

const OFF_THE_SLICE: [[f64; 2]; 2] = [[-1.0, 0.0], [57.0, 1.0]];

/// **A segment between two samples is one face's.** A lens two steep planes slice off a rod: every
/// sample of an arc between two of its faces is held by the plane and by the lateral, and each can
/// lay the diagonal joining two of them.
#[test]
fn a_lens_between_two_steep_planes_does_not_leak() {
    for seam in OFF_THE_SLICE {
        for d in [1e-2, 3e-4, 1e-5] {
            for slope in [1.0, 100.0, 1e4] {
                let mut m = Model::new();
                let far = d + 0.01;
                let h = far * slope;
                let half = f64::ceil(h + 1.0);
                let r = rod(&mut m, seam, 2.0, -half, 2.0 * half);
                let wedge = [[0.0, 2.0 - d], [-h, 2.0 - d + far], [h, 2.0 - d + far]];
                let w = prism(&mut m, Axis::Y, &wedge, 6.0, [0, -3, 0]);
                let name = format!("lens {d:e} deep, slope {slope:e}, seam {seam:?}");
                combined(&name, &mut m, BoolKind::Common, r, w);
            }
        }
    }
}

/// The same beside a rod's end: an ellipse and a circle over the lateral between them.
#[test]
fn a_chip_off_a_rods_end_does_not_leak() {
    for seam in OFF_THE_SLICE {
        for d in [1e-2, 1e-4, 1e-8] {
            for slope in [0.01, 10.0, 1e3] {
                let mut m = Model::new();
                let far = d + 0.01;
                let h = far * slope;
                let half = f64::ceil(h + 1.0);
                let r = rod(&mut m, seam, 2.0, -half, half);
                let (x0, x1) = (2.0 - d, 2.0 - d + far);
                let w = [[0.0, x0], [-h, x1], [1.0, x1], [1.0, x0]];
                let w = prism(&mut m, Axis::Y, &w, 6.0, [0, -3, 0]);
                let name = format!("chip {d:e} deep, slope {slope}, seam {seam:?}");
                combined(&name, &mut m, BoolKind::Common, r, w);
            }
        }
    }
}

/// **An arc under one step beside its own chord.** A box shaves a sliver off a rod: its caps are
/// bounded by one arc and one line between the same two corners, a ring of two sides unless the arc
/// has a sample of its own.
#[test]
fn a_sliver_shaved_along_a_rod_is_drawn() {
    for seam in OFF_THE_SLICE {
        for k in [1e2, 1e4, 1e6, 1e9] {
            let mut m = Model::new();
            let r = rod(&mut m, seam, 2.0, 0.0, 3.0);
            let b = cuboid(&mut m, [2.0 - 1.0 / k, -3.0, -1.0], [4.0, 3.0, 5.0]);
            let name = format!("sliver 1/{k:e}, seam {seam:?}");
            combined(&name, &mut m, BoolKind::Common, r, b);
        }
    }
}

/// **A closed rim in a loop with straight edges is cut where it crosses them, on either side of its
/// vertex.** A wedge whose tip stands at a disk's seam: the disk's rim is one closed edge between
/// the wedge's two sides, and one side leaves it nearly along its tangent — so its first chord
/// crosses that side, or, in the mirror image, its last.
#[test]
fn a_wedge_at_a_rims_vertex_is_drawn_as_its_mirror_image_is() {
    for side in [1.0, -1.0] {
        for (x, y) in [(4.9995, 0.05), (4.99, 0.1)] {
            let mut m = Model::new();
            let disk = rod(&mut m, [1.0, 0.0], 5.0, 0.0, 4.0);
            let tip = [[5.0, 0.0], [x, side * y], [3.0, 0.0]];
            let w = prism(&mut m, Axis::Z, &tip, 6.0, [0, 0, 1]);
            let name = format!("wedge by ({x}, {y}), side {side}");
            combined(&name, &mut m, BoolKind::Fuse, disk, w);
        }
    }
}

/// **A corner between an arc and its chord.** Two flat sides cut a chip off a disk of radius 2 and
/// meet nearer the arc than its one chord is: drawn over that chord, the chip's cap is a triangle
/// turned over. The sides pass through `2·(a/c, b/c)` for two Pythagorean triples, points of the
/// rim, and the corner stands the named share of the arc's sagitta inside it.
#[test]
fn a_corner_between_an_arc_and_its_chord_does_not_turn_the_face_over() {
    let rat = |n: i128, d: i128| Rat::new(n, d).expect("a rational");
    /// The arc's width in degrees, the share, the two triples, the corner in ten-millionths.
    type Chip = (f64, f64, [[i128; 3]; 2], [i128; 2]);
    let near: [Chip; 6] = [
        (
            1.528,
            0.3,
            [[72, 65, 97], [21, 20, 29]],
            [14664972, 13598429],
        ),
        (
            1.528,
            0.9,
            [[72, 65, 97], [21, 20, 29]],
            [14664190, 13597704],
        ),
        (
            1.381,
            0.6,
            [[56, 33, 65], [45, 28, 53]],
            [17106447, 10360243],
        ),
        (
            1.381,
            0.6,
            [[28, 45, 53], [33, 56, 65]],
            [10360243, 17106447],
        ),
        (
            0.932,
            0.3,
            [[77, 36, 85], [80, 39, 89]],
            [18048005, 8617516],
        ),
        (
            0.932,
            0.9,
            [[39, 80, 89], [36, 77, 85]],
            [8617345, 18047647],
        ),
    ];
    for (width, share, triples, corner) in near {
        for seam in [[-1.0, 0.0], [1.0, 0.0], [57.0, 1.0]] {
            let mut m = Model::new();
            let disk = rod(&mut m, seam, 2.0, 0.0, 2.0);
            let t = corner.map(|x| rat(x, 10_000_000));
            // As far past the rim's point as the corner is before it.
            let [a, b] = triples.map(|[x, y, c]| {
                let past = |on: i128, t: Rat| rat(4 * on, c).checked_sub(t).expect("in range");
                [past(x, t[0]), past(y, t[1])]
            });
            let three = Rat::from_int(3);
            let ring = vec![t, a, [three, a[1]], [three, three], [b[0], three], b];
            let ring = Ring2d::new(ring, vec![Edge2d::Line; 6]).expect("a ring");
            let w = swept(&mut m, Axis::Z, ring, 6.0, [0, 0, -1]);
            let name = format!("{width}° wide, corner at {share} of the sagitta, seam {seam:?}");
            combined(&name, &mut m, BoolKind::Common, disk, w);
        }
    }
}

/// **A hole wholly between a rim's arc and its chord**: a square one, `1e-5` to `1e-4` from the rim,
/// smaller than the chord's sagitta of `3e-4`. No chord crosses it, and it is outside the polygon.
#[test]
fn a_hole_between_a_rims_arc_and_its_chord_is_drawn_inside() {
    for deg in [0.3f64, 1.0, 1.7] {
        for (size, off) in [(1e-5, 5e-5), (2e-5, 1e-4), (1e-6, 1e-5)] {
            let mut m = Model::new();
            let disk = rod(&mut m, [-1.0, 0.0], 2.0, 0.0, 4.0);
            let short = |x: f64| (x * 1e9).round() / 1e9;
            let (sin, cos) = deg.to_radians().sin_cos();
            let (x, y) = ((2.0 - off) * cos, (2.0 - off) * sin);
            let b = cuboid(
                &mut m,
                [short(x - size), short(y - size), -1.0],
                [short(x + size), short(y + size), 5.0],
            );
            let name = format!("hole of {size:e}, {off:e} inside the rim at {deg}°");
            combined(&name, &mut m, BoolKind::Cut, disk, b);
        }
    }
}

/// **With no budget asked, a mesh still follows its surfaces**: rods cut by a slanted plane, drawn
/// with neither budget, have no leak and no triangle facing in — what is not drawn so is refused.
/// An eighth of a turn, no more than a chord of the coarsest circle, is as far as a facet leans.
#[test]
fn with_no_budget_no_triangle_faces_in() {
    let cfg = TessConfig {
        tol: f64::NAN,
        max_angle_deg: f64::NAN,
    };
    let (mut right, mut refused) = (0, 0);
    for seam in [[1.0, 0.0], [57.0, 1.0]] {
        for slope in [0.05, 1.0, 10.0] {
            for x in [-3.0, 0.0, 1.0, 1.9] {
                for kind in [BoolKind::Common, BoolKind::Cut] {
                    let mut m = Model::new();
                    let r = rod(&mut m, seam, 2.0, -30.0, 60.0);
                    let far = x + 8.0;
                    let w = [[0.0, x], [8.0 * slope, far], [-40.0, far], [-40.0, x]];
                    let w = prism(&mut m, Axis::Y, &w, 6.0, [0, -3, 0]);
                    let Ok(solids) = boolean(&mut m, kind, r, w) else {
                        continue;
                    };
                    if solids.is_empty() {
                        continue;
                    }
                    let Ok(t) = tessellate(&m, &cfg) else {
                        refused += 1;
                        continue;
                    };
                    let faults = drawing_faults(&m, &t, &cfg);
                    let name = format!("seam {seam:?}, slope {slope}, x {x}, {kind:?}");
                    assert!(faults.is_empty(), "{name}: {faults:?}");
                    right += 1;
                }
            }
        }
    }
    assert!(right > 10 * refused, "{right} drawn, {refused} refused");
}
