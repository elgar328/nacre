use super::*;
use nacre_math::Vector3;

/// A 2-cube centred on the origin, turned 15° about y (its planes leave the rational world, so a
/// face's sketch lives in the plane's own frame), then mirrored in x or not — and the face that was
/// `x = +1`, found by its outward normal after the turn (and the mirror).
fn turned_cube_face(
    mirror: bool,
) -> (
    nacre_topo::Model,
    nacre_store::Handle<nacre_topo::Solid>,
    nacre_store::Handle<nacre_topo::Face>,
) {
    use crate::{OpOutput, Operation, SketchFrame, apply};
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    use nacre_topo::Model;

    let mut m = Model::new();
    let frame = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { solid, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile: square(-1.0, 1.0),
            dist: 2.0,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let OpOutput::Transform { solid } = apply(
        &mut m,
        &Operation::Transform {
            solid,
            isometry: Isometry::translation([
                Rat::from_int(0),
                Rat::from_int(0),
                Rat::from_int(-1),
            ]),
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let OpOutput::Transform { mut solid } = apply(
        &mut m,
        &Operation::Transform {
            solid,
            isometry: Isometry::rotation(Rotation {
                axis: Axis::Y,
                pivot: [Rat::from_int(0); 3],
                angle: Angle::from_deg(Rat::from_int(15)).unwrap(),
            }),
        },
    )
    .unwrap() else {
        unreachable!()
    };
    if mirror {
        let OpOutput::Mirror { solid: mirrored } = apply(
            &mut m,
            &Operation::Mirror {
                solid,
                axis: Axis::X,
                offset: Rat::from_int(0),
            },
        )
        .unwrap() else {
            unreachable!()
        };
        solid = mirrored;
    }
    let (s15, c15) = 15f64.to_radians().sin_cos();
    let n = [if mirror { -c15 } else { c15 }, 0.0, -s15];
    let shell = m.solid(solid).outer;
    let face = *m
        .shell(shell)
        .faces
        .iter()
        .find(|&&fh| {
            let f = m.face(fh);
            let Some(pl) = m.surface_cache(f.surface).plane() else {
                return false;
            };
            let out = pl.normal() * f64::from(f.orientation.sign());
            (0..3).all(|k| (out.as_array()[k] - n[k]).abs() < 1e-9)
        })
        .expect("the turned +x face");
    (m, solid, face)
}

/// The square `[lo, hi]²` as a profile.
fn square(lo: f64, hi: f64) -> crate::Profile2d {
    let p2 = |x: f64, y: f64| nacre_math::Point2::from_array([x, y]);
    crate::from_rings(vec![vec![p2(lo, lo), p2(hi, lo), p2(hi, hi), p2(lo, hi)]])
        .unwrap()
        .remove(0)
}

/// **A pad on a mirrored solid's tilted face stands up, and a pocket goes down.** The face's sketch
/// frame is carried by a motion chain with a reflection in it, and the exact winding read on the
/// profile's 2-D coordinates is the *opposite* sense once the chain has carried the ring into the
/// world — so [`SweptRat::winding`] folds the chain's parity in. Without that the prism would go up
/// inside-out (rotate, mirror, pad; the f64 cross-check in `oriented_ring` would fire). The control
/// is the same solid without the mirror. Volumes are the oracle: a 2-cube plus a 1×1×1 pad, minus a
/// 1×1×½ pocket.
#[test]
fn a_pad_on_a_mirrored_tilted_face_stands_up() {
    let volume = |m: &nacre_topo::Model, s| nacre_props::mass_props(m, s).unwrap().volume;
    for mirror in [false, true] {
        for (pocket, want) in [(false, 9.0), (true, 7.5)] {
            let (mut m, _, face) = turned_cube_face(mirror);
            let profile = square(-0.5, 0.5);
            let out = if pocket {
                crate::fixtures::pocket(&mut m, face, profile, 0.5)
            } else {
                crate::fixtures::pad(&mut m, face, profile, 1.0)
            };
            let solid = out
                .unwrap_or_else(|e| panic!("mirror {mirror} pocket {pocket}: {e:?}"))
                .solid();
            assert!(
                nacre_validate::validate(&m).is_empty(),
                "mirror {mirror} pocket {pocket}: {:?}",
                nacre_validate::validate(&m)
            );
            let v = volume(&m, solid);
            assert!(
                (v - want).abs() < 1e-9,
                "mirror {mirror} pocket {pocket}: {v} vs {want}"
            );
        }
    }
}

/// **A circle swept on a mirrored solid's tilted face stands up too.** The same frame as
/// [`a_pad_on_a_mirrored_tilted_face_stands_up`], a disk of radius ½ swept 1 on it. A circle's
/// ring has one vertex, so its direction is its arc's turn, not a vertex order — and the arc's
/// `ccw` must be read in the world as the winding is ([`Seg3::Arc`]). The control is the unmirrored
/// face; the oracle is `validate` and the volume π/4.
#[test]
fn a_circle_on_a_mirrored_tilted_face_stands_up() {
    use crate::{OpOutput, Operation, apply};
    for mirror in [false, true] {
        let (mut m, _, face) = turned_cube_face(mirror);
        let frame = crate::face_sketch_frame(&m, face).expect("the face's frame");
        let profile = crate::from_paths(vec![
            crate::Ring2d::circle(nacre_math::Point2::from_array([0.0, 0.0]), 0.5)
                .expect("a circle"),
        ])
        .expect("a disk")
        .remove(0);
        let OpOutput::Extrude { solid, .. } = apply(
            &mut m,
            &Operation::Extrude {
                frame,
                profile,
                dist: 1.0,
            },
        )
        .unwrap_or_else(|e| panic!("mirror {mirror}: {e:?}")) else {
            unreachable!()
        };
        let vs = nacre_validate::validate(&m);
        assert!(vs.is_empty(), "mirror {mirror}: {vs:?}");
        let v = nacre_props::mass_props(&m, solid).unwrap().volume;
        let want = std::f64::consts::PI / 4.0;
        assert!((v - want).abs() < 1e-9, "mirror {mirror}: {v} vs {want}");
    }
}

fn rotated(deg: f64) -> SketchPlane {
    let (s, c) = deg.to_radians().sin_cos();
    SketchPlane::from_axes(
        Point3::origin(),
        Vector3::from_array([c, s, 0.0]),
        Vector3::from_array([-s, c, 0.0]),
    )
}

/// The axes a sketch plane actually gets in the common cases are `{0, ±1}`, which
/// are exact decimals and exactly orthonormal — so those frames lift.
#[test]
fn axis_aligned_frames_lift_and_rotated_ones_decline() {
    assert!(SketchPlane::world_xy().exact().is_some());
    for n in [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]] {
        let p = SketchPlane::from_origin_normal(
            Point3::from_array([2.5, -1.25, 0.0]),
            Vector3::from_array(n),
        )
        .unwrap();
        assert!(p.exact().is_some(), "axis-aligned normal {n:?}");
    }
    // Not a tolerance question: `cos 45°` is irrational, so its decimal is not a
    // unit vector and no amount of precision would make it one.
    for deg in [45.0, 30.0, 1.0, 0.1] {
        assert!(rotated(deg).exact().is_none(), "{deg}°");
    }
    // **And a quarter turn built through f64 trig declines too**, which is worth knowing rather
    // than assuming otherwise: `(90°).to_radians().sin_cos()` gives `cos = 6.1e-17`, not `0`, so
    // the axes are not orthonormal and there is nothing here to recover — the exactness is lost
    // before this module sees the frame. The kernel's exact quarter turns come from `Angle`
    // (Niven), not from `f64::cos`.
    for deg in [90.0, 180.0, 270.0] {
        assert!(rotated(deg).exact().is_none(), "{deg}° through f64 trig");
    }
    // Spelled exactly, the same rotation lifts.
    assert!(rotated(0.0).exact().is_some());
    assert!(
        SketchPlane::from_axes(
            Point3::origin(),
            Vector3::from_array([0.0, 1.0, 0.0]),
            Vector3::from_array([-1.0, 0.0, 0.0]),
        )
        .exact()
        .is_some(),
        "a quarter turn written down rather than computed"
    );
}

/// A lifted frame's normal is *exactly* unit, which is the property the sweep needs:
/// `normal · dist` has length `dist` with no residue to accumulate.
#[test]
fn a_lifted_frames_normal_is_exactly_unit() {
    let f = SketchPlane::world_xy().exact().unwrap();
    let n = f.normal().unwrap();
    assert_eq!(n, [Rat::from_int(0), Rat::from_int(0), Rat::from_int(1)]);
    assert_eq!(nacre_exact::dot_rat(&n, &n).unwrap(), Rat::from_int(1));
    assert_eq!(
        f.sweep(Rat::new(77, 10).unwrap()).unwrap()[2],
        Rat::new(77, 10).unwrap()
    );
}

/// **The proposition this module exists for.** One sweep of `7.7`, and two sweeps
/// of `1.1` and `6.6`, must put the top ring on the same points — as rationals and,
/// after realization, in the same f64 bits.
#[test]
fn a_split_sweep_lands_on_the_same_points_as_the_whole_one() {
    let f = SketchPlane::world_xy().exact().unwrap();
    let d = |x: f64| Rat::from_decimal(x).unwrap();
    let ring: Vec<[NumDef; 3]> = [
        [d(0.0), d(0.0)],
        [d(3.3), d(0.0)],
        [d(3.3), d(2.2)],
        [d(0.0), d(2.2)],
    ]
    .iter()
    .map(|p| f.place(&[p[0].into(), p[1].into()]))
    .collect();
    let swept = |base: &[[NumDef; 3]], dist: f64| -> Vec<[NumDef; 3]> {
        let sweep = f.sweep(d(dist)).unwrap();
        base.iter().map(|b| moved(b, &sweep)).collect()
    };
    let in_rat = |ring: &[[NumDef; 3]]| -> Vec<[Rat; 3]> {
        ring.iter()
            .map(|p| narrow3(p).expect("a rational point"))
            .collect()
    };

    let whole = swept(&ring, 7.7);
    let split = swept(&swept(&ring, 1.1), 6.6);

    assert_eq!(in_rat(&whole), in_rat(&split), "exact");
    assert_eq!(stated_f64(&whole), stated_f64(&split), "realized");
    assert_eq!(stated_f64(&whole).unwrap()[0][2], 7.7);

    // Plain f64 arithmetic does not agree with itself.
    assert_ne!(0.0 + 1.1 + 6.6, 0.0 + 7.7);
}

/// The escape hatch has to actually escape: a frame that cannot be lifted returns
/// `None` at the entry point, not a wrong answer further in.
#[test]
fn a_frame_that_cannot_be_lifted_declines_before_any_arithmetic() {
    assert!(rotated(45.0).exact().is_none());
    // (A distance or a profile coordinate outside the decimal window does not reach this module:
    // the operation's door and `Profile2d`'s constructor name them.)
    // Placement arithmetic that overflows i128 declines: two in-window factors (10^37 each) whose product (10^74) has no exact form to keep.
    let huge = Rat::from_decimal(1e37).unwrap();
    let stretched = RatFrame {
        origin: [Rat::from_int(0); 3],
        x: [huge, Rat::from_int(0), Rat::from_int(0)],
        y: [Rat::from_int(0), huge, Rat::from_int(0)],
        parity: 1,
    };
    assert!(stretched.ring(&[[huge, huge]]).is_none());
    // The point is still placed — as a rational wider than `Rat`, which a wall then declines.
    let wide = stretched.place(&[huge.into(), huge.into()]);
    assert!(narrow3(&wide).is_none());
    assert!(wide.iter().all(|x| x.as_rat().is_some()));
}
