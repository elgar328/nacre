//! Do two lateral faces share a point, and what the boolean builds where they do not.

use super::*;
use crate::arrangement::pair_contact::{LateralFace, faces_share_a_point, lateral_faces_of};
use crate::combinatorics::{ChartPoint, LateralLoop, OnLateral, StatedPoint, loop_parity};
use crate::fixtures::{cuboid, cylinder, cylinder_with_seam, windowed_boss};
use nacre_exact::Rat;
use nacre_exact::cylinder_pair::{Frame, PairMeet, plane_cylinder_pair};
use nacre_exact::quad::{CylinderMeet, QuadVal, plane_plane_cylinder};
use nacre_geom::intersect::RingSide;
use nacre_topo::CylinderRat;
use std::f64::consts::PI;

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];
const TILTED: [f64; 3] = [0.96, 0.0, 0.28];

fn pin(m: &mut Model, base: [f64; 3], dir: [f64; 3], r: f64, h: f64) -> Handle<Solid> {
    cylinder(m, Point3::from_array(base), Vector3::from_array(dir), r, h).solid
}

fn pin_seamed(
    m: &mut Model,
    base: [f64; 3],
    dir: [f64; 3],
    seam: [f64; 3],
    r: f64,
    h: f64,
) -> Handle<Solid> {
    cylinder_with_seam(
        m,
        Point3::from_array(base),
        Vector3::from_array(dir),
        Vector3::from_array(seam),
        r,
        h,
    )
    .solid
}

fn one(m: &mut Model, kind: BoolKind, a: Handle<Solid>, b: Handle<Solid>) -> Handle<Solid> {
    let out = boolean(m, kind, a, b).expect("the fixture builds");
    assert_eq!(out.len(), 1, "the fixture is one body");
    out[0]
}

/// The boss `r = 1` about `z`, `z ∈ [0, 4]`, seam `seam`, less the boxes.
fn boss_less(m: &mut Model, seam: [f64; 3], boxes: &[[[f64; 3]; 2]]) -> Handle<Solid> {
    let mut b = pin_seamed(m, [0.0; 3], Z, seam, 1.0, 4.0);
    for &[min, max] in boxes {
        let c = cuboid(m, min, max);
        b = one(m, BoolKind::Cut, b, c);
    }
    b
}

/// The polygon `(z, x)` extruded along `y` from `y0` over `dist`.
pub(super) fn zx_prism<const N: usize>(
    m: &mut Model,
    y0: f64,
    dist: f64,
    pts: [[f64; 2]; N],
) -> Handle<Solid> {
    let plane = crate::SketchPlane::from_axes(
        Point3::from_array([0.0, y0, 0.0]),
        Vector3::from_array(Z),
        Vector3::from_array(X),
    );
    let Ok(crate::OpOutput::DatumPlane { frame, .. }) = crate::apply(
        m,
        &crate::Operation::DatumPlane {
            def: crate::DatumDef::Stated(plane),
        },
    ) else {
        panic!("the plane is stated")
    };
    let pts = pts.map(nacre_math::Point2::from_array).to_vec();
    let profile = crate::Profile2d::polygon(pts).expect("a polygon");
    let Ok(crate::OpOutput::Extrude { solid, .. }) = crate::apply(
        m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist,
        },
    ) else {
        panic!("the prism extrudes")
    };
    solid
}

const RIGHT_WINDOW: [[f64; 3]; 2] = [[0.5, -0.6, 1.5], [2.0, 0.6, 2.5]];
const LEFT_WINDOW: [[f64; 3]; 2] = [[-2.0, -0.6, 1.5], [-0.5, 0.6, 2.5]];
const SLOT: [[f64; 3]; 2] = [[-2.0, -0.6, 1.5], [2.0, 0.6, 2.5]];

/// Two solids' cylinder classes and lateral faces, read as [`super::pair_contact`] reads them,
/// with no gate asked first.
struct Laterals {
    setup: PlaneSetup,
    cyls: Vec<WorkingCyl>,
}

impl Laterals {
    fn of(m: &Model, a: Handle<Solid>, b: Handle<Solid>) -> Laterals {
        let (setup, surfs) = plane_index_setup_inner(m, a, b).expect("setup");
        let defs: Vec<CylinderRat> = surfs
            .iter()
            .map(|&s| m.world_cylinder_rat(s).expect("a world cylinder"))
            .collect();
        Laterals {
            setup,
            cyls: crate::tests::hand_stated_cyls(&defs),
        }
    }

    /// The same with the gate's own class table, and the pairs its footprints leave to the curve.
    fn gated(m: &Model, a: Handle<Solid>, b: Handle<Solid>) -> (Laterals, usize) {
        let (setup, surfs) = plane_index_setup_inner(m, a, b).expect("setup");
        let paid = PaidVertices::of(m, &[a, b], crate::realize::paid_point_cache);
        let (cyls, _, pairs) = cylinder_gate(
            m,
            &surfs,
            &setup.planes,
            &setup.plane_ix,
            setup.n_a,
            &Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points),
            &paid,
        )
        .expect("the gate passes");
        (Laterals { setup, cyls }, pairs.len())
    }

    fn jd(&self) -> Judge<'_, WorkingPlane> {
        Judge::new(&self.setup.geom, self.setup.standard, &self.setup.notes)
    }

    fn faces(&self, m: &Model) -> Vec<(SolidSide, LateralFace<'_>)> {
        (0..self.cyls.len())
            .flat_map(|k| {
                lateral_faces_of(m, &self.setup, &self.jd(), &self.cyls, k).expect("read")
            })
            .collect()
    }

    /// Every pair of lateral faces of different solids on different cylinders, asked in both
    /// orders — which answer alike.
    fn answers(&self, m: &Model) -> Vec<Result<bool, RejectReason>> {
        let faces = self.faces(m);
        let mut out = Vec::new();
        for (sa, a) in &faces {
            for (sb, b) in &faces {
                if *sa != SolidSide::A || *sb != SolidSide::B || a.def == b.def {
                    continue;
                }
                let ask = faces_share_a_point(&self.jd(), a, b);
                assert_eq!(
                    ask,
                    faces_share_a_point(&self.jd(), b, a),
                    "the other order"
                );
                out.push(ask);
            }
        }
        assert!(!out.is_empty(), "no pair was asked");
        out
    }
}

/// The one pair of laterals the two solids hold.
fn meet(m: &Model, a: Handle<Solid>, b: Handle<Solid>) -> Result<bool, RejectReason> {
    let answers = Laterals::of(m, a, b).answers(m);
    assert_eq!(answers.len(), 1, "one lateral each");
    answers[0]
}

/// **Two laterals whose footprints overlap and whose faces do not meet are built** — a boss with
/// windows, and a pin that stands in one, bites the material behind it, or runs through two. Every
/// row is every kind in both orders, against volumes in closed form.
///
/// The window `x ≥ 1/2, |y| ≤ 3/5` takes `0.48 + asin 0.6 − 0.6` of the disk, the slot through
/// both sides twice `0.48 + asin 0.6`.
#[test]
fn laterals_that_do_not_meet_are_built() {
    type Build = fn(&mut Model) -> (Handle<Solid>, Handle<Solid>);
    struct Row {
        name: &'static str,
        build: Build,
        /// `a`'s volume, `b`'s, and what they share.
        v: [f64; 3],
        /// Bodies of `a ∪ b`, `a − b`, `b − a`, `a ∩ b`.
        n: [usize; 4],
    }
    let whole = 4.0 * PI;
    let window = 0.48 + 0.6f64.asin() - 0.6;
    let slot = 2.0 * (0.48 + 0.6f64.asin());
    let rod = |r: f64, h: f64| PI * r * r * h;
    // The tube's wall past `x = 0.3` within `|y| ≤ 0.6`: outer edge the unit circle, inner the
    // larger of `0.3` and the bore's circle, which is past it for `|y| ≤ √0.27`.
    let tube_window = {
        let h = 0.27f64.sqrt();
        let bore = h * 0.3 + 0.36 * (h / 0.6).asin();
        0.48 + 0.6f64.asin() - bore - 2.0 * (0.6 - h) * 0.3
    };
    let apart = [2, 1, 1, 0];
    let bites = [1, 1, 1, 1];
    let web = [1, 1, 2, 1];
    let rows = [
        Row {
            name: "a pin ends in the window",
            build: |m| {
                (
                    windowed_boss(m, 0.6, -1.0),
                    pin(m, [0.7, 0.0, 2.0], X, 0.25, 2.3),
                )
            },
            v: [whole - window, rod(0.25, 2.3), 0.0],
            n: apart,
        },
        Row {
            name: "a pin through the window bites the back wall",
            build: |m| {
                (
                    windowed_boss(m, 0.6, -1.0),
                    pin(m, [0.2, 0.0, 2.0], X, 0.25, 2.8),
                )
            },
            v: [whole - window, rod(0.25, 2.8), rod(0.25, 0.3)],
            n: bites,
        },
        Row {
            name: "the same pin stated the other way round",
            build: |m| {
                let a = windowed_boss(m, 0.6, -1.0);
                (a, pin(m, [3.0, 0.0, 2.0], [-1.0, 0.0, 0.0], 0.25, 2.8))
            },
            v: [whole - window, rod(0.25, 2.8), rod(0.25, 0.3)],
            n: bites,
        },
        Row {
            name: "the seam in the window",
            build: |m| {
                (
                    windowed_boss(m, 0.6, 1.0),
                    pin(m, [0.2, 0.0, 2.0], X, 0.25, 2.8),
                )
            },
            v: [whole - window, rod(0.25, 2.8), rod(0.25, 0.3)],
            n: bites,
        },
        Row {
            name: "skew axes",
            build: |m| {
                (
                    windowed_boss(m, 0.6, -1.0),
                    pin(m, [0.2, 0.1, 2.0], X, 0.25, 2.8),
                )
            },
            v: [whole - window, rod(0.25, 2.8), rod(0.25, 0.3)],
            n: bites,
        },
        Row {
            name: "parallel axes, the pin standing in the window",
            build: |m| {
                (
                    windowed_boss(m, 0.6, -1.0),
                    pin(m, [0.9, 0.0, 1.7], Z, 0.25, 0.6),
                )
            },
            v: [whole - window, rod(0.25, 0.6), 0.0],
            n: apart,
        },
        Row {
            name: "a pin through two windows",
            build: |m| {
                let a = boss_less(m, Y, &[RIGHT_WINDOW, LEFT_WINDOW]);
                (a, pin(m, [-3.0, 0.0, 2.0], X, 0.25, 6.0))
            },
            v: [whole - 2.0 * window, rod(0.25, 6.0), rod(0.25, 1.0)],
            n: web,
        },
        Row {
            name: "a tilted pin through a slot",
            build: |m| {
                let a = boss_less(m, Y, &[SLOT]);
                (a, pin(m, [-1.488, 0.0, 1.566], TILTED, 0.05, 3.1))
            },
            v: [whole - slot, rod(0.05, 3.1), 0.0],
            n: apart,
        },
        Row {
            name: "a tilted pin through two windows",
            build: |m| {
                let a = boss_less(m, Y, &[RIGHT_WINDOW, LEFT_WINDOW]);
                (a, pin(m, [-1.488, 0.0, 1.566], TILTED, 0.05, 3.1))
            },
            v: [whole - 2.0 * window, rod(0.05, 3.1), rod(0.05, 1.0 / 0.96)],
            n: web,
        },
        Row {
            name: "a tube's window",
            build: |m| {
                let b = pin_seamed(m, [0.0; 3], Z, [-1.0, 0.0, 0.0], 1.0, 4.0);
                let bore = pin(m, [0.0, 0.0, -1.0], Z, 0.6, 6.0);
                let tube = one(m, BoolKind::Cut, b, bore);
                let w = cuboid(m, [0.3, -0.6, 1.5], [2.0, 0.6, 2.5]);
                let a = one(m, BoolKind::Cut, tube, w);
                (a, pin(m, [-0.2, 0.0, 2.0], X, 0.25, 3.2))
            },
            v: [PI * 0.64 * 4.0 - tube_window, rod(0.25, 3.2), 0.0],
            n: apart,
        },
    ];
    for Row { name, build, v, n } in rows {
        assert_builds(name, &build, v, n);
    }
}

/// The two solids of a layout, in the order the row states them.
type Operands = (Handle<Solid>, Handle<Solid>);

/// Every kind in both orders builds, at the volumes and the bodies stated, past a gate whose
/// footprints leave the pair of side faces to the curve: `v` is `a`'s volume, `b`'s and what they
/// share, `n` the bodies of `a ∪ b`, `a − b`, `b − a`, `a ∩ b`.
fn assert_builds(
    name: &str,
    build: &dyn Fn(&mut Model) -> Operands,
    [va, vb, both]: [f64; 3],
    n: [usize; 4],
) {
    for (kind, swap, vol, bodies) in [
        (BoolKind::Fuse, false, va + vb - both, n[0]),
        (BoolKind::Fuse, true, va + vb - both, n[0]),
        (BoolKind::Cut, false, va - both, n[1]),
        (BoolKind::Cut, true, vb - both, n[2]),
        (BoolKind::Common, false, both, n[3]),
        (BoolKind::Common, true, both, n[3]),
    ] {
        let mut m = Model::new();
        let (a, b) = build(&mut m);
        assert_ne!(
            Laterals::gated(&m, a, b).1,
            0,
            "{name}: the footprints part the pair"
        );
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let out = boolean(&mut m, kind, a, b)
            .unwrap_or_else(|e| panic!("{name}, {kind:?}, swap {swap}: {e:?}"));
        let got: f64 = out
            .iter()
            .map(|&s| nacre_props::mass_props(&m, s).expect("measured").volume)
            .sum();
        assert!(
            (got - vol).abs() < 1e-9,
            "{name}, {kind:?}, swap {swap}: {got} for {vol}"
        );
        assert_eq!(out.len(), bodies, "{name}, {kind:?}, swap {swap}");
        assert_eq!(nacre_validate::validate(&m), vec![], "{name}, {kind:?}");
    }
}

/// **A corner on one side face and on the other cylinder past its face** — a tooth
/// stands in the boss's notch with its corner `(4/5, 3/5, 2)` on the boss's surface past its face,
/// and the pin's side face runs through that corner. The two side faces do not meet, and both
/// cylinders name the corner.
#[test]
fn a_corner_on_both_cylinders_is_built() {
    // `∫₀ᵗ √(r² − u²) du`.
    let half = |r: f64, t: f64| (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0;
    let quarter = |t: f64| half(0.2, t);
    let notch = 2.0 * half(1.0, 0.8);
    for (y0, z0, ty, tz, bite) in [
        // `bite` is the pin's disk within the tooth's section.
        (
            0.48,
            1.84,
            [0.5, 0.6],
            [2.0, 2.3],
            quarter(0.12) - quarter(0.02) - 0.016,
        ),
        (
            0.44,
            1.88,
            [0.5, 0.6],
            [2.0, 2.3],
            quarter(0.16) - quarter(0.06) - 0.012,
        ),
        (
            0.4,
            2.0,
            [0.5, 0.6],
            [1.8, 2.0],
            quarter(0.2) - quarter(0.1),
        ),
        (
            0.48,
            1.84,
            [0.6, 0.65],
            [1.8, 2.0],
            quarter(0.17) - quarter(0.12) + 0.002,
        ),
    ] {
        let boss = 4.0 * PI - 4.0 * (notch - 0.32) - (notch - 0.16);
        let tooth = 0.6 * (ty[1] - ty[0]) * (tz[1] - tz[0]);
        let disk = PI * 0.04;
        assert_builds(
            &format!("pin at ({y0}, {z0}), tooth {ty:?} × {tz:?}"),
            &|m| {
                let right = [[0.2, -0.8, -1.0], [2.0, 0.8, 5.0]];
                let left = [[-2.0, -0.8, 1.5], [-0.1, 0.8, 2.5]];
                let a = boss_less(m, Y, &[right, left]);
                let t = cuboid(m, [0.05, ty[0], tz[0]], [0.8, ty[1], tz[1]]);
                let a = one(m, BoolKind::Fuse, a, t);
                (a, pin(m, [0.1, y0, z0], X, 0.2, 1.7))
            },
            [boss + tooth, disk * 1.7, disk * 0.1 + bite * 0.6],
            [1, 1, 1, 1],
        );
    }

    // The tooth's corner `(24/25, 7/25, 2.2)` inside the window, on the boss's cylinder, and on the
    // pin's side past the boss.
    let segment = 0.0625 * 0.6_f64.acos() - 0.03;
    let window = 0.48 + 0.6_f64.asin() - 0.6;
    assert_builds(
        "a tooth in the window",
        &|m| {
            let a = boss_less(m, [-1.0, 0.0, 0.0], &[RIGHT_WINDOW]);
            let t = cuboid(m, [0.5, -0.2, 1.7], [0.96, 0.28, 2.2]);
            let a = one(m, BoolKind::Fuse, a, t);
            (a, pin(m, [1.11, -0.1, 2.0], Y, 0.25, 0.6))
        },
        [
            4.0 * PI - window + 0.46 * 0.48 * 0.5,
            PI * 0.0625 * 0.6,
            0.38 * segment,
        ],
        [1, 1, 1, 1],
    );
}

/// **A line two cylinders' extensions share is refused by the pair's name** where the arrangement
/// meets it, though the side faces do not: an edge standing on a ruling of both.
#[test]
fn a_line_the_faces_do_not_share_is_refused_by_the_pairs_name() {
    type Build = fn(&mut Model) -> (Handle<Solid>, Handle<Solid>);
    let rows: [(&str, Build); 1] = [("an edge on a ruling of both", |m| {
        let window = [[0.45, -0.35, 1.5], [2.0, 0.75, 2.5]];
        let a = boss_less(m, [-1.0, 0.0, 0.0], &[window]);
        let b = pin_seamed(m, [0.5, 0.2, 1.7], Z, [0.0, -1.0, 0.0], 0.5, 0.6);
        [
            [[0.5, 0.3, 1.95], [1.5, 0.4, 2.1]],
            [[1.15, 0.25, 1.9], [1.7, 0.5, 3.3]],
            [[0.8, 0.1, 3.0], [1.6, 0.6, 3.4]],
        ]
        .into_iter()
        .fold((a, b), |(a, b), [min, max]| {
            let c = cuboid(m, min, max);
            (a, one(m, BoolKind::Fuse, b, c))
        })
    })];
    for (name, build) in rows {
        for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
            let mut m = Model::new();
            let (a, b) = build(&mut m);
            let (laterals, recorded) = Laterals::gated(&m, a, b);
            assert_eq!(recorded, 1, "{name}: the pairs recorded");
            assert_eq!(laterals.answers(&m), [Ok(false)], "{name}");
            let got = boolean(&mut m, kind, a, b);
            assert!(
                matches!(
                    got,
                    Err(BoolError::Rejected {
                        reason: RejectReason::CylinderPairContact,
                        ..
                    })
                ),
                "{name}, {kind:?}: {got:?}"
            );
        }
    }
}

/// **A recorded pair that cannot be read refuses the boolean.** The wall `x = 4/5` of the boss's
/// window holds a ruling of both cylinders whole, so the pair is unread; nothing after the question
/// would refuse it.
#[test]
fn an_unread_pair_refuses_the_boolean() {
    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
        for swap in [false, true] {
            let mut m = Model::new();
            let window = [[0.8, -2.0, 1.5], [2.0, 2.0, 2.5]];
            let a = boss_less(&mut m, [-1.0, 0.0, 0.0], &[window]);
            let whole = pin_seamed(&mut m, [0.5, 0.2, 1.7], Z, [0.0, -1.0, 0.0], 0.5, 0.6);
            let saw = cuboid(&mut m, [-1.0, -2.0, 0.0], [0.85, 2.0, 5.0]);
            let b = one(&mut m, BoolKind::Cut, whole, saw);
            let (laterals, recorded) = Laterals::gated(&m, a, b);
            assert_eq!(recorded, 1, "the pairs recorded");
            assert_eq!(
                laterals.answers(&m),
                [Err(RejectReason::CylinderPairContact)]
            );
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let got = boolean(&mut m, kind, a, b);
            assert!(
                matches!(
                    got,
                    Err(BoolError::Rejected {
                        reason: RejectReason::CylinderPairContact,
                        ..
                    })
                ),
                "{kind:?}, swap {swap}: {got:?}"
            );
        }
    }
}

/// **A pin that only touches a window's edges is answered as in a flat wall's window.** `r = 1/2`
/// touches the window's arcs from inside, at one point each, and those are all the two side faces
/// share. From `x0 = 0.7` the pin stands clear past the window's floor `x = 0.5`, so nothing is joined
/// and nothing is cut away; from `x0 = 0.2` it is let `0.3` into the floor, and the union is one body
/// that touches itself where the pin passes the window's edges — refused at such a point. The block
/// with the same window has no second cylinder and is refused for the same reason, at the window's
/// edge that holds the point.
#[test]
fn a_pin_that_touches_a_windows_edges_is_answered_as_in_a_flat_wall() {
    let r = 0.5;
    let volume = |m: &Model, s: Handle<Solid>| nacre_props::mass_props(m, s).expect("props").volume;
    for round in [true, false] {
        for x0 in [0.7, 0.2] {
            for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                for swap in [false, true] {
                    let name = format!("round {round}, x0 {x0}, {kind:?}, swap {swap}");
                    let mut m = Model::new();
                    let a = if round {
                        windowed_boss(&mut m, 0.6, -1.0)
                    } else {
                        let block = cuboid(&mut m, [-1.0, -1.0, 0.0], [0.8, 1.0, 4.0]);
                        let window = cuboid(&mut m, [0.5, -0.6, 1.5], [2.0, 0.6, 2.5]);
                        one(&mut m, BoolKind::Cut, block, window)
                    };
                    let b = pin(&mut m, [x0, 0.0, 2.0], X, r, 3.0 - x0);
                    if round {
                        assert_eq!(meet(&m, a, b), Ok(true), "{name}");
                    }
                    let (a, b) = if swap { (b, a) } else { (a, b) };
                    let whole = [a, b].map(|s| volume(&m, s));
                    let got = boolean(&mut m, kind, a, b);
                    if x0 == 0.2 && matches!(kind, BoolKind::Fuse) {
                        let Err(BoolError::Rejected {
                            reason: RejectReason::SelfTouchingResult,
                            at: Some(at),
                        }) = got
                        else {
                            panic!("{name}: {got:?}");
                        };
                        // The named point of the two cylinders' curve, or the flat window's edge.
                        let on: Vec<[f64; 3]> = match at {
                            crate::RejectWhere::Point(p) => vec![p.as_array()],
                            crate::RejectWhere::Segment(ends) => {
                                let mut ends = ends.map(|p| p.as_array());
                                ends.sort_by(|a, b| a[1].total_cmp(&b[1]));
                                ends.to_vec()
                            }
                        };
                        let z = on[0][2];
                        let want = if round {
                            vec![[1.0, 0.0, z]]
                        } else {
                            vec![[0.8, -0.6, z], [0.8, 0.6, z]]
                        };
                        assert_eq!(on, want, "{name}");
                        assert_eq!((z - 2.0).abs(), r, "{name}");
                        continue;
                    }
                    let shared = if x0 == 0.2 { 0.3 * PI * r * r } else { 0.0 };
                    let want = match kind {
                        BoolKind::Fuse => vec![whole[0], whole[1]],
                        BoolKind::Cut => vec![whole[0] - shared],
                        BoolKind::Common if shared > 0.0 => vec![shared],
                        BoolKind::Common => vec![],
                    };
                    let mut got: Vec<f64> = got
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                        .iter()
                        .map(|&s| volume(&m, s))
                        .collect();
                    let mut want = want;
                    got.sort_by(f64::total_cmp);
                    want.sort_by(f64::total_cmp);
                    assert_eq!(got.len(), want.len(), "{name}: {got:?}");
                    for (g, w) in got.iter().zip(&want) {
                        assert!((g - w).abs() < 1e-9, "{name}: {got:?}, {want:?}");
                    }
                    assert_eq!(nacre_validate::validate(&m), [], "{name}");
                }
            }
        }
    }
}

/// **Every recorded pair is asked, and every face of a class** — two solids where one pair of side
/// faces meets and the one beside it does not: two pins on a bar, one in the boss's window and one
/// through its wall; and a boss sawn in two on one plate, a pin through one half. The answer that
/// says «they meet» is not the only one, and which is read first turns with the operands.
#[test]
fn a_pair_that_meets_is_built_whatever_stands_beside_it() {
    type Build = fn(&mut Model) -> (Handle<Solid>, Handle<Solid>);
    let rows: [(&str, Build, usize); 2] = [
        (
            "two pins on a bar",
            |m| {
                let lower = [[0.5, -0.6, 0.5], [2.0, 0.6, 1.5]];
                let upper = [[0.5, -0.6, 2.5], [2.0, 0.6, 3.5]];
                let a = boss_less(m, [-1.0, 0.0, 0.0], &[lower, upper]);
                let bar = cuboid(m, [1.5, -0.3, 0.2], [1.9, 0.3, 3.8]);
                let clear = pin(m, [0.7, 0.0, 1.0], X, 0.2, 1.0);
                let through = pin(m, [0.2, 0.0, 2.0], X, 0.25, 1.5);
                let b = one(m, BoolKind::Fuse, bar, clear);
                (a, one(m, BoolKind::Fuse, b, through))
            },
            2,
        ),
        (
            "a boss in two halves",
            |m| {
                let boss = pin_seamed(m, [0.0; 3], Z, [-1.0, 0.0, 0.0], 1.0, 4.0);
                let plate = cuboid(m, [-1.5, -1.5, -0.5], [1.5, 1.5, 0.0]);
                let a = one(m, BoolKind::Fuse, boss, plate);
                let saw = cuboid(m, [-0.3, -2.0, 0.0], [0.3, 2.0, 5.0]);
                let a = one(m, BoolKind::Cut, a, saw);
                (a, pin(m, [-1.5, 0.5, 2.0], X, 0.2, 0.9))
            },
            1,
        ),
    ];
    for (name, build, pairs) in rows {
        for swap in [false, true] {
            for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                let mut m = Model::new();
                let (a, b) = build(&mut m);
                let (a, b) = if swap { (b, a) } else { (a, b) };
                let (laterals, recorded) = Laterals::gated(&m, a, b);
                assert_eq!(recorded, pairs, "{name}: the pairs recorded");
                let mut answers = laterals.answers(&m);
                answers.sort_by_key(|x| *x == Ok(true));
                assert_eq!(answers, [Ok(false), Ok(true)], "{name}, swap {swap}");
                let got = crate::boolean(&mut m, kind, a, b);
                assert!(got.is_ok(), "{name}, {kind:?}, swap {swap}: {got:?}");
                assert_eq!(nacre_validate::validate(&m), [], "{name}, {kind:?}, {swap}");
            }
        }
    }
}

/// **A pin where a section's whole circle crosses the other lateral's ruling line off both faces
/// builds**: the faces do not meet, so the pair passes, and the two edges are read as far as they go.
/// The pin goes into the window's ceiling by the segment of its section above `z = 5/2`.
#[test]
fn a_circle_crossing_a_ruling_line_off_the_face_is_built() {
    let volume = |m: &Model, s: Handle<Solid>| nacre_props::mass_props(m, s).expect("props").volume;
    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
        let mut m = Model::new();
        let a = windowed_boss(&mut m, 0.6, -1.0);
        let b = pin(&mut m, [0.83, 0.1, 2.4], Y, 0.15, 0.2);
        assert_eq!(meet(&m, a, b), Ok(false));
        let [va, vb] = [a, b].map(|s| volume(&m, s));
        let (r, up): (f64, f64) = (0.15, 0.1);
        let both = 0.2 * (r * r * (up / r).acos() - up * (r * r - up * up).sqrt());
        let want = match kind {
            BoolKind::Fuse => va + vb - both,
            BoolKind::Cut => va - both,
            BoolKind::Common => both,
        };
        let got = boolean(&mut m, kind, a, b).unwrap_or_else(|e| panic!("{kind:?}: {e:?}"));
        assert_eq!(nacre_validate::validate(&m), [], "{kind:?}");
        assert_eq!(got.len(), 1, "{kind:?}");
        let got = volume(&m, got[0]);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{kind:?}: {got}, not {want}"
        );
    }
}

/// How many points each boundary plane of the two solids' laterals shares with the two cylinders,
/// one count per plane class.
fn points_by_plane(l: &Laterals, m: &Model) -> Vec<(usize, usize)> {
    let faces = l.faces(m);
    let [(_, a), (_, b)] = &faces[..] else {
        panic!("one lateral each")
    };
    let mut planes = a.planes().expect("planes");
    planes.extend(b.planes().expect("planes"));
    planes.sort_unstable();
    planes.dedup();
    planes
        .into_iter()
        .map(|c| {
            let w = l.jd().world_rat(c).expect("stated");
            match plane_cylinder_pair(&w, a.def, b.def) {
                PairMeet::Points(p) => (c, p.len()),
                PairMeet::Curve => panic!("class {c} holds a curve"),
            }
        })
        .collect()
}

/// **A ruling's wall ends a face as a rim does.** The part `y ≥ 1/4` of the boss, and a pin along
/// `x` that leaves it through its lateral at `x > 0`: the rims' planes miss the curve, and the
/// loop's own vertex is at `y = 0` read on one cylinder and at `y = −1/2` on the other, off the
/// boss's face both times. Only the wall `y = 1/4` names a common point.
#[test]
fn a_rulings_wall_names_the_common_point() {
    let mut m = Model::new();
    let a = boss_less(&mut m, X, &[[[-2.0, -2.0, -1.0], [2.0, 0.25, 5.0]]]);
    let b = pin_seamed(&mut m, [0.0, 0.0, 2.0], X, [0.0, -1.0, 0.0], 0.5, 2.0);
    let l = Laterals::of(&m, a, b);
    let named: Vec<usize> = points_by_plane(&l, &m)
        .into_iter()
        .map(|(_, n)| n)
        .filter(|&n| n > 0)
        .collect();
    assert_eq!(named, [4], "the wall alone names points");
    assert_eq!(l.answers(&m), [Ok(true)]);
}

/// **A curve no plane of either face meets is answered at its own vertex** — a pin run right
/// through the boss, its ends clear of it.
#[test]
fn a_curve_clear_of_every_plane_is_answered_at_its_vertex() {
    let mut m = Model::new();
    let a = pin(&mut m, [0.0; 3], Z, 1.0, 4.0);
    let b = pin(&mut m, [-2.0, 0.0, 2.0], X, 0.5, 4.0);
    let l = Laterals::of(&m, a, b);
    assert!(
        points_by_plane(&l, &m).iter().all(|&(_, n)| n == 0),
        "no plane meets the curve"
    );
    assert_eq!(l.answers(&m), [Ok(true)]);
}

/// Parallel axes: the shared rulings are on both faces, past one face's end, or in its window.
#[test]
fn parallel_laterals_meet_along_a_ruling_or_not() {
    for (name, base, h, want) in [
        ("side by side", [1.6, 0.0, 1.0], 2.0, true),
        ("rim on rim", [1.6, 0.0, 4.0], 2.0, true),
        ("above", [1.6, 0.0, 4.5], 2.0, false),
        ("touching along a ruling", [2.0, 0.0, 1.0], 2.0, true),
    ] {
        let mut m = Model::new();
        let a = pin(&mut m, [0.0; 3], Z, 1.0, 4.0);
        let b = pin(&mut m, base, Z, 1.0, h);
        assert_eq!(meet(&m, a, b), Ok(want), "{name}");
    }
    let mut m = Model::new();
    let a = windowed_boss(&mut m, 0.6, -1.0);
    let b = pin(&mut m, [0.9, 0.0, 1.7], Z, 0.25, 0.6);
    assert_eq!(meet(&m, a, b), Ok(false), "in the window");
}

/// **A wall cuts a cylinder in two rulings, and a face holds the one its side says.** Two windows
/// of different widths, so each wall bounds one of them, and a pin at the left one that its walls'
/// rulings on the right alone would hold.
#[test]
fn a_wall_is_read_on_its_own_side() {
    let mut m = Model::new();
    let left = [[-2.0, -0.7, 1.5], [-0.5, 0.7, 2.5]];
    let a = boss_less(&mut m, Y, &[RIGHT_WINDOW, left]);
    let b = pin(&mut m, [-3.0, 0.35, 2.0], X, 0.25, 2.4);
    assert_eq!(meet(&m, a, b), Ok(false));
}

/// **What cannot be read is not «no»**: a boundary plane that holds a shared ruling whole names no
/// point, and a boundary plane with no world statement is refused by its own cause.
#[test]
fn an_unread_pair_is_not_a_clear_one() {
    // The parts `y ≥ 3/5` and `y ≤ 0` of two cylinders that share the rulings `(4/5, ±3/5)`.
    let mut m = Model::new();
    let a = boss_less(&mut m, X, &[[[-2.0, -2.0, -1.0], [2.0, 0.6, 5.0]]]);
    let other = pin(&mut m, [1.6, 0.0, 0.0], Z, 1.0, 4.0);
    let half = cuboid(&mut m, [0.0, 0.0, -1.0], [4.0, 2.0, 5.0]);
    let b = one(&mut m, BoolKind::Cut, other, half);
    assert_eq!(
        meet(&m, a, b),
        Err(RejectReason::CylinderPairContact),
        "the wall holds a shared ruling"
    );

    let mut m = Model::new();
    let a = windowed_boss(&mut m, 0.6, -1.0);
    let b = pin(&mut m, [0.7, 0.0, 2.0], X, 0.25, 2.3);
    let mut l = Laterals::of(&m, a, b);
    let bound = points_by_plane(&l, &m);
    let faces_as_read = l
        .faces(&m)
        .into_iter()
        .map(|(_, f)| f.loops)
        .collect::<Vec<_>>();
    for (c, _) in bound {
        let kept = std::mem::replace(
            &mut l.setup.geom[c].world,
            Err(nacre_topo::WorldFail::Unstated),
        );
        let faces: Vec<LateralFace<'_>> = faces_as_read
            .iter()
            .zip(&l.cyls)
            .map(|(loops, cy)| LateralFace {
                def: &cy.def,
                loops: loops.clone(),
            })
            .collect();
        assert_eq!(
            faces_share_a_point(&l.jd(), &faces[0], &faces[1]),
            Err(RejectReason::CylinderGateUndecided),
            "class {c} unstated"
        );
        l.setup.geom[c].world = kept;
    }
}

/// **A point one face cannot be asked about is not «off it»**: every boundary plane is stated, and
/// the corners of the boss's window are named with a class that is not — its back wall, which no
/// lateral edge lies on — so an arc of the window cannot say whether it spans a point. A point off
/// the other face is off the pair whatever the boss cannot say: the pin clear of the boss.
#[test]
fn a_point_that_cannot_be_asked_leaves_the_pair_unread() {
    for (start, length, want) in [
        (0.7, 2.3, Err(RejectReason::CylinderGateUndecided)),
        (1.5, 1.5, Ok(false)),
    ] {
        asked_of_an_unreadable_boss(start, length, want);
    }
}

fn asked_of_an_unreadable_boss(start: f64, length: f64, want: Result<bool, RejectReason>) {
    let mut m = Model::new();
    let a = windowed_boss(&mut m, 0.6, -1.0);
    let b = pin(&mut m, [start, 0.0, 2.0], X, 0.25, length);
    let mut l = Laterals::of(&m, a, b);
    assert_eq!(l.answers(&m), [Ok(false)]);
    let bound: Vec<usize> = points_by_plane(&l, &m)
        .into_iter()
        .map(|(c, _)| c)
        .collect();
    let back = (0..l.setup.geom.len())
        .find(|c| {
            !bound.contains(c)
                && l.jd()
                    .world_rat(*c)
                    .is_some_and(|w| w[1..3] == [Rat::from_int(0); 2])
        })
        .expect("the window's back wall");
    let mut loops: Vec<Vec<LateralLoop>> = l.faces(&m).into_iter().map(|(_, f)| f.loops).collect();
    let rename = |n: &mut NodeId| {
        let (planes, cyl, root) = combinatorics::pierce_name(*n).expect("a corner of a lateral");
        *n = NodeId::pierce(planes[0], back, cyl, root);
    };
    for lp in &mut loops[0] {
        if let LateralLoop::Ring(edges) = lp {
            for e in edges {
                rename(&mut e.node);
                rename(&mut e.to);
            }
        }
    }
    l.setup.geom[back].world = Err(nacre_topo::WorldFail::Unstated);
    let face = |k: usize| LateralFace {
        def: &l.cyls[k].def,
        loops: loops[k].clone(),
    };
    for (x, y) in [(0, 1), (1, 0)] {
        assert_eq!(
            faces_share_a_point(&l.jd(), &face(x), &face(y)),
            want,
            "the pin from {start}"
        );
    }
}

/// **A point proved common is common whatever else is unread**: two cylinders side by side between
/// one floor and one roof, the first of the two classes asked with no world statement — the other's
/// points are on both rims, which are the first loops read.
#[test]
fn a_common_point_proved_is_common_whatever_is_unread() {
    let mut m = Model::new();
    let a = pin(&mut m, [0.0; 3], Z, 1.0, 4.0);
    let b = pin(&mut m, [1.6, 0.0, 0.0], Z, 1.0, 4.0);
    let mut l = Laterals::of(&m, a, b);
    let mut loops: Vec<_> = l.faces(&m).into_iter().map(|(_, f)| f.loops).collect();
    let rims = |loops: &[LateralLoop]| -> Vec<usize> {
        let mut c: Vec<usize> = loops
            .iter()
            .map(|lp| match lp {
                LateralLoop::Rim(c) => *c,
                LateralLoop::Ring(_) | LateralLoop::Piece(_) => {
                    panic!("a whole lateral is bounded by its rims")
                }
            })
            .collect();
        c.sort_unstable();
        c
    };
    let first = rims(&loops[0])[0];
    assert_eq!(rims(&loops[0]), rims(&loops[1]), "one floor and one roof");
    for face in &mut loops {
        face.sort_by_key(|lp| matches!(lp, LateralLoop::Rim(c) if *c == first));
    }
    l.setup.geom[first].world = Err(nacre_topo::WorldFail::Unstated);
    let face = |k: usize| LateralFace {
        def: &l.cyls[k].def,
        loops: loops[k].clone(),
    };
    assert_eq!(faces_share_a_point(&l.jd(), &face(0), &face(1)), Ok(true));
    assert_eq!(faces_share_a_point(&l.jd(), &face(1), &face(0)), Ok(true));
}

/// **A point held as coordinates is read as the same point held on a meet line** — the two answer
/// [`loop_parity`] alike and each of its three questions alike, over a lattice of points on the
/// rims, the windows' arcs and rulings, their corners, the seam, an oblique rim and oblique
/// arcs, on cylinders stated along either direction of their axis.
#[test]
fn a_stated_point_is_read_as_the_same_point_on_a_line() {
    let r = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let ri = Rat::from_int;
    let mut seen = [0usize; 3];
    for down in [false, true] {
        for seam in [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.6, 0.8, 0.0],
            [0.8, -0.6, 0.0],
        ] {
            for slanted in [Slant::None, Slant::Roof, Slant::Window] {
                let mut m = Model::new();
                let (base, dir) = if down {
                    ([0.0, 0.0, 4.0], [0.0, 0.0, -1.0])
                } else {
                    ([0.0; 3], Z)
                };
                let boss = pin_seamed(&mut m, base, dir, seam, 1.0, 4.0);
                let cuts = match slanted {
                    Slant::None => vec![
                        cuboid(&mut m, RIGHT_WINDOW[0], RIGHT_WINDOW[1]),
                        cuboid(&mut m, LEFT_WINDOW[0], LEFT_WINDOW[1]),
                    ],
                    // All over `z = 13/4 + x/2`.
                    Slant::Roof => vec![
                        cuboid(&mut m, RIGHT_WINDOW[0], RIGHT_WINDOW[1]),
                        zx_prism(
                            &mut m,
                            -3.0,
                            6.0,
                            [[2.25, -2.0], [4.25, 2.0], [6.0, 2.0], [6.0, -2.0]],
                        ),
                    ],
                    // Between `z = 5/4 + x/2` and `z = 9/4 + x/2`.
                    Slant::Window => vec![zx_prism(
                        &mut m,
                        -0.6,
                        1.2,
                        [[1.5, 0.5], [2.25, 2.0], [3.25, 2.0], [2.5, 0.5]],
                    )],
                };
                let a = cuts
                    .into_iter()
                    .fold(boss, |a, c| one(&mut m, BoolKind::Cut, a, c));
                let far = pin(&mut m, [50.0, 0.0, 0.0], Z, 1.0, 1.0);
                let l = Laterals::of(&m, a, far);
                let faces = l.faces(&m);
                let (_, face) = faces
                    .iter()
                    .find(|(s, _)| *s == SolidSide::A)
                    .expect("the boss's lateral");
                let def = face.def;
                let frame = Frame::new(def);
                let jd = l.jd();
                let mut sections: Vec<[Rat; 4]> = [0, 3, 6, 8, 10, 13, 16]
                    .map(|k| [ri(0), ri(0), ri(4), ri(-k)])
                    .to_vec();
                // The slopes' own planes, one of them facing down.
                sections.push([ri(-2), ri(0), ri(4), ri(-13)]);
                sections.push([ri(2), ri(0), ri(-4), ri(5)]);
                sections.push([ri(-2), ri(0), ri(4), ri(-9)]);
                let mut walls: Vec<[Rat; 4]> = Vec::new();
                for k in [-10, -8, -6, -3, 0, 3, 5, 6, 8, 10] {
                    walls.push([ri(0), ri(10), ri(0), ri(-k)]);
                    walls.push([ri(10), ri(0), ri(0), ri(-k)]);
                }
                walls.push([ri(4), ri(-3), ri(0), ri(0)]);
                walls.push([ri(3), ri(4), ri(0), ri(0)]);
                walls.push([r(1, 3), r(-1, 7), ri(0), r(1, 11)]);
                for section in &sections {
                    for wall in &walls {
                        let meet = plane_plane_cylinder(
                            section,
                            wall,
                            &def.origin(),
                            &def.dir(),
                            def.r2(),
                        )
                        .expect("fits");
                        let (line, roots) = match meet {
                            CylinderMeet::Pair { line, s } => (line, s.to_vec()),
                            CylinderMeet::Tangent { line, s } => (line, vec![QuadVal::from_rat(s)]),
                            _ => continue,
                        };
                        for s in roots {
                            let p = line.stated_at(&s);
                            let stated = StatedPoint::new(def, &frame, &p);
                            let held = ChartPoint::realized(*section, line.clone(), s);
                            assert_same_reading(&jd, def, &face.loops, &stated, &held);
                            let want = loop_parity(&jd, def, &face.loops, &held);
                            assert_eq!(
                                loop_parity(&jd, def, &face.loops, &stated),
                                want,
                                "down {down}, seam {seam:?}, {slanted:?}, {section:?}, {wall:?}"
                            );
                            seen[match want.expect("read") {
                                RingSide::Inside => 0,
                                RingSide::Outside => 1,
                                RingSide::OnBoundary => 2,
                            }] += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(seen.iter().all(|&n| n > 100), "{seen:?}");
}

#[derive(Clone, Copy, Debug)]
enum Slant {
    None,
    Roof,
    Window,
}

/// The questions of [`OnLateral`] about an operand's face, asked of both holdings of one point for
/// every edge.
fn assert_same_reading(
    jd: &Judge<'_, WorkingPlane>,
    def: &CylinderRat,
    loops: &[LateralLoop],
    a: &impl OnLateral,
    b: &impl OnLateral,
) {
    use crate::combinatorics::Carrier;
    for lp in loops {
        match lp {
            LateralLoop::Piece(_) => panic!("no operand here has an edge on two cylinders"),
            LateralLoop::Rim(c) => {
                let w = jd.world_rat(*c).expect("stated");
                assert_eq!(a.height(def, &w), b.height(def, &w), "rim {c}");
            }
            LateralLoop::Ring(edges) => {
                for e in edges {
                    match &e.carrier {
                        Carrier::Arc(arc) => {
                            let w = jd.world_rat(arc.plane).expect("stated");
                            assert_eq!(a.height(def, &w), b.height(def, &w), "{arc:?}");
                            let (lo, hi) = if arc.ccw {
                                (e.node, e.to)
                            } else {
                                (e.to, e.node)
                            };
                            assert_eq!(
                                a.about_arc(jd, arc, lo, hi),
                                b.about_arc(jd, arc, lo, hi),
                                "{arc:?}"
                            );
                        }
                        Carrier::Ruling(rl) => {
                            let w = jd.world_rat(rl.plane).expect("stated");
                            assert_eq!(
                                a.on_ruling_line(jd, def, rl, &w),
                                b.on_ruling_line(jd, def, rl, &w),
                                "{rl:?}"
                            );
                        }
                        Carrier::Plane { .. } => panic!("no plane carrier on a lateral"),
                    }
                }
            }
        }
    }
}

/// **The answer against the curve itself**, sampled: pins of every slant and place against the
/// windowed boss, whose face is `|z − 2| ≤ 2` less the open window — read here from those numbers
/// and not from the face's loops. A layout where the best sample is within a margin of the edge of
/// being on both faces is skipped and counted.
#[test]
fn the_answer_agrees_with_the_curve_sampled() {
    let mut m = Model::new();
    let boss = windowed_boss(&mut m, 0.6, -1.0);
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)]
        let u = (state >> 11) as f64 / (1u64 << 53) as f64;
        // Decimals of three places, so the statement is the number sampled.
        ((lo + u * (hi - lo)) * 1000.0).round() / 1000.0
    };
    let dirs = [
        X,
        Y,
        Z,
        [-1.0, 0.0, 0.0],
        TILTED,
        [0.6, 0.8, 0.0],
        [0.0, 0.6, 0.8],
        [0.28, -0.96, 0.0],
        [0.36, 0.48, 0.8],
    ];
    let mut seen = [0usize; 3];
    for k in 0..270 {
        let d = dirs[k % dirs.len()];
        let base = [next(-1.6, 1.6), next(-0.6, 0.6), next(1.4, 2.6)];
        let (r, h) = (next(0.05, 0.6), next(0.2, 2.5));
        let mark = m.live_solids().to_vec();
        let b = pin(&mut m, base, d, r, h);
        // How far inside both faces the best sample is; negative where none is on both.
        let mut best = f64::NEG_INFINITY;
        let n = 4000;
        for i in 0..n {
            let t = 2.0 * PI * f64::from(i) / f64::from(n);
            let (x, y) = (t.cos(), t.sin());
            let w = [x - base[0], y - base[1], -base[2]];
            let along = w[0] * d[0] + w[1] * d[1] + w[2] * d[2];
            let q2 = 1.0 - d[2] * d[2];
            let q1 = w[2] - along * d[2];
            let q0 = w.iter().map(|c| c * c).sum::<f64>() - along * along - r * r;
            let mut heights = Vec::new();
            if q2.abs() < 1e-12 {
                // Parallel axes: the ruling is shared where `q0` changes sign from here on.
                let u = 2.0 * PI * f64::from(i + 1) / f64::from(n);
                let w1 = [u.cos() - base[0], u.sin() - base[1]];
                if (w1[0].hypot(w1[1]) - r) * (w[0].hypot(w[1]) - r) <= 0.0 {
                    heights.extend((0..=400).map(|j| f64::from(j) * 0.01));
                }
            } else {
                let disc = q1 * q1 - q2 * q0;
                if disc >= 0.0 {
                    heights.extend([-1.0, 1.0].map(|s| (-q1 + s * disc.sqrt()) / q2));
                }
            }
            for z in heights {
                let on_pin = {
                    let t = along + z * d[2];
                    t.min(h - t)
                };
                let window = (x - 0.5).min(0.6 - y.abs()).min(0.5 - (z - 2.0).abs());
                let on_boss = z.min(4.0 - z).min(-window);
                best = best.max(on_pin.min(on_boss));
            }
        }
        if best.abs() < 5e-3 {
            seen[2] += 1;
        } else {
            assert_eq!(
                meet(&m, boss, b),
                Ok(best > 0.0),
                "pin {k}: base {base:?}, dir {d:?}, r {r}, h {h}, margin {best}"
            );
            seen[usize::from(best > 0.0)] += 1;
        }
        m.restore_live(mark);
    }
    assert!(seen[0] > 40 && seen[1] > 40 && seen[2] < 40, "{seen:?}");
}
