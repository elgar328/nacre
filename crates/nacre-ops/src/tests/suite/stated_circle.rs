//! A whole circle stated in radicals, extruded: the cylinder whose statement no rational holds,
//! built by the product's own door ([`Ring2d::circle_def`]) and read by everything downstream of
//! it — the realization, the validator, the measures, the mesh, the motions and the boolean's
//! gate.

use super::*;
use nacre_exact::{Angle, Isometry, NumDef, Rat, Rotation};
use nacre_topo::CacheStanding;

fn num(k: i128) -> NumDef {
    NumDef::from(Rat::from_int(k))
}
fn root(k: i128) -> NumDef {
    num(k).sqrt().expect("a positive number")
}

fn xy_frame(m: &mut Model, z: f64) -> SketchFrame {
    datum_frame(
        m,
        SketchPlane::from_axes(
            Point3::from_array([0.0, 0.0, z]),
            Vector3::from_array([1.0, 0.0, 0.0]),
            Vector3::from_array([0.0, 1.0, 0.0]),
        ),
    )
}

fn extruded(m: &mut Model, frame: SketchFrame, ring: Ring2d, dist: f64) -> Handle<Solid> {
    match apply(
        m,
        &Operation::Extrude {
            frame,
            profile: Profile2d::from_normalized_rings(ring, vec![]),
            dist,
        },
    ) {
        Ok(OpOutput::Extrude { solid, .. }) => solid,
        other => panic!("the extrude: {other:?}"),
    }
}

/// The circle about `(√2, 1)` with squared radius `r2`, swept `3` up from `z = 0`.
fn radical_cylinder(m: &mut Model, r2: i128) -> Handle<Solid> {
    let frame = xy_frame(m, 0.0);
    let ring = Ring2d::circle_def([root(2), num(1)], num(r2)).expect("a circle");
    extruded(m, frame, ring, 3.0)
}

fn lateral(m: &Model, s: Handle<Solid>) -> Handle<Surface> {
    m.shell(m.solid(s).outer)
        .faces
        .iter()
        .map(|&f| m.face(f).surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("the lateral")
}

fn statement(m: &Model, s: Handle<Solid>) -> (nacre_topo::CylinderDef, bool) {
    match m.surface(lateral(m, s)) {
        Surface::Cylinder { def, motion } => (def.clone(), motion.is_some()),
        Surface::Plane { .. } => unreachable!("the lateral is a cylinder"),
    }
}

fn volume(m: &Model, s: Handle<Solid>) -> f64 {
    nacre_props::mass_props(m, s).expect("mass props").volume
}

fn clean(m: &Model, what: &str) {
    let v = nacre_validate::validate(m);
    assert!(v.is_empty(), "{what}: {v:?}");
}

/// Every vertex of `s`, as its cache reads.
fn corners(m: &Model, s: Handle<Solid>) -> Vec<[f64; 3]> {
    let mut seen = Vec::new();
    for &f in &m.shell(m.solid(s).outer).faces {
        let face = m.face(f);
        for l in std::iter::once(&face.outer).chain(&face.inner) {
            for &he in &l.half_edges {
                let p = m.vertex_point(m.he_start(he)).as_array();
                if !seen.contains(&p) {
                    seen.push(p);
                }
            }
        }
    }
    seen
}

/// **The circle about `(√2, 1)` extrudes to a cylinder.** Its lateral's statement has no rational
/// reading, and every reader of it stands: the cache is realized on the nearest `f64`s, the seam
/// vertices sit at `centre + (r, 0)`, the solid is valid, its volume is `π r² h`, and it meshes.
#[test]
fn a_circle_about_an_irrational_centre_extrudes_to_a_cylinder() {
    for (r2, radius) in [(2, 2f64.sqrt()), (4, 2.0)] {
        let mut m = Model::new();
        let s = radical_cylinder(&mut m, r2);
        clean(&m, "as built");
        assert_eq!(m.shell(m.solid(s).outer).faces.len(), 3);
        let (def, moved) = statement(&m, s);
        assert!(!moved, "stated in the world");
        assert_eq!(def.rat().err(), Some(nacre_exact::Carry::Irrational));
        assert_eq!(
            m.surface_cache_standing(lateral(&m, s)),
            CacheStanding::Realized
        );
        let cache = m
            .surface_cache(lateral(&m, s))
            .cylinder()
            .expect("a cylinder's cache");
        assert_eq!(cache.radius(), radius, "r² = {r2}");
        assert_eq!(
            cache.axis().origin().as_array(),
            [2f64.sqrt(), 1.0, 0.0],
            "the nearest f64 of each number of the centre"
        );
        // The seam: one vertex on each rim, at `centre + (r, 0)` — the nearest `f64` of a sum
        // of two radicals where the radius is one.
        let want = num(r2).sqrt().unwrap().add(&root(2)).nearest_f64().unwrap();
        let mut seam = corners(&m, s);
        seam.sort_by(|a, b| a[2].total_cmp(&b[2]));
        assert_eq!(seam, vec![[want, 1.0, 0.0], [want, 1.0, 3.0]], "r² = {r2}");
        // The rims: two circles about the axis, centred on the nearest `f64`s of where it
        // meets each cap.
        let mut rims: Vec<[f64; 3]> = m
            .reachable()
            .edges
            .into_iter()
            .filter_map(|e| match m.edge_curve(e) {
                nacre_geom::Curve::Ellipse(c) => Some(c.center().as_array()),
                _ => None,
            })
            .collect();
        rims.sort_by(|a, b| a[2].total_cmp(&b[2]));
        assert_eq!(
            rims,
            vec![[2f64.sqrt(), 1.0, 0.0], [2f64.sqrt(), 1.0, 3.0]],
            "r² = {r2}"
        );
        let exact = std::f64::consts::PI * (r2 as f64) * 3.0;
        assert!(
            (volume(&m, s) - exact).abs() <= 1e-12 * exact,
            "r² = {r2}: {} against {exact}",
            volume(&m, s)
        );
        let mesh = nacre_tess::tessellate(&m, &nacre_tess::TessConfig::default()).expect("a mesh");
        assert!(!mesh.triangles.is_empty());
    }
}

/// **A circle whose centre is a polynomial's root extrudes as one stated in radicals does.** The
/// centre is `(∛2, 1)` — the real root of `x³ − 2`, which no square root states — and the squared
/// radius is that root's square: the statement goes into the surface as written, and the caches,
/// the validator, the measures and the mesh read it by the road every stated number goes.
#[test]
fn a_circle_about_a_polynomials_root_extrudes_to_a_cylinder() {
    let cbrt = NumDef::root_of(&[num(-2), num(0), num(0), num(1)], 0).expect("one real root");
    let c = 1.259_921_049_894_873_2_f64;
    assert_eq!(cbrt.nearest_f64(), Some(c));
    for (r2, radius) in [(num(2), 2f64.sqrt()), (cbrt.mul(&cbrt), c)] {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let ring = Ring2d::circle_def([cbrt.clone(), num(1)], r2.clone()).expect("a circle");
        let s = extruded(&mut m, frame, ring, 3.0);
        clean(&m, "as built");
        assert_eq!(m.shell(m.solid(s).outer).faces.len(), 3);
        let (def, moved) = statement(&m, s);
        assert!(!moved, "stated in the world");
        assert_eq!(def.rat().err(), Some(nacre_exact::Carry::Irrational));
        assert_eq!(
            m.surface_cache_standing(lateral(&m, s)),
            CacheStanding::Realized
        );
        let cache = m
            .surface_cache(lateral(&m, s))
            .cylinder()
            .expect("a cylinder's cache");
        assert_eq!(cache.radius(), radius);
        assert_eq!(cache.axis().origin().as_array(), [c, 1.0, 0.0]);
        // The seam vertices: `centre + (r, 0)`, a sum of a root and a radical or of two roots.
        let want = r2.sqrt().unwrap().add(&cbrt).nearest_f64().unwrap();
        let mut seam = corners(&m, s);
        seam.sort_by(|a, b| a[2].total_cmp(&b[2]));
        assert_eq!(seam, vec![[want, 1.0, 0.0], [want, 1.0, 3.0]]);
        let exact = std::f64::consts::PI * radius * radius * 3.0;
        assert!((volume(&m, s) - exact).abs() <= 1e-12 * exact);
        let mesh = nacre_tess::tessellate(&m, &nacre_tess::TessConfig::default()).expect("a mesh");
        assert!(!mesh.triangles.is_empty());
    }
}

/// **The seam reference is the chord, divided by the radius where that is a rational.** At
/// `r² = 4` the statement's `ref_dir` has the value `(1, 0, 0)` — written as the chord it is,
/// `((√2 + 2) − √2)/2`, a statement of its own beside the leaf `1` — and at `r² = 2` it is the
/// chord `(√2, 0, 0)` as it stands: the truth does not ask for a direction's length. About a
/// rational centre the chord is a leaf, and the statement is the one the cylinder primitive
/// interns under.
#[test]
fn a_stated_circles_seam_reference_is_its_chord() {
    let mut m = Model::new();
    let (rational, irrational) = (radical_cylinder(&mut m, 4), radical_cylinder(&mut m, 2));
    let unit = [num(1), num(0), num(0)];
    let chord = [root(2), num(0), num(0)];
    let same =
        |a: &[NumDef; 3], b: &[NumDef; 3]| a.iter().zip(b).all(|(x, y)| x.cmp_value(y).is_eq());
    assert!(same(statement(&m, rational).0.ref_dir(), &unit));
    assert!(statement(&m, rational).0.ref_dir()[0].as_rat().is_none());
    assert!(same(statement(&m, irrational).0.ref_dir(), &chord));
    // A rational centre: the unit leaf, whatever the radius is written as.
    let frame = xy_frame(&mut m, 5.0);
    let ring = Ring2d::circle_def([num(3), num(1)], num(4)).expect("a circle");
    let plain = extruded(&mut m, frame, ring, 1.0);
    let (def, _) = statement(&m, plain);
    assert!(def.rat().is_ok());
    assert!(def.ref_dir()[0].same_statement(&num(1)));
}

/// **A motion does not rewrite a statement in radicals; it records itself.** After a
/// translation, a quarter turn and a turn of 37° the lateral states the same expressions and
/// stands behind a motion node, the solid is valid, and its volume is the one it had. There and
/// back leaves the corners within a step of the `f64`s they had.
#[test]
fn a_motion_of_a_stated_cylinder_is_recorded_and_its_statement_stands() {
    let r = Rat::from_int;
    let turn = |deg: i128| {
        Isometry::rotation(Rotation {
            axis: Axis::X,
            pivot: [r(1), r(2), r(3)],
            angle: Angle::from_deg(r(deg)).unwrap(),
        })
    };
    let shift = |k: i128| Isometry::translation([Rat::new(5 * k, 7).unwrap(), r(2 * k), r(-k)]);
    for (name, iso) in [
        ("a translation", shift(1)),
        ("a quarter turn", turn(90)),
        ("37°", turn(37)),
    ] {
        let mut m = Model::new();
        let s = radical_cylinder(&mut m, 2);
        let (before, vol) = (statement(&m, s).0, volume(&m, s));
        let moved = crate::transform::transform(&mut m, s, &iso).expect(name);
        let (after, recorded) = statement(&m, moved);
        assert!(recorded, "{name}: recorded as a node");
        assert!(after == before, "{name}: the statement is the one stated");
        assert_eq!(
            m.surface_cache_standing(lateral(&m, moved)),
            CacheStanding::Realized,
            "{name}"
        );
        clean(&m, name);
        assert!((volume(&m, moved) - vol).abs() <= 1e-12 * vol, "{name}");
    }
    let mut m = Model::new();
    let s = radical_cylinder(&mut m, 2);
    let home = corners(&m, s);
    let out = crate::transform::transform(&mut m, s, &shift(1)).expect("out");
    let back = crate::transform::transform(&mut m, out, &shift(-1)).expect("back");
    assert!(statement(&m, back).0 == statement(&m, s).0);
    for (p, q) in corners(&m, back).iter().zip(&home) {
        for k in 0..3 {
            assert!(
                (p[k] - q[k]).abs() <= 4.0 * f64::EPSILON,
                "{p:?} against {q:?}"
            );
        }
    }
    clean(&m, "there and back");
}

/// **A long chain does not grow the statement, and its cost is named.** Twenty translations leave
/// the statement as stated and the cache realized; two hundred pass what a build pays for, so the
/// cache stops at the ceiling and a paid refinement realizes it.
#[test]
fn a_long_chain_under_a_stated_cylinder_is_realized_when_paid_for() {
    let step =
        Isometry::translation([Rat::new(1, 16).unwrap(), Rat::from_int(0), Rat::from_int(0)]);
    let mut m = Model::new();
    let mut s = radical_cylinder(&mut m, 2);
    let stated = statement(&m, s).0;
    for i in 1..=200 {
        s = crate::transform::transform(&mut m, s, &step).expect("a step");
        if i == 20 {
            assert!(statement(&m, s).0 == stated);
            assert_eq!(
                m.surface_cache_standing(lateral(&m, s)),
                CacheStanding::Realized
            );
        }
    }
    assert!(statement(&m, s).0 == stated);
    assert_eq!(
        m.surface_cache_standing(lateral(&m, s)),
        CacheStanding::Ceiling,
        "premise: the chain is deeper than a build pays for"
    );
    crate::realize::refine_caches_of(&mut m, &[s]);
    assert_eq!(
        m.surface_cache_standing(lateral(&m, s)),
        CacheStanding::Realized
    );
}

/// **A boolean on a cylinder stated in radicals builds.** The cylinder `(x − √2)² + (y − 1)² = 2` is
/// tangent to the box's wall `x = 0` from inside and crosses its wall `y = 0`, so the box loses one
/// slab of the disk less the segment past `y = 0`, `2π − (π/2 − 1)`, and what is left of it is two
/// bodies, either side of the line it is touched along.
#[test]
fn a_boolean_on_a_stated_cylinder_builds() {
    let pi = std::f64::consts::PI;
    every_kind(
        |m| {
            let c = radical_cylinder(m, 2);
            (
                c,
                crate::fixtures::cuboid(m, [0.0, 0.0, 1.0], [4.0, 4.0, 2.0]),
            )
        },
        sharing([1, 1, 2, 1], 6.0 * pi, 16.0, 1.5 * pi + 1.0),
    );
}

/// `x·cos θ` and `x·sin θ`, stated, at `θ` a decimal number of degrees.
fn polar(x: i128, deg: Rat) -> [NumDef; 2] {
    let angle = Angle::from_deg(deg).expect("an angle");
    let (cos, sin) = NumDef::cos_sin(angle).expect("a decimal angle");
    [num(x).mul(&cos), num(x).mul(&sin)]
}

/// **A centre written with an angle is the centre its radicals write.** The disc about
/// `(10·cos 30°, 10·sin 30°)` and the disc about `(5√3, 5)` are one body: the same bytes in a STEP
/// file, the same volume to the bit and the same corners.
#[test]
fn a_centre_stated_by_an_angle_builds_the_body_its_radicals_do() {
    let turned = || polar(10, Rat::from_int(30));
    let radical = || [num(5).mul(&root(3)), num(5)];
    let built = |centre: [NumDef; 2]| {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let ring = Ring2d::circle_def(centre, num(4)).expect("a circle");
        let s = extruded(&mut m, frame, ring, 3.0);
        clean(&m, "the disc");
        assert_eq!(
            m.surface_cache_standing(lateral(&m, s)),
            CacheStanding::Realized
        );
        let text = nacre_step::to_step(&m, fixtures::STAMP).expect("a STEP file");
        (text, volume(&m, s).to_bits(), corners(&m, s))
    };
    assert!(built(turned()) == built(radical()));
}

/// **Bolt holes stand at the angles asked for.** Three holes on a circle of radius 20 at
/// 50°, 172.3° and 300.0625° — no square root writes the first two — in one plate: it extrudes,
/// validates, has the plate's volume less three holes', and reaches a STEP file with each axis on
/// the nearest `f64`s of its centre. A groove across it cuts the plate and one hole.
#[test]
fn bolt_holes_at_stated_angles_extrude_and_are_exported() {
    let degrees = [(50, 1), (1723, 10), (300_0625, 10_000)].map(|(n, d)| Rat::new(n, d).unwrap());
    let centres = degrees.map(|deg| polar(20, deg));
    let hole = |c: &[NumDef; 2]| Ring2d::circle_def(c.clone(), num(4)).expect("a hole");
    let mut rings = vec![Ring2d::circle(Point2::from_array([0.0, 0.0]), 30.0).expect("a plate")];
    rings.extend(centres.iter().map(hole));
    let profile = from_paths(rings).expect("a profile").remove(0);
    let mut m = Model::new();
    let frame = xy_frame(&mut m, 0.0);
    let made = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 5.0,
        },
    );
    let Ok(OpOutput::Extrude { solid, .. }) = made else {
        panic!("the plate: {made:?}")
    };
    clean(&m, "the plate");
    let exact = std::f64::consts::PI * (900.0 - 12.0) * 5.0;
    assert!((volume(&m, solid) - exact).abs() <= 1e-12 * exact);
    let text = nacre_step::to_step(&m, fixtures::STAMP).expect("a STEP file");
    assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 4);
    for (c, deg) in centres.iter().zip(degrees) {
        let [x, y] = c.each_ref().map(|v| v.nearest_f64().expect("a double"));
        let turn = deg.to_f64().to_radians();
        assert!((x - 20.0 * turn.cos()).abs() < 1e-13 && (y - 20.0 * turn.sin()).abs() < 1e-13);
        assert!(text.contains(&format!("({x:E},{y:E},")), "({x:E}, {y:E})");
    }
    let bar = crate::fixtures::cuboid(&mut m, [-40.0, -1.0, 1.0], [40.0, 1.0, 2.0]);
    // The groove takes the strip `|y| ≤ 1` of the disk, less the segment of the middle hole that
    // reaches into it.
    let strip = 2.0 * (899f64.sqrt() + 900.0 * (1f64 / 30.0).asin());
    let d = 20.0 * 172.3f64.to_radians().sin() - 1.0;
    let segment = 4.0 * (d / 2.0).acos() - d * (4.0 - d * d).sqrt();
    let out = boolean(&mut m, BoolKind::Cut, solid, bar).expect("the groove");
    let got = built_volume(&m, &out, 1, "the groove");
    assert!((got - exact + strip - segment).abs() < 1e-9, "{got}");
}

/// **An operation that changes nothing is in no truth.** One circle about `(√2, 1)`, its centre
/// written three ways, is one surface, and what stands on the axis-aligned frame is what was
/// sketched: placing a point adds `0·y` and multiplies by `1`.
#[test]
fn a_placed_circle_is_the_numbers_sketched() {
    let mut m = Model::new();
    let frame = xy_frame(&mut m, 0.0);
    let walls = [root(2), root(2).add(&num(0)), num(1).mul(&root(2))].map(|x| {
        let ring = Ring2d::circle_def([x, num(1)], num(2)).expect("a circle");
        let s = extruded(&mut m, frame, ring, 3.0);
        lateral(&m, s)
    });
    assert!(walls[1] == walls[0] && walls[2] == walls[0]);
    let Surface::Cylinder { def, .. } = m.surface(walls[0]) else {
        unreachable!("the lateral is a cylinder")
    };
    for (at, sketched) in def.origin().iter().zip([root(2), num(1), num(0)]) {
        assert!(at.same_statement(&sketched), "{at:?}");
    }
}

/// **A rational written with a radical that adds nothing is that rational**: `3 + 0·√2` centres a
/// circle the boolean reads, and a polygon with such a corner extrudes — each the body its
/// rational twin is.
#[test]
fn a_rational_with_an_idle_radical_builds_as_its_twin() {
    let idle = |k: i128| root(2).mul(&num(0)).add(&num(k));
    let boss = |x: NumDef| {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let ring = Ring2d::circle_def([x, num(1)], num(4)).expect("a circle");
        let c = extruded(&mut m, frame, ring, 2.0);
        assert!(statement(&m, c).0.rat().is_ok());
        let b = crate::fixtures::cuboid(&mut m, [3.0, 0.0, 0.0], [6.0, 2.0, 1.0]);
        let made = boolean(&mut m, BoolKind::Fuse, c, b).expect("a rational cylinder and a box");
        assert_eq!(made.len(), 1);
        clean(&m, "the fuse");
        volume(&m, made[0])
    };
    assert_eq!(boss(idle(3)), boss(num(3)));
    let prism = |x: NumDef| {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let corners = vec![
            [x, num(0)],
            [num(2), num(0)],
            [num(2), num(2)],
            [num(0), num(2)],
        ];
        let ring = Ring2d::new(corners, vec![Edge2d::Line; 4]).expect("a square");
        let s = extruded(&mut m, frame, ring, 1.0);
        clean(&m, "the prism");
        volume(&m, s)
    };
    assert_eq!(prism(idle(0)), prism(num(0)));
}

/// **A circle whose decimal radius squares past `i128` extrudes.** Its squared radius is a wider
/// rational, which the statement holds, and its centre and seam are the decimals they were.
#[test]
fn a_circle_with_a_wide_squared_radius_extrudes() {
    for radius in [8.333333333333334e-6, 5.000000000000001e-8] {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let ring = Ring2d::circle(Point2::from_array([0.0, 0.0]), radius).expect("a circle");
        let s = extruded(&mut m, frame, ring, radius);
        clean(&m, "a small circle");
        let (def, _) = statement(&m, s);
        assert!(def.r2().as_rat().is_some_and(|r2| r2.narrow().is_none()));
        assert!(def.rat().is_ok(), "a rational statement, its r² wide");
        let exact = std::f64::consts::PI * radius * radius * radius;
        assert!((volume(&m, s) - exact).abs() <= 1e-12 * exact, "{radius:e}");
    }
}

/// **What a profile's own numbers rule out an extrude names, before it builds anything.** In a
/// ring with corners an arc on a circle with no rational statement has no ranked rulings, and a
/// step — straight or arc — that ends off the rationals `Rat` holds has no plane through rational
/// points and no ranked corner. The circles are asked before the ends, over the whole profile.
/// Neither leaves a surface behind.
#[test]
fn an_extrude_refuses_by_name_and_leaves_the_model_as_it_was() {
    let refused_in = |outer: Ring2d, holes: Vec<Ring2d>| {
        let mut m = Model::new();
        let frame = xy_frame(&mut m, 0.0);
        let surfaces = m.surface_count();
        let out = apply(
            &mut m,
            &Operation::Extrude {
                frame,
                profile: Profile2d::from_normalized_rings(outer, holes),
                dist: 1.0,
            },
        );
        assert_eq!(m.surface_count(), surfaces, "no surface was interned");
        assert_eq!(m.solid_count(), 0);
        out.expect_err("a ring an extrude cannot place")
    };
    let refused = |outer: Ring2d| refused_in(outer, vec![]);
    let step = |ring, step| OpError::ProfileStepNotRational { ring, step };
    let plate = || {
        Ring2d::new(
            vec![
                [num(-9), num(-9)],
                [num(9), num(-9)],
                [num(9), num(9)],
                [num(-9), num(9)],
            ],
            vec![Edge2d::Line; 4],
        )
        .unwrap()
    };
    let arc = |center: [NumDef; 2], r2: NumDef, ccw: bool| Edge2d::Arc { center, r2, ccw };
    let triangle = Ring2d::new(
        vec![[num(0), num(0)], [num(4), num(0)], [num(0), root(3)]],
        vec![Edge2d::Line; 3],
    )
    .unwrap();
    assert_eq!(refused(triangle), step(ProfileRing::Outer, 1));
    // A lens: the circles of `r² = 2` about `(0, 0)` and `(2, 0)` cross at `(1, ±1)`, and an arc
    // of each between those points bounds it. The first centre is written `(√2 − √2, 0)` — zero,
    // and no leaf.
    let zero = root(2).sub(&root(2));
    let lens = Ring2d::new(
        vec![[num(1), num(-1)], [num(1), num(1)]],
        vec![
            arc([zero, num(0)], num(2), true),
            arc([num(2), num(0)], num(2), true),
        ],
    )
    .unwrap();
    assert_eq!(refused(lens.clone()), OpError::CylinderWithoutRationalForm);
    // A hole's circles are asked as the outer ring's are.
    assert_eq!(
        refused_in(plate(), vec![lens]),
        OpError::CylinderWithoutRationalForm
    );
    // Four quarter arcs and no straight step: the circles are rational (centres `(0, 0)`,
    // `(−1, 0)`, `(−1, 1)`, `(0, 1)`, squared radii `2, 3, 2, 3`) and every corner is a radical.
    // The first step is named, on the outer ring and on a hole.
    let four = || {
        Ring2d::new(
            vec![
                [root(2), num(0)],
                [num(0), root(2)],
                [num(-1).sub(&root(2)), num(1)],
                [num(-1), num(1).sub(&root(2))],
            ],
            vec![
                arc([num(0), num(0)], num(2), true),
                arc([num(-1), num(0)], num(3), true),
                arc([num(-1), num(1)], num(2), true),
                arc([num(0), num(1)], num(3), true),
            ],
        )
        .unwrap()
    };
    assert_eq!(refused(four()), step(ProfileRing::Outer, 0));
    assert_eq!(
        refused_in(plate(), vec![four()]),
        step(ProfileRing::Hole(0), 0)
    );
    // A quarter fan of the unit circle whose corner `(0, 1)` is written `(√2 − √2, 1)`: the arc
    // that arrives there is the first step with such an end. Written from that corner, the step
    // that leaves it is.
    let off = || [root(2).sub(&root(2)), num(1)];
    let unit = || arc([num(0), num(0)], num(1), true);
    let fan = Ring2d::new(
        vec![[num(0), num(0)], [num(1), num(0)], off()],
        vec![Edge2d::Line, unit(), Edge2d::Line],
    )
    .unwrap();
    assert_eq!(refused(fan), step(ProfileRing::Outer, 1));
    let fan = Ring2d::new(
        vec![off(), [num(0), num(0)], [num(1), num(0)]],
        vec![Edge2d::Line, Edge2d::Line, unit()],
    )
    .unwrap();
    assert_eq!(refused(fan), step(ProfileRing::Outer, 0));
    // A rational centre and a squared radius `√2`: the circle is named, though the straight step
    // before the arc ends at a radical too.
    let q = root(2).sqrt().expect("a positive number");
    let fan = Ring2d::new(
        vec![[num(0), num(0)], [q.clone(), num(0)], [num(0), q]],
        vec![
            Edge2d::Line,
            arc([num(0), num(0)], root(2), true),
            Edge2d::Line,
        ],
    )
    .unwrap();
    assert_eq!(refused(fan), OpError::CylinderWithoutRationalForm);
    // A centre that is a rational too wide for `Rat` (`c = 10⁻⁶⁰`). A quarter pie about it has
    // straight steps ending there, before its arc; a ring of two arcs has ends as wide. The
    // circle is named in both.
    let wide = NumDef::from(Rat::new(1, 10_i128.pow(30)).unwrap());
    let c = wide.mul(&wide);
    let (east, north, west) = (c.add(&num(1)), c.add(&num(1)), c.sub(&num(1)));
    let pie = Ring2d::new(
        vec![
            [c.clone(), c.clone()],
            [east.clone(), c.clone()],
            [c.clone(), north],
        ],
        vec![
            Edge2d::Line,
            arc([c.clone(), c.clone()], num(1), true),
            Edge2d::Line,
        ],
    )
    .unwrap();
    assert_eq!(refused(pie), OpError::CylinderWithoutRationalForm);
    let two = Ring2d::new(
        vec![[east, c.clone()], [west, c.clone()]],
        vec![
            arc([c.clone(), c.clone()], num(1), true),
            arc([c.clone(), c.sub(&num(1))], num(2), true),
        ],
    )
    .unwrap();
    assert_eq!(refused(two), OpError::CylinderWithoutRationalForm);
}

/// **On a frame behind a node the circle is stated in that frame.** A datum on axes with no
/// rational world basis carries its prisms behind a frame node; the stated circle drawn on it is
/// realized through that node like any ring.
#[test]
fn a_stated_circle_on_a_frame_node_is_realized_through_the_node() {
    let mut m = Model::new();
    let frame = datum_frame(
        &mut m,
        SketchPlane::from_axes(
            Point3::from_array([0.0; 3]),
            Vector3::from_array([-1.0, 1.0, 0.0]),
            Vector3::from_array([0.0, 0.0, 1.0]),
        ),
    );
    let ring = Ring2d::circle_def([root(2), num(1)], num(2)).expect("a circle");
    let s = extruded(&mut m, frame, ring, 2.0);
    let (def, behind) = statement(&m, s);
    assert!(behind, "premise: the frame is a node");
    assert!(def.rat().is_err());
    assert_eq!(
        m.surface_cache_standing(lateral(&m, s)),
        CacheStanding::Realized
    );
    clean(&m, "on a frame node");
    let exact = std::f64::consts::PI * 2.0 * 2.0;
    // The frame's `u` is `(−1, 1, 0)` unnormalised: lengths along it scale by `√2`, so the
    // sketch's circle is an ellipse's worth of area only if the frame kept that scale — it does
    // not: a datum's axes are directions.
    assert!(
        (volume(&m, s) - exact).abs() <= 1e-12 * exact,
        "{}",
        volume(&m, s)
    );
}

/// **The stated cylinder reaches a STEP file, and its cap hosts the next sketch.** The file holds
/// the lateral at the cache's radius, and the top cap — a plane named by the sketch frame, since
/// the ring has no rational point to name it — gives a frame a rational circle extrudes from.
#[test]
fn a_stated_cylinder_is_exported_and_its_cap_hosts_a_sketch() {
    let mut m = Model::new();
    let s = radical_cylinder(&mut m, 3);
    let text = nacre_step::to_step(&m, fixtures::STAMP).expect("a STEP file");
    assert_eq!(text.matches("CYLINDRICAL_SURFACE").count(), 1);
    // `√3` is no coordinate of this solid: only the radius spells it.
    assert!(
        text.contains(&format!("{:?}", 3f64.sqrt())),
        "the radius is written as the cache holds it"
    );
    let top = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .copied()
        .find(|&f| {
            let face = m.face(f);
            matches!(m.surface(face.surface), Surface::Plane { .. })
                && face
                    .outer
                    .half_edges
                    .iter()
                    .all(|&he| m.vertex_point(m.he_start(he)).as_array()[2] == 3.0)
        })
        .expect("the top cap");
    let frame = face_sketch_frame(&m, top).expect("a frame on the cap");
    let ring = Ring2d::circle(Point2::from_array([0.0, 0.0]), 0.25).expect("a circle");
    let boss = extruded(&mut m, frame, ring, 1.0);
    clean(&m, "a boss on the stated cylinder's cap");
    assert_eq!(m.live_solids().len(), 2);
    let exact = std::f64::consts::PI * 0.0625;
    assert!((volume(&m, boss) - exact).abs() <= 1e-12 * exact);
    let z: Vec<f64> = corners(&m, boss).iter().map(|p| p[2]).collect();
    assert!(
        z.contains(&3.0) && z.iter().all(|&z| z == 3.0 || z == 4.0),
        "the boss stands on the cap's plane: {z:?}"
    );
}

/// **The seam follows the circle's one vertex, and the radius may be a radical's root.** A whole
/// circle drawn from the point above its centre seams there, not along the frame's `x̂`; and with
/// `r² = √2` on a plane lifted off the origin, the cache's radius is the nearest `f64` of `⁴√2`
/// and the seam sits a radius from the axis.
#[test]
fn a_stated_circles_seam_is_at_its_vertex_and_its_radius_is_the_root_stated() {
    let mut m = Model::new();
    // A frame whose origin is off the axes: the placement adds it to every stated number.
    let frame = datum_frame(
        &mut m,
        SketchPlane::from_axes(
            Point3::from_array([0.5, 0.25, 5.0]),
            Vector3::from_array([1.0, 0.0, 0.0]),
            Vector3::from_array([0.0, 1.0, 0.0]),
        ),
    );
    let half = |x: NumDef, n: i128, d: i128| x.add(&NumDef::from(Rat::new(n, d).unwrap()));
    let above = Ring2d::new(
        vec![[root(2), num(1).add(&root(2))]],
        vec![Edge2d::Arc {
            center: [root(2), num(1)],
            r2: num(2),
            ccw: true,
        }],
    )
    .expect("a whole circle drawn from the point above its centre");
    let s = extruded(&mut m, frame, above, 1.0);
    clean(&m, "seamed above the centre");
    let x = half(root(2), 1, 2).nearest_f64().unwrap();
    let y = half(num(1).add(&root(2)), 1, 4).nearest_f64().unwrap();
    let mut seam = corners(&m, s);
    seam.sort_by(|a, b| a[2].total_cmp(&b[2]));
    assert_eq!(seam, vec![[x, y, 5.0], [x, y, 6.0]]);

    let frame = xy_frame(&mut m, 5.0);
    let ring = Ring2d::circle_def([root(2), num(1)], root(2)).expect("a circle");
    let s = extruded(&mut m, frame, ring, 1.0);
    clean(&m, "a radical for a squared radius");
    let radius = root(2).sqrt().unwrap().nearest_f64().unwrap();
    assert_eq!(
        m.surface_cache(lateral(&m, s)).cylinder().unwrap().radius(),
        radius
    );
    let x = root(2).sqrt().unwrap().add(&root(2)).nearest_f64().unwrap();
    let mut seam = corners(&m, s);
    seam.sort_by(|a, b| a[2].total_cmp(&b[2]));
    assert_eq!(seam, vec![[x, 1.0, 5.0], [x, 1.0, 6.0]]);
    let exact = std::f64::consts::PI * 2f64.sqrt();
    assert!((volume(&m, s) - exact).abs() <= 1e-12 * exact);
}
