//! Two cylinders that pass through each other, from the facade alone: what a caller can do with the
//! solid a boolean makes of them, and what is refused by name.

use nacre::ops::RejectReason;
use nacre::prelude::*;

const PI: f64 = std::f64::consts::PI;

fn moved(m: &mut Model, solid: Handle<Solid>, by: [i128; 3]) -> Handle<Solid> {
    let isometry = Isometry::translation(by.map(Rat::from_int));
    match apply(m, &Operation::Transform { solid, isometry }) {
        Ok(OpOutput::Transform { solid }) => solid,
        other => panic!("transform: {other:?}"),
    }
}

/// `profile` on the world plane across `axis`, swept `dist` along it and moved by `by`.
fn swept(m: &mut Model, axis: Axis, profile: Profile2d, dist: f64, by: [i128; 3]) -> Handle<Solid> {
    let frame = SketchFrame::world(m, axis);
    let solid = match apply(
        m,
        &Operation::Extrude {
            frame,
            profile,
            dist,
        },
    ) {
        Ok(OpOutput::Extrude { solid, .. }) => solid,
        other => panic!("extrude: {other:?}"),
    };
    moved(m, solid, by)
}

fn rod(m: &mut Model, axis: Axis, r: f64, dist: f64, by: [i128; 3]) -> Handle<Solid> {
    let circle = Ring2d::circle(Point2::from_array([0.0, 0.0]), r).unwrap();
    swept(
        m,
        axis,
        from_paths(vec![circle]).unwrap().remove(0),
        dist,
        by,
    )
}

/// A 4 × 4 × 4 block about the `z` axis, on the plane `z = 0`, with a bore of radius 1 along it.
fn bored_block(m: &mut Model) -> Handle<Solid> {
    let p = |x, y| Point2::from_array([x, y]);
    let square = Profile2d::polygon(vec![p(-2.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-2.0, 2.0)]);
    let block = swept(m, Axis::Z, square.unwrap(), 4.0, [0; 3]);
    let bore = rod(m, Axis::Z, 1.0, 4.0, [0; 3]);
    boolean(m, BoolKind::Cut, block, bore).unwrap()[0]
}

/// The volume a rod of radius `r` shares with one of radius 1 whose axis it crosses squarely:
/// `∫ 2√(r² − y²)·2√(1 − y²) dy`, summed over `t` in `y = r·sin t`, where the integrand is smooth.
fn shared(r: f64) -> f64 {
    let steps = 4000;
    let dt = PI / f64::from(steps);
    (0..steps)
        .map(|i| (f64::from(i) + 0.5) * dt - PI / 2.0)
        .map(|t| 4.0 * (r * t.cos()).powi(2) * (1.0 - (r * t.sin()).powi(2)).sqrt() * dt)
        .sum()
}

fn mesh_volume(m: &Model, solids: &[Handle<Solid>]) -> f64 {
    let mesh = tessellate(m, &TessConfig::default()).expect("the mesh");
    let origin = Point3::from_array([0.0; 3]);
    m.reachable_from(solids)
        .faces
        .iter()
        .flat_map(|f| &mesh.by_face[f])
        .map(|&t| {
            let [a, b, c] = mesh
                .triangles
                .get(t)
                .vertices
                .map(|v| mesh.vertices.get(v).pos - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The solids `out`, of volume `want` in all, are valid, measure and mesh to it, move by `[7, −3, 5]`
/// and export — with a spline where `curved` says they have a curve of two cylinders. Returns them moved.
fn stands(
    row: &str,
    m: &mut Model,
    out: Vec<Handle<Solid>>,
    want: f64,
    size: f64,
    curved: bool,
) -> Vec<Handle<Solid>> {
    let near = |got: f64| (got - want).abs() < 1e-3 * want;
    assert!(near(mesh_volume(m, &out)), "{row}: want {want}");

    let out: Vec<_> = out.into_iter().map(|s| moved(m, s, [7, -3, 5])).collect();
    assert!(near(mesh_volume(m, &out)), "{row}, moved: want {want}");
    assert!(validate(m).is_empty(), "{row}: {:?}", validate(m));
    let step = nacre::step::to_step(m, "").expect("the export");
    assert_eq!(
        step.contains("B_SPLINE_CURVE"),
        curved,
        "{row}: the curve is written"
    );

    let volume: f64 = out.iter().map(|&s| mass_props(m, s).unwrap().volume).sum();
    assert!(
        (volume - want).abs() < 1e-14 * (1.0 + size),
        "{row}: {volume}, want {want}"
    );
    let mesh = tessellate(m, &TessConfig::default()).expect("the mesh");
    for &s in &out {
        let (lo, hi) = bounds(m, s).unwrap_or_else(|e| panic!("{row}: {e:?}"));
        for f in m.reachable_from(&[s]).faces {
            for v in mesh.by_face[&f]
                .iter()
                .flat_map(|&t| mesh.triangles.get(t).vertices)
            {
                let p = mesh.vertices.get(v).pos;
                assert!(
                    (0..3).all(|i| lo[i] - 1e-12 <= p[i] && p[i] <= hi[i] + 1e-12),
                    "{row}: {p:?} is out of {lo:?} {hi:?}"
                );
            }
        }
    }
    out
}

/// **A branch on a pipe, a drill across a bore and two rods side by side, in all three operations.** Each result is valid,
/// measures and meshes to the volume the closed integral gives, moves and exports — and so is what is left
/// of it past the plane `y = 0`, which every one of them is alike on both sides of.
#[test]
fn a_solid_two_cylinders_cross_on_meshes_moves_and_exports() {
    let r = 0.5;
    let through = shared(r);
    let bar = |length: f64| PI * r * r * length;
    type Build = fn(&mut Model) -> [Handle<Solid>; 2];
    // Two disks of radius 1 whose centres are 1 apart share this.
    let lens = 2.0 * PI / 3.0 - 3.0f64.sqrt() / 2.0;
    // The name, the operands, their volumes and what they share, and how many bodies each of the
    // three operations leaves.
    let rows: [(&str, Build, [f64; 3], [usize; 3]); 3] = [
        (
            "a branch from a post's axis",
            |m| {
                [
                    rod(m, Axis::Z, 1.0, 4.0, [0; 3]),
                    rod(m, Axis::X, 0.5, 3.0, [0, 0, 2]),
                ]
            },
            [4.0 * PI, bar(3.0), through / 2.0],
            [1, 1, 1],
        ),
        (
            "a drill across a bore",
            |m| [bored_block(m), rod(m, Axis::X, 0.5, 6.0, [-3, 0, 2])],
            [64.0 - 4.0 * PI, bar(6.0), bar(4.0) - through],
            [1, 1, 2],
        ),
        (
            "two rods side by side",
            |m| {
                [
                    rod(m, Axis::Z, 1.0, 4.0, [0; 3]),
                    rod(m, Axis::Z, 1.0, 4.0, [1, 0, 2]),
                ]
            },
            [4.0 * PI, 4.0 * PI, 2.0 * lens],
            [1, 1, 1],
        ),
    ];
    for (name, build, [a, b, both], bodies) in rows {
        for (kind, want, bodies) in [
            (BoolKind::Fuse, a + b - both, bodies[0]),
            (BoolKind::Cut, a - both, bodies[1]),
            (BoolKind::Common, both, bodies[2]),
        ] {
            let row = format!("{name}, {kind:?}");
            let mut m = Model::new();
            let [x, y] = build(&mut m);
            let out = boolean(&mut m, kind, x, y).unwrap_or_else(|e| panic!("{row}: {e}"));
            assert_eq!(out.len(), bodies, "{row}");
            // Parallel axes share straight lines.
            let curved = name != "two rods side by side";
            let out = stands(&row, &mut m, out, want, a + b, curved);
            let mut half = Vec::new();
            for solid in out {
                let square = [[-20.0, 0.0], [20.0, 0.0], [20.0, 20.0], [-20.0, 20.0]];
                let square = Profile2d::polygon(square.map(Point2::from_array).to_vec()).unwrap();
                // `stands` moved the solid by `[7, −3, 5]`.
                let block = swept(&mut m, Axis::Z, square, 40.0, [7, -3, -20]);
                half.extend(boolean(&mut m, BoolKind::Common, solid, block).expect("the half"));
            }
            stands(
                &format!("{row}, half"),
                &mut m,
                half,
                want / 2.0,
                a + b,
                curved,
            );
        }
    }
}

/// **Three bores that meet in one place are refused by name**: the solid with two is an operand, and the
/// third's side face passes through the points where the two meet, on both.
#[test]
fn a_third_bore_through_the_curve_of_two_is_refused_by_name() {
    let mut m = Model::new();
    let block = bored_block(&mut m);
    let across = rod(&mut m, Axis::X, 1.0, 6.0, [-3, 0, 2]);
    let two = boolean(&mut m, BoolKind::Cut, block, across).expect("two bores")[0];
    let third = rod(&mut m, Axis::Y, 1.0, 6.0, [0, -3, 2]);
    let refused = boolean(&mut m, BoolKind::Cut, two, third);
    assert!(
        matches!(
            refused,
            Err(BoolError::Rejected {
                reason: RejectReason::CylinderPairEdge,
                ..
            })
        ),
        "{refused:?}"
    );
    let short = rod(&mut m, Axis::Y, 1.0, 1.5, [0, -3, 2]);
    boolean(&mut m, BoolKind::Cut, two, short).expect("a third that stops short of them");
}
