use super::*;
use nacre_exact::Axis;
use nacre_math::{Point2, Vector3};
use nacre_ops::SketchFrame;
use nacre_ops::{DatumDef, OpOutput, Operation, Profile2d, SketchPlane, apply};
use std::f64::consts::{PI, TAU};

/// Relative-or-absolute comparison sized for accumulated f64 error.
fn close(got: f64, expected: f64) -> bool {
    (got - expected).abs() <= 1e-9 * expected.abs().max(1.0)
}

// --- golden ---

#[test]
fn cube_mass_is_its_formulas() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [2.0, 3.0, 4.0]);
    let props = mass_props(&m, s).unwrap();
    assert!(close(props.volume, 24.0), "volume {}", props.volume); // 2·3·4
    assert!(close(props.area, 52.0), "area {}", props.area); // 2(6+8+12)
}

#[test]
fn cylinder_mass_is_its_formulas() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::origin(),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        2.0,
        5.0,
    )
    .solid;
    let props = mass_props(&m, s).unwrap();
    assert!(close(props.volume, 20.0 * PI), "volume {}", props.volume); // πr²h
    assert!(close(props.area, 28.0 * PI), "area {}", props.area); // 2πr² + 2πrh
}

/// **Two doors, one fact.** A planar face's normal is answered twice — by
/// [`face_props`] for the whole face and by [`face_normal_at`] at a point — and the two
/// must say the same thing, or a caller would get a different answer depending on which
/// it happened to ask. (The point plays no part on a plane, which this also shows.)
#[test]
fn the_two_normal_doors_agree_on_a_plane() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [2.0, 3.0, 4.0]);
    let shell = m.solid(s).outer;
    for &fh in &m.shell(shell).faces {
        let whole = face_props(&m, fh)
            .unwrap()
            .normal
            .expect("a box face is planar");
        // Two different points of the same face — its own centroid and a corner.
        let corner = m.vertex_point(m.he_start(m.face(fh).outer.half_edges[0]));
        for p in [face_props(&m, fh).unwrap().centroid, corner] {
            let at = face_normal_at(&m, fh, p).expect("a planar face has a normal anywhere");
            assert!((at - whole).norm() < 1e-12, "{at:?} vs {whole:?}");
        }
    }
}

/// The cylinder branch of the same door, where the point is the whole question: a free
/// cylinder's wall faces away from its axis, everywhere on it.
#[test]
fn a_free_cylinders_wall_faces_away_from_its_axis() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::origin(),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        2.0,
        5.0,
    )
    .solid;
    let shell = m.solid(s).outer;
    let wall = *m
        .shell(shell)
        .faces
        .iter()
        .find(|&&fh| {
            matches!(
                m.surface(m.face(fh).surface),
                nacre_topo::Surface::Cylinder { .. }
            )
        })
        .expect("a lateral face");
    assert!(
        face_props(&m, wall).unwrap().normal.is_none(),
        "a curved face has no single normal — that is why the point door exists"
    );
    let cyl = match m.surface_cache(m.face(wall).surface) {
        nacre_topo::SurfaceCache::Cylinder { cache: c } => *c.value(),
        _ => unreachable!(),
    };
    for k in 0..8 {
        let u = TAU * f64::from(k) / 8.0;
        let p = cyl.point_at(u, 2.5);
        let n = face_normal_at(&m, wall, p).expect("off the axis");
        let radial = p - cyl.axis().origin();
        let radial = radial - cyl.axis().direction() * radial.dot(cyl.axis().direction());
        assert!(
            n.dot(radial) > 0.0,
            "u={u}: the wall faces away from the axis"
        );
        assert!((n.norm() - 1.0).abs() < 1e-12, "unit");
    }
}

#[test]
fn concave_extrude_mass() {
    // An L-shaped profile: a 2×2 square with the top-right 1×1 corner removed.
    // Concave, so the area-weighted centroid differs from the vertex average —
    // a vertex-average bug in the flux would fail the volume assertion.
    let pts = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let profile = Profile2d::polygon(pts.iter().map(|&p| Point2::from_array(p)).collect()).unwrap();
    let dist = 3.0;
    let mut m = Model::new();
    let op = Operation::Extrude {
        frame: SketchFrame::world(&m, Axis::Z),
        profile,
        dist,
    };
    let OpOutput::Extrude { solid: s, .. } = apply(&mut m, &op).unwrap() else {
        unreachable!("extrude yields Extrude output");
    };

    // Independent expected base area via the 2D shoelace (not mass_props).
    let a_l = shoelace(&pts);
    assert!((a_l - 3.0).abs() < 1e-12); // 4 − 1

    let props = mass_props(&m, s).unwrap();
    assert!(close(props.volume, a_l * dist), "volume {}", props.volume);
}

// --- bounds / face_props / centroid ---

/// **The trap this exists for.** A cylinder's lateral face bulges past its two
/// seam vertices, so a hull of the vertices reports a box that is too small in
/// the radial directions — a wrong answer with nothing to tip the caller off.
/// The axis is deliberately oblique so the analytic term is not axis-aligned, and the seam is
/// put on `(0, −0.8, 0.6)`, square to `x`, so the vertices sit at `x = 0` while the barrel
/// spans `x ∈ [−2, 2]`.
#[test]
fn bounds_follow_the_curve_not_the_vertices() {
    let axis = Vector3::from_array([0.0, 3.0, 4.0]); // unit (0, .6, .8)
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::origin(),
        axis,
        Vector3::from_array([0.0, -0.8, 0.6]),
        2.0,
        5.0,
    )
    .solid;
    let (lo, hi) = bounds(&m, s).unwrap();

    // x is fully perpendicular to the axis, so the barrel spans the diameter.
    assert!(close(lo[0], -2.0) && close(hi[0], 2.0), "{lo:?} {hi:?}");
    // Along y and z the circles foreshorten by √(1 − (n̂·e)²).
    let u = axis.normalize().unwrap().as_array();
    let end = Point3::origin() + axis.normalize().unwrap() * 5.0;
    for i in [1, 2] {
        let pad = 2.0 * (1.0 - u[i] * u[i]).sqrt();
        assert!(close(lo[i], -pad), "axis {i} lo {}", lo[i]);
        assert!(
            close(hi[i], end.as_array()[i] + pad),
            "axis {i} hi {}",
            hi[i]
        );
    }

    // And the vertex hull really is smaller — otherwise this test proves nothing.
    let mut vlo = [f64::INFINITY; 3];
    let mut vhi = [f64::NEG_INFINITY; 3];
    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        let p = m.vertex_point(vh).as_array();
        for i in 0..3 {
            vlo[i] = vlo[i].min(p[i]);
            vhi[i] = vhi[i].max(p[i]);
        }
    }
    assert!(
        vlo[0] > lo[0] + 1.0,
        "the vertex hull must be visibly wrong here: {vlo:?} vs {lo:?}"
    );
}

#[test]
fn bounds_of_a_box_are_its_corners() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cuboid(&mut m, [-1.0, 2.0, 0.5], [3.0, 4.0, 9.0]);
    let (lo, hi) = bounds(&m, s).unwrap();
    assert!(
        close(lo[0], -1.0) && close(lo[1], 2.0) && close(lo[2], 0.5),
        "{lo:?}"
    );
    assert!(
        close(hi[0], 3.0) && close(hi[1], 4.0) && close(hi[2], 9.0),
        "{hi:?}"
    );
}

/// The query a script needs to *name* a face: filter by normal, then by position.
#[test]
fn faces_can_be_picked_by_their_geometry() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let up = Vector3::from_array([0.0, 0.0, 1.0]);
    let top = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .map(|&f| (f, face_props(&m, f).unwrap()))
        .filter(|(_, p)| p.normal.is_some_and(|n| n.dot(up) > 0.5))
        .max_by(|a, b| a.1.centroid[2].partial_cmp(&b.1.centroid[2]).unwrap())
        .unwrap();
    assert!(close(top.1.area, 6.0), "area {}", top.1.area); // 2·3
    assert!(close(top.1.centroid[2], 4.0), "z {}", top.1.centroid[2]);
    assert!(close(top.1.centroid[0], 1.0) && close(top.1.centroid[1], 1.5));
}

/// A hole moves the face's centroid; using the outer ring alone would not.
#[test]
fn a_face_with_an_off_centre_hole_reports_the_region() {
    let sq = |a: f64, b: f64| {
        vec![
            Point2::from_array([a, a]),
            Point2::from_array([b, a]),
            Point2::from_array([b, b]),
            Point2::from_array([a, b]),
        ]
    };
    let mut m = Model::new();
    let op = Operation::Extrude {
        frame: SketchFrame::world(&m, Axis::Z),
        profile: Profile2d::with_holes(sq(0.0, 10.0), vec![sq(1.0, 3.0)]).unwrap(),
        dist: 1.0,
    };
    let OpOutput::Extrude { faces, .. } = apply(&mut m, &op).unwrap() else {
        unreachable!()
    };
    // faces[1] is the top cap — the one carrying the inner loop.
    let p = face_props(&m, faces[1]).unwrap();
    assert!(close(p.area, 96.0), "area {}", p.area); // 100 − 4
    let want = (100.0 * 5.0 - 4.0 * 2.0) / 96.0;
    assert!(
        close(p.centroid[0], want) && close(p.centroid[1], want),
        "{:?}",
        p.centroid
    );
}

/// Asymmetric on purpose: a symmetric solid puts the centroid at the middle
/// whatever the arithmetic does, so it proves nothing.
#[test]
fn centroid_of_an_l_prism_is_not_its_bounding_centre() {
    let pts = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let mut m = Model::new();
    let op = Operation::Extrude {
        frame: SketchFrame::world(&m, Axis::Z),
        profile: Profile2d::polygon(pts.iter().map(|&p| Point2::from_array(p)).collect()).unwrap(),
        dist: 3.0,
    };
    let OpOutput::Extrude { solid: s, .. } = apply(&mut m, &op).unwrap() else {
        unreachable!()
    };
    let c = centroid(&m, s).unwrap();
    // Area 3 = unit squares at (.5,.5), (1.5,.5), (.5,1.5) ⇒ centroid (5/6, 5/6).
    assert!(close(c[0], 5.0 / 6.0) && close(c[1], 5.0 / 6.0), "{c:?}");
    assert!(close(c[2], 1.5), "{c:?}");
}

/// A cavity carries the opposite sign, so an off-centre void must push the
/// centroid away from it. Dropping that sign is invisible on a centred void.
#[test]
fn an_off_centre_void_pushes_the_centroid_away() {
    let mut m = Model::new();
    let outer = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [10.0; 3]);
    let inner = nacre_ops::fixtures::cuboid(&mut m, [1.0; 3], [3.0, 3.0, 3.0]);
    let r = nacre_ops::boolean(&mut m, nacre_ops::BoolKind::Cut, outer, inner).unwrap();
    assert_eq!(r.len(), 1);
    let c = centroid(&m, r[0]).unwrap();
    // (1000·5 − 8·2)/992 on every axis: the void at (2,2,2) drags the rest up.
    let want = (1000.0 * 5.0 - 8.0 * 2.0) / 992.0;
    assert!(
        want > 5.0,
        "the void must be off-centre for this to prove anything"
    );
    for i in 0..3 {
        assert!(close(c[i], want), "axis {i}: {} vs {want}", c[i]);
    }
}

/// The centroid's three coordinates against `want`, each by [`close`].
fn centroid_is(m: &Model, s: Handle<Solid>, want: [f64; 3]) {
    let c = centroid(m, s).unwrap();
    for i in 0..3 {
        assert!(close(c[i], want[i]), "axis {i}: {c:?} vs {want:?}");
    }
}

/// The edge leaving a ring vertex: straight, or an arc of `turns` quarter turns about a centre.
type Leaving = Option<([f64; 2], i32)>;

/// One ring of a sketch: `(vertex, edge from it)` pairs.
fn ring(steps: &[([f64; 2], Leaving)]) -> nacre_ops::Ring2d {
    let rat = |p: [f64; 2]| p.map(|x| nacre_exact::Rat::from_decimal(x).unwrap());
    let (mut vertices, mut edges) = (Vec::new(), Vec::new());
    for &(at, arc) in steps {
        vertices.push(rat(at));
        edges.push(match arc {
            None => nacre_ops::Edge2d::Line,
            Some((centre, turns)) => {
                nacre_ops::arc_turns_rat(rat(centre), rat(at), turns)
                    .unwrap()
                    .0
            }
        });
    }
    nacre_ops::Ring2d::new(vertices, edges).unwrap()
}

/// `ring` extruded `dist` up from `z = 0`.
fn prism(m: &mut Model, r: nacre_ops::Ring2d, dist: f64) -> Handle<Solid> {
    let op = Operation::Extrude {
        frame: SketchFrame::world(m, Axis::Z),
        profile: nacre_ops::from_paths(vec![r]).unwrap().remove(0),
        dist,
    };
    let OpOutput::Extrude { solid, .. } = apply(m, &op).unwrap() else {
        unreachable!()
    };
    solid
}

/// The plate `[0, 10]² × [0, 2]` with its corner `(10, 10)` rounded to radius 3.
fn rounded_corner_plate(m: &mut Model) -> Handle<Solid> {
    let r = ring(&[
        ([0.0, 0.0], None),
        ([10.0, 0.0], None),
        ([10.0, 7.0], Some(([7.0, 7.0], 1))),
        ([7.0, 10.0], None),
        ([0.0, 10.0], None),
    ]);
    prism(m, r, 2.0)
}

/// [`rounded_corner_plate`]'s centroid: the plate, less the corner square `[7, 10]²`, plus the
/// quarter disk about `(7, 7)`, whose centroid stands `4r/(3π)` off each of its edges.
fn rounded_corner_centroid() -> [f64; 3] {
    let quarter = 9.0 * PI / 4.0;
    let area = 100.0 - 9.0 + quarter;
    let xy = (100.0 * 5.0 - 9.0 * 8.5 + quarter * (7.0 + 4.0 / PI)) / area;
    [xy, xy, 1.0]
}

/// A plain cylinder's centroid is its axis's midpoint, and so is its side's — on the axis because
/// the band is whole.
#[test]
fn a_cylinders_centroid_is_its_axis_midpoint() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([1.0, -2.0, 3.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        2.0,
        5.0,
    )
    .solid;
    centroid_is(&m, s, [1.0, -2.0, 5.5]);
    let sides: Vec<_> = (m.shell(m.solid(s).outer).faces.iter())
        .map(|&f| face_props(&m, f).unwrap())
        .filter(|f| f.normal.is_none())
        .collect();
    let [side] = sides[..] else {
        panic!("one side")
    };
    assert!(close(side.area, 20.0 * PI), "{side:?}");
    let at = side.centroid - Point3::from_array([1.0, -2.0, 5.5]);
    assert!(at.norm() < 1e-14, "{side:?}");
}

/// **A cut band, symmetric about one axis.** The half disk of radius 2 about the origin on
/// `y ≥ 0`: its centroid stands `4r/(3π)` off the chord.
#[test]
fn a_half_disk_prisms_centroid_stands_off_its_chord() {
    let mut m = Model::new();
    let r = ring(&[([2.0, 0.0], Some(([0.0, 0.0], 2))), ([-2.0, 0.0], None)]);
    let s = prism(&mut m, r, 3.0);
    centroid_is(&m, s, [0.0, 8.0 / (3.0 * PI), 1.5]);
}

/// **A whole band facing its axis, as an inner loop.** The plate `[0, 10]² × [0, 2]` with a bore
/// of radius 1 at `(3, 4)`: the plate's moment less the bore's.
#[test]
fn a_bore_off_centre_pulls_the_centroid_away() {
    let mut m = Model::new();
    let plate = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [10.0, 10.0, 2.0]);
    let bore = nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array([3.0, 4.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        4.0,
    )
    .solid;
    let r = nacre_ops::boolean(&mut m, nacre_ops::BoolKind::Cut, plate, bore).unwrap();
    assert_eq!(r.len(), 1);
    let (vp, vb) = (200.0, 2.0 * PI);
    let off = |p: f64, b: f64| (vp * p - vb * b) / (vp - vb);
    centroid_is(&m, r[0], [off(5.0, 3.0), off(5.0, 4.0), 1.0]);
    // The bore's wall adds to the surface though it faces its axis.
    let area = mass_props(&m, r[0]).unwrap().area;
    assert!(close(area, 2.0 * (100.0 - PI) + 80.0 + 4.0 * PI), "{area}");
}

/// **A cut band facing away from its axis.** The quarter of a fillet: the arc runs a quarter turn
/// from `ref_dir`'s side, so no symmetry zeroes the band's off-axis moments.
#[test]
fn a_rounded_corners_centroid_counts_the_quarter_disk() {
    let mut m = Model::new();
    let s = rounded_corner_plate(&mut m);
    centroid_is(&m, s, rounded_corner_centroid());
}

/// **A cut band facing its axis.** The plate `[0, 10]² × [0, 2]` with its corner `(0, 0)` cut
/// away by a cylinder of radius 3 on the corner's edge: the quarter disk's moment comes off.
#[test]
fn a_corner_cut_by_a_cylinder_loses_the_quarter_disk() {
    let mut m = Model::new();
    let plate = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [10.0, 10.0, 2.0]);
    let tool = nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0, 0.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        3.0,
        4.0,
    )
    .solid;
    let r = nacre_ops::boolean(&mut m, nacre_ops::BoolKind::Cut, plate, tool).unwrap();
    assert_eq!(r.len(), 1);
    let quarter = 9.0 * PI / 4.0;
    let xy = (100.0 * 5.0 - quarter * (4.0 / PI)) / (100.0 - quarter);
    centroid_is(&m, r[0], [xy, xy, 1.0]);
}

/// **The centroid moves with the solid.** The rounded plate turned 37° about `z` through
/// `(1, 2, 0)` — a cylinder the turn leaves with no world statement — has the turned centroid.
#[test]
fn a_turned_curved_solids_centroid_turns_with_it() {
    use nacre_exact::{Angle, Isometry, Rat, Rotation};
    let mut m = Model::new();
    let s = rounded_corner_plate(&mut m);
    let Ok(OpOutput::Transform { solid }) = apply(
        &mut m,
        &Operation::Transform {
            solid: s,
            isometry: Isometry::rotation(Rotation {
                axis: Axis::Z,
                pivot: [Rat::from_int(1), Rat::from_int(2), Rat::from_int(0)],
                angle: Angle::from_deg(Rat::from_int(37)).unwrap(),
            }),
        },
    ) else {
        panic!("the turn")
    };
    let [x, y, z] = rounded_corner_centroid();
    let (sn, cs) = 37f64.to_radians().sin_cos();
    let (dx, dy) = (x - 1.0, y - 2.0);
    centroid_is(
        &m,
        solid,
        [1.0 + cs * dx - sn * dy, 2.0 + sn * dx + cs * dy, z],
    );
}

/// A `2·hw` square centred on a `size` cube's lid.
///
/// **On a lid these are world coordinates.** The sketch origin is the world origin projected
/// onto the face's plane and the axes are `u = +x_hat`, `v = +y_hat`, so a frame point `(a, b)`
/// is world `(a, b, size)`.
fn centred_on_the_lid(size: f64, hw: f64) -> Profile2d {
    let (cx, cy) = (0.5 * size, 0.5 * size);
    Profile2d::polygon(
        [
            [cx - hw, cy + hw],
            [cx - hw, cy - hw],
            [cx + hw, cy - hw],
            [cx + hw, cy + hw],
        ]
        .iter()
        .map(|&p| Point2::from_array(p))
        .collect(),
    )
    .unwrap()
}

/// Pad a `2·hw` square boss of height `dist` on a `size` cube's top face,
/// returning the padded solid's mass.
fn cube_then_pad(size: f64, hw: f64, dist: f64) -> MassProps {
    let sq = |s: f64| {
        Profile2d::polygon(
            [[0.0, 0.0], [s, 0.0], [s, s], [0.0, s]]
                .iter()
                .map(|&p| Point2::from_array(p))
                .collect(),
        )
        .unwrap()
    };
    let mut m = Model::new();
    let __w1 = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { faces, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame: __w1,
            profile: sq(size),
            dist: size,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let boss = centred_on_the_lid(size, hw);
    let solid = nacre_ops::fixtures::pad(&mut m, faces[1], boss, dist)
        .unwrap()
        .solid();
    mass_props(&m, solid).unwrap()
}

#[test]
fn pad_boss_mass() {
    // Unit cube + a 0.4-square boss (area 0.16, perimeter 1.6) of height 0.5.
    // Volume = 1 + 0.16·0.5 = 1.08; area = 6 + 1.6·0.5 = 6.8. This is the
    // *absolute* test of the inner-loop subtraction (the hole is not filled).
    let m = cube_then_pad(1.0, 0.2, 0.5);
    assert!(close(m.volume, 1.08), "vol {}", m.volume);
    assert!(close(m.area, 6.8), "area {}", m.area);
}

/// Carve a `2·hw` square pocket of depth `dist` into a `size` cube's top face.
fn cube_then_pocket(size: f64, hw: f64, dist: f64) -> MassProps {
    let sq = |s: f64| {
        Profile2d::polygon(
            [[0.0, 0.0], [s, 0.0], [s, s], [0.0, s]]
                .iter()
                .map(|&p| Point2::from_array(p))
                .collect(),
        )
        .unwrap()
    };
    let mut m = Model::new();
    let __w0 = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { faces, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame: __w0,
            profile: sq(size),
            dist: size,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    let pocket = centred_on_the_lid(size, hw);
    let solid = nacre_ops::fixtures::pocket(&mut m, faces[1], pocket, dist)
        .unwrap()
        .solid();
    mass_props(&m, solid).unwrap()
}

#[test]
fn pocket_mass() {
    // Unit cube − a 0.4-square pocket of depth 0.5. Volume = 1 − 0.16·0.5 =
    // 0.92 (the inward walls contribute negatively); area = 6 + 1.6·0.5 = 6.8
    // (same as the boss). Exercises the hole subtraction with inward walls.
    let m = cube_then_pocket(1.0, 0.2, 0.5);
    assert!(close(m.volume, 0.92), "vol {}", m.volume);
    assert!(close(m.area, 6.8), "area {}", m.area);
}

/// Build a hollow solid: an `outer`-cube with a concentric `inner`-cube void,
/// the inner cube's shell reversed inward. Returns its mass.
fn cube_in_cube(min: Point3, outer: f64, inner: f64) -> MassProps {
    let mut m = Model::new();
    let ext = |s: f64| Vector3::from_array([s, s, s]);
    // Floor and height: a corner plus a random size differs from that corner by no decimal an
    // f64 need carry.
    let on = |m: &mut Model, lo: Point3, size: f64| {
        let [x, y, z] = lo.as_array();
        nacre_ops::fixtures::cuboid_on(m, [x, y], [x + size, y + size], z, size)
    };
    let a = on(&mut m, min, outer);
    let gap = 0.5 * (outer - inner); // centered ⇒ strictly interior on all sides
    let inner_min = min + ext(gap);
    let b = on(&mut m, inner_min, inner);

    let b_outer = m.solid(b).outer;
    let void = m.reversed_shell(b_outer);
    let a_outer = m.solid(a).outer;
    let hollow = m.push_solid(Solid {
        outer: a_outer,
        cavities: vec![void],
    });
    m.restore_live(vec![hollow]); // supersede the two source cubes
    mass_props(&m, hollow).unwrap()
}

#[test]
fn cube_in_cube_subtracts_the_void() {
    // 4-cube with a concentric 2-cube void: V = 4³ − 2³ = 56; total surface
    // = outer 6·4² + void 6·2² = 96 + 24 = 120 (both surfaces bound material).
    let props = cube_in_cube(Point3::origin(), 4.0, 2.0);
    assert!(close(props.volume, 56.0), "vol {}", props.volume);
    assert!(close(props.area, 120.0), "area {}", props.area);
}

/// Unsigned area of a 2D polygon (independent check for the concave test).
fn shoelace(pts: &[[f64; 2]]) -> f64 {
    let mut two_area = 0.0;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        two_area += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * two_area.abs()
}

// --- proptest ---

use proptest::prelude::*;

fn wide_point() -> impl Strategy<Value = Point3> {
    prop::array::uniform3(-1e6f64..1e6).prop_map(Point3::from_array)
}

proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// Random box, possibly far from the origin — exercises the R
    /// cancellation guard as well as the polygon path.
    #[test]
    fn prop_cuboid_mass(
        min in wide_point(),
        a in 0.1f64..1e3, b in 0.1f64..1e3, c in 0.1f64..1e3,
    ) {
        // Floor and height, as drawn: two random corners differ by no decimal an f64 carries.
        let [x, y, z] = min.as_array();
        let mut m = Model::new();
        let s = nacre_ops::fixtures::cuboid_on(&mut m, [x, y], [x + a, y + b], z, c);
        let props = mass_props(&m, s).unwrap();
        prop_assert!(close(props.volume, a * b * c), "vol {} vs {}", props.volume, a*b*c);
        prop_assert!(close(props.area, 2.0 * (a*b + b*c + c*a)), "area {}", props.area);
    }

    /// Random cylinder with an arbitrary axis direction — exercises the
    /// non-axis-aligned frame, the lateral sign, and the 2π band height.
    #[test]
    fn prop_cylinder_mass(
        base in wide_point(),
        dir in prop::array::uniform3(-1e3f64..1e3)
            .prop_map(Vector3::from_array)
            .prop_filter("axis must be clearly nonzero", |v| v.norm() > 1e-3),
        r in 0.5f64..10.0, h in 0.5f64..1e3,
    ) {
        let mut m = Model::new();
        let s = nacre_ops::fixtures::cylinder(&mut m, base, dir, r, h).solid;
        let props = mass_props(&m, s).unwrap();
        prop_assert!(close(props.volume, PI * r * r * h), "vol {} vs {}", props.volume, PI*r*r*h);
        prop_assert!(close(props.area, 2.0 * PI * r * (r + h)), "area {}", props.area);
        let c = centroid(&m, s).unwrap();
        let mid = base + dir * (0.5 * h / dir.norm());
        for i in 0..3 {
            prop_assert!(close(c[i], mid[i]), "axis {i}: {c:?} vs {mid:?}");
        }
    }

    /// A boss adds `A_p·dist` of volume and `P·dist` of surface (the top hole
    /// area cancels the boss cap). For a `2·hw` square: `A_p = 4hw²`, `P = 8hw`.
    /// This absolutely exercises the inner-loop subtraction (uncancelled hole).
    #[test]
    fn prop_pad_volume(size in 1.0f64..5.0, hw in 0.05f64..0.3, dist in 0.1f64..5.0) {
        let m = cube_then_pad(size, hw, dist);
        let vol = size * size * size + 4.0 * hw * hw * dist;
        let area = 6.0 * size * size + 8.0 * hw * dist;
        prop_assert!(close(m.volume, vol), "vol {} vs {}", m.volume, vol);
        prop_assert!(close(m.area, area), "area {} vs {}", m.area, area);
    }

    /// A pocket *removes* `A_p·dist` of volume (inward walls) while adding the
    /// same `P·dist` of surface as a boss. `dist ≤ 0.9 < size` keeps it blind.
    #[test]
    fn prop_pocket_volume(size in 1.0f64..5.0, hw in 0.05f64..0.3, dist in 0.1f64..0.9) {
        let m = cube_then_pocket(size, hw, dist);
        let vol = size * size * size - 4.0 * hw * hw * dist;
        let area = 6.0 * size * size + 8.0 * hw * dist;
        prop_assert!(close(m.volume, vol), "vol {} vs {}", m.volume, vol);
        prop_assert!(close(m.area, area), "area {} vs {}", m.area, area);
    }

    /// A concentric cube void of any interior size: V = outer³ − inner³, and
    /// the total surface is the sum of both. `min` ranges far from the origin
    /// to exercise the R-cancellation guard over the *full* (outer + void)
    /// boundary, not just the outer shell.
    #[test]
    fn prop_cube_in_cube(
        min in wide_point(),
        outer in 2.0f64..1e3,
        ratio in 0.1f64..0.85,
    ) {
        let inner = outer * ratio;
        let props = cube_in_cube(min, outer, inner);
        let vol = outer * outer * outer - inner * inner * inner;
        let area = 6.0 * (outer * outer + inner * inner);
        prop_assert!(close(props.volume, vol), "vol {} vs {}", props.volume, vol);
        prop_assert!(close(props.area, area), "area {} vs {}", props.area, area);
    }
}

/// A solid whose outer shell reaches no vertex has no reference point, and the three whole-solid
/// measures refuse it alike (`UnsupportedBoundary`) rather than index into an empty list. No
/// operation builds one — the push doors assert against it — so the planting doors stand in.
#[test]
fn a_solid_with_no_vertex_is_refused_by_every_whole_solid_measure() {
    let mut m = Model::new();
    let s = nacre_ops::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let some_face = m.shell(m.solid(s).outer).faces[0];
    let mut bare = m.face(some_face).clone();
    bare.outer.half_edges.clear();
    bare.inner.clear();
    let bare = m.push_face_unchecked(bare);
    // No face at all, and one face whose loops are empty.
    for faces in [vec![], vec![bare]] {
        let outer = m.push_shell_unchecked(nacre_topo::Shell { faces });
        let solid = m.push_solid_unlisted(Solid {
            outer,
            cavities: vec![],
        });
        assert!(matches!(
            mass_props(&m, solid),
            Err(PropsError::UnsupportedBoundary)
        ));
        assert!(matches!(
            centroid(&m, solid),
            Err(PropsError::UnsupportedBoundary)
        ));
        assert!(matches!(
            bounds(&m, solid),
            Err(PropsError::UnsupportedBoundary)
        ));
    }
}

/// `(volume, area, centroid)` of a solid beside what they are, at the solid's own size.
fn measures(m: &Model, s: Handle<Solid>, want: (f64, f64, [f64; 3]), size: f64, off: f64) {
    let (got, at) = (mass_props(m, s).unwrap(), centroid(m, s).unwrap());
    let (v, a) = (got.volume / want.0 - 1.0, got.area / want.1 - 1.0);
    assert!(v.abs() < off && a.abs() < off, "{want:?}: {got:?}");
    for i in 0..3 {
        assert!((at[i] - want.2[i]).abs() < off * size, "{want:?}: {at:?}");
    }
}

/// **A small piece of a large cylinder is measured at its own size**: what a unit-thick block
/// `x ∈ [−4, 4]`, `y ∈ [¼, 1¼]` shares with a cylinder whose side passes the origin. The integrals
/// over the arc `x(y) = √(r² − y²) − r` are its series; the term left out is under `1/r⁵`.
#[test]
fn a_small_piece_of_a_large_cylinder_is_measured_at_its_own_size() {
    let power = |k: i32| (1.25f64.powi(k + 1) - 0.25f64.powi(k + 1)) / f64::from(k + 1);
    for r in [1e3, 1e5, 1e7, 1e9] {
        let mut m = Model::new();
        let axis = Vector3::from_array([0.0, 0.0, 1.0]);
        let base = Point3::from_array([-r, 0.0, -1.0]);
        let rod = nacre_ops::fixtures::cylinder(&mut m, base, axis, r, 3.0).solid;
        let block = nacre_ops::fixtures::cuboid(&mut m, [-4.0, 0.25, 0.0], [4.0, 1.25, 1.0]);
        let s = nacre_ops::boolean(&mut m, nacre_ops::BoolKind::Common, rod, block).unwrap()[0];

        let x = |y: f64| -y * y / (2.0 * r) - y.powi(4) / (8.0 * r.powi(3));
        let cap = 4.0 - power(2) / (2.0 * r) - power(4) / (8.0 * r.powi(3));
        let first = [
            (power(4) / (4.0 * r * r) + power(6) / (8.0 * r.powi(4)) - 16.0) / 2.0,
            4.0 * power(1) - power(3) / (2.0 * r) - power(5) / (8.0 * r.powi(3)),
        ];
        let arc = 1.0 + power(2) / (2.0 * r * r) + 3.0 * power(4) / (8.0 * r.powi(4));
        let arc_first = [
            -power(2) / (2.0 * r) - 3.0 * power(4) / (8.0 * r.powi(3)),
            power(1) + power(3) / (2.0 * r * r) + 3.0 * power(5) / (8.0 * r.powi(4)),
        ];
        let area = 2.0 * cap + arc + 1.0 + (4.0 + x(0.25)) + (4.0 + x(1.25));
        let at = [first[0] / cap, first[1] / cap, 0.5];
        measures(&m, s, (cap, area, at), 1.0, 1e-14);

        for f in m.shell(m.solid(s).outer).faces.clone() {
            let got = face_props(&m, f).unwrap();
            let (area, at) = match got.normal {
                None => (arc, [arc_first[0] / arc, arc_first[1] / arc]),
                Some(n) if n[2] != 0.0 => (cap, [at[0], at[1]]),
                Some(_) => continue,
            };
            assert!((got.area / area - 1.0).abs() < 1e-14, "{r}: {got:?}");
            for i in 0..2 {
                assert!((got.centroid[i] - at[i]).abs() < 1e-14, "{r}: {got:?}");
            }
        }
    }
}

/// **A solid is measured as well far from the origin as at it**, where its corners are exact
/// numbers in both places: a thin rod, a collar at the far end of a long shaft, and half a rod
/// cut on a slant, whose rims are an arc of a circle and one of an ellipse.
#[test]
fn a_measure_does_not_know_how_far_the_solid_is() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    let axis = Vector3::from_array([0.0, 0.0, 1.0]);
    for o in [[0.0; 3], [1e8, -3e7, 5e7], [1e12, 2e12, -1e12]] {
        let from = |x: f64, y: f64, z: f64| [o[0] + x, o[1] + y, o[2] + z];
        let far = o.iter().fold(0.0f64, |far, c| far.max(c.abs()));
        let mut m = Model::new();
        let rod = |m: &mut Model, z: f64, r: f64, h: f64| {
            fixtures::cylinder(m, Point3::from_array(from(0.0, 0.0, z)), axis, r, h).solid
        };
        let (r, h) = (0.0009765625, 1e6);
        let thin = rod(&mut m, 0.0, r, h);
        let want = (
            PI * r * r * h,
            2.0 * PI * r * (r + h),
            from(0.0, 0.0, h / 2.0),
        );
        measures(&m, thin, want, h + far, 4e-15);

        let [shaft, collar] =
            [(0.0, 1.0, h), (h - 1.0, 2.0, 1.0)].map(|(z, r, h)| rod(&mut m, z, r, h));
        let s = boolean(&mut m, BoolKind::Fuse, shaft, collar).unwrap()[0];
        let volume = h + 3.0;
        let z = (h * h / 2.0 + 3.0 * (h - 0.5)) / volume;
        let want = (PI * volume, PI * (2.0 * h + 10.0), from(0.0, 0.0, z));
        measures(&m, s, want, h + far, 4e-15);

        if far > 1e9 {
            continue; // a box there trips a debug assertion of its own
        }
        // The half `x ≥ 0` of a unit rod from `z = −12` up to the plane `z = 5x`.
        let slanted = rod(&mut m, -12.0, 1.0, 24.0);
        let [z, x] = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]].map(Vector3::from_array);
        let sketch = SketchPlane::from_axes(Point3::from_array(from(0.0, -2.0, 0.0)), z, x);
        let def = DatumDef::Stated(sketch);
        let Ok(OpOutput::DatumPlane { frame, .. }) = apply(&mut m, &Operation::DatumPlane { def })
        else {
            panic!("a datum")
        };
        let below = [[-24.0, 0.0], [-24.0, 2.0], [10.0, 2.0], [0.0, 0.0]].map(Point2::from_array);
        let profile = Profile2d::polygon(below.to_vec()).unwrap();
        let dist = 4.0;
        let wedge = Operation::Extrude {
            frame,
            profile,
            dist,
        };
        let Ok(OpOutput::Extrude { solid: wedge, .. }) = apply(&mut m, &wedge) else {
            panic!("a wedge")
        };
        let s = boolean(&mut m, BoolKind::Common, slanted, wedge).unwrap()[0];
        let volume = 6.0 * PI + 10.0 / 3.0;
        let area = PI / 2.0 * (1.0 + 26f64.sqrt()) + 24.0 + 12.0 * PI + 10.0;
        let x = (8.0 + 5.0 * PI / 8.0) / volume;
        let z = (36.0 * PI + 40.0 + 25.0 * PI / 16.0) / volume - 12.0;
        measures(&m, s, (volume, area, from(x, 0.0, z)), 12.0 + far, 4e-15);
    }
}

/// **An arc a hair from the whole turn has its own middle**: a unit rod with a slot of width `w`
/// cut in from one side, off the axis, so that neither the rim's chord nor its ends say where the
/// arc's middle is but by their distance from the axis.
#[test]
fn a_rod_with_a_thin_slot_is_measured() {
    use nacre_ops::{BoolKind, boolean, fixtures};
    for w in [1e-3, 1e-6, 1e-9, 1e-12] {
        let mut m = Model::new();
        let axis = Vector3::from_array([0.0, 0.0, 1.0]);
        let rod = fixtures::cylinder(&mut m, Point3::origin(), axis, 1.0, 1.0).solid;
        let (a, b): (f64, f64) = (0.3, 0.3 + w);
        let slot = fixtures::cuboid(&mut m, [0.0, a, -1.0], [2.0, b, 2.0]);
        let s = boolean(&mut m, BoolKind::Cut, rod, slot).unwrap()[0];
        let half = |y: f64| (y * (1.0 - y * y).sqrt() + y.asin()) / 2.0;
        let volume = PI - (half(b) - half(a));
        let x = ((b - b.powi(3) / 3.0) - (a - a.powi(3) / 3.0)) / 2.0;
        let y = ((1.0 - a * a).powf(1.5) - (1.0 - b * b).powf(1.5)) / 3.0;
        let at = [-x / volume, -y / volume, 0.5];
        let area = 2.0 * volume
            + (2.0 * PI - (b.asin() - a.asin()))
            + (1.0 - a * a).sqrt()
            + (1.0 - b * b).sqrt()
            + w;
        measures(&m, s, (volume, area, at), 1.0, 4e-15);
    }
}

/// **A rod that ends in the side of a large cylinder is measured at its own size**: the piece of a
/// rod along `x` outside a cylinder whose axis is its radius `R` away, about `z` through
/// `(−0.8R, −0.6R)`, so the curve the two share is about the origin.
#[test]
fn a_rod_cut_off_by_a_large_cylinder_is_measured_at_its_own_size() {
    let far = 3.0;
    for big in [5e1, 5e3, 5e6, 5e9] {
        // Where the large cylinder is at that `y`, and what its side's area is there per area
        // across `x`; the means over the rod's disk are sums round `y = sin t`, smooth there.
        let x = |y: f64| -(y * y / big + 1.2 * y) / ((1.0 - (y / big + 0.6).powi(2)).sqrt() + 0.8);
        let n = 64;
        let over_disk = |f: &dyn Fn(f64) -> f64| -> f64 {
            (0..n)
                .map(|i| ((f64::from(i) + 0.5) * TAU / f64::from(n)).sin_cos())
                .map(|(s, c)| c * c * f(s) * TAU / f64::from(n))
                .sum()
        };
        let round = |f: &dyn Fn(f64) -> f64| -> f64 {
            (0..n)
                .map(|i| ((f64::from(i) + 0.5) * TAU / f64::from(n)).sin())
                .map(|s| f(s) * TAU / f64::from(n))
                .sum()
        };
        let volume = over_disk(&|y| far - x(y));
        let slope = |y: f64| 1.0 / (1.0 - (y / big + 0.6).powi(2)).sqrt();
        let area = PI + round(&|y| far - x(y)) + over_disk(&slope);
        let center = [
            over_disk(&|y| (far * far - x(y) * x(y)) / 2.0) / volume,
            over_disk(&|y| y * (far - x(y))) / volume,
            0.0,
        ];
        let mut m = Model::new();
        let v = Vector3::from_array;
        let (along_x, along_z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let mut cylinder = |p: [f64; 3], axis, seam, r, h| {
            let p = Point3::from_array(p);
            nacre_ops::fixtures::cylinder_with_seam(&mut m, p, v(axis), v(seam), r, h).solid
        };
        let rod = cylinder([-3.0, 0.0, 0.0], along_x, along_z, 1.0, 3.0 + far);
        let large = cylinder([-0.8 * big, -0.6 * big, -2.0], along_z, along_x, big, 4.0);
        let s = nacre_ops::boolean(&mut m, nacre_ops::BoolKind::Cut, rod, large).unwrap()[0];
        measures(&m, s, (volume, area, center), 1.0, 4e-15);
    }
}

/// **A face keeps its own precision where the solid stands at an angle no `f64` holds**: a rod with
/// one end in the side of a large cylinder, both ways round, and the same solid turned by 30°.
#[test]
fn turning_a_solid_turns_the_centroids_of_its_faces() {
    use nacre_exact::{Angle, Isometry, Rat, Rotation};
    use nacre_ops::{BoolKind, boolean, fixtures::cylinder};
    let isometry = Isometry::rotation(Rotation {
        axis: Axis::Z,
        pivot: [1, 2, 3].map(Rat::from_int),
        angle: Angle::from_deg(Rat::from_int(30)).unwrap(),
    });
    for big in [5e1, 5e4, 5e9, 5e12] {
        for large_first in [false, true] {
            let mut m = Model::new();
            let v = Vector3::from_array;
            let mut rod = |p: [f64; 3], axis, r, h| {
                cylinder(&mut m, Point3::from_array(p), v(axis), r, h).solid
            };
            let small = rod([-8.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 16.0);
            let large = rod([-big, 0.0, -16.0], [0.0, 0.0, 1.0], big, 32.0);
            let (a, b) = if large_first {
                (large, small)
            } else {
                (small, large)
            };
            let solid = boolean(&mut m, BoolKind::Common, a, b).unwrap()[0];
            let faces = |m: &Model, s| -> Vec<FaceProps> {
                let faces = &m.shell(m.solid(s).outer).faces;
                faces.iter().map(|&f| face_props(m, f).unwrap()).collect()
            };
            let before = faces(&m, solid);
            let turn = Operation::Transform { solid, isometry };
            let Ok(OpOutput::Transform { solid: turned }) = apply(&mut m, &turn) else {
                panic!("a turn")
            };
            let after = faces(&m, turned);
            assert_eq!([before.len(), after.len()], [3, 3]);
            for (was, is) in before.iter().zip(&after) {
                let at = Point3::from_array(isometry.point_approx(was.centroid.as_array()));
                assert!(
                    (is.area / was.area - 1.0).abs() < 4e-15,
                    "{big}: {was:?} {is:?}"
                );
                assert!((is.centroid - at).norm() < 1e-14, "{big}: {was:?} {is:?}");
            }
        }
    }
}
