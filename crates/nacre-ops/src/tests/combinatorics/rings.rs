use super::*;

/// **A list that ran out is named by the cause a later witness could not have cured** — the
/// gate's undecidedness over a value that could not be formed over a graze, and nothing asked at
/// all is no witness. The two roads that try witnesses in turn (`nesting::inside`,
/// `assembly::grouping`) both raise this name. Each row's expected name is written by hand.
#[test]
fn a_witness_list_runs_out_by_its_strongest_cause() {
    use RejectReason::{CylinderGateUndecided, NoClearRay, RingHasNoWitness, WitnessNotRational};
    let named = |said: &[Said]| {
        let mut t = WitnessTally::default();
        for s in said {
            t.note(s);
        }
        t.reason()
    };
    assert_eq!(named(&[]), RingHasNoWitness);
    assert_eq!(named(&[Said::Abstain]), NoClearRay);
    assert_eq!(named(&[Said::Abstain, Said::Unformed]), WitnessNotRational);
    assert_eq!(
        named(&[Said::Unformed, Said::Silent, Said::Abstain]),
        CylinderGateUndecided
    );
    assert_eq!(named(&[Said::Silent]), CylinderGateUndecided);
    // A deciding answer counts for nothing: the caller acts on it instead.
    assert_eq!(named(&[Said::In, Said::Out]), RingHasNoWitness);
}

/// **A rational point against a ring is one reading, and a straight ring too short to bound
/// anything is refused by name** ([`rational_point_in_ring`]). On the top `z = 10` of the box
/// `[0, 10]³` (beside a second box, so the table is a boolean's): the square of its four walls holds
/// `(5, 5)`, not `(12, 5)`, and a point on its edge abstains; the ring that runs along `y = 0` and
/// back is two straight edges, which the polygon walk would read as `Outside` by contract.
#[test]
fn a_straight_ring_of_two_edges_is_refused_and_a_square_is_read() {
    use nacre_math::Point3;
    let mut m = Model::new();
    let a = crate::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = crate::fixtures::cuboid(&mut m, [5.0, 5.0, 5.0], [15.0, 15.0, 15.0]);
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b)
        .expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let class = |p: [[f64; 3]; 3]| {
        (0..setup.geom.len())
            .find(|&wc| {
                p.iter().all(|q| {
                    setup.geom[wc]
                        .plane
                        .signed_distance(Point3::from_array(*q))
                        .abs()
                        < 1e-9
                })
            })
            .expect("a class through the points")
    };
    let top = class([[0.0, 0.0, 10.0], [1.0, 0.0, 10.0], [0.0, 1.0, 10.0]]);
    let x0 = class([[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let x10 = class([[10.0, 0.0, 0.0], [10.0, 1.0, 0.0], [10.0, 0.0, 1.0]]);
    let y0 = class([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
    let y10 = class([[0.0, 10.0, 0.0], [1.0, 10.0, 0.0], [0.0, 10.0, 1.0]]);
    let corner = |wall: usize, pin: usize| NodeId::three_planes(Canon3::three([top, wall, pin]));
    let edge = |wall: usize, from: usize, to: usize| RingEdge {
        node: corner(wall, from),
        to: corner(wall, to),
        carrier: Carrier::Plane { wall, sense: None },
        from_h: EndPin::Class(from),
        to_h: EndPin::Class(to),
    };
    let square = [
        edge(y0, x0, x10),
        edge(x10, y0, y10),
        edge(y10, x10, x0),
        edge(x0, y10, y0),
    ];
    let at = |p: [i128; 3]| p.map(nacre_exact::Rat::from_int);
    let read = |p: [i128; 3], ring: &[RingEdge]| {
        rational_point_in_ring(&jd, &setup.cyls, top, &at(p), ring)
    };
    assert!(matches!(read([5, 5, 10], &square), Ok(Said::In)));
    assert!(matches!(read([12, 5, 10], &square), Ok(Said::Out)));
    assert!(matches!(read([10, 5, 10], &square), Ok(Said::Abstain)));
    let there_and_back = [edge(y0, x0, x10), edge(y0, x10, x0)];
    assert!(matches!(
        read([5, 5, 10], &there_and_back),
        Err(BoolError::Rejected {
            reason: RejectReason::DegenerateRing,
            ..
        })
    ));
}

/// **A cylinder table of `z` cylinders through the origin**, one per radius, each up to `z = 3` —
/// the world statements the hand-built rings of these tests are named on, with no gate record.
fn z_cylinder_table(radii: &[f64]) -> Vec<crate::planes::WorkingCyl> {
    use nacre_math::{Point3, Vector3};
    let mut m = Model::new();
    radii
        .iter()
        .map(|&r| {
            let boss = crate::fixtures::cylinder(
                &mut m,
                Point3::from_array([0.0, 0.0, 0.0]),
                Vector3::from_array([0.0, 0.0, 1.0]),
                r,
                3.0,
            );
            let surf = m.face(boss.lateral).surface;
            let def = m.world_cylinder_rat(surf).expect("a world cylinder");
            let Some(realized) = m.surface_cache(surf).cylinder() else {
                panic!("a cylinder")
            };
            crate::planes::WorkingCyl {
                surf,
                def,
                realized: *realized,
                solids: [true, false],
                shared: Vec::new(),
                grazed: Vec::new(),
                records: Vec::new(),
                boxes: Vec::new(),
                parting: Vec::new(),
                through: Vec::new(),
                crossings: Vec::new(),
            }
        })
        .collect()
}

/// **A cap disk is read like any face: its circle bounds it, and a line tangent to that circle
/// touches it.** A disk of radius 1 about the `z` axis on the plane `z = 3`, and segments of the
/// lines `x = d` on that plane from `y = −2` to `y = 2` (or to `y = −1.5`): the chord `x = 0.5`
/// crosses the disk, the line `x = 2` misses it, the segment that stops at `y = −1.5` ends before
/// the circle, and the line `x = 1` touches the circle at `(1, 0, 3)` — a point of the disk's
/// closed region inside the segment that no vertex names.
#[test]
fn a_segment_meets_a_cap_disk_across_its_chord_or_at_its_tangent_point() {
    use nacre_exact::Rat;
    let ri = Rat::from_int;
    let cyls = z_cylinder_table(&[1.0]);
    let def = cyls[0].def.clone();
    let disk = CompFace {
        surf: CompSurf::Plane(0),
        outer: BoundEdges::Circle(Box::new(def.clone())),
        inner: Vec::new(),
    };
    for (x0, x1, y1, want) in [
        (0.5, 2.0, 2.0, [true, false]),
        (0.5, 2.0, -1.5, [false, false]),
        (1.0, 3.0, 2.0, [true, false]),
    ] {
        let mut m = Model::new();
        let block = crate::fixtures::cuboid(&mut m, [x0, -2.0, 1.0], [x1, y1, 3.0]);
        let rows = crate::planes::collect_planes::<nacre_exact::Rat>(&m, block)
            .expect("the block's face table");
        let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
        let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
        let jd = crate::planes::test_judge(&planes);
        // The class whose plane is `x_k = d`.
        let class = |k: usize, d: f64| -> usize {
            (0..planes.len())
                .find(|&c| {
                    let w = jd.world_rat(c).expect("a named class");
                    (0..3).all(|i| (i == k) != (w[i] == ri(0)))
                        && Rat::try_from_f64(d)
                            .and_then(|d| w[k].checked_mul(d))
                            .is_some_and(|wd| wd.checked_add(w[3]) == Some(ri(0)))
                })
                .expect("the block holds that plane")
        };
        let (p, lo, hi) = (class(2, 3.0), class(1, -2.0), class(1, y1));
        for (w, want) in [class(0, x0), class(0, x1)].into_iter().zip(want) {
            let node = |y: usize| NodeId::three_planes(Canon3::three([p, w, y]));
            let face = CompFace {
                surf: CompSurf::Plane(p),
                ..disk.clone()
            };
            let got =
                segment_meets_face(&jd, &cyls, p, w, node(lo), node(hi), &face).expect("decided");
            assert_eq!(got, want, "x0 = {x0}, x1 = {x1}, y1 = {y1}, class {w}");
        }
    }
}

/// **An arc that leaves a line along it lies on its circle's centre side.** The circle of radius 1
/// about the `z` axis on the cap plane `z = 3`, and the planes `x = 1` and `x = −1` of a block
/// spanning `x ∈ [−1, 1]`: each touches the circle at one point, a pierce point of the plane pair
/// with a double root, and an arc leaving that point either way runs along the plane there. The
/// side [`arc_departure`] gives is the side the circle's centre `(0, 0, 3)` is on — read here off a
/// corner of the block on the same side as the centre (the corner on the *other* plane, `x = ∓1`),
/// by the judge's `orient3d` — the frame `side_of` answers a three-plane point in — and it does not depend on which way the arc runs. An arc
/// on an oblique section (an ellipse) takes the same road, the centre being the axis's meet with
/// its plane; no fixture here builds one.
#[test]
fn an_arc_leaving_a_line_along_it_lies_on_its_centres_side() {
    use nacre_exact::Rat;
    let ri = Rat::from_int;
    let cyls = z_cylinder_table(&[1.0]);
    let mut m = Model::new();
    let block = crate::fixtures::cuboid(&mut m, [-1.0, -2.0, 1.0], [1.0, 2.0, 3.0]);
    let rows = crate::planes::collect_planes::<nacre_exact::Rat>(&m, block)
        .expect("the block's face table");
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    let jd = crate::planes::test_judge(&planes);
    // The class whose plane is `x_k = d`.
    let class = |k: usize, d: f64| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                (0..3).all(|i| (i == k) != (w[i] == ri(0)))
                    && Rat::try_from_f64(d)
                        .and_then(|d| w[k].checked_mul(d))
                        .is_some_and(|wd| wd.checked_add(w[3]) == Some(ri(0)))
            })
            .expect("the block holds that plane")
    };
    let (cap, y) = (class(2, 3.0), class(1, -2.0));
    for (q, other) in [
        (class(0, 1.0), class(0, -1.0)),
        (class(0, -1.0), class(0, 1.0)),
    ] {
        let node = NodeId::pierce(q, cap, 0, crate::combinatorics::QuadRoot::Double);
        let corner = NodeId::three_planes(Canon3::three([cap, other, y]));
        // The judge's side of that corner, in the outward frame `side_of` answers in.
        let [a, b, c] = three_plane_name(corner).expect("a three-plane corner");
        let want = jd.orient3d(a, b, c, q);
        assert_ne!(want, 0, "the other plane's corner is off q");
        for ccw in [true, false] {
            assert_eq!(
                arc_departure(&jd, &cyls, node, cap, q, 0, ccw),
                Some(EdgeMeet::Departs {
                    side: want,
                    tangent: true,
                }),
                "q = class {q}, ccw = {ccw}"
            );
        }
    }
}

/// **A vertex whose name is a pierce name is read against a plane face by what it carries.** The
/// cylinder of radius 1 about the `z` axis, and an L-shaped body whose planes are `x = 0.5, 2, 3`,
/// `y = ±2`, `z = 1, 2, 3`: the pierce name `{z = 3, x = 0.5, Lo}` is the point `(0.5, −√0.75, 3)`,
/// with no rational coordinates.
/// - Against the cylinder's own disk on `z = 3` it is on the circle, by its name.
/// - Against the square `x ∈ [0.5, 2]` on `z = 3` it is on the side `x = 0.5`: the ray cast from it
///   along its pair's line starts on the ring, and that is the boundary.
/// - Against the square `x ∈ [2, 3]` on `z = 3` the same ray crosses nothing: outside.
///
/// **The same point named by another pair reads the same.** A slab beside the L stands on
/// `4x + 3z = 11`, which holds the line `x = 0.5, z = 3`: the pair `{x = 0.5, 4x + 3z = 11}` names
/// the point too, and its pair does not hold `z = 3`. Which pair represents a point is the alias
/// table's choice, so the ray is cast along `z = 3`'s meet with each plane of the name, not only
/// along the pair's own line — here a pencil, the cylinder pinning the point on that meet (three
/// rational planes that cut each other meet at a rational point, so a pierce point off its pair's
/// plane with no rational coordinates is always on a pencil's line). The polygon reads are the
/// same, and so is the 2-D witness road's (`point_in_ring`), which had no ray to cast from it.
#[test]
fn a_pierce_named_point_is_read_against_a_disk_by_its_name_and_a_polygon_by_its_ray() {
    use crate::draft::{Bound, LocalFace, Ring};
    use nacre_exact::Rat;
    use nacre_geom::intersect::RingSide;
    use nacre_math::{Point3, Vector3};
    let ri = Rat::from_int;
    let cyls = z_cylinder_table(&[1.0]);
    let def = cyls[0].def.clone();
    let mut m = Model::new();
    let low = crate::fixtures::cuboid(&mut m, [0.5, -2.0, 1.0], [3.0, 2.0, 2.0]);
    let high = crate::fixtures::cuboid(&mut m, [2.0, -2.0, 1.0], [3.0, 2.0, 3.0]);
    let ell = crate::boolean(&mut m, crate::BoolKind::Fuse, low, high).expect("the L")[0];
    // The slab: a box standing on the plane `0.8x + 0.6z = 2.2`, stated through `(0.5, −3, 3)` —
    // its floor cap lies on the plane whatever frame the datum settles on.
    let slab = {
        let plane = crate::SketchPlane::from_axes(
            Point3::from_array([0.5, -3.0, 3.0]),
            Vector3::from_array([0.0, 1.0, 0.0]),
            Vector3::from_array([0.6, 0.0, -0.8]),
        );
        let frame = match crate::apply(
            &mut m,
            &crate::Operation::DatumPlane {
                def: crate::DatumDef::Stated(plane),
            },
        ) {
            Ok(crate::OpOutput::DatumPlane { frame, .. }) => frame,
            other => panic!("the slab's plane: {other:?}"),
        };
        let p = |s: f64, t: f64| nacre_math::Point2::from_array([s, t]);
        let profile =
            crate::Profile2d::polygon(vec![p(-1.0, -1.0), p(1.0, -1.0), p(1.0, 1.0), p(-1.0, 1.0)])
                .expect("a square");
        match crate::apply(
            &mut m,
            &crate::Operation::Extrude {
                frame,
                profile,
                dist: 1.0,
            },
        ) {
            Ok(crate::OpOutput::Extrude { solid, .. }) => solid,
            other => panic!("the slab: {other:?}"),
        }
    };
    let mut rows =
        crate::planes::collect_planes::<nacre_exact::Rat>(&m, ell).expect("the L's face table");
    rows.extend(
        crate::planes::collect_planes::<nacre_exact::Rat>(&m, slab).expect("the slab's face table"),
    );
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    let jd = crate::planes::test_judge(&planes);
    // The class whose plane is `x_k = d`.
    let class = |k: usize, d: f64| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                (0..3).all(|i| (i == k) != (w[i] == ri(0)))
                    && Rat::try_from_f64(d)
                        .and_then(|d| w[k].checked_mul(d))
                        .is_some_and(|wd| wd.checked_add(w[3]) == Some(ri(0)))
            })
            .expect("the L holds that plane")
    };
    let (top, x05, x2, x3, ylo, yhi) = (
        class(2, 3.0),
        class(0, 0.5),
        class(0, 2.0),
        class(0, 3.0),
        class(1, -2.0),
        class(1, 2.0),
    );
    let n = NodeId::pierce(top, x05, 0, crate::combinatorics::QuadRoot::Lo);
    assert!(
        crate::combinatorics::pierce_coords_rat(&jd, &cyls, n).is_none(),
        "the point has no rational coordinates"
    );
    let disk = CompFace {
        surf: CompSurf::Plane(top),
        outer: BoundEdges::Circle(Box::new(def.clone())),
        inner: Vec::new(),
    };
    // The square `x ∈ [xa, xb]`, `y ∈ [−2, 2]` on `z = 3`, counter-clockwise about `+z`.
    let square = |xa: usize, xb: usize| {
        let c = |x: usize, y: usize| NodeId::three_planes(Canon3::three([top, x, y]));
        let face = LocalFace {
            surf: crate::planes::ClassIx::Plane(top),
            outer: Bound::Ring(Ring::new(
                vec![c(xa, ylo), c(xb, ylo), c(xb, yhi), c(xa, yhi)],
                vec![
                    Wall::Plane(ylo),
                    Wall::Plane(xb),
                    Wall::Plane(yhi),
                    Wall::Plane(xa),
                ],
            )),
            inner: Vec::new(),
            flip: false,
        };
        crate::assembly::comp_face(&jd, &cyls, &face).expect("a component face")
    };
    for (what, face, want) in [
        ("the cylinder's own disk", disk, RingSide::OnBoundary),
        (
            "the square whose side holds it",
            square(x05, x2),
            RingSide::OnBoundary,
        ),
        ("the square beside it", square(x2, x3), RingSide::Outside),
    ] {
        assert_eq!(
            named_point_in_face(&jd, &cyls, n, &face).expect("decided"),
            crate::combinatorics::RingRead::At(want),
            "{what}"
        );
    }
    // The class `0.8x + 0.6z = 2.2` — `4x + 3z = 11` — and the point's name by the pair it makes
    // with `x = 0.5`.
    let slant = (0..planes.len())
        .find(|&c| {
            let w = jd.world_rat(c).expect("a named class");
            w[1] == ri(0)
                && w[0].checked_mul(ri(3)) == w[2].checked_mul(ri(4))
                && w[0].checked_mul(ri(-11)) == w[3].checked_mul(ri(4))
        })
        .expect("the slab holds `4x + 3z = 11`");
    let other = crate::combinatorics::pierce_of_pair(&jd, &cyls, 0, n, x05, slant)
        .expect("the pencil names the point");
    assert_eq!(
        name_planes(&jd, other),
        vec![x05.min(slant), x05.max(slant)],
        "the name is the other pair's"
    );
    for (what, face, want) in [
        (
            "the square whose side holds it",
            square(x05, x2),
            RingSide::OnBoundary,
        ),
        ("the square beside it", square(x2, x3), RingSide::Outside),
    ] {
        assert_eq!(
            named_point_in_face(&jd, &cyls, other, &face).expect("decided"),
            crate::combinatorics::RingRead::At(want),
            "{what}, named by the other pair"
        );
    }
    let beside = square(x2, x3);
    let BoundEdges::Ring(ring) = &beside.outer else {
        panic!("a polygon")
    };
    assert!(
        !crate::combinatorics::point_in_ring(&jd, &cyls, top, other, ring).expect("a clear ray"),
        "the 2-D witness road reads it outside"
    );
}

/// The cylinders of radius 1 and 2 about the `z` axis (table slots 0 and 1), and the plane classes
/// of four boxes — `x = 0, 0.5, 0.75, 1, 2, 3`, `y = 0, 0.1, −1.5, ±2`, `z = 1, 2, 3` — every class
/// with a world statement and no gate record on either cylinder: a pierce corner on them is sided
/// only through the cylinder table.
pub(super) fn stated_planes_beside_a_unit_cylinder() -> (
    Vec<crate::planes::WorkingPlane>,
    Vec<crate::planes::WorkingCyl>,
) {
    let cyls = z_cylinder_table(&[1.0, 2.0]);
    let mut m = Model::new();
    let wide = crate::fixtures::cuboid(&mut m, [0.5, -2.0, 1.0], [3.0, 2.0, 3.0]);
    let narrow = crate::fixtures::cuboid(&mut m, [0.0, 0.0, 1.0], [0.75, 0.1, 2.0]);
    let inner = crate::fixtures::cuboid(&mut m, [2.0, -2.0, 1.0], [3.0, 2.0, 2.0]);
    let tab = crate::fixtures::cuboid(&mut m, [1.0, -2.0, 1.0], [2.0, -1.5, 2.0]);
    let mut rows = Vec::new();
    for s in [wide, narrow, inner, tab] {
        rows.extend(
            crate::planes::collect_planes::<nacre_exact::Rat>(&m, s).expect("a face table"),
        );
    }
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    (planes, cyls)
}

/// The class whose plane is `x_k = d`, among classes with world statements.
pub(super) fn class_at(
    jd: &crate::tolerant::Judge<'_, crate::planes::WorkingPlane>,
    k: usize,
    d: f64,
) -> usize {
    use nacre_exact::Rat;
    (0..jd.planes.len())
        .find(|&c| {
            let w = jd.world_rat(c).expect("a named class");
            (0..3).all(|i| (i == k) != (w[i] == Rat::from_int(0)))
                && Rat::try_from_f64(d)
                    .and_then(|d| w[k].checked_mul(d))
                    .is_some_and(|wd| wd.checked_add(w[3]) == Some(Rat::from_int(0)))
        })
        .unwrap_or_else(|| panic!("no class x_{k} = {d}"))
}

/// **The ray road reads a ring with a pierce corner, and a lens, on a class with a world
/// statement** — through the cylinder table, as on a class the gate passed silent. On `z = 3`:
/// - the square `x ∈ [0.5, 2]`, `y ∈ [−2, 2]` with the pierce point `(0.5, √0.75)` as a corner on
///   its side `x = 0.5` — a polygon whose corner only the cylinder sides;
/// - the lens `x ≥ 0.5` inside the unit circle — the chord on `x = 0.5` and the cylinder's arc, a
///   ring of two edges.
///
/// Each is asked of `(0.75, 0, 3)` (inside both) and `(3, 0, 3)` (outside both), every ray the
/// point's name casts answering alike. The lens is also asked of `(0.5, −2, 3)`, whose ray along
/// `x = 0.5` holds both its nodes — the chord on the line, the arc leaving both ends: outside.
///
/// **A ray grazing an arc at its origin is on the ring.** `(1, 0, 3)` lies on the lens's arc; named
/// `{z = 3, x = 1}` with the unit cylinder (`Double`), its one ray runs along `x = 1`, tangent to the
/// arc there, and crosses nothing — the touch is read ([`arc_touch`], the chord test's reading) and
/// is the origin. Named by three planes it has a second ray, along `y = 0`, which crosses the arc
/// at the origin. A touch away from the origin does not flip: from `(1, −2, 3)` the ray along
/// `x = 1` touches the arc at `(1, 0)` and the point is outside. The unit circle closed by one arc
/// (one node, `ring_floor`'s self-loop) reads alike.
#[test]
fn a_ray_reads_a_pierce_corner_and_a_lens_on_a_stated_class() {
    use crate::draft::{Bound, LocalFace, Ring};
    let (planes, cyls) = stated_planes_beside_a_unit_cylinder();
    let jd = crate::planes::test_judge(&planes);
    let x = |d: f64| class_at(&jd, 0, d);
    let y = |d: f64| class_at(&jd, 1, d);
    let top = class_at(&jd, 2, 3.0);
    let (x05, x075, x1, x2, x3, y0, ylo, yhi) = (
        x(0.5),
        x(0.75),
        x(1.0),
        x(2.0),
        x(3.0),
        y(0.0),
        y(-2.0),
        y(2.0),
    );
    let c = |a: usize, b: usize| NodeId::three_planes(Canon3::three([top, a, b]));
    let pierce = |root| NodeId::pierce(top, x05, 0, root);
    let (lo, hi) = (
        pierce(crate::combinatorics::QuadRoot::Lo),
        pierce(crate::combinatorics::QuadRoot::Hi),
    );
    let ring_of = |nodes: Vec<NodeId>, walls: Vec<Wall>| {
        let face = LocalFace {
            surf: crate::planes::ClassIx::Plane(top),
            outer: Bound::Ring(Ring::new(nodes, walls)),
            inner: Vec::new(),
            flip: false,
        };
        match crate::assembly::comp_face(&jd, &cyls, &face)
            .expect("a component face")
            .outer
        {
            BoundEdges::Ring(r) => r,
            _ => panic!("a ring"),
        }
    };
    // Counter-clockwise about `+z`; the corner `hi` sits on the side `x = 0.5` going down.
    let square = ring_of(
        vec![c(x05, ylo), c(x2, ylo), c(x2, yhi), c(x05, yhi), hi],
        vec![
            Wall::Plane(ylo),
            Wall::Plane(x2),
            Wall::Plane(yhi),
            Wall::Plane(x05),
            Wall::Plane(x05),
        ],
    );
    let lens = ring_of(
        vec![lo, hi],
        vec![
            Wall::Arc {
                cyl: 0,
                ccw: true,
                plane: top,
            },
            Wall::Plane(x05),
        ],
    );
    for (what, ring) in [("the square", &square), ("the lens", &lens)] {
        for (at, v, want) in [
            ("(0.75, 0)", c(x075, y0), true),
            ("(3, 0)", c(x3, y0), false),
        ] {
            let rays = crate::combinatorics::every_ray(&jd, &cyls, top, v, ring)
                .unwrap_or_else(|e| panic!("{what} at {at}: {e:?}"));
            assert!(!rays.is_empty(), "{what} at {at}: no ray cast");
            assert!(rays.iter().all(|&b| b == want), "{what} at {at}: {rays:?}");
        }
    }
    // The unit circle closed by one arc from `hi` back to `hi`.
    let circle = ring_of(
        vec![hi],
        vec![Wall::Arc {
            cyl: 0,
            ccw: true,
            plane: top,
        }],
    );
    for (at, v, want) in [
        ("(0.75, 0)", c(x075, y0), true),
        ("(3, 0)", c(x3, y0), false),
    ] {
        let rays = crate::combinatorics::every_ray(&jd, &cyls, top, v, &circle)
            .unwrap_or_else(|e| panic!("the closed arc at {at}: {e:?}"));
        assert!(
            !rays.is_empty() && rays.iter().all(|&b| b == want),
            "the closed arc at {at}: {rays:?}"
        );
    }
    // From `(0.5, −2)` the lens is ahead along `x = 0.5` and missed along `y = −2`; from `(1, −2)`
    // the ray along `x = 1` touches the arc at `(1, 0)` — a touch away from the origin, which does
    // not flip — and the closed arc reads the same.
    for (what, v, ring) in [
        ("the lens at (0.5, -2)", c(x05, ylo), &lens),
        ("the lens at (1, -2)", c(x1, ylo), &lens),
        ("the closed arc at (1, -2)", c(x1, ylo), &circle),
    ] {
        let rays = crate::combinatorics::every_ray(&jd, &cyls, top, v, ring)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(
            !rays.is_empty() && rays.iter().all(|&b| !b),
            "{what}: {rays:?}"
        );
    }
    for (what, v) in [
        (
            "the tangent name",
            NodeId::pierce(top, x1, 0, crate::combinatorics::QuadRoot::Double),
        ),
        ("three planes", c(x1, y0)),
    ] {
        for (ring_is, ring) in [("lens", &lens), ("closed arc", &circle)] {
            let got = crate::combinatorics::every_ray(&jd, &cyls, top, v, ring);
            assert!(
                matches!(
                    got,
                    Err(BoolError::Rejected {
                        reason: RejectReason::PointOnRing,
                        ..
                    })
                ),
                "(1, 0) on the {ring_is}'s arc, {what}: {got:?}"
            );
        }
    }
}

/// **A point with no rational coordinates is read against a mixed ring** — by the ray road, as a
/// polygon is. The pierce point `(0.5, −√0.75, 3)` against rings on `z = 3` that each carry a
/// pierce corner of the unit cylinder:
/// - the square `x ∈ [0, 2]`, `y ∈ [−2, 2]`, its corner `(0, 1)` on the side `x = 0`: inside;
/// - the square `x ∈ [0.5, 2]`, its corner `(0.5, √0.75)` on the side `x = 0.5` that holds the
///   point: on the boundary;
/// - the square `x ∈ [0, 2]`, `y ∈ [0, 2]`, its corner `(0, 1)`: outside.
///
/// And the pierce point `(0.75, −√7/4, 3)` against the lens `x ≥ 0.5` inside the unit circle — its
/// arc holds it: on the boundary; and `(0.5, −√0.75, 3)` against the quarter disk of radius 2 in
/// `x ≥ 0`, `y ≤ 0` — an arc of the other cylinder closes it, and the ray along `x = 0.5` meets that
/// arc at `y = −√3.75`, a root of another radical: inside. A disk reads it by its radial side —
/// the radius-2 disk inside, one `a + b√c` sign, the unit disk on its circle by the point's name —
/// and what cannot be placed says why: a plane face's rim placeholder says nothing (`Abstain`).
#[test]
fn a_point_with_no_rational_coordinates_is_read_against_a_mixed_ring() {
    use crate::combinatorics::QuadRoot;
    use crate::draft::{Bound, LocalFace, Ring};
    use nacre_geom::intersect::RingSide;
    let (planes, cyls) = stated_planes_beside_a_unit_cylinder();
    let jd = crate::planes::test_judge(&planes);
    let x = |d: f64| class_at(&jd, 0, d);
    let y = |d: f64| class_at(&jd, 1, d);
    let top = class_at(&jd, 2, 3.0);
    let (x0, x05, x075, x2, y0, ylo, yhi) =
        (x(0.0), x(0.5), x(0.75), x(2.0), y(0.0), y(-2.0), y(2.0));
    let c = |a: usize, b: usize| NodeId::three_planes(Canon3::three([top, a, b]));
    let n = NodeId::pierce(top, x05, 0, QuadRoot::Lo);
    assert!(
        crate::combinatorics::pierce_coords_rat(&jd, &cyls, n).is_none(),
        "the point has no rational coordinates"
    );
    let hi = NodeId::pierce(top, x05, 0, QuadRoot::Hi);
    // The pierce corner `(0, 1)`: the root of `x = 0` on the cylinder with `y > 0`.
    let up = [QuadRoot::Lo, QuadRoot::Hi]
        .into_iter()
        .map(|r| NodeId::pierce(top, x0, 0, r))
        .find(|&p| {
            let q = crate::combinatorics::pierce_coords_rat(&jd, &cyls, p).expect("rational");
            q[1] > nacre_exact::Rat::from_int(0)
        })
        .expect("a root with y > 0");
    let face_of = |nodes: Vec<NodeId>, walls: Vec<Wall>| {
        let face = LocalFace {
            surf: crate::planes::ClassIx::Plane(top),
            outer: Bound::Ring(Ring::new(nodes, walls)),
            inner: Vec::new(),
            flip: false,
        };
        crate::assembly::comp_face(&jd, &cyls, &face).expect("a component face")
    };
    let p = Wall::Plane;
    let cases = [
        (
            "the square x in [0, 2]",
            face_of(
                vec![c(x0, ylo), c(x2, ylo), c(x2, yhi), c(x0, yhi), up],
                vec![p(ylo), p(x2), p(yhi), p(x0), p(x0)],
            ),
            RingSide::Inside,
        ),
        (
            "the square x in [0.5, 2]",
            face_of(
                vec![c(x05, ylo), c(x2, ylo), c(x2, yhi), c(x05, yhi), hi],
                vec![p(ylo), p(x2), p(yhi), p(x05), p(x05)],
            ),
            RingSide::OnBoundary,
        ),
        (
            "the square y in [0, 2]",
            face_of(
                vec![c(x0, y0), c(x2, y0), c(x2, yhi), c(x0, yhi), up],
                vec![p(y0), p(x2), p(yhi), p(x0), p(x0)],
            ),
            RingSide::Outside,
        ),
    ];
    for (what, face, want) in cases {
        let BoundEdges::Ring(ring) = &face.outer else {
            panic!("{what}: a ring")
        };
        assert!(
            crate::combinatorics::ring_is_mixed(ring),
            "{what}: a mixed ring"
        );
        assert_eq!(
            named_point_in_face(&jd, &cyls, n, &face).expect("no error"),
            crate::combinatorics::RingRead::At(want),
            "{what}"
        );
    }
    let on_arc = NodeId::pierce(top, x075, 0, QuadRoot::Lo);
    assert!(
        crate::combinatorics::pierce_coords_rat(&jd, &cyls, on_arc).is_none(),
        "the point on the arc has no rational coordinates"
    );
    let lens = face_of(
        vec![n, hi],
        vec![
            Wall::Arc {
                cyl: 0,
                ccw: true,
                plane: top,
            },
            Wall::Plane(x05),
        ],
    );
    assert_eq!(
        named_point_in_face(&jd, &cyls, on_arc, &lens).expect("no error"),
        crate::combinatorics::RingRead::At(RingSide::OnBoundary),
        "the lens's arc"
    );
    // The radius-2 cylinder's points `(0, −2)` and `(2, 0)`, by the root on the quarter's side.
    let on_two = |plane: usize, k: usize, sign: bool| {
        [QuadRoot::Lo, QuadRoot::Hi]
            .into_iter()
            .map(|r| NodeId::pierce(top, plane, 1, r))
            .find(|&p| {
                let q = crate::combinatorics::pierce_coords_rat(&jd, &cyls, p).expect("rational");
                (q[k] > nacre_exact::Rat::from_int(0)) == sign
            })
            .expect("a root on that side")
    };
    let (bottom, right) = (on_two(x0, 1, false), on_two(y0, 0, true));
    let quarter = face_of(
        vec![c(x0, y0), bottom, right],
        vec![
            Wall::Plane(x0),
            Wall::Arc {
                cyl: 1,
                ccw: true,
                plane: top,
            },
            Wall::Plane(y0),
        ],
    );
    assert_eq!(
        named_point_in_face(&jd, &cyls, n, &quarter).expect("no error"),
        crate::combinatorics::RingRead::At(RingSide::Inside),
        "the quarter disk of radius 2"
    );
    // A disk reads the point by its radial side: against the radius-2 disk, a point of the other
    // cylinder with no rational coordinates is one `a + b√c` sign inside; against its own
    // cylinder's disk, on the circle by its name.
    let disk = |k: usize| CompFace {
        surf: CompSurf::Plane(top),
        outer: BoundEdges::Circle(Box::new(cyls[k].def.clone())),
        inner: Vec::new(),
    };
    for (what, face, want) in [
        ("the radius-2 disk", disk(1), RingSide::Inside),
        ("the unit disk", disk(0), RingSide::OnBoundary),
    ] {
        assert_eq!(
            named_point_in_face(&jd, &cyls, n, &face).expect("no error"),
            crate::combinatorics::RingRead::At(want),
            "{what}"
        );
    }
    // What the reading cannot place carries why: a plane face's rim placeholder says nothing
    // about the plane.
    let rim = CompFace {
        surf: CompSurf::Plane(top),
        outer: BoundEdges::Lateral(Vec::new()),
        inner: Vec::new(),
    };
    assert_eq!(
        named_point_in_face(&jd, &cyls, n, &rim).expect("no error"),
        crate::combinatorics::RingRead::Cannot(Said::Abstain),
        "a rim placeholder"
    );
}

/// **A walked ring abstains where the walk does and is unformed where its chart cannot hold the
/// point** ([`rational_ring_side`]). The ring is the closed section of the unit cylinder about `z`
/// on the plane `z − x = 1` — the wedge of `an_arc_on_a_slanted_plane_is_read_on_its_own_plane`
/// holds that plane and the cap `z = 1` that names its node — so it takes the walk. The chart's
/// second axis is `(1, 0, 1)`, so the ray through a probe runs along `y` with `x + z` fixed. A probe
/// on the arc is a root of its own ray — a simple root at `(3/5, 4/5, 8/5)`, a touching one at
/// `(1, 0, 2)` — and the walk abstains there; `(3/5, 0, 8/5)` and `(1, 1/2, 2)` on the same rays are
/// answered, so the abstention is the probe on the arc and not another step of the walk failing.
/// The probe `(2¹²⁶, 0, 2¹²⁶ + 1)` has the chart coordinate `2¹²⁷ + 1`, past `i128` where the chart
/// itself forms: a value that could not be formed, not an abstention.
#[test]
fn a_point_past_the_walks_chart_is_unformed_and_one_on_its_arc_abstains() {
    use nacre_exact::Rat;
    use nacre_geom::intersect::RingSide;
    let cyls = z_cylinder_table(&[1.0]);
    let mut m = Model::new();
    let profile = crate::Profile2d::polygon(
        [(1.0, 0.0), (1.0, 1.0), (2.0, 1.0)]
            .map(|(u, v)| nacre_math::Point2::from_array([u, v]))
            .to_vec(),
    )
    .expect("a triangle");
    let frame = crate::SketchFrame::world(&m, nacre_exact::Axis::Y);
    let crate::OpOutput::Extrude { solid: wedge, .. } = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist: 1.0,
        },
    )
    .expect("the wedge extrudes") else {
        unreachable!()
    };
    let rows = crate::planes::collect_planes::<nacre_exact::Rat>(&m, wedge)
        .expect("the wedge's face table");
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    let jd = crate::planes::test_judge(&planes);
    let ri = Rat::from_int;
    let q = |n: i128, d: i128| Rat::new(n, d).expect("a fraction");
    let class = |n: [i128; 3], d: i128| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                let i = (0..3).find(|&i| n[i] != 0).expect("a normal");
                (0..3).all(|j| w[j].checked_mul(ri(n[i])) == w[i].checked_mul(ri(n[j])))
                    && w[3].checked_mul(ri(n[i])) == w[i].checked_mul(ri(-d))
            })
            .expect("the wedge holds that plane")
    };
    let (cap, slant) = (class([0, 0, 1], 1), class([-1, 0, 1], 1));
    let node = NodeId::pierce(slant, cap, 0, QuadRoot::Lo);
    let ring = [RingEdge {
        node,
        to: node,
        carrier: Carrier::Arc(Box::new(ArcCarrier {
            cyl: 0,
            def: cyls[0].def.clone(),
            plane: slant,
            ccw: true,
        })),
        from_h: EndPin::Cylinder,
        to_h: EndPin::Cylinder,
    }];
    let read = |p: [Rat; 3]| rational_ring_side(&jd, &cyls, slant, &p, &ring).expect("no error");
    for (p, want, what) in [
        (
            [q(3, 5), q(4, 5), q(8, 5)],
            RingRead::Cannot(Said::Abstain),
            "on the arc, a simple root of its ray",
        ),
        (
            [q(3, 5), ri(0), q(8, 5)],
            RingRead::At(RingSide::Inside),
            "inside, on that ray",
        ),
        (
            [ri(1), ri(0), ri(2)],
            RingRead::Cannot(Said::Abstain),
            "on the arc, where its ray touches it",
        ),
        (
            [ri(1), q(1, 2), ri(2)],
            RingRead::At(RingSide::Outside),
            "outside, on that ray",
        ),
    ] {
        assert_eq!(read(p), want, "{what}");
    }
    let w = jd.world_rat(slant).expect("a named class");
    let normal = [w[0], w[1], w[2]];
    let big = 1i128 << 126;
    let far = [ri(big), ri(0), ri(big + 1)];
    assert!(Chart2dRat::of_normal(&normal).is_some(), "the chart forms");
    assert!(
        Chart2dRat::with_point(&normal, &far).is_none(),
        "the probe's chart coordinate is past `Rat`"
    );
    assert_eq!(
        read(far),
        RingRead::Cannot(Said::Unformed),
        "past the chart"
    );
}
