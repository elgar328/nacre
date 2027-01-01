use super::*;

/// **A direction sign reads the truth, never the plane cache.** A prism over
/// `(0,0)·(1, 10⁻¹⁷)·(1,1)·(0,1)`: its wall from the origin runs along `(1, 10⁻¹⁷)`, so the
/// plane's world name is `(10⁻¹⁷·k, −k, 0, 0)` canonicalized — a first nonzero component of
/// `10⁻¹⁷` against the largest. The class's cache is then replaced by a rounded image of the same
/// plane with that component's sign flipped: an error of `2·10⁻¹⁷` against a unit normal, inside
/// one ulp of the large component, so nothing reading the cache as a rounding could object.
///
/// The class's facing ([`stored_coeffs_rat`]) and the canonical → outward sign
/// ([`Judge::outward_fix`](crate::tolerant::Judge::outward_fix)) come out the same: they read the world name and its sense. Comparing
/// the name's first nonzero component with the cache's reads the flipped sign, which the contrast
/// below states.
#[test]
fn a_direction_sign_does_not_read_the_plane_cache() {
    use crate::{OpOutput, Operation, SketchFrame, apply, from_rings};
    let p2 = |x: f64, y: f64| nacre_math::Point2::from_array([x, y]);
    let mut m = Model::new();
    let frame = SketchFrame::world(&m, nacre_exact::Axis::Z);
    let profile = from_rings(vec![vec![
        p2(0.0, 0.0),
        p2(1.0, 1e-17),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ]])
    .expect("a quadrilateral")
    .remove(0);
    let Ok(OpOutput::Extrude { solid, .. }) = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 1.0,
        },
    ) else {
        panic!("the prism")
    };
    let faces =
        crate::planes::collect_planes::<nacre_exact::Rat>(&m, solid).expect("the face table");
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
    let (mut planes, _, _) = crate::planes::dense_planes(&faces, &canon);
    let zero = nacre_exact::Rat::from_int(0);
    let world = |k: usize| crate::planes::test_judge(&planes).world_rat(k);
    let c = (0..planes.len())
        .find(|&k| world(k).is_some_and(|w| w[0] != zero && w[1] != zero))
        .expect("the slanted wall");
    let w = world(c).expect("a world name");
    assert!(
        w[0].to_f64().abs() < 1e-15 * w[1].to_f64().abs(),
        "the name's first nonzero component is tiny: {w:?}"
    );
    let answers = |planes: &[WorkingPlane]| {
        let jd = crate::planes::test_judge(planes);
        (jd.stored_world_rat(c), jd.outward_fix(c))
    };
    let truth = answers(&planes);
    assert!(truth.0.is_some() && truth.1.is_some(), "both answer");

    let n = planes[c].plane.normal().as_array();
    assert!(
        n[0] != 0.0 && n[0].abs() < 1e-15,
        "the cache carries the tiny component: {n:?}"
    );
    let lying = nacre_geom::Plane::from_point_normal(
        planes[c].plane.origin(),
        nacre_math::Vector3::from_array([-n[0], n[1], n[2]]),
    )
    .expect("a plane");
    planes[c].plane = lying;
    // The contrast: with the lying cache planted, the first nonzero component of the name, compared
    // with the cache's, reads the other way — a direction sign computed that way would flip.
    assert_ne!(
        (w[0] > zero) == (lying.normal().as_array()[0] > 0.0),
        (w[0] > zero) == (n[0] > 0.0),
        "the planted cache flips the first-component reading"
    );
    assert_eq!(answers(&planes), truth, "the direction signs read no cache");
}

/// **An arc's span holds the seam point like any other** — `arc_span` against an oracle derived
/// apart from it: a point `P` of a circle is on the counter-clockwise arc `A → B` iff it lies to the
/// right of the chord, `orient2d(A, B, P) < 0`, viewed with the axis toward the viewer.
///
/// The circle is radius 5 about `+z` through the origin, and its twelve points with integer
/// coordinates (`(±5, 0)`, `(0, ±5)`, `(±3, ±4)`, `(±4, ±3)`) are every arc's ends and every
/// root. The seam is put on one of them three ways — and, the fourth, between them — so ends and
/// roots on the seam, arcs across it and arcs beside it all occur: every ordered pair of distinct
/// ends against every point, `AtLo`/`AtHi` at the ends. And every point as a **closed** arc's one
/// node (`ArcEnds::Closed`): every other point is inside, the node is `AtBothEnds` — while the
/// same two ends given as an *open* arc are a zero-span arc, which is refused.
#[test]
fn an_arc_span_reads_the_seam_point_as_any_other() {
    use nacre_exact::quad::{CylinderMeet, QuadVal, plane_plane_cylinder};
    use nacre_exact::{BigRat, Orient, Rat};
    let ri = Rat::from_int;
    let mut pts: Vec<(i128, i128)> = vec![(5, 0), (0, 5), (-5, 0), (0, -5)];
    for (a, b) in [(3, 4), (4, 3)] {
        for (sa, sb) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
            pts.push((sa * a, sb * b));
        }
    }
    let r2 = BigRat::from(ri(25));
    for seam in [[1, 0], [0, -1], [3, 4], [1, 2]] {
        let def = nacre_topo::CylinderRat::new(
            [ri(0); 3],
            [ri(0), ri(0), ri(1)],
            [ri(seam[0]), ri(seam[1]), ri(0)],
            r2.clone(),
        )
        .expect("a cylinder");
        // The point `(x, y)` as the meet of `x = px` and `z = 0` and the root on its side of `y`.
        let at = |(px, py): (i128, i128)| {
            let meet = plane_plane_cylinder(
                &[ri(1), ri(0), ri(0), ri(-px)],
                &[ri(0), ri(0), ri(1), ri(0)],
                &def.origin(),
                &def.dir(),
                def.r2(),
            )
            .expect("fits");
            let (line, roots) = match meet {
                CylinderMeet::Pair { line, s } => (line, s.to_vec()),
                CylinderMeet::Tangent { line, s } => (line, vec![QuadVal::from_rat(s)]),
                other => panic!("({px}, {py}) is on the circle: {other:?}"),
            };
            let y_of = |s: &QuadVal| {
                QuadVal::from_rat(line.base()[1])
                    .checked_add(&s.checked_mul_rat(line.dir()[1]).unwrap())
                    .unwrap()
            };
            let s = *roots
                .iter()
                .find(|s| {
                    y_of(s)
                        .checked_sub(&QuadVal::from_rat(ri(py)))
                        .unwrap()
                        .sign()
                        == Orient::Zero
                })
                .expect("the root at the point");
            (line, s)
        };
        let mut decided = 0usize;
        for &a in &pts {
            for &b in &pts {
                if a == b {
                    continue;
                }
                for &p in &pts {
                    let want = if p == a {
                        ArcSpan::AtLo
                    } else if p == b {
                        ArcSpan::AtHi
                    } else {
                        let o = (b.0 - a.0) * (p.1 - a.1) - (b.1 - a.1) * (p.0 - a.0);
                        if o < 0 {
                            ArcSpan::Inside
                        } else {
                            ArcSpan::Outside
                        }
                    };
                    let got = arc_span(&def, ArcEnds::Open(&at(a), &at(b)), &at(p));
                    assert_eq!(
                        got,
                        Some(want),
                        "seam {seam:?}: arc {a:?} → {b:?}, point {p:?}"
                    );
                    decided += 1;
                }
            }
        }
        for &a in &pts {
            assert_eq!(
                arc_span(&def, ArcEnds::Open(&at(a), &at(a)), &at(a)),
                None,
                "seam {seam:?}: an open arc from {a:?} to itself spans nothing"
            );
            for &p in &pts {
                let want = if p == a {
                    ArcSpan::AtBothEnds
                } else {
                    ArcSpan::Inside
                };
                let got = arc_span(&def, ArcEnds::Closed(&at(a)), &at(p));
                assert_eq!(
                    got,
                    Some(want),
                    "seam {seam:?}: closed arc at {a:?}, point {p:?}"
                );
                decided += 1;
            }
        }
        assert_eq!(decided, 12 * 11 * 12 + 12 * 12, "seam {seam:?}");
    }
}

/// **A node's interval holds the node, whichever kind of name it is** — [`node_point_hp`] against
/// [`node_point_approx`], over every ring node of every face a boolean emits. The fixture is a
/// plate with a bore fused with a wall whose plane runs inside the bore's radius, so the wall
/// class's rings carry the bore's pierce points beside three-plane corners, and the caps carry
/// arcs.
///
/// Bracketed, not contained: the `f64` is a rounding of the true point, and the interval is far
/// narrower than an ulp, so the true point is inside the interval while the `f64` may sit an ulp
/// outside it. The assertion reads both bounds of a window around the `f64`.
#[test]
fn a_nodes_interval_holds_it_for_either_kind_of_name() {
    use crate::arrangement::{PlaneSetup, plane_index_setup};
    let mut m = Model::new();
    let plate = crate::tests::plate_with_bore(&mut m);
    let wall = crate::fixtures::cuboid(&mut m, [9.0, 0.0, 5.0], [11.0, 40.0, 15.0]);
    let setup = plane_index_setup::<nacre_exact::Rat>(&m, plate, wall).expect("the gate passes");
    let PlaneSetup {
        planes: faces_tab,
        geom,
        surf_ix,
        inc_a,
        inc_b,
        plane_ix,
        class_owner,
        n_a,
        standard,
        notes,
        cyls,
        ..
    } = &setup;
    let jd = Judge::new(geom, *standard, notes);
    let trace_in = trace_input(
        &m,
        [(plate, inc_a), (wall, inc_b)],
        surf_ix,
        faces_tab.len(),
        &jd,
        plane_ix,
        cyls,
    );
    let (faces, _) = crate::arrangement::trace_result_faces_full_for_test(
        &m,
        crate::BoolKind::Fuse,
        plate,
        wall,
        &jd,
        faces_tab,
        plane_ix,
        cyls,
        *n_a,
        class_owner,
        &trace_in,
    )
    .expect("the fuse traces");
    let prec = jd.standard.prec;
    let mut kinds = [0usize; 2];
    for f in &faces {
        for &n in f.outer.ring().into_iter().flat_map(|r| &r.nodes) {
            let x = node_point_hp(&jd, cyls, n).expect("an interval for every emitted node");
            let p = node_point_approx(&jd, cyls, n).expect("a realized point");
            for k in 0..3 {
                let at = |d: f64| {
                    nacre_exact::HpBounded::of_rat(
                        nacre_exact::Rat::try_from_f64(p[k] + d).unwrap(),
                        prec,
                    )
                };
                assert_eq!(
                    x[k].sub(&at(1e-9), prec).sign(),
                    Some(false),
                    "{n:?} axis {k}"
                );
                assert_eq!(
                    x[k].sub(&at(-1e-9), prec).sign(),
                    Some(true),
                    "{n:?} axis {k}"
                );
            }
            kinds[usize::from(pierce_name(n).is_some())] += 1;
        }
    }
    assert!(
        kinds[0] > 0 && kinds[1] > 0,
        "both kinds of name are read: {kinds:?}"
    );
}

/// A radius-5 cylinder on the `z` axis (`z ∈ [−1, 11]`) and a `5×5` box turned 37° about `z` at the
/// axis — every wall plane cuts the cylinder and none has a world name. The table only, without the
/// gate (which would refuse this pair), with the cylinder's def; `wall(d)` finds the wall `n·x = d`
/// (`n = (cos 37°, sin 37°, 0)`) and `top` the cap `z = 11`.
fn nameless_walls_through_a_cylinder() -> (
    crate::arrangement::PlaneSetup,
    nacre_topo::CylinderRat,
    impl Fn(&crate::arrangement::PlaneSetup, f64) -> usize,
    impl Fn(&crate::arrangement::PlaneSetup) -> usize,
) {
    use crate::arrangement::plane_index_setup_inner;
    use nacre_exact::{Angle, Isometry, Rat, Rotation};
    use nacre_math::{Point3, Vector3};
    let mut m = Model::new();
    let cyl = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 0.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        5.0,
        12.0,
    )
    .solid;
    let block = crate::fixtures::cuboid(&mut m, [-2.5, -2.5, 0.0], [2.5, 2.5, 10.0]);
    let block = crate::transform::transform(
        &mut m,
        block,
        &Isometry::rotation(Rotation {
            axis: nacre_exact::Axis::Z,
            pivot: [Rat::from_int(0); 3],
            angle: Angle::from_deg(Rat::from_int(37)).expect("an angle"),
        }),
    )
    .expect("the block turns");
    let (setup, cyl_surfs) = plane_index_setup_inner(&m, cyl, block).expect("the table builds");
    let nacre_topo::Surface::Cylinder { def, .. } = m.surface(cyl_surfs[0]) else {
        panic!("the cylinder's surface");
    };
    let def = def.rat().expect("a statement in rationals");
    let on = |setup: &crate::arrangement::PlaneSetup, wc: usize, p: [f64; 3]| {
        setup.geom[wc]
            .plane
            .signed_distance(nacre_math::Point3::from_array(p))
            .abs()
            < 1e-9
    };
    let wall = move |setup: &crate::arrangement::PlaneSetup, d: f64| {
        let (c, s) = 37f64.to_radians().sin_cos();
        let foot = [d * s, d * c, 11.0];
        let along = [foot[0] - c, foot[1] + s, 3.0];
        (0..setup.geom.len())
            .find(|&wc| {
                setup.geom[wc].world.is_err() && on(setup, wc, foot) && on(setup, wc, along)
            })
            .expect("a wall with no world name")
    };
    let top = move |setup: &crate::arrangement::PlaneSetup| {
        (0..setup.geom.len())
            .find(|&wc| {
                setup.geom[wc].world.is_ok()
                    && on(setup, wc, [0.0, 0.0, 11.0])
                    && on(setup, wc, [1.0, 2.0, 11.0])
            })
            .expect("the top cap z = 11")
    };
    (setup, def, wall, top)
}

/// **A pierce point on a plane with no world statement is an interval box, and the questions read
/// it.** A `5×5` box turned 37° about `z` at the axis of a radius-5 cylinder: every wall plane cuts
/// the cylinder, and none has a world name. The wall `n·x = 2.5` (`n = (cos 37°, sin 37°, 0)`) meets
/// the top cap `z = 11` in two points `2.5·n ± √18.75·n⊥`; the meet of that pair is
/// [`PiercePoint::Bounded`], its two roots are those two points (in some order), the point is on its
/// own planes by name, and three points of the top circle are in one cyclic order.
#[test]
fn a_pierce_point_on_a_nameless_plane_is_a_box_the_questions_read() {
    let (setup, def, wall_at, top_at) = nameless_walls_through_a_cylinder();
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let def = &def;
    use nacre_exact::Rat;
    let k = 0; // the one cylinder class
    let (c, s) = 37f64.to_radians().sin_cos();
    let (n, nt) = ([s, c, 0.0], [-c, s, 0.0]);
    let foot = [2.5 * n[0], 2.5 * n[1], 11.0];
    let (wall, top) = (wall_at(&setup, 2.5), top_at(&setup));
    let t = 18.75f64.sqrt();
    let want = [
        [foot[0] + t * nt[0], foot[1] + t * nt[1], 11.0],
        [foot[0] - t * nt[0], foot[1] - t * nt[1], 11.0],
    ];
    let holds = |b: &[nacre_exact::HpBounded; 3], p: [f64; 3]| {
        (0..3).all(|i| {
            let lo = nacre_exact::HpBounded::of_rat(
                Rat::try_from_f64(p[i] - 1e-9).expect("finite"),
                128,
            );
            let hi = nacre_exact::HpBounded::of_rat(
                Rat::try_from_f64(p[i] + 1e-9).expect("finite"),
                128,
            );
            b[i].sub(&lo, 128).sign() == Some(true) && hi.sub(&b[i], 128).sign() == Some(true)
        })
    };
    let mut seen = [false; 2];
    let mut names = Vec::new();
    for root in [
        crate::combinatorics::QuadRoot::Lo,
        crate::combinatorics::QuadRoot::Hi,
    ] {
        let name = NodeId::pierce(wall, top, k, root);
        let meet = pierce_meet(&jd, k, def, name).expect("a bounded meet");
        assert!(meet.exact().is_none(), "no exact meet without a world name");
        let at = meet.point_hp(&jd).expect("its box");
        let hit: Vec<usize> = (0..2).filter(|&i| holds(&at, want[i])).collect();
        assert_eq!(
            hit.len(),
            1,
            "{root:?}'s box holds exactly one of the two points"
        );
        seen[hit[0]] = true;
        assert_eq!(meet.side(&jd, wall), Some(0), "on its own wall by name");
        assert_eq!(meet.side(&jd, top), Some(0), "on its own cap by name");
        names.push(name);
    }
    assert!(seen[0] && seen[1], "the two roots are the two points");
    // A third point of the top circle — the opposite wall's root — sits in exactly one of the two
    // arcs the first two cut the circle into.
    let opposite = wall_at(&setup, -2.5);
    let third = NodeId::pierce(opposite, top, k, crate::combinatorics::QuadRoot::Lo);
    let one = between_on_circle_hp(&jd, k, def, names[0], names[1], third).expect("decided");
    let other = between_on_circle_hp(&jd, k, def, names[1], names[0], third).expect("decided");
    assert_ne!(
        one, other,
        "a point of the circle is in exactly one of the two arcs"
    );
    // The closed arc one of them cuts — its whole turn back to it — holds every other point of
    // the circle and not its node.
    for (lo, n, want) in [
        (names[0], third, true),
        (names[0], names[1], true),
        (names[0], names[0], false),
    ] {
        assert_eq!(
            between_on_circle_hp(&jd, k, def, lo, lo, n),
            Some(want),
            "closed arc at {lo:?}, point {n:?}"
        );
    }
}

/// **An arc's crossings with a nameless plane are counted from boxes, both of them.** On the top
/// circle of the same cylinder, the wall `n·x = −2.5` cuts the circle at two points; of the two arcs
/// between them, the one on the far side holds both points where the wall `n·x = 2.5` cuts the
/// circle, and the other holds none — the count the ray road's walk reads where an arc's two ends
/// lie on one side of the plane.
#[test]
fn an_arc_crossed_twice_by_a_nameless_plane_counts_two() {
    let (setup, def, wall_at, top_at) = nameless_walls_through_a_cylinder();
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let (k, top) = (0, top_at(&setup));
    let (near, far) = (wall_at(&setup, 2.5), wall_at(&setup, -2.5));
    let ends = [
        NodeId::pierce(far, top, k, crate::combinatorics::QuadRoot::Lo),
        NodeId::pierce(far, top, k, crate::combinatorics::QuadRoot::Hi),
    ];
    let counts: Vec<usize> = [true, false]
        .into_iter()
        .map(|ccw| {
            arc_crossings(&jd, &def, top, near, k, ccw, ends, None)
                .expect("decided")
                .len()
        })
        .collect();
    let mut sorted = counts.clone();
    sorted.sort_unstable();
    assert_eq!(
        sorted,
        [0, 2],
        "one arc holds both crossings, the other none: {counts:?}"
    );
}

/// **A point is placed along its generator by the section of a plane of its name not along the
/// axis — the one across it where the name holds one.** A triangular prism `(0,0), (2,0), (0,2)`
/// over `z ∈ [0, 1]` has walls `x = 0`, `y = 0` and the slanted `x + y = 2`. With the axis along `x`
/// through `(−3, 5, 7)` (or along `y` through `(5, −3, 7)`), one wall is across the axis (the cap),
/// one along it and the slanted wall oblique to it. A point the cap shares with either other wall is
/// placed by the cap — a circle, one height on every generator — also where the name lists the
/// slanted wall first (a pierce name sorts its pair; the axis is chosen so the cap's class is
/// numbered after the slanted one, and the test asserts that it is). A point the wall along the axis
/// shares with the slanted one is placed by the slanted wall's section.
#[test]
fn a_pierce_point_is_placed_by_its_cap_else_by_its_oblique_plane() {
    use crate::{OpOutput, Operation, SketchFrame, apply, from_rings};
    use nacre_exact::{BigRat, Rat};
    let p2 = |x: f64, y: f64| nacre_math::Point2::from_array([x, y]);
    let mut m = Model::new();
    let frame = SketchFrame::world(&m, nacre_exact::Axis::Z);
    let profile = from_rings(vec![vec![p2(0.0, 0.0), p2(2.0, 0.0), p2(0.0, 2.0)]])
        .expect("a triangle")
        .remove(0);
    let Ok(OpOutput::Extrude { solid, .. }) = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 1.0,
        },
    ) else {
        panic!("the prism")
    };
    let faces =
        crate::planes::collect_planes::<nacre_exact::Rat>(&m, solid).expect("the face table");
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
    let (planes, _, _) = crate::planes::dense_planes(&faces, &canon);
    let jd = crate::planes::test_judge(&planes);
    let ri = Rat::from_int;
    let class = |n: [i128; 3]| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                (0..3).all(|i| (w[i] == ri(0)) == (n[i] == 0))
            })
            .expect("the prism holds a wall with that normal")
    };
    let (px, py, slant) = (class([1, 0, 0]), class([0, 1, 0]), class([1, 1, 0]));
    // The cap is the later-numbered of `x = 0` and `y = 0`, the one that can follow the slanted wall.
    let (cap, along, dir, origin) = if px > py {
        (px, py, [ri(1), ri(0), ri(0)], [ri(-3), ri(5), ri(7)])
    } else {
        (py, px, [ri(0), ri(1), ri(0)], [ri(5), ri(-3), ri(7)])
    };
    let def = nacre_topo::CylinderRat::new(origin, dir, [ri(0), ri(0), ri(1)], BigRat::from(ri(1)))
        .expect("a cylinder");
    let pierce = |a: usize, b: usize| NodeId::pierce(a, b, 0, QuadRoot::Lo);
    let msg = format!("classes: cap {cap}, along {along}, slanted {slant}");
    assert!(
        slant < cap,
        "the cap must be numbered after the slanted wall: {msg}"
    );
    let w = |c: usize| jd.world_rat(c).expect("a named class");
    assert_eq!(
        section_of(&jd, &def, pierce(cap, along)),
        Some(w(cap)),
        "{msg}"
    );
    assert_eq!(
        section_of(&jd, &def, pierce(cap, slant)),
        Some(w(cap)),
        "{msg}"
    );
    assert_eq!(
        section_of(&jd, &def, pierce(along, slant)),
        Some(w(slant)),
        "{msg}"
    );
    assert_eq!(
        crate::planes::across_axis_plane([w(slant), w(cap)], &def),
        Some(w(cap)),
        "{msg}"
    );
    assert_eq!(
        crate::planes::across_axis_plane([w(along), w(slant)], &def),
        None,
        "{msg}"
    );
}

/// **Two points on one ruling stand as their sections do on its generator, not as their planes
/// meet the axis.** A prism over the `zx` quadrilateral `(z, x)`: `(5.5, 1.5)`, `(5.5, 3)`,
/// `(6.5, 3)`, `(5.75, 1.5)`, along `y ∈ [0, 6]`, has the walls `x = 3/2`, `z = 11/2` and the slant
/// `z = 5 + x/2`. Against the cylinder of radius 2 about `z` through `(0, 3)`, the wall `x = 3/2`
/// holds a ruling; the slant stands on it at `5.75`, above `z = 5.5` — though the slant meets the
/// axis at `5`, below. The sections cross, so the order is asked on the generator through the
/// first point, both ways round.
#[test]
fn two_points_on_a_ruling_stand_as_their_sections_do_there() {
    use crate::{OpOutput, Operation, SketchFrame, apply, from_rings};
    use core::cmp::Ordering::{Greater, Less};
    use nacre_exact::{BigRat, Rat};
    let p2 = |u: f64, v: f64| nacre_math::Point2::from_array([u, v]);
    let mut m = Model::new();
    let frame = SketchFrame::world(&m, nacre_exact::Axis::Y);
    let profile = from_rings(vec![vec![
        p2(5.5, 1.5),
        p2(5.5, 3.0),
        p2(6.5, 3.0),
        p2(5.75, 1.5),
    ]])
    .expect("a quadrilateral")
    .remove(0);
    let Ok(OpOutput::Extrude { solid, .. }) = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 6.0,
        },
    ) else {
        panic!("the prism")
    };
    let faces =
        crate::planes::collect_planes::<nacre_exact::Rat>(&m, solid).expect("the face table");
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
    let (planes, _, _) = crate::planes::dense_planes(&faces, &canon);
    let jd = crate::planes::test_judge(&planes);
    let ri = Rat::from_int;
    // The class with this normal's zero pattern through this point.
    let class = |n: [i128; 3], p: [Rat; 3]| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                (0..3).all(|i| (w[i] == ri(0)) == (n[i] == 0))
                    && nacre_exact::dot_rat(&[w[0], w[1], w[2]], &p)
                        .and_then(|d| d.checked_add(w[3]))
                        == Some(ri(0))
            })
            .expect("the prism holds that wall")
    };
    let at = [
        Rat::new(3, 2).expect("3/2"),
        ri(0),
        Rat::new(23, 4).expect("23/4"),
    ];
    let (wall, flat, slant) = (
        class([1, 0, 0], at),
        class([0, 0, 1], [ri(2), ri(0), Rat::new(11, 2).expect("11/2")]),
        class([1, 0, 1], at),
    );
    let def = nacre_topo::CylinderRat::new(
        [ri(0), ri(3), ri(0)],
        [ri(0), ri(0), ri(1)],
        [ri(1), ri(0), ri(0)],
        BigRat::from(ri(4)),
    )
    .expect("a cylinder");
    let low = crossing_on_ruling(&jd, &def, flat, wall, 0, 1).expect("the flat's point");
    let high = crossing_on_ruling(&jd, &def, slant, wall, 0, 1).expect("the slant's point");
    assert_eq!(
        height_order_on_generator(&jd, 0, &def, low, high),
        Some(Less)
    );
    assert_eq!(
        height_order_on_generator(&jd, 0, &def, high, low),
        Some(Greater)
    );
}

/// **A point's height against a curve realizes its generator only where the two sections meet** —
/// [`ChartPoint::order`] on the unit cylinder about `z`, the point on `z = 2`. Against `z = 5` the
/// sections are apart: `Less`, and the point is never realized. Against the slant `z − x = 1`, whose
/// section touches `z = 2` along the generator `x = 1`, the point is realized: on that generator
/// it is on the curve (`Equal`) — asked with no generator, a touch reads as strictly ordered and
/// the point would lose being on the curve — and on `x = −1` it is above it. A point that cannot be
/// realized stays unanswered where the sections meet, however often it is asked.
#[test]
fn a_chart_point_realizes_its_generator_only_where_the_sections_meet() {
    use nacre_exact::Rat;
    use nacre_exact::quad::{CylinderMeet, QuadVal, plane_plane_cylinder};
    use std::cell::Cell;
    use std::cmp::Ordering::{Equal, Greater, Less};
    let z = Rat::from_int;
    let def = nacre_topo::CylinderRat::new(
        [z(0); 3],
        [z(0), z(0), z(1)],
        [z(1), z(0), z(0)],
        nacre_exact::BigRat::from(z(1)),
    )
    .unwrap();
    let at_two = [z(0), z(0), z(1), z(-2)];
    let slant = [z(-1), z(0), z(1), z(-1)];
    let high = [z(0), z(0), z(1), z(-5)];
    let generator = |x: i128| {
        let wall = [z(1), z(0), z(0), z(-x)];
        let Some(CylinderMeet::Tangent { line, s }) =
            plane_plane_cylinder(&wall, &at_two, &def.origin(), &def.dir(), def.r2())
        else {
            panic!("the line x = {x}, z = 2 touches the cylinder")
        };
        (line, QuadVal::from_rat(s))
    };
    for (x, curve, want, calls) in [
        (1, high, Less, 0),
        (1, slant, Equal, 1),
        (-1, slant, Greater, 1),
    ] {
        let n = Cell::new(0);
        let realize = || {
            n.set(n.get() + 1);
            Some(generator(x))
        };
        let p = ChartPoint::lazy(at_two, &realize);
        assert_eq!(p.order(&curve, &def), Some(want), "x = {x}, {curve:?}");
        assert_eq!(
            n.get(),
            calls,
            "realized {} times: x = {x}, {curve:?}",
            n.get()
        );
    }
    let n = Cell::new(0);
    let fail = || {
        n.set(n.get() + 1);
        None
    };
    let p = ChartPoint::lazy(at_two, &fail);
    assert_eq!(p.order(&slant, &def), None, "the touch needs the point");
    assert_eq!(p.order(&slant, &def), None, "asked again after the failure");
    assert_eq!(p.order(&high, &def), Some(Less), "apart needs no point");
    assert_eq!(n.get(), 1, "the failure is remembered");
}

/// **A lateral corner's way out is read from heights alone, and an unread height is no answer.**
/// Arriving `+θ`, back is `−θ` along the same line (key `5`): with that line leaving `−θ` and
/// nothing else, the walk turns back along it — the way back is the last resort, not refused.
/// Two lines leaving `+θ` order by the height just after: the lower is the more right, so the
/// higher goes first after the ruling up — and a comparator that cannot answer gives `None`.
#[test]
fn a_chart_corner_leaves_by_heights_and_refuses_an_unread_one() {
    use core::cmp::Ordering;
    let height = |_: bool, a: u32, b: u32| Some(a.cmp(&b));
    let back = ChartWay::West(5);
    assert_eq!(chart_way_out(back, &[ChartWay::West(5)], height), Some(0));
    let ways = [ChartWay::East(1), ChartWay::East(2), ChartWay::Down];
    assert_eq!(
        chart_way_out(back, &ways, height),
        Some(1),
        "the higher +θ line"
    );
    assert_eq!(
        chart_way_out(back, &[ChartWay::Up, ChartWay::East(2)], height),
        Some(0),
        "up before any +θ line"
    );
    let unread = |_: bool, _: u32, _: u32| None::<Ordering>;
    assert_eq!(chart_way_out(back, &ways, unread), None);
    assert_eq!(chart_way_out(back, &[], height), None);
}
