use super::*;
use nacre_exact::Rat;

fn r(n: i128) -> Rat {
    Rat::from_int(n)
}

/// **The funnel's tilt is the truth's nearest `f64`s** — [`rim_tilt`] on the paid budget against
/// [`nacre_exact::rim_tilt_f64`], bit for bit, on stated cylinders whose axis is not a unit
/// (`|A| = 2, 3, √11`) and whose seam is off every plane's slope (`t₁ ≠ 0`), under planes that
/// give irrational tilts. The fixtures of the boolean suite state unit axes and tilt along the
/// seam, so this is where the `|A|` factor and `t₁`'s sign are held: dropping the one or turning
/// the other turns it red.
#[test]
fn the_funnels_tilt_is_the_truths() {
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let mut m = Model::new();
    let planes: Vec<_> = [
        ([1.0, 3.0, 5.0], [[0, 0, 0], [5, 0, -1], [0, 5, -3]]),
        ([2.0, -1.0, 7.0], [[0, 0, 0], [1, 2, 0], [0, 7, 1]]),
        (
            [10_000.0, -1.0, 2.0],
            [[0, 0, 0], [1, 10_000, 0], [0, 2, 1]],
        ),
    ]
    .into_iter()
    .map(|(n, pts)| {
        m.push_plane(
            nacre_geom::Plane::from_point_normal(
                Point3::origin(),
                nacre_math::Vector3::from_array(n),
            )
            .unwrap(),
            pts.map(|p| p.map(r)),
            None,
            nacre_topo::Orientation::Forward,
        )
        .0
    })
    .collect();
    let mut asked = 0;
    for (dir, seam) in [
        ([0, 0, 2], [3, 4, 0]),
        ([1, 2, 2], [2, 1, -2]),
        ([1, 1, 3], [1, -1, 0]),
    ] {
        let def = nacre_topo::CylinderDef::new(
            [q(1, 4), q(-3, 2), r(2)],
            dir.map(r),
            seam.map(r),
            nacre_exact::BigRat::square_of(q(7, 10)),
        )
        .unwrap();
        let f = |v: [i128; 3]| nacre_math::Vector3::from_array(v.map(|x| x as f64));
        let figure = nacre_geom::Cylinder::from_axis(
            Point3::from_array([0.25, -1.5, 2.0]),
            f(dir),
            f(seam),
            0.7,
        )
        .unwrap();
        let cyl = m.push_cylinder(figure, def.clone(), None);
        for &plane in &planes {
            let name = m.world_plane_name(plane).unwrap();
            let truth = nacre_exact::rim_tilt_f64(&name, &def).expect("oblique");
            assert!(
                truth[1] != 0.0,
                "{dir:?} {name:?}: the seam is off the slope"
            );
            match rim_tilt(&m, [cyl, plane], Budget::Paid, &mut PlaneMemo::default()) {
                Road::Realized((tilt, _)) => assert_eq!(tilt, truth, "{dir:?} {name:?}"),
                other => panic!("{dir:?} {name:?}: {other:?}"),
            }
            asked += 1;
        }
    }
    assert_eq!(asked, 9);
}

/// **A tilt far under the coincidence limit is still a tilt.** The rod of radius `10⁻¹⁸` on
/// the z axis under the plane `x + 10³⁷ z = 0` tilts by `t = [−10⁻⁵⁵, 0]` — below `2⁻¹⁸⁰`, so
/// read with a point's floor of `1` it is `[0, 0]`, which is no tilt (`Ellipse::with_tilt`
/// refuses it) and leaves the rim with no curve where the world's road builds one. The funnel
/// reads it at its own size: the truth's nearest `f64`s, bit for bit.
#[test]
fn a_tilt_under_the_coincidence_limit_is_read_at_its_own_size() {
    let mut m = Model::new();
    let plane = m
        .push_plane(
            nacre_geom::Plane::from_point_normal(
                Point3::origin(),
                nacre_math::Vector3::from_array([-1.0, 0.0, -1e37]),
            )
            .unwrap(),
            [[0, 0, 0], [0, 1, 0], [10i128.pow(37), 0, -1]].map(|p| p.map(r)),
            None,
            nacre_topo::Orientation::Forward,
        )
        .0;
    let radius = Rat::new(1, 10i128.pow(18)).unwrap();
    let def = nacre_topo::CylinderDef::new(
        [r(0); 3],
        [r(0), r(0), r(1)],
        [r(1), r(0), r(0)],
        nacre_exact::BigRat::square_of(radius),
    )
    .unwrap();
    let figure = nacre_geom::Cylinder::from_axis(
        Point3::origin(),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
        1e-18,
    )
    .unwrap();
    let cyl = m.push_cylinder(figure, def.clone(), None);
    let name = m.world_plane_name(plane).unwrap();
    let truth = nacre_exact::rim_tilt_f64(&name, &def).expect("oblique");
    assert_eq!(
        truth.map(f64::to_bits),
        [(-1e-55f64).to_bits(), 0.0f64.to_bits()]
    );
    match rim_tilt(&m, [cyl, plane], Budget::Paid, &mut PlaneMemo::default()) {
        Road::Realized((tilt, _)) => {
            assert_eq!(tilt.map(f64::to_bits), truth.map(f64::to_bits));
        }
        other => panic!("{other:?}"),
    }
}

/// **A definition that names no point is refused as such, not stopped as a cost.** Three planes
/// sharing a line and two parallel planes with a third: every road answers `NoPoint` — the
/// cheap road, the paid road on the pushed vertex, and a cheap road stopped past the replay
/// budget — and the funnel files the vertex `Unrealized`, so the refine door counts it as
/// having no way rather than as undecided. Without reading the names, the mixed road would meet
/// the planes rung after rung and the cache would say `Ceiling`.
#[test]
fn a_definition_that_names_no_point_is_refused_as_such() {
    let mut m = Model::new();
    let plane = |m: &mut Model, pts: [[Rat; 3]; 3], n: [f64; 3]| {
        m.push_plane(
            nacre_geom::Plane::from_point_normal(
                Point3::origin(),
                nacre_math::Vector3::from_array(n),
            )
            .unwrap(),
            pts,
            None,
            nacre_topo::Orientation::Forward,
        )
        .0
    };
    let diagonal = plane(
        &mut m,
        [[r(0), r(0), r(0)], [r(1), r(-1), r(0)], [r(0), r(0), r(1)]],
        [-1.0, -1.0, 0.0],
    );
    let lid = plane(
        &mut m,
        [[r(0), r(0), r(1)], [r(1), r(0), r(1)], [r(0), r(1), r(1)]],
        [0.0, 0.0, 1.0],
    );
    let w = |a| m.seeded_plane(a);
    let (x0, y0, z0) = (
        w(nacre_exact::Axis::X),
        w(nacre_exact::Axis::Y),
        w(nacre_exact::Axis::Z),
    );
    for (what, tri) in [("pencil", [x0, y0, diagonal]), ("parallel", [z0, lid, x0])] {
        let def = Vertex::ThreePlane(tri);
        assert_eq!(
            m.vertex_named_meet(&def),
            Some(NamedMeet::NoPoint),
            "{what}"
        );
        assert_eq!(
            realize_vertex_cache(&m, &def),
            Err(CacheDecline::Cannot(RealizeError::NoPoint)),
            "{what}: the cheap road"
        );
        assert_eq!(
            read_without_replay(&m, &def).err(),
            Some(CacheDecline::Cannot(RealizeError::NoPoint)),
            "{what}: the road past the budget"
        );
        let vh = push_vertex_realized(
            &mut m,
            def,
            PointCache::Unrealized {
                value: Point3::origin(),
            },
            ChainLink::Fresh,
        );
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Unrealized { .. }),
            "{what}: {:?}",
            m.vertex_cache(vh)
        );
        assert_eq!(
            realize_vertex(&m, vh, Precision::NearestF64).err(),
            Some(RealizeError::NoPoint),
            "{what}: the paid road"
        );
    }
}

/// **A turned cylinder's cache is its chain realized and rounded once — the same `f64` at twice
/// the precision.** A cylinder turned 37° about `x` and one turned 30° about `y`, both about
/// pivots off the origin (so a direction replayed as a point would carry the pivot's
/// translation and miss), have no world statement; the cache their push left is read against
/// [`world_cylinder_hp`] at 512 bits, rounded the same way.
#[test]
fn a_turned_cylinder_cache_is_its_chain_rounded_once() {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    for (axis, deg, pivot) in [
        (Axis::X, 37, [r(1), r(0), r(0)]),
        (Axis::Y, 30, [r(0), r(1), r(2)]),
    ] {
        let mut m = Model::new();
        let c = crate::fixtures::cylinder(
            &mut m,
            Point3::from_array([1.0, 2.0, 0.5]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            1.5,
            2.0,
        );
        let Ok(crate::OpOutput::Transform { solid }) = crate::apply(
            &mut m,
            &crate::Operation::Transform {
                solid: c.solid,
                isometry: Isometry::rotation(Rotation {
                    axis,
                    pivot,
                    angle: Angle::from_deg(r(deg)).unwrap(),
                }),
            },
        ) else {
            panic!("the turn")
        };
        let lateral = m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .map(|&f| m.face(f).surface)
            .find(|&s| matches!(m.surface(s), Surface::Cylinder { .. }))
            .expect("a lateral face");
        let Surface::Cylinder { def, motion } = m.surface(lateral).clone() else {
            unreachable!()
        };
        assert!(
            motion.is_some() && m.world_cylinder_def(lateral).is_err(),
            "{axis:?}"
        );
        let statement = CylinderStatement::read(&def).expect("the statement");
        let hp = world_cylinder_hp(&m, &def, &statement, motion, 512).expect("the chain");
        let read = |v: [HpBounded; 3]| Realization(Arm::Approached(v)).to_f64().unwrap().0;
        let Some(cache) = m.surface_cache(lateral).cylinder() else {
            unreachable!()
        };
        assert_eq!(
            cache.axis().origin().as_array(),
            read(hp.origin),
            "{axis:?}"
        );
        assert_eq!(
            cache.axis().direction().as_array(),
            read(unit(hp.axis, 512).unwrap()),
            "{axis:?}"
        );
        assert_eq!(
            cache.ref_dir().as_array(),
            read(unit(hp.seam, 512).unwrap()),
            "{axis:?}"
        );
        assert_eq!(cache.radius(), 1.5);
        // And independently: the original cylinder's cache turned in `f64`.
        let pv = pivot.map(|r| r.to_f64());
        let deg = f64::from(deg as i32);
        let at = |p: [f64; 3]| turned_approx(p, axis, deg, pv);
        let dir = |v: [f64; 3]| {
            let (a, o) = (at(v), at([0.0; 3]));
            [a[0] - o[0], a[1] - o[1], a[2] - o[2]]
        };
        assert!(
            near(cache.axis().origin().as_array(), at([1.0, 2.0, 0.5])),
            "{axis:?}"
        );
        assert!(
            near(cache.axis().direction().as_array(), dir([0.0, 0.0, 1.0])),
            "{axis:?}"
        );
        assert!(
            near(cache.ref_dir().as_array(), dir([1.0, 0.0, 0.0])),
            "{axis:?}"
        );
    }
}

/// `p` turned `deg` degrees about `axis` through `pivot`, in `f64` — the independent reading the
/// turned-cylinder locks hold the realizations to (a derivation that shares nothing with the
/// chain replay it checks).
fn turned_approx(p: [f64; 3], axis: nacre_exact::Axis, deg: f64, pivot: [f64; 3]) -> [f64; 3] {
    let (s, c) = deg.to_radians().sin_cos();
    let v = [p[0] - pivot[0], p[1] - pivot[1], p[2] - pivot[2]];
    let w = match axis {
        nacre_exact::Axis::X => [v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]],
        nacre_exact::Axis::Y => [c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2]],
        nacre_exact::Axis::Z => [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]],
    };
    [w[0] + pivot[0], w[1] + pivot[1], w[2] + pivot[2]]
}

fn near(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12)
}

/// The seam vertices of `solid`'s faces, each with the `f64` of [`seam_point_met`] at 512 bits.
fn seams_met(m: &Model, solid: Handle<nacre_topo::Solid>) -> Vec<(Handle<Vertex>, [f64; 3])> {
    let mut out = Vec::new();
    for &fh in &m.shell(m.solid(solid).outer).faces {
        let f = m.face(fh);
        for he in std::iter::once(&f.outer).flat_map(|lp| lp.half_edges.iter()) {
            for vh in m.edge(he.edge).vertices {
                if let Vertex::OnSeam([cyl, cap]) = *m.vertex(vh)
                    && !out.iter().any(|&(v, _)| v == vh)
                {
                    let p = seam_point_met(m, cyl, cap, 512).expect("the seam meets its cap");
                    out.push((vh, Realization(Arm::Approached(p)).to_f64().unwrap().0));
                }
            }
        }
    }
    out
}

/// **Two roads, one point.** Where the cylinder and its caps are stated in the world, the seam
/// realized on the rational road (`centre + r·ê`) and met in the world agree to the bit — an
/// axis-aligned cylinder off the origin and a 3-4-5 tilted one.
#[test]
fn the_seam_met_in_the_world_is_the_stated_seam() {
    for axis in [[0.0, 0.0, 1.0], [0.0, 0.6, 0.8]] {
        let mut m = Model::new();
        let c = crate::fixtures::cylinder(
            &mut m,
            Point3::from_array([1.0, 2.0, 0.5]),
            nacre_math::Vector3::from_array(axis),
            1.5,
            2.0,
        );
        let seams = seams_met(&m, c.solid);
        assert!(!seams.is_empty(), "{axis:?}");
        for (vh, met) in seams {
            let Vertex::OnSeam([cyl, cap]) = *m.vertex(vh) else {
                unreachable!()
            };
            assert!(
                m.world_cylinder_def(cyl).is_ok(),
                "{axis:?}: a stated cylinder"
            );
            let stated = seam_point_stated(&m, cyl, cap, 512).expect("the stated road");
            assert_eq!(
                Realization(Arm::Approached(stated)).to_f64().unwrap().0,
                met,
                "{axis:?}"
            );
        }
    }
}

/// **A turned cylinder's seam is met in the world.** Three placements where the cap and the
/// cylinder ride different chains or none of them folds — a cylinder turned about its own axis
/// (its caps, fixed by the turn, stay as stated), one on an axis whose frame is a node (its
/// base cap is the frame's plane), and one turned twice: every seam vertex is `Realized`, its
/// cache the met point at 512 bits rounded the same way.
#[test]
fn a_turned_cylinder_seam_is_realized_where_it_meets_its_cap() {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    let turn = |m: &mut Model, s, axis, deg: i128, pivot: [Rat; 3]| {
        let Ok(crate::OpOutput::Transform { solid }) = crate::apply(
            m,
            &crate::Operation::Transform {
                solid: s,
                isometry: Isometry::rotation(Rotation {
                    axis,
                    pivot,
                    angle: Angle::from_deg(r(deg)).unwrap(),
                }),
            },
        ) else {
            panic!("the turn")
        };
        solid
    };
    let up = nacre_math::Vector3::from_array([0.0, 0.0, 1.0]);
    let base = Point3::from_array([1.0, 2.0, 0.5]);
    // The independent reading: the unturned seam points `(2.5, 2, 0.5)` and `(2.5, 2, 2.5)`
    // turned in `f64`; for the frame node, the cylinder's own definition.
    let seams_before = [[2.5, 2.0, 0.5], [2.5, 2.0, 2.5]];
    type Check = Box<dyn Fn([f64; 3]) -> bool>;
    let turned_from = |steps: Vec<(Axis, f64, [f64; 3])>| -> Check {
        Box::new(move |p| {
            seams_before.iter().any(|&q| {
                let q = steps
                    .iter()
                    .fold(q, |q, &(a, d, pv)| turned_approx(q, a, d, pv));
                near(p, q)
            })
        })
    };
    // The tilted circle is drawn off its frame's origin, at `0.5·û`: on the origin the
    // cylinder's world statement is rational (its axis runs along `ŵ`, its seam along `û`), and
    // `0.5·û` is not — no tilted axis here has a rational length.
    let tilted = nacre_math::Vector3::from_array([1.0, 1.0, 1.0]);
    let tilted_plane = crate::SketchPlane::from_origin_normal(base, tilted).expect("a normal");
    let centre = base + tilted_plane.x_axis * 0.5;
    let on_the_tilted_rim: Check = Box::new(move |p| {
        let k = 1.0 / 3f64.sqrt();
        let c = centre.as_array();
        let v = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
        let h = (v[0] + v[1] + v[2]) * k;
        let radial = (v.iter().map(|c| c * c).sum::<f64>() - h * h).sqrt();
        (radial - 1.5).abs() < 1e-12 && (h.abs() < 1e-12 || (h - 2.0).abs() < 1e-12)
    });
    let cases: Vec<(&str, Model, Handle<nacre_topo::Solid>, Check)> = vec![
        {
            let mut m = Model::new();
            let c = crate::fixtures::cylinder(&mut m, base, up, 1.5, 2.0);
            let s = turn(&mut m, c.solid, Axis::Z, 37, [r(1), r(0), r(0)]);
            let check = turned_from(vec![(Axis::Z, 37.0, [1.0, 0.0, 0.0])]);
            ("about its own axis", m, s, check)
        },
        {
            let mut m = Model::new();
            let Ok(crate::OpOutput::DatumPlane { frame, .. }) = crate::apply(
                &mut m,
                &crate::Operation::DatumPlane {
                    def: crate::DatumDef::Stated(tilted_plane),
                },
            ) else {
                panic!("the tilted datum")
            };
            let ring = crate::Ring2d::circle(nacre_math::Point2::from_array([0.5, 0.0]), 1.5)
                .expect("a circle");
            let Ok(crate::OpOutput::Extrude { solid, .. }) = crate::apply(
                &mut m,
                &crate::Operation::Extrude {
                    frame,
                    profile: crate::Profile2d::from_normalized_rings(ring, vec![]),
                    dist: 2.0,
                },
            ) else {
                panic!("the tilted cylinder")
            };
            ("on a frame node", m, solid, on_the_tilted_rim)
        },
        {
            let mut m = Model::new();
            let c = crate::fixtures::cylinder(&mut m, base, up, 1.5, 2.0);
            let s = turn(&mut m, c.solid, Axis::X, 37, [r(0), r(1), r(0)]);
            let s = turn(&mut m, s, Axis::Y, 30, [r(2), r(0), r(1)]);
            let check = turned_from(vec![
                (Axis::X, 37.0, [0.0, 1.0, 0.0]),
                (Axis::Y, 30.0, [2.0, 0.0, 1.0]),
            ]);
            ("turned twice", m, s, check)
        },
    ];
    for (what, m, solid, check) in cases {
        let seams = seams_met(&m, solid);
        assert!(!seams.is_empty(), "{what}");
        for (vh, met) in seams {
            let Vertex::OnSeam([cyl, _]) = *m.vertex(vh) else {
                unreachable!()
            };
            assert!(
                m.world_cylinder_def(cyl).is_err(),
                "{what}: no world statement"
            );
            let PointCache::Realized { value: coord, .. } = m.vertex_cache(vh) else {
                panic!("{what}: {:?}", m.vertex_cache(vh))
            };
            assert_eq!(coord.as_array(), met, "{what}");
            assert!(
                check(met),
                "{what}: {met:?} is not where the definition puts it"
            );
        }
    }
}

/// **A refusal the statement shows is no cost.** A cylinder statement whose rationals leave
/// `Rat` — `e₁·e₁` past `i128`, or the tip `o + dir` — has no road at any depth, so on a chain
/// one node past [`CHEAP_REPLAY_COST_CAP`] the cheap road answers `Unrealized`, not `Ceiling`
/// (a promise that a paid realization can still answer); a rim's centre, which reads only the
/// tip `o + dir`, and a tilted rim's tilt likewise. The fixture's own statement on that chain
/// is the control: stopped by the cost.
#[test]
fn a_statement_with_no_road_is_refused_before_the_cost_is_weighed() {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    let mut m = Model::new();
    let mut solid = crate::fixtures::cylinder(
        &mut m,
        Point3::from_array([1.0, 2.0, 0.5]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        1.5,
        2.0,
    )
    .solid;
    for _ in 0..=CHEAP_REPLAY_COST_CAP {
        let Ok(crate::OpOutput::Transform { solid: s }) = crate::apply(
            &mut m,
            &crate::Operation::Transform {
                solid,
                isometry: Isometry::rotation(Rotation {
                    axis: Axis::X,
                    pivot: [r(0); 3],
                    angle: Angle::from_deg(r(37)).unwrap(),
                }),
            },
        ) else {
            panic!("the turn")
        };
        solid = s;
    }
    let def_cyl = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .map(|&f| m.face(f).surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("a lateral face");
    let Surface::Cylinder { def, motion } = m.surface(def_cyl).clone() else {
        unreachable!()
    };
    assert!(motion.is_some_and(|leaf| m.chain_deeper_than(leaf, CHEAP_REPLAY_COST_CAP)));
    assert!(matches!(
        cylinder_realization(&m, &def, motion, Budget::Cheap),
        Road::Ceiling
    ));
    let z = [r(0), r(0), r(1)];
    for (what, origin, ref_dir) in [
        ("e₁·e₁", [r(0); 3], [r(1 << 64), r(0), r(0)]),
        ("o + dir", [r(0), r(0), r(i128::MAX)], [r(1), r(0), r(0)]),
    ] {
        let wide =
            nacre_topo::CylinderDef::new(origin, z, ref_dir, nacre_exact::BigRat::from(r(1)))
                .unwrap();
        assert!(CylinderStatement::read(&wide).is_none(), "{what}");
        assert!(
            matches!(
                cylinder_realization(&m, &wide, motion, Budget::Cheap),
                Road::Unrealized
            ),
            "{what}"
        );
    }
    // A rim's centre reads only the axis tip, and reads it before its cost the same way.
    let cap = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .map(|&f| m.face(f).surface)
        .find(|&h| matches!(m.surface(h), Surface::Plane { .. }))
        .expect("a cap");
    let tipless = nacre_topo::CylinderDef::new(
        [r(0), r(0), r(i128::MAX)],
        z,
        [r(1), r(0), r(0)],
        nacre_exact::BigRat::from(r(1)),
    )
    .unwrap();
    let figure = nacre_geom::Cylinder::from_axis(
        Point3::from_array([0.0, 0.0, 0.0]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
        1.0,
    )
    .unwrap();
    let cyl = push_cylinder_realized(&mut m, figure, tipless, motion);
    for pair in [[cyl, cap], [cap, cyl]] {
        assert!(matches!(
            rim_centre(&m, pair, Budget::Cheap, &mut PlaneMemo::default()),
            Road::Unrealized
        ));
    }
    assert!(matches!(
        rim_centre(&m, [def_cyl, cap], Budget::Cheap, &mut PlaneMemo::default()),
        Road::Ceiling
    ));
    // A tilted rim's tilt reads the whole statement before its cost the same way: an axis
    // `(0, 1, 1)` is oblique to the cap.
    let slant = [r(0), r(1), r(1)];
    for (what, origin, ref_dir, ceiling) in [
        ("control", [r(0); 3], [r(1), r(0), r(0)], true),
        ("e₁·e₁", [r(0); 3], [r(1 << 64), r(0), r(0)], false),
        (
            "o + dir",
            [r(0), r(0), r(i128::MAX)],
            [r(1), r(0), r(0)],
            false,
        ),
    ] {
        let def =
            nacre_topo::CylinderDef::new(origin, slant, ref_dir, nacre_exact::BigRat::from(r(1)))
                .unwrap();
        let cyl = push_cylinder_realized(&mut m, figure, def, motion);
        assert_eq!(
            m.plane_cylinder_relation(cap, cyl),
            Some(nacre_exact::AxisRelation::Oblique),
            "{what}"
        );
        let road = rim_tilt(&m, [cyl, cap], Budget::Cheap, &mut PlaneMemo::default());
        match ceiling {
            true => assert!(matches!(road, Road::Ceiling), "{what}: {road:?}"),
            false => assert!(matches!(road, Road::Unrealized), "{what}: {road:?}"),
        }
    }
}

/// **Past the replay budget the seam waits for the paid door, and the door answers.** A cylinder
/// turned 193 times — its chain one node past [`CHEAP_REPLAY_COST_CAP`] — keeps its seam
/// vertices `Ceiling` (the cheap road declines by cost, not for want of a road), and
/// [`refine_caches`] raises every one of them to `Realized` through the same meet.
#[test]
fn a_seam_past_the_replay_budget_waits_for_the_paid_door() {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    let mut m = Model::new();
    let mut solid = crate::fixtures::cylinder(
        &mut m,
        Point3::from_array([1.0, 2.0, 0.5]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        1.5,
        2.0,
    )
    .solid;
    for _ in 0..=CHEAP_REPLAY_COST_CAP {
        let Ok(crate::OpOutput::Transform { solid: s }) = crate::apply(
            &mut m,
            &crate::Operation::Transform {
                solid,
                isometry: Isometry::rotation(Rotation {
                    axis: Axis::X,
                    pivot: [r(0); 3],
                    angle: Angle::from_deg(r(37)).unwrap(),
                }),
            },
        ) else {
            panic!("the turn")
        };
        solid = s;
    }
    let seams: Vec<Handle<Vertex>> = m
        .reachable()
        .vertices
        .into_iter()
        .filter(|&v| matches!(*m.vertex(v), Vertex::OnSeam(_)))
        .filter(|&v| {
            m.shell(m.solid(solid).outer).faces.iter().any(|&f| {
                m.face(f)
                    .outer
                    .half_edges
                    .iter()
                    .any(|he| m.edge(he.edge).vertices.contains(&v))
            })
        })
        .collect();
    assert!(!seams.is_empty());
    // On that chain the cylinder funnel leaves a new statement the figure it was handed, bit
    // for bit. This pins the outcome, not the cost guard: past 192 turns the 256-bit rung
    // cannot decide either (the cap is sized so it can inside it), so the funnel without its
    // depth test answers the same — measured, that plant stays green. The guard's effect is
    // the replay not paid, which no result shows.
    let Some(Surface::Cylinder { def, motion }) = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .map(|&f| m.surface(m.face(f).surface).clone())
        .find(|s| matches!(s, Surface::Cylinder { .. }))
    else {
        panic!("a lateral face")
    };
    let wider = nacre_topo::CylinderDef::new(
        def.origin(),
        def.dir(),
        def.ref_dir(),
        nacre_exact::BigRat::from(r(4)),
    )
    .unwrap();
    let figure = nacre_geom::Cylinder::from_axis(
        Point3::from_array([0.1, 0.2, 0.3]),
        nacre_math::Vector3::from_array([0.0, 0.6, 0.8]),
        nacre_math::Vector3::from_array([1.0, 0.0, 0.0]),
        2.0,
    )
    .unwrap();
    let h = push_cylinder_realized(&mut m, figure, wider, motion);
    assert_eq!(m.surface_cache(h).cylinder(), Some(&figure));
    for &v in &seams {
        assert!(
            matches!(m.vertex_cache(v), PointCache::Ceiling { .. }),
            "{:?}",
            m.vertex_cache(v)
        );
    }
    let report = refine_caches(&mut m).vertices;
    assert!(report.refined >= seams.len(), "{report:?}");
    for &v in &seams {
        assert!(
            matches!(m.vertex_cache(v), PointCache::Realized { .. }),
            "{:?}",
            m.vertex_cache(v)
        );
    }
}

/// A reference direction that leans along the axis must lose exactly that lean.
#[test]
fn the_perpendicular_component_removes_the_axial_lean() {
    let axis = [r(0), r(0), r(1)];
    // Already perpendicular: unchanged up to the `m·m` scale (1 here).
    assert_eq!(
        perp_component(&[r(1), r(0), r(0)], &axis).unwrap(),
        [r(1), r(0), r(0)]
    );
    // Leaning: `(1,0,5)` against `+z` keeps only its `x`.
    assert_eq!(
        perp_component(&[r(1), r(0), r(5)], &axis).unwrap(),
        [r(1), r(0), r(0)]
    );
    // A non-unit axis scales but still projects: `(0,0,2)` gives `m·m = 4`.
    assert_eq!(
        perp_component(&[r(3), r(0), r(7)], &[r(0), r(0), r(2)]).unwrap(),
        [r(12), r(0), r(0)]
    );
}

/// **The rank is the order about the cylinder's axis from its `ref_dir`.**
///
/// The oracle the integration test uses — "the point is on the cylinder" — is satisfied by
/// *both* rulings, so swapping them leaves it green (planted and measured). This asks the
/// question that actually distinguishes them. The wall `x = 0` cuts the cylinder about
/// `(2, 2)` of radius 3 in the rulings `y = 2 ± √5`: from `+x` the upper one sits near 132°
/// and the lower near 228°, so the upper is rank 0; from `(−1, −1, 0)` (225°) the lower sits
/// near 3° and comes first.
#[test]
fn the_rank_runs_about_the_axis_from_the_seam() {
    let ys = |seam: [Rat; 3]| {
        let def = nacre_topo::CylinderDef::new(
            [r(2), r(2), r(0)],
            [r(0), r(0), r(1)],
            seam,
            nacre_exact::BigRat::from(r(9)),
        )
        .expect("a cylinder");
        wall_rulings(&def, &[r(1), r(0), r(0), r(0)])
            .expect("no overflow")
            .iter()
            .map(|(line, s)| nacre_exact::quad::branch_point_approx(line, s)[1])
            .collect::<Vec<_>>()
    };
    let (up, down) = (2.0 + 5f64.sqrt(), 2.0 - 5f64.sqrt());
    let near = |got: Vec<f64>, want: [f64; 2]| {
        got.len() == 2 && (0..2).all(|k| (got[k] - want[k]).abs() < 1e-12)
    };
    assert!(near(ys([r(1), r(0), r(0)]), [up, down]));
    assert!(near(ys([r(-1), r(-1), r(0)]), [down, up]));
}

/// **A read-out coordinate's error covers its rounding, at any size.** An exact arm whose
/// coordinate is subnormal (`3·2⁻¹⁰⁷⁴ + 2⁻¹¹⁰⁰`) or rounds to `0.0` (`2⁻¹¹⁰⁰`) carries an error
/// no smaller than its distance to the truth, as an ordinary one (`1/3`) does. The bound is
/// read at its lower end — `Mag::exp2` is an upper exponent, and reading it there would pass a
/// bound short of the gap.
#[test]
fn a_read_out_coordinate_s_error_covers_its_rounding_at_any_size() {
    // Over the common denominator `3·2¹¹⁰⁰`.
    let d = BigInt::from(3) << 1100usize;
    let n = [
        (BigInt::from(9) << 26usize) + 3,
        BigInt::from(3),
        BigInt::from(1) << 1100usize,
    ];
    let (v, e) = Realization(Arm::Exact(n.clone(), d.clone()))
        .to_f64()
        .expect("every coordinate names an f64");
    // `|n/d − v| ≤ 2^(x−1)`, cleared of denominators: `v = m·2^s` exactly from its bits.
    const A: usize = 2300;
    let mut wrong = Vec::new();
    for k in 0..3 {
        let b = v[k].to_bits();
        let raw = ((b >> 52) & 0x7ff) as i64;
        let frac = b & ((1u64 << 52) - 1);
        let (m, s) = match raw {
            0 => (frac, -1074),
            _ => (frac | (1u64 << 52), raw - 1075),
        };
        let gap = ((&n[k] << A) - ((BigInt::from(m) * &d) << (A as i64 + s) as usize))
            .magnitude()
            .clone();
        let ok = match e[k].exp2() {
            None => gap == num_bigint::BigUint::from(0u8),
            Some(x) => gap <= (d.magnitude() << (A as i64 + x - 1) as usize),
        };
        if !ok {
            wrong.push(format!("axis {k}: value {:e}, error {:?}", v[k], e[k]));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
