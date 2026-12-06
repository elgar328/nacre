use super::*;

/// The canonical form is the sorted triple, and the constructor is the only way to get one —
/// so the same three planes named in any order are **one** name.
///
/// The expected value is written out rather than derived, because a test that re-derives it
/// through the constructor would agree with the constructor however the constructor behaved.
#[test]
fn three_planes_names_one_vertex_however_it_is_spelled() {
    let canonical = NodeId(NodeKind::ThreePlane([2, 5, 9]));
    for spelling in [
        [2, 5, 9],
        [2, 9, 5],
        [5, 2, 9],
        [5, 9, 2],
        [9, 2, 5],
        [9, 5, 2],
    ] {
        assert_eq!(
            NodeId::three_planes(Canon3::three(spelling)),
            canonical,
            "{spelling:?} names the same vertex as [2, 5, 9]"
        );
    }
    assert_eq!(
        three_plane_name(canonical),
        Some([2, 5, 9]),
        "and the door agrees"
    );
}

/// **`Ord` is the bare triple's lexicographic order** — the proposition the whole migration
/// to this type stands on. Rules read it that would answer differently if it moved:
/// `Aliases::union_point`'s "smallest name wins", `merge_component`'s sorted ring starts, and
/// `reuse::canonical`'s ring rotation.
///
/// Each expected sign is written by hand from the pair, not computed from either operand, so
/// the test cannot agree with a wrong implementation by sharing its derivation.
#[test]
fn a_name_orders_like_the_triple_it_is() {
    use std::cmp::Ordering::{Equal, Greater, Less};
    for (a, b, want) in [
        ([0, 1, 2], [0, 1, 3], Less),    // last component decides
        ([0, 1, 3], [0, 1, 2], Greater), // …and antisymmetrically
        ([0, 2, 9], [0, 3, 4], Less),    // middle decides before last
        ([1, 0, 0], [0, 9, 9], Greater), // first decides before middle
        ([4, 4, 4], [4, 4, 4], Equal),
    ] {
        assert_eq!(
            NodeId(NodeKind::ThreePlane(a)).cmp(&NodeId(NodeKind::ThreePlane(b))),
            want,
            "{a:?} vs {b:?}"
        );
    }
}

/// **A pierce point named either way round is one name** — the [`NodeId::three_planes`]
/// proposition for the second variant, where the canonicalization is bigger than a sort.
///
/// The expected values are written from the rule's sentence, not by calling the constructor a
/// second time. The rule itself is [`crate::combinatorics::QuadRoot::canonical`]'s, and its own
/// locks (`swapping_the_planes_trades_the_two_roots_names` below) are what say the *geometry*
/// agrees; this only says the name reads it.
#[test]
fn a_pierce_is_one_name_however_the_pair_is_handed_in() {
    use crate::combinatorics::QuadRoot::{Double, Hi, Lo};
    for (root, other) in [(Lo, Hi), (Hi, Lo), (Double, Double)] {
        assert_eq!(
            NodeId::pierce(9, 2, 7, root),
            NodeId::pierce(2, 9, 7, other),
            "{root:?} handed in descending is {other:?} in stored order"
        );
    }
    // And the two roots of one pair stay **two** names — a canonicalization that collapsed
    // them would make this pass by making everything equal.
    assert_ne!(NodeId::pierce(2, 9, 7, Lo), NodeId::pierce(2, 9, 7, Hi));
    // A different cylinder through the same two planes is a different point.
    assert_ne!(NodeId::pierce(2, 9, 7, Lo), NodeId::pierce(2, 9, 8, Lo));
}

/// **The door tells the two variants apart, and `Ord` places them deterministically.**
///
/// The order itself is a *choice* — derived `Ord` puts every `ThreePlane` before every `Pierce`, so
/// "the smallest name wins" gains a systematic lean toward three-plane names at the six rules that
/// read it. It is written down here rather than left to be discovered.
#[test]
fn the_two_variants_are_told_apart_and_ordered() {
    let three = NodeId::three_planes(Canon3::three([9, 2, 5]));
    let pierce = NodeId::pierce(2, 9, 7, crate::combinatorics::QuadRoot::Lo);
    assert_eq!(three_plane_name(three), Some([2, 5, 9]));
    assert_eq!(
        three_plane_name(pierce),
        None,
        "a pierce point has no triple"
    );
    assert!(
        three < pierce,
        "declaration order: ThreePlane before Pierce"
    );
    // The probe helper drops exactly the pierce node, and keeps the ring's order otherwise.
    assert_eq!(
        three_plane_probes([pierce, three, pierce]),
        vec![[2, 5, 9]],
        "a probe list may lose a member; that is its licence"
    );
}

/// **The chart's shape, stated from the rule rather than from itself.**
///
/// One normal carries every clause: `n = 3e19 * (1, 2, 3)` is **wide** (a component of `9e19`,
/// whose square leaves `i128`, so an unrescaled `e2` is `None`) and **tilted** (`n_k != 0` for
/// the chosen `k`, without which two of the four clauses below cannot fail).
///
/// **The expected axes are written out by hand from `e1 = ê_k × n`, `e2 = n × e1`, never by calling
/// `of_normal` a second time.** Comparing `of_normal(K·n)` against `of_normal(n)` would let a chart
/// that ignores magnitude entirely (dropping a coordinate — which the walk and the cap witnesses
/// cannot take, nine census rows measured) pass on both sides. An oracle has to come from the
/// inputs.
///
/// Cross-check on `e2`: `n × (ê₀ × n) = |n|²ê₀ − n₀n = 14(1,0,0) − (1,2,3) = (13, −2, −3)`,
/// the same vector the cross product gives — two derivations, one answer.
#[test]
fn the_chart_is_an_orthogonal_in_plane_frame_along_the_normals_own_directions() {
    use nacre_exact::{Orient, Rat, dot_sign_rat, parallel_rat};
    let q = Rat::from_int;
    let k = 30_000_000_000_000_000_000i128; // 3e19
    let n = [q(k), q(2 * k), q(3 * k)];
    let chart = Chart2dRat::of_normal(&n)
        .expect("a wide normal is a rescale away from a chart, not a refusal");
    let (e1, e2) = chart.axes();
    for (got, want, name) in [
        (e1, [q(0), q(-3), q(2)], "e1 = ê₀ × n"),
        (e2, [q(13), q(-2), q(-3)], "e2 = n × e1"),
    ] {
        assert!(
            parallel_rat(got, &want) && dot_sign_rat(got, &want) == Orient::Positive,
            "{name}: {got:?} is not along {want:?}"
        );
        assert_eq!(
            dot_sign_rat(got, &n),
            Orient::Zero,
            "{name} is a direction *in* the plane, and `ring_interior_candidates` walks it as one"
        );
    }
    assert_eq!(
        dot_sign_rat(e1, e2),
        Orient::Zero,
        "the frame is orthogonal (not orthonormal), which is what makes `axes`' sentence — \
             the parity walks its ray along e1 — true of the world and not just of the chart"
    );
}

/// **A polygon on a plane no chart stands on is read** — the plane's own coordinates
/// ([`plane_polygon_side`]) form nothing that could leave `Rat`. The normal `n = (a, 0, c)` with
/// `a = 2⁶⁴ + 1` and `c = 2⁶⁴ + 13` (coprime, so already primitive) has `e₂ = n × (ê₀ × n) =
/// (c², 0, −ac)` past `i128`, so [`Chart2dRat::of_normal`] is `None` there. The ring is the square
/// `[0, 2]²` in plane coordinates `(u, v)`, the corner `u·(c, 0, −a) + v·(0, 1, 0)` on the plane
/// through the origin; the expected sides are read off `(u, v)`: inside, outside, on a side, on a
/// corner, level with two corners on either side of the square, and past a corner. The same
/// square on the plane `(3, 0, 5)`, where the chart stands, answers alike.
#[test]
fn a_polygon_on_a_plane_with_a_wide_normal_is_read() {
    use nacre_exact::Rat;
    use nacre_geom::intersect::RingSide::{Inside, OnBoundary, Outside};
    let cases = [
        ([1, 1], Inside),
        ([3, 1], Outside),
        ([2, 1], OnBoundary),
        ([2, 2], OnBoundary),
        ([2, -1], Outside),
        ([2, 3], Outside),
        ([0, 3], Outside),
    ];
    for (a, c, wide) in [((1i128 << 64) + 1, (1i128 << 64) + 13, true), (3, 5, false)] {
        let q = Rat::from_int;
        let plane = [q(a), q(0), q(c), q(0)];
        assert_eq!(
            Chart2dRat::of_normal(&[plane[0], plane[1], plane[2]]).is_none(),
            wide,
            "a = {a}: whether the chart stands"
        );
        let at = |[u, v]: [i128; 2]| [q(u * c), q(v), q(-u * a)];
        let corners: Vec<_> = [[0, 0], [2, 0], [2, 2], [0, 2]].map(at).into();
        for (uv, want) in cases {
            assert_eq!(
                plane_polygon_side(&plane, &at(uv), &corners),
                Some(want),
                "a = {a}, (u, v) = {uv:?}"
            );
        }
    }
}

/// **A polygon reads alike in its plane's own coordinates and in the class chart** — inside,
/// outside and on the boundary are invariant under any injective linear map of the plane, and
/// dropping a coordinate whose normal component is nonzero is one. Six normals take the dropped
/// coordinate through `k = 0, 1, 2` and put a zero component in each place; on each, a square and
/// an L with a reflex corner are built along the chart's own axes, so that every row of a
/// half-step lattice meets corners on the chart's ray, and every lattice point is asked both ways.
#[test]
fn a_polygon_reads_alike_in_its_plane_and_in_the_chart() {
    use nacre_exact::Rat;
    use nacre_geom::intersect::point_in_ring_2d_rat;
    let q = Rat::from_int;
    let mut seen = [0usize; 3];
    for n in [
        [q(0), q(0), q(1)],
        [q(0), q(2), q(3)],
        [q(1), q(2), q(0)],
        [q(2), q(0), q(5)],
        [q(1), q(2), q(3)],
        [q(-3), q(4), Rat::new(7, 2).unwrap()],
    ] {
        let chart = Chart2dRat::of_normal(&n).expect("a chart");
        let (e1, e2) = chart.axes();
        let (e1, e2) = (*e1, *e2);
        let plane = [n[0], n[1], n[2], q(0)];
        // The plane through the origin, so every point built on its axes lies on it.
        let at = |x: Rat, y: Rat| -> [Rat; 3] {
            core::array::from_fn(|k| {
                x.checked_mul(e1[k])
                    .unwrap()
                    .checked_add(y.checked_mul(e2[k]).unwrap())
                    .unwrap()
            })
        };
        for ring in [
            &[[0, 0], [4, 0], [4, 4], [0, 4]][..],
            &[[0, 0], [4, 0], [4, 2], [2, 2], [2, 4], [0, 4]][..],
        ] {
            let corners: Vec<_> = ring.iter().map(|c| at(q(c[0]), q(c[1]))).collect();
            let ring2: Vec<_> = corners.iter().map(|c| chart.project(c).unwrap()).collect();
            for i in -2..=10 {
                for j in -2..=10 {
                    let p = at(Rat::new(i, 2).unwrap(), Rat::new(j, 2).unwrap());
                    let in_chart = point_in_ring_2d_rat(chart.project(&p).unwrap(), &ring2);
                    assert_eq!(
                        plane_polygon_side(&plane, &p, &corners),
                        Some(in_chart),
                        "{n:?} at ({i}, {j})/2"
                    );
                    seen[in_chart as usize] += 1;
                }
            }
        }
    }
    assert!(
        seen.iter().all(|&s| s > 0),
        "every side is on the sweep: {seen:?}"
    );
}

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
    let faces = crate::planes::collect_planes(&m, solid).expect("the face table");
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
        let def = nacre_topo::CylinderDef::new(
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
    let setup = plane_index_setup(&m, plate, wall).expect("the gate passes");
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
    nacre_topo::CylinderDef,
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
    let def = def.clone();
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
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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

/// Keys with many ties, each tagged by where it started — the tag is what shows stability.
fn tagged(keys: &[u8]) -> Vec<(u8, usize)> {
    keys.iter().copied().zip(0..).collect()
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// On a comparison that never fails, `try_sort_by` is the standard stable sort — ties in the
    /// order they came, on random, already sorted and reversed input, short and past the
    /// insertion length.
    #[test]
    fn a_sort_that_cannot_fail_is_the_standard_stable_sort(
        keys in proptest::collection::vec(0u8..6, 0..90),
        shape in 0u8..3,
    ) {
        let mut keys = keys;
        match shape {
            1 => keys.sort_unstable(),
            2 => keys.sort_unstable_by(|a, b| b.cmp(a)),
            _ => {}
        }
        let mut want = tagged(&keys);
        want.sort_by_key(|a| a.0);
        let mut got = tagged(&keys);
        try_sort_by(&mut got, |a, b| Ok::<_, ()>(a.0.cmp(&b.0))).unwrap();
        proptest::prop_assert_eq!(got, want);
    }
}

/// A comparison that fails for every pair one element takes part in — the shape a
/// cylinder-pinned point with no readable side has — reads as `Equal` nowhere: the sort stops
/// with the failure, does not panic, and leaves the slice a permutation of its input (a caller
/// names the failure from what the slice holds).
#[test]
fn a_failing_comparison_stops_the_sort_and_keeps_every_element() {
    for seed in 0..200u64 {
        let mut s = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        let mut next = || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            s >> 33
        };
        let v: Vec<(u64, bool)> = (0..40).map(|_| (next() % 1000, next() % 10 == 0)).collect();
        if !v.iter().any(|x| x.1) {
            continue;
        }
        let mut got = v.clone();
        let out = try_sort_by(&mut got, |a, b| {
            if a.1 || b.1 {
                Err(())
            } else {
                Ok(a.0.cmp(&b.0))
            }
        });
        assert_eq!(
            out,
            Err(()),
            "seed {seed}: a failed comparison must come back"
        );
        let (mut a, mut b) = (v, got);
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b, "seed {seed}: the slice must still hold its input");
    }
}

/// The same, failing **inside a merge**: each half holds one marked element and the comparison
/// fails only where two marked ones meet, so both halves sort and the merge is what stops. (With
/// failures spread as above, the insertions of the halves meet them first and no merge is ever
/// interrupted — a merge written straight into the slice would pass that test.)
#[test]
fn a_comparison_failing_mid_merge_keeps_every_element() {
    // Evens then odds, `20` and `21` marked: the halves sort without meeting a second mark, and
    // the merge, walking both, reaches the two marks together.
    let v: Vec<(u32, bool)> = (0..20)
        .map(|k| (2 * k, 2 * k == 20))
        .chain((0..20).map(|k| (2 * k + 1, 2 * k + 1 == 21)))
        .collect();
    let mut got = v.clone();
    let out = try_sort_by(&mut got, |a, b| {
        if a.1 && b.1 {
            Err(())
        } else {
            Ok(a.0.cmp(&b.0))
        }
    });
    assert_eq!(out, Err(()), "the two marks meet only in the merge");
    let (mut a, mut b) = (v, got);
    a.sort_unstable();
    b.sort_unstable();
    assert_eq!(
        a, b,
        "a merge that stops must leave the slice holding its input"
    );
}

/// The order round a ruling, written out: from the outward radial counter-clockwise about the axis.
const ROUND_A_RULING: [RulingSlot; 6] = [
    RulingSlot::TangentPlus,
    RulingSlot::LateralPlus,
    RulingSlot::Inward,
    RulingSlot::LateralMinus,
    RulingSlot::TangentMinus,
    RulingSlot::Outward,
];

/// Every slot comes out in its place and the chords of a slot by the caller's comparison — the
/// outer halves in the chords' own order — however the spokes went in.
#[test]
fn the_spokes_round_a_ruling_come_out_counter_clockwise() {
    // Three chords whose order is `7, 2, 5`, so neither the key's own order nor the way in gives it.
    let chords = [7usize, 2, 5];
    let place = |key: usize| chords.iter().position(|&c| c == key).unwrap();
    let want: Vec<(RulingSlot, usize, ())> = ROUND_A_RULING
        .into_iter()
        .flat_map(|slot| match slot {
            RulingSlot::Inward | RulingSlot::Outward => chords.map(|c| (slot, c, ())).to_vec(),
            _ => vec![(slot, usize::MAX, ())],
        })
        .collect();
    for stride in [1, 3, 7, 9] {
        let n = want.len();
        let mut got: Vec<_> = (0..n).map(|i| want[(i * stride + 4) % n]).collect();
        ruling_order(&mut got, |a, b| Ok(place(a) < place(b))).unwrap();
        assert_eq!(got, want, "fed in by strides of {stride}");
    }
}

/// Two spokes on one half-face have no order, wherever they stand among the others: one slot that
/// is no chord's twice, or one chord twice in one slot. A chord's two halves are two slots. Past the
/// insertion length the sort merges, and the comparison that says «before» to everything would
/// order the twins silently — the check stands before the sort.
#[test]
fn two_spokes_on_one_half_face_have_no_order() {
    let unordered = Err(RejectReason::UnorderedEdges);
    for slot in ROUND_A_RULING {
        let mut twins = [(slot, 3, ()), (RulingSlot::Inward, 8, ()), (slot, 3, ())];
        assert_eq!(
            ruling_order(&mut twins, |a, b| Ok(a < b)),
            unordered,
            "{slot:?}"
        );
    }
    let mut halves = [(RulingSlot::Outward, 3, ()), (RulingSlot::Inward, 3, ())];
    assert_eq!(ruling_order(&mut halves, |a, b| Ok(a < b)), Ok(()));
    let mut many: Vec<_> = (0..40).map(|c| (RulingSlot::Inward, c % 39, ())).collect();
    assert_eq!(ruling_order(&mut many, |_, _| Ok(true)), unordered);
}

/// A chord comparison that cannot answer is the order's refusal, by its own name, and is asked only
/// of two chords of one slot.
#[test]
fn a_chord_comparison_that_cannot_answer_stops_the_order() {
    let width = Err(RejectReason::WitnessNotRational);
    let mut two = [(RulingSlot::Inward, 1, ()), (RulingSlot::Inward, 2, ())];
    assert_eq!(
        ruling_order(&mut two, |_, _| Err(RejectReason::WitnessNotRational)),
        width
    );
    let mut apart = ROUND_A_RULING.map(|slot| (slot, 1, ()));
    apart.reverse();
    let asked = ruling_order(&mut apart, |_, _| Err(RejectReason::WitnessNotRational));
    assert_eq!(
        asked,
        Ok(()),
        "one chord in each slot is compared with nothing"
    );
}
/// **A swap renames the root, because it renames the line.**
///
/// The expected values are written out from the rule's own sentence rather than produced by
/// calling the constructor a second time — an oracle built from the function under test
/// measures the function against itself.
#[test]
fn a_swapped_pair_renames_the_same_root() {
    let (a, b) = (2usize, 9usize);
    assert_eq!(
        QuadRoot::canonical([b, a], QuadRoot::Lo),
        ([a, b], QuadRoot::Hi)
    );
    assert_eq!(
        QuadRoot::canonical([b, a], QuadRoot::Hi),
        ([a, b], QuadRoot::Lo)
    );
}

/// **A pair already in order keeps its root** — the half its sibling above cannot see.
///
/// A constructor that toggled *unconditionally* satisfies
/// [`a_swapped_pair_renames_the_same_root`] on its own: both spellings flip and the equality
/// survives the double negation. Only this test separates "toggle on swap" from "toggle".
#[test]
fn an_ordered_pair_keeps_its_root() {
    let (a, b) = (2usize, 9usize);
    assert_eq!(
        QuadRoot::canonical([a, b], QuadRoot::Lo),
        ([a, b], QuadRoot::Lo)
    );
    assert_eq!(
        QuadRoot::canonical([a, b], QuadRoot::Hi),
        ([a, b], QuadRoot::Hi)
    );
}

/// **A tangency keeps its name through a swap** — its two roots coincide, so the swap sends
/// the one point to itself.
///
/// This is the case `Double` exists for: with a tangency stored as `Lo`, a remap that
/// toggles unconditionally brings the same point back named `Hi` — one point, two
/// names, which is exactly what canonicalization exists to prevent.
#[test]
fn a_tangency_keeps_its_name_through_a_swap() {
    let (a, b) = (2usize, 9usize);
    assert_eq!(
        QuadRoot::canonical([b, a], QuadRoot::Double),
        ([a, b], QuadRoot::Double)
    );
    assert_eq!(
        QuadRoot::canonical([a, b], QuadRoot::Double),
        ([a, b], QuadRoot::Double)
    );
}

/// **The geometry the three locks above are about.** Without it they are statements about
/// a convention someone chose; with it they are statements about where the points are.
///
/// `z = 0` and `x = 0` meet on the y-axis, and the cylinder about the x-axis with `r = 2` is
/// crossed there at `(0, ∓2, 0)`. Canonical normals give `ℓ = (0,0,1) × (1,0,0) = +y`, so
/// solved in that order the smaller parameter is `y = −2`. Solved the other way `ℓ` is `−y`,
/// and the algebra `lo′ = −hi`, `hi′ = −lo` says `s′[1]` names the *same point* as `s[0]`.
#[test]
fn swapping_the_planes_trades_the_two_roots_names() {
    use nacre_exact::Rat;
    use nacre_exact::quad::{CylinderMeet, branch_point_approx, plane_plane_cylinder};
    let r = Rat::from_int;
    let z0 = [r(0), r(0), r(1), r(0)];
    let x0 = [r(1), r(0), r(0), r(0)];
    let (origin, dir) = ([r(0), r(0), r(0)], [r(1), r(0), r(0)]);
    let solve = |p1: &[Rat; 4], p2: &[Rat; 4]| {
        let meet = plane_plane_cylinder(p1, p2, &origin, &dir, &nacre_exact::BigRat::from(r(4))); // radius 2, as r²
        match meet {
            Some(CylinderMeet::Pair { line, s }) => (line, s),
            other => panic!("the y-axis crosses this cylinder twice: {other:?}"),
        }
    };
    let (l_ab, s_ab) = solve(&z0, &x0);
    let (l_ba, s_ba) = solve(&x0, &z0);
    let near = |p: [f64; 3], q: [f64; 3]| (0..3).all(|i| (p[i] - q[i]).abs() < 1e-12);
    let at = |l: &nacre_exact::quad::MeetLine, s| branch_point_approx(l, s);
    assert!(near(at(&l_ab, &s_ab[0]), [0.0, -2.0, 0.0]), "lo is y = −2");
    assert!(near(at(&l_ab, &s_ab[1]), [0.0, 2.0, 0.0]), "hi is y = +2");
    assert!(
        near(at(&l_ba, &s_ba[1]), [0.0, -2.0, 0.0]),
        "hi′ is the old lo"
    );
    assert!(
        near(at(&l_ba, &s_ba[0]), [0.0, 2.0, 0.0]),
        "lo′ is the old hi"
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
    let faces = crate::planes::collect_planes(&m, solid).expect("the face table");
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
    let def = nacre_topo::CylinderDef::new(origin, dir, [ri(0), ri(0), ri(1)], BigRat::from(ri(1)))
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
    let faces = crate::planes::collect_planes(&m, solid).expect("the face table");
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
                    && nacre_exact::dot3_rat(&[w[0], w[1], w[2]], &p)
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
    let def = nacre_topo::CylinderDef::new(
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
    let setup = crate::arrangement::plane_index_setup(&m, a, b).expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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

/// **Three planes are a point's name only when they meet in one point.** A box `[0, 10]³` and a
/// prism over `[0, 6]` in `y` whose slanted face `x + z = 20` holds the box's top edge
/// `x = 10, z = 10`: the classes `x = 10`, `z = 10` and `x + z = 20` are a pencil about that edge,
/// and [`canonical_triple`] names no point by them — while `x = 0`, `y = 0`, `z = 10`,
/// which meet at a corner, are that corner's name. A set is what passes through a point, not a
/// construction of one, so three of them are asked as any number is.
#[test]
fn three_planes_sharing_a_line_name_no_point() {
    use nacre_math::{Point2, Point3};
    let mut m = Model::new();
    let a = crate::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    // `(z, x)` in the world `zx` frame, extruded along `+y`.
    let ring = crate::Ring2d::polygon_decimal(
        [(10.0, 10.0), (20.0, 0.0), (20.0, 10.0)]
            .iter()
            .map(|&(u, v)| Point2::from_array([u, v]))
            .collect(),
    )
    .expect("a triangle");
    let profile = crate::from_paths(vec![ring])
        .expect("one profile")
        .remove(0);
    let frame = crate::SketchFrame::world(&m, nacre_exact::Axis::Y);
    let Ok(crate::OpOutput::Extrude { solid: b, .. }) = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist: 6.0,
        },
    ) else {
        panic!("the prism extrudes")
    };
    let setup = crate::arrangement::plane_index_setup(&m, a, b).expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let class = |p: [[f64; 3]; 3]| {
        (0..setup.geom.len())
            .find(|&c| {
                p.iter().all(|q| {
                    setup.geom[c]
                        .plane
                        .signed_distance(Point3::from_array(*q))
                        .abs()
                        < 1e-9
                })
            })
            .expect("a class through the points")
    };
    let sorted = |mut t: [usize; 3]| {
        t.sort_unstable();
        t
    };
    let x10 = class([[10.0, 0.0, 0.0], [10.0, 1.0, 0.0], [10.0, 0.0, 1.0]]);
    let z10 = class([[0.0, 0.0, 10.0], [1.0, 0.0, 10.0], [0.0, 1.0, 10.0]]);
    let slant = class([[10.0, 0.0, 10.0], [10.0, 1.0, 10.0], [0.0, 0.0, 20.0]]);
    assert_eq!(canonical_triple(&jd, &sorted([x10, z10, slant])), None);
    let x0 = class([[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let y0 = class([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
    let corner = sorted([x0, y0, z10]);
    assert_eq!(
        canonical_triple(&jd, &corner).map(Canon3::planes),
        Some(corner)
    );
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
            let def = m.world_cylinder_def(surf).expect("a world cylinder");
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
        let rows = crate::planes::collect_planes(&m, block).expect("the block's face table");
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
    let rows = crate::planes::collect_planes(&m, block).expect("the block's face table");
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
    let mut rows = crate::planes::collect_planes(&m, ell).expect("the L's face table");
    rows.extend(crate::planes::collect_planes(&m, slab).expect("the slab's face table"));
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
        name_planes(other),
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
    let def = nacre_topo::CylinderDef::new(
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

/// The cylinders of radius 1 and 2 about the `z` axis (table slots 0 and 1), and the plane classes
/// of four boxes — `x = 0, 0.5, 0.75, 1, 2, 3`, `y = 0, 0.1, −1.5, ±2`, `z = 1, 2, 3` — every class
/// with a world statement and no gate record on either cylinder: a pierce corner on them is sided
/// only through the cylinder table.
fn stated_planes_beside_a_unit_cylinder() -> (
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
        rows.extend(crate::planes::collect_planes(&m, s).expect("a face table"));
    }
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    (planes, cyls)
}

/// The class whose plane is `x_k = d`, among classes with world statements.
fn class_at(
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
    let rows = crate::planes::collect_planes(&m, wedge).expect("the wedge's face table");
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
