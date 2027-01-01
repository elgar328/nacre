use super::*;
use nacre_exact::{Angle, Axis, Rat};

/// The witness points' realized coordinates — what a test that finds a face or a class **by where
/// it lies** reads. They are the plane's own points, so every one of them lies on the plane.
impl FaceInfo {
    pub(crate) fn witness_coords(&self) -> [Point3; 3] {
        self.tri_pt3
            .each_ref()
            .map(|w| Point3::from_array(w.coord_approx()))
    }
}

/// [`FaceInfo::witness_coords`] for a class (its root face's witness).
impl WorkingPlane {
    pub(crate) fn witness_coords(&self) -> [Point3; 3] {
        self.tri_pt3
            .each_ref()
            .map(|w| Point3::from_array(w.coord_approx()))
    }
}

/// **The same circle and the same ruling, and the arc decides.**
///
/// **The arc's reach, and not its circle's, clears a strip**: the circle of radius `6/5` about the
/// origin in `z = 0`, and cylinders along `x` of radius `1/5` about `y = ±1`, which that plane cuts in
/// the strips `4/5 ≤ |y| ≤ 6/5`.
///
/// The whole circle reaches `y ∈ [−6/5, 6/5]`, into both. The **left** arc — from `(−24/25, 18/25)` to
/// `(−24/25, −18/25)`, counter-clockwise about `+ẑ`, so it runs through `−x̂` and holds neither `±ŷ` —
/// reaches only `[−18/25, 18/25]` and clears both. A **top** arc holds `+ŷ`, so it reaches the upper
/// strip and clears the lower.
///
/// Asking the circle instead would refuse a plate whose corner fillets never come near a drill.
#[test]
fn the_arc_decides_which_strip_a_circle_reaches() {
    use nacre_exact::{MeetPoint, StripSide, cylinder_strip_side_extent};
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let coeffs = [z(0), z(0), z(1), z(0)]; // the plane `z = 0`
    let axis = [z(0), z(0), z(1)]; // the circle's carrier
    let (m, r2) = ([z(1), z(0), z(0)], nacre_exact::BigRat::from(q(1, 25)));
    let e = [z(0), z(1), z(0)]; // `n × m`
    let centre = [z(0); 3];
    let rho2 = nacre_exact::BigRat::from(q(36, 25)); // ρ = 6/5, stated as its square
    let side = |theta: Theta, y: i128| {
        let (lo, hi) = arc_ends_along(&centre, &rho2, &axis, &theta, &e).expect("an extent");
        cylinder_strip_side_extent(
            &coeffs,
            &nacre_exact::StripReach {
                lo: (&MeetPoint::Narrow(lo.0), &lo.1),
                hi: Some((&MeetPoint::Narrow(hi.0), &hi.1)),
            },
            &[z(0), z(y), z(0)],
            &m,
            &r2,
        )
    };
    let both = |theta: Theta| [side(theta, 1), side(theta, -1)];
    assert_eq!(
        both(Theta::Whole),
        [StripSide::Inside; 2],
        "the whole circle"
    );
    let left = RimArc {
        from: [q(-24, 25), q(18, 25), z(0)],
        to: [q(-24, 25), q(-18, 25), z(0)],
    };
    assert_eq!(both(Theta::Arc(left)), [StripSide::Minus, StripSide::Plus]);
    let top = RimArc {
        from: [q(24, 25), q(18, 25), z(0)],
        to: [q(-24, 25), q(18, 25), z(0)],
    };
    assert_eq!(both(Theta::Arc(top)), [StripSide::Inside, StripSide::Plus]);
}

/// **An arc's reach, by hand, and which arc it is.**
///
/// The unit circle about the origin in the plane `z = 0`, axis `+ẑ`, and the **first quadrant**
/// as `from = (1,0) → to = (0,1)` (counter-clockwise about that axis). Its points are
/// `(cos θ, sin θ)` for `θ ∈ [0, π/2]`, so along `d = (1,1,0)` it reaches
/// `cos θ + sin θ ∈ [1, √2]` — **one end rational, the other a radical**, which is the shape
/// no symmetric margin can state and the reason this rule exists.
///
/// The last block is the lock that matters most: swapping the ends names the **complementary**
/// arc, whose reach is genuinely different. Reading the face's normal instead of the carrier's
/// axis would make exactly that swap.
#[test]
fn an_arcs_reach_is_its_own_and_not_its_complements() {
    let z = |v: i128| Rat::from_int(v);
    let one = nacre_exact::BigRat::from(z(1)); // r² = 1
    let axis = [z(0), z(0), z(1)];
    let quadrant = RimArc {
        from: [z(1), z(0), z(0)],
        to: [z(0), z(1), z(0)],
    };
    // Along `+x̂`: the peak is on the arc (it is `from`), so that end carries the radical and
    // the other stops at an end of the arc — `[0, 1]`, the quadrant's own span in `x`.
    assert_eq!(
        arc_extent(&Theta::Arc(quadrant), &one, &axis, &[z(1), z(0), z(0)]),
        Some((z(0), z(0), z(0), z(1)))
    );
    // Along the diagonal: `[1, √2]`. `ρ² = r²|d⊥|² = 2`, and the low end is the rational `1`.
    assert_eq!(
        arc_extent(&Theta::Arc(quadrant), &one, &axis, &[z(1), z(1), z(0)]),
        Some((z(1), z(0), z(0), z(2)))
    );
    // A whole circle reaches alike both ways, and `d ∥ axis` has no radial term at all.
    assert_eq!(
        arc_extent(&Theta::Whole, &one, &axis, &[z(1), z(0), z(0)]),
        Some((z(0), z(1), z(0), z(1)))
    );
    assert_eq!(
        arc_extent(&Theta::Arc(quadrant), &one, &axis, &axis),
        Some((z(0), z(0), z(0), z(0)))
    );
    // The complement is a different set: `[−1, 1]`, not `[0, 1]`.
    let rest = RimArc {
        from: quadrant.to,
        to: quadrant.from,
    };
    assert_eq!(
        arc_extent(&Theta::Arc(rest), &one, &axis, &[z(1), z(0), z(0)]),
        Some((z(0), z(1), z(0), z(1)))
    );
    // One direction reaches only itself: `(0, 1)` is `0` along `x̂` and `1` along the diagonal,
    // both ways, with no radical.
    let up = Theta::At([z(0), z(1), z(0)]);
    assert_eq!(
        arc_extent(&up, &one, &axis, &[z(1), z(0), z(0)]),
        Some((z(0), z(0), z(0), z(0)))
    );
    assert_eq!(
        arc_extent(&up, &one, &axis, &[z(1), z(1), z(0)]),
        Some((z(1), z(0), z(1), z(0)))
    );
}

/// **A loop with points that do not turn still states its own outward direction.**
///
/// Two faces sharing an edge list the same vertices along it, so a pad that covers part of a
/// face leaves the neighbouring walls with points strung along one line. Those points cannot
/// be removed — that would leave a T-vertex — so the population is every partially-covering
/// pad, and the winding has to survive it.
///
/// **Turned coordinates are the whole difficulty.** Axis-aligned collinear points cancel to
/// exactly `0.0`, which a "first corner that is not flat" rule skips correctly. Turned, the
/// cancellation leaves ~2⁻⁵³ — not zero, so that rule takes it, and the direction that comes
/// back is rounding: measured 90° off its own plane. The loop's area vector ([`outer_area`]) has
/// no corner to take.
///
/// Asserted on `collect_planes`' own output rather than through `debug_assert`, so it is a
/// measurement in release too. `tests/probes/collinear_loop_points.rs` sweeps the same proposition
/// from outside the crate over a band of angles.
#[test]
fn a_loop_whose_points_do_not_all_turn_still_faces_the_right_way() {
    use crate::{OpOutput, Operation, Profile2d, SketchFrame, apply};
    use nacre_exact::{Isometry, Rotation};
    use nacre_math::Point2;

    let rect = |a: f64, b: f64, c: f64, d: f64| {
        Profile2d::polygon(vec![
            Point2::from_array([a, b]),
            Point2::from_array([c, b]),
            Point2::from_array([c, d]),
            Point2::from_array([a, d]),
        ])
        .expect("a rectangle is a fair profile")
    };

    let mut m = Model::new();
    let world = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { solid, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame: world,
            profile: rect(0.0, 0.0, 2.0, 2.0),
            dist: 1.0,
        },
    )
    .expect("the block") else {
        unreachable!()
    };
    let OpOutput::Transform { solid } = apply(
        &mut m,
        &Operation::Transform {
            solid,
            isometry: Isometry::rotation(Rotation {
                axis: Axis::Z,
                pivot: [Rat::from_int(0); 3],
                angle: Angle::from_deg(Rat::from_int(30)).expect("angle"),
            }),
        },
    )
    .expect("the turn") else {
        unreachable!()
    };
    // A pad covering part of the face: the walls around it inherit the split edge.
    let face = m.shell(m.solid(solid).outer).faces[0];
    let solid = crate::fixtures::pad(&mut m, face, rect(0.25, 0.25, 1.25, 1.25), 1.0)
        .expect("the pad")
        .solid();

    let faces =
        collect_planes::<nacre_exact::Rat>(&m, solid).expect("the planes of a padded block");
    // The population has to be present, or this asserts over nothing.
    let straight = faces
        .iter()
        .filter(|f| {
            let n = m
                .face(f.face().expect("a model face"))
                .outer
                .half_edges
                .len();
            n > 4
        })
        .count();
    assert!(
        straight > 0,
        "no face carries a split edge — the fixture stopped reaching the population"
    );
    // The lock is on the *winding* side: `n_out` is read off the stored orientation, so
    // `plane.normal()·n_out` is ±1 by construction and asserts nothing; the loop is the other
    // source of «which way is out».
    for row in &faces {
        let f = row.plane();
        let n_out = f.plane.normal() * f64::from(f.orient_sign);
        let cos = outer_area(&m, m.face(f.face.expect("a model face")))
            .normalize()
            .expect("a face has area")
            .dot(n_out);
        assert!(
            cos > 0.5,
            "a face's outer loop is {cos:.3} of the way to perpendicular against its stated \
             outward"
        );
    }
}

/// **A pinched cap's outer loop winds out.** The wedge fused onto the cylinder past its top
/// leaves the top cap one loop: the closed rim from the groove's tip back to itself, then the
/// groove's three sides ([`crate::fixtures::wedge_on_a_rim`]). Its chords alone are the groove's
/// triangle, wound against the cap; only the rim's whole turn (`Δθ = τ` for a closed edge) turns
/// the Newell sum the cap's way. Read with the closed edge's ends instead (`Δθ = 0`), the loop
/// comes back winding in.
#[test]
fn a_pinched_caps_outer_loop_winds_out() {
    let mut m = Model::new();
    let s =
        crate::fixtures::wedge_on_a_rim(&mut m, [[1.0, 0.0], [0.5, 0.3], [0.5, -0.3]], 0.5, 2.0);
    let pinched: Vec<Handle<Face>> = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .copied()
        .filter(|&f| {
            let hes = &m.face(f).outer.half_edges;
            hes.len() > 1
                && hes.iter().any(|he| {
                    let [a, b] = m.edge(he.edge).vertices;
                    a == b
                })
        })
        .collect();
    assert_eq!(pinched.len(), 1, "the top cap, pinched at the groove's tip");
    let face = m.face(pinched[0]);
    let Some(plane) = m.surface_cache(face.surface).plane() else {
        panic!("a cap is planar");
    };
    let out = plane.normal() * f64::from(face.orientation.sign());
    let cos = outer_area(&m, face)
        .normalize()
        .expect("a cap has area")
        .dot(out);
    assert!(cos > 0.5, "the pinched cap's loop winds {cos:.3} of out");
}

/// **A judgement's headroom is relative to its model, not carved out of a shared ceiling.**
///
/// The two budgets answer different questions — how deep the model is, and how thin a witness
/// it may still judge — and sharing one absolute number silently couples them: a solid turned
/// a thousand times would leave a hard judgement no room, so the same sliver would be judged
/// in a fresh model and abandoned in a turned one. Turning a model must not change what
/// counts as judgeable, so this pins the headroom to a constant *above the model's own
/// precision*, at both ends of the depth range.
#[test]
fn the_climbing_headroom_survives_a_deep_model() {
    let deg = Angle::from_deg(Rat::from_int(37)).expect("angle");
    let mut p = WitnessPoint::at([Rat::from_int(1), Rat::from_int(2), Rat::from_int(3)]);
    let mut seen = Vec::new();
    for turn in 0..=200 {
        if turn == 0 || turn == 20 || turn == 200 {
            let j = standard_for_points(std::slice::from_ref(&p));
            assert_eq!(
                j.cap,
                j.prec + CLIMB_HEADROOM,
                "turn {turn}: headroom is not the model's own precision plus a constant"
            );
            seen.push(j.prec);
        }
        p = p.rotate(Axis::Z, deg);
    }
    // …and the precision really did grow with the history, or the test above is vacuous.
    assert!(
        seen[0] < seen[2],
        "precision did not grow with the rotation history: {seen:?}"
    );
}

/// **Plane classes merge only what interning merged** — over two tables whose different walls
/// share a rounded image: the plane cache's coefficients bit for bit (`rounded_twin_walls`), and
/// the face corners' caches on one `f64` plane (`rounded_corner_walls`).
///
/// The oracle is interning, not the name the judge reads: every plane here is unmoved, and an
/// unmoved plane's canonical name is its interning key, so two handles are two planes and the
/// class count must be the surface count. Either cache, admitted as evidence, merges the two walls
/// and comes up one short.
#[test]
fn plane_classes_merge_only_what_interning_merged() {
    for (case, (m, b, c)) in [
        ("twin caches", crate::tests::rounded_twin_walls()),
        ("corner caches", crate::tests::rounded_corner_walls()),
    ] {
        for (x, y) in [(b, c), (c, b)] {
            let mut faces = collect_planes::<nacre_exact::Rat>(&m, x).unwrap();
            faces.extend(collect_planes::<nacre_exact::Rat>(&m, y).unwrap());
            let surfaces: std::collections::HashSet<_> =
                faces.iter().map(|f| f.plane().surf).collect();
            assert!(
                surfaces.iter().all(|&s| m.surface_motion(s).is_none()),
                "{case}: the oracle needs unmoved planes"
            );
            let mut roots = plane_classes(&test_judge(&faces));
            roots.sort_unstable();
            roots.dedup();
            assert_eq!(roots.len(), surfaces.len(), "{case}: classes vs surfaces");
        }
    }
}

/// **Which way a face runs against its class is read off the truth** — down to two turned faces
/// with no world name, merged by their definitions, where only the witnesses' reading
/// ([`nacre_judge::normals_agree_judge`]) answers. Two cubes turned 30° about `z` — one in a single
/// turn, the other in two (10° then 20°) — share their turned `y = 0` and `y = 2` walls: two
/// surfaces each (the chains differ), no world names (30° does not fold), one class apiece (the
/// composed rotation proves them one plane).
///
/// Every face's facing agrees with the aligned caches' dot (two normals of one plane — an
/// independent reading), the witness tier is exercised, and reversing every row's plane cache
/// moves no answer.
#[test]
fn a_faces_facing_reads_no_plane_cache() {
    use nacre_exact::{Isometry, Rotation};
    let mut m = Model::new();
    let turn = |deg: i128| {
        Isometry::rotation(Rotation {
            axis: Axis::Z,
            pivot: [Rat::from_int(0); 3],
            angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
        })
    };
    let a = crate::fixtures::cuboid(&mut m, [0.0; 3], [2.0; 3]);
    let b = crate::fixtures::cuboid(&mut m, [1.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
    let a = crate::transform::transform(&mut m, a, &turn(30)).expect("a turn");
    let b = crate::transform::transform(&mut m, b, &turn(10)).expect("a turn");
    let b = crate::transform::transform(&mut m, b, &turn(20)).expect("a turn");
    let mut faces = collect_planes::<nacre_exact::Rat>(&m, a).expect("a's faces");
    faces.extend(collect_planes::<nacre_exact::Rat>(&m, b).expect("b's faces"));
    let canon = plane_classes(&test_judge(&faces));
    let (mut planes, plane_ix, _) = dense_planes(&faces, &canon);
    let rows: Vec<(usize, usize)> = (0..faces.len())
        .filter_map(|i| match (&faces[i], plane_ix[i]) {
            (FaceRow::Plane(_), ClassIx::Plane(c)) => Some((i, c)),
            _ => None,
        })
        .collect();
    let facings = |faces: &[FaceRow], planes: &[WorkingPlane]| -> Vec<i8> {
        let jd = test_judge(planes);
        rows.iter()
            .map(|&(i, c)| face_facing(&jd, faces, i, c).expect("a decided facing"))
            .collect()
    };
    let truth = facings(&faces, &planes);
    let witness_tier = rows
        .iter()
        .filter(|&&(i, c)| {
            let f = faces[i].plane();
            f.surf != planes[c].surf && (f.world.is_err() || planes[c].world.is_err())
        })
        .count();
    assert!(
        witness_tier >= 2,
        "the witness tier is exercised: {witness_tier}"
    );
    for (&(i, c), &t) in rows.iter().zip(&truth) {
        let f = faces[i].plane();
        let root_out = planes[c].plane.normal() * f64::from(planes[c].frame_sign);
        let out = f.plane.normal() * f64::from(f.orient_sign);
        assert_eq!(
            t,
            if out.dot(root_out) > 0.0 { 1 } else { -1 },
            "face {i} against class {c}"
        );
    }
    for row in &mut faces {
        if let FaceRow::Plane(f) = row {
            f.plane = f.plane.reversed();
        }
    }
    for p in &mut planes {
        p.plane = p.plane.reversed();
    }
    assert_eq!(
        facings(&faces, &planes),
        truth,
        "the plane caches take no part"
    );
}

/// **A side [`WorkingPlane::misses`] proves is the side the judge gives** — for a corner named
/// by three planes against a class with no world name, `misses` on the corner's exact point
/// answers what `Judge::orient3d` answers for the three planes. The two read opposite
/// determinants (the filter's `det[t₀ − v, t₁ − v, t₂ − v]` is the judge's with the point moved
/// from the first row to the last), so a side recorded by the one and read by the other would be
/// flipped — which is what a ring mixing pierce corners and three-plane corners walks into.
///
/// A unit cube at the origin against a `5×5` box turned 37° about `z` and moved to `(10, 10)`:
/// every wall of the box is a nameless class, and each of the cube's eight corners is asked
/// against each of them.
#[test]
fn a_proved_side_is_the_judges_side() {
    use nacre_exact::{Isometry, Rotation};
    let mut m = Model::new();
    let cube = crate::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let boxed = crate::fixtures::cuboid(&mut m, [-2.5, -2.5, 0.0], [2.5, 2.5, 1.0]);
    let turned = crate::transform::transform(
        &mut m,
        boxed,
        &Isometry::rotation(Rotation {
            axis: Axis::Z,
            pivot: [Rat::from_int(0); 3],
            angle: Angle::from_deg(Rat::from_int(37)).unwrap(),
        }),
    )
    .unwrap();
    let moved = crate::transform::transform(
        &mut m,
        turned,
        &Isometry::translation([Rat::from_int(10), Rat::from_int(10), Rat::from_int(0)]),
    )
    .unwrap();
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, cube, moved)
        .expect("no cylinder, no gate");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    // The cube's planes by their world names: `x = k`, `y = k`, `z = k` for k ∈ {0, 1}.
    let class_at = |axis: usize, k: i128| {
        (0..setup.geom.len())
            .find(|&w| {
                jd.world_rat(w).is_some_and(|c| {
                    let lead = c[axis];
                    (0..3).all(|j| j == axis || c[j] == Rat::from_int(0))
                        && lead != Rat::from_int(0)
                        && lead.checked_mul(Rat::from_int(-k)) == Some(c[3])
                })
            })
            .expect("the cube's plane is a class")
    };
    let nameless: Vec<usize> = (0..setup.geom.len())
        .filter(|&c| setup.geom[c].world.is_err())
        .collect();
    assert_eq!(nameless.len(), 4, "the turned box's four walls");
    let mut asked = 0;
    for [i, j, k] in [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [1, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [0, 1, 1],
        [1, 1, 1],
    ] {
        let (p, q, r) = (class_at(0, i), class_at(1, j), class_at(2, k));
        let corner = nacre_judge::WitnessPoint::at([i, j, k].map(Rat::from_int));
        for &w in &nameless {
            let judged = jd.orient3d(p, q, r, w);
            assert_ne!(judged, 0, "a corner of the cube is off the box's walls");
            assert_eq!(
                setup.geom[w].misses(std::slice::from_ref(&corner)),
                Some(judged),
                "corner {:?} against wall class {w}",
                [i, j, k]
            );
            asked += 1;
        }
    }
    assert_eq!(asked, 32);
}

/// **A half-disk whose chord carries vertices has a winding.** The rod is notched so the plane
/// `y = 0` holds the notch's walls, then cut by a slanted prism standing on that plane: the prism's
/// roof leaves a half-ellipse whose chord holds four collinear vertices at coordinates `f64` rounds,
/// so its corners span only rounding. The loop's area vector is its arc's.
#[test]
fn a_half_disk_whose_chord_carries_vertices_reads_its_winding() {
    use nacre_math::{Point2, Point3, Vector3};
    let mut m = Model::new();
    let rod = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0; 3]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        1.0,
        5.0,
    )
    .solid;
    let notch = crate::fixtures::cuboid(&mut m, [-0.25, -3.0, 2.0], [0.5, 0.0, 3.0]);
    let a = crate::boolean(&mut m, crate::BoolKind::Cut, rod, notch).expect("the notch")[0];
    let pts =
        [(2.0, -1.5), (1.0, 1.5), (2.5, 1.5), (3.0, -1.5)].map(|(u, v)| Point2::from_array([u, v]));
    let ring = crate::Ring2d::polygon_decimal(pts.to_vec()).expect("a polygon");
    let profile = crate::from_paths(vec![ring]).expect("a profile").remove(0);
    let frame = crate::SketchFrame::world(&m, nacre_exact::Axis::Y);
    let crate::OpOutput::Extrude { solid: roof, .. } = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist: 6.0,
        },
    )
    .expect("the prism") else {
        unreachable!()
    };
    let body = crate::boolean(&mut m, crate::BoolKind::Cut, a, roof).expect("the roof")[0];
    let faces = m.shell(m.solid(body).outer).faces.clone();
    let mut corners_lie = false;
    for &fh in &faces {
        let face = m.face(fh);
        let Some(plane) = m.surface_cache(face.surface).plane() else {
            continue;
        };
        let out = plane.normal() * f64::from(face.orientation.sign());
        let wound = outer_area(&m, face).normalize().expect("a face has area");
        assert!(wound.dot(out) > 0.5, "{fh:?} winds against its outward");
        // The widest corner of the loop, which is all a triangle of its points could offer.
        let pts: Vec<_> = face
            .outer
            .half_edges
            .iter()
            .map(|&he| m.vertex_point(m.he_start(he)))
            .collect();
        let widest = (0..pts.len())
            .map(|i| {
                let (a, b, c) = (pts[i], pts[(i + 1) % pts.len()], pts[(i + 2) % pts.len()]);
                (b - a).cross(c - a)
            })
            .max_by(|p, q| p.norm().total_cmp(&q.norm()));
        if pts.len() >= 3 && widest.is_some_and(|v| v.norm() > 0.0) {
            corners_lie |= widest
                .and_then(|v| v.normalize())
                .is_none_or(|w| w.dot(out).abs() <= 0.5);
        }
    }
    assert!(
        corners_lie,
        "no face's corners span only rounding: the fixture has moved"
    );
    // The table asserts the winding of every operand face, in debug, before it answers.
    let far = crate::fixtures::cuboid(&mut m, [5.0; 3], [6.0; 3]);
    let _ = crate::boolean(&mut m, crate::BoolKind::Cut, body, far);
}

/// **A number moved outward onto the grid stays outside itself**, a stated one as a rational one: at
/// most a step of the grid away, and the number itself where the grid ends before it.
#[test]
fn a_stated_number_moves_outward() {
    use super::world::WorldNum;
    use nacre_exact::{Num, NumDef};
    let int = |v: i128| NumDef::from(Rat::from_int(v));
    let root = int(2).sqrt().expect("a root");
    for x in [root.clone(), root.neg(), int(2), int(-2)] {
        let (up, down) = (x.clone().outward(true), x.clone().outward(false));
        let (up, down) = (up.expect("a bound"), down.expect("a bound"));
        assert!(
            down.cmp_value(&x).is_le() && x.cmp_value(&up).is_le(),
            "{x:?}"
        );
        assert!(
            up.upper_f64() - down.lower_f64() <= 4.0 * f64::EPSILON,
            "{x:?}"
        );
        assert!(up.rat().is_some() && down.rat().is_some(), "{x:?}");
    }
}
