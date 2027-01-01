use super::*;

/// State `plane` as a datum and hand back the frame it implies — the two steps a caller takes
/// when the plane is not one the model already holds (a seed, or a face's).
fn datum_frame(m: &mut Model, plane: crate::SketchPlane) -> crate::SketchFrame {
    match crate::apply(
        m,
        &crate::Operation::DatumPlane {
            def: crate::DatumDef::Stated(plane),
        },
    ) {
        Ok(crate::OpOutput::DatumPlane { frame, .. }) => frame,
        other => panic!("stating a plane: {other:?}"),
    }
}
use crate::planes::collect_planes;
use crate::{Operation, apply};

/// The plane table of one solid, built through the real path so these tests exercise the same
/// `WorkingPlane` the engine does. A single convex operand has no coplanar pair, so the numbering
/// is the identity — indices below name a face and its plane interchangeably.
fn plane_table(m: &Model, s: Handle<Solid>) -> Vec<WorkingPlane> {
    let faces = collect_planes::<nacre_exact::Rat>(m, s).unwrap();
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
    crate::planes::dense_planes(&faces, &canon).0
}
use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation as SRot};
use nacre_math::Point3;
use nacre_store::Handle;
use nacre_topo::{Model, Solid};

fn cuboid() -> (Model, Handle<Solid>) {
    let mut m = Model::new();
    let s = crate::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    (m, s)
}

/// Rotate solid `s` by 30° about Z through a rational pivot; return the new solid.
fn rotated(m: &mut Model, s: Handle<Solid>) -> Handle<Solid> {
    rotated_by(m, s, 30)
}

/// The same turn by `deg`°.
fn rotated_by(m: &mut Model, s: Handle<Solid>, deg: i128) -> Handle<Solid> {
    let iso = Isometry::rotation(SRot {
        axis: Axis::Z,
        pivot: [Rat::from_int(1), Rat::from_int(1), Rat::from_int(0)],
        angle: Angle::from_deg(Rat::from_int(deg)).unwrap(),
    });
    let out = apply(
        m,
        &Operation::Transform {
            solid: s,
            isometry: iso,
        },
    )
    .unwrap();
    match out {
        crate::OpOutput::Transform { solid } => solid,
        _ => panic!("expected Transform"),
    }
}

/// **The plane a witness triangle spans, in the integers the test wrote** — `(n, d)` with
/// `n·x + d = 0` and `n` the triangle's right-hand normal. The cuboid's corners are integers, so
/// this is the input's own plane: neither the cache nor the name rows the judge reads.
fn input_plane(w: [Point3; 3]) -> ([i128; 3], i128) {
    let int = |p: Point3| {
        p.as_array().map(|x| {
            assert_eq!(x.fract(), 0.0, "an integer cuboid's corner");
            x as i128
        })
    };
    let [a, b, c] = w.map(int);
    let (u, v) = (
        [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
        [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
    );
    let n = cross_i(u, v);
    (n, -(n[0] * a[0] + n[1] * a[1] + n[2] * a[2]))
}

fn cross_i(u: [i128; 3], v: [i128; 3]) -> [i128; 3] {
    [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]
}

fn det_i(r: [[i128; 3]; 3]) -> i128 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

/// Where three input planes meet, by Cramer: `V = num / den`, `den ≠ 0`.
fn input_meet(p: [([i128; 3], i128); 3]) -> ([i128; 3], i128) {
    let rows = p.map(|(n, _)| n);
    let den = det_i(rows);
    assert_ne!(den, 0, "three planes meeting in a point");
    let num = core::array::from_fn(|k| {
        let mut m = rows;
        for (i, row) in m.iter_mut().enumerate() {
            row[k] = -p[i].1;
        }
        det_i(m)
    });
    (num, den)
}

/// The signed volume of the normal triple `(n_p, n_q, n_r)` — nonzero iff the three
/// planes meet in a single point (so their corner is well-defined).
fn normals_independent(planes: &[WorkingPlane], p: usize, q: usize, r: usize) -> bool {
    let n = |k: usize| planes[k].plane.normal();
    n(p).dot(n(q).cross(n(r))).abs() > 0.5
}

/// Core: `orient3d` is rigid-rotation invariant, so the frame3 path over a rotated
/// cuboid's exact `WitnessPoint` definitions must agree, on every definite config, with the
/// unrotated cuboid's answer (which `orient3d_unrotated_agrees_with_the_input` holds to the input). Validates the ops-side assembly + routing
/// (predicate soundness itself is `frame3`'s `indirect_orient3d_soundness`).
#[test]
fn orient3d_is_rotation_invariant() {
    let (mut m, s) = cuboid();
    let pu = plane_table(&m, s);
    let r = rotated(&mut m, s);
    let pr = plane_table(&m, r);
    assert_eq!(pu.len(), pr.len(), "rotation preserves the face list");
    let n = pu.len();
    let mut checked = 0usize;
    for p in 0..n {
        for q in (p + 1)..n {
            for rr in (q + 1)..n {
                if !normals_independent(&pu, p, q, rr) {
                    continue; // a parallel triple has no meeting point
                }
                for j in 0..n {
                    if j == p || j == q || j == rr {
                        continue;
                    }
                    let su = crate::planes::test_judge(&pu).orient3d(p, q, rr, j);
                    if su == 0 {
                        continue; // indefinite — skip
                    }
                    let sr = crate::planes::test_judge(&pr).orient3d(p, q, rr, j);
                    assert_eq!(su, sr, "rotation-invariant at ({p},{q},{rr},{j})");
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 0, "no definite config in the corpus");
}

/// `collect_planes` on a rotated solid fills each plane's exact `WitnessPoint` triple, whose
/// coordinates **span the face's own plane** and whose definition is rotated (tol > 0).
///
/// The witness is the surface's recorded triple, which is the *first pusher's* — an origin cuboid's
/// axis faces intern onto the seeded world planes, so the witness is the seed's `[0, u, v]`
/// (rotated along), not this face's corners. Matching `tri` would be a first-push coincidence, not
/// the contract; on-plane is.
#[test]
fn plane_def_from_face() {
    let on_plane = |pi: &crate::planes::WorkingPlane| {
        for d in &pi.tri_pt3 {
            let dist = pi.plane.distance(Point3::from_array(d.coord_approx()));
            assert!(dist < 1e-9, "a witness point sits {dist:e} off its plane");
        }
    };
    let (mut m, s) = cuboid();
    let r = rotated(&mut m, s);
    let planes = plane_table(&m, r);
    for pi in &planes {
        // The caps' *truth* is world-stated under the invariant-plane restatement, but the table
        // re-chains a chain-fixed plane (the mirror takes the strongest description), so every
        // plane of a uniformly-turned solid reads rotated here.
        assert!(pi.rotated, "a rotated solid's planes are flagged rotated");
        on_plane(pi);
        assert!(
            pi.tri_pt3.iter().any(|p| p.tol().iter().any(|&t| t > 0.0)),
            "a rotated plane's def carries rotation tol"
        );
    }
    // The axis-aligned original also carries a def. What distinguishes it is the flag, not the
    // presence of a definition, and its def is exact: tol 0, on the plane.
    let pu = plane_table(&m, s);
    assert!(pu.iter().all(|pi| !pi.rotated));
    for pi in &pu {
        on_plane(pi);
        for d in &pi.tri_pt3 {
            assert_eq!(d.tol(), [0.0; 3], "axis-aligned def is exact");
        }
    }
}

/// `rotated = false` answers what the input says — the side of plane `j`'s witness triangle the
/// corner `∩(p, q, r)` lies on, computed from the integer corners the test wrote. (The name's
/// orientation fold is what makes `frame_sign` carry across.)
#[test]
fn orient3d_unrotated_agrees_with_the_input() {
    let (m, s) = cuboid();
    let planes = plane_table(&m, s);
    let input = |k: usize| input_plane(planes[k].witness_coords());
    let n = planes.len();
    let mut checked = 0;
    for p in 0..n {
        for q in (p + 1)..n {
            for rr in (q + 1)..n {
                if !normals_independent(&planes, p, q, rr) {
                    continue;
                }
                let (v, den) = input_meet([input(p), input(q), input(rr)]);
                for j in 0..n {
                    if j == p || j == q || j == rr {
                        continue;
                    }
                    // `orient3d(V, a, b, c) = (V − c)·((a − c) × (b − c))`, cleared of `den`.
                    let w = planes[j]
                        .witness_coords()
                        .map(|x| x.as_array().map(|c| c as i128));
                    let e = |i: usize| [w[i][0] - w[2][0], w[i][1] - w[2][1], w[i][2] - w[2][2]];
                    let rh = cross_i(e(0), e(1));
                    let off = [0, 1, 2].map(|k| v[k] - den * w[2][k]);
                    let want = ((off[0] * rh[0] + off[1] * rh[1] + off[2] * rh[2]).signum()
                        * den.signum()) as i8;
                    assert_eq!(
                        crate::planes::test_judge(&planes).orient3d(p, q, rr, j),
                        want
                    );
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 0, "the cuboid has corners and planes off them");
}

/// The independent-normal plane triples of a cuboid (each meets at one corner).
fn corner_triples(planes: &[WorkingPlane]) -> Vec<[usize; 3]> {
    let n = planes.len();
    let mut out = Vec::new();
    for p in 0..n {
        for q in (p + 1)..n {
            for r in (q + 1)..n {
                if normals_independent(planes, p, q, r) {
                    out.push([p, q, r]);
                }
            }
        }
    }
    out
}

/// `Judge::planes_coplanar` decides plane identity from the planes' truth, so (a) its witnesses
/// must span a plane — three collinear points lie on *every* plane through their line, and a
/// judgement over them would fuse genuinely different planes — which the table that builds them
/// keeps (`collect_planes` refuses a row whose points do not); and (b) it answers the same for a
/// rotated solid as for the unrotated one.
#[test]
fn planes_coplanar_guards_degeneracy_and_survives_rotation() {
    let (mut m, s) = cuboid();
    let pu = plane_table(&m, s);
    // (a) The cuboid with one face moved onto a plane stated by three collinear points. No
    // producer can state one; the raw door (which skips the name) is the only way in, so the
    // table's own check is what stands between it and the judge.
    {
        let r = Rat::from_int;
        let shell = m.shell(m.solid(s).outer).clone();
        let first = m.face(shell.faces[0]).clone();
        let cache = match m.surface_cache(first.surface) {
            nacre_topo::SurfaceCache::Plane { cache: p, .. } => *p.value(),
            nacre_topo::SurfaceCache::Cylinder { .. } => unreachable!("a cuboid is all planes"),
        };
        let line = m.push_plane_unregistered(
            cache,
            [[r(0); 3], [r(1), r(0), r(0)], [r(2), r(0), r(0)]],
            nacre_topo::Orientation::Forward,
        );
        let moved = m.push_face_unchecked(nacre_topo::Face {
            surface: line,
            ..first
        });
        let mut faces = shell.faces.clone();
        faces[0] = moved;
        let outer = m.push_shell_unchecked(nacre_topo::Shell { faces });
        let planted = m.push_solid_unlisted(nacre_topo::Solid {
            outer,
            cavities: vec![],
        });
        assert!(
            matches!(
                collect_planes::<nacre_exact::Rat>(&m, planted),
                Err(crate::BoolError::Rejected {
                    reason: crate::RejectReason::DegenerateFace,
                    ..
                })
            ),
            "a witness that spans no plane is refused where the table is built"
        );
    }
    // (b) Rotation invariance over every pair of the cuboid's faces.
    let r = rotated(&mut m, s);
    let pr = plane_table(&m, r);
    assert_eq!(pu.len(), pr.len());
    let mut same = 0usize;
    for i in 0..pu.len() {
        for j in (i + 1)..pu.len() {
            assert_eq!(
                crate::planes::test_judge(&pu).planes_coplanar(i, j),
                crate::planes::test_judge(&pr).planes_coplanar(i, j),
                "rotation-invariant at ({i},{j})"
            );
            if crate::planes::test_judge(&pu).planes_coplanar(i, j) {
                same += 1;
            }
        }
    }
    // A cuboid has six distinct planes, so no pair may merge — the answer is not vacuously true.
    assert_eq!(same, 0, "a cuboid has no two coplanar faces");
}

/// **`Judge::planes_parallel` answers by proof or not at all.** Read against the cached normals of
/// the planes of two solids, over every pair:
///
/// - a cuboid turned `30°` and the same turned and then moved — one chain for each solid's walls,
///   and two chains that differ by a translation, which a normal does not see — and the `30°` cuboid
///   beside the one turned `120°`, whose turns compose to a quarter: every pair is answered, and
///   rightly;
/// - the `30°` cuboid beside the cuboid itself: a nameless wall `30°` from any other plane has no
///   rational image, so every pair it is in is unanswered, and the named pairs are answered;
/// - the `30°` cuboid beside one turned about `x`: two nameless walls turned about different axes
///   are unanswered.
#[test]
fn planes_parallel_is_a_proof_through_one_axis_chains() {
    let (mut m, s) = cuboid();
    // A transform consumes its solid, so each turned body starts from a cuboid of its own.
    let fresh = |m: &mut Model| crate::fixtures::cuboid(m, [0.0; 3], [2.0, 3.0, 4.0]);
    let c = fresh(&mut m);
    let z30 = rotated_by(&mut m, c, 30);
    let c = fresh(&mut m);
    let c = rotated_by(&mut m, c, 30);
    let moved = match apply(
        &mut m,
        &Operation::Transform {
            solid: c,
            isometry: Isometry::translation([5, 7, 0].map(Rat::from_int)),
        },
    )
    .unwrap()
    {
        crate::OpOutput::Transform { solid } => solid,
        _ => panic!("expected Transform"),
    };
    let c = fresh(&mut m);
    let c = rotated_by(&mut m, c, 30);
    let z120 = rotated_by(&mut m, c, 90);
    let c = fresh(&mut m);
    let x30 = match apply(
        &mut m,
        &Operation::Transform {
            solid: c,
            isometry: Isometry::rotation(SRot {
                axis: Axis::X,
                pivot: [Rat::from_int(0); 3],
                angle: Angle::from_deg(Rat::from_int(30)).unwrap(),
            }),
        },
    )
    .unwrap()
    {
        crate::OpOutput::Transform { solid } => solid,
        _ => panic!("expected Transform"),
    };
    let truth =
        |a: &WorkingPlane, b: &WorkingPlane| a.plane.normal().cross(b.plane.normal()).norm() < 1e-9;
    // `(answered, parallel)` over the cross pairs of `x` and `y`, every answer checked against the
    // cached normals. `unanswered` says which pairs must have none (`Some(true)`), which must have
    // one (`Some(false)`), and which may go either way (`None`).
    let ask = |x: Handle<Solid>,
               y: Handle<Solid>,
               unanswered: &dyn Fn(&WorkingPlane, &WorkingPlane) -> Option<bool>| {
        let (tx, ty) = (plane_table(&m, x), plane_table(&m, y));
        let n = tx.len();
        let t: Vec<WorkingPlane> = tx.into_iter().chain(ty).collect();
        let jd = crate::planes::test_judge(&t);
        let (mut answered, mut parallel) = (0usize, 0usize);
        for i in 0..n {
            for j in n..t.len() {
                let got = jd.planes_parallel(i, j);
                match unanswered(&t[i], &t[j]) {
                    Some(true) => {
                        assert_eq!(got, None, "({i},{j})");
                        continue;
                    }
                    None if got.is_none() => continue,
                    _ => {}
                }
                assert_eq!(got, Some(truth(&t[i], &t[j])), "({i},{j})");
                answered += 1;
                parallel += usize::from(truth(&t[i], &t[j]));
            }
        }
        (answered, parallel)
    };
    let none = |_: &WorkingPlane, _: &WorkingPlane| Some(false);
    // Six faces each, two parallel per direction: 36 pairs, 12 of them parallel.
    assert_eq!(ask(z30, moved, &none), (36, 12));
    assert_eq!(ask(z30, z120, &none), (36, 12));
    let nameless = |a: &WorkingPlane, b: &WorkingPlane| Some(a.world.is_err() || b.world.is_err());
    // The cuboid's six planes against the turned one's two caps, which keep their names.
    assert_eq!(ask(z30, s, &nameless), (12, 4));
    // A named plane beside one turned about the other axis may go either way: a name is no chain.
    let both_nameless =
        |a: &WorkingPlane, b: &WorkingPlane| (a.world.is_err() && b.world.is_err()).then_some(true);
    let (answered, _) = ask(z30, x30, &both_nameless);
    assert!(answered > 0, "the named pairs are answered");
}

/// `Judge::cmp_coord` orders two implicit points (corner triples) by an axis exactly as
/// their `three_planes` coordinates do (cmp is not rotation-invariant, so the f64
/// coordinate is the oracle) — never a wrong sign, resolves some, antisymmetric.
#[test]
fn cmp_coord_matches_coord() {
    use nacre_geom::intersect::three_planes;
    let (mut m, s) = cuboid();
    let r = rotated(&mut m, s);
    let planes = plane_table(&m, r);
    let triples = corner_triples(&planes);
    let meet = |t: [usize; 3]| {
        three_planes(
            &planes[t[0]].plane,
            &planes[t[1]].plane,
            &planes[t[2]].plane,
        )
    };
    let (mut checked, mut resolved) = (0usize, 0usize);
    for i in 0..triples.len() {
        for jx in (i + 1)..triples.len() {
            let (a, b) = (triples[i], triples[jx]);
            let (Some(va), Some(vb)) = (meet(a), meet(b)) else {
                continue;
            };
            for axis in 0..3 {
                let diff = va.as_array()[axis] - vb.as_array()[axis];
                if diff.abs() < 1e-6 {
                    continue; // near-tie: f64 oracle unreliable
                }
                checked += 1;
                let want = if diff > 0.0 { 1 } else { -1 };
                let got = crate::planes::test_judge(&planes).cmp_coord(a, b, axis);
                assert!(got == want || got == 0, "cmp {got} vs coord {want}");
                if got == want {
                    resolved += 1;
                }
                assert_eq!(
                    crate::planes::test_judge(&planes).cmp_coord(b, a, axis),
                    -got,
                    "cmp is antisymmetric"
                );
            }
        }
    }
    assert!(checked > 0, "no definite pair");
    assert!(resolved > 0, "bridge must resolve some orderings");
}

/// `rotated = false` answers what the input says — which of two corners is further along
/// `axis`, the corners solved from the integer witness triangles the test wrote.
#[test]
fn cmp_coord_unrotated_agrees_with_the_input() {
    let (m, s) = cuboid();
    let planes = plane_table(&m, s);
    let triples = corner_triples(&planes);
    let corner = |t: [usize; 3]| input_meet(t.map(|k| input_plane(planes[k].witness_coords())));
    for i in 0..triples.len() {
        for jx in (i + 1)..triples.len() {
            let (a, b) = (triples[i], triples[jx]);
            let ((na, da), (nb, db)) = (corner(a), corner(b));
            for axis in 0..3 {
                let want =
                    ((na[axis] * db - nb[axis] * da).signum() * da.signum() * db.signum()) as i8;
                assert_eq!(
                    crate::planes::test_judge(&planes).cmp_coord(a, b, axis),
                    want
                );
            }
        }
    }
}

/// A mixed-rotation boolean (one rotated operand, one axis-aligned) leaves the
/// axis-aligned operand's `tri_pt3 = None`; the wrappers build it exactly from the tri
/// coordinates on demand, so a predicate spanning both never panics.
#[test]
fn mixed_rotation_handled() {
    let mut m = Model::new();
    let a0 = crate::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let b = crate::fixtures::cuboid(&mut m, [10.0, 10.0, 10.0], [12.0, 13.0, 14.0]);
    let a = rotated(&mut m, a0);
    let mut planes = plane_table(&m, a);
    let na = planes.len();
    let pb = plane_table(&m, b);
    assert!(
        planes.iter().all(|p| p.rotated),
        "rotated operand flagged (the table re-chains its chain-fixed caps)"
    );
    assert!(
        pb.iter().all(|p| !p.rotated),
        "axis-aligned operand not flagged"
    );
    planes.extend(pb);
    // The axis-aligned operand's stored def is exact (tol 0) — it is cached like the
    // rotated one, and only the flag tells them apart.
    let bdef = plane_def(&planes, na);
    assert!(
        bdef.iter().all(|d| d.tol() == [0.0; 3]),
        "axis-aligned def is tol 0"
    );
    // A predicate spanning the rotated operand (Some) and axis-aligned operand (None)
    // must not panic — plane_def resolves the None plane on demand.
    let mut exercised = false;
    for p in 0..na {
        for q in (p + 1)..na {
            for r in (q + 1)..na {
                if normals_independent(&planes, p, q, r) {
                    let _ = crate::planes::test_judge(&planes).orient3d(p, q, r, na); // j = first B plane
                    exercised = true;
                }
            }
        }
    }
    assert!(exercised, "no mixed predicate exercised");
}

/// **The combinatorial identities read the arrangement's own witnesses**, not only hand-built ones.
///
/// Two boxes turned about z by 30° and 37°, at different heights so no plane is in both tables:
/// their walls have no world name and turn on chains of their own, and each box's caps are
/// re-chained onto its walls' motion. Two points on one vertical edge of the first box — one on
/// each box's cap, so no single motion runs under all six planes — share their x and y. The
/// identity can see that only through what `collect_planes` hands the judge: each wall's
/// pre-motion name integers and its witness chain. A judge too poor to climb answers both `0` and
/// records nothing; with the walls' names taken away, the same question leaves it `Exhausted`.
/// Three of those walls, from both boxes, have dependent normals the same way.
#[test]
fn a_vertical_edge_holds_x_and_y_across_two_turned_boxes() {
    use nacre_exact::Mag;
    use nacre_judge::Decision;
    use nacre_judge::ProofStandard;
    use nacre_judge::predicate::{Judge, Notes};
    let mut m = Model::new();
    let a0 = crate::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let b0 = crate::fixtures::cuboid(&mut m, [10.0, 10.0, 10.0], [12.0, 13.0, 14.0]);
    let a = rotated_by(&mut m, a0, 30);
    let b = rotated_by(&mut m, b0, 37);
    let mut planes = plane_table(&m, a);
    let na = planes.len();
    planes.extend(plane_table(&m, b));
    // Roles read off the caches — only to pick the fixture's planes, never to judge.
    let vertical = |k: usize| planes[k].plane.normal().as_array()[2].abs() < 1e-9;
    let walls: Vec<usize> = (0..na).filter(|&k| vertical(k)).collect();
    let (wa, wb) = (
        walls[0],
        walls[1..]
            .iter()
            .copied()
            .find(|&k| {
                let (u, v) = (planes[walls[0]].plane.normal(), planes[k].plane.normal());
                u.cross(v).as_array()[2].abs() > 0.5
            })
            .expect("two adjacent walls"),
    );
    let cap_a = (0..na)
        .find(|&k| !vertical(k))
        .expect("a cap of the first box");
    let cap_b = (na..planes.len())
        .find(|&k| !vertical(k))
        .expect("a cap of the second box");
    assert!(planes[wa].world.is_err() && planes[wb].world.is_err());
    assert_ne!(planes[wa].chain_id, planes[cap_b].chain_id);
    let starved = ProofStandard {
        prec: 8,
        coincidence: nacre_exact::MagLo::pow2(-4000),
        scale: Mag::of(16.0),
        cap: 8,
    };
    let (p, q) = ([wa, wb, cap_b], [wa, wb, cap_a]);
    for axis in [0, 1] {
        let notes = Notes::new();
        let jd = Judge::new(&planes, starved, &notes);
        assert_eq!(jd.cmp_coord(p, q, axis), 0, "axis {axis}");
        assert!(
            notes.sorted().is_empty(),
            "axis {axis}: the starved judge climbed"
        );
    }
    // Three walls, two of one box and one of the other: every normal's z is zero, so the
    // direction determinant is too.
    let wc = (na..planes.len())
        .find(|&k| vertical(k))
        .expect("a wall of the second box");
    let notes = Notes::new();
    let jd = Judge::new(&planes, starved, &notes);
    assert_eq!(jd.plane_pair_dir_sign(wa, wb, wc), 0);
    assert!(
        notes.sorted().is_empty(),
        "the direction: the starved judge climbed"
    );
    let mut nameless = planes.clone();
    for k in [wa, wb, wc] {
        nameless[k].name_ints = None;
    }
    let exhausted = |ask: &dyn Fn(&Judge<'_, WorkingPlane>) -> i8| {
        let notes = Notes::new();
        let jd = Judge::new(&nameless, starved, &notes);
        assert_eq!(ask(&jd), 0);
        assert!(
            notes
                .sorted()
                .iter()
                .any(|e| matches!(e.outcome, Decision::Exhausted { .. })),
            "without the walls' names the starved judge still answered, so the lock proves nothing"
        );
    };
    exhausted(&|jd| jd.cmp_coord(p, q, 0));
    exhausted(&|jd| jd.plane_pair_dir_sign(wa, wb, wc));
}

/// `plane_pair_dir_sign` is a determinant of normals → rigid-rotation invariant: the
/// frame3 path (`orient_sign` · `D`) over a rotated cuboid agrees with the unrotated cuboid's
/// answer (`t_dir_sign_unrotated_agrees_with_the_input`), on every definite ordered triple.
#[test]
fn t_dir_sign_rotation_invariant() {
    let (mut m, s) = cuboid();
    let pu = plane_table(&m, s);
    let r = rotated(&mut m, s);
    let pr = plane_table(&m, r);
    let n = pu.len();
    let mut checked = 0usize;
    for p in 0..n {
        for a in 0..n {
            for b in 0..n {
                if p == a || p == b || a == b {
                    continue;
                }
                let su = crate::planes::test_judge(&pu).plane_pair_dir_sign(p, a, b);
                if su == 0 {
                    continue; // coplanar normals — skip
                }
                let sr = crate::planes::test_judge(&pr).plane_pair_dir_sign(p, a, b);
                assert_eq!(su, sr, "dir_sign rotation-invariant at ({p},{a},{b})");
                checked += 1;
            }
        }
    }
    assert!(checked > 0, "no definite triple in the corpus");
}

/// `rotated = false` answers what the input says — `det[n_p; n_a; n_b]` of the witness
/// triangles' normals from the integer corners the test wrote. The lock on the name rows'
/// stored-orientation fold, which a direction reads: every face of the fixture box carries a
/// witness triangle wound along its stored normal, so the stored normal is the triangle's.
#[test]
fn t_dir_sign_unrotated_agrees_with_the_input() {
    let (m, s) = cuboid();
    let planes = plane_table(&m, s);
    let normal = |k: usize| input_plane(planes[k].witness_coords()).0;
    let n = planes.len();
    for p in 0..n {
        for a in 0..n {
            for b in 0..n {
                if p == a || p == b || a == b {
                    continue;
                }
                let want = det_i([normal(p), normal(a), normal(b)]).signum() as i8;
                assert_eq!(
                    crate::planes::test_judge(&planes).plane_pair_dir_sign(p, a, b),
                    want
                );
            }
        }
    }
}

/// The same geometry told two ways: as a constructed solid, and as the reflection of its
/// own mirror image. A reflection in `x = 1` sends an integer to an integer, so the second
/// spelling reproduces the first **bit for bit** — same triangles, same planes,
/// same everything a predicate reads directly. What differs is only the *provenance*: one
/// table carries no motion (`chain_id = 0`, so the names answer as world descriptions), the other
/// carries a reflection (`chain_id ≠ 0`, so the names answer as one shared pre-motion
/// description, from the base names).
///
/// **That is the whole point.** A reflection is improper, and the shared-motion licence is that
/// a motion preserves the determinant they take — which an improper one does not. The base
/// frame is canonicalised for that (`name_stored_ints` on the names), and this test is what says the canonicalisation is right: it puts the pre-motion path
/// (base names under a reflection) and the world path (world names) side by side on identical
/// geometry, with no bypass switch in between. A sign that survives one
/// too many or one too few reflections shows up here as a disagreement.
fn two_spellings() -> (Vec<WorkingPlane>, Vec<WorkingPlane>) {
    use crate::planes::{FaceInfo, dense_planes, plane_classes};
    use nacre_topo::Motion;

    let (mut m, s) = cuboid();
    // A **non-zero** mirror plane on purpose: with `offset = 0` the base frame would come out
    // equal to the moved one and every comparison below would pass for free. At `x = 1` the
    // canonicalised base is the moved triangle displaced by `(−2, 0, 0)` — a different frame,
    // still exact.
    let leaf = m.push_motion(
        Motion::Mirror {
            axis: Axis::X,
            offset: Rat::from_int(1),
        },
        None,
    );
    let plain = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
    // The same faces, described as the image of their own reflection: base = `−coord`, one
    // `Mirror` node, and the realized coordinate lands back on `coord`.
    let mirrored: Vec<crate::planes::FaceRow> = plain
        .iter()
        .map(|row| {
            let f = row.plane();
            let tri_pt3: [WitnessPoint; 3] = std::array::from_fn(|i| {
                let c = f.tri_pt3[i].coord_approx();
                let r = |v: f64| Rat::try_from_f64(v).expect("integer cuboid coordinate");
                WitnessPoint::at([r(2.0 - c[0]), r(c[1]), r(c[2])])
                    .mirror(Axis::X, Rat::from_int(1))
            });
            // The pre-motion plane's name, as the engine records it for a moved surface: the name
            // of the base points. The shared-motion shortcuts read a moved plane by its name, so
            // without one the reflected spelling would offer them nothing to answer from.
            let name =
                nacre_exact::plane_name_exact(tri_pt3[0].base, tri_pt3[1].base, tri_pt3[2].base);
            crate::planes::FaceRow::Plane(FaceInfo {
                base_rat: name.as_ref().and_then(|n| n.narrow()).copied(),
                world: Err(nacre_topo::WorldFail::Unstated),
                name,
                surf: f.surf,
                face: f.face,
                plane: f.plane,
                orient_sign: f.orient_sign,
                tri_pt3,
                motion: Some(leaf),
                rotated: true,
            })
        })
        .collect();
    for (a, b) in plain.iter().zip(&mirrored) {
        let (a, b) = (a.plane(), b.plane());
        for i in 0..3 {
            assert_eq!(
                a.tri_pt3[i].coord_approx(),
                b.tri_pt3[i].coord_approx(),
                "same coordinates"
            );
            // The *operation* is exact on these integers, but `tol` is an a-priori bound
            // (`ε·(|2c| + |x|)`), not the realized error — so it is a couple of ulp, not
            // zero. Sound, and it costs nothing here: the base frame is chosen on the
            // rational `base`, not on `tol`.
            for iv in &b.tri_pt3[i].coord_iv {
                let t = iv.error;
                let c = iv.value.abs();
                assert!(
                    t <= 4.0 * f64::EPSILON * c.max(1.0),
                    "reflection tol stays within a few ulp"
                );
            }
        }
    }
    let ca = plane_classes(&crate::planes::test_judge(&plain));
    let cb = plane_classes(&crate::planes::test_judge(&mirrored));
    assert_eq!(
        ca, cb,
        "the two spellings agree on which faces are coplanar"
    );
    let pa = dense_planes(&plain, &ca).0;
    let pb = dense_planes(&mirrored, &cb).0;
    assert!(
        pb.iter().all(|g| g.chain_id != 0 && g.name_ints.is_some()),
        "the reflected spelling really does offer a base frame — else this proves nothing"
    );
    assert!(
        pa.iter().all(|g| g.chain_id == 0),
        "the plain spelling really does decline"
    );
    let ints = |g: &WorkingPlane| g.name_ints.as_ref().map(|n| n.ints.clone());
    assert!(
        pa.iter().zip(&pb).any(|(a, b)| ints(a) != ints(b)),
        "the base frame differs from the world — else the comparison is free"
    );
    (pa, pb)
}

/// The three tests above compare a table that *offers* a base frame against one that does
/// not — and agreement proves nothing unless the base frame is what answered. So corrupt it
/// and require the answers to **change**: negating a base plane (the name integers the base frame
/// is read by, with their `f64` spellings, so the filter and the integer twin read one plane)
/// reverses both the side `orient3d` reports and the determinant `plane_pair_dir_sign` takes. If
/// either
/// sweep ever stops disagreeing, the shortcut has stopped firing and the tests above have
/// gone vacuous.
#[test]
fn the_base_frame_is_actually_consulted() {
    let (pa, pb) = two_spellings();
    let n = pa.len();

    let negate = |t: &mut Vec<WorkingPlane>| {
        for g in t {
            if let Some(n) = g.name_ints.as_mut() {
                for c in &mut n.ints {
                    *c = -&*c;
                }
                n.near = n.near.map(|c| c.map(|v| -v));
                n.near_normal = n.near_normal.map(|c| c.map(|v| -v));
            }
        }
    };
    let mut negated_planes = two_spellings().1;
    negate(&mut negated_planes);
    let mut orient_changed = 0usize;
    for p in 0..n {
        for q in (p + 1)..n {
            for r in (q + 1)..n {
                if !normals_independent(&pa, p, q, r) {
                    continue;
                }
                for j in 0..n {
                    if j == p || j == q || j == r {
                        continue;
                    }
                    let want = crate::planes::test_judge(&pb).orient3d(p, q, r, j);
                    if want != crate::planes::test_judge(&negated_planes).orient3d(p, q, r, j) {
                        orient_changed += 1;
                    }
                }
            }
        }
    }
    assert!(
        orient_changed > 0,
        "`orient3d` never read the base coefficients"
    );

    let mut negated = two_spellings().1;
    negate(&mut negated);
    let mut dir_changed = 0usize;
    for p in 0..n {
        for a in 0..n {
            for b in 0..n {
                if p == a || p == b || a == b {
                    continue;
                }
                if crate::planes::test_judge(&pb).plane_pair_dir_sign(p, a, b)
                    != crate::planes::test_judge(&negated).plane_pair_dir_sign(p, a, b)
                {
                    dir_changed += 1;
                }
            }
        }
    }
    assert!(
        dir_changed > 0,
        "`plane_pair_dir_sign` never read the base plane"
    );
}

/// `orient3d` — the name-integer road under a shared motion (on the base names) is
/// answering the same question as the coordinates. See [`two_spellings`].
#[test]
fn a_reflected_spelling_orients_as_the_plain_one() {
    let (pa, pb) = two_spellings();
    let n = pa.len();
    let mut checked = 0usize;
    for p in 0..n {
        for q in (p + 1)..n {
            for r in (q + 1)..n {
                if !normals_independent(&pa, p, q, r) {
                    continue;
                }
                for j in 0..n {
                    if j == p || j == q || j == r {
                        continue;
                    }
                    let sa = crate::planes::test_judge(&pa).orient3d(p, q, r, j);
                    if sa == 0 {
                        continue;
                    }
                    let sb = crate::planes::test_judge(&pb).orient3d(p, q, r, j);
                    assert_eq!(sa, sb, "orient3d at ({p},{q},{r},{j})");
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 0, "no definite config in the corpus");
}

/// `plane_pair_dir_sign` — the one shortcut that reads **normals**, where a pseudovector sign
/// would hide. See [`two_spellings`].
#[test]
fn a_reflected_spelling_takes_the_same_direction_signs() {
    let (pa, pb) = two_spellings();
    let n = pa.len();
    let mut checked = 0usize;
    for p in 0..n {
        for a in 0..n {
            for b in 0..n {
                if p == a || p == b || a == b {
                    continue;
                }
                let sa = crate::planes::test_judge(&pa).plane_pair_dir_sign(p, a, b);
                if sa == 0 {
                    continue;
                }
                let sb = crate::planes::test_judge(&pb).plane_pair_dir_sign(p, a, b);
                assert_eq!(sa, sb, "dir_sign at ({p},{a},{b})");
                checked += 1;
            }
        }
    }
    assert!(checked > 0, "no definite triple in the corpus");
}

/// `planes_coplanar` and `cmp_coord`. The latter's shortcut is switched **off** for a
/// reflection (a reflection negates the axis it compares along, which is not a handedness
/// question), so what this pins is that the fallback still answers correctly.
/// See [`two_spellings`].
#[test]
fn a_reflected_spelling_compares_coordinates_the_same_way() {
    let (pa, pb) = two_spellings();
    let n = pa.len();
    for i in 0..n {
        for j in 0..n {
            assert_eq!(
                crate::planes::test_judge(&pa).planes_coplanar(i, j),
                crate::planes::test_judge(&pb).planes_coplanar(i, j),
                "coplanar at ({i},{j})"
            );
        }
    }
    let triples: Vec<[usize; 3]> = (0..n)
        .flat_map(|p| ((p + 1)..n).flat_map(move |q| ((q + 1)..n).map(move |r| [p, q, r])))
        .filter(|t| normals_independent(&pa, t[0], t[1], t[2]))
        .collect();
    let mut checked = 0usize;
    for &t in &triples {
        for &u in &triples {
            if t == u {
                continue;
            }
            for axis in 0..3 {
                let sa = crate::planes::test_judge(&pa).cmp_coord(t, u, axis);
                if sa == 0 {
                    continue;
                }
                let sb = crate::planes::test_judge(&pb).cmp_coord(t, u, axis);
                assert_eq!(sa, sb, "cmp_coord {t:?} vs {u:?} on axis {axis}");
                checked += 1;
            }
        }
    }
    assert!(checked > 0, "no definite comparison in the corpus");
}

// ---- two caps on a tilted face, reached by different arithmetic ----

/// How each column reaches `7.7` — the only thing that varies between a run and its control.
///
/// **A shape-matched control is not available.** Raising *both* columns as `1.1 + 6.6` would hold
/// the shape fixed and change only the coincidence question, but it cannot be built: the two
/// columns' shoulders are then one plane and the second column's upper pad is refused with
/// `Rejected { SeamAlias }` — a refusal of the same family, one level down. `Single` differs by one
/// shoulder at height `3.1`, which is nowhere near the caps at `9.7`, so the third control (the
/// plate over one cap only) carries the isolation instead.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Recipe {
    /// A: one `7.7`. B: `1.1` then `6.6`. The caps land one ulp apart.
    Split,
    /// Both columns: one `7.7`. Caps agree, but B has no shoulder.
    Single,
}

/// Two bosses on one tilted face, raised to the same height by different arithmetic —
/// `7.7` against `1.1` then `6.6`. Their caps are the same plane.
///
/// Returns the model, the solid, and the two cap faces.
fn two_caps_on_a_tilted_face(
    recipe: Recipe,
) -> (Model, Handle<Solid>, [Handle<nacre_topo::Face>; 2]) {
    use crate::{OpOutput, Profile2d};
    use nacre_math::Vector3;
    let p = |x: f64, y: f64| nacre_math::Point2::from_array([x, y]);
    let mut m = Model::new();
    let mut s = crate::fixtures::cuboid(&mut m, [0.0, 0.0, 0.0], [4.0, 4.0, 2.0]);
    // Two turns, so the face's normal is off every world axis and its frame is not exact.
    for (axis, deg) in [(Axis::Y, 53i128), (Axis::Z, 17)] {
        let OpOutput::Transform { solid } = apply(
            &mut m,
            &Operation::Transform {
                solid: s,
                isometry: Isometry::rotation(SRot {
                    axis,
                    pivot: [Rat::from_int(0); 3],
                    angle: Angle::from_deg(Rat::from_int(deg)).unwrap(),
                }),
            },
        )
        .expect("turn") else {
            unreachable!()
        };
        s = solid;
    }
    let (sy, cy) = (53f64).to_radians().sin_cos();
    let (sz, cz) = (17f64).to_radians().sin_cos();
    let up = Vector3::from_array([cz * sy, sz * sy, cy]);
    // The **original** tilted face — lowest along `up` among the faces that point that way,
    // so the second boss is placed beside the first rather than on top of it.
    let facing = |m: &Model, s: Handle<Solid>| -> Handle<nacre_topo::Face> {
        *m.shell(m.solid(s).outer)
            .faces
            .iter()
            .filter(|&&f| crate::ops::face_plane(m, f).is_ok_and(|sp| sp.normal().dot(up) > 0.99))
            .min_by(|&&a, &&b| {
                let h = |f: Handle<nacre_topo::Face>| {
                    (nacre_props::face_props(m, f).unwrap().centroid - Point3::origin()).dot(up)
                };
                h(a).partial_cmp(&h(b)).unwrap()
            })
            .expect("a face along up")
    };
    // A footprint in the face's own frame, centred on `(cu + lo … cu + hi, cv ± half)`.
    let footprint = |m: &Model, f: Handle<nacre_topo::Face>, lo: f64, hi: f64, half: f64| {
        let sp = crate::ops::face_plane(m, f).expect("planar");
        let d = nacre_props::face_props(m, f).unwrap().centroid - sp.origin;
        let (cu, cv) = (d.dot(sp.x_axis), d.dot(sp.y_axis));
        Profile2d::polygon(vec![
            p(cu + lo, cv - half),
            p(cu + hi, cv - half),
            p(cu + hi, cv + half),
            p(cu + lo, cv + half),
        ])
        .unwrap()
    };
    let pad = |m: &mut Model,
               f: Handle<nacre_topo::Face>,
               profile: Profile2d,
               dist: f64|
     -> (Handle<Solid>, Handle<nacre_topo::Face>) {
        let feat = crate::fixtures::pad(m, f, profile, dist)
            .unwrap_or_else(|e| panic!("pad dist={dist} on {f:?}: {e:?}"));
        let (solid, top_face) = (feat.solid(), feat.cap_face(m));
        (solid, top_face)
    };
    // One column, raised either in one pad or in two.
    let column = |m: &mut Model,
                  s: &mut Handle<Solid>,
                  lo: f64,
                  hi: f64,
                  two_tier: bool|
     -> Handle<nacre_topo::Face> {
        let f = facing(m, *s);
        let prof = footprint(m, f, lo, hi, 0.5);
        if two_tier {
            let (s1, low) = pad(m, f, prof, 1.1);
            *s = s1;
            let prof = footprint(m, low, -0.25, 0.25, 0.25);
            let (s2, cap) = pad(m, low, prof, 6.6);
            *s = s2;
            cap
        } else {
            let (s1, cap) = pad(m, f, prof, 7.7);
            *s = s1;
            cap
        }
    };
    let (a_two_tier, b_two_tier) = match recipe {
        Recipe::Split => (false, true),
        Recipe::Single => (false, false),
    };
    let cap_a = column(&mut m, &mut s, -1.0, -0.4, a_two_tier);
    let cap_b = column(&mut m, &mut s, 0.4, 1.0, b_two_tier);
    (m, s, [cap_a, cap_b])
}

/// The world direction the tilted face points, for both fixtures.
fn tilt_up() -> nacre_math::Vector3 {
    let (sy, cy) = (53f64).to_radians().sin_cos();
    let (sz, cz) = (17f64).to_radians().sin_cos();
    nacre_math::Vector3::from_array([cz * sy, sz * sy, cy])
}

/// The two highest faces along the tilt — the caps — as indices into `faces`.
fn cap_pair(m: &Model, faces: &[crate::planes::FaceRow]) -> (usize, usize) {
    let up = tilt_up();
    let mut along: Vec<(usize, f64)> = faces
        .iter()
        .enumerate()
        .filter_map(|(i, fi)| {
            let p = nacre_props::face_props(m, fi.face().expect("a face")).ok()?;
            (p.normal?.dot(up) > 0.99).then(|| (i, (p.centroid - Point3::origin()).dot(up)))
        })
        .collect();
    along.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    assert!(along.len() >= 2, "two caps point along the tilt");
    (along[0].0, along[1].0)
}

/// **Two bosses that reach one height by different arithmetic land on one plane.**
///
/// The heights are `2.0 + 7.7` against `2.0 + 1.1 + 6.6`. In the rationals those are the same
/// number — `77/10` either way — but on a tilted face the cap is reached through an irrational
/// frame, and the judge compares the plane's **witness**.
///
/// **A realized witness answers `Sign(Negative)` — two planes, with full confidence.** A
/// third of the exact ring points do not survive f64 (`11/10` is not one), so a judge reading
/// them *realized* describes the plane through three rounded points and answers correctly about
/// the wrong plane. The plane's own exact triple (`Surface::Plane`'s `points`) is the witness,
/// and the two caps meet.
///
/// The `Single` control (both columns raised in one pad) merges too.
#[test]
fn two_caps_reached_by_different_arithmetic_are_one_plane() {
    for (recipe, want_same) in [(Recipe::Split, true), (Recipe::Single, true)] {
        let (m, s, _) = two_caps_on_a_tilted_face(recipe);
        let faces = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
        let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
        let (ia, ib) = cap_pair(&m, &faces);
        let ha = nacre_props::face_props(&m, faces[ia].face().unwrap())
            .unwrap()
            .centroid;
        let hb = nacre_props::face_props(&m, faces[ib].face().unwrap())
            .unwrap()
            .centroid;
        let (ha, hb) = (
            (ha - Point3::origin()).dot(tilt_up()),
            (hb - Point3::origin()).dot(tilt_up()),
        );
        assert_eq!(
            canon[ia] == canon[ib],
            want_same,
            "{recipe:?}: caps at {ha:.17} and {hb:.17}"
        );
        assert_eq!(
            crate::planes::test_judge(&faces).planes_coplanar(ia, ib),
            want_same,
            "{recipe:?}: the judge and the class assignment must agree"
        );
        assert!(nacre_validate::validate(&m).is_empty());
    }
}

/// **A plate laid across both caps builds a well-formed solid.**
///
/// This is why two caps one ulp apart share a class. With the caps in different classes the result
/// would carry a face whose stored surface normal is **76° off its own outward normal** (measured)
/// — the invariant `collect_planes` asserts, so the solid could not be used as an operand again,
/// and in release `orient_sign` would be read off that dot. **Nothing would report it**: the volume
/// is right and `validate` clean.
///
/// With the caps in different classes the malformed face would appear only in the case where a
/// plate spans both caps; the three controls stay beside it, and they are what says the cause is
/// closed rather than the symptom.
#[test]
fn a_plate_across_both_caps_builds_a_well_formed_solid() {
    for (recipe, span, want_bad) in [
        (Recipe::Split, true, 0),
        (Recipe::Split, false, 0),
        (Recipe::Single, true, 0),
        (Recipe::Single, false, 0),
    ] {
        let (bad, volume_ok, valid) = plate_across_caps(recipe, span);
        assert_eq!(bad, want_bad, "{recipe:?} span={span}");
        // And the two things a caller would look at say nothing is wrong.
        assert!(volume_ok, "{recipe:?} span={span}: volume");
        assert!(valid, "{recipe:?} span={span}: validate");
    }
}

/// Raise a plate from the taller cap — across both columns when `span`, over one otherwise —
/// and report `(faces whose stored normal is not parallel to their own outward normal,
/// volume is right, validate is clean)`.
fn plate_across_caps(recipe: Recipe, span: bool) -> (usize, bool, bool) {
    use crate::Profile2d;
    let p = |x: f64, y: f64| nacre_math::Point2::from_array([x, y]);
    let (mut m, s, _) = two_caps_on_a_tilted_face(recipe);
    let up = tilt_up();
    let before = nacre_props::mass_props(&m, s).unwrap().volume;
    let cap = *m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .filter(|&&f| crate::ops::face_plane(&m, f).is_ok_and(|sp| sp.normal().dot(up) > 0.99))
        .max_by(|&&a, &&b| {
            let h = |f: Handle<nacre_topo::Face>| {
                (nacre_props::face_props(&m, f).unwrap().centroid - Point3::origin()).dot(up)
            };
            h(a).partial_cmp(&h(b)).unwrap()
        })
        .expect("a cap");
    let sp = crate::ops::face_plane(&m, cap).expect("planar");
    let d = nacre_props::face_props(&m, cap).unwrap().centroid - sp.origin;
    let (cu, cv) = (d.dot(sp.x_axis), d.dot(sp.y_axis));
    // The columns sit at u ≈ ∓0.7 of the base face's centre; `-1.6` reaches the far one.
    let lo = if span { -1.6 } else { -0.2 };
    let profile = Profile2d::polygon(vec![
        p(cu + lo, cv - 0.2),
        p(cu + 0.4, cv - 0.2),
        p(cu + 0.4, cv + 0.2),
        p(cu + lo, cv + 0.2),
    ])
    .unwrap();
    let solid = crate::fixtures::pad(&mut m, cap, profile, 0.5)
        .unwrap_or_else(|e| panic!("{recipe:?} span={span}: the plate must build, got {e:?}"))
        .solid();
    let after = nacre_props::mass_props(&m, solid).unwrap().volume;
    let volume_ok = (after - before - (0.4 - lo) * 0.4 * 0.5).abs() < 1e-9;
    let valid = nacre_validate::validate(&m).is_empty();
    // `collect_planes` would assert on this; count it instead, so the test can say how many.
    let bad = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .filter(|&&f| {
            let face = m.face(f);
            let Some(n_out) = crate::planes::outer_area(&m, face).normalize() else {
                return false;
            };
            let Some(pl) = m.surface_cache(face.surface).plane() else {
                return false;
            };
            pl.normal().dot(n_out).abs() <= 0.5
        })
        .count();
    (bad, volume_ok, valid)
}

// ---- the exact description: are the two caps one plane? ----

/// **Are the two caps *really* one plane?**
///
/// The exact triple rests on a premise: describing each cap by **exact points** — rather than
/// by the rounded f64 witness — makes the judge see one plane. That is an algebraic claim about
/// the composed frames, and this measures it.
///
/// Each cap carries exact **frame** coefficients (`Model::surface_name`) and the motion that
/// carries them out (`Surface::Plane`'s `motion`). Three exact points on that frame plane,
/// replayed through that motion, are a definition — for the *plane* question any non-collinear
/// triple on the plane is equivalent, so the synthetic triple answers it.
///
/// The judge is then run with a **deliberately unreachable** coincidence limit, so it never
/// short-circuits and instead reports the bound it achieved. Reading that across precisions:
///
/// * falling like `2^-prec` ⇒ the true value is **0** ⇒ the caps are one plane ⇒ premise holds;
/// * flattening at some nonzero value ⇒ they are genuinely different planes.
///
/// **Measured: it falls one bit per bit**, and the mantissa stays at `0.9338…` — the
/// bound is `C · 2^-prec` with a constant `C`, exactly the model `escalate` derives its jump
/// from. So the caps *are* one plane, and only a rounded witness could split them.
///
/// ```text
/// prec=128  within=2^-114
/// prec=192  within=2^-178   (-64)
/// prec=256  within=2^-242   (-64)
/// prec=384  within=2^-370   (-128)
/// prec=512  within=2^-498   (-128)
/// ```
#[test]
fn two_caps_described_exactly_are_one_plane() {
    use nacre_exact::Mag;
    use nacre_judge::predicate::{Judge, Notes};
    use nacre_judge::{ProofStandard, WitnessPoint};

    let (m, s, _) = two_caps_on_a_tilted_face(Recipe::Split);
    let faces = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
    let (ia, ib) = cap_pair(&m, &faces);

    // The exact definition each cap already carries: frame coefficients + the motion.
    // `nudge` offsets the cap's height inside its own frame — the negative control.
    let define = |i: usize, nudge: Option<Rat>| -> [WitnessPoint; 3] {
        let surf = faces[i].surf();
        let c = *m
            .surface_name(surf)
            .expect("a frame cap records its name")
            .narrow()
            .expect("a frame cap's name is narrow");
        let motion = match m.surface(surf) {
            nacre_topo::Surface::Plane {
                motion: Some(motion),
                ..
            } => *motion,
            other => panic!("cap {i} is not moved: {other:?}"),
        };
        // A cap's frame coefficients are `[0, 0, ±1, ∓h]`, so `z = -d/c` and any two in-frame
        // directions complete the triple.
        assert!(
            c[0] == Rat::from_int(0) && c[1] == Rat::from_int(0),
            "cap {i} is not a frame cap: {c:?}"
        );
        // Canonicalisation divides the content, so `c[2]` is any nonzero integer — the height
        // is `−d / c` exactly, as a rational.
        let (dn, dd) = (c[3].numer(), c[3].denom());
        let (cn, cd) = (c[2].numer(), c[2].denom());
        let z = Rat::new(
            dn.checked_mul(cd)
                .expect("no overflow")
                .checked_neg()
                .unwrap(),
            dd.checked_mul(cn).expect("no overflow"),
        )
        .expect("a cap's height");
        let z = match nudge {
            Some(n) => z.checked_add(n).expect("nudge"),
            None => z,
        };
        let zero = Rat::from_int(0);
        let one = Rat::from_int(1);
        let chain = crate::rotated_vertex::motion_chain(&m, motion).expect("chain");
        [[zero, zero, z], [one, zero, z], [zero, one, z]]
            .map(|b| crate::rotated_vertex::replay(WitnessPoint::at(b), &chain).expect("replay"))
    };
    let (da, db) = (define(ia, None), define(ib, None));

    // A two-plane table over those definitions. `base_rat: None` keeps the composed-rotation
    // shortcut out of it, so what runs is the interval route.
    let mk = |d: [WitnessPoint; 3]| {
        let tri = d.clone().map(|p| Point3::from_array(p.coord_approx()));
        WorkingPlane::<nacre_exact::Rat> {
            base_rat: None,
            world: Err(nacre_topo::WorldFail::Unstated),
            name_ints: None,
            chain_id: 0,
            surf: faces[ia].surf(),
            plane: nacre_geom::Plane::through_points(tri[0], tri[1], tri[2])
                .expect("non-collinear"),
            tri_pt3: d,
            rotated: true,
            frame_sign: 1,
            pair_points: Vec::new(),
            pair_lines: Vec::new(),
        }
    };
    let planes = vec![mk(da), mk(db)];

    let mut prev: Option<(usize, i64)> = None;
    for prec in [128usize, 192, 256, 384, 512] {
        let notes = Notes::new();
        // A limit no realization can reach, so the judge never answers `Coincident` and has
        // to report the bound it actually achieved.
        let standard = ProofStandard {
            prec,
            coincidence: nacre_exact::MagLo::pow2(-4000),
            scale: Mag::of(16.0),
            cap: prec,
        };
        let same = Judge::new(&planes, standard, &notes).planes_coplanar(0, 1);
        let ev = notes.sorted();
        let within = ev.first().and_then(|e| match e.outcome {
            nacre_judge::Decision::Coincident { within } => Some(within),
            nacre_judge::Decision::Exhausted { within, .. } => within,
            _ => None,
        });
        assert!(same, "prec={prec}: no definite separation may be found");
        // `Mag` is `m · 2^e`; the exponent is the reading that matters — a true zero makes it
        // fall one per bit of precision, a real separation makes it flatten.
        let w = within
            .and_then(|b| b.exp2())
            .unwrap_or_else(|| panic!("prec={prec}: no bound to read, outcome {ev:?}"));
        if let Some((pp, pw)) = prev {
            let gained = pw - w;
            let spent = (prec - pp) as i64;
            assert!(
                gained >= spent - 4,
                "prec {pp} -> {prec} spent {spent} bits and gained only {gained}: \
                     the residual is flattening, so the two caps are not one plane"
            );
        }
        prev = Some((prec, w));
    }

    // **The negative control — without it the loop above proves nothing.**
    //
    // Offset one cap by `1e-12` *inside its own frame* and the same sweep must stop gaining a
    // bit per bit: a real separation is a floor the precision cannot go under. If this half
    // passed too, the assertion above would be measuring the ladder rather than the geometry.
    let off = Rat::new(1, 1_000_000_000_000).expect("1e-12");
    let planes = vec![mk(define(ia, None)), mk(define(ib, Some(off)))];
    let mut prev: Option<(usize, i64)> = None;
    let mut flattened = false;
    for prec in [128usize, 192, 256, 384, 512] {
        let notes = Notes::new();
        let standard = ProofStandard {
            prec,
            coincidence: nacre_exact::MagLo::pow2(-4000),
            scale: Mag::of(16.0),
            cap: prec,
        };
        let same = Judge::new(&planes, standard, &notes).planes_coplanar(0, 1);
        if !same {
            flattened = true; // a definite separation — even better than a floor
            break;
        }
        let ev = notes.sorted();
        let w = match ev.first().and_then(|e| match e.outcome {
            nacre_judge::Decision::Coincident { within } => Some(within),
            nacre_judge::Decision::Exhausted { within, .. } => within,
            _ => None,
        }) {
            Some(b) => b.exp2().expect("a bound"),
            None => break,
        };
        if let Some((pp, pw)) = prev
            && pw - w < (prec - pp) as i64 - 4
        {
            flattened = true;
            break;
        }
        prev = Some((prec, w));
    }
    assert!(
        flattened,
        "a cap offset by 1e-12 still looked like the same plane at every precision — \
             the sweep is not measuring the geometry"
    );
}

/// **How many planes carry an exact point triple, and do the triples describe the plane they are
/// filed under?**
///
/// This says the producers are wired — and the residual check says they are wired *correctly*: a
/// triple filed under the wrong surface would still be exact and still be three points.
#[test]
fn every_plane_that_can_records_its_three_exact_points() {
    for (name, recipe) in [("split", Recipe::Split), ("single", Recipe::Single)] {
        let (m, s, _) = two_caps_on_a_tilted_face(recipe);
        let faces = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
        let (mut with, mut without) = (0usize, 0usize);
        for fi in &faces {
            let nacre_topo::Surface::Plane {
                points: nacre_topo::PlanePoints::Known(pts),
                ..
            } = m.surface(fi.surf())
            else {
                without += 1;
                continue;
            };
            with += 1;
            // The points must satisfy the coefficients they are filed beside — both are
            // stated in the same frame, so this is an exact rational identity with no
            // tolerance anywhere.
            if let Some(c) = m.surface_name(fi.surf()).and_then(|n| n.narrow()) {
                for p in pts {
                    let mut acc = c[3];
                    for k in 0..3 {
                        acc = acc
                            .checked_add(c[k].checked_mul(p[k]).expect("no overflow"))
                            .expect("no overflow");
                    }
                    assert_eq!(
                        acc,
                        Rat::from_int(0),
                        "{name}: a recorded point is not on its own plane {:?}",
                        fi.surf()
                    );
                }
            }
        }
        println!("{name}: {with} planes with points, {without} without");
        assert!(
            with > 0 && without == 0,
            "{name}: {without} of {} faces record no points",
            with + without
        );
    }
}

/// **A boolean creates no surface — so a plane never comes from a discovered point.**
///
/// This is the well-foundedness the whole "a plane's truth is three construction points"
/// design rests on. If a boolean minted a plane, that plane's points would be seam vertices,
/// which are themselves defined *by planes* — and the two-level structure would become an
/// unbounded recursion with no base case.
///
/// It holds because the arrangement reuses its operands' surface handles: the classes it
/// computes are over the planes it was handed, and a result face carries the handle of
/// whichever operand face it came from. Only `ops` (construction) and `transform.rs`
/// (moving one) ever push.
///
/// Asserted rather than argued: the grep that says so today is not a thing the compiler
/// keeps true, and the failure it would hide is silent.
#[test]
fn a_boolean_mints_no_surface() {
    use crate::BoolKind;
    for (name, recipe) in [("split", Recipe::Split), ("single", Recipe::Single)] {
        let (mut m, s, _) = two_caps_on_a_tilted_face(recipe);
        // A second body to cut with, built before the count so its own construction does not
        // land inside the window.
        // The turns pivot on the origin, so the base cuboid's corner there does not move —
        // a box straddling it bites the solid whatever the tilt.
        let tool = crate::fixtures::cuboid(&mut m, [-0.5, -0.5, -0.5], [0.6, 0.6, 0.6]);
        let vol_before = nacre_props::mass_props(&m, s).unwrap().volume;
        let before = m.surface_count();
        let out = crate::boolean(&mut m, BoolKind::Cut, s, tool);
        let after = m.surface_count();
        let bodies = out.unwrap_or_else(|e| panic!("{name}: the cut must solve, got {e:?}"));
        assert_eq!(
            after,
            before,
            "{name}: the boolean minted {} surface(s) — a plane defined by discovered points \
                 would break the design's base case",
            after - before
        );
        // And the cut actually cut: a boolean that missed would keep the arena still for
        // the wrong reason.
        let vol_after: f64 = bodies
            .iter()
            .map(|&b| nacre_props::mass_props(&m, b).unwrap().volume)
            .sum();
        assert!(
            vol_after < vol_before - 1e-9,
            "{name}: the tool missed — {vol_before} -> {vol_after}"
        );
    }
}

/// **A named plane's triple names the caller's plane, full-width normals included —
/// and the point order carries the caller's polarity.**
///
/// *"`c · p` is computable in `i128`"* is not a property of the triple (a frame-walk triple's
/// third point is `n × u`, a product): with wide names and wide frames an overflowing narrow
/// derivation takes the arbitrary-precision road
/// instead of failing, so `PlaneDef` states the *structural* triple `[o, o+u, o+v]`.
/// What must hold, and is pinned here on the very normals
/// whose widths overflow the narrow road:
///
/// - the definition **exists** (no width-based decline is left in `normal_def`),
/// - the triple **names a plane** (`plane_name_exact` — total, `None ⇔ collinear`),
/// - the derived name is the one a coefficient route computes
///   (`plane_from_point_normal` on the lifted normal — same plane, one name),
/// - the point order faces the **caller's** normal (`u × v = |u|²·n` — checked through the
///   realization, far from degenerate, so the f64 sign is exact here).
#[test]
fn a_named_planes_points_name_the_callers_plane() {
    use crate::SketchPlane;
    use nacre_math::Vector3;
    for n in [
        [0.3, -0.2, 1.0],
        [0.3141592653589793, -0.2718281828459045, 1.0],
        [1.0, 0.0, 0.0],
        [-0.5773502691896258, 0.5773502691896258, 0.5773502691896258],
        [0.1, 0.2, 0.30000000000000004],
    ] {
        let o = Point3::from_array([0.25, -0.5, 1.5]);
        let p = SketchPlane::from_origin_normal(o, Vector3::from_array(n)).expect("a plane");
        let d = p.def.as_ref().expect("an exact definition");
        let pts = d.points();
        let name = nacre_exact::plane_name_exact(pts[0], pts[1], pts[2])
            .unwrap_or_else(|| panic!("{n:?}: the triple is collinear"));

        // Same plane as the coefficient route would have stated (both from the same lifts).
        let lift = |v: [f64; 3]| v.map(|x| Rat::from_decimal(x).unwrap());
        let coeffs = nacre_exact::plane_from_point_normal(lift(n), lift(o.as_array()))
            .unwrap_or_else(|| panic!("{n:?}: the reference route overflowed"));
        assert_eq!(
            name,
            nacre_exact::PlaneName::Narrow(coeffs),
            "{n:?}: the points name a different plane than the caller's normal"
        );

        // Polarity: (p1−p0) × (p2−p0) must face the caller's n, not its negation.
        let f = |q: [Rat; 3]| q.map(|r| r.to_f64());
        let (a, b, c) = (f(pts[0]), f(pts[1]), f(pts[2]));
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let cross = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let dot: f64 = (0..3).map(|k| cross[k] * n[k]).sum();
        assert!(
            dot > 0.0,
            "{n:?}: the point order faces away from the caller"
        );
    }
}

/// **Did the operation take the exact road, or only arrive at the right answer?**
///
/// Everything else in this suite checks the *answer*: a volume, a face count, a coordinate.
/// None of them can see a build that silently gave up on exact arithmetic and reached the
/// same number through f64 — and that is precisely the failure that has to be caught here,
/// because it does not misbehave until two such builds have to agree with each other.
///
/// **A prism on an arbitrarily tilted plane is the case that exercises it.** An axis-aligned
/// sketch's frame is rational in the world on its own, so it takes the exact road even when
/// everything else is broken. A tilted one can only get there through its own
/// frame — the caller's `PlaneDef`, its coefficients, `frame_chain`, `Motion::Frame` — and
/// every link in that chain is load-bearing. Break any one and the extrude quietly reverts to
/// the f64 path, still producing a prism of the right volume.
///
/// **Why a lock:** a producer that drops a name it cannot verify drops it for *every*
/// tilted plane (the check overflows on wide coefficients), which unhooks the frame and closes
/// this road — and the whole suite, plus a bit-identical coordinate census, says nothing at all
/// (measured).
#[test]
fn a_prism_on_a_tilted_plane_takes_the_exact_road() {
    use crate::{OpOutput, Profile2d, SketchPlane};
    use nacre_math::{Point2, Vector3};

    // **A full-width direction, not a tidy one.** `[0.3, -0.2, 1.0]` is also tilted, but its
    // decimals are three digits long, so every rational derived from it stays small and the
    // road stays open however wide the arithmetic gets. The normals a real caller hands over —
    // a slider, a computed draft angle, a proptest — carry seventeen digits, and those are what
    // push the coefficients out to a hundred-odd bits. Both belong here.
    for (name, n) in [
        ("short decimals", [0.3, -0.2, 1.0]),
        ("full-width", [0.3141592653589793, -0.2718281828459045, 1.0]),
    ] {
        let plane = SketchPlane::from_origin_normal(
            Point3::from_array([0.25, -0.5, 1.5]),
            Vector3::from_array(n),
        )
        .expect("a tilted plane");
        let sq = Profile2d::polygon(vec![
            Point2::from_array([-1.0, -1.0]),
            Point2::from_array([1.0, -1.0]),
            Point2::from_array([1.0, 1.0]),
            Point2::from_array([-1.0, 1.0]),
        ])
        .unwrap();
        let mut m = Model::new();
        let __f104 = datum_frame(&mut m, plane);
        let out = apply(
            &mut m,
            &Operation::Extrude {
                frame: __f104,
                profile: sq,
                dist: 0.75,
            },
        )
        .unwrap_or_else(|e| panic!("{name}: the extrude must build, got {e:?}"));
        let OpOutput::Extrude { solid: s, .. } = out else {
            panic!("{name}: extrude returned no solid")
        };

        let faces = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
        let (mut exact, mut f64_only) = (0usize, 0usize);
        for fi in &faces {
            // A plane truth *is* three exact points and a motion — the type guarantees the
            // points, so the only way this face could have left the exact road is not to be a
            // plane truth at all.
            let ok = matches!(m.surface(fi.surf()), nacre_topo::Surface::Plane { .. });
            if ok {
                exact += 1;
            } else {
                f64_only += 1;
                println!(
                    "  {name}: {:?} named={} truth={:?}",
                    fi.surf(),
                    m.surface_name(fi.surf()).is_some(),
                    m.surface(fi.surf())
                );
            }
        }
        println!("{name}: {exact} faces exact, {f64_only} on the f64 path");
        assert_eq!(
            f64_only,
            0,
            "{name}: {f64_only} of {} faces of a tilted prism fell to the f64 path — the \
                 exact road is closed and no answer-checking test can see it",
            exact + f64_only
        );
    }
}

/// **One plane, one handle — the gain, stated as something that can fail.**
///
/// Everything else in this suite says *"nothing broke"*. This says what the wide derivation
/// **buys**: a U-shaped footprint has two walls on one plane, and a kernel that could not name that
/// plane would hold two `Surface` handles for one thing. Handle identity is what `plane_classes`
/// merges on in O(1) and what a coplanar contact is recognised by, so a plane it cannot name is a
/// plane the engine has to rediscover geometrically every time.
///
/// **The coordinates have to be full-width.** On short decimals (`1.0`, `0.5`) the narrow `Rat`
/// route names every wall and the two share a handle without the wide derivation — a version of
/// this test written that way would pass without it and prove nothing. These are seventeen digits,
/// which is what a slider, a computed dimension or a proptest actually produces.
#[test]
fn two_walls_of_one_plane_become_one_surface() {
    use crate::{OpOutput, Profile2d, SketchFrame};
    use nacre_math::Point2;
    let t = 1.9384756293847; // the plane the notch's two arms share
    let p = |x: f64, y: f64| Point2::from_array([x, y]);
    let mut m = Model::new();
    let __w0 = SketchFrame::world(&m, Axis::Z);
    let out = apply(
        &mut m,
        &Operation::Extrude {
            frame: __w0,
            profile: Profile2d::polygon(vec![
                p(0.0, 0.0),
                p(2.8374652839472, 0.0),
                p(2.8374652839472, t),
                p(1.8473625849372, t),
                p(1.8473625849372, 0.9384756293847),
                p(0.9937465283947, 0.9384756293847),
                p(0.9937465283947, t),
                p(0.0, t),
            ])
            .unwrap(),
            dist: 0.8473625849372,
        },
    )
    .expect("the extrude must build");
    let OpOutput::Extrude { faces, .. } = out else {
        panic!("extrude returned no faces")
    };
    let mut surfaces: Vec<_> = faces.iter().map(|&f| m.face(f).surface).collect();
    let named = faces
        .iter()
        .filter(|&&f| m.surface_name(m.face(f).surface).is_some())
        .count();
    let total = surfaces.len();
    surfaces.sort_unstable();
    surfaces.dedup();
    assert_eq!(
        named,
        total,
        "{} of {total} faces sit on an unnamed plane",
        total - named
    );
    assert_eq!(
        surfaces.len(),
        total - 1,
        "the notch's two arms are one plane and must share one surface handle \
             ({total} faces, {} distinct surfaces)",
        surfaces.len()
    );
}

/// The **name-integer road** for names no exact `f64` row spells, locked two ways: against the climb on
/// the real population of wide names (shared-motion gate, mirrored included), and by a starved
/// judge that can answer *only* through the name (world gate, path proved from both sides) — for
/// wide names and for narrow ones wider than an `f64`.
mod name_integer_road {
    use super::*;
    use crate::planes::WorkingPlane;
    use crate::{DatumDef, OpOutput, Profile2d};
    use nacre_exact::{Mag, PlaneName};
    use nacre_judge::ProofStandard;
    use nacre_judge::predicate::{Judge, Notes, name_stored_ints};
    use nacre_math::Point2;
    use num_bigint::BigInt;

    fn p2(x: f64, y: f64) -> Point2 {
        Point2::from_array([x, y])
    }

    /// Whether a name needed the wide vessel — an integer past `i128`'s magnitude.
    fn is_wide(n: &nacre_judge::predicate::NameInts) -> bool {
        n.ints.iter().any(|x| x.bits() > 127)
    }

    /// The census `wf` family with a pocket — the kernel's one natural producer of a wide
    /// canonical name (three of its discovered vertices name a plane past `i128`;
    /// `tests/wide_datum_cost.rs` measured it, and is duplicated here because an
    /// integration test cannot be imported). A prism on a tilted decimal orthonormal
    /// frame, with a pocket on the frame-general wall.
    fn wf_pocket_model() -> Model {
        let mut m = Model::new();
        let plane = crate::SketchPlane::from_axes(
            Point3::from_array([0.1234567890123456, 0.2345678901234567, 0.3456789012345678]),
            nacre_math::Vector3::from_array([0.6, 0.8, 0.0]),
            nacre_math::Vector3::from_array([-0.48, 0.36, 0.8]),
        );
        let frame = datum_frame(&mut m, plane);
        let OpOutput::Extrude { solid, .. } = apply(
            &mut m,
            &Operation::Extrude {
                frame,
                profile: Profile2d::polygon(vec![
                    p2(0.1111111111111111, 0.1234567890123456),
                    p2(4.123456789012345, 0.2345678901234567),
                    p2(3.9876543210987654, 3.1234567890123459),
                    p2(0.2222222222222222, 2.765432109876543),
                ])
                .unwrap(),
                dist: 2.5,
            },
        )
        .expect("the wf base prism") else {
            unreachable!()
        };
        let wall = *m
            .shell(m.solid(solid).outer)
            .faces
            .iter()
            .find(|&&f| {
                let s = m.face(f).surface;
                m.surface_name(s)
                    .and_then(|n| n.narrow())
                    .is_some_and(|c| nacre_exact::plane_frame_default(*c).is_none())
            })
            .expect("the wf population");
        let sp = crate::face_plane(&m, wall).expect("planar");
        // An interior point of the convex wall: its outer-loop vertex average (the
        // integration test uses the area centroid; any interior point serves).
        let pts: Vec<Point3> = m
            .face(wall)
            .outer
            .half_edges
            .iter()
            .map(|&he| m.vertex_point(m.he_start(he)))
            .collect();
        let n = pts.len() as f64;
        let c = Point3::from_array(std::array::from_fn(|k| {
            pts.iter().map(|p| p.as_array()[k]).sum::<f64>() / n
        }));
        let d = c - sp.origin();
        let (cu, cv) = (d.dot(sp.x_axis()), d.dot(sp.y_axis()));
        crate::fixtures::pocket(
            &mut m,
            wall,
            Profile2d::polygon(vec![
                p2(cu - 0.3, cv - 0.3),
                p2(cu + 0.3, cv - 0.3),
                p2(cu + 0.3, cv + 0.3),
                p2(cu - 0.3, cv + 0.3),
            ])
            .unwrap(),
            0.4,
        )
        .expect("the wf pocket");
        m
    }

    /// Every live vertex, deduplicated in first-seen order.
    fn live_verts(m: &Model) -> Vec<nacre_store::Handle<nacre_topo::Vertex>> {
        let mut seen = std::collections::HashSet::new();
        let mut out = Vec::new();
        for &s in m.live_solids() {
            let sol = m.solid(s);
            for &sh in std::iter::once(&sol.outer).chain(sol.cavities.iter()) {
                for &fh in &m.shell(sh).faces {
                    let f = m.face(fh);
                    for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
                        for &he in &lp.half_edges {
                            let vh = m.he_start(he);
                            if seen.insert(vh) {
                                out.push(vh);
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// A tool raised on a **wide** vertex-named datum of `m` — the first triple whose canonical
    /// name needs the wide vessel and whose datum carries an extrude (`half`-sized square profile,
    /// `dist` deep). The carriers are the pocket's *discovered* vertices, which carry no motion
    /// chain, so the datum names the **world** — the probe below (`the wide plane names the world`)
    /// pins that fact, and it is why the populations under test are the world gate and a later
    /// whole-solid motion, not the boolean that first makes the wide plane.
    fn wide_datum_tool(m: &mut Model, half: f64, dist: f64) -> Option<Handle<Solid>> {
        let verts = live_verts(m);
        for i in 0..verts.len() {
            for j in (i + 1)..verts.len() {
                for k in (j + 1)..verts.len() {
                    let mut t = [verts[i], verts[j], verts[k]];
                    t.sort_by_key(|v| v.index());
                    match m.plane_name_through(t) {
                        Some(n) if n.narrow().is_none() => {}
                        _ => continue,
                    }
                    let Ok(OpOutput::DatumPlane { frame, .. }) = apply(
                        m,
                        &Operation::DatumPlane {
                            def: DatumDef::ThroughVertices([verts[i], verts[j], verts[k]]),
                        },
                    ) else {
                        continue;
                    };
                    if let Ok(OpOutput::Extrude { solid, .. }) = apply(
                        m,
                        &Operation::Extrude {
                            frame,
                            profile: Profile2d::polygon(vec![
                                p2(-half, -half),
                                p2(half, -half),
                                p2(half, half),
                                p2(-half, half),
                            ])
                            .unwrap(),
                            dist,
                        },
                    ) {
                        return Some(solid);
                    }
                }
            }
        }
        None
    }

    /// A solid whose faces are **all world-named, one of them wide**: a cuboid sliced by
    /// the wide plane alone — the tool is made so large that its walls and far cap miss
    /// the cuboid entirely, so the result's faces are the trimmed cuboid's (integer world
    /// names) plus the wide cap (the discovered-vertex world name).
    fn cuboid_sliced_by_the_wide_plane(m: &mut Model) -> Handle<Solid> {
        let tool = wide_datum_tool(m, 50.0, 50.0).expect("a wide-named datum carries a slab tool");
        let cub = crate::fixtures::cuboid(m, [-1.0, -1.0, -1.0], [5.0, 5.0, 4.0]);
        let out = crate::boolean(m, crate::BoolKind::Cut, cub, tool)
            .expect("the wide slab slices the cuboid");
        *out.first().expect("the slice leaves material")
    }

    /// **The wide cap beside an unmoved cuboid `[-1, 5] × [-1, 5] × [-1, 4]`, one table** — the
    /// tool on the wide datum of `m` and the cuboid, both operands' faces classed together (the
    /// shape a boolean of the two would judge): every cuboid class is narrow and named in the
    /// world, and the tool's base cap is wide and named in the world.
    fn wide_cap_beside_a_cuboid(m: &mut Model) -> Vec<WorkingPlane> {
        let tool = wide_datum_tool(m, 0.4, 1.2).expect("a wide datum carries a tool");
        let cub = crate::fixtures::cuboid(m, [-1.0, -1.0, -1.0], [5.0, 5.0, 4.0]);
        let faces: Vec<crate::planes::FaceRow> = collect_planes::<nacre_exact::Rat>(m, cub)
            .unwrap()
            .into_iter()
            .chain(collect_planes::<nacre_exact::Rat>(m, tool).unwrap())
            .collect();
        let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
        crate::planes::dense_planes(&faces, &canon).0
    }

    /// Whether the name-integer road opens for these planes with a wide one among them — the
    /// fixture-validity probe (`Judge::name_rows`' condition plus the wide plane this module is
    /// about; a fixture where no question passes it would run the differential against nothing).
    fn gate_opens(t: &[WorkingPlane], idx: &[usize]) -> bool {
        idx.iter().all(|&k| t[k].name_ints.is_some())
            && idx
                .iter()
                .any(|&k| t[k].name_ints.as_ref().is_some_and(is_wide))
            && (!idx.iter().any(|&k| t[k].rotated)
                || (t[idx[0]].chain_id != 0
                    && idx.iter().all(|&k| t[k].chain_id == t[idx[0]].chain_id)))
    }

    /// **The wide name describes the world.** The wide datum's carriers are the pocket's
    /// *discovered* vertices — solved world rationals with no motion chain — so the wide name is a
    /// **world** description (`chain = []`, `rotated = false`), not a moved one. The boolean that
    /// first makes the wide plane therefore asks mixed-frame questions (world-wide cap ×
    /// frame-moved prism walls × `FrameWide`-raised tool walls) that *neither* gate can speak to;
    /// the name's real populations are the world gate and a later solid moved **whole**.
    #[test]
    fn the_wide_plane_names_the_world() {
        let mut m = wf_pocket_model();
        let tool = wide_datum_tool(&mut m, 0.4, 1.2).expect("a wide datum carries a tool");
        let table = plane_table(&m, tool);
        let wide = table
            .iter()
            .find(|p| p.name_ints.as_ref().is_some_and(is_wide))
            .expect("the tool's base cap carries the wide name");
        assert!(
            wide.tri_pt3[0].chain.is_empty() && !wide.rotated,
            "the wide name speaks for the world, not for a frame"
        );
        // And its table-mates are moved (the tool's walls live on the derived frame), so
        // no question pairing them with the wide cap passes either gate — the fact that
        // sends the first boolean's judgements to the climb, by design.
        assert!(
            table.iter().any(|p| p.rotated),
            "the first boolean's table is mixed-frame"
        );
    }

    /// The name-integer road against the climb, over the populations its gates cover:
    ///
    /// - **world** — the wide cap beside an unmoved cuboid, one combined table (the shape
    ///   a boolean of the two would judge): every cap-and-cuboid question is all-world,
    ///   all-named, one wide.
    /// - **rotated** — a solid whose faces are all world-named with the wide slice among
    ///   them, then turned 30° as one: every question shares one chain (even parity).
    /// - **mirrored** — the same through a reflection: odd parity, where the pseudovector
    ///   correction (negate `y`, `z`, `d` — keep `x`) is the part a sign slip would hide
    ///   in.
    ///
    /// Both routes are exact, so any disagreement is a bug in one of them. That the gate
    /// opens at all is asserted per arm (`gate_opens` — a differential over a gate that
    /// never fires would measure nothing), and that only the name route can answer is
    /// proved by `a_starved_judge_answers_only_through_the_name`.
    #[test]
    fn a_wide_name_judges_the_same_signs_the_climb_does() {
        for arm in ["world", "rotated", "mirrored"] {
            let mut m = wf_pocket_model();
            let named: Vec<WorkingPlane> = if arm == "world" {
                wide_cap_beside_a_cuboid(&mut m)
            } else {
                let sliced = cuboid_sliced_by_the_wide_plane(&mut m);
                let moved = if arm == "rotated" {
                    rotated(&mut m, sliced)
                } else {
                    let Ok(OpOutput::Mirror { solid }) = apply(
                        &mut m,
                        &Operation::Mirror {
                            solid: sliced,
                            axis: Axis::X,
                            offset: Rat::from_int(0),
                        },
                    ) else {
                        panic!("mirror applies");
                    };
                    solid
                };
                plane_table(&m, moved)
            };
            let n = named.len();
            let mut stripped = named.clone();
            for p in &mut stripped {
                p.name_ints = None;
            }
            let jn = crate::planes::test_judge(&named);
            let js = crate::planes::test_judge(&stripped);
            let (mut open3, mut open4) = (0usize, 0usize);
            let mut diffs: Vec<String> = Vec::new();
            for p in 0..n {
                for q in (p + 1)..n {
                    for r in (q + 1)..n {
                        // The predicates' precondition: the triple meets in a point.
                        if !normals_independent(&named, p, q, r) {
                            continue;
                        }
                        for j in 0..n {
                            if j == p || j == q || j == r {
                                continue;
                            }
                            open4 += usize::from(gate_opens(&named, &[p, q, r, j]));
                            let (a, b) = (jn.orient3d(p, q, r, j), js.orient3d(p, q, r, j));
                            if a != b {
                                diffs.push(format!("orient3d({p},{q},{r};{j}): {a} vs {b}"));
                            }
                        }
                    }
                }
            }
            for p in 0..n {
                for a in (p + 1)..n {
                    for b in (a + 1)..n {
                        open3 += usize::from(gate_opens(&named, &[p, a, b]));
                        let (x, y) = (
                            jn.plane_pair_dir_sign(p, a, b),
                            js.plane_pair_dir_sign(p, a, b),
                        );
                        if x != y {
                            diffs.push(format!("dir_sign({p},{a},{b}): {x} vs {y}"));
                        }
                    }
                }
            }
            assert!(
                open3 > 0 && open4 > 0,
                "{arm}: the gate never opened — the differential measured nothing"
            );
            if arm == "mirrored" {
                let wide = named
                    .iter()
                    .find(|p| p.name_ints.as_ref().is_some_and(is_wide))
                    .expect("a wide plane");
                assert!(
                    nacre_judge::chain_parity(&wide.tri_pt3[0].chain) < 0,
                    "the mirrored arm must carry an odd chain"
                );
            }
            assert!(
                diffs.is_empty(),
                "{arm}: name route vs climb disagree: {diffs:?}"
            );
        }
    }

    /// **The name-integer road itself, proved from both sides** — over questions separated
    /// by `ε`, which the f64 filter cannot see and an 8-bit-capped climb cannot reach:
    /// a starved judge with names answers the hand-derived signs (nothing but the
    /// name-integer route can), and the same starved judge without names answers `0` for
    /// every nonzero question (without the name, this judge *cannot* know) — save the row
    /// family's directions, whose `ε` the witness points carry exactly in `f64`, so that family
    /// proves the road for comparisons and sides only (see the control below). The full-budget
    /// climb on the stripped table is the independent oracle, and the expected signs are
    /// stated by hand, so no route is compared only to itself.
    ///
    /// Three families of names, so the road is proved for every width it serves: **wide** (each
    /// scaled by a ~201-bit odd factor) and **narrow but wider than an `f64`** (unscaled —
    /// `2¹⁰⁰ + 1` is no `f64`), both at `ε = 2⁻¹⁰⁰`; and **every integer an `f64`** at
    /// `ε = 2⁻⁵²` (`2⁵² + 1` is one), the unmoved questions a name with an exact `f64` row
    /// asks — still too close for the filter, so the integers answer them too.
    ///
    /// Also under test: the world gate (`!any_rotated`), the σ fold (plane 3's canonical
    /// name opposes its stored orientation, `frame_sign = −1`), and σ's negative control —
    /// negating every name (and then only some) changes no answer.
    #[test]
    fn a_starved_judge_answers_only_through_the_name() {
        for family in ["wide", "narrow", "row"] {
            starved_family(family);
        }
    }

    fn starved_family(family: &str) {
        let (m, s) = cuboid();
        let donor = plane_table(&m, s)[0].surf;
        let e_den: i128 = if family == "row" { 1 << 52 } else { 1 << 100 }; // ε = 1 / e_den
        let one_plus = Rat::new(e_den + 1, e_den).unwrap(); // 1 + ε
        let one_minus = Rat::new(e_den - 1, e_den).unwrap();
        let r = Rat::from_int;

        // Integer spellings of the five planes' canonical names. The wide family scales them by
        // a ~201-bit odd factor (the predicates are row-linear, so the scale is invisible to
        // every answer); the other two keep them as they are, `e_den`-sized.
        let s_factor: BigInt = (BigInt::from(1) << 201) + 3;
        let wide_name = |c: [i128; 4]| -> PlaneName {
            if family == "wide" {
                PlaneName::Wide(c.map(|x| BigInt::from(x) * &s_factor))
            } else {
                PlaneName::Narrow(c.map(Rat::from_int))
            }
        };

        // (witness triangle wound to the tri normal; stored normal; frame_sign; name)
        type Fixture = ([[Rat; 3]; 3], [f64; 3], i8, PlaneName);
        let fixtures: [Fixture; 5] = [
            // 0: x = 1
            (
                [[r(1), r(0), r(0)], [r(1), r(1), r(0)], [r(1), r(0), r(1)]],
                [1.0, 0.0, 0.0],
                1,
                wide_name([1, 0, 0, -1]),
            ),
            // 1: x = 1 + ε
            (
                [
                    [one_plus, r(0), r(0)],
                    [one_plus, r(1), r(0)],
                    [one_plus, r(0), r(1)],
                ],
                [1.0, 0.0, 0.0],
                1,
                wide_name([e_den, 0, 0, -(e_den + 1)]),
            ),
            // 2: y = 1
            (
                [[r(0), r(1), r(0)], [r(0), r(1), r(1)], [r(1), r(1), r(0)]],
                [0.0, 1.0, 0.0],
                1,
                wide_name([0, 1, 0, -1]),
            ),
            // 3: z = 1, stored the other way round — the σ fold and the frame_sign bridge.
            (
                [[r(0), r(0), r(1)], [r(1), r(0), r(1)], [r(0), r(1), r(1)]],
                [0.0, 0.0, -1.0],
                -1,
                wide_name([0, 0, 1, -1]),
            ),
            // 4: x + ε·y = 1 — nearly parallel to plane 0.
            (
                [
                    [r(1), r(0), r(0)],
                    [one_minus, r(1), r(0)],
                    [r(1), r(0), r(1)],
                ],
                [1.0, 0.0, 0.0],
                1,
                wide_name([e_den, 1, 0, -e_den]),
            ),
        ];

        let build = |names_sign: [i8; 5], keep_names: bool| -> Vec<WorkingPlane> {
            fixtures
                .iter()
                .zip(names_sign)
                .map(|((bases, n_stored, fs, name), flip)| {
                    let name = match (flip < 0, name) {
                        (false, _) => name.clone(),
                        (true, PlaneName::Wide(c)) => {
                            PlaneName::Wide(core::array::from_fn(|i| -&c[i]))
                        }
                        (true, PlaneName::Narrow(c)) => PlaneName::Narrow(
                            c.map(|x| Rat::from_int(0).checked_sub(x).expect("negated")),
                        ),
                    };
                    let tri_pt3: [WitnessPoint; 3] = bases.map(WitnessPoint::at);
                    let tri: [Point3; 3] =
                        std::array::from_fn(|i| Point3::from_array(tri_pt3[i].coord_approx()));
                    WorkingPlane {
                        base_rat: None,
                        world: Err(nacre_topo::WorldFail::Unstated),
                        name_ints: keep_names
                            .then(|| name_stored_ints(Some(&name), &tri_pt3, *fs))
                            .flatten(),
                        chain_id: 0,
                        surf: donor,
                        plane: nacre_geom::Plane::from_point_normal(
                            tri[0],
                            nacre_math::Vector3::from_array(*n_stored),
                        )
                        .unwrap(),
                        tri_pt3,
                        rotated: false,
                        frame_sign: *fs,
                        pair_points: Vec::new(),
                        pair_lines: Vec::new(),
                    }
                })
                .collect()
        };
        let named = build([1; 5], true);
        assert!(
            named.iter().all(|p| p
                .name_ints
                .as_ref()
                .is_some_and(|n| is_wide(n) == (family == "wide"))),
            "{family}: every fixture name folds, at its family's width"
        );
        // Whether every integer of a name is an `f64` — the population the family stands for.
        let spelled = |p: &WorkingPlane| {
            let one = BigInt::from(1);
            p.name_ints.as_ref().is_some_and(|n| {
                n.ints
                    .iter()
                    .all(|x| nacre_exact::nearest_f64_big(x, &one).is_some_and(|(_, e)| e))
            })
        };
        assert_eq!(
            named.iter().all(spelled),
            family == "row",
            "{family}: the names are spelled in `f64` exactly in the row family only"
        );
        let stripped = build([1; 5], false);
        let negated = build([-1; 5], true);
        let mixed = build([1, -1, 1, 1, -1], true);

        let starved = ProofStandard {
            prec: 8,
            coincidence: nacre_exact::MagLo::pow2(-4000),
            scale: Mag::of(16.0),
            cap: 8,
        };
        let notes = Notes::new();
        let oracle = crate::planes::test_judge(&stripped);

        // (question, expected) — hand-derived, so no route is its own oracle.
        // q1: ∩(1,2,3) = (1+ε, 1, 1) vs ∩(0,2,3) = (1, 1, 1) on axis 0 → +1.
        // q2: (1,1,1) against plane 1 (outward +x, a hair above) → −1.
        // q3: (1+ε,1,1) against plane 0 → +1.
        // q4: det of stored normals [(1,0,0), (1,ε,0), (0,0,−1)] = −ε → −1.
        // q5: det of stored normals [(1,0,0), (1,ε,0), (0,1,0)] = 0 — the exact-zero
        //     case, where every route must say 0.
        type Q = (
            &'static str,
            Box<dyn Fn(&Judge<'_, WorkingPlane>) -> i8>,
            i8,
        );
        let questions: Vec<Q> = vec![
            ("cmp", Box::new(|j| j.cmp_coord([1, 2, 3], [0, 2, 3], 0)), 1),
            ("orient a", Box::new(|j| j.orient3d(0, 2, 3, 1)), -1),
            ("orient b", Box::new(|j| j.orient3d(1, 2, 3, 0)), 1),
            ("dir a", Box::new(|j| j.plane_pair_dir_sign(0, 4, 3)), -1),
            ("dir zero", Box::new(|j| j.plane_pair_dir_sign(0, 4, 2)), 0),
        ];
        for (label, ask, expected) in &questions {
            // The name route, too starved to climb: only the integers can answer.
            for (t, arm) in [(&named, "named"), (&negated, "negated"), (&mixed, "mixed")] {
                let jd = Judge::new(t, starved, &notes);
                assert_eq!(ask(&jd), *expected, "{family} {label}: starved {arm} table");
            }
            // The independent oracle: the full-budget climb, no names anywhere.
            assert_eq!(
                ask(&oracle),
                *expected,
                "{family} {label}: full climb oracle"
            );
            // The other side of the proof: starved and nameless, the judge cannot know — save a
            // direction in the row family, which reads only the normals, and at `ε = 2⁻⁵²` the
            // witness points carry those exactly in `f64`, so the climb's own filter sees `ε` too.
            if family == "row" && label.starts_with("dir") {
                continue;
            }
            let js = Judge::new(&stripped, starved, &notes);
            assert_eq!(
                ask(&js),
                0,
                "{family} {label}: a starved judge without names must come back empty-handed"
            );
        }
    }

    /// **A crossing on a ruling through a class with no narrow world statement fails by its
    /// cause** (`combinatorics::crossing_on_ruling`) — `Width` for a
    /// statement past `Rat`, `Undecided` for none; never `NoCrossing`, which is a proof. Here
    /// because the one table with a real wide class is this module's (`wide_cap_beside_a_cuboid`).
    /// A cylinder about `z` through `(5, 2)`, radius `1`, which the
    /// cuboid's wall `x = 5` sections: its cap `z = −1` names the crossing on that wall's ruling
    /// (the control). The wide cap fails by width as the plane crossing the ruling, and as the
    /// wall on either road (two roots, or the tangent's one) — it holds no ruling of this
    /// cylinder, and the row is that the width is read first. The cap with its world statement
    /// struck from a copy of the table fails by the cause struck: none, or one too wide.
    #[test]
    fn a_ruling_crossing_through_an_unread_class_fails_by_its_cause() {
        use crate::combinatorics::{RulingNameFail, crossing_on_ruling};
        let mut m = wf_pocket_model();
        let planes = wide_cap_beside_a_cuboid(&mut m);
        let jd = crate::planes::test_judge(&planes);
        let ri = Rat::from_int;
        // The class with this normal's zero pattern through this point.
        let class = |n: [i128; 3], p: [Rat; 3]| -> usize {
            (0..planes.len())
                .find(|&c| {
                    jd.world_rat(c).is_some_and(|w| {
                        (0..3).all(|i| (w[i] == ri(0)) == (n[i] == 0))
                            && nacre_exact::dot_rat(&[w[0], w[1], w[2]], &p)
                                .and_then(|d| d.checked_add(w[3]))
                                == Some(ri(0))
                    })
                })
                .expect("the cuboid holds that plane")
        };
        let wall = class([1, 0, 0], [ri(5), ri(0), ri(0)]);
        let cap = class([0, 0, 1], [ri(0), ri(0), ri(-1)]);
        let wide = (0..planes.len())
            .find(|&c| {
                planes[c]
                    .world
                    .as_ref()
                    .is_ok_and(|w| w.name.narrow().is_none())
            })
            .expect("premise: the tool's cap is named in the world, past `Rat`");
        let def = nacre_topo::CylinderRat::new(
            [ri(5), ri(2), ri(0)],
            [ri(0), ri(0), ri(1)],
            [ri(1), ri(0), ri(0)],
            nacre_exact::BigRat::from(ri(1)),
        )
        .expect("a cylinder");
        let struck = |fail: nacre_topo::WorldFail| {
            let mut t = planes.clone();
            t[cap].world = Err(fail);
            t
        };
        let (unstated, too_wide) = (
            struck(nacre_topo::WorldFail::Unstated),
            struck(nacre_topo::WorldFail::Width),
        );
        let ask = |t: &[WorkingPlane], wc, fc, side| {
            crossing_on_ruling(&crate::planes::test_judge(t), &def, wc, fc, 0, side).err()
        };
        assert!(
            ask(&planes, cap, wall, 1).is_none(),
            "the control: the cap names its crossing"
        );
        use RulingNameFail::{Undecided, Width};
        let rows = [
            (
                "wide crossing plane",
                ask(&planes, wide, wall, 1),
                Some(Width),
            ),
            ("wide wall", ask(&planes, cap, wide, 1), Some(Width)),
            ("wide tangent wall", ask(&planes, cap, wide, 0), Some(Width)),
            (
                "no statement",
                ask(&unstated, cap, wall, 1),
                Some(Undecided),
            ),
            (
                "a statement too wide",
                ask(&too_wide, cap, wall, 1),
                Some(Width),
            ),
        ];
        let wrong: Vec<_> = rows.iter().filter(|(_, got, want)| got != want).collect();
        assert!(wrong.is_empty(), "rows answered otherwise: {wrong:?}");
    }
}

/// **Every judgement over unmoved named planes is the names' judgement** — an oracle, not the road.
///
/// A plane's name is derived from its defining points exactly, so the BigInt twins
/// (`int_plane_side`·`int_cmp_coord`·`int_dir_sign`) answer for the truth. The judge is asked
/// through its front door, whichever road it then takes — the name-integer road or the climb — so
/// a road that answers for the rounded model (the face corners' `f64` caches, the cache's
/// coefficients) is caught where rounding breaks a rational coincidence: `3·0.1 = 0.3` puts the
/// box's corner on the wall `y = 3x`, and `3·fl(0.1) ≠ fl(0.3)`. The last case's caps are
/// 17-digit decimals whose names no `f64` spells (`x = 0.17334649809321423` is
/// `[10¹⁷, 0, 0, −17334649809321423]`, an odd 54-bit `d`), so both populations of names are asked.
///
/// The counters say which populations were asked, not which road answered — with the road gone
/// the full climb gives the same answers and this stays green. The road itself is locked by
/// `a_starved_judge_answers_only_through_the_name`.
#[test]
fn every_answer_on_unmoved_named_planes_is_the_names_answer() {
    use nacre_judge::predicate::PlaneWitness;
    use num_bigint::BigInt;
    // Questions (orient, cmp, dir) whose names are all spelled in `f64` exactly, and questions with
    // a name that is not.
    let mut eligible = [0usize; 3];
    let mut name_road = 0usize;
    let one = BigInt::from(1);
    let is_f64 = |x: &BigInt| nacre_exact::nearest_f64_big(x, &one).is_some_and(|(_, e)| e);
    for (xs, ys, k) in [
        (0.1, 0.3, 3.0),
        (0.7, 2.1, 3.0),
        (0.1, 0.2, 2.0),
        (0.5, 1.5, 3.0),
        (0.17334649809321423, 0.34669299618642846, 2.0),
    ] {
        let case = format!("x = {xs}, y = {ys}, wall y = {k}x");
        let (m, bx, prism) = crate::tests::decimal_coincidence(xs, ys, k);
        let mut faces = collect_planes::<nacre_exact::Rat>(&m, bx).unwrap();
        faces.extend(collect_planes::<nacre_exact::Rat>(&m, prism).unwrap());
        let canon = crate::planes::plane_classes(&crate::planes::test_judge(&faces));
        let planes = crate::planes::dense_planes(&faces, &canon).0;
        let jd = crate::planes::test_judge(&planes);
        let ints: Vec<[BigInt; 4]> = planes
            .iter()
            .map(|p| p.name_ints().expect("an unmoved named plane").ints.clone())
            .collect();
        let n = planes.len();
        let mut triples = Vec::new();
        for p in 0..n {
            for q in p + 1..n {
                for r in q + 1..n {
                    triples.push([p, q, r]);
                }
            }
        }
        let normals = |[p, q, r]: [usize; 3]| [&ints[p], &ints[q], &ints[r]];
        let meets: Vec<[usize; 3]> = triples
            .iter()
            .copied()
            .filter(|&t| nacre_exact::int_dir_sign(normals(t)) != 0)
            .collect();
        let spelled = |k: usize| ints[k].iter().all(is_f64);
        let normal_spelled = |k: usize| ints[k][..3].iter().all(is_f64);
        let coeffs = |ks: &[usize]| ks.iter().all(|&k| spelled(k));
        let unspelled = |ks: &[usize]| ks.iter().any(|&k| !spelled(k));
        let mut wrong = Vec::new();
        for &t in &triples {
            let [p, a, b] = t;
            let (got, want) = (
                jd.plane_pair_dir_sign(p, a, b),
                nacre_exact::int_dir_sign(normals(t)),
            );
            if t.iter().all(|&k| normal_spelled(k)) {
                eligible[2] += 1;
            }
            if got != want {
                wrong.push(format!("dir {t:?}: {got} vs {want}"));
            }
        }
        for &t in &meets {
            for j in (0..n).filter(|j| !t.contains(j)) {
                let got = jd.orient3d(t[0], t[1], t[2], j);
                let want =
                    nacre_exact::int_plane_side(normals(t), &ints[j]) * planes[j].frame_sign();
                if coeffs(&[t[0], t[1], t[2], j]) {
                    eligible[0] += 1;
                }
                name_road += usize::from(unspelled(&[t[0], t[1], t[2], j]));
                if got != want {
                    wrong.push(format!("orient {t:?} vs {j}: {got} vs {want}"));
                }
            }
        }
        for (i, &a) in meets.iter().enumerate() {
            for &b in &meets[i + 1..] {
                for axis in 0..3 {
                    let got = jd.cmp_coord(a, b, axis);
                    let want = nacre_exact::int_cmp_coord(normals(a), normals(b), axis);
                    if coeffs(&a) && coeffs(&b) {
                        eligible[1] += 1;
                    }
                    name_road += usize::from(unspelled(&a) || unspelled(&b));
                    if got != want {
                        wrong.push(format!("cmp {a:?} {b:?} axis {axis}: {got} vs {want}"));
                    }
                }
            }
        }
        assert!(
            wrong.is_empty(),
            "{case}: {} answers differ from the names': {:?}",
            wrong.len(),
            &wrong[..wrong.len().min(6)]
        );
    }
    // The oracle compares every answer; this says both populations were among them.
    assert!(
        eligible.iter().all(|&e| e > 0),
        "no question of some kind (orient, cmp, dir) had every name spelled in f64: {eligible:?}"
    );
    assert!(name_road > 0, "no question had a name no f64 spells");
}
