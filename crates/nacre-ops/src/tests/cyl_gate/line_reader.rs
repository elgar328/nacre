//! The line reader (`line_runs_through_face`) — where a tangent line runs through a face on its
//! plane.

use super::*;

/// A prism over the triangle `(y, z)` = `tri` on the world `YZ` plane, swept along `+x`; its face on
/// `x = 0`, and that face's plane as the gate names it.
fn yz_prism_face(tri: [(f64, f64); 3]) -> (Model, Handle<Face>, [Rat; 4]) {
    let mut m = Model::new();
    let pts = tri.map(|(u, v)| nacre_math::Point2::from_array([u, v]));
    let ring = crate::Ring2d::polygon_decimal(pts.to_vec()).expect("a triangle");
    let profile = crate::from_paths(vec![ring])
        .expect("one profile")
        .remove(0);
    let frame = crate::SketchFrame::world(&m, nacre_exact::Axis::X);
    let Ok(crate::OpOutput::Extrude { solid, .. }) = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist: 2.0,
        },
    ) else {
        panic!("the prism extrudes")
    };
    let zero = Rat::from_int(0);
    let (face, name) = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .find_map(|&f| {
            let name = world_narrow::<nacre_exact::Rat>(&m, m.face(f).surface).ok()?;
            (name[1] == zero && name[2] == zero && name[3] == zero).then_some((f, name))
        })
        .expect("the face on x = 0");
    (m, face, name)
}

/// **A face meeting the line at a single corner does not touch it, and the contact is where the
/// face meets the line.** The line `x = 0, y = 1` along `z`, read over `0 < z < 2` on the plane `x
/// = 0`: a triangle with one corner on it at `z = 1.75` and the rest at `y > 1` meets it at that
/// point alone — no positive length, so it does not touch: its contact is empty; a triangle with an
/// edge on it over `1 ≤ z ≤ 1.5` touches there, along its boundary, never through its interior, and
/// its contact is that edge; a triangle the line crosses runs through it over `0.5 ≤ z ≤ 1.5`, its
/// contact. The corner's other two steps both cross the line at `1.75` under the reading that
/// counts a piece on it as above, so the parity stays even.
#[test]
fn a_face_meeting_the_line_at_a_corner_does_not_touch_it() {
    let r = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = Rat::from_int;
    let read = |tri: [(f64, f64); 3]| {
        let (m, face, coeffs) = yz_prism_face(tri);
        // The frame puts `u` on `y` and `v` on `z`: the triangle's first corner is `(0, y, z)`.
        let (y, zz) = tri[0];
        assert!(
            m.face(face).outer.half_edges.iter().any(|he| {
                m.vertex_point(m.edge(he.edge).vertices[0])
                    .distance(Point3::from_array([0.0, y, zz]))
                    < 1e-12
            }),
            "the corner (0, {y}, {zz})"
        );
        let c = line_runs_through_face(
            &PaidVertices::default(),
            &m,
            m.face(face),
            &coeffs,
            &[z(0), z(1), z(0)],
            &[z(0), z(0), z(1)],
            [z(0), z(2)].map(nacre_exact::QuadVal::from_rat),
        )
        .expect("the face reads");
        let contact: Vec<[Rat; 2]> = c
            .contact
            .iter()
            .map(|p| p.map(|x| x.as_rat().expect("a rational end")))
            .collect();
        let at = row_witness(&[([z(0), z(2)].map(nacre_exact::QuadVal::from_rat), c.clone())])
            .and_then(|(_, at)| at);
        (!c.contact.is_empty(), c.runs_through(), at, contact)
    };
    assert_eq!(
        read([(1.0, 1.75), (2.5, 1.2), (2.5, 2.5)]),
        (false, false, None, vec![])
    );
    assert_eq!(
        read([(1.0, 1.0), (1.0, 1.5), (2.5, 1.25)]),
        (true, false, Some(r(5, 4)), vec![[z(1), r(3, 2)]])
    );
    assert_eq!(
        read([(1.0, 1.5), (0.5, 0.5), (1.5, 0.5)]),
        (true, true, Some(z(1)), vec![[r(1, 2), r(3, 2)]])
    );
}

/// **A box never reads as a corner on the line.** On the named wall fused with a turned box
/// ([`crate::tests::named_wall_with_unspelled_corners`]) the faces on `x = 9` carry corners known
/// only as boxes. A vertical line through one of them — at the rational its cached `y` is, which the
/// true point need not be — passes within the box, so the box proves neither side of it. The face's
/// other steps there run along caps it shares with exact corners, so a reader taking the unproven
/// side for «on the line» would place the crossings from those exact ends and answer; it is
/// refused instead, by the corner's own cause.
#[test]
fn a_line_through_a_boxed_corner_does_not_read_the_face() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let (_, tool) = crate::tests::named_wall_with_unspelled_corners(&mut m);
    let wall = [z(1), z(0), z(0), z(-9)];
    let sol = m.solid(tool);
    let mut asked = 0;
    for &fh in &m.shell(sol.outer).faces {
        let face = m.face(fh);
        if world_narrow::<nacre_exact::Rat>(&m, face.surface).ok() != Some(wall) {
            continue;
        }
        for he in &face.outer.half_edges {
            let Ok(crate::planes::corners::Corner::Bounded { .. }) =
                corner_of::<nacre_exact::Rat>(&PaidVertices::default(), &m, face, &face.outer, he)
            else {
                continue;
            };
            let y = m.vertex_cache(m.he_start(*he)).value().as_array()[1];
            let foot = [
                z(9),
                Rat::try_from_f64(y).expect("a cached coordinate"),
                z(0),
            ];
            let read = line_runs_through_face(
                &PaidVertices::default(),
                &m,
                face,
                &wall,
                &foot,
                &[z(0), z(0), z(1)],
                [z(0), z(20)].map(nacre_exact::QuadVal::from_rat),
            );
            assert_eq!(
                read.err(),
                Some(RejectReason::CylinderGateUndecided),
                "the line through the box at y = {y} is not read"
            );
            asked += 1;
        }
    }
    assert_eq!(asked, 4, "every boxed corner is asked");
}

/// A slab swept along `+x` from `x = 0` to `x = 2` over the rings, sketched on `frame` (a frame on
/// `x = 0` facing `+x`), its face on `x = x0` (`0` or `2`), and that face's plane as the gate names
/// it.
fn yz_slab_face(
    rings: Vec<crate::Ring2d>,
    frame: impl FnOnce(&mut Model) -> crate::SketchFrame,
    x0: i128,
) -> (Model, Handle<Face>, [Rat; 4]) {
    let mut m = Model::new();
    let profile = crate::from_paths(rings).expect("one profile").remove(0);
    let frame = frame(&mut m);
    let out = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile,
            dist: 2.0,
        },
    );
    let Ok(crate::OpOutput::Extrude { solid, .. }) = out else {
        panic!("the slab extrudes: {out:?}")
    };
    let zero = Rat::from_int(0);
    let (face, name) = m
        .shell(m.solid(solid).outer)
        .faces
        .iter()
        .find_map(|&f| {
            let name = world_narrow::<nacre_exact::Rat>(&m, m.face(f).surface).ok()?;
            (name[1] == zero && name[2] == zero && name[3] == Rat::from_int(-x0))
                .then_some((f, name))
        })
        .expect("the face on x = x0");
    (m, face, name)
}

/// The rectangle `[y0, y1] × [z0, z1]` with its corners rounded — radii lower-left, lower-right,
/// upper-right, upper-left — counter-clockwise.
fn rounded_ring(lo: [Rat; 2], hi: [Rat; 2], radii: [Rat; 4]) -> crate::Ring2d {
    let ([y0, z0], [y1, z1]) = (lo, hi);
    let [ll, lr, ur, ul] = radii;
    let add = |a: Rat, b: Rat| a.checked_add(b).unwrap();
    let sub = |a: Rat, b: Rat| a.checked_sub(b).unwrap();
    let arc = |c: [Rat; 2], r: Rat| crate::Edge2d::Arc {
        center: c.map(Into::into),
        r2: r.checked_mul(r).unwrap().into(),
        ccw: true,
    };
    crate::Ring2d::new(
        vec![
            [add(y0, ll), z0],
            [sub(y1, lr), z0],
            [y1, add(z0, lr)],
            [y1, sub(z1, ur)],
            [sub(y1, ur), z1],
            [add(y0, ul), z1],
            [y0, sub(z1, ul)],
            [y0, add(z0, ll)],
        ],
        vec![
            crate::Edge2d::Line,
            arc([sub(y1, lr), add(z0, lr)], lr),
            crate::Edge2d::Line,
            arc([sub(y1, ur), sub(z1, ur)], ur),
            crate::Edge2d::Line,
            arc([add(y0, ul), sub(z1, ul)], ul),
            crate::Edge2d::Line,
            arc([add(y0, ll), add(z0, ll)], ll),
        ],
    )
    .expect("a rounded rectangle")
}

/// **A tangent line meets a filleted face where each piece of its boundary changes sides of it.**
/// The line `x = x0, y = c` along `z`, read over a span, on a slab face whose outline carries arcs
/// (`line_runs_through_face`). On the square `[0, 4]²` with every corner rounded `r = 1`, over
/// `0 < z < 4`, on both of the slab's faces (`x = 0` and `x = 2` walk the loop opposite ways):
///
/// - `c = 2` meets only the straight edges: the whole span, through the interior;
/// - `c = 1/2` crosses the two left arcs inside them, at `z = 1 − √3/2` and `z = 3 + √3/2` (the
///   circles' other roots, `1 + √3/2` and `3 − √3/2`, lie off the arcs);
/// - `c = 1` runs through the arcs' ends `(1, 0)` and `(1, 4)`, where each arc meets a straight
///   edge: each end changes sides once, the whole span through the interior;
/// - `c = 0` lies along the left edge, and the arcs leave its ends `(0, 1)`, `(0, 3)` along the
///   line — each end is its circle's extreme point across the line, and the arc bends to the
///   face's side: `[1, 3]`, on that side only (`w = n × m = −y`, so the `−w` reading).
///
/// An arc bending away from the face, stated clockwise on the outer loop: the same square less the
/// quarter disk `r = 1` about its corner `(0, 0)`, on both faces. `c = 1/2` crosses that arc inside
/// it, at `√3/2`: `[√3/2, 4]`. `c = 1` meets the arc only at its end `(1, 0)`, its circle's extreme
/// point across the line, where the arc bends to the centre's side — off the face — and the bottom
/// edge leaves to the face's side: one change, `[0, 4]` through the interior. `c = 0` runs along the
/// left edge, whose end `(0, 1)` the arc leaves across the line: `[1, 4]`, on the `−w` side only.
///
/// Two radicals on one line: lower-left `r = 1`, upper-left `r = 1/2`, `c = 1/4` crosses them at
/// `1 − √7/4` and `7/2 + √3/4`. An end off the line with the same `v` as a root is another point:
/// on a 3-4-5 frame, a quarter arc about `(3/5, 4)`, `r = 1`, from `(−1/5, 17/5)` to `(6/5, 16/5)`
/// meets `y = 0` at `(0, 16/5)` — the end's `z` — and the face runs from there to where the line
/// leaves its far edge, `z = 73/10`.
/// And a hole whose arcs end on the line: the square `[−2, 6]²` less the rounded square, `c = 1`,
/// is the face on `[−2, 0]` and `[4, 6]`.
#[test]
fn a_tangent_line_meets_a_filleted_face_where_each_piece_crosses() {
    use nacre_exact::QuadVal;
    // A stretch of the line the face meets, and its sides.
    type Piece = ([QuadVal; 2], [bool; 2]);
    let z = Rat::from_int;
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let qv = |a: Rat, b: Rat, c: Rat| QuadVal::new(a, b, c).unwrap();
    let r = |a: Rat| QuadVal::from_rat(a);
    // The world frame on `x = 0`: `u` on `y`, `v` on `z`.
    let world = |m: &mut Model| crate::SketchFrame::world(m, nacre_exact::Axis::X);
    let read_on = |rings: Vec<crate::Ring2d>,
                   frame: &dyn Fn(&mut Model) -> crate::SketchFrame,
                   x0: i128,
                   c: Rat,
                   span: [Rat; 2]| {
        let (m, face, coeffs) = yz_slab_face(rings, frame, x0);
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            m.face(face),
            &coeffs,
            &[z(x0), c, z(0)],
            &[z(0), z(0), z(1)],
            span.map(nacre_exact::QuadVal::from_rat),
        )
        .ok()
        .map(|lc| lc.contact.into_iter().zip(lc.sides).collect::<Vec<Piece>>())
    };
    let read = |rings, x0, c, span| read_on(rings, &world, x0, c, span);
    let same = |got: &Option<Vec<Piece>>, want: &[Piece]| {
        let Some(got) = got else {
            return false;
        };
        got.len() == want.len()
            && got.iter().zip(want).all(|((p, s), (wp, ws))| {
                s == ws
                    && p.iter()
                        .zip(wp)
                        .all(|(a, b)| a.cmp_value(b) == Some(core::cmp::Ordering::Equal))
            })
    };
    let square = || rounded_ring([z(0), z(0)], [z(4), z(4)], [z(1); 4]);
    let both = [true, true];
    for x0 in [0, 2] {
        let cases: [(Rat, Vec<Piece>); 4] = [
            (z(2), vec![([r(z(0)), r(z(4))], both)]),
            (
                q(1, 2),
                vec![([qv(z(1), z(-1), q(3, 4)), qv(z(3), z(1), q(3, 4))], both)],
            ),
            (z(1), vec![([r(z(0)), r(z(4))], both)]),
            (z(0), vec![([r(z(1)), r(z(3))], [false, true])]),
        ];
        for (c, want) in cases {
            let got = read(vec![square()], x0, c, [z(0), z(4)]);
            assert!(same(&got, &want), "x = {x0}, y = {c:?}: {got:?}");
        }
        let notched = || {
            crate::Ring2d::new(
                vec![
                    [z(1), z(0)],
                    [z(4), z(0)],
                    [z(4), z(4)],
                    [z(0), z(4)],
                    [z(0), z(1)],
                ],
                vec![
                    crate::Edge2d::Line,
                    crate::Edge2d::Line,
                    crate::Edge2d::Line,
                    crate::Edge2d::Line,
                    crate::Edge2d::Arc {
                        center: [z(0), z(0)].map(Into::into),
                        r2: z(1).into(),
                        ccw: false,
                    },
                ],
            )
            .expect("a square with a notched corner")
        };
        let cases: [(Rat, Vec<Piece>); 3] = [
            (q(1, 2), vec![([qv(z(0), z(1), q(3, 4)), r(z(4))], both)]),
            (z(1), vec![([r(z(0)), r(z(4))], both)]),
            (z(0), vec![([r(z(1)), r(z(4))], [false, true])]),
        ];
        for (c, want) in cases {
            let got = read(vec![notched()], x0, c, [z(0), z(4)]);
            assert!(same(&got, &want), "notched, x = {x0}, y = {c:?}: {got:?}");
        }
    }
    let two_radii = rounded_ring([z(0), z(0)], [z(4), z(4)], [z(1), z(1), z(1), q(1, 2)]);
    let got = read(vec![two_radii], 0, q(1, 4), [z(0), z(4)]);
    let want = [(
        [qv(z(1), z(-1), q(7, 16)), qv(q(7, 2), z(1), q(3, 16))],
        both,
    )];
    assert!(same(&got, &want), "two radicals: {got:?}");
    // The quarter arc about the frame's origin from `−v` to `+u`, on the 3-4-5 frame at
    // `(y, z) = (3/5, 4)` with `u = (3/5, −4/5)`, `v = (4/5, 3/5)`: its end `+u` is `(6/5, 16/5)`, and
    // `y = 0` meets the circle at `(0, 16/5)` — on the arc, where the radial is `(7/25, −24/25)` in
    // the frame — and at `(0, 24/5)`, the radial `−u`, off it. The face is the frame's rectangle
    // `[−3, 1] × [−1, 2]` with that corner rounded; `y = 0` leaves it on the left edge, `u = −3`, at
    // `z = 73/10`.
    let tilted = |m: &mut Model| match crate::apply(
        m,
        &crate::Operation::DatumPlane {
            def: crate::DatumDef::Stated(crate::SketchPlane::from_axes(
                Point3::from_array([0.0, 0.6, 4.0]),
                nacre_math::Vector3::from_array([0.0, 0.6, -0.8]),
                nacre_math::Vector3::from_array([0.0, 0.8, 0.6]),
            )),
        },
    ) {
        Ok(crate::OpOutput::DatumPlane { frame, .. }) => frame,
        other => panic!("the 3-4-5 frame: {other:?}"),
    };
    let bitten = crate::Ring2d::new(
        vec![
            [z(0), z(-1)],
            [z(1), z(0)],
            [z(1), z(2)],
            [z(-3), z(2)],
            [z(-3), z(-1)],
        ],
        vec![
            crate::Edge2d::Arc {
                center: [z(0), z(0)].map(Into::into),
                r2: z(1).into(),
                ccw: true,
            },
            crate::Edge2d::Line,
            crate::Edge2d::Line,
            crate::Edge2d::Line,
            crate::Edge2d::Line,
        ],
    )
    .expect("a rectangle with a rounded corner");
    let got = read_on(vec![bitten], &tilted, 0, z(0), [z(0), z(8)]);
    assert!(
        same(&got, &[([r(q(16, 5)), r(q(73, 10))], both)]),
        "a root beside an end off the line: {got:?}"
    );
    let frame = crate::Ring2d::polygon_decimal(
        [(-2.0, -2.0), (6.0, -2.0), (6.0, 6.0), (-2.0, 6.0)]
            .map(|(u, v)| nacre_math::Point2::from_array([u, v]))
            .to_vec(),
    )
    .expect("a square");
    let got = read(vec![frame, square()], 0, z(1), [z(-2), z(6)]);
    assert!(
        same(
            &got,
            &[([r(z(-2)), r(z(0))], both), ([r(z(4)), r(z(6))], both)]
        ),
        "a hole whose arcs end on the line: {got:?}"
    );
}

/// **The line reader names what stopped it.** On the bitten slab's face `x = 1` the corner reader
/// cannot spell the bite's irrational arc ends, so the arc stands as its circle's disk (`z ∈ [0, 2]`
/// about `y = 9/2`, `r = 1`): a line through that disk (`y = 19/5`) cannot be read over the rod's
/// span, and the line reader refuses by the name its boundary gives (`CurvedOperandBoundary`, it
/// runs along a cylinder), while past the disk it reads; the rod's own line `y = 0` passes clear of
/// the disk and reads. The footprint reader stands the arc as the same disk and answers: the face
/// is not clear of the rod. On the rod's own flat, readable, an axis direction whose
/// squared length leaves `Rat` stops it for its width.
#[test]
fn the_line_reader_names_what_stopped_it() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let (rod, slab) = crate::tests::d_rod_on_a_bitten_slab(&mut m);
    let (setup, c, ci, _, def) = rod_against(&m, rod, slab);
    let coeffs = Judge::new(&setup.geom, setup.standard, &setup.notes)
        .stating(&setup.points)
        .world_rat(c)
        .expect("narrow");
    let foot = tangent_point(&coeffs, &def).expect("rational");
    let face_of = |slab_side: bool| {
        (0..setup.planes.len())
            .find_map(|i| match &setup.planes[i] {
                FaceRow::Plane(p)
                    if setup.plane_ix[i] == ClassIx::Plane(c) && (i >= setup.n_a) == slab_side =>
                {
                    p.face
                }
                _ => None,
            })
            .expect("a face on x = 1")
    };
    let bitten = m.face(face_of(true));
    assert!(
        bitten.outer.half_edges.iter().any(|he| matches!(
            corner_of::<nacre_exact::Rat>(&PaidVertices::default(), &m, bitten, &bitten.outer, he),
            Err(CornerFail::Shape)
        )),
        "the corner reader cannot spell the bitten face"
    );
    let spans = lateral_spans(&setup.planes, &setup.plane_ix, ci);
    assert_eq!(
        face_clears_footprint(
            &PaidVertices::default(),
            &m,
            bitten,
            &coeffs,
            &def.origin(),
            &def.dir(),
            def.r2(),
            &spans
        ),
        Ok(false)
    );
    let read_at = |y: Rat, span: [Rat; 2]| {
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            bitten,
            &coeffs,
            &[foot[0], y, foot[2]],
            &def.dir(),
            span.map(nacre_exact::QuadVal::from_rat),
        )
    };
    let through_bite = Rat::new(19, 5).expect("a value");
    assert!(
        read_at(foot[1], [z(0), z(2)]).is_ok(),
        "the rod's line passes clear of the bite"
    );
    assert_eq!(
        read_at(through_bite, [z(0), z(2)]).err(),
        Some(RejectReason::CurvedOperandBoundary)
    );
    assert!(
        read_at(through_bite, [z(6), z(8)]).is_ok(),
        "past the disk the line through the bite reads"
    );
    let big = Rat::from_int(1 << 64);
    let flat = m.face(face_of(false));
    assert!(
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            flat,
            &coeffs,
            &foot,
            &def.dir(),
            [z(0), z(2)].map(nacre_exact::QuadVal::from_rat),
        )
        .is_ok()
    );
    let got = line_runs_through_face(
        &PaidVertices::default(),
        &m,
        flat,
        &coeffs,
        &foot,
        &[z(0), big, big],
        [z(0), z(2)].map(nacre_exact::QuadVal::from_rat),
    );
    assert_eq!(got.err(), Some(RejectReason::WitnessNotRational));
}

/// **Pieces of a line are covered by a union exactly where one of its joined pieces holds each** —
/// and where the answer hangs on an end that cannot be compared there is none ([`pieces_cover`]). Two pieces touching at an
/// end join; a gap between them leaves the piece across it uncovered. The last row is a union
/// whose lower end lies just above the piece's, `1/p` against `1/q` with `p = 2¹⁰⁰ + 1` and
/// `q = 2¹⁰⁰ + 3`: their difference's denominator `p·q` overflows `i128`, so the order cannot be
/// read, and the piece is neither covered nor left open — a walk that reads «cannot compare» as
/// «starts below» would call it covered. Another piece the union leaves open answers all the same.
#[test]
fn pieces_are_covered_only_where_every_end_is_placed() {
    use nacre_exact::quad::QuadVal;
    let q = |n: i128, d: i128| QuadVal::from_rat(Rat::new(n, d).expect("a rational"));
    let v = |n: i128, d: i128| crate::planes::AxisParam::Quad(q(n, d));
    let piece = [q(0, 1), q(2, 1)];
    let joined = vec![[v(1, 1), v(2, 1)], [v(0, 1), v(1, 1)]];
    assert_eq!(pieces_cover(joined, &[piece]), Some(true));
    let gap = vec![[v(0, 1), v(1, 2)], [v(1, 1), v(2, 1)]];
    assert_eq!(pieces_cover(gap, &[piece]), Some(false));
    assert_eq!(pieces_cover(Vec::new(), &[piece]), Some(false));
    let (p, r) = ((1i128 << 100) + 1, (1i128 << 100) + 3);
    assert_eq!(
        q(1, p).cmp_value(&q(1, r)),
        None,
        "the two ends cannot be compared"
    );
    let (union, near) = (vec![[v(1, p), v(1, 1)]], [q(1, r), q(1, 1)]);
    assert_eq!(pieces_cover(union.clone(), &[near]), None);
    assert_eq!(pieces_cover(union, &[near, piece]), Some(false));
}

/// The face of `solid` on the coordinate plane through the origin normal to axis `k`, with its
/// plane's coefficients.
fn face_on_axis_plane(m: &Model, solid: Handle<Solid>, k: usize) -> (&nacre_topo::Face, [Rat; 4]) {
    let z = Rat::from_int(0);
    m.shell(m.solid(solid).outer)
        .faces
        .iter()
        .find_map(|&fh| {
            let face = m.face(fh);
            let w = world_narrow::<nacre_exact::Rat>(m, face.surface).ok()?;
            (0..4).all(|j| (w[j] == z) != (j == k)).then_some((face, w))
        })
        .expect("a face on the coordinate plane")
}

/// **A turned hole is read through the ranges its crossings are proven to lie in.** The face
/// `x = 0` of [`crate::tests::block_with_a_turned_slot`] has a hole whose corners are boxes and
/// whose steps across the line `(0, 0)` along `z` have no exact crossing. Over `z ∈ [3/2, 5/2]`,
/// between the hole's two crossing ranges, the face meets the line nowhere; over `z ∈ [4, 5]`, above
/// the hole, it runs through it. At 8° the hole's corners already stand above `z = 3/2`: the range
/// a crossing is bounded to through its two ends' boxes is what lies clear of the span, not the
/// ends' own heights.
#[test]
fn a_turned_hole_is_read_through_its_crossing_ranges() {
    let z = Rat::from_int;
    for deg in [7, 8] {
        let mut m = Model::new();
        let block = crate::tests::block_with_a_turned_slot(&mut m, deg, 6.0, 1.0, 2.0);
        let (face, coeffs) = face_on_axis_plane(&m, block, 0);
        let read = |span: [Rat; 2]| {
            line_runs_through_face(
                &PaidVertices::default(),
                &m,
                face,
                &coeffs,
                &[z(0); 3],
                &[z(0), z(0), z(1)],
                span.map(nacre_exact::QuadVal::from_rat),
            )
            .unwrap_or_else(|e| panic!("{deg}°: {e:?}"))
        };
        let inside = read([
            Rat::new(3, 2).expect("a value"),
            Rat::new(5, 2).expect("a value"),
        ]);
        assert!(inside.contact.is_empty(), "{deg}°: {inside:?}");
        let above = read([z(4), z(5)]);
        assert!(above.runs_through(), "{deg}°: {above:?}");
    }
}

/// **A loop is clear of the line only if every piece is — an arc the reader cannot spell included,
/// as its disk.** The hole of [`crate::tests::block_with_a_hole_whose_arc_alone_crosses`] has every
/// straight corner at `y ≥ 1/2`, and its arc — ends irrational, so unspelled — alone crosses
/// `y = 0`. Read on the corners alone the hole would be clear and the face whole along the line;
/// read on the arc's disk (`z ∈ [4/5, 16/5]`) it reaches the span `z ∈ [3/2, 5/2]`, which is not
/// decided, and the reader refuses by the arc's cause. Over `z ∈ [4, 5]` the disk lies below and
/// the face runs through the line.
#[test]
fn an_unspelled_arc_keeps_its_loop_from_clearing_the_line() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let block = crate::tests::block_with_a_hole_whose_arc_alone_crosses(&mut m);
    let (face, coeffs) = face_on_axis_plane(&m, block, 0);
    let read = |span: [Rat; 2]| {
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            face,
            &coeffs,
            &[z(0); 3],
            &[z(0), z(0), z(1)],
            span.map(nacre_exact::QuadVal::from_rat),
        )
    };
    let span = [
        Rat::new(3, 2).expect("a value"),
        Rat::new(5, 2).expect("a value"),
    ];
    assert_eq!(read(span).err(), Some(RejectReason::CylinderGateUndecided));
    assert!(read([z(4), z(5)]).expect("above the disk").runs_through());
}

/// **Pieces past a corner whose side is not proven count together, by the proven ends around
/// them.** The line along `z` through the cached `y` of the turned hole's outermost corner (the
/// least `y`, on `x = 0` of [`crate::tests::block_with_a_turned_slot`]) passes within that corner's
/// box, so its side is unproven; the two steps at it run from it to corners on the line's `+w`
/// side, so the run they make changes sides an even number of times, somewhere between their
/// ends' heights. Above the hole the face runs through the line, as it does with no hole; a span
/// the run's range reaches is not read, by the boxed corner's cause.
#[test]
fn pieces_past_an_unproven_corner_count_by_the_proven_ends() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let block = crate::tests::block_with_a_turned_slot(&mut m, 7, 6.0, 1.0, 2.0);
    let (face, coeffs) = face_on_axis_plane(&m, block, 0);
    let hole = face.inner.first().expect("the slot's hole");
    let y = hole
        .half_edges
        .iter()
        .map(|he| m.vertex_cache(m.he_start(*he)).value().as_array()[1])
        .fold(f64::INFINITY, f64::min);
    let foot = [
        z(0),
        Rat::try_from_f64(y).expect("a cached coordinate"),
        z(0),
    ];
    let read = |span: [Rat; 2]| {
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            face,
            &coeffs,
            &foot,
            &[z(0), z(0), z(1)],
            span.map(nacre_exact::QuadVal::from_rat),
        )
    };
    let above = read([z(4), z(5)]).expect("above the run");
    assert!(above.runs_through(), "{above:?}");
    assert_eq!(
        read([z(2), z(3)]).err(),
        Some(RejectReason::CylinderGateUndecided)
    );
}

/// **A loop with no bound leaves every stretch to the other loops.** The floor `z = 0` of the box
/// `[0, 4]² × [0, 2]` less [`crate::tests::tilted_rod`] has a hole that is one ellipse — the rod's
/// axis is not along the floor's normal, so the hole is no disk and the reader neither spells it
/// nor bounds it. Along the line `y = 14/5` in `x`, the stretch `x ∈ [1/2, 3/2]` lies over the
/// hole: a reader that drops the hole reads the face there, and this one refuses by the hole's
/// cause. The stretch `x ∈ [5, 6]` lies past the outline, which decides it whatever the hole leaves
/// open. With no bound the hole reaches every stretch inside the outline, so `x ∈ [1, 2]` along
/// `y = 1`, clear of the ellipse, is refused too — the limit, not a safety property.
#[test]
fn a_loop_with_no_bound_is_decided_only_by_another_loop() {
    let z = Rat::from_int;
    let q = |n, d| Rat::new(n, d).expect("a value");
    let mut m = Model::new();
    let a = crate::fixtures::cuboid(&mut m, [0.0; 3], [4.0, 4.0, 2.0]);
    let rod = crate::tests::tilted_rod(&mut m, [0.4, 3.2, -0.5], 0.5, 5.0);
    let block = crate::boolean(&mut m, crate::BoolKind::Cut, a, rod).expect("the bore")[0];
    let (face, coeffs) = face_on_axis_plane(&m, block, 2);
    assert!(
        matches!(face.inner.as_slice(), [hole] if hole.half_edges.len() == 1),
        "the floor's hole is one edge"
    );
    let read = |y: Rat, span: [Rat; 2]| {
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            face,
            &coeffs,
            &[z(0), y, z(0)],
            &[z(1), z(0), z(0)],
            span.map(nacre_exact::QuadVal::from_rat),
        )
    };
    assert_eq!(
        read(q(14, 5), [q(1, 2), q(3, 2)]).err(),
        Some(RejectReason::CylinderGateUndecided),
        "over the hole"
    );
    let past = read(q(14, 5), [z(5), z(6)]).expect("past the outline");
    assert!(past.contact.is_empty(), "{past:?}");
    assert_eq!(
        read(z(1), [z(1), z(2)]).err(),
        Some(RejectReason::CylinderGateUndecided),
        "the limit: a loop with no bound reaches every stretch inside the outline"
    );
}

/// **A stored pierce name its own meet does not offer refuses the face, whatever the stretch.** The
/// hole of [`crate::tests::block_with_a_hole_whose_arc_alone_crosses`] on `x = 0`, one of its pierce
/// corners restated with a rank its meet has no crossing at (`CornerFail::Inconsistent`): the model
/// disagrees with itself, as a misfit does, and the reader does not read past it even over
/// `z ∈ [7, 8]`, which the outline alone proves outside the face. The same stretch of the face as
/// built reads, with no contact.
#[test]
fn a_stored_pierce_name_its_meet_does_not_offer_refuses_the_face() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let block = crate::tests::block_with_a_hole_whose_arc_alone_crosses(&mut m);
    let (face, coeffs) = face_on_axis_plane(&m, block, 0);
    let face = face.clone();
    let hole = face.inner.first().expect("the hole");
    let (old, planes, cylinder) = hole
        .half_edges
        .iter()
        .find_map(|he| {
            let vh = m.he_start(*he);
            match *m.vertex(vh) {
                nacre_topo::Vertex::Pierce {
                    planes, cylinder, ..
                } => Some((vh, planes, cylinder)),
                _ => None,
            }
        })
        .expect("a pierce corner on the hole");
    let cache = *m.vertex_cache(old);
    let bad = m.push_vertex(
        nacre_topo::Vertex::Pierce {
            planes,
            cylinder,
            rank: 7,
        },
        cache,
    );
    let mut restated = face.clone();
    for he in &mut restated.inner[0].half_edges {
        let edge = *m.edge(he.edge);
        if !edge.vertices.contains(&old) {
            continue;
        }
        let vertices = edge.vertices.map(|v| if v == old { bad } else { v });
        he.edge = m
            .push_edge(edge.surfaces, vertices, edge.piece, |_| {
                nacre_topo::EdgeGiven::NONE
            })
            .expect("the edge on the restated corner");
    }
    let read = |f: &nacre_topo::Face| {
        line_runs_through_face(
            &PaidVertices::default(),
            &m,
            f,
            &coeffs,
            &[z(0); 3],
            &[z(0), z(0), z(1)],
            [z(7), z(8)].map(nacre_exact::QuadVal::from_rat),
        )
    };
    assert!(read(&face).expect("the face as built").contact.is_empty());
    assert_eq!(
        read(&restated).err(),
        Some(RejectReason::CylinderStagesDisagree)
    );
}
