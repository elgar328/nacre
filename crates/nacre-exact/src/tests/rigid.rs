use super::*;
use core::cmp::Ordering;

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d).expect("a rational")
}

fn n(x: Rat) -> NumDef {
    NumDef::from(x)
}

fn about(axis: Axis, pivot: [i128; 3], angle: Rat) -> Rotation {
    Rotation {
        axis,
        pivot: pivot.map(Rat::from_int),
        angle: Angle::from_deg(angle).expect("an angle"),
    }
}

fn turn(axis: Axis, pivot: [i128; 3], angle: Rat) -> Rigid {
    Rigid::turn(about(axis, pivot, angle)).expect("a decimal angle")
}

fn moved(t: [i128; 3]) -> Rigid {
    Rigid::exact(&AxisAffine::translation(t.map(Rat::from_int))).expect("a small offset")
}

fn mirror(axis: Axis, offset: i128) -> Rigid {
    Rigid::exact(&AxisAffine::mirror(axis, Rat::from_int(offset))).expect("a small offset")
}

/// The frame of `3x + y + 2z = 1`, whose axes have irrational lengths.
fn slanted() -> Rigid {
    let plane = [r(3, 1), r(1, 1), r(2, 1), r(-1, 1)];
    Rigid::frame(&WideFrame::placed(&PlaneName::Narrow(plane), None, false).expect("a plane"))
}

fn same<const K: usize>(a: &[NumDef; K], b: &[NumDef; K]) -> bool {
    a.iter()
        .zip(b)
        .all(|(x, y)| x.cmp_value(y) == Ordering::Equal)
}

const POINTS: [[i128; 3]; 4] = [[0, 0, 0], [1, 0, 0], [0, 3, -2], [5, -7, 11]];

/// **A frame is written one way, whatever width it is worked out at.** What `Rat` has room for is the
/// statement [`PlaneFrame`]'s own numbers write — its origin, `û` and `ŵ` over their two lengths and
/// `v̂` their product — so no number of a chain that was stated is stated otherwise. A `ref_dir` off
/// the plane is laid into it on both roads.
#[test]
fn a_frame_is_written_one_way_at_either_width() {
    let z = r(0, 1);
    let named = [
        None,
        Some(([r(2, 1), z, z], [r(2, 1), r(-3, 1), z])),
        Some(([r(1, 2), r(3, 4), r(5, 2)], [r(20, 1), r(-30, 1), r(7, 3)])),
    ];
    let planes = [
        [r(15, 1), r(10, 1), r(6, 1), r(-30, 1)],
        [r(14, 1), r(-28, 1), r(7, 1), r(15, 1)],
        [z, z, r(2, 1), r(-1, 1)],
        [z, r(4, 1), z, r(-3, 1)],
    ];
    for c in planes {
        for named in named {
            for flip in [false, true] {
                let at = format!("{c:?} {named:?} {flip}");
                let narrow = plane_frame_placed(c, named, flip).expect("a small frame");
                let wide = WideFrame::placed(&PlaneName::Narrow(c), named, flip).expect("a frame");
                let unit = |v: [Rat; 3]| {
                    let v = v.map(NumDef::from);
                    let length = NumDef::dot(&v, &v).sqrt().expect("a sum of squares");
                    v.map(|x| x.div(&length).expect("not zero"))
                };
                let (u, w) = (unit(narrow.u_raw), unit(narrow.n));
                let v = crate::scalar::cross3(&w, &u).expect("no width");
                let map = Rigid::frame(&wide);
                let same = |a: &[NumDef; 3], b: &[NumDef; 3]| {
                    a.iter().zip(b).all(|(x, y)| x.same_statement(y))
                };
                let m: [[NumDef; 3]; 3] =
                    core::array::from_fn(|j| core::array::from_fn(|i| map.m[i][j].clone()));
                assert!(
                    same(&m[0], &u) && same(&m[1], &v) && same(&m[2], &w),
                    "{at}"
                );
                assert!(same(&map.t, &narrow.origin.map(NumDef::from)), "{at}");
            }
        }
    }
}

/// A map that turns, slides, reflects and passes through a frame, in an order where no two steps
/// commute.
fn mixed() -> Rigid {
    turn(Axis::X, [1, 2, 3], r(123, 10))
        .then(&mirror(Axis::Y, 4))
        .then(&slanted())
        .then(&moved([1, -2, 5]))
        .then(&turn(Axis::Z, [-3, 1, 0], r(30, 1)))
}

#[test]
fn an_exact_motion_is_its_axis_map() {
    for a in [
        AxisAffine::translation([r(1, 3), r(-2, 1), r(5, 7)]),
        AxisAffine::mirror(Axis::Y, r(3, 2)),
        AxisAffine::rotation(about(Axis::X, [1, 2, 3], r(90, 1))).expect("a quarter"),
        AxisAffine::rotation(about(Axis::Y, [1, 2, 3], r(270, 1)))
            .expect("a quarter")
            .then(&AxisAffine::mirror(Axis::X, r(1, 1))),
    ] {
        let map = Rigid::exact(&a).expect("a small offset");
        assert_eq!(map.det(), a.det());
        for p in POINTS.map(|p| p.map(Rat::from_int)) {
            let want = a.point_rat(p).expect("small").map(n);
            assert!(same(&map.point(&p.map(n)), &want), "{a:?} at {p:?}");
        }
    }
    for (axis, deg) in [(Axis::X, 90), (Axis::Y, 180), (Axis::Z, 270)] {
        let rot = about(axis, [1, 2, 3], r(deg, 1));
        let a = AxisAffine::rotation(rot).expect("a quarter");
        let p = [5, -7, 11].map(Rat::from_int);
        let want = a.point_rat(p).expect("small").map(n);
        let map = Rigid::turn(rot).expect("a decimal angle");
        assert!(same(&map.point(&p.map(n)), &want), "{axis:?} {deg}");
    }
}

/// 30° about the line `x = 1, y = 2`: one step along `x` from the line goes to `(cos, sin)` from it.
#[test]
fn a_turn_goes_about_its_line() {
    let map = turn(Axis::Z, [1, 2, 9], r(30, 1));
    let half = n(r(1, 2));
    let cos = n(r(3, 4)).sqrt().expect("positive");
    let got = map.point(&[2, 2, 5].map(|v| n(r(v, 1))));
    let want = [n(r(1, 1)).add(&cos), n(r(2, 1)).add(&half), n(r(5, 1))];
    assert!(same(&got, &want), "{got:?}");
}

/// A frame's axes are unit and square to each other, right-handed, and its plane is `z = 0` in it.
#[test]
fn a_frame_is_rigid_and_lies_on_its_plane() {
    let map = slanted();
    let image = |k: usize| map.dir(&unit(k));
    let (u, v, w) = (image(0), image(1), image(2));
    for (a, b, want) in [
        (&u, &u, 1),
        (&v, &v, 1),
        (&w, &w, 1),
        (&u, &v, 0),
        (&v, &w, 0),
        (&u, &w, 0),
    ] {
        assert!(NumDef::dot(a, b).cmp_value(&int(want)) == Ordering::Equal);
    }
    let cross = cross3(&u, &v).expect("no width");
    assert!(same(&cross, &w), "right-handed");
    // The plane z = 0 carried out is 3x + y + 2z = 1.
    let (got, turn) = map.plane(&[0, 0, 1, 0].map(int), &int(1));
    let (want, _) = stated_plane([3, 1, 2, -1].map(int), &int(14));
    assert!(same(&got, &want) && turn == 1, "{got:?} {turn}");
}

#[test]
fn a_map_and_its_inverse_undo_each_other() {
    let map = mixed();
    let back = map.inverse();
    assert_eq!((map.det(), back.det()), (-1, -1));
    for p in POINTS.map(|p| p.map(int)) {
        assert!(
            same(&back.point(&map.point(&p)), &p),
            "there and back: {p:?}"
        );
        assert!(
            same(&map.point(&back.point(&p)), &p),
            "back and there: {p:?}"
        );
        assert!(same(&back.dir(&map.dir(&p)), &p), "a direction: {p:?}");
    }
}

/// Composing is applying one after the other, in the order written.
#[test]
fn two_maps_composed_are_the_first_and_then_the_second() {
    let (a, b) = (
        turn(Axis::X, [1, 2, 3], r(30, 1)),
        turn(Axis::Z, [0, -1, 0], r(45, 1)),
    );
    let p = [5, -7, 11].map(int);
    assert!(same(&a.then(&b).point(&p), &b.point(&a.point(&p))));
    assert!(!same(&a.then(&b).point(&p), &a.point(&b.point(&p))));
}

/// The name of an image is the name of the plane through the images of the plane's points, and the
/// sign says whether the name's normal is the carried one or its opposite.
#[test]
fn a_planes_image_is_the_plane_through_the_images() {
    let map = mixed();
    for c in [[1, 0, 0, -2], [0, 0, 1, 5], [2, -3, 6, 7]] {
        let nn = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
        let c = c.map(int);
        let (name, turn) = map.plane(&c, &int(nn));
        let normal = [name[0].clone(), name[1].clone(), name[2].clone()];
        // Three points of the plane: its foot and two steps along it.
        let foot: [NumDef; 3] =
            core::array::from_fn(|i| c[i].mul(&c[3]).neg().div(&int(nn)).expect("nonzero"));
        for step in [
            [0, 0, 0].map(int),
            [c[1].clone(), c[0].neg(), int(0)],
            [int(0), c[2].clone(), c[1].neg()],
        ] {
            let p: [NumDef; 3] = core::array::from_fn(|i| foot[i].add(&step[i]));
            let at = NumDef::dot(&normal, &map.point(&p)).add(&name[3]);
            assert_eq!(at.sign(), Orient::Zero, "{c:?}");
        }
        let carried = map.dir(&[c[0].clone(), c[1].clone(), c[2].clone()]);
        let along = NumDef::dot(&carried, &normal).sign().signum();
        assert_eq!(along, turn, "{c:?}");
        let square = NumDef::dot(&normal, &normal);
        assert!(square.cmp_value(stated_plane_square(&name)) == Ordering::Equal);
        let lead = name.iter().find(|x| x.sign() != Orient::Zero);
        assert_eq!(lead.map(NumDef::sign), Some(Orient::Positive), "{c:?}");
    }
}

/// One plane has one name however it is scaled and whichever way it was turned there.
#[test]
fn a_plane_has_one_name_in_stated_numbers() {
    let c = [2, -3, 6, 7].map(int);
    let (name, kept) = stated_plane(c.clone(), &int(49));
    let root = int(5).sqrt().expect("positive").neg();
    let scaled = c.clone().map(|x| x.mul(&root));
    let (again, turned) = stated_plane(scaled, &int(5 * 49));
    assert!(same(&name, &again));
    assert_eq!((kept, turned), (1, -1));

    let once = turn_z(r(30, 1)).plane(&c, &int(49));
    let about = |deg| turn(Axis::X, [0, 0, 0], r(deg, 1));
    let round = about(180).then(&turn_z(r(-30, 1))).then(&about(180));
    let other = round.plane(&c, &int(49));
    assert!(same(&once.0, &other.0) && once.1 == other.1);
}

fn turn_z(angle: Rat) -> Rigid {
    turn(Axis::Z, [0, 0, 0], angle)
}

#[test]
fn a_name_states_its_coefficients_and_the_square_of_its_normal() {
    let c = [r(1, 1), r(-2, 3), r(0, 1), r(5, 6)];
    let name = PlaneName::Narrow(canonical_plane_coeffs(c).expect("small"));
    let (stated, nn) = name.stated();
    // Over their common denominator: 6, −4, 0, 5.
    assert!(same(&stated, &[6, -4, 0, 5].map(int)));
    assert_eq!(nn.cmp_value(&int(52)), Ordering::Equal);
}
