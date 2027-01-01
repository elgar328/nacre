use super::*;
use core::cmp::Ordering;
use nacre_exact::{Angle, Axis, Rat};

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d).expect("a rational")
}

fn turn(axis: Axis, pivot: [i128; 3], deg: Rat) -> Motion {
    Motion::Rotate {
        axis,
        pivot: pivot.map(Rat::from_int),
        angle: Angle::from_deg(deg).expect("an angle"),
    }
}

fn slide(offset: [i128; 3]) -> Motion {
    Motion::Translate {
        offset: offset.map(Rat::from_int),
    }
}

fn chain(m: &mut Model, motions: &[Motion]) -> Handle<MotionNode> {
    let leaf = motions
        .iter()
        .fold(None, |parent, &x| Some(m.push_motion(x, parent)));
    leaf.expect("a nonempty chain")
}

fn runs(m: &Model, leaf: Handle<MotionNode>) -> u32 {
    m.chains[leaf.index() as usize].runs
}

fn image(m: &Model, leaf: Handle<MotionNode>, p: [i128; 3]) -> [NumDef; 3] {
    let map = m.chain_map(leaf).expect("a stated chain");
    map.point(&p.map(|v| NumDef::from(Rat::from_int(v))))
}

fn same<const K: usize>(a: &[NumDef; K], b: &[NumDef; K]) -> bool {
    (a.iter().zip(b)).all(|(x, y)| x.cmp_value(y) == Ordering::Equal)
}

/// A thousand turns about one line are one turn: the same statement, and not only the same value.
/// A pivot elsewhere on the line is the same line; one off it is not.
#[test]
fn turns_about_one_line_are_one_turn() {
    let mut m = Model::new();
    let many = vec![turn(Axis::Z, [1, 2, 0], r(1, 10)); 1000];
    let many = chain(&mut m, &many);
    let once = chain(&mut m, &[turn(Axis::Z, [1, 2, 0], r(100, 1))]);
    assert_eq!(runs(&m, many), 1);
    let (a, b) = (image(&m, many, [5, -7, 11]), image(&m, once, [5, -7, 11]));
    assert!(a.iter().zip(&b).all(|(x, y)| x.same_statement(y)));

    let slid = [
        turn(Axis::Z, [1, 2, 0], r(30, 1)),
        turn(Axis::Z, [1, 2, 9], r(70, 1)),
    ];
    let slid = chain(&mut m, &slid);
    assert_eq!(runs(&m, slid), 1);
    assert!(same(&image(&m, slid, [5, -7, 11]), &b));

    for other in [
        turn(Axis::Z, [1, 3, 0], r(70, 1)),
        turn(Axis::X, [1, 2, 0], r(70, 1)),
    ] {
        let leaf = chain(&mut m, &[turn(Axis::Z, [1, 2, 0], r(30, 1)), other]);
        assert_eq!(runs(&m, leaf), 2, "{other:?}");
    }
}

/// Two angles each have a statement and their sum has none: the chain keeps them apart and is
/// stated.
#[test]
fn a_sum_with_no_statement_is_not_taken() {
    let mut m = Model::new();
    let parts = [
        turn(Axis::Z, [0, 0, 0], r(360, 7)),
        turn(Axis::Z, [0, 0, 0], r(360, 11)),
    ];
    let leaf = chain(&mut m, &parts);
    assert_eq!(runs(&m, leaf), 2);
    assert!(m.chain_map(leaf).is_some());
    let untaken = chain(
        &mut m,
        &[turn(Axis::Z, [0, 0, 0], r(360, 37)), slide([1, 0, 0])],
    );
    assert_eq!(runs(&m, untaken), u32::MAX);
    assert!(m.chain_map(untaken).is_none());
}

/// Exact motions in a row are one run however many they are.
#[test]
fn exact_motions_in_a_row_are_one_run() {
    let mut m = Model::new();
    let mut motions = vec![turn(Axis::Z, [0, 0, 0], r(30, 1))];
    motions.extend(vec![slide([1, 2, 3]); 20_000]);
    let many = chain(&mut m, &motions);
    let once = [motions[0], slide([20_000, 40_000, 60_000])];
    let once = chain(&mut m, &once);
    assert_eq!((runs(&m, many), runs(&m, once)), (2, 2));
    let p = [5, -7, 11];
    assert!(same(&image(&m, many, p), &image(&m, once, p)));
}

/// An offset too wide for a rational is not folded away: the run ends before it.
#[test]
fn an_offset_that_would_be_lost_starts_another_run() {
    let mut m = Model::new();
    let far = Motion::Translate {
        offset: [Rat::from_int(i128::MAX - 1), r(0, 1), r(0, 1)],
    };
    let leaf = chain(&mut m, &[far, far, far]);
    assert_eq!(runs(&m, leaf), 3);
    let x = &image(&m, leaf, [0, 0, 0])[0];
    let want = NumDef::from(Rat::from_int(i128::MAX - 1)).mul(&NumDef::from(Rat::from_int(3)));
    assert_eq!(x.cmp_value(&want), Ordering::Equal);
}

fn mixed(n: usize) -> Vec<Motion> {
    (0..n)
        .map(|k| turn([Axis::X, Axis::Y, Axis::Z][k % 3], [1, 0, 0], r(30, 1)))
        .collect()
}

/// The bound is on runs, and a chain past it is one with no statement: it is pushed, kept and
/// dropped at any depth, and nothing is worked out for it.
#[test]
fn a_chain_past_the_bound_has_no_statement() {
    let mut m = Model::new();
    let at = chain(&mut m, &mixed(RUNS as usize));
    assert!(m.chain_map(at).is_some());
    let past = chain(&mut m, &mixed(RUNS as usize + 1));
    assert!(m.chain_map(past).is_none());
    let deep = chain(&mut m, &mixed(20_000));
    assert!(m.chain_map(deep).is_none());
    drop(m);
}

/// A plane pushed under `leaf` by its points, its cache through their images.
fn plane(m: &mut Model, pts: [[i128; 3]; 3], leaf: Handle<MotionNode>) -> Handle<Surface> {
    let [a, b, c] = pts.map(|p| {
        let world = image(m, leaf, p).map(|x| x.nearest_f64().expect("a small number"));
        Point3::from_array(world)
    });
    let figure = Plane::through_points(a, b, c);
    let pts = pts.map(|p| p.map(Rat::from_int));
    m.push_plane(
        figure.expect("a plane"),
        pts,
        Some(leaf),
        Orientation::Forward,
    )
    .0
}

/// A frame counts its plane's chain, and carries by it.
#[test]
fn a_frame_carries_by_its_planes_chain() {
    let mut m = Model::new();
    let tilt = chain(
        &mut m,
        &[turn(Axis::X, [0, 0, 0], r(30, 1)), slide([0, 0, 7])],
    );
    let base = plane(&mut m, [[1, 0, 2], [3, 0, 2], [1, 5, 2]], tilt);
    let framed = m.push_motion(
        Motion::Frame {
            plane: base,
            placement: FramePlacement::Canonical,
            flip: false,
        },
        None,
    );
    assert_eq!(runs(&m, framed), 3);
    // The frame's `z` axis is the plane's normal, which the plane's own chain turns.
    let (o, z) = (image(&m, framed, [0, 0, 0]), image(&m, framed, [0, 0, 1]));
    let up = [
        NumDef::from(r(0, 1)),
        NumDef::from(r(-1, 2)),
        NumDef::from(r(3, 4)).sqrt().expect("positive"),
    ];
    let step: [NumDef; 3] = core::array::from_fn(|i| z[i].sub(&o[i]));
    assert!(same(&step, &up), "{step:?}");
    let (name, _) = m.stated_world_plane(base).expect("a stated plane");
    let normal = [name[0].clone(), name[1].clone(), name[2].clone()];
    let at = NumDef::dot(&normal, &o).add(&name[3]);
    assert_eq!(at.sign(), nacre_exact::Orient::Zero);

    // A reflection under the plane is one in the chain of the frame on it.
    let mirror = Motion::Mirror {
        axis: Axis::Y,
        offset: r(1, 1),
    };
    let leaf = m.push_motion(mirror, Some(tilt));
    let turned_over = plane(&mut m, [[1, 0, 2], [3, 0, 2], [1, 5, 2]], leaf);
    let framed = m.push_motion(
        Motion::Frame {
            plane: turned_over,
            placement: FramePlacement::Canonical,
            flip: false,
        },
        None,
    );
    assert_eq!(m.chain_parity(Some(framed)), -1);
    assert_eq!(m.chain_map(framed).expect("a stated chain").det(), -1);
}

/// **One plane, one cylinder, two histories**: thirty degrees and sixty are ninety, and a turn
/// undone by half turns is the turn. The statements are equal as values, and so is which way the
/// plane faces.
#[test]
fn one_surface_has_one_world_statement_whatever_its_history() {
    let z = |deg| turn(Axis::Z, [1, 2, 0], deg);
    let x = |deg| turn(Axis::X, [0, 0, 0], deg);
    let histories = [
        (
            vec![z(r(90, 1))],
            vec![z(r(30, 1)), x(r(0, 1)), z(r(60, 1))],
        ),
        (
            vec![turn(Axis::Z, [0, 0, 0], r(30, 1))],
            vec![
                x(r(180, 1)),
                turn(Axis::Z, [0, 0, 0], r(-30, 1)),
                x(r(180, 1)),
            ],
        ),
        (
            vec![z(r(30, 1))],
            vec![
                z(r(123, 10)),
                slide([4, 0, 0]),
                turn(Axis::Z, [5, 2, 0], r(177, 10)),
                turn(Axis::Z, [5, 2, 0], r(-30, 1)),
                slide([-4, 0, 0]),
                z(r(30, 1)),
            ],
        ),
    ];
    for (one, two) in histories {
        let mut m = Model::new();
        let leaves = [chain(&mut m, &one), chain(&mut m, &two)];
        let planes = leaves.map(|l| plane(&mut m, [[1, 0, 2], [3, 0, 4], [1, 5, 2]], l));
        let [(a, sa), (b, sb)] = planes.map(|p| m.stated_world_plane(p).expect("a stated plane"));
        assert!(same(&a, &b), "{one:?} / {two:?}");
        assert_eq!(sa, sb);
        let cylinders = leaves.map(|l| {
            let own = nacre_exact::CylinderRat::new(
                [r(3, 1), r(1, 2), r(0, 1)],
                [r(1, 1), r(1, 1), r(2, 1)],
                [r(1, 1), r(-1, 1), r(0, 1)],
                nacre_exact::BigRat::square_of(r(2, 1)),
            )
            .expect("a cylinder");
            let map = m.chain_map(l).expect("a stated chain");
            Cylinder::of_def(&nacre_exact::CylinderDef::from(own)).carried(map)
        });
        assert!(cylinders[0].same_surface(&cylinders[1]));
    }
}

/// A reflection turns a plane about against the name it carries, as the rational reading says it of
/// the chains it can read.
#[test]
fn a_stated_plane_faces_as_its_rational_name_does() {
    let pts = [[1, 0, 2], [3, 0, 4], [1, 5, 2]];
    let mirror = |axis| Motion::Mirror {
        axis,
        offset: r(1, 1),
    };
    for tail in [
        vec![slide([1, 1, 1])],
        vec![mirror(Axis::X)],
        vec![mirror(Axis::Z)],
        vec![mirror(Axis::X), mirror(Axis::Z)],
        vec![turn(Axis::Y, [0, 0, 0], r(180, 1)), mirror(Axis::Y)],
    ] {
        let mut m = Model::new();
        // The same map read both ways: in rationals, and with a turn and its undoing in front.
        let leaf = chain(&mut m, &tail);
        let exact = plane(&mut m, pts, leaf);
        let mut round = vec![
            turn(Axis::X, [0, 0, 0], r(30, 1)),
            slide([0, 0, 0]),
            turn(Axis::X, [0, 0, 0], r(-30, 1)),
        ];
        round.extend(&tail);
        let leaf = chain(&mut m, &round);
        let stated = plane(&mut m, pts, leaf);
        assert!(m.world_plane_name(stated).is_err(), "premise: no fold");
        let want = m.stated_world_plane(exact).expect("a stated plane");
        let got = m.stated_world_plane(stated).expect("a stated plane");
        assert!(same(&want.0, &got.0), "{tail:?}");
        assert_eq!(want.1, m.world_plane_name_sense(exact));
        assert_eq!(want.1, got.1, "{tail:?}");
        let odd = tail
            .iter()
            .filter(|x| matches!(x, Motion::Mirror { .. }))
            .count()
            % 2
            == 1;
        assert_eq!(m.chain_parity(Some(leaf)), if odd { -1 } else { 1 });
    }
}
