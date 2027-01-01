//! Unit tests of the per-class stage's own functions.

use super::*;
use nacre_exact::Rat;

/// **An ellipse and a ruling that meet at a point no table names are found**, and a ruling that ends
/// before the ellipse is not: the net's two answers, of an oblique section. The bored
/// plate with a blind bore along `x` — radius ½ about `y = 10, z = 5`, `x ∈ [13, 40]` — and the sunk
/// gusset, whose slanted plane `z = y/4 + 5/2` sections the `z` bore and runs through the `x` bore's
/// axis: the class carries the first's ellipse and the second's rulings. With the ruling's own ends
/// the two part along `x` (`[8, 12]` against `[13, 40]`). With an end moved out to the plate's wall
/// `x = 0` the ruling runs through the ellipse, at points the table — empty here — does not hold.
#[test]
fn an_unnamed_meeting_of_an_ellipse_and_a_ruling_is_found() {
    let mut m = Model::new();
    let plate = crate::tests::plate_with_bore(&mut m);
    let across = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([13.0, 10.0, 5.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        0.5,
        28.0,
    )
    .solid;
    let a = crate::boolean(&mut m, BoolKind::Cut, plate, across).expect("the blind bore")[0];
    let b = crate::tests::gusset(&mut m, crate::tests::SUNK, 30.0);
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b)
        .expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let z = |v: i128| Rat::from_int(v);
    let class = |want: [Rat; 4]| {
        (0..setup.geom.len())
            .find(|&c| {
                jd.world_rat(c).is_some_and(|w| {
                    // The same plane up to a positive or negative scale.
                    let k = (0..4).find(|&i| want[i] != z(0)).unwrap();
                    let s = w[k]
                        .checked_mul(Rat::new(want[k].denom(), want[k].numer()).unwrap())
                        .unwrap();
                    (0..4).all(|i| w[i] == want[i].checked_mul(s).unwrap())
                })
            })
            .expect("the class is in the table")
    };
    let wc = class([
        z(0),
        Rat::new(-1, 4).unwrap(),
        z(1),
        Rat::new(-5, 2).unwrap(),
    ]);
    let (x0, x13, x40) = (
        class([z(1), z(0), z(0), z(0)]),
        class([z(1), z(0), z(0), z(-13)]),
        class([z(1), z(0), z(0), z(-40)]),
    );
    let cyl_along = |dir: [Rat; 3]| {
        setup
            .cyls
            .iter()
            .position(|cy| nacre_exact::parallel_rat(&cy.def.dir(), &dir))
            .expect("the cylinder is in the table")
    };
    let (upright, lying) = (cyl_along([z(0), z(0), z(1)]), cyl_along([z(1), z(0), z(0)]));
    assert!(
        setup.cyls[upright].sections_oblique(wc),
        "the gate records the section"
    );
    assert!(
        setup.cyls[lying].cuts(wc),
        "and the cut along the other axis"
    );
    let end = |c: usize| {
        crate::combinatorics::NodeId::pierce(wc, c, lying, crate::combinatorics::QuadRoot::Lo)
    };
    let ruling = |from: usize| MergedRuling {
        cyl: lying,
        side: 1,
        end: [end(from), end(x40)],
        merged: Vec::new(),
        orient: -1,
    };
    let whole = (
        crate::planes::SolidSide::A,
        SegKind::Transversal { mat: -1 },
        None,
    );
    for merged in [Vec::new(), vec![whole]] {
        let circle = MergedCircle {
            cyl: upright,
            merged,
        };
        assert_eq!(
            circle_crosses_ruling(&jd, &setup.cyls, wc, &circle, &ruling(x13)),
            Ok(false),
            "parted along x"
        );
        assert_eq!(
            circle_crosses_ruling(&jd, &setup.cyls, wc, &circle, &ruling(x0)),
            Ok(true),
            "it runs through the ellipse"
        );
    }
}

/// **The net's answer is about the two edges and the table**: the cross of two boxes, whose shared
/// cap `z = 1` carries a circle of radius `6/5` about `(3/2, 3/2)` and the ruling of a cylinder along
/// `x` at `y = 3/2, z = 1/2` (radius 1). The ruling's line meets the circle at `x = 3/2 ± √69/10`,
/// about `0.67` and `2.33`: inside the ruling from `x = 0` to `3`, past both ends of the one from `1`
/// to `2`. With the two points in the table there is none unnamed; with one of them, there is.
///
/// **A pair it cannot measure is refused by what stopped it**: an end no name states is a value not
/// formed, and the gate's silence where its name holds a class it passed silent; a ruling or a circle
/// the class cannot carry is two stages disagreeing. Called directly: the net's audit counts the
/// pairs it cannot measure, and the suite asserts that count is zero.
#[test]
fn the_net_reads_the_two_edges_and_the_table() {
    let mut m = Model::new();
    let a = crate::fixtures::cuboid(&mut m, [0.0, 1.0, 0.0], [3.0, 2.0, 1.0]);
    let b = crate::fixtures::cuboid(&mut m, [1.0, 0.0, 0.0], [2.0, 3.0, 1.0]);
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b)
        .expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let (q, z) = (|n: i128, d: i128| Rat::new(n, d).unwrap(), Rat::from_int);
    let wc = (0..setup.geom.len())
        .find(|&c| {
            jd.world_rat(c).is_some_and(|w| {
                w[0] == z(0) && w[1] == z(0) && w[2] != z(0) && w[2].checked_add(w[3]) == Some(z(0))
            })
        })
        .expect("the shared cap class");
    let def = |o: [Rat; 3], dir: [Rat; 3], e: [Rat; 3], r: Rat| {
        nacre_topo::CylinderRat::new(o, dir, e, nacre_exact::BigRat::square_of(r)).unwrap()
    };
    let ruling_def = def(
        [z(0), q(3, 2), q(1, 2)],
        [z(1), z(0), z(0)],
        [z(0), z(0), z(1)],
        z(1),
    );
    let at_x = |v: i128| {
        (0..setup.geom.len())
            .find(|&c| {
                jd.world_rat(c).is_some_and(|w| {
                    w[0] != z(0)
                        && w[1] == z(0)
                        && w[2] == z(0)
                        && w[0].checked_mul(z(v)).unwrap().checked_add(w[3]) == Some(z(0))
                })
            })
            .expect("a wall across x")
    };
    let span = |ends: [NodeId; 2]| MergedRuling {
        cyl: 1,
        side: 1,
        end: ends,
        merged: Vec::new(),
        orient: 1,
    };
    // On either root's ruling the answer is one: the circle is centred between them.
    let run = |a: i128, b: i128| {
        let end = |v: i128| {
            [
                crate::combinatorics::QuadRoot::Lo,
                crate::combinatorics::QuadRoot::Hi,
            ]
            .map(|r| NodeId::pierce(wc, at_x(v), 1, r))
        };
        let on = |n: NodeId, cyls: &[crate::planes::WorkingCyl]| {
            let p = combinatorics::stated_node(&jd, cyls, n).expect("stated");
            let w = jd.world_rat(wc).unwrap();
            nacre_exact::ruling_side_stated(&w, &cyls[1].def, &p).signum() == 1
        };
        move |cyls: &[crate::planes::WorkingCyl]| {
            span([a, b].map(|v| end(v).into_iter().find(|&n| on(n, cyls)).expect("a root")))
        }
    };
    let circle = MergedCircle {
        cyl: 0,
        merged: vec![(
            crate::planes::SolidSide::A,
            SegKind::Seated { body_above: true },
            None,
        )],
    };
    let mut cyls = crate::tests::hand_stated_cyls(&[
        def(
            [q(3, 2), q(3, 2), z(0)],
            [z(0), z(0), z(1)],
            [z(1), z(0), z(0)],
            q(6, 5),
        ),
        ruling_def.clone(),
    ]);
    let (long, short) = (run(0, 3)(&cyls), run(1, 2)(&cyls));
    let ruling = long.clone();
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &long),
        Ok(true),
        "two points no table names"
    );
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &short),
        Ok(false),
        "past both ends of the ruling"
    );
    let w = jd.world_rat(wc).unwrap();
    let nacre_exact::cylinder_pair::PairMeet::Points(met) =
        nacre_exact::cylinder_pair::plane_cylinder_pair(&w, &cyls[0].def, &cyls[1].def)
    else {
        panic!("a circle and two lines meet at points");
    };
    let table = |keep: usize| {
        let mut geom = setup.geom.clone();
        let mut points = setup.points.clone();
        for at in met
            .iter()
            .filter(|p| nacre_exact::ruling_side_stated(&w, &cyls[1].def, p).signum() == 1)
            .take(keep)
        {
            geom[wc].pair_points.push(points.len());
            points.push(nacre_judge::predicate::SharedPoint {
                at: at.clone(),
                on: vec![0, 1],
                planes: vec![wc],
            });
        }
        assert_eq!(geom[wc].pair_points.len(), keep);
        let jd = Judge::new(&geom, setup.standard, &setup.notes).stating(&points);
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &long)
    };
    assert_eq!(
        (table(2), table(1)),
        (Ok(false), Ok(true)),
        "named, half named"
    );
    // Three walls that meet nowhere: a name with no point.
    let nowhere = [at_x(0), at_x(3), wc];
    let lost = span([
        NodeId::three_planes(crate::combinatorics::Canon3::three(nowhere)),
        long.end[1],
    ]);
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &lost),
        Err(RejectReason::WitnessNotRational)
    );
    cyls[1].records.push((
        at_x(0),
        crate::planes::CylRecord::Silent(crate::planes::Silence::Sectioned),
    ));
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &lost),
        Err(RejectReason::CylinderGateUndecided)
    );
    // A ruling of a cylinder across the class is no ruling the class can carry: the record that
    // put it there and the class's coefficients disagree, which no input should reach.
    let across = def(
        [q(3, 2), q(3, 2), z(0)],
        [z(0), z(0), z(1)],
        [z(1), z(0), z(0)],
        z(1),
    );
    let cyls = crate::tests::hand_stated_cyls(&[
        def(
            [q(3, 2), q(3, 2), z(0)],
            [z(0), z(0), z(1)],
            [z(1), z(0), z(0)],
            q(6, 5),
        ),
        across,
    ]);
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &ruling),
        Err(RejectReason::CylinderStagesDisagree),
        "a ruling across its class is two stages disagreeing"
    );
    // A tilted cylinder on this class: its ellipse is measured as a circle is, by its coefficients.
    let cyls = crate::tests::hand_stated_cyls(&[
        def(
            [q(3, 2), q(1, 2), z(0)],
            [z(0), z(1), z(1)],
            [z(1), z(0), z(0)],
            q(6, 5),
        ),
        ruling_def.clone(),
    ]);
    for merged in [Vec::new(), circle.merged.clone()] {
        let whole = merged.is_empty();
        assert_eq!(
            circle_crosses_ruling(&jd, &cyls, wc, &MergedCircle { cyl: 0, merged }, &ruling),
            Ok(true),
            "an ellipse through the ruling (no contribution: {whole})"
        );
    }
    // A circle of a cylinder whose axis runs along the class is no circle the class can carry:
    // there is no centre to measure from, and no width stopped the question.
    let cyls = crate::tests::hand_stated_cyls(&[
        def(
            [z(0), q(3, 2), z(1)],
            [z(1), z(0), z(0)],
            [z(0), z(0), z(1)],
            q(6, 5),
        ),
        ruling_def,
    ]);
    assert_eq!(
        circle_crosses_ruling(&jd, &cyls, wc, &circle, &ruling),
        Err(RejectReason::CylinderStagesDisagree),
        "a circle along its class is two stages disagreeing"
    );
}

/// A knife of `solid` whose two faces leave the plane toward `above`.
fn knife_of(
    solid: crate::planes::SolidSide,
    above: bool,
) -> Vec<(crate::planes::SolidSide, SegKind)> {
    vec![(solid, SegKind::Graze { body_above: above }); 2]
}

/// **A knife can part the material only where it can lie, and never under `Fuse`.** Its solid has
/// no face on the plane along it, so that solid's two bits in the label are equal; over every such
/// label, a one-solid knife can part the material under `Cut` (either solid's) and `Common`, and
/// under `Fuse` cannot — the one kept chamber beside a face keeps the wedge too. A knife two solids
/// graze at once is left whole. red: every label asked, the solid's two bits free → the label
/// `[1, 0, 0, 0]`, which [`knife_parts`]'s premise refuses (and which parts the material under
/// `Fuse`).
#[test]
fn a_knife_can_part_the_material_except_under_fuse() {
    use crate::planes::SolidSide::{A, B};
    for (solid, above) in [(A, true), (A, false), (B, true), (B, false)] {
        let m = knife_of(solid, above);
        assert!(!knife_can_part(BoolKind::Fuse, &m), "{solid:?} {above}");
        assert!(knife_can_part(BoolKind::Cut, &m), "{solid:?} {above}");
        assert!(knife_can_part(BoolKind::Common, &m), "{solid:?} {above}");
    }
    let mut two = knife_of(A, true);
    two.extend(knife_of(B, true));
    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
        assert!(!knife_can_part(kind, &two), "{kind:?}");
    }
}

/// A class split by hand: the skeleton is the squares named by `rings` (corners `4r..4r+4`), the
/// knives run between the named nodes. Only the ends and the contributions are read.
fn split_by_hand(rings: usize, knives: &[[usize; 2]]) -> ClassSplit {
    let node = |n: usize| NodeId::three_planes(Canon3::three([3 * n, 3 * n + 1, 3 * n + 2]));
    let piece = |[a, b]: [usize; 2], merged| Piece {
        on: OnCurve::Segment {
            wall: 0,
            end_h: [crate::combinatorics::EndPin::Class(0); 2],
            sense: None,
        },
        end: [node(a), node(b)],
        merged,
    };
    ClassSplit {
        pieces: (0..rings)
            .flat_map(|r| (0..4).map(move |i| [4 * r + i, 4 * r + (i + 1) % 4]))
            .map(|e| piece(e, Vec::new()))
            .collect(),
        circles: Vec::new(),
        cut_rims: Vec::new(),
        knives: knives
            .iter()
            .map(|&e| piece(e, knife_of(crate::planes::SolidSide::A, true)))
            .collect(),
    }
}

/// **A knife is an edge of the class's faces exactly where it lies on a cycle of the class's edges.**
/// A square `0-1-2-3` and a chain of two knives `0–9–2` across it: both are edges together, neither
/// alone (the other's end is free). A knife from the square to a second square `4-5-6-7` is the one
/// path between them and no edge; two such knives (`0–4`, `2–6`) close a cycle and are edges
/// together. A chain `0–4–6–2` running from the first square onto the second and back keeps all three
/// together, and its middle knife `4–6` alone on the second square. red: unioning the knives into
/// chains through the squares' corners and dropping a chain that rests on two → `[]` for the pair and
/// for the chain of three; cutting the chains at the corners → `[1]` for the chain of three.
#[test]
fn a_knife_is_an_edge_where_it_lies_on_a_cycle() {
    let chain = split_by_hand(1, &[[0, 9], [9, 2]]);
    assert_eq!(knives_as_edges(&chain, vec![0, 1]), vec![0, 1]);
    assert_eq!(knives_as_edges(&chain, vec![0]), Vec::<usize>::new());
    let bridge = split_by_hand(2, &[[0, 4]]);
    assert_eq!(knives_as_edges(&bridge, vec![0]), Vec::<usize>::new());
    let pair = split_by_hand(2, &[[0, 4], [2, 6]]);
    assert_eq!(knives_as_edges(&pair, vec![0, 1]), vec![0, 1]);
    assert_eq!(knives_as_edges(&pair, vec![0]), Vec::<usize>::new());
    let through = split_by_hand(2, &[[0, 4], [4, 6], [6, 2]]);
    assert_eq!(knives_as_edges(&through, vec![0, 1, 2]), vec![0, 1, 2]);
    assert_eq!(knives_as_edges(&through, vec![1]), vec![1]);
}

/// **The second walk carries the knives that part and can still be edges.** On the chain `0–9–2`
/// across a square, both knives part: the first walk stands. Only `0–9` parts: alone it ends at `9`
/// inside the face, so no knife is walked. red: the parting knives walked again without asking
/// whether they are edges → `Again([0])`, a dangling knife.
#[test]
fn a_parting_knife_left_with_a_free_end_is_not_walked_again() {
    let chain = split_by_hand(1, &[[0, 9], [9, 2]]);
    assert_eq!(rewalk(&chain, &[0, 1], &[true, true]), Rewalk::Kept);
    assert_eq!(rewalk(&chain, &[0, 1], &[true, false]), Rewalk::Plain);
    assert_eq!(rewalk(&chain, &[0, 1], &[false, false]), Rewalk::Plain);
    let two = split_by_hand(1, &[[0, 2], [1, 3]]);
    assert_eq!(
        rewalk(&two, &[0, 1], &[false, true]),
        Rewalk::Again(vec![1])
    );
}
