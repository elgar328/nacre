//! A circle's centre on a class: why it could not be formed, and the name every reader gives
//! each cause.

use super::*;

/// **A cuboid's classes and a cylinder whose axis runs along one of them** — the input every
/// reader of [`combinatorics::circle_centre_rat`] that refuses is asked about below. The cylinder
/// stands on `z` about `(0, 10)`, radius 1, so its axis lies in the `x`-normal walls: those classes
/// carry no circle of it, and a circle handed in on one is two stages disagreeing. No boolean the
/// kernel builds hands one in. The wall `y = 10` and the floor `z = 0` meet its rim at
/// `(±1, 10, 0)`, a pierce pair with rational roots.
///
/// Returns the table, `[wall, side, floor]` — an `x`-normal wall, `y = 10`, `z = 0` — and the
/// cylinder.
fn a_cylinder_along_a_wall() -> (Vec<WorkingPlane>, [usize; 3], nacre_topo::CylinderRat) {
    let q = nacre_exact::Rat::from_int;
    let zero = q(0);
    let mut m = Model::new();
    let s = crate::fixtures::cuboid(&mut m, [-10.0, -10.0, 0.0], [10.0, 10.0, 5.0]);
    let faces_tab = collect_planes::<nacre_exact::Rat>(&m, s).unwrap();
    let canon = plane_classes(&crate::planes::test_judge(&faces_tab));
    let (planes, _plane_ix, _cyls) = dense_planes(&faces_tab, &canon);
    let classes = {
        let jd = crate::planes::test_judge(&planes);
        let class = |pick: &dyn Fn(&[nacre_exact::Rat; 4]) -> bool| {
            (0..planes.len())
                .find(|&c| jd.world_rat(c).is_some_and(|k| pick(&k)))
                .expect("the cuboid has it")
        };
        [
            class(&|k| k[1] == zero && k[2] == zero),
            class(&|k| {
                k[0] == zero
                    && k[2] == zero
                    && k[1].checked_mul(q(10)).and_then(|v| v.checked_add(k[3])) == Some(zero)
            }),
            class(&|k| k[0] == zero && k[1] == zero && k[3] == zero),
        ]
    };
    let along = nacre_topo::CylinderRat::new(
        [zero, q(10), zero],
        [zero, zero, q(1)],
        [q(1), zero, zero],
        nacre_exact::BigRat::from(q(1)),
    )
    .expect("a statable cylinder");
    (planes, classes, along)
}

/// **A box turned 37° about `z`, and one of its walls** — a class that states no world image
/// (`WorldFail::Unstated`), asserted here so the fixture cannot drift. Returns the table and the
/// wall.
fn a_turned_wall() -> (Vec<WorkingPlane>, usize) {
    let q = nacre_exact::Rat::from_int;
    let mut m = Model::new();
    let b = crate::fixtures::cuboid(&mut m, [-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]);
    let b = transform(
        &mut m,
        b,
        &nacre_exact::Isometry::rotation(nacre_exact::Rotation {
            axis: Axis::Z,
            pivot: [q(0); 3],
            angle: nacre_exact::Angle::from_deg(q(37)).expect("an angle"),
        }),
    )
    .expect("the box turns");
    let rows = collect_planes::<nacre_exact::Rat>(&m, b).unwrap();
    let canon = plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = dense_planes(&rows, &canon);
    let turned = {
        let jd = crate::planes::test_judge(&planes);
        let turned = (0..planes.len())
            .find(|&c| jd.world_rat(c).is_none())
            .expect("a turned wall");
        assert_eq!(
            jd.planes[turned].world_absent_cause(),
            nacre_topo::WorldFail::Unstated,
            "premise: the turned wall states no world image"
        );
        turned
    };
    (planes, turned)
}

/// **A circle on a class with no world statement is the gate's undecidedness**, to the disk
/// nesting, the witness supply and an arc's direction alike: its centre cannot be formed, and what
/// stopped it is geometry, not width. The arc's end carries the class in its name, so its meet
/// fails too, and the name is the class's only if the centre is asked first.
#[test]
fn a_circle_on_a_class_with_no_world_statement_is_the_gates_undecidedness() {
    let (planes, turned) = a_turned_wall();
    let jd = crate::planes::test_judge(&planes);
    let (_, _, disk) = a_cylinder_along_a_wall();
    let zero = nacre_exact::Rat::from_int(0);
    let floor = (0..planes.len())
        .find(|&c| {
            jd.world_rat(c)
                .is_some_and(|k| k[0] == zero && k[1] == zero && k[3] == zero)
        })
        .expect("premise: the turn leaves `z = 0` stated");
    let lo = NodeId::pierce(turned, floor, 0, combinatorics::QuadRoot::Lo);
    let hi = NodeId::pierce(turned, floor, 0, combinatorics::QuadRoot::Hi);
    assert!(
        combinatorics::pierce_meet(&jd, 0, &disk, lo)
            .and_then(combinatorics::PiercePoint::into_exact)
            .is_none(),
        "premise: the arc's end does not form, so the order of the questions names the refusal"
    );
    let edge = combinatorics::RingEdge {
        node: lo,
        to: hi,
        carrier: combinatorics::Carrier::Arc(Box::new(combinatorics::ArcCarrier {
            cyl: 0,
            def: disk.clone(),
            plane: turned,
            ccw: true,
        })),
        from_h: combinatorics::EndPin::Cylinder,
        to_h: combinatorics::EndPin::Cylinder,
    };
    assert_eq!(
        [
            refused_as(crate::nesting::disk_in_disk(&jd, turned, &disk, &disk)),
            refused_as(crate::nesting::cell_inside(
                &jd,
                NO_CYLS,
                turned,
                crate::nesting::Cell::Disk(&disk),
                crate::nesting::Cell::Disk(&disk),
            )),
            refused_as(combinatorics::dir_at(&jd, NO_CYLS, turned, &edge, lo)),
        ],
        [crate::RejectReason::CylinderGateUndecided; 3]
    );
}

/// **A circle's centre on a class says why it could not be formed, and each cause has one name.**
/// A class its cylinder's axis runs along carries no circle of it (`Along`); a meet past `i128` is
/// width — the floor `z = 0` and an axis `(2⁶⁴, 0, 1)` from `(1/(2⁶⁴+1), 0, −1)`, whose `x` at
/// `t = 1` needs a numerator past `2¹²⁷`; and a wall turned 37° about `z` states no world image
/// (`Unstated`).
#[test]
fn a_circles_centre_says_why_it_could_not_be_formed() {
    use crate::RejectReason as R;
    use combinatorics::{CentreFail, Said};
    let q = nacre_exact::Rat::from_int;
    let zero = q(0);
    let (planes, [wall, _, floor], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    assert_eq!(
        combinatorics::circle_centre_rat(&jd, wall, &along),
        Err(CentreFail::Along)
    );
    let wide = 1i128 << 64;
    let steep = nacre_topo::CylinderRat::new(
        [
            nacre_exact::Rat::new(1, wide + 1).expect("a narrow origin"),
            zero,
            q(-1),
        ],
        [q(wide), zero, q(1)],
        [zero, q(1), zero],
        nacre_exact::BigRat::from(q(1)),
    )
    .expect("a statable cylinder");
    assert_eq!(
        combinatorics::circle_centre_rat(&jd, floor, &steep),
        Err(CentreFail::Width)
    );

    let (turned_planes, turned) = a_turned_wall();
    let tj = crate::planes::test_judge(&turned_planes);
    assert_eq!(
        combinatorics::circle_centre_rat(&tj, turned, &along),
        Err(CentreFail::Unstated)
    );

    let causes = [CentreFail::Along, CentreFail::Unstated, CentreFail::Width];
    assert_eq!(
        causes.map(CentreFail::said),
        [
            Err(R::CylinderStagesDisagree),
            Ok(Said::Silent),
            Ok(Said::Unformed)
        ]
    );
    assert_eq!(
        causes.map(CentreFail::reason),
        [
            R::CylinderStagesDisagree,
            R::CylinderGateUndecided,
            R::WitnessNotRational
        ]
    );
}

/// The name a refusal carries; anything else is the test's failure.
fn refused_as<T: std::fmt::Debug>(r: Result<T, BoolError>) -> crate::RejectReason {
    match r {
        Err(BoolError::Rejected { reason, .. }) => reason,
        other => panic!("not a refusal: {other:?}"),
    }
}

/// **Two disks on a class one cylinder's axis runs along are refused as two stages disagreeing** —
/// whichever operand that cylinder is. The class carries no circle of it, so no width stopped the
/// question.
#[test]
fn a_disk_along_its_class_is_two_stages_disagreeing_to_the_disk_nesting() {
    let (planes, [wall, ..], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    let q = nacre_exact::Rat::from_int;
    let across = nacre_topo::CylinderRat::new(
        [q(0); 3],
        [q(1), q(0), q(0)],
        [q(0), q(0), q(1)],
        nacre_exact::BigRat::from(q(4)),
    )
    .expect("a cylinder across the wall");
    for (a, b) in [(&along, &across), (&across, &along)] {
        assert_eq!(
            refused_as(crate::nesting::disk_in_disk(&jd, wall, a, b)),
            crate::RejectReason::CylinderStagesDisagree
        );
    }
}

/// **A disk on a class its cylinder's axis runs along is refused by the witness supply as two
/// stages disagreeing** — its centre is the disk's own witness, and the class has no circle to
/// centre.
#[test]
fn a_disk_along_its_class_is_two_stages_disagreeing_to_the_witness_supply() {
    let (planes, [wall, ..], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    assert_eq!(
        refused_as(crate::nesting::cell_inside(
            &jd,
            NO_CYLS,
            wall,
            crate::nesting::Cell::Disk(&along),
            crate::nesting::Cell::Disk(&along),
        )),
        crate::RejectReason::CylinderStagesDisagree
    );
}

/// **A ring that is one whole circle, on a class its cylinder's axis runs along, is refused by the
/// witness supply as two stages disagreeing.** Two arcs of the cylinder, pierce point to pierce
/// point, with the cylinder out of the table: no name and no coordinate answers first, so the
/// circle's centre is asked.
#[test]
fn a_ring_circle_along_its_class_is_two_stages_disagreeing_to_the_witness_supply() {
    let (planes, [wall, side, floor], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    let lo = NodeId::pierce(side, floor, 0, combinatorics::QuadRoot::Lo);
    let hi = NodeId::pierce(side, floor, 0, combinatorics::QuadRoot::Hi);
    let arc = |node, to| combinatorics::RingEdge {
        node,
        to,
        carrier: combinatorics::Carrier::Arc(Box::new(combinatorics::ArcCarrier {
            cyl: 0,
            def: along.clone(),
            plane: wall,
            ccw: true,
        })),
        from_h: combinatorics::EndPin::Cylinder,
        to_h: combinatorics::EndPin::Cylinder,
    };
    let ring = [arc(lo, hi), arc(hi, lo)];
    assert_eq!(
        refused_as(crate::nesting::cell_inside(
            &jd,
            NO_CYLS,
            wall,
            crate::nesting::Cell::Ring(&ring),
            crate::nesting::Cell::Disk(&along),
        )),
        crate::RejectReason::CylinderStagesDisagree
    );
}

/// **An arc on a class its cylinder's axis runs along has no direction, and is refused as two
/// stages disagreeing.** The arc's ends carry the wall in their names, as an arc's ends do, and
/// the line the wall and the floor cut misses the cylinder — the end does not form either, so the
/// name is the class's only if the centre is asked first.
#[test]
fn an_arc_along_its_class_is_two_stages_disagreeing_to_its_direction() {
    let (planes, [wall, _, floor], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    let lo = NodeId::pierce(wall, floor, 0, combinatorics::QuadRoot::Lo);
    let hi = NodeId::pierce(wall, floor, 0, combinatorics::QuadRoot::Hi);
    assert!(
        combinatorics::pierce_meet(&jd, 0, &along, lo)
            .and_then(combinatorics::PiercePoint::into_exact)
            .is_none(),
        "premise: the arc's end does not form, so the order of the questions names the refusal"
    );
    let edge = combinatorics::RingEdge {
        node: lo,
        to: hi,
        carrier: combinatorics::Carrier::Arc(Box::new(combinatorics::ArcCarrier {
            cyl: 0,
            def: along.clone(),
            plane: wall,
            ccw: true,
        })),
        from_h: combinatorics::EndPin::Cylinder,
        to_h: combinatorics::EndPin::Cylinder,
    };
    assert_eq!(
        refused_as(combinatorics::dir_at(&jd, NO_CYLS, wall, &edge, lo)),
        crate::RejectReason::CylinderStagesDisagree
    );
}

/// **A cap disk on a class its cylinder's axis runs along is refused by the coordinate probes as
/// two stages disagreeing**, where its centre would otherwise be passed over as a probe that
/// could not be formed.
#[test]
fn a_cap_disk_along_its_class_is_two_stages_disagreeing_to_the_coordinate_probes() {
    let (planes, [wall, ..], along) = a_cylinder_along_a_wall();
    let jd = crate::planes::test_judge(&planes);
    let disk = combinatorics::CompFace {
        surf: combinatorics::CompSurf::Plane(wall),
        outer: combinatorics::BoundEdges::Circle(Box::new(along)),
        inner: Vec::new(),
    };
    assert_eq!(
        refused_as(combinatorics::coord_probes(&jd, NO_CYLS, &[disk]).map(|p| p.len())),
        crate::RejectReason::CylinderStagesDisagree
    );
}
