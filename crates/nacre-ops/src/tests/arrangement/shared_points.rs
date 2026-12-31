//! **A point on the surfaces of two cylinders has one name**, whether or not a face of either is there
//! ([`pair_contact::state_pair_points`]): a corner of one solid on the other's cylinder past its faces,
//! a line two cylinders share past the end of one, a point of three. The order of the operands decides
//! nothing.

use super::crossing_chart::{Body, Prim, V, X, Y, Z};
use super::second_operation::{along, said, with};
use super::*;

/// The seven-wide block on the low side of `(3, 4, 3/2)` in the coordinates whose bit of `low` is set,
/// and on the high side in the rest.
fn block(low: usize) -> Prim {
    let at: V = [3.0, 4.0, 1.5];
    let from = [0, 1, 2].map(|i| at[i] - if low >> i & 1 == 1 { 7.0 } else { 0.0 });
    Prim::Box(from, from.map(|x| x + 7.0))
}

/// The rod along axis `k` whose surface goes through `(3, 4, 3/2)`, from `lo` to `hi` along it.
fn rod(k: usize, [lo, hi]: [f64; 2]) -> Prim {
    match k {
        0 => along(Z, [0.0, 0.0, lo], 5.0, hi - lo),
        1 => along(X, [lo, 2.0, 0.0], 2.5, hi - lo),
        _ => along(Y, [1.0, lo, 1.5], 2.0, hi - lo),
    }
}

/// **Every operation answers, in both orders alike, at the volumes stated** ([`said`]).
#[test]
fn a_point_on_two_cylinders_has_one_name_in_either_order() {
    use BoolKind::{Common, Cut, Fuse};
    let one = |p| Body(p, Vec::new());
    let (whole, past, short) = ([-9.0, 9.0], [6.0, 9.0], [-9.0, -3.0]);
    let rows = [
        // The rod's surface goes through the corner `(3, 4, -3/2)`, its side on the shaft's faces.
        (
            "a slice of a shaft on a block",
            with(
                along(Z, [0.0, 0.0, -20.0], 5.0, 40.0),
                &[
                    (Common, Prim::Box([0.0, 4.0, 1.5], [6.0, 24.0, 21.5])),
                    (Fuse, Prim::Box([0.0, 4.0, -1.5], [6.0, 24.0, 4.5])),
                    (Cut, Prim::Box([3.0, 0.0, 1.5], [7.0, 4.0, 21.5])),
                ],
            ),
            one(along(X, [3.0, 2.0, 0.0], 2.5, 6.0)),
            "1111",
        ),
        (
            "a corner a second rod runs past",
            with(block(5), &[(Fuse, rod(0, whole))]),
            one(rod(1, past)),
            "2110",
        ),
        (
            "a line of two rods past one's end",
            with(block(6), &[(Fuse, rod(1, [3.0, 9.0]))]),
            one(rod(2, short)),
            "2110",
        ),
        (
            "a corner on a line of two rods",
            with(block(3), &[(Cut, rod(0, [4.0, 9.0]))]),
            one(along(Z, [6.0, 0.0, -9.0], 5.0, 18.0)),
            "1111",
        ),
        (
            "a corner on three rods",
            with(block(2), &[(Cut, rod(0, [1.5, 9.0]))]),
            with(
                block(7),
                &[(Fuse, rod(1, short)), (Fuse, rod(2, [4.0, 9.0]))],
            ),
            "2110",
        ),
        (
            "a corner on two rods and a third that ends short of it",
            with(block(5), &[(Cut, rod(0, whole))]),
            with(block(3), &[(Fuse, rod(1, whole)), (Fuse, rod(2, short))]),
            "1112",
        ),
    ];
    for (name, a, b, want) in &rows {
        assert_eq!(said(name, a, b, None), *want, "{name}");
    }
}

/// **A corner on a line two cylinders share is on the line's plane pairs by the class that cuts it**
/// ([`combinatorics::pin_for`]): neither cylinder pierces a line of its own, so the row of the point
/// has no pierce name there, and every pair of its planes still knows the point is on its line. The
/// name says the planes of its row, as every other name does.
#[test]
fn a_shared_point_is_on_a_line_that_runs_along_its_cylinders() {
    let mut m = Model::new();
    let a = with(block(3), &[(BoolKind::Cut, rod(0, [4.0, 9.0]))]).build(&mut m);
    let b = with(along(Z, [6.0, 0.0, -9.0], 5.0, 18.0), &[]).build(&mut m);
    let setup = plane_index_setup(&m, a, b).expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let mut along_both = 0;
    for (p, point) in setup.points.iter().enumerate() {
        let n = combinatorics::NodeId::pair_point(p);
        assert_eq!(combinatorics::name_planes(&jd, n), point.planes);
        for (i, &a) in point.planes.iter().enumerate() {
            assert!(n.holds_plane(&jd, a), "{point:?} on {a}");
            for &b in &point.planes[i + 1..] {
                let mut points = std::collections::HashMap::new();
                let on = combinatorics::pierce_on_line(&jd, &setup.cyls, &mut points, n, a, b);
                assert_eq!(on, Some(true), "{point:?} on {a} ∩ {b}");
                along_both +=
                    usize::from(combinatorics::pair_point_on_line(&jd, n, a, b).is_none());
            }
        }
    }
    assert!(along_both > 0, "a line along both cylinders");
}
