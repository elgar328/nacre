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

/// **The door tells a three-plane name from a pierce, and `Ord` places them deterministically.**
///
/// The order itself is a *choice* — derived `Ord` puts every `ThreePlane` before every `Pierce`, so
/// "the smallest name wins" gains a systematic lean toward three-plane names at the six rules that
/// read it. It is written down here rather than left to be discovered.
#[test]
fn a_three_plane_name_and_a_pierce_are_told_apart_and_ordered() {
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
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b)
        .expect("the gate passes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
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

/// **A wall walked the other way is the other way on its carrier**: an arc's turn, a ruling's rise and
/// the run of a piece of two cylinders' curve. Which carrier it is stays.
#[test]
fn a_wall_reversed_runs_its_carrier_the_other_way() {
    let name = crate::planes::PieceName::new([1, 4], 2, None);
    let piece = |forward| Wall::Piece { name, forward };
    let arc = |ccw| Wall::Arc {
        cyl: 1,
        ccw,
        plane: 3,
    };
    let ruling = |up| Wall::Ruling {
        cyl: 1,
        side: 0,
        up,
        plane: 3,
    };
    for way in [false, true] {
        assert_eq!(piece(way).reversed(), piece(!way));
        assert_eq!(arc(way).reversed(), arc(!way));
        assert_eq!(ruling(way).reversed(), ruling(!way));
    }
    assert_eq!(Wall::Plane(3).reversed(), Wall::Plane(3));
}
