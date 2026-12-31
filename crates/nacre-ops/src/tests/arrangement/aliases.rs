//! The alias table's own bookkeeping.

use super::*;

/// **Joining two components whose roots are both keys is learning** — the fixed-point loop's
/// measure counts it although the table gains no key.
#[test]
fn joining_two_seated_components_is_learned_without_a_new_key() {
    let name = |k: usize| NodeId::three_planes(Canon3::three([0, 1, k]));
    let mut al = Aliases::default();
    al.union_point(&[], name(2), name(3)).expect("one cylinder");
    al.union_point(&[], name(4), name(5)).expect("one cylinder");
    let (keys, learned) = (al.point.len(), al.learned());
    al.union_point(&[], name(3), name(5)).expect("one cylinder");
    assert_eq!(
        al.point.len(),
        keys,
        "both roots were keys: no key is added"
    );
    assert_eq!(al.learned(), learned + 1, "the partition changed");
    assert!(al.one_point(name(2), name(4)));
    al.union_point(&[], name(2), name(5)).expect("one cylinder");
    assert_eq!(
        al.learned(),
        learned + 1,
        "one component already: nothing learned"
    );
}

/// **A line learnt in pieces is one line on every class** — two pencils that share two classes
/// are one line, so a class that heard of only one piece still names the line by its least
/// holder. A table kept per class answers `6` on class `16` and leaves `16` out of class `3`'s
/// family: the suite and census carry that shape (the line `{3, 6, 7, 16}`).
#[test]
fn a_line_learnt_in_pieces_is_one_line_on_every_class() {
    let mut lines = Lines::default();
    let learn = |lines: &mut Lines, held: &[usize]| lines.learn(held, 0, |_| true, |_, _, _| 1);
    assert!(learn(&mut lines, &[3, 6, 7]));
    assert!(learn(&mut lines, &[6, 7, 16]));
    assert!(!learn(&mut lines, &[3, 7, 16]), "already one line");
    for class in [3, 6, 7, 16] {
        let others: Vec<usize> = [3, 6, 7, 16].into_iter().filter(|&x| x != class).collect();
        for &w in &others {
            assert_eq!(lines.family(class, w), others, "class {class}, wall {w}");
            assert_eq!(lines.wall(class, w), others[0], "class {class}, wall {w}");
        }
    }
    assert_eq!(
        lines.wall(3, 9),
        9,
        "a line no pencil holds keeps its pair's name"
    );
    assert_eq!(lines.learnt().count(), 1);
}

/// **A component's representative is the same whichever came first, the union or the line.** Classes
/// `0`, `1`, `2` have no world statement, `3` has one; the line `{0, 1, 3}` is learnt, and a point
/// wears `Pierce{[0, 1]}` (on the line) and `Pierce{[0, 2]}` (not). Every pair of the line places
/// its names by intervals alike, so the line is named by its least pair by number, `[0, 1]`, and a
/// restated name is never greater than the name it restates. A line named by its one named class
/// first, `[0, 3]`, would make the representative `Pierce{[0, 1]}` restated (union first) or
/// `Pierce{[0, 2]}` (line first).
#[test]
fn the_representative_does_not_depend_on_what_was_learnt_first() {
    use crate::combinatorics::QuadRoot::Lo;
    let named = |c: usize| c == 3;
    let (on_line, off_line) = (NodeId::pierce(0, 1, 0, Lo), NodeId::pierce(0, 2, 0, Lo));
    let table = |union_first: bool| {
        let mut al = Aliases {
            nameless: (0..4).map(|c| !named(c)).collect(),
            ..Aliases::default()
        };
        if union_first {
            al.union_point(&[], on_line, off_line)
                .expect("one cylinder");
        }
        al.learn_line_by(&[], &[0, 1, 3], 2, named, |_, _, _| 1);
        if !union_first {
            al.union_point(&[], on_line, off_line)
                .expect("one cylinder");
        }
        al.canon_point(off_line)
    };
    assert_eq!(table(true), table(false));
    assert_eq!(table(true), on_line, "the line's name is its least pair");
}

/// **A line with two named classes is named by them**, and a class calls the line by its least
/// partner in the same order: a named class by a named partner where there is one.
#[test]
fn a_line_is_named_by_its_least_pair_and_walls_follow() {
    let mut lines = Lines::default();
    // `0` has no world statement; `1` and `2` do.
    assert!(lines.learn(&[0, 1, 2], 9, |c| c != 0, |_, _, _| 1));
    let line = lines.line(0, 1).expect("learnt");
    assert_eq!(line.name(), [1, 2]);
    assert_eq!(
        lines.wall(1, 0),
        2,
        "a named class calls it by its named partner"
    );
    assert_eq!(lines.wall(2, 0), 1);
    assert_eq!(
        lines.wall(0, 2),
        1,
        "a class without one by its least partner"
    );
}

/// A table of shared points that says, row by row, the cylinders each is on.
fn rows(on: &[&[usize]]) -> Vec<SharedPoint> {
    let row = |on: &&[usize]| SharedPoint {
        at: [0; 3].map(|v| nacre_exact::NumDef::from(nacre_exact::Rat::from_int(v))),
        on: on.to_vec(),
        planes: Vec::new(),
    };
    on.iter().map(row).collect()
}

/// **One component stands on one cylinder, or goes by a shared point's name** — a union whose two
/// components stand on two cylinders no row says together is the one union the table refuses
/// ([`Aliases::join_points`]): not made and not learnt, whichever name of a component is handed in, and
/// a table absorbing another's knowledge that would make it raises `CylinderPairContact`. A row says
/// every cylinder its point is on, two or more.
#[test]
fn a_component_on_two_cylinders_goes_by_a_shared_points_name() {
    let three = |k: usize| NodeId::three_planes(Canon3::three([0, 1, k]));
    let on = |cyl: usize| NodeId::pierce(0, 1, cyl, crate::combinatorics::QuadRoot::Lo);
    let points = rows(&[&[0, 1], &[0, 1], &[0, 2], &[0, 1, 3]]);
    let mut al = Aliases::default();
    al.union_point(&points, three(2), on(0))
        .expect("one cylinder");
    let learned = al.learned();
    assert_eq!(al.union_point(&points, three(2), on(1)), Err(TwoCylinders));
    assert_eq!(al.learned(), learned, "a refused union is not learnt");
    assert!(!al.one_point(on(0), on(1)));
    for (row, holds) in [(0, vec![0, 1]), (3, vec![0, 1, 3])] {
        // The row's name joins each of its cylinders, and the component goes by it.
        let name = NodeId::pair_point(row);
        let mut all = al.clone();
        for &c in &holds {
            all.union_point(&points, on(c), name)
                .expect("one of its own");
        }
        assert!(all.one_point(three(2), on(1)));
        assert_eq!(all.canon_point(three(2)), name);
        // No other cylinder, and no second row.
        for other in [on(2), NodeId::pair_point(1), NodeId::pair_point(2)] {
            assert_eq!(all.union_point(&points, on(1), other), Err(TwoCylinders));
            assert_eq!(all.union_point(&points, other, three(2)), Err(TwoCylinders));
        }
    }
    // Another table put a corner of the same point on cylinder 1.
    let mut other = Aliases::default();
    let own = |t: &mut Aliases, a, b| t.union_point(&points, a, b).expect("one cylinder");
    own(&mut other, three(3), on(1));
    own(&mut other, three(3), three(2));
    let planes: Vec<WorkingPlane> = Vec::new();
    let jd = crate::planes::test_judge(&planes).stating(&points);
    assert_eq!(
        al.clone().absorb(&jd, &other),
        Err(RejectReason::CylinderPairContact)
    );
    // The same knowledge on one cylinder is absorbed.
    let mut same = Aliases::default();
    own(&mut same, three(3), three(2));
    assert_eq!(al.absorb(&jd, &same), Ok(()));
    assert!(al.one_point(three(3), on(0)));
}

/// **What a table absorbs does not hang on the order it reads the other's unions in**: one that is
/// refused alone, two names on two cylinders, stands once the point's own name has come in. Each table
/// hashes by its own keys, so the runs read in different orders.
#[test]
fn a_union_waits_for_the_name_of_both_cylinders() {
    let three = |k: usize| NodeId::three_planes(Canon3::three([0, 1, k]));
    let on = |cyl: usize| NodeId::pierce(0, 1, cyl, crate::combinatorics::QuadRoot::Lo);
    let pair = NodeId::pair_point(0);
    let points = rows(&[&[0, 1]]);
    let planes: Vec<WorkingPlane> = Vec::new();
    let jd = crate::planes::test_judge(&planes).stating(&points);
    let join = |t: &mut Aliases, a, b| t.union_point(&points, a, b).expect("one point");
    for _ in 0..32 {
        let mut al = Aliases::default();
        join(&mut al, three(2), on(0));
        let mut other = Aliases::default();
        join(&mut other, three(2), on(1));
        join(&mut other, on(1), pair);
        join(&mut other, pair, on(0));
        assert_eq!(al.absorb(&jd, &other), Ok(()));
        assert_eq!(al.canon_point(three(2)), pair);
    }
}
