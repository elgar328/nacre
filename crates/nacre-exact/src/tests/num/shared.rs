//! Gates for the table of nodes: what is stated twice is one node, whoever stated the parts; a
//! digest never makes two statements one; and the table holds nothing that is not in use.

use super::shared::{FEWEST, emptied, gone, places};
use super::*;

fn int(v: i128) -> NumDef {
    NumDef::from(Rat::from_int(v))
}

fn one_node(a: &NumDef, b: &NumDef) -> bool {
    Arc::ptr_eq(&a.0, &b.0)
}

/// A statement with every operation in it.
fn every_operation() -> NumDef {
    let angle = Angle::from_deg(Rat::new(123, 10).expect("a rational")).expect("in range");
    let (cos, sin) = NumDef::cos_sin(angle).expect("a decimal angle");
    let root = int(3).add(&cos).sqrt().expect("positive");
    let cubic = [sin.neg(), root.clone(), int(0), int(1)];
    let of_cubic = NumDef::root_of(&cubic, 0).expect("a cubic has a real root");
    (of_cubic.sub(&root).mul(&sin).div(&cos)).expect("cos 12.3° is not zero")
}

#[test]
fn a_statement_made_again_is_the_same_node() {
    let a = every_operation();
    assert!(one_node(&a, &every_operation()));
    // Parts another thread stated are other nodes of the same statements.
    let (two, parts) = std::thread::spawn(|| (int(2), every_operation()))
        .join()
        .expect("a statement");
    assert!(!one_node(&parts, &a) && parts.same_statement(&a));
    assert!(one_node(&parts.mul(&two), &a.mul(&int(2))));
    // A root is the root of its index.
    let cubic = [1, -3, 0, 1].map(int);
    let roots = [0, 1, 2].map(|j| NumDef::root_of(&cubic, j).expect("three real roots"));
    assert!(!one_node(&roots[0], &roots[1]) && !one_node(&roots[1], &roots[2]));
}

/// Two rationals with one digest: each reads as itself, whichever was stated last.
#[test]
fn one_digest_does_not_make_one_node() {
    let seven_fifths = || NumDef::from(Rat::new(7, 5).expect("a rational"));
    let tiny = || NumDef::from(Rat::new(8, 6_418_694_690_036_614_001).expect("a rational"));
    let (a, b) = (seven_fifths(), tiny());
    assert_eq!(a.0.digest, b.0.digest, "the pair no longer shares a digest");
    for (a, b) in [(&a, &b), (&seven_fifths(), &tiny())] {
        assert!(!a.same_statement(b));
        assert_eq!(a.cmp_value(b), core::cmp::Ordering::Greater);
    }
    // Under an operation too, where the operands' digests are all there is to tell them by.
    let root = |x: NumDef| x.sqrt().expect("positive");
    let (ra, rb) = (root(a), root(b));
    assert_eq!(ra.0.digest, rb.0.digest);
    assert_eq!(ra.cmp_value(&rb), core::cmp::Ordering::Greater);
    // Two roots of one polynomial are given one digest, and told by which they are; so are two
    // polynomials, one the other's beginning.
    let root_of = |coeffs: &[i128], index| {
        let coeffs: Vec<NumDef> = coeffs.iter().map(|&c| int(c)).collect();
        NumDef::root_of(&coeffs, index).expect("a root")
    };
    let first = root_of(&[1, -3, 0, 1], 0);
    for other in [root_of(&[1, -3, 0, 1], 2), root_of(&[1, -3, 0, 1, 1], 0)] {
        let Node::Root { coeffs, index, at } = &other.0.node else {
            panic!("a root");
        };
        let same = Held {
            digest: first.0.digest,
            ..Held::of(Node::Root {
                coeffs: coeffs.clone(),
                index: *index,
                at: at.clone(),
            })
        };
        assert!(!first.same_statement(&NumDef(Arc::new(same))));
    }
}

/// A table that is full of the dead is swept, and a statement still held is found after it.
#[test]
fn the_dead_make_room_and_the_living_stay() {
    std::thread::spawn(|| {
        let kept = every_operation();
        let mut most = 0;
        // Each is thirty operations deep: held by its parents, a node would go a layer a sweep.
        for k in 1..=(4 * FEWEST / 30) as i128 {
            let mut x = Rat::new(k, 1_000_003)
                .map(NumDef::from)
                .expect("a rational");
            for _ in 0..30 {
                x = x.add(&kept);
                most = most.max(places());
            }
        }
        assert_eq!(
            most, FEWEST,
            "swept at the threshold, and never let past it"
        );
        assert!(one_node(&kept, &every_operation()));
        // Room made for many at once is given back when they are gone.
        let apart = |k: usize| NumDef::from(Rat::new(k as i128, 1_000_033).expect("a rational"));
        drop((1..=5 * FEWEST).map(apart).collect::<Vec<_>>());
        assert!(places() >= 5 * FEWEST);
        (1..=9 * FEWEST).for_each(|k| drop(apart(k)));
        let room = emptied();
        assert!(room < 3 * FEWEST, "{room}");
    })
    .join()
    .expect("the table holds");
}

/// A value a thread drops after its table may still state a number.
#[test]
fn a_statement_made_while_the_thread_ends_is_one() {
    use std::sync::Mutex;
    static MADE: Mutex<Option<(bool, NumDef)>> = Mutex::new(None);
    struct States;
    impl Drop for States {
        fn drop(&mut self) {
            *MADE.lock().expect("one thread states") = Some((gone(), every_operation()));
        }
    }
    thread_local!(static LAST: States = const { States });
    let ends = std::thread::spawn(|| {
        LAST.with(|_| {});
        drop(int(7));
    });
    ends.join().expect("the thread ends");
    let made = MADE.lock().expect("no thread states now").take();
    let (gone, made) = made.expect("it was stated");
    // The premise first: the table was gone.
    assert!(gone && made.same_statement(&every_operation()));
}
