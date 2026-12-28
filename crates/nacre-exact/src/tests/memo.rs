use super::*;
use crate::cylinder_pair::{Frame, plane_cylinder_pair};
use crate::quad::plane_plane_cylinder;
use crate::{CylinderRat, NumDef, Orient, Rat};

type Table = RefCell<Memo<usize, usize>>;

/// How many questions `ask` had solved, on a thread with nothing remembered.
fn solved_by(ask: impl FnOnce() + Send) -> usize {
    std::thread::scope(|s| {
        let asked = s.spawn(|| {
            ask();
            SOLVED.get()
        });
        asked.join().expect("the questions are answered")
    })
}

#[test]
fn a_question_is_solved_once_while_it_is_remembered() {
    thread_local!(static T: Table = RefCell::default());
    let ask = |k: usize| assert_eq!(recall(&T, k, |k| k * 3), k * 3);
    assert_eq!(solved_by(|| (0..5).for_each(|_| ask(7))), 1);
    // One asked for all along outlives any number of generations; the rest go.
    let rounds = 5 * GENERATION;
    let solved = solved_by(|| {
        for k in 1..=rounds {
            ask(k);
            ask(0);
            T.with_borrow(|t| assert!(t.young.len().max(t.old.len()) <= GENERATION));
        }
        T.with_borrow(|t| assert!(!t.old.is_empty()));
    });
    assert_eq!(solved, rounds + 1);
    // Old answers that are asked for fill the young generation as new ones do: with both full, the
    // old one is asked for whole.
    solved_by(|| {
        for k in (0..2 * GENERATION).chain(0..GENERATION) {
            ask(k);
            T.with_borrow(|t| assert!(t.young.len().max(t.old.len()) <= GENERATION));
        }
    });
}

/// Each question the crate remembers, asked twice of inputs built anew each time.
#[test]
fn a_question_spelled_again_is_not_solved_again() {
    let int = |v: i128| Rat::from_int(v);
    let root = |v: i128| NumDef::from(int(v)).sqrt().expect("not negative");
    let cylinder = |dir: [i128; 3], r| {
        let origin = [0, 0, 0].map(int);
        let seam = if dir[0] == 0 { [1, 0, 0] } else { [0, 1, 0] };
        CylinderRat::new(origin, dir.map(int), seam.map(int), int(r).into()).expect("a cylinder")
    };
    let asks: [(&str, &(dyn Fn() + Sync)); 5] = [
        ("sign", &|| {
            assert_eq!(root(2).sub(&root(3)).sign(), Orient::Negative);
        }),
        ("real_roots", &|| {
            let coeffs = [-1, -3, 0, 1].map(|c| NumDef::from(int(c)));
            assert_eq!(NumDef::real_roots(&coeffs).len(), 3);
        }),
        ("plane_plane_cylinder", &|| {
            let c = cylinder([0, 0, 1], 5);
            let (p, q) = ([0, 0, 1, 0].map(int), [1, 0, 0, -1].map(int));
            assert!(plane_plane_cylinder(&p, &q, &c.origin(), &c.dir(), c.r2()).is_some());
        }),
        ("ruling_of", &|| {
            let at = [root(2), root(3), NumDef::from(int(1))];
            let _ = Frame::new(&cylinder([0, 0, 1], 5)).ruling_of(&at);
        }),
        ("plane_cylinder_pair", &|| {
            let (a, b) = (cylinder([0, 0, 1], 5), cylinder([1, 0, 0], 4));
            let _ = plane_cylinder_pair(&[0, 1, 0, -1].map(int), &a, &b);
        }),
    ];
    for (name, ask) in asks {
        let once = solved_by(ask);
        assert!(once > 0, "{name}");
        let twice = solved_by(|| {
            ask();
            ask();
        });
        assert_eq!(twice, once, "{name}");
    }
}

/// A value a thread drops after its tables may still ask.
#[test]
fn a_question_asked_while_the_thread_ends_is_answered() {
    use std::sync::Mutex;
    static ASKED: Mutex<Option<(bool, usize)>> = Mutex::new(None);
    thread_local!(static T: Table = RefCell::default());
    struct Asks;
    impl Drop for Asks {
        fn drop(&mut self) {
            let gone = T.try_with(|_| ()).is_err();
            *ASKED.lock().expect("one thread asks") = Some((gone, recall(&T, 7, |k| k * 3)));
        }
    }
    thread_local!(static LAST: Asks = const { Asks });
    let asks = std::thread::spawn(|| {
        LAST.with(|_| {});
        recall(&T, 1, |k| k * 3)
    });
    assert_eq!(asks.join().expect("the thread ends"), 3);
    let asked = *ASKED.lock().expect("no thread asks now");
    // The premise first: the table was gone.
    assert_eq!(asked, Some((true, 21)));
}
