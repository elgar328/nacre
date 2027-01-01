//! **A boolean commutes with a turn no rational states** — the two operands moved by one turn, each
//! spelled its own way, answer what the unmoved ones do.

use super::crossing_chart::Body;
use super::second_operation::{bodies, tools};
use super::shared_points::three_rods;
use super::*;
use crate::tests::commuting_oracle::{answers_agree, oracle_families};
use crate::tests::oblique_cut_rod::{prism, rod};
use crate::tests::{Build, answer};
use nacre_exact::{Angle, Isometry, NumDef, Rat, Rotation};
use nacre_geom::Curve;

/// Turns about lines through one point, in tenths of a degree, and an axis across each of them.
const WORDS: [(&[(Axis, i128)], Axis); 4] = [
    (&[(Axis::Z, 300)], Axis::X),
    (&[(Axis::X, 300)], Axis::Y),
    (&[(Axis::X, 123)], Axis::Z),
    (&[(Axis::Y, 450), (Axis::Z, 100)], Axis::X),
];

fn turn(axis: Axis, tenths: i128) -> Isometry {
    let angle = Angle::from_deg(Rat::new(tenths, 10).expect("a fraction")).expect("an angle");
    let pivot = [1, 2, 3].map(Rat::from_int);
    Isometry::rotation(Rotation { axis, pivot, angle })
}

/// `s` moved by `word` as it stands, or as the turns back between two half turns about the axis
/// across.
fn spelled(
    m: &mut Model,
    s: Handle<Solid>,
    (word, across): (&[(Axis, i128)], Axis),
    round: bool,
) -> Handle<Solid> {
    let half = round.then(|| turn(across, 1800));
    let turns = word
        .iter()
        .map(|&(axis, by)| turn(axis, if round { -by } else { by }));
    half.into_iter().chain(turns).chain(half).fold(s, |s, by| {
        crate::transform::transform(m, s, &by).expect("the solid turns")
    })
}

/// What the twins of one or more families went through.
#[derive(Default, Clone, Copy, Debug)]
struct Seen {
    /// Plane classes with faces of both operands and an irrational name.
    shared: usize,
    /// The edges of the results, by what they lie on.
    lines: usize,
    circles: usize,
    ellipses: usize,
    pairs: usize,
}

impl Seen {
    fn and(self, o: Seen) -> Seen {
        Seen {
            shared: self.shared + o.shared,
            lines: self.lines + o.lines,
            circles: self.circles + o.circles,
            ellipses: self.ellipses + o.ellipses,
            pairs: self.pairs + o.pairs,
        }
    }

    fn of(&mut self, m: &Model, solids: &[Handle<Solid>]) {
        for &e in m.reachable_from(solids).edges.iter() {
            *match m.edge_curve(e) {
                Curve::Line(_) => &mut self.lines,
                Curve::Ellipse(c) if !c.is_circle() => &mut self.ellipses,
                Curve::PairArc(_) => &mut self.pairs,
                _ => &mut self.circles,
            } += 1;
        }
    }
}

/// How many plane classes hold faces of both operands under a name that is not rational.
fn shared_irrational(m: &Model, a: Handle<Solid>, b: Handle<Solid>) -> usize {
    let Ok(setup) = plane_index_setup::<NumDef>(m, a, b) else {
        return 0;
    };
    let rational = |c: usize| m.world_plane_name(setup.geom[c].surf).is_ok();
    let owner = setup.class_owner.iter().enumerate();
    owner.filter(|&(c, o)| o.is_none() && !rational(c)).count()
}

/// The three kinds of `build`'s operands moved by `word` against the unmoved ones, and each result's
/// caches against its definitions, and it moved once more: by a slide, a quarter and 30°.
fn twins(at: &str, build: &Build, word: (&[(Axis, i128)], Axis), wrong: &mut Vec<String>) -> Seen {
    let mut seen = Seen::default();
    for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
        let at = format!("{at} {kind:?} {:?}", word.0);
        let (mut still, a, b) = build();
        let want = boolean(&mut still, kind, a, b);
        let want = answer(&still, &want);
        let (mut m, a, b) = build();
        let a = spelled(&mut m, a, word, false);
        let b = spelled(&mut m, b, word, true);
        seen.shared += shared_irrational(&m, a, b);
        let out = boolean(&mut m, kind, a, b);
        let got = answer(&m, &out);
        if let Err(why) = answers_agree(&want, &got) {
            wrong.push(format!("{at}: {why}"));
            continue;
        }
        let Ok(out) = out else { continue };
        seen.of(&m, &out);
        let cells = m.reachable_from(&out);
        let again = crate::realize::audit_vertex_caches(&m, cells.vertices.iter().copied());
        if !again.mismatches.is_empty() {
            wrong.push(format!("{at}: {:?}", again.mismatches));
        }
        for &f in &cells.faces {
            let h = m.face(f).surface;
            if crate::realize::audit_surface_bound(&m, h) == Some(false) {
                wrong.push(format!("{at}: the cache of {:?}", m.surface(h)));
            }
        }
        let slide = Isometry::translation([1, -2, 3].map(Rat::from_int));
        for (again, by) in [
            ("slid", slide),
            ("a quarter", turn(Axis::Y, 900)),
            ("30", turn(Axis::Y, 300)),
        ] {
            let moved: Vec<_> = out
                .iter()
                .map(|&s| {
                    let s = crate::transform::copy(&mut m, s).expect("a copy");
                    crate::transform::transform(&mut m, s, &by)
                })
                .collect();
            match moved.into_iter().collect::<Result<Vec<_>, _>>() {
                Ok(moved) => {
                    if let Err(why) = answers_agree(&got, &answer(&m, &Ok(moved))) {
                        wrong.push(format!("{at}, then {again}: {why}"));
                    }
                }
                Err(e) => wrong.push(format!("{at}, then {again}: {e:?}")),
            }
        }
    }
    seen
}

/// Each row's work on its own thread, and what it found wrong asserted to be nothing.
fn on_threads<R: Send>(
    rows: Vec<R>,
    row: impl Fn(R, &mut Vec<String>) -> Seen + Sync,
) -> Vec<Seen> {
    let row = &row;
    std::thread::scope(|s| {
        let spawned: Vec<_> = (rows.into_iter())
            .map(|r| {
                s.spawn(move || {
                    let mut wrong = Vec::new();
                    let seen = row(r, &mut wrong);
                    assert!(wrong.is_empty(), "{wrong:#?}");
                    seen
                })
            })
            .collect();
        (spawned.into_iter())
            .map(|t| t.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
            .collect()
    })
}

/// **The commuting oracle's families, and a rod cut slantwise, under every word.** Faces of the two
/// operands lie in one plane that no rational names, and are found to, however each was turned.
#[test]
fn a_boolean_commutes_with_a_turn_no_rational_states() {
    let seen = on_threads(WORDS.to_vec(), |word, wrong| {
        let mut families = oracle_families();
        let cut_rod = || {
            let mut m = Model::new();
            let (r, p) = (rod(&mut m), prism(&mut m, 0.5));
            (m, r, p)
        };
        families.push(("a rod cut slantwise", Box::new(cut_rod)));
        (families.iter())
            .map(|(name, build)| twins(name, build, word, wrong))
            .fold(Seen::default(), Seen::and)
    });
    for (word, seen) in WORDS.iter().zip(seen) {
        assert!(seen.shared > 0 && seen.ellipses > 0, "{word:?}: {seen:?}");
    }
}

/// **Solids whose own cylinders meet, and the tools against them**, each pair under one word; and a
/// rod through two others, all three on one point.
#[test]
fn a_solid_of_crossing_cylinders_commutes_with_a_turn_no_rational_states() {
    let build = |a: &Body, b: &Body| -> Build {
        let (a, b) = (a.clone(), b.clone());
        Box::new(move || {
            let mut m = Model::new();
            let (a, b) = (a.build(&mut m), b.build(&mut m));
            (m, a, b)
        })
    };
    let bodies = bodies().into_iter().enumerate().collect();
    let seen = on_threads(bodies, |(i, (name, body)), wrong| {
        (tools().iter().enumerate())
            .map(|(j, (tool, t))| {
                let word = WORDS[(i + j) % WORDS.len()];
                twins(&format!("{name}, {tool}"), &build(&body, t), word, wrong)
            })
            .fold(Seen::default(), Seen::and)
    });
    assert!(seen.iter().all(|s| s.lines > 0));
    assert!(seen.iter().any(|s| s.pairs > 0));
    let [a, b] = three_rods([([0.0, 0.0], 5.0), ([1.5, 2.0], 2.5), ([6.0, 0.0], 5.0)]);
    on_threads(WORDS.to_vec(), |word, wrong| {
        twins("three rods", &build(&a, &b), word, wrong)
    });
}
