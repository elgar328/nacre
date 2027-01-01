//! **One boolean counted in both numbers** — the engine is one body over the number, so what it
//! builds over rationals it must build over stated numbers, cell for cell and bit for bit. What
//! rationals refuse is stated numbers' to answer, and the door hands it on.

use super::crossing_chart::{Body, Prim, V, X, Y, Z};
use super::second_operation::{along, bodies, said, tools, with};
use super::*;
use crate::arrangement::{boolean_in, count_probe::COUNTS};
use crate::tests::commuting_oracle::oracle_families;
use nacre_exact::{NumDef, Rat};
use std::collections::HashSet;
use std::fmt::Write as _;

/// How a boolean counted in rationals stands to the same one counted in stated numbers.
#[derive(Debug, PartialEq, Eq)]
enum Twin {
    /// One answer: the same cells with the same bits, or the same refusal.
    Same,
    /// Anything else, said in both.
    Parted([String; 2]),
}

/// Runs the boolean of `a` and `b` in each number, and says how the two compare. The live solids
/// are left as they were, and every cell the two built is left in the arena.
fn number_twin(model: &mut Model, kind: BoolKind, a: Handle<Solid>, b: Handle<Solid>) -> Twin {
    let live = model.live_solids().to_vec();
    let base = Base::of(model);
    let rat = boolean_in::<Rat>(model, kind, a, b).map(|(s, _)| base.told(model, &s));
    model.restore_live(live.clone());
    let num = boolean_in::<NumDef>(model, kind, a, b).map(|(s, _)| base.told(model, &s));
    model.restore_live(live);
    match (rat, num) {
        (Ok(x), Ok(y)) if x == y => Twin::Same,
        (Err(x), Err(y)) if why(&x) == why(&y) => Twin::Same,
        (x, y) => Twin::Parted([x, y].map(|r| r.unwrap_or_else(|e| format!("{e:?}")))),
    }
}

fn why(e: &BoolError) -> Option<RejectReason> {
    match e {
        BoolError::Rejected { reason, .. } => Some(*reason),
        BoolError::InputNotLive => None,
    }
}

/// How many cells of each kind stood before the two ran: a cell past that is named by the order it
/// is met in, and one before it by its own handle.
struct Base {
    counts: [(&'static str, usize); 6],
}

impl Base {
    fn of(m: &Model) -> Base {
        Base {
            counts: [
                ("Surface", m.surface_count()),
                ("Vertex", m.vertex_count()),
                ("Edge", m.edge_count()),
                ("Face", m.face_count()),
                ("Shell", m.shell_count()),
                ("Solid", m.solid_count()),
            ],
        }
    }

    /// The solids as text: every cell's truth and its cache, in the order a walk from the solids
    /// meets them.
    fn told(&self, m: &Model, solids: &[Handle<Solid>]) -> String {
        let mut out = String::new();
        let mut seen = HashSet::new();
        for &s in solids {
            let solid = m.solid(s);
            writeln!(out, "{s:?} {solid:?}").unwrap();
            for shell in std::iter::once(solid.outer).chain(solid.cavities.iter().copied()) {
                writeln!(out, "{:?}", m.shell(shell)).unwrap();
                for &f in &m.shell(shell).faces {
                    let face = m.face(f);
                    writeln!(out, "{face:?}").unwrap();
                    writeln!(out, "{:?}", m.surface(face.surface)).unwrap();
                    writeln!(out, "{:?}", m.surface_cache(face.surface)).unwrap();
                    for he in (std::iter::once(&face.outer).chain(&face.inner))
                        .flat_map(|l| &l.half_edges)
                    {
                        if !seen.insert(he.edge) {
                            continue;
                        }
                        let edge = m.edge(he.edge);
                        writeln!(out, "{edge:?} {:?}", m.edge_cache(he.edge)).unwrap();
                        for v in edge.vertices {
                            let (def, at) = (m.vertex(v), m.vertex_cache(v));
                            writeln!(out, "{def:?} {at:?}").unwrap();
                        }
                    }
                }
            }
        }
        self.by_order(&out)
    }

    fn by_order(&self, text: &str) -> String {
        let mut named: HashMap<(&str, &str), usize> = HashMap::new();
        let mut out = String::with_capacity(text.len());
        let mut rest = text;
        while let Some(i) = rest.find("Handle<") {
            let (before, at) = rest.split_at(i);
            let (kind, after) = at["Handle<".len()..].split_once(">(").expect("a handle");
            let (index, after) = after.split_once(')').expect("a handle");
            let standing = self.counts.iter().find(|c| c.0 == kind).map_or(0, |c| c.1);
            out.push_str(before);
            if index.parse::<usize>().expect("an index") < standing {
                write!(out, "{kind} {index}").unwrap();
            } else {
                let next = named.len();
                let k = *named.entry((kind, index)).or_insert(next);
                write!(out, "{kind} #{k}").unwrap();
            }
            rest = after;
        }
        out.push_str(rest);
        out
    }
}

/// **Every body built in rationals is the same in stated numbers**: the commuting oracle's families, and
/// the solids whose own cylinders meet against each tool.
#[test]
fn a_rational_boolean_is_the_same_in_both_numbers() {
    let differs = |at: &str, m: &mut Model, a, b| {
        for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
            let twin = number_twin(m, kind, a, b);
            assert_eq!(twin, Twin::Same, "{at}, {kind:?}");
        }
    };
    for (family, build) in oracle_families() {
        let (mut m, a, b) = build();
        differs(family, &mut m, a, b);
    }
    std::thread::scope(|s| {
        for (name, body) in bodies() {
            s.spawn(move || {
                for (tool, t) in tools() {
                    let mut m = Model::new();
                    let (a, b) = (body.build(&mut m), t.build(&mut m));
                    differs(&format!("{name} and {tool}"), &mut m, a, b);
                }
            });
        }
    });
}

/// Two solids whose boolean rationals refuse in each of the four ways, and the name that refusal wears:
/// what rationals cannot hold has no name of its own. In all but the last the numbers have twelve
/// decimals; the fourth has a slanted plane across a rim. In the last a post touches a wall whose hole
/// runs off the edge, so that an arc on the wall ends at irrational points.
fn past_rationals() -> [(&'static str, Body, Body); 6] {
    let bar = along(
        X,
        [-4.0, 0.912561488729, -0.405230643712],
        1.398014191598,
        6.66000419552,
    );
    let block = Prim::Box(
        [-1.417450968198, -0.414402058158, -1.442769536951],
        [1.179062652721, 1.968843355137, 2.373810825565],
    );
    let thin = along(
        X,
        [-4.0, -0.359384655929, 0.052142130967],
        0.523558997654,
        5.404460532803,
    );
    let across = along(
        Y,
        [0.974612811116, -4.0, -0.970172555284],
        0.964069996643,
        7.832304170998,
    );
    let under = along(
        X,
        [-4.0, -0.307189988656, 0.50864338806],
        1.389437031706,
        7.075549134662,
    );
    let ended = along(
        X,
        [-1.074162185466, -0.284589985108, -0.152788386482],
        1.539596090831,
        3.992419358225,
    );
    let post = along(
        Z,
        [-0.830719092056, 0.805047035641, -4.0],
        0.805086485763,
        3.404460631405,
    );
    let notch = Prim::Box(
        [-1.66162703301, -0.184885460822, -0.740304747868],
        [1.48310427416, 1.227282845711, 2.792681461224],
    );
    let pin = along(
        Y,
        [-0.586427891322, -4.0, 0.091104950974],
        0.827216236493,
        7.064138234178,
    );
    let one = |p| with(p, &[]);
    [
        ("witness_not_rational", one(bar), one(block)),
        ("trace_declined", one(thin), one(across)),
        (
            "oblique_cylinder_cut",
            one(under),
            one(Prim::Roof(0.907651597888, 0.428724408191)),
        ),
        (
            "witness_not_rational",
            one(ended),
            one(Prim::Roof(0.380693661281, 0.556008841291)),
        ),
        (
            "curved_operand_boundary",
            with(post, &[(BoolKind::Cut, notch)]),
            one(pin),
        ),
        (
            "curved_operand_boundary",
            with(
                Prim::Box([-3.0, 1.0, 0.0], [3.0, 4.0, 4.0]),
                &[(BoolKind::Cut, along(Y, [0.5, 0.0, 3.5], 1.0, 6.0))],
            ),
            one(along(Z, [0.0, 0.0, 1.0], 1.0, 2.2)),
        ),
    ]
}

/// The numbers the booleans since `from` were counted in, `R` for rationals and `N` for stated ones.
fn counts_since(from: usize) -> String {
    let letter = |n: &str| {
        if n == std::any::type_name::<Rat>() {
            'R'
        } else {
            'N'
        }
    };
    COUNTS.mine_since(from).into_iter().map(letter).collect()
}

/// **What rationals cannot build is built in stated numbers**, whatever name the refusal wears: the
/// door's answer is, cell for cell, the one a model that never counted in rationals gets, and its
/// volume is the solids' own.
#[test]
fn what_rationals_refuse_is_counted_in_stated_numbers() {
    use BoolKind::{Common, Cut, Fuse};
    for (reason, a, b) in past_rationals() {
        for kind in [Fuse, Cut, Common] {
            let at = format!("{reason}, {kind:?}");
            let made = || {
                let mut m = Model::new();
                let (x, y) = (a.build(&mut m), b.build(&mut m));
                let base = Base::of(&m);
                (m, x, y, base)
            };
            let (mut m, x, y, _) = made();
            let refused = boolean_in::<Rat>(&mut m, kind, x, y).map(|(s, _)| s);
            let named = refused.as_ref().err().and_then(why).map(|r| r.as_str());
            assert_eq!(named, Some(reason), "{at}");
            let (mut m, x, y, base) = made();
            let from = COUNTS.len();
            let door = crate::arrangement::boolean(&mut m, kind, x, y)
                .expect("builds")
                .0;
            assert_eq!(counts_since(from), "RN", "{at}");
            let door = (base.told(&m, &door), m.live_solids().len());
            let (mut m, x, y, base) = made();
            let alone = boolean_in::<NumDef>(&mut m, kind, x, y).expect("builds").0;
            assert_eq!(door, (base.told(&m, &alone), m.live_solids().len()), "{at}");
        }
        assert!(!said(reason, &a, &b, None).contains('-'), "{reason}");
    }
}

/// **How often a boolean is counted, and whose refusal it gives**: once where rationals build it and
/// where no cylinder is there to be read; twice where they do not, whatever the refusal's class — an
/// impossible result, a pinch only the finished result shows — and then the refusal is the one in
/// stated numbers. Every refusal leaves the live solids as they stood, those the engine had retired
/// too.
#[test]
fn every_refusal_beside_a_cylinder_is_the_one_in_stated_numbers() {
    use BoolKind::{Cut, Fuse};
    let (lo, hi): (V, V) = ([-2.0; 3], [2.0; 3]);
    let one = |p| with(p, &[]);
    let block = one(Prim::Box(lo, hi));
    let bore = |x: f64| one(along(Z, [x, 0.0, -3.0], 1.0, 6.0));
    // Two boxes that touch at a corner, and two bars round the corner that join them.
    let bridge = [
        (Fuse, Prim::Box([1.0, 0.3, 0.2], [4.5, 1.3, 0.8])),
        (Fuse, Prim::Box([3.5, 0.3, 0.2], [4.5, 3.8, 1.6])),
    ];
    let bridged = with(Prim::Box([0.0; 3], [2.0, 2.0, 1.0]), &bridge);
    let corner = one(Prim::Box([2.0, 2.0, 1.0], [4.0, 4.0, 2.0]));
    // A bar and a roof of twelve-decimal numbers, and a block over both.
    let ridged = with(
        along(
            X,
            [-4.0, -0.671374008594, -0.418865106998],
            1.21267003626,
            7.637486666452,
        ),
        &[(Fuse, Prim::Roof(0.504299010491, -0.671782331336))],
    );
    let over = one(Prim::Box(
        [-0.558061669503, -1.482400835309, -0.487122770015],
        [1.848052870633, 2.226022405853, 1.634933392467],
    ));
    let shaft = one(along(Z, [0.0, 0.0, -3.0], 2.0, 6.0));
    let drill = one(along(X, [-4.0, 1.0, 0.0], 1.0, 8.0));
    for (name, kind, a, b, want) in [
        ("a bore", Cut, &block, &bore(0.0), ("R", None)),
        (
            "a bore that touches a wall",
            Cut,
            &block,
            &bore(1.0),
            ("RN", Some("non_manifold_result_edge")),
        ),
        (
            "a drill that touches the shaft's side from inside",
            Cut,
            &shaft,
            &drill,
            ("RN", Some("non_manifold_vertex")),
        ),
        (
            "two names",
            Fuse,
            &ridged,
            &over,
            ("RN", Some("trace_declined")),
        ),
        (
            "no cylinder",
            Fuse,
            &bridged,
            &corner,
            ("R", Some("non_manifold_vertex")),
        ),
    ] {
        let mut m = Model::new();
        let (x, y) = (a.build(&mut m), b.build(&mut m));
        let live = m.live_solids().to_vec();
        let from = COUNTS.len();
        let got = crate::arrangement::boolean(&mut m, kind, x, y);
        let refusal = got.as_ref().err().and_then(why).map(|r| r.as_str());
        assert_eq!((counts_since(from).as_str(), refusal), want, "{name}");
        if got.is_err() {
            assert_eq!(m.live_solids(), live, "{name}");
        }
    }
    // The one of two names is named otherwise in rationals.
    let mut m = Model::new();
    let (x, y) = (ridged.build(&mut m), over.build(&mut m));
    let first = boolean_in::<Rat>(&mut m, Fuse, x, y).map(|(s, _)| s);
    assert_eq!(
        first.as_ref().err().and_then(why),
        Some(RejectReason::WitnessNotRational)
    );
}
