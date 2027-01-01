//! **One boolean counted in both numbers** — the engine is one body over the number, so what it
//! builds over rationals it must build over stated numbers, cell for cell and bit for bit. What
//! rationals refuse for want of room, stated numbers may answer.

use super::second_operation::{bodies, tools};
use super::*;
use crate::arrangement::boolean_in;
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
