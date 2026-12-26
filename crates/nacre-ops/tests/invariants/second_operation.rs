//! A boolean of a solid two of whose own cylinders meet: the hand-built solids of
//! [`crate::pair_edges`] — every order the two are pushed and their pieces are counted in — with
//! blocks and rods that miss them, cut them and hold them.

use crate::pair_edges::{Row, SHARING_A_VERTEX, moved, rows, sharing_a_vertex, turned};
use nacre_exact::{Axis, Isometry, Rat};
use nacre_math::{Point3, Vector3};
use nacre_ops::fixtures::{cuboid, cylinder};
use nacre_ops::{BoolError, BoolKind, RejectReason, boolean};
use nacre_props::mass_props;
use nacre_store::Handle;
use nacre_topo::{Model, Solid};
use nacre_validate::validate;

type V = [f64; 3];

/// A solid as it is stated, for the test's own volume of it.
#[derive(Clone, Copy, Debug)]
pub enum Prim {
    Box(V, V),
    /// Base, unit axis, radius, height.
    Rod(V, V, f64, f64),
}

impl Prim {
    pub fn build(self, m: &mut Model) -> Handle<Solid> {
        match self {
            Prim::Box(lo, hi) => cuboid(m, lo, hi),
            Prim::Rod(o, d, r, h) => {
                cylinder(m, Point3::from_array(o), Vector3::from_array(d), r, h).solid
            }
        }
    }

    /// The heights between which the upright line at `(x, y)` is inside.
    fn stretch(self, [x, y]: [f64; 2]) -> Option<[f64; 2]> {
        // Where `|a + b z| < 1`, as a stretch of `z`.
        let slab = |a: f64, b: f64| match b == 0.0 {
            true => (a.abs() < 1.0).then_some([f64::NEG_INFINITY, f64::INFINITY]),
            false => {
                let [p, q] = [(-1.0 - a) / b, (1.0 - a) / b];
                Some([p.min(q), p.max(q)])
            }
        };
        let both = |a: [f64; 2], b: [f64; 2]| {
            let [lo, hi] = [a[0].max(b[0]), a[1].min(b[1])];
            (lo < hi).then_some([lo, hi])
        };
        match self {
            Prim::Box(lo, hi) => {
                let inside = lo[0] < x && x < hi[0] && lo[1] < y && y < hi[1];
                inside.then_some([lo[2], hi[2]])
            }
            Prim::Rod(o, d, r, h) => {
                let w = [x - o[0], y - o[1], -o[2]];
                let along = w[0] * d[0] + w[1] * d[1] + w[2] * d[2];
                let ends = slab(2.0 * along / h - 1.0, 2.0 * d[2] / h)?;
                // The square of the distance from the axis, less `r²`: `a z² + 2 b z + c`.
                let a = 1.0 - d[2] * d[2];
                let b = w[2] - along * d[2];
                let c = w[0] * w[0] + w[1] * w[1] + w[2] * w[2] - along * along - r * r;
                if a == 0.0 {
                    return (c < 0.0).then_some(ends);
                }
                let root = (b * b - a * c).max(0.0).sqrt();
                both(ends, [(-b - root) / a, (-b + root) / a])
            }
        }
    }
}

/// The volume of the points `holds` says are in, off which of `prims` each is inside of: over a grid of
/// upright lines `across` holds, each cut where it enters or leaves one.
fn volume_of(prims: &[Prim], across: [[f64; 2]; 2], holds: &dyn Fn(&[bool]) -> bool) -> f64 {
    const N: usize = 400;
    let [[x0, x1], [y0, y1]] = across;
    let (dx, dy) = ((x1 - x0) / N as f64, (y1 - y0) / N as f64);
    let mut sum = 0.0;
    let (mut cuts, mut inside) = (Vec::new(), Vec::new());
    for i in 0..N * N {
        let at = [
            x0 + ((i % N) as f64 + 0.5) * dx,
            y0 + ((i / N) as f64 + 0.5) * dy,
        ];
        let stretches: Vec<_> = prims.iter().map(|p| p.stretch(at)).collect();
        cuts.clear();
        cuts.extend(stretches.iter().flatten().flatten());
        cuts.sort_unstable_by(f64::total_cmp);
        for w in cuts.windows(2) {
            let z = 0.5 * (w[0] + w[1]);
            inside.clear();
            inside.extend((stretches.iter()).map(|s| s.is_some_and(|[lo, hi]| lo < z && z < hi)));
            if holds(&inside) {
                sum += (w[1] - w[0]) * dx * dy;
            }
        }
    }
    sum
}

fn tools() -> [(&'static str, Prim); 9] {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    [
        ("half", Prim::Box([0.0, -20.0, -20.0], [20.0; 3])),
        ("quarter", Prim::Box([0.3, 0.7, -20.0], [20.0; 3])),
        ("slab", Prim::Box([-20.0, -20.0, 0.25], [20.0, 20.0, 1.5])),
        ("away", Prim::Box([30.0; 3], [31.0; 3])),
        ("holds", Prim::Box([-20.0; 3], [20.0; 3])),
        ("rod x", Prim::Rod([-20.0, 0.4, 0.3], x, 0.7, 40.0)),
        ("rod y", Prim::Rod([0.4, -20.0, 0.3], y, 0.7, 40.0)),
        ("rod z", Prim::Rod([0.4, 0.3, -20.0], z, 0.7, 40.0)),
        (
            "leaning",
            Prim::Rod([-12.0, 0.4, -9.0], [0.8, 0.0, 0.6], 0.5, 30.0),
        ),
    ]
}

/// What the four operations say of the solid `build` makes and `tool` — `A∪B`, `A−B`, `B−A`, `A∩B`, one
/// letter each: how many solids it is, or `-` where it is refused, which `refused` is told of. Where they
/// build the model is valid, what the two share holds `both`, and the volumes satisfy the two identities
/// to the last places a volume has.
fn said(
    name: &str,
    build: &dyn Fn(&mut Model) -> Handle<Solid>,
    tool: Prim,
    both: f64,
    refused: &mut Vec<(String, RejectReason)>,
) -> String {
    let volume = |m: &Model, s| mass_props(m, s).expect("props").volume;
    let mut m = Model::new();
    let (a, b) = (build(&mut m), tool.build(&mut m));
    let (va, vb) = (volume(&m, a), volume(&m, b));
    let mut run = |kind, swap: bool| -> Option<(usize, f64)> {
        let mut m = Model::new();
        let (a, b) = (build(&mut m), tool.build(&mut m));
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let out = match boolean(&mut m, kind, a, b) {
            Ok(out) => out,
            Err(BoolError::Rejected { reason, .. }) => {
                refused.push((format!("{name}: {kind:?}, swapped {swap}"), reason));
                return None;
            }
            Err(e) => panic!("{name}: {e:?}"),
        };
        assert_eq!(validate(&m), [], "{name}: {kind:?}");
        Some((out.len(), out.iter().map(|&s| volume(&m, s)).sum()))
    };
    use BoolKind::{Common, Cut, Fuse};
    let got = [(Fuse, false), (Cut, false), (Cut, true), (Common, false)].map(|(k, s)| run(k, s));
    let near = |x: f64, y: f64, by: f64, what: &str| {
        assert!((x - y).abs() < by, "{name}, {what}: {x}, {y}");
    };
    let shared = got[3].map_or(both, |(_, k)| k);
    near(shared, both, 3e-3 * va, "what they share");
    let by = if got[3].is_some() { 1e-10 } else { 3e-3 } * (va + vb);
    for (x, want, what) in [
        (got[0], va + vb - shared, "A∪B"),
        (got[1], va - shared, "A−B"),
        (got[2], vb - shared, "B−A"),
    ] {
        if let Some((_, x)) = x {
            near(x, want, by, what);
        }
    }
    let letter = |x: Option<(usize, f64)>| x.map_or("-".to_string(), |x| x.0.to_string());
    got.map(letter).concat()
}

type Told = (String, Vec<(String, RejectReason)>);

/// A solid by the primitives it is made of, the square its shadow is in, and which points of theirs it
/// holds.
type Stated<'a> = (&'a [Prim], [[f64; 2]; 2], &'a dyn Fn(&[bool]) -> bool);

/// [`said`] of the solid `build` makes and every one of [`tools`].
fn of_the_tools(
    name: &str,
    build: &dyn Fn(&mut Model) -> Handle<Solid>,
    (prims, across, holds): Stated<'_>,
) -> Told {
    let mut refused = Vec::new();
    let said = tools().map(|(tool, prim)| {
        let all: Vec<_> = prims.iter().copied().chain([prim]).collect();
        let both = volume_of(&all, across, &|inside| {
            let (tool, solid) = inside.split_last().expect("a tool");
            *tool && holds(solid)
        });
        said(&format!("{name}, {tool}"), build, prim, both, &mut refused)
    });
    (said.join(" "), refused)
}

fn of_a_row(row: &Row) -> Told {
    let (prims, across) = row.stated();
    let build = |m: &mut Model| {
        let (built, s) = row.built();
        *m = built;
        s
    };
    let all = |inside: &[bool]| inside.iter().all(|&x| x);
    of_the_tools(row.name, &build, (&prims, across, &all))
}

/// **A solid whose own cylinders meet along a curve is an operand**, whichever way its edges state the
/// piece they are on.
#[test]
fn a_boolean_takes_a_solid_with_edges_of_two_cylinders() {
    let rows = rows();
    std::thread::scope(|s| {
        for row in &rows {
            s.spawn(move || {
                let (said, refused) = of_a_row(row);
                // One letter for each of the four operations, one word for each tool.
                let want = match row.name.split(", each").next().expect("a name") {
                    "through, leaning" | "leaning" => {
                        "1111 1111 1211 2110 1011 ---- 1121 1121 1121"
                    }
                    "part way" => "1111 1111 1211 2110 1011 2110 1121 2110 2110",
                    "touching inside" => "1111 1111 1211 2110 1011 ---- ---- 1111 1111",
                    "equal, axes meeting" => "1111 1111 1211 2110 1011 1121 ---- 1121 1121",
                    "part way, halved" => "1011 1111 1211 2110 1011 2110 1111 2110 2110",
                    name if name.starts_with("halved") => {
                        "1111 1111 1211 2110 1011 1111 1111 1121 1121"
                    }
                    _ => "1111 1111 1211 2110 1011 1121 1121 1121 1121",
                };
                assert_eq!(said, want, "{}", row.name);
                // Where one is refused, the rod passes a point of the two cylinders' curve.
                for (at, reason) in refused {
                    assert_eq!(reason, RejectReason::CylinderPairEdge, "{at}");
                }
            });
        }
    });
}

/// **And so is one whose cylinders share a vertex and no edge.**
#[test]
fn a_boolean_takes_a_solid_with_a_vertex_of_two_cylinders() {
    type Holds = fn(&[bool]) -> bool;
    let of: [(BoolKind, Holds, &str); 2] = [
        (
            BoolKind::Fuse,
            |x| x[0] || x[1] || x[2],
            "1111 1111 1111 2110 1011 1211 1111 1121 1121",
        ),
        (
            BoolKind::Cut,
            |x| (x[0] || x[1]) && !x[2],
            "1111 1111 2110 2110 1011 1111 1111 1121 1121",
        ),
    ];
    std::thread::scope(|s| {
        for (kind, holds, want) in of {
            s.spawn(move || {
                let across = [[-2.6, 3.7], [-2.6, 2.6]];
                let (said, refused) = of_the_tools(
                    &format!("{kind:?}"),
                    &|m| sharing_a_vertex(m, kind),
                    (&SHARING_A_VERTEX, across, &holds),
                );
                assert_eq!((said.as_str(), refused), (want, vec![]), "{kind:?}");
            });
        }
    });
}

/// **Two operands moved alike answer alike**: a quarter turn and a shift by quarters.
#[test]
fn a_moved_solid_with_edges_of_two_cylinders_is_the_same_operand() {
    let quarters = Isometry::translation([1, 2, 3].map(|x| Rat::new(x, 4).expect("in range")));
    for row in (rows().iter()).filter(|r| ["through", "equal", "halved"].contains(&r.name)) {
        for (tool, prim) in tools() {
            for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
                let answer = |by: Option<Isometry>| {
                    let (mut m, s) = row.built();
                    let t = prim.build(&mut m);
                    let [s, t] = [s, t].map(|x| match &by {
                        Some(by) => moved(&mut m, x, *by),
                        None => x,
                    });
                    boolean(&mut m, kind, s, t).map(|out| {
                        assert_eq!(validate(&m), [], "{}, {tool}", row.name);
                        let volume = |&s| mass_props(&m, s).expect("props").volume;
                        (out.len(), out.iter().map(volume).sum::<f64>())
                    })
                };
                let (bodies, volume) = answer(None).expect("the row builds");
                for by in [turned(Axis::Z, 90), quarters] {
                    let got =
                        answer(Some(by)).unwrap_or_else(|e| panic!("{}, {tool}: {e}", row.name));
                    assert_eq!(got.0, bodies, "{}, {tool}, {kind:?}", row.name);
                    let near = (got.1 - volume).abs() < 1e-9 * (1.0 + volume);
                    assert!(near, "{}, {tool}, {kind:?}: {}, {volume}", row.name, got.1);
                }
            }
        }
    }
}

/// **A plane that ends on the vertex two cylinders share names it**: a block set on the disk closes the
/// mouth of the rod's cut, which is then a cavity that touches the outside at the vertex alone — refused.
#[test]
fn a_block_over_a_vertex_of_two_cylinders_is_told_it_is_there() {
    let block = Prim::Box([-20.0, -20.0, 0.0], [20.0; 3]);
    let [disk, foot, rod] = SHARING_A_VERTEX;
    let pinched = vec![(
        "Cut: Fuse, swapped false".to_string(),
        RejectReason::NonManifoldVertex,
    )];
    for (kind, want, why) in [
        (BoolKind::Fuse, "1111", Vec::new()),
        (BoolKind::Cut, "-110", pinched),
    ] {
        let both = volume_of(
            &[disk, foot, rod, block],
            [[-2.6, 3.7], [-2.6, 2.6]],
            &|x| x[3] && x[2] && kind == BoolKind::Fuse,
        );
        let mut refused = Vec::new();
        let build = |m: &mut Model| sharing_a_vertex(m, kind);
        let said = said(&format!("{kind:?}"), &build, block, both, &mut refused);
        assert_eq!((said.as_str(), refused), (want, why), "{kind:?}");
    }
}
