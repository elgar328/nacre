//! A solid two of whose own cylinders meet, as an operand: its curve is an edge it already has.

use super::crossing_chart::{Body, Prim, V, WAYS, X, Y, Z, check, volumes};
use super::*;
use crate::fixtures::cuboid;
use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};

/// The rod of radius `r` about the `x`, `y` or `z` direction from `o`.
pub(super) fn along(d: V, o: V, r: f64, h: f64) -> Prim {
    Prim::Rod(o, d, if d == Z { X } else { Z }, r, h)
}

pub(super) fn with(p: Prim, more: &[(BoolKind, Prim)]) -> Body {
    Body(p, more.to_vec())
}

fn post() -> Prim {
    along(Z, [0.0; 3], 1.0, 4.0)
}

/// Two upright rods of radius `1`, `1.2` apart.
fn beside() -> Prim {
    along(Z, [1.2, 0.0, 0.0], 1.0, 4.0)
}

const SLANT: V = [0.6, 0.0, 0.8];

/// Solids two of whose own cylinders meet.
pub(super) fn bodies() -> Vec<(&'static str, Body)> {
    use BoolKind::{Common, Cut, Fuse};
    let big = along(Z, [0.0; 3], 2.0, 6.0);
    let cross = along(X, [-3.0, 0.0, 2.0], 1.0, 6.0);
    vec![
        (
            "tee",
            with(post(), &[(Fuse, along(X, [0.0, 0.1, 2.0], 0.5, 3.0))]),
        ),
        (
            "drilled",
            with(post(), &[(Cut, along(X, [-2.0, 0.1, 2.0], 0.5, 4.0))]),
        ),
        (
            "blind",
            with(post(), &[(Cut, along(X, [0.0, 0.0, 2.0], 0.5, 4.0))]),
        ),
        ("equal cross", with(post(), &[(Fuse, cross)])),
        ("equal common", with(post(), &[(Common, cross)])),
        ("eight", with(post(), &[(Fuse, beside())])),
        ("lens", with(post(), &[(Common, beside())])),
        (
            "grooved",
            with(post(), &[(Cut, along(Z, [1.2, 0.0, -1.0], 0.5, 6.0))]),
        ),
        (
            "ported tube",
            with(
                big,
                &[
                    (Cut, along(Z, [0.0, 0.0, -1.0], 1.0, 8.0)),
                    (Cut, along(X, [0.5, 0.0, 3.0], 0.5, 3.0)),
                ],
            ),
        ),
        (
            "slanted branch",
            with(
                post(),
                &[(Fuse, Prim::Rod([0.0, 0.0, 1.5], SLANT, Y, 0.4, 3.0))],
            ),
        ),
    ]
}

/// What the four operations say of `a` and `b` — `A∪B`, `A−B`, `B−A`, `A∩B`, one letter each: how many
/// solids it is, or `-` where it is refused, every one by `refusal`. Where they build, the volumes are what
/// the solids' own statements give, and satisfy the two identities to the last places a volume has; the
/// model is valid. Where the order of the operands changes the answer of `A∪B` or `A∩B`, both stand in
/// brackets.
pub(super) fn said(name: &str, a: &Body, b: &Body, refusal: Option<RejectReason>) -> String {
    let [_, _, both] = volumes(a, b);
    said_of(name, both, refusal, |m| (a.build(m), b.build(m)))
}

/// [`said`] of two solids whose common part holds `both`.
pub(super) fn said_of(
    name: &str,
    both: f64,
    refusal: Option<RejectReason>,
    build: impl Fn(&mut Model) -> (Handle<Solid>, Handle<Solid>),
) -> String {
    use BoolKind::{Common, Cut, Fuse};
    let volume = |m: &Model, s: Handle<Solid>| nacre_props::mass_props(m, s).expect("props").volume;
    let mut m = Model::new();
    let (a, b) = build(&mut m);
    let (va, vb) = (volume(&m, a), volume(&m, b));
    let ask = |kind, swap: bool| -> Option<(usize, f64)> {
        let at = format!("{name}, {kind:?}, swapped {swap}");
        let mut m = Model::new();
        let (a, b) = build(&mut m);
        let (x, y) = if swap { (b, a) } else { (a, b) };
        let out =
            boolean(&mut m, kind, x, y).and_then(
                |out| match crate::assembly::check_result_topology(&m, &out) {
                    None => Ok(out),
                    Some((reason, _)) => Err(reject(reason)),
                },
            );
        let out = match out {
            Ok(out) => out,
            Err(BoolError::Rejected { reason, .. }) => {
                assert_eq!(Some(reason), refusal, "{at}");
                return None;
            }
            Err(e) => panic!("{at}: {e:?}"),
        };
        assert_eq!(nacre_validate::validate(&m), [], "{at}");
        Some((out.len(), out.iter().map(|&s| volume(&m, s)).sum()))
    };
    let got = [(Fuse, false), (Cut, false), (Cut, true), (Common, false)].map(|(k, s)| ask(k, s));
    let swapped = [Fuse, Common].map(|kind| ask(kind, true));
    let near = |x: f64, y: f64, by: f64, what: &str| {
        assert!((x - y).abs() < by * (va + vb), "{name}, {what}: {x}, {y}");
    };
    let (shared, by) = match got[3] {
        Some((_, k)) => {
            near(k, both, 5e-4, "what they share");
            (k, 1e-9)
        }
        None => (both, 5e-4),
    };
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
    let of = |x, other| match [letter(x), letter(other)] {
        [x, other] if x == other => x,
        [x, other] => format!("({x}{other})"),
    };
    [
        of(got[0], swapped[0]),
        letter(got[1]),
        letter(got[2]),
        of(got[3], swapped[1]),
    ]
    .concat()
}

pub(super) fn tools() -> [(&'static str, Body); 7] {
    use BoolKind::{Cut, Fuse};
    let one = |p| Body(p, Vec::new());
    [
        ("a corner", one(Prim::Box([0.3, 0.2, 1.75], [5.0; 3]))),
        ("a slab", one(Prim::Box([-5.0, -5.0, 1.8], [5.0, 5.0, 2.3]))),
        ("above", one(Prim::Box([-1.0, -1.0, 7.0], [1.0, 1.0, 8.0]))),
        ("a wire", one(along(Y, [0.1, -4.0, 0.7], 0.2, 8.0))),
        (
            "down the middle",
            one(along(Z, [0.1, 0.05, -1.0], 0.2, 9.0)),
        ),
        (
            "a drilled block",
            with(
                Prim::Box([-0.7, -3.0, 0.3], [0.4, 3.0, 0.95]),
                &[(Cut, along(Y, [-0.05, -4.0, 0.65], 0.2, 8.0))],
            ),
        ),
        (
            "a tee of its own",
            with(
                along(Y, [0.1, -4.0, 0.7], 0.2, 8.0),
                &[(Fuse, along(X, [0.1, -3.0, 0.7], 0.1, 3.0))],
            ),
        ),
    ]
}

/// What each of [`tools`] makes of the bodies `from`, and every seventh after it.
fn of_the_tools(from: usize) {
    let of = |name: &str| match name {
        "drilled" => "1111 1212 2110 1121 1132 1221 1121",
        "blind" => "1111 1211 2110 1121 1131 1221 1121",
        "equal common" => "1111 1211 2110 2110 1121 2110 2110",
        "lens" => "1111 1211 2110 1111 1111 1111 1111",
        "ported tube" => "1111 1221 2110 1132 2110 1332 1132",
        _ => "1111 1211 2110 1121 1121 1221 1121",
    };
    for (name, a) in bodies().into_iter().skip(from).step_by(5) {
        for ((tool, b), want) in tools().iter().zip(of(name).split(' ')) {
            let at = format!("{name}, {tool}");
            for (kind, swap, _) in WAYS {
                let (x, y) = if swap { (b, &a) } else { (&a, b) };
                check(&at, kind, x, y);
            }
            assert_eq!(said(&at, &a, b, None), want, "{at}");
        }
    }
}

/// **A solid two of whose own cylinders meet is an operand like another**: in every operation with every
/// one of [`tools`], every cell of every cylinder's chart and every sheet about the curve is what the solids
/// say, and so are the volumes.
#[test]
fn a_solid_whose_own_cylinders_meet_is_an_operand() {
    std::thread::scope(|s| {
        for from in 0..5 {
            s.spawn(move || of_the_tools(from));
        }
    });
}

/// **A point three cylinders share on the faces of both solids is refused; where one of the three faces
/// is not there, it is no such point.** Of three parallel rods it is a length of a line: one on the other
/// two's end meets them at a point, and their union is pinched there.
#[test]
fn a_point_of_three_cylinders_is_refused_where_all_three_faces_are() {
    use BoolKind::{Cut, Fuse};
    let one = |p| Body(p, Vec::new());
    let bore = |d: V| (Cut, along(d, d.map(|x| -3.0 * x), 0.5, 6.0));
    let bored = || with(Prim::Box([-2.0; 3], [2.0; 3]), &[bore(X), bore(Y)]);
    let branch = (Fuse, along(X, [0.0, 0.0, 2.0], 0.5, 3.0));
    let tee = || with(post(), &[branch]);
    let notch = (Cut, Prim::Box([0.3, -2.0, 1.0], [2.0, 2.0, 3.0]));
    let drill = |x, y, h| one(along(Y, [x, y, 2.0], 0.3, h));
    // Three rods whose circles pass one point, `(0.6, 0.8)`.
    let two = |more: &[_]| with(post(), &[&[(Fuse, beside())], more].concat());
    let third = |z0: f64, z1: f64| one(along(Z, [0.6, 1.4, z0], 0.6, z1 - z0));
    let gone = (Cut, Prim::Box([0.3, 0.5, -1.0], [0.9, 1.5, 5.0]));
    let edge = Some(RejectReason::CylinderPairEdge);
    let rows = [
        ("three bores", bored(), one(bore(Z).1), edge, "----"),
        (
            "a rod into two bores",
            bored(),
            one(along(Z, [0.0, 0.0, 1.0], 0.5, 3.0)),
            None,
            "1111",
        ),
        (
            "a drill at the branch",
            tee(),
            drill(0.8, -4.0, 8.0),
            edge,
            "----",
        ),
        (
            "where the branch is not",
            tee(),
            drill(-0.8, -4.0, 8.0),
            None,
            "1111",
        ),
        (
            "short of the branch",
            tee(),
            drill(0.8, 0.7, 4.0),
            None,
            "1111",
        ),
        (
            "where the post is not",
            with(post(), &[notch, branch]),
            drill(0.8, -4.0, 8.0),
            None,
            "1121",
        ),
        (
            "three rods, inside",
            two(&[]),
            third(1.0, 2.0),
            edge,
            "----",
        ),
        ("three rods, over", two(&[]), third(-1.0, 5.0), edge, "----"),
        (
            "three rods, one end in",
            two(&[]),
            third(-1.0, 2.0),
            edge,
            "----",
        ),
        (
            "three rods, one height",
            two(&[]),
            third(0.0, 4.0),
            edge,
            "----",
        ),
        (
            "three rods, stacked",
            two(&[]),
            third(4.0, 5.0),
            Some(RejectReason::NonManifoldVertex),
            "-110",
        ),
        ("three rods, above", two(&[]), third(4.5, 5.0), None, "2110"),
        (
            "the ruling gone",
            two(&[gone]),
            third(1.0, 2.0),
            None,
            "1112",
        ),
    ];
    for (name, a, b, refusal, want) in &rows {
        assert_eq!(said(name, a, b, *refusal), *want, "{name}");
    }
}

/// **A point of two cylinders has its place on the circle of either**, read by its interval: three such
/// points of one rod, by the order of their angles.
#[test]
fn a_point_of_two_cylinders_is_placed_on_the_circle() {
    let mut m = Model::new();
    let a = with(post(), &[(BoolKind::Fuse, beside())]).build(&mut m);
    let b = along(Z, [0.0, 1.2, 0.0], 1.0, 4.0).build(&mut m);
    let setup = plane_index_setup::<nacre_exact::Rat>(&m, a, b).expect("the classes");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let cyl = (setup.cyls.iter())
        .position(|c| c.def.origin()[..2] == [Rat::from_int(0); 2])
        .expect("the post");
    let near = |n: &nacre_exact::NumDef| n.nearest_f64().expect("a figure");
    // The points at the feet, with their angles.
    let mut on: Vec<(f64, NodeId)> = (setup.points.iter().enumerate())
        .filter(|(_, p)| p.on.contains(&cyl) && near(&p.at[2]) == 0.0)
        .map(|(id, p)| {
            let angle = near(&p.at[1]).atan2(near(&p.at[0]));
            (angle, NodeId::pair_point(id))
        })
        .collect();
    on.sort_by(|x, y| x.0.total_cmp(&y.0));
    assert_eq!(on.len(), 3);
    let between = |lo: usize, hi: usize, n: usize| {
        let def = &setup.cyls[cyl].def;
        combinatorics::between_on_circle_hp(&jd, cyl, def, on[lo].1, on[hi].1, on[n].1)
    };
    for lo in 0..3 {
        for hi in 0..3 {
            for n in (0..3).filter(|&n| n != lo && n != hi) {
                let turn = |k: usize| (k + 3 - lo - 1) % 3;
                assert_eq!(
                    between(lo, hi, n),
                    Some(turn(n) < turn(hi)),
                    "{lo} {n} {hi}"
                );
            }
        }
    }
}

/// **A cell reads no section past cells that hold no face**: between them the other solid's planes draw
/// nothing, so what the section says of that solid's inside is not what the cell's points say.
///
/// The arm starts inside the two rods and crosses the ruling they share where the rod it belongs to covers it.
#[test]
fn a_section_past_cells_without_a_face_says_nothing() {
    use BoolKind::Fuse;
    let a = with(post(), &[(Fuse, beside())]);
    let b = with(
        along(Z, [0.6, 1.6, 1.0], 1.0, 3.0),
        &[(Fuse, along(Y, [0.6, 0.0, 2.0], 0.1, 3.0))],
    );
    assert_eq!(said("an arm by the ruling", &a, &b, None), "1111");
}

/// **A disk beside a section between two rulings is told from it by a corner's formula**: the arm's end
/// plane cuts the part two rods share along their axes, every corner of that section has a root in its
/// coordinates, and the plane stands at a figure so wide that no rational point inside it is formed.
#[test]
fn a_disk_beside_a_section_of_two_rulings_is_told_from_it() {
    let rod = |y| along(Z, [0.0, y, -4.0], 1.0, 8.0);
    let a = with(rod(0.0), &[(BoolKind::Common, rod(-1.0))]);
    let said = said_of("an arm beside", 0.0, None, |m| {
        let arm = along(X, [0.0; 3], 1.0, 3.3000000000000003).build(m);
        let by = Isometry::translation([-4, 2, -2].map(Rat::from_int));
        let arm = crate::transform::transform(m, arm, &by).expect("moves");
        (a.build(m), arm)
    });
    assert_eq!(said, "2110");
}

/// **The parts two crossing solids make are operands of one another** — their curve is an edge of both,
/// and where what is left keeps all four sheets about it, they are the sheets of two bodies: of one body, an
/// edge of four faces, refused.
#[test]
fn the_parts_of_a_crossing_are_operands_of_one_another() {
    use BoolKind::{Common, Cut, Fuse};
    let one = |p| Body(p, Vec::new());
    let through = along(X, [-3.0, 0.1, 2.0], 0.5, 6.0);
    let equal = along(X, [-3.0, 0.0, 2.0], 1.0, 6.0);
    let of = |kind, b| with(post(), &[(kind, b)]);
    let rows = [
        (
            "through: ∪, ∩",
            of(Fuse, through),
            of(Common, through),
            "1301",
        ),
        ("through: ∪, −", of(Fuse, through), of(Cut, through), "1101"),
        (
            "through: −, ∩",
            of(Cut, through),
            of(Common, through),
            "1110",
        ),
        ("through: ∪, B", of(Fuse, through), one(through), "1101"),
        ("through: −, B", of(Cut, through), one(through), "1110"),
        ("through: ∩, A", of(Common, through), one(post()), "1011"),
        ("equal: ∪, ∩", of(Fuse, equal), of(Common, equal), "1401"),
        ("equal: ∪, B", of(Fuse, equal), one(equal), "1201"),
        ("equal: ∩, A", of(Common, equal), one(post()), "1021"),
        (
            "beside: ∪, ∩",
            of(Fuse, beside()),
            of(Common, beside()),
            "1201",
        ),
        (
            "beside: ∪, −",
            of(Fuse, beside()),
            of(Cut, beside()),
            "1101",
        ),
        (
            "beside: −, ∩",
            of(Cut, beside()),
            of(Common, beside()),
            "1110",
        ),
        (
            "beside: −, −",
            of(Cut, beside()),
            with(beside(), &[(Cut, post())]),
            "2110",
        ),
        ("beside: ∪, B", of(Fuse, beside()), one(beside()), "1101"),
        ("beside: −, B", of(Cut, beside()), one(beside()), "1110"),
        ("beside: ∩, A", of(Common, beside()), one(post()), "1011"),
    ];
    for (name, a, b, want) in &rows {
        assert_eq!(said(name, a, b, None), *want, "{name}");
    }
    // A strap from the rod round to the post, clear of the curve's top.
    let strap = [
        (Fuse, through),
        (Fuse, Prim::Box([1.5, -0.1, 0.5], [2.5, 0.1, 1.8])),
        (Fuse, Prim::Box([0.9, -0.1, 0.5], [2.5, 0.1, 1.0])),
    ];
    assert_eq!(
        said(
            "strapped",
            &with(post(), &strap),
            &of(Common, through),
            Some(RejectReason::NonManifoldResultEdge),
        ),
        "1-01"
    );
}

fn turned(axis: Axis, deg: i128) -> Isometry {
    Isometry::rotation(Rotation {
        axis,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(deg)).expect("an angle"),
    })
}

/// The box from `lo` to `hi` turned by 30° about each of `about`, its turned planes with no world
/// statement.
fn turned_box(m: &mut Model, at: [V; 2], about: &[Axis]) -> Handle<Solid> {
    box_turned(m, at, about, false)
}

/// [`turned_box`], the turns stated or not.
fn box_turned(m: &mut Model, [lo, hi]: [V; 2], about: &[Axis], stated: bool) -> Handle<Solid> {
    let flat = cuboid(m, lo, hi);
    about.iter().fold(flat, |s, &axis| {
        if stated {
            return crate::transform::transform(m, s, &turned(axis, 30)).expect("turns");
        }
        crate::fixtures::turned_past_statement(m, s, axis, 30, [Rat::from_int(0); 3])
    })
}

/// **A box whose faces have no world statement, clear of a solid whose own cylinders meet or round it** —
/// each cylinder is read filled in the box's planes, which no named point of the curve is on. A plain rod is
/// refused the second, the fourth and the last of these too. With the turns stated every one is built.
#[test]
fn a_turned_box_clear_of_a_solid_whose_own_cylinders_meet() {
    use BoolKind::{Cut, Fuse};
    let tube = |more| {
        let tube = [(Cut, along(Z, [0.0, 0.0, -1.0], 1.0, 8.0)), more];
        with(along(Z, [0.0; 3], 2.0, 6.0), &tube)
    };
    let mut all = bodies();
    all.extend([
        (
            "a hole through the cap",
            with(post(), &[(Cut, along(X, [-2.0, 0.1, 3.8], 0.5, 4.0))]),
        ),
        (
            "bossed tube",
            tube((Fuse, along(X, [1.2, 0.0, 3.0], 0.5, 3.0))),
        ),
        (
            "tube bored through",
            tube((Cut, along(X, [-3.0, 0.0, 3.0], 0.5, 6.0))),
        ),
    ]);
    let off = [[5.0, 0.0, 0.0], [6.0, 1.0, 1.0]];
    let over = [[-0.2, -0.1, 7.0], [0.2, 0.15, 7.5]];
    let round = [[-9.0; 3], [9.0; 3]];
    let boxes: [([V; 2], &[Axis], bool); 7] = [
        (off, &[Axis::Z], false),
        (off, &[Axis::X], false),
        (off, &[Axis::X, Axis::Z], false),
        (over, &[Axis::Z], false),
        (over, &[Axis::X, Axis::Z], false),
        (round, &[Axis::Z], true),
        (round, &[Axis::X], true),
    ];
    let of = |name: &str| match name {
        "tee" | "blind" | "equal cross" | "bossed tube" => "2110 -110 2110 -110 2110 1011 1011",
        "equal common" => "2110 2110 2110 -110 2110 10-1 10-1",
        "eight" | "grooved" => "2110 -110 -110 -110 2110 10-1 10-1",
        "lens" => "2110 -110 -110 2110 2110 10-1 10-1",
        // Which corner's ray tells the box from the rod goes by the planes' numbers, and the operands' order
        // gives those.
        "a hole through the cap" => "2110 -110 (2-)110 -110 2110 1011 10-1",
        _ => "2110 -110 2110 -110 2110 1011 10-1",
    };
    let row = |name: &str, a: &Body| {
        let mut m = Model::new();
        let whole = a.build(&mut m);
        let whole = nacre_props::mass_props(&m, whole).expect("props").volume;
        for (stated, refusal, want) in [
            (false, Some(RejectReason::CylinderGateUndecided), of(name)),
            (true, None, "2110 2110 2110 2110 2110 1011 1011"),
        ] {
            let said = boxes.map(|(at, about, holds)| {
                let both = if holds { whole } else { 0.0 };
                let name = format!("{name}, {at:?} about {about:?}, stated: {stated}");
                said_of(&name, both, refusal, |m| {
                    (a.build(m), box_turned(m, at, about, stated))
                })
            });
            assert_eq!(said.join(" "), want, "{name}, stated: {stated}");
        }
    };
    std::thread::scope(|s| {
        for (name, a) in &all {
            s.spawn(move || row(name, a));
        }
    });
}

/// **A box no plane of which has a world statement, in the hollow four rods leave of a block, is refused** —
/// each rod filled takes the hollow's edge away and none reaches its middle, so a face there would read
/// the filled rods as nothing at all; past the block's end the box is clear of what they close in.
#[test]
fn a_turned_box_in_the_hollow_of_four_rods_is_refused() {
    let ends = [[10.5, 0.0], [-10.5, 0.0], [0.0, 10.5], [0.0, -10.5]];
    let block = Prim::Box([-0.6, -0.6, -1.0], [0.6, 0.6, 1.0]);
    let hollow = with(
        block,
        &ends.map(|[x, y]| (BoolKind::Cut, along(Z, [x, y, -2.0], 10.0, 4.0))),
    );
    let about = &[Axis::X, Axis::Z];
    let undecided = Some(RejectReason::CylinderGateUndecided);
    for (name, z, both, want) in [
        ("inside", 0.0, 0.4 * 0.25 * 0.4, "----"),
        ("above", 7.0, 0.0, "-110"),
    ] {
        let at = [[-0.2, -0.1, z - 0.2], [0.2, 0.15, z + 0.2]];
        let got = said_of(name, both, undecided, |m| {
            (hollow.build(m), turned_box(m, at, about))
        });
        assert_eq!(got, want, "{name}");
    }
    // A bore down its middle, or a pin, is in a face the rods bound, and clear of them all.
    for kind in [BoolKind::Cut, BoolKind::Fuse] {
        let mut a = hollow.clone();
        a.1.push((kind, along(Z, [0.0, 0.0, -2.0], 0.1, 4.0)));
        let got = said_of("a bore or a pin", 0.0, undecided, |m| {
            let at = [[-0.2, -0.05, 6.8], [0.2, 0.15, 7.2]];
            (a.build(m), turned_box(m, at, &[Axis::Z]))
        });
        assert_eq!(got, "-110", "{kind:?}");
    }
}

/// **A loop inside a face that goes with a filled cylinder goes too, where no two cylinders meet**: a
/// leaning disk's hollow in a block round a pillar, whose ends are inside the disk's.
#[test]
fn a_pillar_in_a_leaning_hollow_goes_with_it() {
    let got = said_of("a pillar", 0.0, None, |m| {
        let disk = Prim::Rod([0.0, 0.0, 4.0], SLANT, Y, 6.0, 5.0);
        let pillar = along(Z, [0.0, 0.0, -5.0], 1.0, 60.0);
        let core = with(disk, &[(BoolKind::Cut, pillar)]).build(m);
        let block = cuboid(m, [-20.0; 3], [20.0; 3]);
        let block = boolean(m, BoolKind::Cut, block, core).expect("the hollow")[0];
        let tool = turned_box(m, [[0.0, 24.0, 3.0], [1.0, 25.0, 5.0]], &[Axis::Z]);
        (block, tool)
    });
    assert_eq!(got, "2110");
}

/// **A cylinder a plane cut in part and another bounds is read neither way** by a class with no world
/// statement: not filled, for the plane's loops would stay open, nor truly, for it would cut the curve.
#[test]
fn a_cylinder_a_flat_and_another_bound_is_undecided() {
    use BoolKind::{Cut, Fuse};
    let rod = |x| along(Z, [x, 0.0, 0.0], 3.0, 10.0);
    let flat = Prim::Box([-9.0, 2.0, -1.0], [9.0, 22.0, 11.0]);
    let at = [[0.0, 12.0, 2.0], [1.0, 13.0, 3.0]];
    for (name, a, want) in [
        ("one", with(rod(0.0), &[(Cut, flat)]), "2110"),
        ("two", with(rod(-2.0), &[(Fuse, rod(2.0))]), "2110"),
        (
            "both",
            with(rod(-2.0), &[(Fuse, rod(2.0)), (Cut, flat)]),
            "----",
        ),
    ] {
        let undecided = Some(RejectReason::CylinderGateUndecided);
        let got = said_of(name, 0.0, undecided, |m| {
            (a.build(m), turned_box(m, at, &[Axis::Z]))
        });
        assert_eq!(got, want, "{name}");
    }
}

/// **A plane that touches a cylinder another's curve crosses, its faces elsewhere**: the pieces of the curve
/// that end on the line of the touch leave it to the axis' side.
#[test]
fn a_plane_touching_a_side_its_own_curve_crosses_is_read() {
    let tool = Body(Prim::Box([1.0, -1.0, 7.0], [2.0, 1.0, 8.0]), Vec::new());
    for (name, a) in bodies() {
        assert_eq!(said(name, &a, &tool, None), "2110", "{name}");
    }
}

/// One side of a profile, from where it starts: straight, or quarter turns about a centre.
#[derive(Clone, Copy)]
enum Side {
    Straight([f64; 2]),
    Arc([f64; 2], [f64; 2], i32),
}

/// A quarter of radius 1, run on past `(0, 1)` by one of radius ½ that touches it from inside.
const CAM: [Side; 4] = [
    Side::Arc([0.0, 0.0], [1.0, 0.0], 1),
    Side::Arc([0.0, 0.5], [0.0, 1.0], 1),
    Side::Straight([-0.5, 0.5]),
    Side::Straight([-0.5, 0.0]),
];

/// The profile `sides` run up to the height `h`.
fn prism(m: &mut Model, sides: &[Side], h: f64) -> Handle<Solid> {
    let lift = |p: [f64; 2]| p.map(|x| Rat::from_decimal(x).expect("a decimal"));
    let (at, edges) = (sides.iter())
        .map(|&side| match side {
            Side::Straight(from) => (lift(from), crate::Edge2d::Line),
            Side::Arc(about, from, turns) => {
                let (edge, _) =
                    crate::arc_turns_rat(lift(about), lift(from), turns).expect("an arc");
                (lift(from), edge)
            }
        })
        .unzip();
    let ring = crate::Ring2d::new(at, edges).expect("a ring");
    let profile = crate::from_paths(vec![ring]).expect("a profile").remove(0);
    let frame = SketchFrame::world(m, Axis::Z);
    let extrude = crate::Operation::Extrude {
        frame,
        profile,
        dist: h,
    };
    match crate::apply(m, &extrude) {
        Ok(crate::OpOutput::Extrude { solid, .. }) => solid,
        other => panic!("{other:?}"),
    }
}

/// **Material that meets on the line two cylinders touch along is two bodies or none**, whichever side of the
/// cylinders it is on: bodies apart elsewhere are built, and one that comes to the line twice is refused, its
/// edge there used four times. The operands' own edges are on the line, and a solid with such an edge is an
/// operand like another.
#[test]
fn material_that_meets_on_a_line_of_touch_is_two_bodies_or_none() {
    use BoolKind::{Cut, Fuse};
    use Side::{Arc, Straight};
    use std::f64::consts::PI;
    let pinched = Some(RejectReason::NonManifoldResultEdge);
    let one = |m: &mut Model, kind, x, y| match boolean(m, kind, x, y).expect("builds")[..] {
        [s] => s,
        ref more => panic!("{} solids", more.len()),
    };
    // [`CAM`]'s mirror image.
    let mac = [
        Arc([0.0, 0.0], [0.0, 1.0], 1),
        Straight([-1.0, 0.0]),
        Straight([0.5, 0.0]),
        Arc([0.0, 0.5], [0.5, 0.5], 1),
    ];
    let got = said_of("the two", 1.0 + PI / 4.0, None, |m| {
        (prism(m, &CAM, 2.0), prism(m, &mac, 2.0))
    });
    assert_eq!(got, "1111");
    // The line is an edge of one operand alone, and the other's side runs through it.
    let got = said_of("the rod round it", 0.625 * PI + 0.5, None, |m| {
        (prism(m, &CAM, 2.0), along(Z, [0.0; 3], 1.0, 2.0).build(m))
    });
    assert_eq!(got, "1011");
    let foot = |m: &mut Model, s, on: bool| {
        let foot = cuboid(m, [-0.6, -1.0, 0.0], [0.6, 0.2, 2.0]);
        if on { one(m, Fuse, s, foot) } else { s }
    };
    for (on, both, want) in [
        ([false, false], 0.0, "2110"),
        ([true, false], 0.04, "-111"),
        ([true, true], 2.88, "-111"),
    ] {
        let got = said_of("what each has alone", both, pinched, |m| {
            let (a, b) = (prism(m, &CAM, 2.0), prism(m, &mac, 2.0));
            let right = one(m, Cut, a, b);
            let (a, b) = (prism(m, &CAM, 2.0), prism(m, &mac, 2.0));
            let left = one(m, Cut, b, a);
            (foot(m, right, on[0]), foot(m, left, on[1]))
        });
        assert_eq!(got, want, "{on:?}");
    }
    // A plate whose edge runs over a round end between two round hollows, and the same turned over: the end
    // of one is in a hollow of the other, and the two ends touch.
    let bump = [
        Straight([-1.0, -0.5]),
        Straight([1.0, -0.5]),
        Arc([1.0, 0.5], [1.0, 0.0], -1),
        Arc([0.0, 0.5], [0.5, 0.5], 2),
        Arc([-1.0, 0.5], [-0.5, 0.5], -1),
        Straight([-1.0, 0.0]),
    ];
    let up = |m: &mut Model| {
        let (a, b) = (prism(m, &bump, 2.0), prism(m, &bump, 2.0));
        let by = Isometry::translation([1, 0, 0].map(Rat::from_int));
        let b = crate::transform::transform(m, b, &by).expect("moves");
        one(m, Fuse, a, b)
    };
    let down = |m: &mut Model| {
        let up = up(m);
        let up = crate::transform::transform(m, up, &turned(Axis::X, 180)).expect("turns");
        let by = Isometry::translation([0, 1, 2].map(Rat::from_int));
        crate::transform::transform(m, up, &by).expect("moves")
    };
    let block = |m: &mut Model| cuboid(m, [-3.0, -3.0, 0.0], [4.0, 4.0, 2.0]);
    let got = said_of("up, down", PI, None, |m| (up(m), down(m)));
    assert_eq!(got, "1112");
    let got = said_of("block less each", 86.0 + PI / 2.0, pinched, |m| {
        let (a, b) = (up(m), down(m));
        let (x, y) = (block(m), block(m));
        (one(m, Cut, x, a), one(m, Cut, y, b))
    });
    assert_eq!(got, "-111");
}

/// **An edge along a rod that ends on another cylinder** climbs the way the points at its ends say: the block
/// is a round end crossed by another, and the prism's three round sides meet its flats.
#[test]
fn a_ruling_edge_ending_on_another_cylinder_climbs_as_its_ends_say() {
    use Side::{Arc, Straight};
    let half = [Axis::Z, Axis::X].map(|a| turned(a, 180));
    let moved = |m: &mut Model, s, by: &[Isometry]| {
        by.iter().fold(s, |s, by| {
            crate::transform::transform(m, s, by).expect("moves")
        })
    };
    let slot = [
        Straight([0.0, -0.5]),
        Arc([1.0, 0.0], [1.0, -0.5], 2),
        Straight([1.0, 0.5]),
        Arc([0.0, 0.0], [0.0, 0.5], 2),
    ];
    let wave = [
        Arc([0.0, 0.0], [1.0, 0.0], 2),
        Arc([-0.5, 0.0], [-1.0, 0.0], 2),
        Arc([0.5, 0.0], [0.0, 0.0], -2),
    ];
    let shift =
        |x: [f64; 3]| Isometry::translation(x.map(|x| Rat::from_decimal(x).expect("a decimal")));
    let got = said_of("crossed", 0.0, None, |m| {
        let a = prism(m, &CAM, 1.5);
        let a = moved(m, a, &[half[0], turned(Axis::X, 90)]);
        let b = prism(m, &slot, 2.0);
        let b = moved(m, b, &[half[0], half[1], shift([0.1, 0.0, 0.0])]);
        let [a] = boolean(m, BoolKind::Common, a, b).expect("crosses")[..] else {
            panic!("one solid")
        };
        let c = prism(m, &wave, 1.0);
        (
            a,
            moved(m, c, &[turned(Axis::X, 270), shift([0.0, 0.7, 0.1])]),
        )
    });
    assert_eq!(got, "2110");
}

/// **A straight edge of two cylinders ends at its ends**: a wedge whose own edge crosses the edge's line
/// past them is clear of it.
#[test]
fn a_point_past_the_ends_of_a_ruling_edge_is_not_on_it() {
    let wedge = [[10.0, 0.6], [12.0, 3.0], [10.0, 3.0]];
    let got = said_of("a wedge above", 0.0, None, |m| {
        let rods = with(post(), &[(BoolKind::Fuse, beside())]).build(m);
        (rods, super::pair_contact::zx_prism(m, -5.0, 10.0, wedge))
    });
    assert_eq!(got, "2110");
}

/// **One plane, a side face ending on it from above on one arc and from below on another**: each arc says
/// the side of its own.
#[test]
fn a_side_face_on_both_sides_of_one_plane_ends_on_it_arc_by_arc() {
    use BoolKind::Cut;
    let a = with(
        post(),
        &[
            (Cut, Prim::Box([0.2, -3.0, -1.0], [3.0, 3.0, 2.0])),
            (Cut, Prim::Box([-3.0, -3.0, 2.0], [-0.2, 3.0, 5.0])),
            (Cut, along(Y, [0.55, -3.0, 3.0], 0.15, 6.0)),
        ],
    );
    let on = Body(Prim::Box([-0.1, -3.0, 1.0], [0.1, 3.0, 2.0]), Vec::new());
    let tools = tools();
    let tools = [
        ("in the middle", &on),
        (tools[0].0, &tools[0].1),
        (tools[1].0, &tools[1].1),
    ];
    let said = tools.map(|(tool, b)| said(tool, &a, b, None));
    assert_eq!(said, ["1121", "1111", "1211"]);
}
