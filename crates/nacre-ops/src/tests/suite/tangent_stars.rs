//! **Every way two solids meet a line a cylinder is touched along** — by a wall, by a cylinder beside
//! it or by one round it. The material round the line is four regions, the lens inside the cylinder,
//! the wedge on each side of it and the far side of what touches it, and a solid holds some of them.
//! Two solids are run through every operation over every
//! pair of sets, and the answer is told by the regions the result keeps, not by the kernel: its
//! lumps joined across the regions' shared sides, a pair of opposite regions kept alone in one lump
//! being the body that touches itself.

use super::scoreboard::{Op, run};
use super::*;
use nacre_exact::Rat;

const LENS: u8 = 1;
const WEDGE: u8 = 2;
const FAR: u8 = 4;
const OTHER_WEDGE: u8 = 8;
const REGIONS: [u8; 4] = [LENS, WEDGE, FAR, OTHER_WEDGE];
const ALL: u8 = LENS | WEDGE | FAR | OTHER_WEDGE;

/// What touches the cylinder of radius 1 about `(−1, 0)` along the line over the origin.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Against {
    /// The wall `x = 0`.
    Wall,
    /// The cylinder of radius 1 about `(1, 0)`.
    Beside,
    /// The cylinder of radius 3 about `(−3, 0)`.
    Round,
}
use Against::{Beside, Round, Wall};

/// The heights the prisms start and end at.
const HEIGHTS: [f64; 6] = [-1.0, 0.0, 0.5, 1.0, 1.5, 2.0];
const LAYERS: usize = HEIGHTS.len() - 1;

/// The region's area. The lens is the unit disk about `(−1, 0)`. Against the wall a wedge is what the
/// square `[−1, 0] × [0, 1]` holds outside the disk, or its mirror in `y = 0`, and the far side the box
/// `[0, 2] × [−1, 1]`. Beside another disk a wedge is what `[−1, 1] × [0, 1]` holds outside the two,
/// and the far side that disk. Inside a disk of radius 3 a wedge is the quarter of it over
/// `x > −3` and `y > 0` less the box `[−3, −1] × [0, 2]` and the lens, and the far side
/// what `[−3, 1] × [−3, 3]` holds outside that disk.
fn area(against: Against, region: usize) -> f64 {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
    let (wedge, far) = match against {
        Wall => (1.0 - FRAC_PI_4, 4.0),
        Beside => (2.0 - FRAC_PI_2, PI),
        Round => (2.0 * PI - 4.0, 24.0 - 9.0 * FRAC_PI_2),
    };
    [PI, wedge, far, wedge][region]
}

/// The plan of a set of regions that is one lump: the edges with one of its regions on the left
/// and none on the right, chained, a straight run one edge.
fn plan(against: Against, set: u8) -> Profile2d {
    type At = [i128; 2];
    if set == LENS || set == FAR && against == Beside {
        let x = if set == LENS { -1 } else { 1 };
        let ring =
            crate::Ring2d::circle_rat([Rat::from_int(x), Rat::from_int(0)], Rat::from_int(1));
        return crate::from_paths(vec![ring.expect("a circle")])
            .expect("one ring")
            .remove(0);
    }
    // Left region, right region (or none), from, to, the arc's quarter turns (or none) about `(x, 0)`.
    type Side = (u8, u8, At, At, i32, i128);
    let lens: [Side; 3] = [
        (LENS, WEDGE, [0, 0], [-1, 1], 1, -1),
        (LENS, 0, [-1, 1], [-1, -1], 2, -1),
        (LENS, OTHER_WEDGE, [-1, -1], [0, 0], 1, -1),
    ];
    let rest: &[Side] = match against {
        Wall => &[
            (WEDGE, FAR, [0, 0], [0, 1], 0, 0),
            (WEDGE, 0, [0, 1], [-1, 1], 0, 0),
            (FAR, OTHER_WEDGE, [0, 0], [0, -1], 0, 0),
            (OTHER_WEDGE, 0, [-1, -1], [0, -1], 0, 0),
            (FAR, 0, [0, -1], [2, -1], 0, 0),
            (FAR, 0, [2, -1], [2, 1], 0, 0),
            (FAR, 0, [2, 1], [0, 1], 0, 0),
        ],
        Beside => &[
            (WEDGE, FAR, [0, 0], [1, 1], -1, 1),
            (WEDGE, 0, [1, 1], [-1, 1], 0, 0),
            (OTHER_WEDGE, FAR, [1, -1], [0, 0], -1, 1),
            (OTHER_WEDGE, 0, [-1, -1], [1, -1], 0, 0),
            (FAR, 0, [1, -1], [1, 1], 2, 1),
        ],
        Round => &[
            (WEDGE, FAR, [0, 0], [-3, 3], 1, -3),
            (WEDGE, 0, [-3, 3], [-3, 2], 0, 0),
            (WEDGE, 0, [-3, 2], [-1, 2], 0, 0),
            (WEDGE, 0, [-1, 2], [-1, 1], 0, 0),
            (OTHER_WEDGE, FAR, [-3, -3], [0, 0], 1, -3),
            (OTHER_WEDGE, 0, [-1, -1], [-1, -2], 0, 0),
            (OTHER_WEDGE, 0, [-1, -2], [-3, -2], 0, 0),
            (OTHER_WEDGE, 0, [-3, -2], [-3, -3], 0, 0),
            (FAR, 0, [-3, -3], [1, -3], 0, 0),
            (FAR, 0, [1, -3], [1, 3], 0, 0),
            (FAR, 0, [1, 3], [-3, 3], 0, 0),
        ],
    };
    let mut left: Vec<(At, At, i32, i128)> = lens
        .iter()
        .chain(rest)
        .filter(|(l, r, ..)| (set & l != 0) != (set & r != 0))
        .map(|&(l, _, a, b, t, x)| {
            if set & l != 0 {
                (a, b, t, x)
            } else {
                (b, a, -t, x)
            }
        })
        .collect();
    let mut ring = vec![left.remove(0)];
    while let Some(i) = left.iter().position(|e| e.0 == ring[ring.len() - 1].1) {
        ring.push(left.remove(i));
    }
    assert!(left.is_empty(), "set {set}: one ring");
    let way = |&(a, b, t, _): &(At, At, i32, i128)| {
        (t == 0).then(|| [(b[0] - a[0]).signum(), (b[1] - a[1]).signum()])
    };
    let n = ring.len();
    let kept: Vec<_> = (0..n)
        .filter(|&i| way(&ring[i]).is_none() || way(&ring[i]) != way(&ring[(i + n - 1) % n]))
        .map(|i| ring[i])
        .collect();
    let at = |p: At| p.map(Rat::from_int);
    let corners = kept.iter().map(|e| at(e.0)).collect();
    let sides = kept
        .iter()
        .map(|&(from, _, turns, x)| match turns {
            0 => crate::Edge2d::Line,
            _ => {
                crate::arc_turns_rat(at([x, 0]), at(from), turns)
                    .expect("a quarter turn")
                    .0
            }
        })
        .collect();
    crate::from_paths(vec![crate::Ring2d::new(corners, sides).expect("a ring")])
        .expect("one ring")
        .remove(0)
}

/// A solid: prisms over sets of regions, each over its heights, on the plate
/// `[−5, 5] × [−4, 4] × [−1, 0]` or not. `down` states every prism from its top, its axis along
/// `−z`; `turned` is the whole solid half a turn about the `z` axis, the cylinder past the wall.
#[derive(Clone, Copy, Debug)]
struct Stack<'a> {
    against: Against,
    prisms: &'a [(u8, [f64; 2])],
    plate: bool,
    down: bool,
    turned: bool,
}

/// A stack stated upright, its regions those round the line on the wall.
fn upright(prisms: &[(u8, [f64; 2])], plate: bool) -> Stack<'_> {
    Stack {
        against: Wall,
        prisms,
        plate,
        down: false,
        turned: false,
    }
}

/// Which regions are filled over each layer; the fifth is the plate round the four.
type Filled = [[bool; LAYERS]; 5];

impl Stack<'_> {
    fn build(&self, m: &mut Model) -> Handle<Solid> {
        let mut parts: Vec<Handle<Solid>> = self
            .prisms
            .iter()
            .map(|&(set, [z0, z1])| {
                // Down the axis the plan is read mirrored in `y`, which changes the wedges over.
                let (from, set, y) = if self.down {
                    (z1, mirrored(set), -1.0)
                } else {
                    (z0, set, 1.0)
                };
                let x = if self.turned { -1.0 } else { 1.0 };
                let frame = datum_frame(
                    m,
                    SketchPlane::from_axes(
                        Point3::from_array([0.0, 0.0, from]),
                        nacre_math::Vector3::from_array([x, 0.0, 0.0]),
                        nacre_math::Vector3::from_array([0.0, x * y, 0.0]),
                    ),
                );
                let profile = plan(self.against, set);
                let dist = z1 - z0;
                match apply(
                    m,
                    &Operation::Extrude {
                        frame,
                        profile,
                        dist,
                    },
                ) {
                    Ok(OpOutput::Extrude { solid, .. }) => solid,
                    other => panic!("{self:?}: {other:?}"),
                }
            })
            .collect();
        if self.plate {
            parts.push(crate::fixtures::cuboid(
                m,
                [-5.0, -4.0, -1.0],
                [5.0, 4.0, 0.0],
            ));
        }
        let mut whole = parts.remove(0);
        for part in parts {
            let fused = crate::boolean(m, BoolKind::Fuse, whole, part).expect("the stack");
            assert_eq!(fused.len(), 1, "{self:?}");
            whole = fused[0];
        }
        whole
    }

    fn filled(&self) -> Filled {
        std::array::from_fn(|r| {
            std::array::from_fn(|k| {
                self.plate && k == 0
                    || self.prisms.iter().any(|&(set, [z0, z1])| {
                        r < 4 && set & REGIONS[r] != 0 && z0 <= HEIGHTS[k] && HEIGHTS[k + 1] <= z1
                    })
            })
        })
    }
}

/// The opposite regions one lump keeps alone, touching itself along the line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Touch {
    LensAndFar,
    Wedges,
}

/// What the regions kept make of the result: each lump's volume, ascending, or the touch. It joins
/// lumps across shared sides alone and asks each layer alone, so it says nothing of lumps that meet
/// along an edge or at a point between two layers; no pair the tests run leaves such a body.
fn told(against: Against, kept: &Filled) -> Result<Vec<f64>, Touch> {
    const BESIDE: [(usize, usize); 8] = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (0, 4),
        (1, 4),
        (2, 4),
        (3, 4),
    ];
    let mut lump: [[usize; LAYERS]; 5] =
        std::array::from_fn(|r| std::array::from_fn(|k| r * LAYERS + k));
    let mut join = |a: (usize, usize), b: (usize, usize)| {
        if kept[a.0][a.1] && kept[b.0][b.1] {
            let (from, to) = (lump[a.0][a.1], lump[b.0][b.1]);
            for l in lump.iter_mut().flatten().filter(|l| **l == from) {
                *l = to;
            }
        }
    };
    for k in 0..LAYERS {
        for (a, b) in BESIDE {
            join((a, k), (b, k));
        }
        for r in 0..5 {
            if k + 1 < LAYERS {
                join((r, k), (r, k + 1));
            }
        }
    }
    for k in 0..LAYERS {
        let alone = |a: usize, b: usize| {
            (0..4).all(|r| kept[r][k] == (r == a || r == b)) && lump[a][k] == lump[b][k]
        };
        if alone(0, 2) {
            return Err(Touch::LensAndFar);
        }
        if alone(1, 3) {
            return Err(Touch::Wedges);
        }
    }
    let mut volumes = std::collections::BTreeMap::<usize, f64>::new();
    for r in 0..5 {
        for k in 0..LAYERS {
            if kept[r][k] {
                let plate = 80.0 - (0..4).map(|r| area(against, r)).sum::<f64>();
                let section = if r < 4 { area(against, r) } else { plate };
                *volumes.entry(lump[r][k]).or_default() += section * (HEIGHTS[k + 1] - HEIGHTS[k]);
            }
        }
    }
    let mut volumes: Vec<f64> = volumes.into_values().collect();
    volumes.sort_by(f64::total_cmp);
    Ok(volumes)
}

/// Run `a op b` and hold it to [`told`]; the touch and the name it is refused by, if it is one.
/// The wedges share an edge, used four times, where the line can be drawn, and are one face's where it
/// ends inside the wall — between two cylinders it always can. The lens and the far side alone share
/// none, and the refusal says where on the line they touch; against the wall that place is not asked,
/// since an edge of the wall's face elsewhere on the line may be found first.
fn hold(a: &Stack<'_>, op: Op, b: &Stack<'_>) -> Option<(Touch, RejectReason)> {
    let label = format!("{a:?} {op:?} {b:?}");
    let (fa, fb) = (a.filled(), b.filled());
    let kept: Filled = std::array::from_fn(|r| {
        std::array::from_fn(|k| {
            let (a, b) = (fa[r][k], fb[r][k]);
            match op {
                Op::Fuse => a || b,
                Op::CutAb => a && !b,
                Op::CutBa => b && !a,
                Op::Common => a && b,
            }
        })
    });
    assert_eq!(a.against, b.against);
    let want = told(a.against, &kept);
    let mut m = Model::new();
    let (x, y) = (a.build(&mut m), b.build(&mut m));
    match (run(&mut m, op, x, y), &want) {
        (Err(BoolError::Rejected { reason, at }), &Err(touch)) => {
            let edge = reason == RejectReason::NonManifoldResultEdge;
            let on_the_line = matches!(
                at,
                Some(crate::RejectWhere::Point(p)) if matches!(p.as_array(), [0.0, 0.0, _])
            );
            assert!(
                match touch {
                    Touch::Wedges if edge => true,
                    Touch::Wedges if a.against != Wall => false,
                    _ => {
                        reason == RejectReason::SelfTouchingResult
                            && (on_the_line || a.against == Wall)
                    }
                },
                "{label}: {touch:?}, {reason:?} at {at:?}"
            );
            Some((touch, reason))
        }
        (Ok(bodies), Ok(w)) => {
            assert!(nacre_validate::validate(&m).is_empty(), "{label}");
            let mut volumes: Vec<f64> = bodies
                .iter()
                .map(|&s| nacre_props::mass_props(&m, s).expect("props").volume)
                .collect();
            volumes.sort_by(f64::total_cmp);
            assert!(
                volumes.len() == w.len()
                    && volumes.iter().zip(w).all(|(v, w)| (v - w).abs() < 1e-9),
                "{label}: {volumes:?}, told {w:?}"
            );
            None
        }
        (got, _) => panic!("{label}: {got:?}, told {want:?}"),
    }
}

/// How the solids over every pair of sets answer against each other, over every operation: built,
/// refused for the lens and the far side, for the wedges in one face, and for the wedges on an edge. The
/// first over `[0, 2]` alone and the second over its middle, or over all of it, or the first on the
/// plate and the second over its lower half, so the first's own regions join past what the second
/// leaves: each a set of regions in one lump (all but the empty one and the two pairs of opposites).
/// What a boolean leaves is told
/// by the regions alone, whichever of the two solids each face on the line is of — the wall whole
/// in one and the lateral in the other, or a half of each in both. On the plate the second is stated
/// from its top, its cylinder's axis against the first's, and both are turned half round.
/// Beside a cylinder, of two pairs that mirror each other in `y = 0` one is run.
fn every_pair(against: Against) -> [[usize; 4]; 3] {
    let sets: Vec<u8> = (1..=ALL)
        .filter(|&s| s != LENS | FAR && s != WEDGE | OTHER_WEDGE)
        .collect();
    let once = |a: u8, b: u8| against == Wall || (a, b) <= (mirrored(a), mirrored(b));
    let row = |a: u8, plate: bool, over: [f64; 2]| {
        let mut counts = [0; 4];
        for (&b, op) in sets.iter().flat_map(|b| OPS.map(|op| (b, op))) {
            if !once(a, b) {
                continue;
            }
            let (a, b) = ([(a, [0.0, 2.0])], [(b, over)]);
            let a = Stack {
                against,
                turned: plate,
                ..upright(&a, plate)
            };
            let b = Stack {
                against,
                down: plate,
                turned: plate,
                ..upright(&b, false)
            };
            let answer = match hold(&a, op, &b) {
                None => 0,
                Some((Touch::LensAndFar, _)) => 1,
                Some((Touch::Wedges, RejectReason::SelfTouchingResult)) => 2,
                Some((Touch::Wedges, _)) => 3,
            };
            counts[answer] += 1;
        }
        counts
    };
    [(false, [0.5, 1.5]), (true, [0.0, 1.0]), (false, [0.0, 2.0])].map(|(plate, over)| {
        std::thread::scope(|scope| {
            let row = &row;
            let rows: Vec<_> = sets
                .iter()
                .map(|&a| scope.spawn(move || row(a, plate, over)))
                .collect();
            rows.into_iter().fold([0; 4], |all, one| {
                let one = one.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
                std::array::from_fn(|i| all[i] + one[i])
            })
        })
    })
}

/// The set with the wedges exchanged: its mirror image in `y = 0`.
fn mirrored(set: u8) -> u8 {
    set & (LENS | FAR)
        | if set & WEDGE != 0 { OTHER_WEDGE } else { 0 }
        | if set & OTHER_WEDGE != 0 { WEDGE } else { 0 }
}

const OPS: [Op; 4] = [Op::Fuse, Op::CutAb, Op::CutBa, Op::Common];

/// **Every pair of solids round a wall's tangent line** answers as its regions do.
#[test]
fn every_pair_of_solids_round_a_tangent_line_answers_as_its_regions_do() {
    assert_eq!(
        every_pair(Wall),
        [[672, 2, 1, 1], [668, 4, 1, 3], [676, 0, 0, 0]]
    );
}

/// **Every pair of solids round the line two cylinders beside each other touch along** answers as its
/// regions do.
#[test]
fn every_pair_of_solids_between_two_cylinders_answers_as_its_regions_do() {
    assert_eq!(
        every_pair(Beside),
        [[385, 1, 0, 2], [382, 3, 0, 3], [388, 0, 0, 0]]
    );
}

/// **Every pair of solids round the line a cylinder touches one inside it along** answers as its
/// regions do.
#[test]
fn every_pair_of_solids_round_a_cylinder_in_another_answers_as_its_regions_do() {
    assert_eq!(
        every_pair(Round),
        [[385, 1, 0, 2], [382, 3, 0, 3], [388, 0, 0, 0]]
    );
}

/// **Which body the faces on the stretch are of, where both surfaces have faces of two** — the
/// surfaces' faces do not say whether the lens and the far side are one body, so the faces on the
/// stretch are asked. Two bodies: a lens on the stretch, with a wedge above it that carries a face of
/// each surface — clear of the stretch, or from its very end — and a far side from below. One: a plate under the three regions, less the wedge below
/// and all four above it, which cuts a second body off. Every way up the two solids can be stated, and
/// either first.
#[test]
fn the_faces_on_the_stretch_say_whether_the_two_sides_are_one_body() {
    let lenses = [1.5, 1.0].map(|from| [(LENS, [0.5, from]), (LENS | WEDGE, [from, 2.0])]);
    let far = [(FAR, [0.0, 1.0])];
    let (three, less) = (
        [(LENS | WEDGE | FAR, [0.0, 2.0])],
        [(WEDGE, [0.0, 1.0]), (ALL, [1.0, 1.5])],
    );
    for against in [Wall, Beside, Round] {
        for [down, other] in [[false, false], [true, false], [false, true], [true, true]] {
            let stack = |prisms, plate, down| Stack {
                against,
                down,
                ..upright(prisms, plate)
            };
            for lens in &lenses {
                let (a, b) = (stack(lens, false, down), stack(&far, false, other));
                assert_eq!(hold(&a, Op::Fuse, &b), None);
                assert_eq!(hold(&b, Op::Fuse, &a), None);
            }
            let (a, b) = (stack(&three, true, down), stack(&less, false, other));
            let touch = Some((Touch::LensAndFar, RejectReason::SelfTouchingResult));
            assert_eq!(hold(&a, Op::CutAb, &b), touch);
            assert_eq!(hold(&b, Op::CutBa, &a), touch);
        }
    }
}

/// **A solid whose two cylinders on the line are stated opposite ways up** — a wedge is a box less a rod
/// and less, or within, another, each rod stated up or down. The two wedges are two bodies, whichever ways each
/// of them states its own; a wedge that joins the lens to the far side leaves them touching where a
/// part of it is taken out, and two bodies where all of it is.
#[test]
fn a_wedge_between_cylinders_stated_opposite_ways() {
    let volume = |m: &Model, s: Handle<Solid>| nacre_props::mass_props(m, s).expect("props").volume;
    let rod = |m: &mut Model, x: f64, r: f64, [z0, z1]: [f64; 2], down: bool| {
        let (z, d) = if down { (z1, -1.0) } else { (z0, 1.0) };
        let foot = Point3::from_array([x, 0.0, z]);
        let axis = nacre_math::Vector3::from_array([0.0, 0.0, d]);
        crate::fixtures::cylinder(m, foot, axis, r, z1 - z0).solid
    };
    let largest = |m: &Model, solids: Vec<Handle<Solid>>| {
        let by = |a: &Handle<Solid>, b: &Handle<Solid>| volume(m, *a).total_cmp(&volume(m, *b));
        solids.into_iter().max_by(by).expect("a body")
    };
    for against in [Beside, Round] {
        let (x, r) = if against == Beside {
            (1.0, 1.0)
        } else {
            (-3.0, 3.0)
        };
        // The wedge on the longer side of `y = 0`.
        let wedge = |m: &mut Model, [y0, y1]: [f64; 2], [z0, z1]: [f64; 2], down: [bool; 2]| {
            let past = [z0 - 1.0, z1 + 1.0];
            let block = crate::fixtures::cuboid(m, [-0.45, y0, z0], [0.45, y1, z1]);
            let lens = rod(m, -1.0, 1.0, past, down[0]);
            let beside = crate::boolean(m, BoolKind::Cut, block, lens).expect("less the lens");
            let (beside, other) = (largest(m, beside), rod(m, x, r, past, down[1]));
            let kind = if against == Beside {
                BoolKind::Cut
            } else {
                BoolKind::Common
            };
            let wedges = crate::boolean(m, kind, beside, other).expect("the wedges");
            largest(m, wedges)
        };
        let ways = [[false, false], [true, false], [false, true], [true, true]];
        let mixed = ways[1..].iter().map(|&a| (a, ways[0]));
        for (a, b) in ways.into_iter().map(|a| (a, a)).chain(mixed) {
            let at = format!("{against:?}, {a:?}, {b:?}");
            let mut m = Model::new();
            let one = wedge(&mut m, [-0.2, 0.6], [0.0, 2.0], a);
            let two = wedge(&mut m, [-0.6, 0.2], [0.5, 1.5], b);
            let want = [volume(&m, two), volume(&m, one)];
            let mut got: Vec<f64> = crate::boolean(&mut m, BoolKind::Fuse, one, two)
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .into_iter()
                .map(|s| volume(&m, s))
                .collect();
            got.sort_by(f64::total_cmp);
            assert_eq!(nacre_validate::validate(&m), [], "{at}");
            assert!(
                got.len() == 2 && got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-9),
                "{at}: {got:?}, {want:?}"
            );

            for (y1, z, bodies) in [(0.35, [0.5, 1.5], None), (0.8, [-0.5, 2.5], Some(2))] {
                let mut m = Model::new();
                let lens = rod(&mut m, -1.0, 1.0, [0.0, 2.0], a[0]);
                let far = if against == Beside {
                    rod(&mut m, x, r, [0.0, 2.0], a[1])
                } else {
                    let block = crate::fixtures::cuboid(&mut m, [-6.5, -3.4, 0.0], [0.9, 3.7, 2.0]);
                    let bore = rod(&mut m, x, r, [-1.0, 3.0], a[1]);
                    crate::boolean(&mut m, BoolKind::Cut, block, bore).expect("a bore")[0]
                };
                let mut whole = wedge(&mut m, [-0.2, 0.6], [0.0, 2.0], a);
                for part in [lens, far] {
                    let fused = crate::boolean(&mut m, BoolKind::Fuse, whole, part);
                    whole = fused.expect("the three")[0];
                }
                let less = wedge(&mut m, [-0.2, y1], z, b);
                match (crate::boolean(&mut m, BoolKind::Cut, whole, less), bodies) {
                    (Ok(out), Some(n)) => assert_eq!(out.len(), n, "{at}"),
                    (Err(BoolError::Rejected { reason, .. }), None) => {
                        assert_eq!(reason, RejectReason::SelfTouchingResult, "{at}");
                    }
                    (got, _) => panic!("{at}: {got:?}, told {bodies:?}"),
                }
            }
        }
    }
}

/// **What a boolean leaves on the line is an operand like another** — bodies whose own edge the two
/// cylinders touch along, and pairs that touch with none, each run again against a box and a rod over
/// the line, and against rods whose own side runs along it: the volumes satisfy the identities of the
/// four operations. What is refused is a third cylinder along an operand's own edge, by one name where
/// it reaches an end of the edge and by another inside it.
#[test]
fn a_result_on_the_line_is_an_operand() {
    let volume = |m: &Model, s: &[Handle<Solid>]| -> f64 {
        let of = |&s: &_| nacre_props::mass_props(m, s).expect("props").volume;
        s.iter().map(of).sum()
    };
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Tool {
        Box,
        /// Of the radius about `(0, y)`, over the heights.
        Rod(f64, f64, [f64; 2]),
    }
    let tools = [
        Tool::Box,
        Tool::Rod(0.5, 0.1, [0.7, 3.7]),
        Tool::Rod(0.4, 0.4, [0.7, 3.7]),
        Tool::Rod(0.4, 0.4, [0.75, 1.25]),
    ];
    for against in [Beside, Round] {
        // The last says whether the line is an edge of the bodies.
        for (a, op, b, bodies, edge) in [
            (WEDGE, Op::Fuse, OTHER_WEDGE, 2, true),
            (LENS, Op::Fuse, FAR, 2, false),
            (ALL, Op::CutAb, LENS, 1, false),
            (ALL, Op::CutAb, WEDGE | LENS, 1, true),
        ] {
            for (body, tool) in (0..bodies).flat_map(|i| tools.map(|t| (i, t))) {
                let refused = match tool {
                    Tool::Rod(0.4, _, [_, 1.25]) if edge => Some(RejectReason::CylinderPairContact),
                    Tool::Rod(0.4, ..) if edge => Some(RejectReason::CylinderPairEdge),
                    _ => None,
                };
                let build = |m: &mut Model| {
                    let (a, b) = ([(a, [0.0, 2.0])], [(b, [0.5, 1.5])]);
                    let of = |prisms| Stack {
                        against,
                        ..upright(prisms, false)
                    };
                    let (a, b) = (of(&a).build(m), of(&b).build(m));
                    let out = run(m, op, a, b).expect("the first");
                    assert_eq!(out.len(), bodies);
                    let up = nacre_math::Vector3::from_array([0.0, 0.0, 1.0]);
                    let tool = match tool {
                        Tool::Rod(r, y, [z0, z1]) => {
                            let foot = Point3::from_array([0.0, y, z0]);
                            crate::fixtures::cylinder(m, foot, up, r, z1 - z0).solid
                        }
                        Tool::Box => {
                            crate::fixtures::cuboid(m, [-0.45, -0.35, 0.25], [0.55, 0.65, 1.25])
                        }
                    };
                    (out[body], tool)
                };
                let at = format!("{against:?}, {a} {op:?} {b}, body {body}, {tool:?}");
                let mut whole = [0.0; 2];
                let got = OPS.map(|op| {
                    let mut m = Model::new();
                    let (x, y) = build(&mut m);
                    whole = [volume(&m, &[x]), volume(&m, &[y])];
                    match run(&mut m, op, x, y) {
                        Ok(out) => {
                            assert_eq!(nacre_validate::validate(&m), [], "{at}, {op:?}");
                            Some(volume(&m, &out))
                        }
                        Err(BoolError::Rejected { reason, .. }) => {
                            assert_eq!(Some(reason), refused, "{at}, {op:?}");
                            None
                        }
                        Err(e) => panic!("{at}, {op:?}: {e:?}"),
                    }
                });
                match got {
                    [Some(f), Some(ab), Some(ba), Some(k)] if refused.is_none() => {
                        let [x, y] = whole;
                        for (got, want) in [(f, x + y - k), (ab, x - k), (ba, y - k)] {
                            assert!((got - want).abs() < 1e-9, "{at}: {got}, {want}");
                        }
                    }
                    [None, None, None, None] => {}
                    got => panic!("{at}: {got:?}"),
                }
            }
        }
    }
}

/// **Which body the faces on the line are of, where the wall's plane holds faces of two** — the
/// lens and the far side joined by the plate, and above them a box whose side lies in the wall's
/// plane too, cut off from both. The wall's class has a face of each body, so the bodies of the
/// classes' faces do not say whether the two lumps are one: the faces on the stretch do.
#[test]
fn a_second_body_on_the_walls_plane_does_not_hide_the_touch() {
    let a = [(LENS | FAR | OTHER_WEDGE, [0.0, 1.0]), (FAR, [1.0, 2.0])];
    let a = upright(&a, true);
    let b = [
        (OTHER_WEDGE, [0.0, 1.0]),
        (LENS | WEDGE | FAR | OTHER_WEDGE, [1.0, 1.5]),
    ];
    let b = upright(&b, false);
    assert_eq!(
        hold(&a, Op::CutAb, &b),
        Some((Touch::LensAndFar, RejectReason::SelfTouchingResult))
    );
}

/// **A tunnel round a column that touches its walls** — the block `[−3, 3]² × [0, 2]` less what the
/// tunnel `[−4, 4] × [−1/2, 1/2] × [1/2, 3/2]` keeps beside the rod of radius `1/2` about the `z`
/// axis, one half after the other. The first cut leaves the wall of the tunnel's half and half of
/// the rod's side ending on each line; the second leaves the other halves, and the column then
/// touches both walls from inside the block it stands in — the same body as the bored block with
/// the rod put back in, refused by the same name.
#[test]
fn a_column_left_standing_in_its_tunnel_touches_the_walls() {
    let build = |m: &mut Model| {
        (
            crate::fixtures::cuboid(m, [-3.0, -3.0, 0.0], [3.0, 3.0, 2.0]),
            crate::fixtures::cuboid(m, [-4.0, -0.5, 0.5], [4.0, 0.5, 1.5]),
            crate::fixtures::cylinder(
                m,
                Point3::from_array([0.0, 0.0, 0.0]),
                nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
                0.5,
                2.0,
            )
            .solid,
        )
    };
    let touches = |got: Result<Vec<Handle<Solid>>, BoolError>| {
        assert!(
            matches!(
                got,
                Err(BoolError::Rejected {
                    reason: RejectReason::SelfTouchingResult,
                    at: Some(crate::RejectWhere::Point(p)),
                }) if matches!(p.as_array(), [0.0, y, z] if y.abs() == 0.5 && z == 1.0)
            ),
            "{got:?}"
        );
    };
    let mut m = Model::new();
    let (block, tunnel, rod) = build(&mut m);
    let halves = crate::boolean(&mut m, BoolKind::Cut, tunnel, rod).expect("two halves");
    assert_eq!(halves.len(), 2);
    let first = crate::boolean(&mut m, BoolKind::Cut, block, halves[0]).expect("half a tunnel");
    touches(crate::boolean(&mut m, BoolKind::Cut, first[0], halves[1]));
    let mut m = Model::new();
    let (block, tunnel, rod) = build(&mut m);
    let bored = crate::boolean(&mut m, BoolKind::Cut, block, tunnel).expect("the tunnel");
    touches(crate::boolean(&mut m, BoolKind::Fuse, bored[0], rod));
}

/// **A corner of the body touching its own side face at a tangent line's point is a touch, whatever
/// the material round the line does** — the cut leaves the lens alone, so the line parts nothing,
/// and an arm of the same body reaches the point `(0, 0, 1)` from beside: a
/// triangle in the wall's plane with its corner on the line, swept away from the cylinder and
/// carried on a column of the plate. The answer is refused at that point.
#[test]
fn a_corner_on_the_line_touches_the_side_face_of_its_own_body() {
    let mut m = Model::new();
    let a = [(LENS | WEDGE, [0.0, 2.0])];
    let body = upright(&a, true).build(&mut m);
    let beside = datum_frame(
        &mut m,
        SketchPlane::from_axes(
            Point3::from_array([0.0, 0.0, 0.0]),
            nacre_math::Vector3::from_array([0.0, 1.0, 0.0]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        ),
    );
    let quarters = |p: [i128; 2]| p.map(|x| Rat::new(x, 4).expect("in width"));
    let corners = [[0, 4], [8, 5], [8, 8]].map(quarters).to_vec();
    let triangle = crate::Ring2d::new(corners, vec![crate::Edge2d::Line; 3]).expect("a triangle");
    let profile = crate::from_paths(vec![triangle])
        .expect("one ring")
        .remove(0);
    let arm = match apply(
        &mut m,
        &Operation::Extrude {
            frame: beside,
            profile,
            dist: 1.0,
        },
    ) {
        Ok(OpOutput::Extrude { solid, .. }) => solid,
        other => panic!("{other:?}"),
    };
    let column = crate::fixtures::cuboid(&mut m, [0.3, 1.5, 0.0], [0.9, 1.9, 1.5]);
    let mut whole = body;
    for part in [column, arm] {
        let fused = crate::boolean(&mut m, BoolKind::Fuse, whole, part).expect("the body");
        assert_eq!(fused.len(), 1);
        whole = fused[0];
    }
    let b = [(WEDGE | FAR, [0.0, 1.0]), (WEDGE, [1.0, 2.0])];
    let tool = upright(&b, false).build(&mut m);
    let got = crate::boolean(&mut m, BoolKind::Cut, whole, tool);
    assert!(
        matches!(
            got,
            Err(BoolError::Rejected {
                reason: RejectReason::SelfTouchingResult,
                at: Some(crate::RejectWhere::Point(p)),
            }) if p.as_array() == [0.0, 0.0, 1.0]
        ),
        "{got:?}"
    );
}

/// Boxes and rods along `z`, fused in order to one body: a box by its two corners, a rod by its
/// foot and height, of radius 1.
fn body(m: &mut Model, boxes: &[[[f64; 3]; 2]], rods: &[([f64; 3], f64)]) -> Handle<Solid> {
    let mut parts: Vec<Handle<Solid>> = Vec::new();
    for &[lo, hi] in boxes {
        parts.push(crate::fixtures::cuboid(m, lo, hi));
    }
    for &(foot, height) in rods {
        let up = nacre_math::Vector3::from_array([0.0, 0.0, 1.0]);
        let foot = Point3::from_array(foot);
        parts.push(crate::fixtures::cylinder(m, foot, up, 1.0, height).solid);
    }
    let mut whole = parts.remove(0);
    for part in parts {
        let fused = crate::boolean(m, BoolKind::Fuse, whole, part).expect("the body");
        assert_eq!(fused.len(), 1);
        whole = fused[0];
    }
    whole
}

/// The result's bodies' volumes, ascending, in either operand order.
fn builds(kind: BoolKind, build: impl Fn(&mut Model) -> [Handle<Solid>; 2], want: &[f64]) {
    for swapped in [false, true] {
        let mut m = Model::new();
        let [mut a, mut b] = build(&mut m);
        if swapped {
            (a, b) = (b, a);
        }
        let bodies = crate::boolean(&mut m, kind, a, b);
        let bodies = bodies.unwrap_or_else(|e| panic!("swapped {swapped}: {e:?}"));
        assert!(nacre_validate::validate(&m).is_empty(), "swapped {swapped}");
        let mut volumes: Vec<f64> = bodies
            .iter()
            .map(|&s| nacre_props::mass_props(&m, s).expect("props").volume)
            .collect();
        volumes.sort_by(f64::total_cmp);
        assert!(
            volumes.len() == want.len()
                && volumes.iter().zip(want).all(|(v, w)| (v - w).abs() < 1e-9),
            "swapped {swapped}: {volumes:?}, want {want:?}"
        );
    }
}

/// **Two cylinders tangent to one wall are two lines** — the wall `x = 0` of a block, a rod inside
/// it at `y = 3` and a rod outside it at `y = −3`, one body by a bar over the block's top. What the
/// block and that body share is the inner rod alone, over the block's height.
#[test]
fn two_cylinders_on_one_wall_are_two_lines() {
    let build = |m: &mut Model| {
        [
            body(m, &[[[-3.0, -6.0, 0.0], [0.0, 6.0, 2.0]]], &[]),
            body(
                m,
                &[[[-2.0, -4.0, 2.5], [2.0, 4.0, 3.0]]],
                &[([1.0, -3.0, 0.0], 3.0), ([-1.0, 3.0, 0.0], 3.0)],
            ),
        ]
    };
    builds(BoolKind::Common, build, &[2.0 * std::f64::consts::PI]);
}

/// **Which lateral face lies on the stretch, where the cylinder holds faces of two bodies** — a box
/// whose side lies on the wall carries, on an arm past the line's stretch, another piece of the same
/// cylinder; the rod standing beside the box touches it along the line alone. The box's body has a
/// lateral face of the cylinder too, so the classes' faces do not say the two are apart: the face on
/// the stretch does. The piece below the stretch and above it, for either comes first among the
/// faces; above, a round hole in the box touches the line at the middle of the stretch, the very point
/// the faces are asked at, so the box's own wall cannot be read there and answers by being the only
/// one left.
#[test]
fn another_piece_of_the_cylinder_past_the_stretch_joins_nothing() {
    use std::f64::consts::PI;
    let rod = |m: &mut Model| body(m, &[], &[([-1.0, 0.0, 0.0], 2.0)]);
    builds(
        BoolKind::Fuse,
        |m| {
            let boxes = [
                [[0.0, -1.0, -1.5], [1.0, 1.0, 2.0]],
                [[-1.5, -0.5, -1.5], [1.0, 0.5, -1.0]],
            ];
            [body(m, &boxes, &[([-1.0, 0.0, -2.0], 0.5)]), rod(m)]
        },
        &[2.0 * PI, 7.75 + PI / 2.0],
    );
    builds(
        BoolKind::Fuse,
        |m| {
            let boxes = [
                [[0.0, -1.0, 0.0], [1.0, 1.0, 3.5]],
                [[-1.5, -0.5, 3.0], [1.0, 0.5, 3.5]],
            ];
            let held = body(m, &boxes, &[([-1.0, 0.0, 3.5], 0.5)]);
            let across = nacre_math::Vector3::from_array([1.0, 0.0, 0.0]);
            let foot = Point3::from_array([0.0, 0.25, 1.0]);
            let hole = crate::fixtures::cylinder(m, foot, across, 0.25, 0.5).solid;
            let bored = crate::boolean(m, BoolKind::Cut, held, hole).expect("the hole");
            [bored[0], rod(m)]
        },
        &[2.0 * PI, 7.75 + PI / 2.0 - PI / 32.0],
    );
}

/// **Each stretch of one side face along the line is asked** — a rod whose window cuts its side on
/// the line in two, `[0, 1]` and `[2, 3]`, and a box whose side lies on the wall from `z = 1.5` up:
/// only the upper stretch has the wall beside it. A bar under both joins the rod and the box, so the
/// body touches itself there.
#[test]
fn the_second_stretch_of_a_side_face_is_asked() {
    for swapped in [false, true] {
        let mut m = Model::new();
        let rod = body(&mut m, &[], &[([-1.0, 0.0, 0.0], 3.0)]);
        let window = crate::fixtures::cuboid(&mut m, [-0.5, -2.0, 1.0], [1.0, 2.0, 2.0]);
        let mut a = crate::boolean(&mut m, BoolKind::Cut, rod, window).expect("the window")[0];
        for [lo, hi] in [
            [[-1.5, -0.25, -1.0], [-1.0, 0.25, 0.25]],
            [[-1.5, -0.25, -2.0], [2.0, 0.25, -1.0]],
        ] {
            let bar = crate::fixtures::cuboid(&mut m, lo, hi);
            a = crate::boolean(&mut m, BoolKind::Fuse, a, bar).expect("the bar")[0];
        }
        let boxes = [
            [[0.0, -1.0, 1.5], [2.0, 1.0, 4.0]],
            [[1.5, -0.25, -1.0], [2.0, 0.25, 4.0]],
        ];
        let mut b = body(&mut m, &boxes, &[]);
        if swapped {
            (a, b) = (b, a);
        }
        let got = crate::boolean(&mut m, BoolKind::Fuse, a, b);
        assert!(
            matches!(
                got,
                Err(BoolError::Rejected {
                    reason: RejectReason::SelfTouchingResult,
                    at: Some(crate::RejectWhere::Point(p)),
                }) if p.as_array() == [0.0, 0.0, 2.5]
            ),
            "swapped {swapped}: {got:?}"
        );
    }
}
