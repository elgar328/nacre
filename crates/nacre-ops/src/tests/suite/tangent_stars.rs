//! **Every way two solids meet a wall's tangent line on a cylinder** — the material round the line
//! is four regions, the lens inside the cylinder, the wedge on each side of it and the far side of
//! the wall, and a solid holds some of them. Two solids are run through every operation over every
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

/// The heights the prisms start and end at.
const HEIGHTS: [f64; 6] = [-1.0, 0.0, 0.5, 1.0, 1.5, 2.0];
const LAYERS: usize = HEIGHTS.len() - 1;

/// The region's area: the unit disk about `(−1, 0)`; what the square `[−1, 0] × [0, 1]` holds
/// outside it, and its mirror in `y = 0`; the box `[0, 2] × [−1, 1]`.
fn area(region: usize) -> f64 {
    use std::f64::consts::{FRAC_PI_4, PI};
    [PI, 1.0 - FRAC_PI_4, 4.0, 1.0 - FRAC_PI_4][region]
}

/// The plan of a set of regions that is one lump: the edges with one of its regions on the left
/// and none on the right, chained, a straight run one edge.
fn plan(set: u8) -> Profile2d {
    type At = [i128; 2];
    if set == LENS {
        let ring =
            crate::Ring2d::circle_rat([Rat::from_int(-1), Rat::from_int(0)], Rat::from_int(1));
        return crate::from_paths(vec![ring.expect("a circle")])
            .expect("one ring")
            .remove(0);
    }
    // Left region, right region (or none), from, to, the arc's quarter turns (or none).
    let edges: [(u8, u8, At, At, i32); 10] = [
        (LENS, WEDGE, [0, 0], [-1, 1], 1),
        (LENS, 0, [-1, 1], [-1, -1], 2),
        (LENS, OTHER_WEDGE, [-1, -1], [0, 0], 1),
        (WEDGE, FAR, [0, 0], [0, 1], 0),
        (WEDGE, 0, [0, 1], [-1, 1], 0),
        (FAR, OTHER_WEDGE, [0, 0], [0, -1], 0),
        (OTHER_WEDGE, 0, [-1, -1], [0, -1], 0),
        (FAR, 0, [0, -1], [2, -1], 0),
        (FAR, 0, [2, -1], [2, 1], 0),
        (FAR, 0, [2, 1], [0, 1], 0),
    ];
    let mut left: Vec<(At, At, i32)> = edges
        .into_iter()
        .filter(|(l, r, ..)| (set & l != 0) != (set & r != 0))
        .map(|(l, _, a, b, t)| if set & l != 0 { (a, b, t) } else { (b, a, -t) })
        .collect();
    let mut ring = vec![left.remove(0)];
    while let Some(i) = left.iter().position(|e| e.0 == ring[ring.len() - 1].1) {
        ring.push(left.remove(i));
    }
    assert!(left.is_empty(), "set {set}: one ring");
    let way = |&(a, b, t): &(At, At, i32)| {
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
        .map(|&(from, _, turns)| match turns {
            0 => crate::Edge2d::Line,
            _ => {
                crate::arc_turns_rat(at([-1, 0]), at(from), turns)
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
/// `[−3, 3] × [−2, 2] × [−1, 0]` or not. `down` states every prism from its top, its axis along
/// `−z`; `turned` is the whole solid half a turn about the `z` axis, the cylinder past the wall.
#[derive(Clone, Copy, Debug)]
struct Stack<'a> {
    prisms: &'a [(u8, [f64; 2])],
    plate: bool,
    down: bool,
    turned: bool,
}

/// A stack stated upright.
fn upright(prisms: &[(u8, [f64; 2])], plate: bool) -> Stack<'_> {
    Stack {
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
                let mirrored = set & (LENS | FAR)
                    | if set & WEDGE != 0 { OTHER_WEDGE } else { 0 }
                    | if set & OTHER_WEDGE != 0 { WEDGE } else { 0 };
                let (from, set, y) = if self.down {
                    (z1, mirrored, -1.0)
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
                let profile = plan(set);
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
                [-3.0, -2.0, -1.0],
                [3.0, 2.0, 0.0],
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
fn told(kept: &Filled) -> Result<Vec<f64>, Touch> {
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
                let plate = 24.0 - (0..4).map(area).sum::<f64>();
                let section = if r < 4 { area(r) } else { plate };
                *volumes.entry(lump[r][k]).or_default() += section * (HEIGHTS[k + 1] - HEIGHTS[k]);
            }
        }
    }
    let mut volumes: Vec<f64> = volumes.into_values().collect();
    volumes.sort_by(f64::total_cmp);
    Ok(volumes)
}

/// Run `a op b` and hold it to [`told`]; the touch and the name it is refused by, if it is one.
/// The lens and the far side alone share no edge; the wedges share one that four faces use where
/// the line can be drawn, and are one face's where it ends inside the wall.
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
    let want = told(&kept);
    let mut m = Model::new();
    let (x, y) = (a.build(&mut m), b.build(&mut m));
    match (run(&mut m, op, x, y), &want) {
        (Err(BoolError::Rejected { reason, .. }), &Err(touch)) => {
            assert!(
                reason == RejectReason::SelfTouchingResult
                    || touch == Touch::Wedges && reason == RejectReason::NonManifoldResultEdge,
                "{label}: {touch:?}, {reason:?}"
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

/// **Every pair of solids round the line** — the first over `[0, 2]` alone and the second over its
/// middle, or the first on the plate and the second over its lower half, so the first's own regions
/// join past what the second leaves: each a set of regions in one lump (all but the empty one and
/// the two pairs of opposites). What a boolean leaves is told
/// by the regions alone, whichever of the two solids each face on the line is of — the wall whole
/// in one and the lateral in the other, or a half of each in both. On the plate the second is stated
/// from its top, its cylinder's axis against the first's, and both are turned half round.
#[test]
fn every_pair_of_solids_round_a_tangent_line_answers_as_its_regions_do() {
    let sets: Vec<u8> = (1..16)
        .filter(|&s| s != LENS | FAR && s != WEDGE | OTHER_WEDGE)
        .collect();
    let count = |plate: bool, over: [f64; 2]| {
        let mut counts = [0; 4];
        let cells = sets
            .iter()
            .flat_map(|&a| sets.iter().map(move |&b| (a, b)))
            .flat_map(|(a, b)| [Op::Fuse, Op::CutAb, Op::CutBa, Op::Common].map(|op| (a, op, b)));
        for (a, op, b) in cells {
            let (a, b) = ([(a, [0.0, 2.0])], [(b, over)]);
            let a = Stack {
                turned: plate,
                ..upright(&a, plate)
            };
            let b = Stack {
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
    assert_eq!(count(false, [0.5, 1.5]), [672, 2, 1, 1]);
    assert_eq!(count(true, [0.0, 1.0]), [668, 4, 1, 3]);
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
