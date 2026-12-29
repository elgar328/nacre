//! **A block touching a shaft another cylinder has been through** — the shaft of radius 5 about `z`,
//! `|z| ≤ 20`, with one hole along `x` or a boss on it, against blocks with a wall on `x = 5`, whose
//! line of contact the hole's or the boss's curve ends the lateral on.
//!
//! The blocks stand outside the wall (`[5, 8]`) and inside it (`[2, 5]`), across the line
//! (`y ∈ [−7, 7]`) and beside it (`y ∈ [½, 7]`, whose wall does not reach the line), over heights that
//! miss the curve, hold it, stand within it, cross one side of it, run past both ends of the shaft and
//! cross its top.
//!
//! **The volumes are derived**: over a `y`, body and block meet in `x`-intervals on the two parts of the
//! height the tool's circle makes, so each common part is one integral ([`common`]). The body counts are
//! the kernel's.

use super::one_sided_notch::four;
use super::scoreboard::{OPS, run};
use super::*;
use std::f64::consts::PI;

/// The tool along `x`: the `y` and `z` of its axis, its radius, and whether it cuts or joins.
#[derive(Clone, Copy)]
struct Tool {
    at: [f64; 2],
    r: f64,
    cuts: bool,
    /// Whether the shaft has a shoulder first: the corner `[0, 5] × [−5, 0]` filled to its length, whose
    /// face on `x = 5` ends on the line.
    shoulder: bool,
}

const HEIGHTS: [[f64; 2]; 6] = [
    [10.0, 15.0],
    [-4.0, 4.0],
    [-1.0, 1.0],
    [0.5, 8.0],
    [-25.0, 25.0],
    [17.5, 23.0],
];

/// `|[a, b] ∩ [c, d]|`.
fn meet([a, b]: [f64; 2], [c, d]: [f64; 2]) -> f64 {
    (b.min(d) - a.max(c)).max(0.0)
}

/// **The volume the shaft with `tool` shares with the box `x × y × z`.** Over a `y` the shaft is
/// `|x| ≤ s = √(25 − y²)`, out to `x = 5` on a shoulder; within the tool's circle a hole leaves nothing of it, and a boss, from the axis
/// out to `x = 9`, leaves `[−s, 9]`. The integrand is smooth between the places its parts begin and end,
/// where it runs as a square root; `y = (1 − cos t)/2` across each piece takes that out.
fn common(tool: Tool, x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> f64 {
    let z = [z[0].max(-20.0), z[1].min(20.0)];
    let mut at = vec![y[0].max(-5.0), y[1].min(5.0), 0.0];
    let mut both = |c: f64, h2: f64| {
        if h2 >= 0.0 {
            at.extend([c - h2.sqrt(), c + h2.sqrt()]);
        }
    };
    x.iter().for_each(|e| both(0.0, 25.0 - e * e));
    both(tool.at[0], tool.r * tool.r);
    z.iter()
        .for_each(|e| both(tool.at[0], tool.r * tool.r - (e - tool.at[1]).powi(2)));
    let (lo, hi) = (at[0], at[1]);
    at.retain(|v| (lo..=hi).contains(v));
    at.sort_by(f64::total_cmp);
    let area = |v: f64| {
        let s = (25.0 - v * v).max(0.0).sqrt();
        let h = (tool.r * tool.r - (v - tool.at[0]).powi(2)).max(0.0).sqrt();
        let within = meet(z, [tool.at[1] - h, tool.at[1] + h]);
        let there = if tool.cuts { 0.0 } else { meet(x, [-s, 9.0]) };
        let out = if tool.shoulder && v < 0.0 { 5.0 } else { s };
        within * there + (z[1] - z[0] - within) * meet(x, [-s, out])
    };
    let n = 400;
    at.windows(2)
        .map(|p| {
            let half = (p[1] - p[0]) / 2.0;
            (0..=n)
                .map(|i| {
                    let t = PI * f64::from(i) / f64::from(n);
                    let w = match i {
                        0 => 1.0,
                        _ if i == n => 1.0,
                        _ if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    };
                    w * area(p[0] + half * (1.0 - t.cos())) * half * t.sin()
                })
                .sum::<f64>()
                * PI
                / f64::from(3 * n)
        })
        .sum()
}

/// Every block against the shaft with `tool`, a line for each wall and width, a word for each of
/// [`HEIGHTS`] and a character for each of [`OPS`]: the bodies built, valid and at their derived volume,
/// or `s` for a result that touches itself.
fn cells(tool: Tool) -> Vec<String> {
    let whole = [-50.0, 50.0];
    let body_volume = common(tool, whole, whole, whole);
    let mut out = Vec::new();
    for (side, x) in [("outside", [5.0, 8.0]), ("inside", [2.0, 5.0])] {
        for (width, y) in [("across", [-7.0, 7.0]), ("beside", [0.5, 7.0])] {
            let words = HEIGHTS.map(|z| {
                let block = (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]);
                let wants = four(body_volume, block, common(tool, x, y, z));
                let mut word = String::new();
                for (op, want) in OPS.into_iter().zip(wants) {
                    let label = format!("{side} {width}, z = {z:?}, {op:?}");
                    let mut m = Model::new();
                    let mut shaft = crate::fixtures::cylinder_with_seam(
                        &mut m,
                        Point3::from_array([0.0, 0.0, -20.0]),
                        Vector3::from_array([0.0, 0.0, 1.0]),
                        Vector3::from_array([0.0, -1.0, 0.0]),
                        5.0,
                        40.0,
                    )
                    .solid;
                    if tool.shoulder {
                        let (lo, hi) = ([0.0, -5.0, -20.0], [5.0, 0.0, 20.0]);
                        let corner = crate::fixtures::cuboid(&mut m, lo, hi);
                        shaft = crate::boolean(&mut m, BoolKind::Fuse, shaft, corner)
                            .expect("the shoulder")[0];
                    }
                    let (from, length, kind) = if tool.cuts {
                        (-9.0, 18.0, BoolKind::Cut)
                    } else {
                        (0.0, 9.0, BoolKind::Fuse)
                    };
                    let bar = crate::fixtures::cylinder_with_seam(
                        &mut m,
                        Point3::from_array([from, tool.at[0], tool.at[1]]),
                        Vector3::from_array([1.0, 0.0, 0.0]),
                        Vector3::from_array([0.0, 0.0, 1.0]),
                        tool.r,
                        length,
                    )
                    .solid;
                    let a = crate::boolean(&mut m, kind, shaft, bar).expect("the body")[0];
                    let b = crate::fixtures::cuboid(&mut m, [x[0], y[0], z[0]], [x[1], y[1], z[1]]);
                    word.push(match run(&mut m, op, a, b) {
                        Ok(bodies) => {
                            let got = built_volume(&m, &bodies, bodies.len(), &label);
                            assert!(
                                (got - want).abs() < 1e-9 * (body_volume + block),
                                "{label}: {got} vs {want}"
                            );
                            char::from_digit(bodies.len() as u32, 10).expect("under ten bodies")
                        }
                        Err(BoolError::Rejected { reason, .. }) => match reason {
                            RejectReason::SelfTouchingResult
                            | RejectReason::NonManifoldResultEdge
                            | RejectReason::NonManifoldVertex => 's',
                            _ => panic!("{label}: {reason:?}"),
                        },
                        Err(e) => panic!("{label}: {e:?}"),
                    });
                }
                word
            });
            out.push(words.join(" "));
        }
    }
    out
}

#[test]
fn a_block_touches_a_shaft_with_a_hole_through_its_axis() {
    let got = cells(Tool {
        at: [0.0, 0.0],
        r: 2.0,
        cuts: true,
        shoulder: false,
    });
    assert_eq!(
        got,
        [
            "2110 2110 2110 2110 2110 2110",
            "2110 2110 2110 2110 2110 2110",
            "1121 11s1 1112 11s1 11s1 11s1",
            "1111 1111 1111 1111 1111 1111"
        ]
    );
}

#[test]
fn a_block_touches_a_shaft_with_a_hole_beside_its_axis() {
    let got = cells(Tool {
        at: [1.0, 0.0],
        r: 3.0,
        cuts: true,
        shoulder: false,
    });
    assert_eq!(
        got,
        [
            "2110 2110 2110 2110 2110 2110",
            "2110 2110 2110 2110 2110 2110",
            "1121 11s1 1112 11s1 11s1 11s1",
            "1111 1111 1111 1111 1111 1111"
        ]
    );
}

#[test]
fn a_block_touches_a_shaft_with_a_hole_through_its_rim() {
    let got = cells(Tool {
        at: [0.0, 19.0],
        r: 2.0,
        cuts: true,
        shoulder: false,
    });
    assert_eq!(
        got,
        [
            "2110 2110 2110 2110 2110 2110",
            "2110 2110 2110 2110 2110 2110",
            "1121 1121 1121 1121 11s1 1112",
            "1111 1111 1111 1111 1111 1111"
        ]
    );
}

#[test]
fn a_block_touches_a_shaft_with_a_boss() {
    let got = cells(Tool {
        at: [0.0, 0.0],
        r: 2.0,
        cuts: false,
        shoulder: false,
    });
    assert_eq!(
        got,
        [
            "2110 s211 1121 s111 s211 2110",
            "2110 1111 1111 1111 1111 2110",
            "1121 1221 1121 1121 12s1 11s1",
            "1111 1111 1111 1111 1111 1111"
        ]
    );
}

/// The shoulder's face on `x = 5` ends on the line, and the hole's circle on that face at a point of the
/// line: a corner of the plane that touches the shaft and the two cylinders.
#[test]
fn a_block_touches_a_shaft_whose_shoulder_ends_on_the_line() {
    let got = cells(Tool {
        at: [0.0, 0.0],
        r: 2.0,
        cuts: true,
        shoulder: true,
    });
    assert_eq!(
        got,
        [
            "1110 1110 1110 1110 1110 1110",
            "2110 2110 2110 2110 2110 2110",
            "1121 1121 1122 1121 1111 1111",
            "1111 1111 1111 1111 1111 1111"
        ]
    );
}

/// **The curve of two cylinders of one radius crosses itself on the line**: the shaft with a boss of
/// radius 5 along `y`, out to `y = 9`, and a block outside `x = 5`, which both cylinders touch. The body's
/// section at `x` is the strip `|y| ≤ s`, `s = √(25 − x²)`, of height 40 and the strip `|z| ≤ s` out to
/// `y = 9`, which share the square `|y|, |z| ≤ s` and more: `1000π + 225π − 1000/3` in all.
#[test]
fn a_block_touches_a_shaft_and_its_boss_of_one_radius() {
    let body_volume = 1225.0 * PI - 1000.0 / 3.0;
    let block = 3.0 * 14.0 * 20.0;
    for first in [true, false] {
        let mut got = String::new();
        for (op, want) in OPS.into_iter().zip(four(body_volume, block, 0.0)) {
            let mut m = Model::new();
            let rod = |m: &mut Model, o: [f64; 3], a: [f64; 3], e: [f64; 3], h: f64| {
                let [a, e] = [a, e].map(Vector3::from_array);
                crate::fixtures::cylinder_with_seam(m, Point3::from_array(o), a, e, 5.0, h).solid
            };
            let up = [0.0, 0.0, 1.0];
            let shaft = rod(&mut m, [0.0, 0.0, -20.0], up, [0.0, -1.0, 0.0], 40.0);
            let boss = rod(&mut m, [0.0; 3], [0.0, 1.0, 0.0], up, 9.0);
            let (a, b) = if first { (shaft, boss) } else { (boss, shaft) };
            let a = crate::boolean(&mut m, BoolKind::Fuse, a, b).expect("the body")[0];
            let b = crate::fixtures::cuboid(&mut m, [5.0, -7.0, -10.0], [8.0, 7.0, 10.0]);
            match run(&mut m, op, a, b) {
                Ok(bodies) => {
                    let v = built_volume(&m, &bodies, bodies.len(), "one radius");
                    assert!(
                        (v - want).abs() < 1e-9 * body_volume,
                        "{op:?}: {v} vs {want}"
                    );
                    got.push(char::from_digit(bodies.len() as u32, 10).expect("under ten bodies"));
                }
                Err(e) => got.push_str(&format!("{e:?}")),
            }
        }
        assert_eq!(got, "2110", "the shaft first: {first}");
    }
}
