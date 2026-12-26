//! The points three cylinders share.

use super::*;

/// The six orders of three.
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// [`triple_points`], with every point held to be on the three, each once, and to be the same points
/// whatever order the three are asked in.
fn shared(c: [&CylinderRat; 3]) -> Option<Vec<[NumDef; 3]>> {
    let [first, rest @ ..] = ORDERS.map(|[i, j, k]| triple_points(c[i], c[j], c[k]));
    let Some(points) = &first else {
        assert!(rest.iter().all(Option::is_none));
        return None;
    };
    for (i, p) in points.iter().enumerate() {
        for c in c {
            let side = cylinder_radial_side_stated(p, &c.origin(), &c.dir(), c.r2());
            assert_eq!(side, Orient::Zero, "a point off a cylinder");
        }
        assert!(
            points[..i].iter().all(|q| !same_point(p, q)),
            "a point twice"
        );
    }
    for other in rest {
        let other = other.expect("points in every order");
        assert_eq!(other.len(), points.len());
        assert!(
            points
                .iter()
                .all(|p| other.iter().any(|q| same_point(p, q)))
        );
    }
    first
}

fn are(c: [&CylinderRat; 3], want: &[[NumDef; 3]]) {
    let got = shared(c).expect("points");
    assert_eq!(
        got.len(),
        want.len(),
        "{:?}",
        got.iter().map(f3).collect::<Vec<_>>()
    );
    assert!(want.iter().all(|p| got.iter().any(|q| same_point(p, q))));
}

/// **Three cylinders' points by hand**: the eight corners of a cube on three of one radius, the
/// points of a pair that touches itself and of a parallel pair, a touch from outside, and none.
#[test]
fn three_cylinders_share_the_points_they_do() {
    let (x, y, z) = ([1, 0, 0], [0, 1, 0], [0, 0, 1]);
    let o = [0; 3];
    let corners: Vec<[NumDef; 3]> = (0..8)
        .map(|i| [0, 1, 2].map(|k| int(if i >> k & 1 == 1 { 1 } else { -1 })))
        .collect();
    are(
        [&cyl(o, z, x, 2), &cyl(o, x, y, 2), &cyl(o, y, z, 2)],
        &corners,
    );
    let (post, bar) = (cyl(o, z, x, 1), cyl(o, x, y, 1));
    // Along the post through `(1, 0)` and `(0, 1)`; the post and the bar cross themselves over the
    // second.
    are(
        [&post, &bar, &cyl([1, 1, 0], z, x, 1)],
        &[[0, 1, 0], [1, 0, 1], [1, 0, -1]].map(|p| p.map(int)),
    );
    // On `z = x` it is `(x − 2)² + (x − 1)² = 1` at `x = 1` and `x = 2`; on `z = −x`, nowhere.
    are(
        [&post, &bar, &cyl([2, 0, 1], y, x, 1)],
        &[[1, 0, 1].map(int)],
    );
    // Touching the post along the ruling the bar crosses at its ends.
    are(
        [&post, &bar, &cyl([2, 0, 0], z, x, 1)],
        &[[1, 0, 1], [1, 0, -1]].map(|p| p.map(int)),
    );
    are([&post, &bar, &cyl([9, 0, 0], y, x, 1)], &[]);
    // The post in the bar: no two of the quadratics have a real root to share.
    are([&post, &cyl(o, x, y, 9), &cyl([0, 0, 9], y, x, 1)], &[]);
}

/// **No list where what is shared is no list of points**: a cylinder stated twice, and three along
/// one axis.
#[test]
fn a_shared_curve_is_not_a_list_of_points() {
    let (x, y, z) = ([1, 0, 0], [0, 1, 0], [0, 0, 1]);
    let (post, bar) = (cyl([0; 3], z, x, 1), cyl([0; 3], x, y, 1));
    let again = cyl([0, 0, 5], [0, 0, -3], y, 1);
    assert!(shared([&post, &again, &bar]).is_none());
    let beside = [cyl([1, 0, 0], z, x, 1), cyl([0, 1, 0], z, x, 1)];
    assert!(shared([&post, &beside[0], &beside[1]]).is_none());
}

/// **Every point is found, on the ruling and the branch it is on**: over a cell of the chart whose
/// two ends cut the second cylinder twice, a branch comes out of the third as often as it goes in,
/// by the third's own equation in `f64` — so an odd number of the points are there where its ends
/// are on two sides of the third, and an even number where they are on one. A point where it only
/// touches the third, the three normals in one plane, is on a cell that is not asked.
#[test]
fn the_points_are_where_a_branch_goes_through_the_third() {
    let corpus = corpus();
    let (mut odd, mut many, mut touched, mut found) = (0, 0, 0, 0);
    // One kind follows another every sixty rows.
    for (n, case) in corpus.iter().enumerate().step_by(3) {
        let third = &corpus[(n + 61) % corpus.len()].c1;
        let (c0, c1) = (&case.c0, &case.c1);
        let Some(points) = triple_points(c0, c1, third) else {
            assert_eq!(case.kind, "parallel", "row {n}");
            continue;
        };
        for p in &points {
            for c in [c0, c1, third] {
                let side = cylinder_radial_side_stated(p, &c.origin(), &c.dir(), c.r2());
                assert_eq!(side, Orient::Zero, "row {n}: a point off a cylinder");
            }
        }
        found += points.len();
        if case.kind == "parallel" {
            continue;
        }
        let (o, m, e1, e2) = frame_f64(c0);
        let r = c0.r2().narrow().expect("a small radius").to_f64().sqrt();
        let (oc, mc) = (
            third.origin().map(Rat::to_f64),
            third.dir().map(Rat::to_f64),
        );
        let rc = third.r2().narrow().expect("a small radius").to_f64();
        // How far out of the third, as a part of its radius squared.
        let out = |theta: f64, h: f64| {
            let w: [f64; 3] = core::array::from_fn(|k| {
                o[k] + r * (theta.cos() * e1[k] + theta.sin() * e2[k]) + h * m[k] - oc[k]
            });
            let across = fcross(w, mc);
            fdot(across, across) / fdot(mc, mc) / rc - 1.0
        };
        let touches = |p: [f64; 3]| {
            let [a, b, c] = [c0, c1, third].map(|c| {
                let (o, m, ..) = frame_f64(c);
                let w: [f64; 3] = core::array::from_fn(|k| p[k] - o[k]);
                let along = fdot(w, m) / fdot(m, m);
                let n: [f64; 3] = core::array::from_fn(|k| w[k] - along * m[k]);
                n.map(|x| x / fdot(n, n).sqrt())
            });
            fdot(a, fcross(b, c)).abs() < 1e-7
        };
        let at: Vec<(f64, f64, bool)> = points
            .iter()
            .map(|p| {
                let w = core::array::from_fn(|k| f3(p)[k] - o[k]);
                (angle(p, c0), fdot(w, m) / fdot(m, m), touches(f3(p)))
            })
            .collect();
        let cells = 720;
        let theta = |i: usize| (i as f64 + 0.317) / f64::from(cells) * core::f64::consts::TAU;
        for i in 0..cells as usize - 1 {
            let ends = [theta(i), theta(i + 1)];
            if ends.map(|t| cuts_twice(c0, c1, t)) != [Some(true); 2] {
                continue;
            }
            let heights = ends.map(|t| heights_f64(c0, c1, t));
            for upper in [0, 1] {
                let sides = [0, 1].map(|e| out(ends[e], heights[e][upper]));
                if sides.iter().any(|s| s.abs() < 1e-6) {
                    continue;
                }
                let on: Vec<_> = at
                    .iter()
                    .filter(|(t, ..)| ends[0] < *t && *t < ends[1])
                    .filter(|(t, h, _)| {
                        let both = heights_f64(c0, c1, *t);
                        (both[upper] - h).abs() < (both[1 - upper] - h).abs()
                    })
                    .collect();
                if on.iter().any(|(.., touch)| *touch) {
                    touched += 1;
                    continue;
                }
                let here = on.len();
                let through = (sides[0] > 0.0) != (sides[1] > 0.0);
                assert_eq!(here % 2 == 1, through, "row {n}, cell {i}, upper {upper}");
                odd += usize::from(through);
                many += usize::from(here > 1);
            }
        }
    }
    assert!(odd > 100, "{odd} {many} {touched} {found}");
}
