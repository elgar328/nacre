use super::*;

/// **The chart's shape, stated from the rule rather than from itself.**
///
/// One normal carries every clause: `n = 3e19 * (1, 2, 3)` is **wide** (a component of `9e19`,
/// whose square leaves `i128`, so an unrescaled `e2` is `None`) and **tilted** (`n_k != 0` for
/// the chosen `k`, without which two of the four clauses below cannot fail).
///
/// **The expected axes are written out by hand from `e1 = ê_k × n`, `e2 = n × e1`, never by calling
/// `of_normal` a second time.** Comparing `of_normal(K·n)` against `of_normal(n)` would let a chart
/// that ignores magnitude entirely (dropping a coordinate — which the walk and the cap witnesses
/// cannot take, nine census rows measured) pass on both sides. An oracle has to come from the
/// inputs.
///
/// Cross-check on `e2`: `n × (ê₀ × n) = |n|²ê₀ − n₀n = 14(1,0,0) − (1,2,3) = (13, −2, −3)`,
/// the same vector the cross product gives — two derivations, one answer.
#[test]
fn the_chart_is_an_orthogonal_in_plane_frame_along_the_normals_own_directions() {
    use nacre_exact::{Orient, Rat, dot_sign_rat, parallel_rat};
    let q = Rat::from_int;
    let k = 30_000_000_000_000_000_000i128; // 3e19
    let n = [q(k), q(2 * k), q(3 * k)];
    let chart = Chart2dRat::of_normal(&n)
        .expect("a wide normal is a rescale away from a chart, not a refusal");
    let (e1, e2) = chart.axes();
    for (got, want, name) in [
        (e1, [q(0), q(-3), q(2)], "e1 = ê₀ × n"),
        (e2, [q(13), q(-2), q(-3)], "e2 = n × e1"),
    ] {
        assert!(
            parallel_rat(got, &want) && dot_sign_rat(got, &want) == Orient::Positive,
            "{name}: {got:?} is not along {want:?}"
        );
        assert_eq!(
            dot_sign_rat(got, &n),
            Orient::Zero,
            "{name} is a direction *in* the plane, and `ring_interior_candidates` walks it as one"
        );
    }
    assert_eq!(
        dot_sign_rat(e1, e2),
        Orient::Zero,
        "the frame is orthogonal (not orthonormal), which is what makes `axes`' sentence — \
             the parity walks its ray along e1 — true of the world and not just of the chart"
    );
}

/// **A polygon on a plane no chart stands on is read** — the plane's own coordinates
/// ([`plane_polygon_side`]) form nothing that could leave `Rat`. The normal `n = (a, 0, c)` with
/// `a = 2⁶⁴ + 1` and `c = 2⁶⁴ + 13` (coprime, so already primitive) has `e₂ = n × (ê₀ × n) =
/// (c², 0, −ac)` past `i128`, so [`Chart2dRat::of_normal`] is `None` there. The ring is the square
/// `[0, 2]²` in plane coordinates `(u, v)`, the corner `u·(c, 0, −a) + v·(0, 1, 0)` on the plane
/// through the origin; the expected sides are read off `(u, v)`: inside, outside, on a side, on a
/// corner, level with two corners on either side of the square, and past a corner. The same
/// square on the plane `(3, 0, 5)`, where the chart stands, answers alike.
#[test]
fn a_polygon_on_a_plane_with_a_wide_normal_is_read() {
    use nacre_exact::Rat;
    use nacre_geom::intersect::RingSide::{Inside, OnBoundary, Outside};
    let cases = [
        ([1, 1], Inside),
        ([3, 1], Outside),
        ([2, 1], OnBoundary),
        ([2, 2], OnBoundary),
        ([2, -1], Outside),
        ([2, 3], Outside),
        ([0, 3], Outside),
    ];
    for (a, c, wide) in [((1i128 << 64) + 1, (1i128 << 64) + 13, true), (3, 5, false)] {
        let q = Rat::from_int;
        let plane = [q(a), q(0), q(c), q(0)];
        assert_eq!(
            Chart2dRat::of_normal(&[plane[0], plane[1], plane[2]]).is_none(),
            wide,
            "a = {a}: whether the chart stands"
        );
        let at = |[u, v]: [i128; 2]| [q(u * c), q(v), q(-u * a)];
        let corners: Vec<_> = [[0, 0], [2, 0], [2, 2], [0, 2]].map(at).into();
        for (uv, want) in cases {
            assert_eq!(
                plane_polygon_side(&plane, &at(uv), &corners),
                Some(want),
                "a = {a}, (u, v) = {uv:?}"
            );
        }
    }
}

/// **A polygon reads alike in its plane's own coordinates and in the class chart** — inside,
/// outside and on the boundary are invariant under any injective linear map of the plane, and
/// dropping a coordinate whose normal component is nonzero is one. Six normals take the dropped
/// coordinate through `k = 0, 1, 2` and put a zero component in each place; on each, a square and
/// an L with a reflex corner are built along the chart's own axes, so that every row of a
/// half-step lattice meets corners on the chart's ray, and every lattice point is asked both ways.
#[test]
fn a_polygon_reads_alike_in_its_plane_and_in_the_chart() {
    use nacre_exact::Rat;
    use nacre_geom::intersect::point_in_ring_2d_rat;
    let q = Rat::from_int;
    let mut seen = [0usize; 3];
    for n in [
        [q(0), q(0), q(1)],
        [q(0), q(2), q(3)],
        [q(1), q(2), q(0)],
        [q(2), q(0), q(5)],
        [q(1), q(2), q(3)],
        [q(-3), q(4), Rat::new(7, 2).unwrap()],
    ] {
        let chart = Chart2dRat::of_normal(&n).expect("a chart");
        let (e1, e2) = chart.axes();
        let (e1, e2) = (*e1, *e2);
        let plane = [n[0], n[1], n[2], q(0)];
        // The plane through the origin, so every point built on its axes lies on it.
        let at = |x: Rat, y: Rat| -> [Rat; 3] {
            core::array::from_fn(|k| {
                x.checked_mul(e1[k])
                    .unwrap()
                    .checked_add(y.checked_mul(e2[k]).unwrap())
                    .unwrap()
            })
        };
        for ring in [
            &[[0, 0], [4, 0], [4, 4], [0, 4]][..],
            &[[0, 0], [4, 0], [4, 2], [2, 2], [2, 4], [0, 4]][..],
        ] {
            let corners: Vec<_> = ring.iter().map(|c| at(q(c[0]), q(c[1]))).collect();
            let ring2: Vec<_> = corners.iter().map(|c| chart.project(c).unwrap()).collect();
            for i in -2..=10 {
                for j in -2..=10 {
                    let p = at(Rat::new(i, 2).unwrap(), Rat::new(j, 2).unwrap());
                    let in_chart = point_in_ring_2d_rat(chart.project(&p).unwrap(), &ring2);
                    assert_eq!(
                        plane_polygon_side(&plane, &p, &corners),
                        Some(in_chart),
                        "{n:?} at ({i}, {j})/2"
                    );
                    seen[in_chart as usize] += 1;
                }
            }
        }
    }
    assert!(
        seen.iter().all(|&s| s > 0),
        "every side is on the sweep: {seen:?}"
    );
}
