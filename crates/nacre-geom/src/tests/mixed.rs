use super::*;
use crate::intersect::{point_in_ring_2d_rat, ring_self_intersection_rat, rings_cross_rat};
use proptest::prelude::*;

fn r(n: i128) -> Rat {
    Rat::from_int(n)
}
fn rq(n: i128, d: i128) -> Rat {
    Rat::new(n, d).unwrap()
}
fn pt(x: i128, y: i128) -> [Rat; 2] {
    [r(x), r(y)]
}
fn arc(cx: i128, cy: i128, radius: i128, ccw: bool) -> RatEdge {
    RatEdge::Arc {
        center: pt(cx, cy),
        r2: r(radius * radius),
        ccw,
    }
}

/// A slot: centres `(0,0)` and `(30,0)`, radius 5, counter-clockwise.
fn slot() -> (Vec<[Rat; 2]>, Vec<RatEdge>) {
    (
        vec![pt(0, -5), pt(30, -5), pt(30, 5), pt(0, 5)],
        vec![
            RatEdge::Line,
            arc(30, 0, 5, true),
            RatEdge::Line,
            arc(0, 0, 5, true),
        ],
    )
}

/// A whole circle of radius 5 about `(cx, cy)`, seam at `+x`.
fn circle(cx: i128, cy: i128, radius: i128, ccw: bool) -> (Vec<[Rat; 2]>, Vec<RatEdge>) {
    (vec![pt(cx + radius, cy)], vec![arc(cx, cy, radius, ccw)])
}

fn mk<'a>(v: &'a [[Rat; 2]], s: &'a [RatEdge]) -> RatRing<'a> {
    RatRing {
        vertices: v,
        segs: s,
    }
}

fn np(p: [Rat; 2]) -> [NumDef; 2] {
    [NumDef::from(p[0]), NumDef::from(p[1])]
}

/// A rational ring as the door takes it: every number a leaf.
fn lift(ring: RatRing<'_>) -> (Vec<[NumDef; 2]>, Vec<Edge2d>) {
    let segs = ring.segs.iter().map(|s| match *s {
        RatEdge::Line => Edge2d::Line,
        RatEdge::Arc { center, r2, ccw } => Edge2d::Arc {
            center: np(center),
            r2: NumDef::from(r2),
            ccw,
        },
    });
    (
        ring.vertices.iter().map(|v| np(*v)).collect(),
        segs.collect(),
    )
}

// The three questions of a rational ring, asked of **both roads and the door** and held to one
// answer: the rational road (which these small numbers never overflow), the stated road on the
// same ring lifted to leaves, and the door that chooses between them. So every fixture below is
// a differential test of the stated road against the road it stands behind.

fn side_of(p: [Rat; 2], ring: RatRing<'_>) -> RingSide {
    let cheap = rat_point_in_ring(p, ring).expect("numbers the rational road holds");
    let (v, s) = lift(ring);
    assert_eq!(
        stated::point_in_ring(&np(p), &v, &s),
        cheap,
        "the stated road"
    );
    assert_eq!(point_in_mixed_ring(&np(p), &MixedRing::new(&v, &s)), cheap);
    cheap
}

fn cross(a: RatRing<'_>, b: RatRing<'_>) -> bool {
    let cheap = rat_rings_cross(a, b).expect("numbers the rational road holds");
    let ((av, a_s), (bv, bs)) = (lift(a), lift(b));
    assert_eq!(
        stated::rings_cross((&av, &a_s), (&bv, &bs)),
        cheap,
        "the stated road"
    );
    assert_eq!(
        mixed_rings_cross(&MixedRing::new(&av, &a_s), &MixedRing::new(&bv, &bs)),
        cheap
    );
    cheap
}

fn self_hit(ring: RatRing<'_>) -> Option<(usize, usize)> {
    let cheap = rat_ring_self_intersection(ring).expect("numbers the rational road holds");
    let (v, s) = lift(ring);
    assert_eq!(
        stated::ring_self_intersection(&v, &s),
        cheap,
        "the stated road"
    );
    assert_eq!(mixed_ring_self_intersection(&MixedRing::new(&v, &s)), cheap);
    cheap
}

#[test]
fn a_whole_circle_classifies_points_by_distance() {
    let (v, s) = circle(0, 0, 5, true);
    let ring = mk(&v, &s);
    assert_eq!(side_of(pt(0, 0), ring), RingSide::Inside);
    assert_eq!(side_of(pt(3, 3), ring), RingSide::Inside);
    assert_eq!(side_of(pt(6, 0), ring), RingSide::Outside);
    assert_eq!(side_of(pt(-7, 1), ring), RingSide::Outside);
    assert_eq!(side_of(pt(5, 0), ring), RingSide::OnBoundary);
    assert_eq!(side_of(pt(3, 4), ring), RingSide::OnBoundary);
    // The probe level with the seam (the ray passes through the seam vertex) and level with
    // the top (a horizontal tangency) — both decided, neither a tie.
    assert_eq!(side_of(pt(-1, 0), ring), RingSide::Inside);
    assert_eq!(side_of(pt(-9, 0), ring), RingSide::Outside);
    assert_eq!(side_of(pt(-1, 5), ring), RingSide::Outside);
    assert_eq!(side_of(pt(1, -5), ring), RingSide::Outside);
    // A clockwise circle is the same set of points.
    let (v2, s2) = circle(0, 0, 5, false);
    let cw = mk(&v2, &s2);
    assert_eq!(side_of(pt(3, 3), cw), RingSide::Inside);
    assert_eq!(side_of(pt(-1, 0), cw), RingSide::Inside);
    assert_eq!(side_of(pt(6, 0), cw), RingSide::Outside);
    assert!(self_hit(cw).is_none());
}

#[test]
fn a_slot_is_simple_and_classifies_its_points() {
    let (v, s) = slot();
    let ring = mk(&v, &s);
    assert_eq!(self_hit(ring), None);
    assert_eq!(side_of(pt(15, 0), ring), RingSide::Inside);
    assert_eq!(side_of(pt(33, 0), ring), RingSide::Inside); // in the round end
    assert_eq!(side_of(pt(-3, 0), ring), RingSide::Inside);
    assert_eq!(side_of(pt(36, 0), ring), RingSide::Outside);
    assert_eq!(side_of(pt(15, 6), ring), RingSide::Outside);
    assert_eq!(side_of(pt(35, 0), ring), RingSide::OnBoundary);
    assert_eq!(side_of(pt(15, 5), ring), RingSide::OnBoundary);
    assert_eq!(side_of(pt(33, 4), ring), RingSide::OnBoundary); // 3-4-5
    // Probes level with the arc ends `y = ±5` (the ray runs along the straight sides'
    // line): the half-open rule decides them.
    assert_eq!(side_of(pt(-10, 5), ring), RingSide::Outside);
    assert_eq!(side_of(pt(-10, -5), ring), RingSide::Outside);
    assert_eq!(side_of(pt(-2, 0), ring), RingSide::Inside);
    // Level with the centres: the ray crosses the left arc once and the right arc once.
    assert_eq!(side_of(pt(-6, 0), ring), RingSide::Outside);
}

#[test]
fn a_rounded_rectangle_is_simple_and_its_fillet_arcs_are_tangent_junctions() {
    // 40 × 20 with r = 5 at every corner: four lines, four quarter arcs, all ccw.
    let v = vec![
        pt(5, 0),
        pt(35, 0),
        pt(40, 5),
        pt(40, 15),
        pt(35, 20),
        pt(5, 20),
        pt(0, 15),
        pt(0, 5),
    ];
    let s = vec![
        RatEdge::Line,
        arc(35, 5, 5, true),
        RatEdge::Line,
        arc(35, 15, 5, true),
        RatEdge::Line,
        arc(5, 15, 5, true),
        RatEdge::Line,
        arc(5, 5, 5, true),
    ];
    let ring = mk(&v, &s);
    assert_eq!(self_hit(ring), None);
    assert_eq!(side_of(pt(20, 10), ring), RingSide::Inside);
    assert_eq!(side_of(pt(1, 1), ring), RingSide::Outside); // cut corner
    assert_eq!(side_of(pt(2, 2), ring), RingSide::Inside);
    assert_eq!(side_of(pt(38, 2), ring), RingSide::Inside); // (3,−3) from (35,5): 18 < 25
    assert_eq!(side_of(pt(39, 1), ring), RingSide::Outside); // 16 + 16 > 25
}

#[test]
fn rings_meet_when_arcs_cross_touch_or_coincide_and_not_otherwise() {
    let (c1v, c1s) = circle(0, 0, 5, true);
    let (c2v, c2s) = circle(8, 0, 5, true); // crossing
    let (c3v, c3s) = circle(10, 0, 5, true); // externally tangent at (5, 0)
    let (c4v, c4s) = circle(20, 0, 5, true); // apart
    let (c5v, c5s) = circle(0, 0, 3, true); // concentric inside
    let (c6v, c6s) = circle(0, 0, 5, false); // the same circle, drawn the other way
    let c1 = mk(&c1v, &c1s);
    assert!(cross(c1, mk(&c2v, &c2s)));
    assert!(cross(c1, mk(&c3v, &c3s)));
    assert!(!cross(c1, mk(&c4v, &c4s)));
    assert!(!cross(c1, mk(&c5v, &c5s)));
    assert!(cross(c1, mk(&c6v, &c6s)));
    // A square through a circle, a square around it, a square inside it.
    let sq = |a: i128, b: i128| -> (Vec<[Rat; 2]>, Vec<RatEdge>) {
        (
            vec![pt(a, a), pt(b, a), pt(b, b), pt(a, b)],
            vec![RatEdge::Line; 4],
        )
    };
    let (tv, ts) = sq(3, 9);
    let (av, as_) = sq(-9, 9);
    let (iv, is) = sq(-2, 2);
    assert!(cross(c1, mk(&tv, &ts)));
    assert!(!cross(c1, mk(&av, &as_)));
    assert!(!cross(c1, mk(&iv, &is)));
    // A square whose corner touches the circle at (3, 4): touching counts.
    let (kv, ks) = (
        vec![pt(3, 4), pt(9, 4), pt(9, 9), pt(3, 9)],
        vec![RatEdge::Line; 4],
    );
    assert!(cross(c1, mk(&kv, &ks)));
    // A line tangent to the circle at its top: touching counts too.
    let (lv, ls) = (
        vec![pt(-9, 5), pt(9, 5), pt(9, 9), pt(-9, 9)],
        vec![RatEdge::Line; 4],
    );
    assert!(cross(c1, mk(&lv, &ls)));
}

#[test]
fn a_ring_that_doubles_back_or_crosses_its_own_arc_is_named() {
    // Two adjacent arcs of one circle, the second running back over the first: the
    // clockwise arc (0,5) → (0,−5) about the origin passes through (5,0), the first arc's
    // other end — an overlap beyond the shared vertex.
    let v = vec![pt(5, 0), pt(0, 5), pt(0, -5)];
    let s = vec![arc(0, 0, 5, true), arc(0, 0, 5, false), RatEdge::Line];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 1)));
    // The slot with its two straight sides crossed (a bow tie with round ends).
    let v = vec![pt(0, -5), pt(30, 5), pt(30, -5), pt(0, 5)];
    let s = vec![
        RatEdge::Line,
        arc(30, 0, 5, false),
        RatEdge::Line,
        arc(0, 0, 5, true),
    ];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 2)));
    // A square whose right side is replaced by an arc bulging *inward* (clockwise about
    // (10,5), reaching x = 5): still simple.
    let v = vec![pt(0, 0), pt(10, 0), pt(10, 10), pt(0, 10)];
    let s = vec![
        RatEdge::Line,
        arc(10, 5, 5, false),
        RatEdge::Line,
        RatEdge::Line,
    ];
    assert_eq!(self_hit(mk(&v, &s)), None);
    // Pull the left side in to x = 7: it now cuts that bulge.
    let v = vec![pt(10, 0), pt(10, 10), pt(7, 10), pt(7, 0)];
    let s = vec![
        arc(10, 5, 5, false),
        RatEdge::Line,
        RatEdge::Line,
        RatEdge::Line,
    ];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 2)));
    // Two steps, the second running back along the first: one arc, out and back. Both ends are
    // the vertices the pair shares, so no end can witness the overlap — the arcs are one arc.
    let v = vec![pt(5, 0), pt(0, 5)];
    let s = vec![arc(0, 0, 5, true), arc(0, 0, 5, false)];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 1)));
    // The control: two half circles the same way round share both ends too, and are the
    // circle — they meet at their ends and nowhere else.
    let v = vec![pt(5, 0), pt(-5, 0)];
    let s = vec![arc(0, 0, 5, true), arc(0, 0, 5, true)];
    assert_eq!(self_hit(mk(&v, &s)), None);
}

#[test]
fn a_whole_circle_step_inside_a_longer_ring_and_a_zero_length_line_are_degenerate() {
    let v = vec![pt(5, 0), pt(5, 0)];
    let s = vec![arc(0, 0, 5, true), RatEdge::Line];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 0)));
    let v = vec![pt(0, 0), pt(0, 0), pt(1, 1)];
    let s = vec![RatEdge::Line; 3];
    assert_eq!(self_hit(mk(&v, &s)), Some((0, 0)));
}

#[test]
fn an_irrational_meeting_point_is_still_decided_exactly() {
    // The line y = 1 against the unit-ish circle r = 5 about the origin meets it at
    // x = ±√24 — irrational — and the probe (0, 1) is inside, (6, 1) outside.
    let (v, s) = circle(0, 0, 5, true);
    let ring = mk(&v, &s);
    assert_eq!(side_of(pt(0, 1), ring), RingSide::Inside);
    assert_eq!(side_of(pt(6, 1), ring), RingSide::Outside);
    assert_eq!(side_of([rq(-489, 100), r(1)], ring), RingSide::Inside); // √24 ≈ 4.899
    assert_eq!(side_of([rq(-491, 100), r(1)], ring), RingSide::Outside);
    // Two circles crossing at irrational points: r = 5 about (0,0) and about (7,0) meet at
    // x = 3.5, y = ±√(25 − 12.25) — irrational.
    let (c2v, c2s) = circle(7, 0, 5, true);
    assert!(cross(
        ring,
        RatRing {
            vertices: &c2v,
            segs: &c2s
        }
    ));
    // Quarter arc (5,0)→(0,5) ccw and a line from (1,1) to (9,9): the crossing is at
    // (5/√2, 5/√2) — irrational — and it is on the arc.
    let av = vec![pt(5, 0), pt(0, 5), pt(0, 0)];
    let as_ = vec![arc(0, 0, 5, true), RatEdge::Line, RatEdge::Line];
    let lv = vec![pt(1, 1), pt(9, 9), pt(9, 1)];
    let ls = vec![RatEdge::Line; 3];
    assert!(cross(
        RatRing {
            vertices: &av,
            segs: &as_
        },
        RatRing {
            vertices: &lv,
            segs: &ls
        }
    ));
    // The same line against the quarter arc (5,0)→(0,−5) clockwise — the other quadrant —
    // misses the arc although it crosses the circle.
    let bv = vec![pt(5, 0), pt(0, -5), pt(0, 0)];
    let bs = vec![arc(0, 0, 5, false), RatEdge::Line, RatEdge::Line];
    assert!(!cross(
        RatRing {
            vertices: &bv,
            segs: &bs
        },
        RatRing {
            vertices: &lv,
            segs: &ls
        }
    ));
}

fn n(k: i128) -> NumDef {
    NumDef::from(r(k))
}
fn root(k: i128) -> NumDef {
    n(k).sqrt().expect("a positive number")
}
/// A whole circle stated about `centre` with squared radius `r2`, seam at `+x`.
fn stated_circle(centre: [NumDef; 2], r2: NumDef) -> (Vec<[NumDef; 2]>, Vec<Edge2d>) {
    let seam = [
        centre[0].add(&r2.sqrt().expect("a positive squared radius")),
        centre[1].clone(),
    ];
    let arc = Edge2d::Arc {
        center: centre,
        r2,
        ccw: true,
    };
    (vec![seam], vec![arc])
}

#[test]
fn a_circle_about_an_irrational_centre_classifies_points_exactly() {
    // Centre `(√2, √3)`, `r² = 2`: nothing of this ring is a rational, so only the stated road
    // can read it.
    let (v, s) = stated_circle([root(2), root(3)], n(2));
    let ring = MixedRing::new(&v, &s);
    assert!(ring.in_rat().is_none(), "no rational reading");
    assert_eq!(mixed_ring_self_intersection(&ring), None);
    let side = |x: NumDef, y: NumDef| point_in_mixed_ring(&[x, y], &ring);
    assert_eq!(side(root(2), root(3)), RingSide::Inside);
    assert_eq!(side(n(1), n(2)), RingSide::Inside);
    assert_eq!(side(n(0), n(0)), RingSide::Outside);
    assert_eq!(side(n(4), root(3)), RingSide::Outside);
    // On the circle: the seam (as `2√2`, another spelling of the vertex), the top, a point
    // that is no vertex, and the leftmost point — which is the rational `0`.
    assert_eq!(side(n(2).mul(&root(2)), root(3)), RingSide::OnBoundary);
    assert_eq!(side(root(2), root(3).add(&root(2))), RingSide::OnBoundary);
    assert_eq!(
        side(root(2).add(&n(1)), root(3).add(&n(1))),
        RingSide::OnBoundary
    );
    assert_eq!(side(n(0), root(3)), RingSide::OnBoundary);
    // Left of the circle on the ray through its centre: two crossings, outside.
    assert_eq!(side(n(-1), root(3)), RingSide::Outside);
    // On the tangent ray under the circle: a touch, not a crossing.
    assert_eq!(side(n(-1), root(3).sub(&root(2))), RingSide::Outside);
}

#[test]
fn stated_circles_meet_exactly_where_they_touch() {
    let (av, a_s) = stated_circle([n(0), n(0)], n(2));
    let a = MixedRing::new(&av, &a_s);
    let against = |cx: NumDef, r2: NumDef| {
        let (v, s) = stated_circle([cx, n(0)], r2);
        mixed_rings_cross(&a, &MixedRing::new(&v, &s))
    };
    // Centres `2√2` apart, radii `√2` each: one common point `(√2, 0)`, which no rational
    // circle beside it has. A hair further and they are apart; nearer and they cross.
    assert!(against(n(2).mul(&root(2)), n(2)));
    assert!(!against(
        n(2).mul(&root(2)).add(&NumDef::from(rq(1, 1_000_000))),
        n(2)
    ));
    assert!(against(n(2), n(2)));
    // Touching from inside: radius `√2 − 1` about `(1, 0)`.
    let inner = root(2).sub(&n(1));
    assert!(against(n(1), inner.mul(&inner)));
    // Strictly inside: no meeting, and the inner ring's vertex is inside the outer.
    let (hv, hs) = stated_circle([n(0), n(0)], NumDef::from(rq(1, 4)));
    assert!(!mixed_rings_cross(&a, &MixedRing::new(&hv, &hs)));
    assert_eq!(point_in_mixed_ring(&hv[0], &a), RingSide::Inside);
    // The same circle written twice — `√2·√2` for its squared radius — coincides.
    let (tv, ts) = stated_circle([n(0), n(0)], root(2).mul(&root(2)));
    assert!(mixed_rings_cross(&a, &MixedRing::new(&tv, &ts)));
}

#[test]
fn a_triangle_with_irrational_corners_is_read_like_any_other() {
    let v = vec![[n(0), n(0)], [root(2), n(0)], [n(0), root(3)]];
    let s = vec![Edge2d::Line; 3];
    let ring = MixedRing::new(&v, &s);
    assert_eq!(mixed_ring_self_intersection(&ring), None);
    let half = NumDef::from(rq(1, 2));
    assert_eq!(
        point_in_mixed_ring(&[half.clone(), half.clone()], &ring),
        RingSide::Inside
    );
    assert_eq!(point_in_mixed_ring(&[n(1), n(1)], &ring), RingSide::Outside);
    // The midpoint of the hypotenuse.
    assert_eq!(
        point_in_mixed_ring(&[root(2).mul(&half), root(3).mul(&half)], &ring),
        RingSide::OnBoundary
    );
    // The circle `r² = 2` about the origin passes through the corner `(√2, 0)`.
    let (cv, cs) = stated_circle([n(0), n(0)], n(2));
    assert!(mixed_rings_cross(&ring, &MixedRing::new(&cv, &cs)));
    // A doubled-back ring: `(0,0) → (√8, 0) → (√2, 0)` runs back along itself.
    let v = vec![[n(0), n(0)], [root(8), n(0)], [root(2), n(0)]];
    assert_eq!(
        mixed_ring_self_intersection(&MixedRing::new(&v, &s)),
        Some((0, 1))
    );
}

#[test]
fn a_ring_the_rational_road_cannot_hold_is_answered_by_the_stated_one() {
    // A squared radius wider than `Rat`: the nearest decimal to these radii has 16 digits, and
    // its square has a denominator of `10⁴²`. The ring has no rational reading at all.
    for radius in [8.333333333333334e-6, 5.000000000000001e-8] {
        let rad = NumDef::from(Rat::from_decimal(radius).expect("a decimal"));
        let (v, s) = stated_circle([n(0), n(0)], rad.mul(&rad));
        let ring = MixedRing::new(&v, &s);
        assert!(ring.in_rat().is_none(), "r² does not fit a Rat");
        assert_eq!(mixed_ring_self_intersection(&ring), None);
        assert_eq!(point_in_mixed_ring(&[n(0), n(0)], &ring), RingSide::Inside);
        assert_eq!(point_in_mixed_ring(&[n(1), n(0)], &ring), RingSide::Outside);
        assert_eq!(
            point_in_mixed_ring(&[rad.neg(), n(0)], &ring),
            RingSide::OnBoundary
        );
    }
    // A ring that *is* stated in `Rat` but whose question overflows on the way: the rational
    // road says so and the door answers all the same.
    let e = |k: i128| Rat::new(k, 10_000_000_000_000_000_000).expect("a rational");
    let v = vec![[e(2), e(0)]];
    let s = vec![RatEdge::Arc {
        center: [e(1), e(0)],
        r2: e(1).checked_mul(e(1)).expect("fits"),
        ccw: true,
    }];
    let p = [
        e(1),
        Rat::new(1, 30_000_000_000_000_000_000).expect("a rational"),
    ];
    assert_eq!(
        rat_point_in_ring(p, mk(&v, &s)),
        None,
        "the rational road overflows"
    );
    let (lv, ls) = lift(mk(&v, &s));
    assert_eq!(
        point_in_mixed_ring(&np(p), &MixedRing::new(&lv, &ls)),
        RingSide::Inside
    );
}

/// A ring with arcs out of small integers: a whole circle, a slot, or a quarter pie.
fn arc_ring_strategy() -> impl Strategy<Value = (Vec<[Rat; 2]>, Vec<RatEdge>)> {
    (
        0u8..3,
        -4i128..=4,
        -4i128..=4,
        1i128..=4,
        1i128..=5,
        any::<bool>(),
    )
        .prop_map(|(kind, cx, cy, rad, len, ccw)| match kind {
            0 => circle(cx, cy, rad, ccw),
            1 => (
                vec![
                    pt(cx, cy - rad),
                    pt(cx + len, cy - rad),
                    pt(cx + len, cy + rad),
                    pt(cx, cy + rad),
                ],
                vec![
                    RatEdge::Line,
                    arc(cx + len, cy, rad, true),
                    RatEdge::Line,
                    arc(cx, cy, rad, true),
                ],
            ),
            _ => (
                vec![pt(cx, cy), pt(cx + rad, cy), pt(cx, cy + rad)],
                vec![RatEdge::Line, arc(cx, cy, rad, true), RatEdge::Line],
            ),
        })
}

fn poly_strategy() -> impl Strategy<Value = Vec<[Rat; 2]>> {
    prop::collection::vec((-6i128..=6, -6i128..=6), 3..=7)
        .prop_map(|v| v.into_iter().map(|(x, y)| pt(x, y)).collect())
}

proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]
    /// On rings without arcs the mixed predicates are the polygon predicates, answer for
    /// answer — the arc road did not move the straight one.
    #[test]
    fn polygon_rings_answer_exactly_as_before(a in poly_strategy(), b in poly_strategy(), px in -8i128..=8, py in -8i128..=8) {
        let sa = vec![RatEdge::Line; a.len()];
        let sb = vec![RatEdge::Line; b.len()];
        let ra = RatRing { vertices: &a, segs: &sa };
        let rb = RatRing { vertices: &b, segs: &sb };
        prop_assert_eq!(self_hit(ra), ring_self_intersection_rat(&a));
        prop_assert_eq!(cross(ra, rb), rings_cross_rat(&a, &b));
        if ring_self_intersection_rat(&a).is_none() {
            prop_assert_eq!(side_of(pt(px, py), ra), point_in_ring_2d_rat(pt(px, py), &a));
        }
    }

    /// On rings with arcs the two roads agree — `side_of`, `cross` and `self_hit` each ask both
    /// and the door. Half-integer probes land on arcs, on tangent rays and on vertices' rays.
    #[test]
    fn the_stated_road_answers_as_the_rational_one(a in arc_ring_strategy(), b in arc_ring_strategy(), poly in poly_strategy(), px in -18i128..=18, py in -18i128..=18) {
        let (ra, rb) = (mk(&a.0, &a.1), mk(&b.0, &b.1));
        let sp = vec![RatEdge::Line; poly.len()];
        let rp = mk(&poly, &sp);
        // A step of no length names no line to the rational road; the ring check names it first.
        prop_assume!((0..poly.len()).all(|i| poly[i] != poly[(i + 1) % poly.len()]));
        self_hit(ra);
        cross(ra, rb);
        cross(ra, rp);
        side_of([rq(px, 2), rq(py, 2)], ra);
        side_of(b.0[0], ra);
    }
}
