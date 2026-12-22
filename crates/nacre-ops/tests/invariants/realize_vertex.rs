//! **A vertex answers for its own coordinate, at a precision the caller names.**
//!
//! The door under test is `nacre_ops::realize_vertex{,_decimal}`. What makes it worth locking is
//! not that it produces digits but that it produces *earned* ones: it realizes from the vertex's
//! definition and rounds once, where everything else in the kernel reads a cache that carries its
//! own error.
//!
//! # What the cache actually costs (measured here)
//!
//! | population | vertex width | compared | **cache is nearest** |
//! |---|---|---|---|
//! | axis-aligned box        | 7 bits  | 16 | 16/16 |
//! | box, boolean'd twice    | 7 bits  | 32 | 32/32 |
//! | prism on a tilted frame | 59 bits | 12 | **0/12** — every one off, by up to 4 ulp |
//!
//! **The split is not representability.** Reading this table as "7 bits land in an `f64` exactly,
//! 59 do not" would be wrong. Measured per coordinate: of `boolean_corner`'s 48, only **32** are
//! dyadic — 16 are exact rationals no `f64` can hold (the fixture cuts at 3.3 and 7.7, and `33/10`
//! is not a binary fraction) — and the cache agrees on **all 48**. So being unrepresentable does
//! not make a coordinate disagree.
//!
//! What actually separates the families: on the narrow ones both roads round *the same rational*
//! the same way, so they cannot differ. On the tilted ones the cached coordinate comes out of a
//! longer `f64` derivation that is not a correct rounding of anything — the 59-bit width is a
//! proxy for how much arithmetic happened, not the mechanism. This measures, on vertices, that
//! the cache may not be the nearest f64.

use crate::stated::*;
use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};
use nacre_math::{Point3, Vector3};
use nacre_ops::fixtures::cuboid;
use nacre_ops::{
    BoolKind, CacheDecline, OpOutput, Operation, Precision, Profile2d, RealizeError, SketchFrame,
    SketchPlane, apply, boolean, realize_vertex, realize_vertex_cache, realize_vertex_decimal,
};
use nacre_store::Handle;
use nacre_topo::{Model, PointCache, Solid, Surface, Vertex};

use crate::fixtures::{datum_frame, extrude_op, live_vertices, p2, regular_ngon};

fn boolean_corner() -> Model {
    let mut m = Model::new();
    let a = cuboid(&mut m, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = cuboid(&mut m, [3.3, 3.3, -1.0], [7.7, 7.7, 11.0]);
    boolean(&mut m, BoolKind::Cut, a, b).expect("cut");
    m
}

fn boolean_twice() -> Model {
    let mut m = boolean_corner();
    let a = m.live_solids()[0];
    let b = cuboid(&mut m, [-1.0, 4.4, 4.4], [11.0, 8.8, 8.8]);
    boolean(&mut m, BoolKind::Cut, a, b).expect("second cut");
    m
}

fn tilted_frame(passes: usize) -> Model {
    let mut m = Model::new();
    let plane = SketchPlane::from_axes(
        Point3::from_array([0.1234567890123456, 0.2345678901234567, 0.3456789012345678]),
        Vector3::from_array([0.6, 0.8, 0.0]),
        Vector3::from_array([-0.48, 0.36, 0.8]),
    );
    let frame = datum_frame(&mut m, plane);
    let OpOutput::Extrude { .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile: Profile2d::polygon(vec![
                p2(0.1111111111111111, 0.1234567890123456),
                p2(4.123456789012345, 0.2345678901234567),
                p2(3.9876543210987654, 3.1234567890123459),
                p2(0.2222222222222222, 2.765432109876543),
            ])
            .unwrap(),
            dist: 2.5,
        },
    )
    .expect("the wf base prism") else {
        unreachable!()
    };

    let mut done: Vec<Handle<Surface>> = Vec::new();
    for pass in 0..passes {
        let live = m.live_solids()[0];
        let wall = *m
            .shell(m.solid(live).outer)
            .faces
            .iter()
            .find(|&&f| {
                let s = m.face(f).surface;
                !done.contains(&s)
                    && m.surface_name(s)
                        .and_then(|n| n.narrow())
                        .is_some_and(|c| nacre_exact::plane_frame_default(*c).is_none())
            })
            .unwrap_or_else(|| panic!("the wf population vanished on pass {pass}"));
        done.push(m.face(wall).surface);
        let sp = nacre_ops::face_plane(&m, wall).expect("planar");
        let d = nacre_props::face_props(&m, wall).unwrap().centroid - sp.origin();
        let (cu, cv) = (d.dot(sp.x_axis()), d.dot(sp.y_axis()));
        nacre_ops::fixtures::pocket(
            &mut m,
            wall,
            Profile2d::polygon(vec![
                p2(cu - 0.3, cv - 0.3),
                p2(cu + 0.3, cv - 0.3),
                p2(cu + 0.3, cv + 0.3),
                p2(cu - 0.3, cv + 0.3),
            ])
            .unwrap(),
            0.4,
        )
        .unwrap_or_else(|e| panic!("the wf pocket, pass {pass}: {e:?}"));
    }
    m
}

// ---------------------------------------------------------------------------------------------
// (ii) — is the f64 road a different plane?
// ---------------------------------------------------------------------------------------------

/// A plain cylinder — a circle extruded. Its rim corners are `Vertex::OnSeam`.
fn cylinder() -> Model {
    let mut m = Model::new();
    let profile = stated(vec![circle(p2(2.0, 2.0), 3.0)])
        .expect("a circle is a profile")
        .remove(0);
    let frame = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 4.0,
        },
    )
    .expect("the circle extrudes") else {
        unreachable!()
    };
    m
}

/// A box with a bore through it — the wall/bore crossings are `Vertex::Pierce`.
fn bored_plate() -> Model {
    let mut m = Model::new();
    let profile = stated(vec![
        line(p2(-1.0, -1.0), p2(5.0, -1.0)),
        line(p2(5.0, -1.0), p2(5.0, 5.0)),
        line(p2(5.0, 5.0), p2(-1.0, 5.0)),
        line(p2(-1.0, 5.0), p2(-1.0, -1.0)),
        circle(p2(2.0, 2.0), 1.0),
    ])
    .expect("a plate with a bore")
    .remove(0);
    let frame = SketchFrame::world(&m, Axis::Z);
    let OpOutput::Extrude { .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 3.0,
        },
    )
    .expect("the bored plate extrudes") else {
        unreachable!()
    };
    m
}

/// **Hand-built `Pierce` vertices, every plane pair and every rank** — including the definitions no
/// producer makes: the prism and the boolean name only points that are there, so the refusal of a
/// meet line that misses the cylinder is reached only by stating one.
///
/// The shape: a radius-3 cylinder on the world Z axis at `(2, 2)`, and a cuboid whose faces supply
/// plane carriers. Every plane pair is offered to the door; the ones whose meet line actually
/// crosses the lateral surface answer, the rest refuse. Both outcomes are asserted, so this cannot
/// pass by refusing everything.
fn pierce_vertices(m: &mut Model) -> Vec<Handle<Vertex>> {
    use nacre_topo::Vertex;
    let mut cyl = None;
    let mut planes = Vec::new();
    for i in 0..m.surface_count() as u32 {
        let Some(h) = m.surface_handle_at(i) else {
            continue;
        };
        match m.surface_cache(h) {
            nacre_topo::SurfaceCache::Cylinder { .. } => cyl = Some(h),
            nacre_topo::SurfaceCache::Plane { .. } => planes.push(h),
        }
    }
    let cylinder = cyl.expect("the fixture has a cylinder");
    let mut out = Vec::new();
    for a in 0..planes.len() {
        for b in (a + 1)..planes.len() {
            // Ascending handle order is `Pierce`'s stored convention. Rank 2 is one past the most
            // crossings a line makes, so it is refused wherever it is asked.
            let (p0, p1) = (planes[a], planes[b]);
            for rank in 0..3 {
                out.push(m.push_vertex(
                    Vertex::Pierce {
                        planes: [p0, p1],
                        cylinder,
                        rank,
                    },
                    PointCache::Unrealized {
                        value: Point3::from_array([0.0; 3]),
                    },
                ));
            }
        }
    }
    out
}

/// **Lock 0 — the negative control, and the one that cannot be argued with.**
///
/// An axis-aligned box's corners are 7-bit rationals, so the truth *is* an `f64` and any correct
/// realization must reproduce the cache bit for bit. A door that quietly re-derived a slightly
/// different point would show up here and nowhere else.
#[test]
fn a_box_realizes_to_exactly_what_the_cache_holds() {
    let m = boolean_corner();
    let mut n = 0;
    for vh in live_vertices(&m) {
        let r = realize_vertex(&m, vh, Precision::NearestF64).expect("a box corner realizes");
        assert!(
            r.is_exact(),
            "a three-plane meet with no motion is a rational"
        );
        let (v, e) = r.to_f64().expect("an exact value names an f64");
        let cached = m.vertex_point(vh).as_array();
        assert_eq!(v, cached, "vertex {vh:?}");
        // **Width is not representability.** These corners are 7 bits wide by
        // `tests/instruments/point_width.rs`'s metric, and `boolean_corner` cuts at 3.3 and 7.7 —
        // `33/10` is
        // an exact `Rat` and no `f64` at all. So the readout rounds, and the error says so; a
        // coordinate that *is* dyadic (0, 10, …) reports zero. Asserting `[0.0; 3]` here would pass
        // only against an arm that claims it unconditionally.
        for k in 0..3 {
            let dyadic = format!("{:.60}", v[k]) == r.to_decimal(60).expect("exact")[k];
            assert_eq!(
                e[k].is_zero(),
                dyadic,
                "error {:?} vs dyadic {dyadic}",
                e[k]
            );
        }
        n += 1;
    }
    assert!(
        n >= 8,
        "swept {n} vertices — the fixture never reached the target"
    );
}

/// **Lock 1 — idempotent and unique.** Realizing at more bits cannot change a decided answer,
/// because correct rounding makes the realization unique.
#[test]
fn more_bits_do_not_change_a_decided_answer() {
    let mut compared = 0;
    for m in [boolean_corner(), tilted_frame(1), boolean_twice()] {
        for vh in live_vertices(&m) {
            let (Ok(a), Ok(b)) = (
                realize_vertex(&m, vh, Precision::Bits(128)),
                realize_vertex(&m, vh, Precision::Bits(1024)),
            ) else {
                continue;
            };
            if let (Some((va, _)), Some((vb, _))) = (a.to_f64(), b.to_f64()) {
                assert_eq!(va, vb, "f64 moved with precision at {vh:?}");
                compared += 1;
            }
            for places in [5usize, 20, 40] {
                if let (Some(da), Some(db)) = (a.to_decimal(places), b.to_decimal(places)) {
                    assert_eq!(da, db, "digits moved with precision at {vh:?}");
                }
            }
        }
    }
    assert!(
        compared > 20,
        "only {compared} comparisons — instrument too small"
    );
}

/// **Lock 1's negative control.** A realization that cannot decide a digit must say so rather
/// than invent it. Without this, "always `Some`" passes every other test in this file.
#[test]
fn too_few_bits_report_undecided_rather_than_guessing() {
    let m = tilted_frame(1);
    let mut undecided = 0;
    let mut decided = 0;
    for vh in live_vertices(&m) {
        let Ok(r) = realize_vertex(&m, vh, Precision::Bits(128)) else {
            continue;
        };
        if r.is_exact() {
            continue; // an exact ratio decides every digit; nothing to withhold
        }
        match r.to_decimal(200) {
            None => undecided += 1,
            Some(_) => decided += 1,
        }
    }
    assert!(
        undecided > 0,
        "128 bits decided 200 places on every realized vertex ({decided}) — the guard is not \
         being exercised, so this file cannot see it go missing"
    );
}

/// **Lock 1′ — the door's own contract: ask for `places`, get `places`.**
///
/// The `None` on `to_decimal` is a rung-to-rung signal. A caller must never see it, and an
/// implementation that always reported undecided would satisfy every other lock but this one.
///
/// **Counted per fixture, and refusals are counted too.** `let Ok(d) = … else { continue }` with an
/// asserted total would drop exactly the vertices a broken ladder fails on, and stay green while
/// the population shrinks under it; this shape can do neither.
#[test]
fn the_door_returns_the_places_it_was_asked_for() {
    // 120 places is past what the first rung decides (128 bits is ~38 decimal digits), so the
    // tilted family can only answer it by climbing — and a realization rounded at the wrong
    // precision shows up here as a refusal.
    for (what, m, floor) in [
        ("boolean_corner", boolean_corner(), 8usize),
        ("tilted_frame", tilted_frame(1), 8),
    ] {
        for places in [50usize, 120] {
            let (mut answered, mut refused) = (0usize, 0usize);
            for vh in live_vertices(&m) {
                match realize_vertex_decimal(&m, vh, places) {
                    Ok(d) => {
                        for s in &d {
                            let frac = s.split_once('.').expect("a decimal point").1;
                            assert_eq!(
                                frac.len(),
                                places,
                                "{what}: asked {places} places, got {}: {s}",
                                frac.len()
                            );
                        }
                        answered += 1;
                    }
                    Err(_) => refused += 1,
                }
            }
            assert!(
                answered >= floor,
                "{what} at {places} places: only {answered} answered ({refused} refused) — \
                 the ladder is not reaching what it reached before"
            );
        }
    }
}

/// Two quarter arcs of radius 5 between `(0, 0)` and `(5, 5)`, extruded: four arc–arc corners.
fn leaf() -> Model {
    let mut m = Model::new();
    let profile = stated(vec![
        arc_turns(p2(5.0, 0.0), p2(0.0, 0.0), -1),
        arc_turns(p2(0.0, 5.0), p2(5.0, 5.0), -1),
    ])
    .expect("a leaf")
    .remove(0);
    let op = extrude_op(&m, profile, 2.0);
    apply(&mut m, &op).expect("a leaf extrudes");
    m
}

/// **Lock 2 — every variant answers, and it is raised for real rather than tabulated.**
///
/// A table of variants proves nothing about a dispatch; these fixtures actually mint an `OnSeam`
/// rim corner, a `Pierce` wall crossing and a `CylinderPair` arc–arc corner, and the test fails if
/// a population goes empty — which
/// is how deleting one arm shows up as something other than a smaller number nobody reads.
#[test]
fn every_vertex_variant_answers() {
    use nacre_topo::Vertex;
    let (mut seam, mut pierce, mut three, mut pair, mut curve) = (0usize, 0, 0, 0, 0);
    for m in [cylinder(), bored_plate(), boolean_corner(), leaf()] {
        for vh in live_vertices(&m) {
            let kind = *m.vertex(vh);
            let Ok(d) = realize_vertex_decimal(&m, vh, 25) else {
                continue;
            };
            for s in &d {
                assert_eq!(s.split_once('.').expect("a point").1.len(), 25);
            }
            match kind {
                Vertex::OnSeam(_) => seam += 1,
                Vertex::Pierce { .. } => pierce += 1,
                Vertex::ThreePlane(_) => three += 1,
                Vertex::CylinderPair { .. } => pair += 1,
                Vertex::PairCurve { .. } => curve += 1,
            }
        }
    }
    // `PairCurve` has no producer yet, so its population is stated here too: two cylinders of
    // radius 2 about the world `z` and `x` axes cross at `(0, ±2, 0)`, and a rank past those two
    // names no point.
    let mut m = Model::new();
    let lateral = |m: &mut Model, axis: [f64; 3]| {
        let c =
            nacre_ops::fixtures::cylinder(m, Point3::origin(), Vector3::from_array(axis), 2.0, 3.0);
        m.face(c.lateral).surface
    };
    let cylinders = [
        lateral(&mut m, [0.0, 0.0, 1.0]),
        lateral(&mut m, [1.0, 0.0, 0.0]),
    ];
    for rank in 0..4 {
        let vh = m.push_vertex(
            Vertex::PairCurve { cylinders, rank },
            PointCache::Unrealized {
                value: Point3::from_array([0.0; 3]),
            },
        );
        match realize_vertex_decimal(&m, vh, 25) {
            Ok(d) => {
                for s in &d {
                    assert_eq!(s.split_once('.').expect("a point").1.len(), 25);
                }
                curve += 1;
            }
            Err(e) => assert_eq!(e, RealizeError::NoPoint, "rank {rank}"),
        }
    }
    // The refusing half of `Pierce` has no producer, so that population is stated here.
    let mut m = cylinder();
    let _ = cuboid(&mut m, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let mut refused = 0usize;
    for vh in pierce_vertices(&mut m) {
        match realize_vertex_decimal(&m, vh, 25) {
            Ok(d) => {
                for s in &d {
                    assert_eq!(s.split_once('.').expect("a point").1.len(), 25);
                }
                // An oracle that owes nothing to the derivation: a pierce point is a point
                // **on the cylinder**, so its distance from the axis is the radius. The fixture's
                // bore is radius 3 about `(2, 2)` on the world Z axis.
                let (x, y) = (
                    d[0].parse::<f64>().expect("a decimal"),
                    d[1].parse::<f64>().expect("a decimal"),
                );
                let rr = ((x - 2.0).powi(2) + (y - 2.0).powi(2)).sqrt();
                assert!(
                    (rr - 3.0).abs() < 1e-9,
                    "a pierce point is {rr} from the axis, not the radius 3"
                );
                pierce += 1;
            }
            // **Which refusal, not just that there was one.** A plane pair whose meet line misses
            // the cylinder is a *curved* definition failing to resolve; `vertex_meet` is never
            // called on this road, so answering `NoMeet` would name a decline that did not happen.
            // Swapping the two would leave every other test here green (planted).
            Err(e) => {
                assert_eq!(
                    e,
                    RealizeError::NoCurvedPoint,
                    "a pierce pair that does not cross should say so in its own words"
                );
                refused += 1;
            }
        }
    }
    println!(
        "answered: three_plane={three} on_seam={seam} pierce={pierce} cylinder_pair={pair} \
         pair_curve={curve} (refused {refused})"
    );
    assert_eq!(curve, 2, "the two crossings of the stated pair answer");
    assert!(three > 0, "no three-plane vertex answered");
    assert!(
        pair > 0,
        "no CylinderPair vertex answered — that arm is not being exercised"
    );
    assert!(
        seam > 0,
        "no OnSeam vertex answered — that arm is not being exercised"
    );
    assert!(
        pierce > 0,
        "no Pierce vertex answered — that arm is not being exercised"
    );
    assert!(
        refused > 0,
        "every offered plane pair crossed the cylinder — the refusal side is untested"
    );
}

/// **The curved arms are checked against a route that shares nothing with them.**
///
/// A seam or pierce coordinate is assembled here out of `inv_sqrt_hp` and exact rational
/// arithmetic; the cached one was computed at boolean time by different code entirely. Agreement to
/// the cache's own accuracy is therefore evidence, where comparing two spellings of the same
/// derivation would not be.
#[test]
fn a_curved_vertex_agrees_with_the_cache_it_did_not_use() {
    use nacre_topo::Vertex;
    let mut checked = 0usize;
    let mut worst = 0.0f64;
    for m in [cylinder(), bored_plate()] {
        for vh in live_vertices(&m) {
            if matches!(*m.vertex(vh), Vertex::ThreePlane(_)) {
                continue;
            }
            let Ok(r) = realize_vertex(&m, vh, Precision::Bits(256)) else {
                continue;
            };
            let Some((v, _)) = r.to_f64() else { continue };
            let cached = m.vertex_point(vh).as_array();
            for k in 0..3 {
                worst = worst.max((v[k] - cached[k]).abs());
            }
            checked += 1;
        }
    }
    println!("curved vertices checked={checked} worst deviation={worst:e}");
    assert!(checked >= 2, "only {checked} curved vertices checked");
    assert!(
        worst < 1e-9,
        "a realized curved coordinate is {worst:e} from the cache — one of the two is wrong"
    );
}

/// **An operation's cache is the realization.** Every vertex the push funnel could realize
/// on the ladder's first two rungs carries `Realized` with that realization bit for bit; every one
/// it could not carries the variant that says why (`nacre_ops::audit_vertex_caches`).
#[test]
fn an_operations_cache_is_the_realization() {
    for (what, m) in [
        ("axis-aligned box", boolean_corner()),
        ("boolean'd twice", boolean_twice()),
        ("tilted frame", tilted_frame(1)),
    ] {
        let audit = nacre_ops::audit_vertex_caches(&m, live_vertices(&m));
        println!(
            "{what:<18} realized={} ceiling={} unrealized={}",
            audit.realized, audit.ceiling, audit.unrealized
        );
        assert!(
            audit.mismatches.is_empty(),
            "{what}: a vertex is not its definition's realization: {:?}",
            audit.mismatches
        );
        assert_eq!(audit.raised, 0, "{what}: nothing here raised a vertex");
        assert!(
            audit.realized > 0,
            "{what}: nothing realized — the road is dead"
        );
    }
}

/// **The edge cache is already the derivation of the realized endpoints.** An edge is pushed
/// after its vertices, so the push anchors its line at a realized coordinate (and, where no truth
/// gives the direction, runs it along realized coordinates); rebuilding every edge curve afterwards
/// changes nothing — the derivation, standing on realized endpoints.
///
/// This is a statement about a model **nothing has refined**. `refine_caches` moves
/// coordinates, and after it a rebuild is emphatically not a no-op — which is why that door
/// re-derives the curves itself, and why `the_refine_door_carries_the_edges_with_it` asserts the
/// rebuild is a no-op only *after* the door has already run.
#[test]
fn the_edge_cache_is_the_derivation_of_realized_endpoints() {
    let mut m = tilted_frame(1);
    let before: Vec<_> = (0..m.edge_count() as u32)
        .filter_map(|i| m.edge_handle_at(i))
        .map(|h| (h, m.edge(h)))
        .map(|(h, _)| m.edge_curve(h))
        .collect();
    nacre_ops::rebuild_edges_cheap(&mut m);
    let after: Vec<_> = (0..m.edge_count() as u32)
        .filter_map(|i| m.edge_handle_at(i))
        .map(|h| (h, m.edge(h)))
        .map(|(h, _)| m.edge_curve(h))
        .collect();
    assert_eq!(before, after);
}

/// **A moved solid is realized from its moved definition** — not from the moved `f64`. A
/// rational translation of the tilted prism: every moved vertex the road can realize is `Realized`
/// and bit for bit the realization; the rest keep the construction's figure, counted.
#[test]
fn a_moved_solid_is_realized_from_its_moved_definition() {
    let mut m = tilted_frame(1);
    let solid = m.live_solids()[0];
    let OpOutput::Transform { solid: moved } = apply(
        &mut m,
        &Operation::Transform {
            solid,
            isometry: nacre_exact::Isometry::translation([
                nacre_exact::Rat::new(7, 11).unwrap(),
                nacre_exact::Rat::from_int(-2),
                nacre_exact::Rat::new(1, 4).unwrap(),
            ]),
        },
    )
    .expect("a rational translation moves the prism") else {
        unreachable!()
    };
    assert_eq!(m.live_solids().to_vec(), vec![moved]);
    let (mut bounded, mut kept) = (0usize, 0usize);
    for vh in live_vertices(&m) {
        match *m.vertex_cache(vh) {
            PointCache::Realized { value: coord, .. } => {
                bounded += 1;
                let (v, _) = realize_vertex(&m, vh, Precision::NearestF64)
                    .expect("a Realization vertex realizes")
                    .to_f64()
                    .expect("decided");
                assert_eq!(coord.as_array(), v);
            }
            // Named, not a catch-all: `Ceiling` and `Unrealized` are different reports, and a
            // `_` here would have counted a cost-capped vertex as a refused one.
            PointCache::Ceiling { .. } | PointCache::Unrealized { .. } => kept += 1,
        }
    }
    println!("moved tilted prism: bounded={bounded} kept={kept}");
    assert!(
        bounded > 0,
        "nothing realized after the move — the road is dead"
    );
}

/// **A realized coordinate never reports the error an exact one does.**
///
/// `to_f64` hands back `(value, error)`, and `0.0` there means *exact* — the rational arm's
/// promise. An approached coordinate must not be able to say it: at 4096 bits the radius is near
/// `2⁻⁴⁰⁹¹`, and reading it out through `2f64.powi` would flush every coordinate to `0e0`
/// (measured) — only this file's audit sees it, so the lock lives here.
///
/// One exception, earned rather than claimed: a coordinate that is exactly zero from
/// exact inputs carries a zero radius honestly — `Mag::above`'s zero guard leaves nothing to
/// charge — and zero is the only value this arm can earn that way, so a zero radius must sit on
/// a zero value. The cylinder's axis seam is the fixture that has one; the tilted frame has none.
#[test]
fn an_approached_coordinate_never_claims_to_be_exact() {
    let (mut approached, mut exact, mut zero_earned) = (0usize, 0usize, 0usize);
    for m in [cylinder(), tilted_frame(1)] {
        for vh in live_vertices(&m) {
            for bits in [128usize, 512, 1024, 2048, 4096] {
                let Ok(r) = realize_vertex(&m, vh, Precision::Bits(bits)) else {
                    continue;
                };
                let Some((v, e)) = r.to_f64() else { continue };
                if r.is_exact() {
                    // **Not `[0.0; 3]`.** An exact *realization* still rounds when it is read out
                    // at 53 bits, and the tilted family's coordinates are 59 bits wide. Zero is
                    // allowed only where the rational really is an `f64`; where it is not, the
                    // error must be positive and no wider than half an ulp. Asserting zero here
                    // would pin the lie the lock is written to catch.
                    let d = r
                        .to_decimal(60)
                        .expect("an exact realization prints every place");
                    for k in 0..3 {
                        let readout_is_the_value = format!("{:.60}", v[k]) == d[k];
                        match readout_is_the_value {
                            true => {
                                assert!(e[k].is_zero(), "a representable rational has no error")
                            }
                            false => {
                                assert!(
                                    !e[k].is_zero(),
                                    "a rounded readout reported no error: {}",
                                    d[k]
                                );
                                assert!(
                                    e[k].lt(nacre_exact::Mag::of(v[k])
                                        .times(nacre_exact::Mag::pow2(-51))),
                                    "error {:?} is wider than an ulp of {}",
                                    e[k],
                                    v[k]
                                );
                            }
                        }
                    }
                    exact += 1;
                    continue;
                }
                // A zero radius is allowed on this arm only where it is earned, and the machine
                // can earn exactly one value: zero. Every `add`/`mul` charges `round_off(result)`,
                // which `Mag::above`'s zero guard makes zero only for a zero result — so a seam
                // point's axis coordinate (exact centre 0, exact direction 0) is exact and says
                // so, while a flushed radius on any nonzero coordinate still fails here.
                for k in 0..3 {
                    if e[k].is_zero() {
                        assert_eq!(
                            v[k], 0.0,
                            "a realization at {bits} bits reported no error on a nonzero \
                             coordinate — the exact arm's answer, unearned"
                        );
                        zero_earned += 1;
                    }
                }
                approached += 1;
            }
        }
    }
    // Both arms have to be present, or this measures one of them and calls it both — and the
    // earned zero has to occur, or the rule above is never exercised.
    assert!(approached > 8, "only {approached} approached readings");
    assert!(
        zero_earned > 0,
        "no earned zero radius — the cylinder's axis seam is the positive control"
    );
    assert!(
        exact > 0,
        "no exact reading — the negative control is missing"
    );
}

/// **A `Realized` cache contains its truth** — `value ± bound` holds the coordinate the
/// definition names, on the arm that approaches it.
///
/// A box turned 30° realizes its corners by replaying the turn, so every coordinate is an interval
/// read out to its nearest `f64`. The oracle is the same definition at 1024 bits, printed to 25
/// places (its decided digits, off by at most `10⁻²⁵`), and the distance is exact rational
/// arithmetic on the cache's own bits. The ladder radius (about `2⁻¹²⁸` of the value) bounds the
/// interval, not the readout; a bound that carried it fails here on every inexact coordinate.
#[test]
fn a_bounded_cache_contains_the_coordinate_its_definition_names() {
    let mut m = Model::new();
    let s = cuboid(&mut m, [0.1, 0.2, 0.3], [1.7, 1.3, 0.9]);
    moved(&mut m, s, turn(Axis::Z, 30));
    const PLACES: usize = 25;
    let decimal = |d: &str| -> Rat {
        let (neg, d) = d.strip_prefix('-').map_or((false, d), |t| (true, t));
        let n: i128 = d.replace('.', "").parse().expect("decimal digits");
        let r = Rat::new(n, 10i128.pow(PLACES as u32)).expect("a 25-place decimal");
        if neg {
            Rat::from_int(0).checked_sub(r).unwrap()
        } else {
            r
        }
    };
    let (mut checked, mut off) = (0usize, 0usize);
    for vh in live_vertices(&m) {
        let PointCache::Realized {
            value: coord,
            bound,
        } = *m.vertex_cache(vh)
        else {
            panic!("the turned box realizes: {:?}", m.vertex_cache(vh));
        };
        let truth = realize_vertex(&m, vh, Precision::Bits(1024))
            .expect("realizes")
            .to_decimal(PLACES)
            .expect("1024 bits decide 25 places");
        for k in 0..3 {
            let c = Rat::try_from_f64(coord.as_array()[k]).expect("a dyadic f64");
            let gap = decimal(&truth[k])
                .checked_sub(c)
                .expect("fits")
                .to_f64()
                .abs();
            // The oracle's own `10⁻²⁵`, charged against the cache.
            let reach = nacre_exact::Mag::of(gap + 1e-25);
            assert!(
                reach.lt(bound[k].times(nacre_exact::Mag::of(1.0 + 1e-9))),
                "axis {k}: the truth {} is {gap:e} from {} but the bound is {:?}",
                truth[k],
                coord.as_array()[k],
                bound[k]
            );
            checked += 1;
            off += usize::from(gap > 1e-24);
        }
    }
    // The positive control: coordinates that really sit away from their truth, or the lock
    // measures only exact ones and cannot see the radius it is about.
    assert!(off > 8, "only {off} of {checked} coordinates are inexact");
}

/// **A corner whose carriers' motions differ is realized, not solved on plane caches.**
///
/// `B` is a box turned 30° about `z`, so its `y = 0` wall becomes the plane through the axis at
/// 30°; `A` is an unturned slab whose wall `x = 1` and floor `z = 0` cross that plane at
/// `(1, 1/√3, 0)`. The three carriers share no frame the exact roads read — two stand in the
/// world, one under a turn off the quarters — so this corner is realized from the carriers'
/// witness triangles. The oracle is the input's own: `1/√3` written to 26 places and parsed,
/// which rounds correctly.
#[test]
fn a_corner_of_a_turned_and_an_unturned_wall_is_realized() {
    let mut m = Model::new();
    let a = cuboid(&mut m, [1.0, -1.0, 0.0], [2.0, 5.0, 1.0]);
    let b = cuboid(&mut m, [0.0, 0.0, -1.0], [3.0, 3.0, 3.0]);
    let b = moved(&mut m, b, turn(Axis::Z, 30));
    let out = boolean(&mut m, BoolKind::Common, a, b).expect("the slab and the turned box overlap");
    assert_eq!(out.len(), 1);
    let want = [
        1.0,
        "0.57735026918962576450914878".parse::<f64>().unwrap(),
        0.0,
    ];
    let corner: Vec<_> = live_vertices(&m)
        .into_iter()
        .filter(|&vh| {
            let c = m.vertex_cache(vh).value().as_array();
            (c[0] - want[0]).abs() < 1e-9 && (c[1] - want[1]).abs() < 1e-9 && c[2].abs() < 1e-9
        })
        .collect();
    assert_eq!(corner.len(), 1, "one corner at (1, 1/√3, 0)");
    let PointCache::Realized { value: coord, .. } = *m.vertex_cache(corner[0]) else {
        panic!(
            "the mixed-frame corner is realized: {:?}",
            m.vertex_cache(corner[0])
        );
    };
    assert_eq!(
        coord.as_array().map(f64::to_bits),
        want.map(f64::to_bits),
        "the nearest f64 of (1, 1/√3, 0): {:?}",
        coord.as_array()
    );
}

/// **Refusals are named, and never fall back to the cache.**
///
/// A "there is none" lock needs its positive twin in the same test, or a door that refused
/// everything would pass it.
///
/// The refusing population is stated by hand ([`pierce_vertices`]): pierce definitions whose
/// planes' line misses the cylinder, or that ask for a third crossing, name no point
/// (`NoCurvedPoint`) — no producer makes one. On the success side stand the tilted frame's
/// mixed-frame corners and a cylinder turned off the quarters, its pierce corners and seam
/// vertices met in the world.
#[test]
fn a_refusal_is_named_and_a_success_stands_beside_it() {
    let turned_cylinder = {
        let mut m = Model::new();
        let s = nacre_ops::fixtures::windowed_boss(&mut m, 0.6, -1.0);
        moved(&mut m, s, turn(Axis::X, 30));
        m
    };
    let mut stated = cylinder();
    let _ = cuboid(&mut stated, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let hand = pierce_vertices(&mut stated);
    let models = [tilted_frame(1), turned_cylinder];
    let (mut ok, mut refused) = (0usize, 0usize);
    for (m, vh) in models
        .iter()
        .flat_map(|m| live_vertices(m).into_iter().map(move |vh| (m, vh)))
        .chain(hand.into_iter().map(|vh| (&stated, vh)))
    {
        match realize_vertex(m, vh, Precision::NearestF64) {
            Ok(_) => ok += 1,
            Err(e) => {
                // **Exhaustive `match`, not `matches!`** — and the difference is not style.
                // This site exists to notice when a refusal arrives without a name, so it has to
                // be the thing that breaks when a variant is added. `matches!(e, A | B | C)`
                // compiles happily forever: a new variant (`Unrepresentable`, say) leaves the list
                // stale, asserting "unnamed refusal" about a refusal that has a name. An
                // exhaustive match makes the compiler point here instead.
                match e {
                    RealizeError::NoMeet
                    | RealizeError::NoPoint
                    | RealizeError::NoMotionChain
                    | RealizeError::NoCurvedPoint
                    | RealizeError::Undecided
                    | RealizeError::Unrepresentable => {}
                }
                refused += 1;
            }
        }
    }
    assert!(
        ok > 0,
        "nothing realized — the fixture is not exercising success"
    );
    assert!(
        refused > 0,
        "nothing refused among the stated pierce corners — this lock is measuring nothing"
    );
}

/// A rational vertex prints digits that are **the coordinate's own**, not an approximation's.
#[test]
fn an_exact_vertex_prints_exact_digits() {
    let m = boolean_corner();
    let vh = live_vertices(&m)[0];
    let d = realize_vertex_decimal(&m, vh, 30).expect("a box corner");
    for s in &d {
        let frac = s.split_once('.').expect("a decimal point").1;
        assert_eq!(frac.len(), 30);
        // A 7-bit rational is exactly representable in decimal, so past the significant digits
        // every place is a zero — an approximation would show noise instead.
        assert!(
            frac.trim_end_matches('0').len() <= 10,
            "an exact coordinate should not have 30 places of content: {s}"
        );
    }
}

/// **The deepest claim this door makes: a decided digit is a true digit.**
///
/// Everything else rests on the error radius really bounding the error — under-report it and
/// `round_to_digits` accepts a place the definition never determined, which is a *wrong digit
/// printed confidently*, the worst thing this feature could do. The radius comes from
/// `HpBounded`'s arithmetic, so it is not something to take on faith.
///
/// The oracle is the same door at 8192 bits. Compared in **decimal**: an `f64` comparison collapses
/// every difference a high-precision radius is about, and such a comparison would report "0
/// violations" while measuring nothing.
///
/// **Calibrated, because "0 wrong" is only worth what the instrument can see.** Shrinking the
/// radius by 2⁻²⁰ already produces 12 wrong digits here; 2⁻⁶⁰ gives 48, 2⁻¹²⁰ gives 192. So the
/// bound is honest to within about 20 bits of the true error — tight, not vacuously wide. (Three
/// smaller mutations — dropping the product's rounding, the operand cross-terms, or the rational
/// conversion's own half-ulp — leave it green, which says those terms are slack inside that
/// margin, not that the test is asleep.)
#[test]
fn a_digit_this_door_decides_is_the_coordinates_own() {
    let (mut checked, mut wrong) = (0usize, 0usize);
    for m in [cylinder(), tilted_frame(1)] {
        for vh in live_vertices(&m) {
            let Ok(truth) = realize_vertex(&m, vh, Precision::Bits(8192)) else {
                continue;
            };
            if truth.is_exact() {
                continue; // an exact ratio has no radius to be wrong about
            }
            for bits in [64usize, 80, 96, 128, 192, 256, 512] {
                let Ok(r) = realize_vertex(&m, vh, Precision::Bits(bits)) else {
                    continue;
                };
                for places in [5usize, 15, 25, 40, 70, 120] {
                    let (Some(got), Some(want)) = (r.to_decimal(places), truth.to_decimal(places))
                    else {
                        continue;
                    };
                    for k in 0..3 {
                        checked += 1;
                        wrong += usize::from(got[k] != want[k]);
                    }
                }
            }
        }
    }
    eprintln!("[decided digits] {checked} checked, {wrong} wrong");
    assert!(
        checked > 300,
        "only {checked} comparisons — instrument too small"
    );
    assert_eq!(
        wrong, 0,
        "{wrong} of {checked} decided digits were not the coordinate's"
    );
}

fn moved(m: &mut Model, s: Handle<Solid>, iso: Isometry) -> Handle<Solid> {
    match apply(
        m,
        &Operation::Transform {
            solid: s,
            isometry: iso,
        },
    ) {
        Ok(OpOutput::Transform { solid }) => solid,
        other => panic!("transform: {other:?}"),
    }
}

fn turn(axis: Axis, deg: i128) -> Isometry {
    Isometry::rotation(Rotation {
        axis,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(deg)).expect("a whole-degree angle"),
    })
}

/// **A motion chain is held back for the bits it costs, never for its length** — the two
/// shapes that prove the difference.
///
/// The cheap road's limit is a **cost** limit (`CHEAP_REPLAY_COST_CAP`, sized from measured cost
/// against a stated per-vertex budget), not a depth constant. A depth constant does **two jobs**
/// and only one of them is true: as a *cost* limit it is load-bearing — a 4,200-turn history
/// realized on every push would turn a 5.6 s test into 30 s — but as a *precision* rule it is
/// measurably wrong: what costs precision is an **irrational turn**, and a rational translation
/// costs nothing at all (`Angle::cos_sin_rat` answers only 0/90/180/270 — Niven, so those add no
/// radius). A depth of 64 holds back chains that decide perfectly: rational translations by the
/// hundred, and every 7° turn between the 65th and the 90th. Inside the cost cap the ladder's first
/// rung decides; these two come back `Realized`.
///
/// Each row also asserts that some vertex **really replays a chain** (`!is_exact`): a fixture whose
/// motion was folded away would pass this while measuring nothing.
///
/// **A chain that folds is not a row here.** Quarter turns, rational translations and axis
/// reflections compose to a rational map, so a vertex under such a recorded chain is read from the
/// fold exactly and nothing is replayed — the guard below would find no replayed vertex. The
/// translation row therefore starts with one 7° turn, which does not fold (`translated_chain`).
#[test]
fn a_chain_is_held_back_for_the_bits_it_costs_not_for_its_length() {
    let turned = |n: usize| {
        let mut m = Model::new();
        let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
        for _ in 0..n {
            s = moved(&mut m, s, turn(Axis::Z, 7));
        }
        m
    };
    for (what, m) in [
        (
            "one 7° turn, then 150 rational translations",
            translated_chain(150),
        ),
        ("80 turns of 7°", turned(80)),
    ] {
        let vs = live_vertices(&m);
        assert!(!vs.is_empty(), "{what}: no live vertices");
        for &vh in &vs {
            assert!(
                matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
                "{what}: a chain the first rung decides must be realized, got {:?}",
                m.vertex_cache(vh)
            );
        }
        // The fixture has to *have* a chain, or "the first rung decides it" is about nothing.
        let replayed = vs
            .iter()
            .filter(|&&vh| {
                realize_vertex(&m, vh, Precision::Bits(128)).is_ok_and(|r| !r.is_exact())
            })
            .count();
        assert!(
            replayed > 0,
            "{what}: every vertex realized exactly — no chain was replayed, so this measures nothing"
        );
    }
}

/// **A vertex under a recorded chain that folds is read from the fold, exactly** — including a
/// coordinate that is exactly `0`. The `Through` block records every motion, and a quarter turn
/// about `x` folds; replaying that chain cannot decide such a zero (its interval straddles `0` at
/// every rung), so replay alone would leave the vertex on the construction's figure. Read from the
/// fold, every vertex is an exact rational, its cache `Realized`.
#[test]
fn a_vertex_under_a_folding_chain_is_read_exactly_from_the_fold() {
    let mut m = Model::new();
    let s = crate::fixtures::through_block(&mut m, 4.0);
    moved(&mut m, s, turn(Axis::X, 90));
    let vs = live_vertices(&m);
    assert!(!vs.is_empty(), "no live vertices");
    let mut zeros = 0;
    for &vh in &vs {
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
            "a folding chain's vertex is realized: {:?}",
            m.vertex_cache(vh)
        );
        let r = realize_vertex(&m, vh, Precision::Bits(128)).expect("realizes");
        assert!(r.is_exact(), "read from the fold, not replayed");
        zeros += m
            .vertex_point(vh)
            .as_array()
            .iter()
            .filter(|c| **c == 0.0)
            .count();
    }
    assert!(
        zeros > 0,
        "the fixture carries no zero coordinate — it shows nothing"
    );
}

/// **The cost cap bounds a replay, not a depth** — a vertex under 300 recorded quarter turns, past
/// the cap, is read from the fold like one under two: the fold was composed as each node was born,
/// so reading it costs the same at any depth. Its cache is the exact point, not the construction's
/// figure.
#[test]
fn a_folding_chain_past_the_cost_cap_is_still_read_exactly() {
    let mut m = Model::new();
    let mut s = crate::fixtures::through_block(&mut m, 4.0);
    for _ in 0..300 {
        s = moved(&mut m, s, turn(Axis::Z, 90));
    }
    let vs = live_vertices(&m);
    assert!(!vs.is_empty(), "no live vertices");
    for &vh in &vs {
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
            "a folding chain is read past the cost cap: {:?}",
            m.vertex_cache(vh)
        );
        assert!(
            realize_vertex(&m, vh, Precision::Bits(128)).is_ok_and(|r| r.is_exact()),
            "read from the fold"
        );
    }
}

/// **A coordinate that cancels to exactly `0` is read as `+0.0`** — a box turned 45° about `z`
/// puts its `(2, 2)` corners at `x = cos45·2 − sin45·2 = 0`. The replay's interval straddles `0` at
/// every rung, so rounding never decides it; proven within the coincidence limit
/// (`max(1, |point|)·2⁻¹⁸⁰`), it is `+0.0` with that proof as its bound — and a far deeper rung
/// gives the same answer, because the rule is asked before rounding.
#[test]
fn a_coordinate_that_cancels_to_zero_is_read_as_zero() {
    let mut m = Model::new();
    let s = cuboid(&mut m, [0.0; 3], [2.0, 2.0, 1.0]);
    moved(&mut m, s, turn(Axis::Z, 45));
    let mut zeros = 0;
    for vh in live_vertices(&m) {
        let PointCache::Realized {
            value: coord,
            bound,
        } = *m.vertex_cache(vh)
        else {
            panic!("realized: {:?}", m.vertex_cache(vh));
        };
        let deep = realize_vertex(&m, vh, Precision::Bits(1024))
            .expect("realizes")
            .to_f64()
            .expect("decides at 1024 bits");
        assert_eq!(
            deep.0.map(f64::to_bits),
            coord.as_array().map(f64::to_bits),
            "a deeper rung gives the same answer"
        );
        for (c, b) in coord.as_array().into_iter().zip(bound) {
            if c == 0.0 && !b.is_zero() {
                assert_eq!(c.to_bits(), 0.0f64.to_bits(), "+0.0");
                assert!(
                    nacre_judge::coincidence_for(nacre_exact::Mag::of(2.0)).exceeds(b),
                    "the bound is the coincidence proof: {b:?}"
                );
                zeros += 1;
            }
        }
    }
    assert!(
        zeros > 0,
        "no coordinate cancelled to zero — the fixture shows nothing"
    );
}

/// **A plane with no world name has its normal realized from the truth** — a box turned 30° about
/// `z` is on a chain that does not fold, so the push door cannot name its sides in the world, and
/// their normals are realized from the pre-motion name through the chain. The oracle is the
/// geometry: each side faces `(±cos30, ±sin30, 0)` or `(∓sin30, ±cos30, 0)`, i.e. the nearest
/// `f64`s of `√3/2` and `1/2`, with a `+0.0` for `z`. (The top and bottom are fixed by a turn about
/// `z`, so they are restated in the world, not recorded.)
#[test]
fn a_plane_turned_off_the_quarters_has_its_normal_realized() {
    const HALF_ROOT3: f64 = 0.8660254037844386; // nearest f64 of √3/2
    let mut m = Model::new();
    let s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let s = moved(&mut m, s, turn(Axis::Z, 30));
    let shell = m.solid(s).outer;
    let mut seen = 0;
    for &fh in &m.shell(shell).faces {
        let h = m.face(fh).surface;
        let Some(p) = m.surface_cache(h).plane() else {
            continue;
        };
        if m.surface_motion(h).is_none() {
            continue;
        }
        let n = p.normal().as_array();
        let near = |x: f64, t: f64| (x.abs() - t).abs() < 1e-9;
        let want = [
            if near(n[0], HALF_ROOT3) {
                HALF_ROOT3.copysign(n[0])
            } else {
                0.5f64.copysign(n[0])
            },
            if near(n[1], HALF_ROOT3) {
                HALF_ROOT3.copysign(n[1])
            } else {
                0.5f64.copysign(n[1])
            },
            0.0,
        ];
        assert_eq!(
            n.map(f64::to_bits),
            want.map(f64::to_bits),
            "the nearest f64 of the turned normal: {n:?}"
        );
        seen += 1;
    }
    assert_eq!(seen, 4, "four sides carry the recorded turn");
}

/// **A plane with no world name has its anchor realized from its first point** — the same 30° box.
/// Each side's truth keeps its pre-motion triple (a recorded turn), so the anchor is that triple's
/// first corner `(x, y, z)` turned right-handedly about `z`: `(x·c − y·s, x·s + y·c, z)`. The
/// oracle is the geometry — the nearest `f64`s of those, computed from the corners to 60 digits,
/// with a `+0.0` where the corner is on the axis. The producer's anchor is the corner moved in
/// `f64`, which misses by an ulp on the side whose first corner has `y = 3`.
#[test]
fn a_plane_turned_off_the_quarters_has_its_anchor_realized() {
    let mut m = Model::new();
    let s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let s = moved(&mut m, s, turn(Axis::Z, 30));
    // Nearest f64 of the turned `(x, y)`, keyed by the corner.
    let turned = |x: f64, y: f64| -> [f64; 2] {
        match (x, y) {
            (0.0, 0.0) => [0.0, 0.0],
            (0.0, 3.0) => [-1.5, 2.598076211353316],
            (2.0, 0.0) => [1.7320508075688772, 1.0],
            (2.0, 3.0) => [0.2320508075688773, 3.598076211353316],
            other => panic!("not a corner of the box: {other:?}"),
        }
    };
    let shell = m.solid(s).outer;
    let mut seen = 0;
    for &fh in &m.shell(shell).faces {
        let h = m.face(fh).surface;
        if m.surface_motion(h).is_none() {
            continue;
        }
        let Surface::Plane {
            points: nacre_topo::PlanePoints::Known(p),
            ..
        } = m.surface(h)
        else {
            panic!("a side of the box is a stated plane");
        };
        let first = p[0].map(|r| r.to_f64());
        let [x, y] = turned(first[0], first[1]);
        let Some(cache) = m.surface_cache(h).plane() else {
            unreachable!("a plane truth carries a plane cache");
        };
        assert_eq!(
            cache.origin().as_array().map(f64::to_bits),
            [x, y, first[2]].map(f64::to_bits),
            "the nearest f64 of the turned first corner {first:?}: {:?}",
            cache.origin()
        );
        seen += 1;
    }
    assert_eq!(seen, 4, "four sides carry the recorded turn");
}

/// **A plane whose pre-motion name is wider than `Rat` is realized from its three points** — a
/// 16-gon of `f64` `cos`/`sin` corners extruded and turned 30° about `x`. The corner at 180° is
/// `(−2.0, 2.4492935982947064e-16)`, a decimal over `10³²`, so the wall into it from the corner at
/// 157.5° has a canonical name no `Rat` holds, and there is no name vector to carry. The oracle is the
/// geometry: the wall faces `(dy, −dx, 0)` along its stated points (`Forward`), turned
/// right-handedly about `x` to `(dy, −dx·c, −dx·s)`; its anchor is the first corner turned the same
/// way. Both are the nearest `f64`s computed from the corners' decimals to 80 digits. Of the six
/// wide walls this is one whose producer normal misses the nearest by an ulp (`…363` for `…366`).
#[test]
fn a_plane_with_a_wide_pre_motion_name_is_realized_from_its_points() {
    let mut m = Model::new();
    let op = extrude_op(&m, regular_ngon(16, 2.0), 3.0);
    let Ok(OpOutput::Extrude { solid, .. }) = apply(&mut m, &op) else {
        panic!("the 16-gon extrudes");
    };
    let s = moved(&mut m, solid, turn(Axis::X, 30));
    let (first, next) = (
        [-1.8477590650225735, 0.7653668647301798, 0.0],
        [-2.0, 2.4492935982947064e-16, 0.0],
    );
    let shell = m.solid(s).outer;
    let wall = m
        .shell(shell)
        .faces
        .iter()
        .map(|&fh| m.face(fh).surface)
        .find(|&h| {
            matches!(m.surface(h), Surface::Plane {
                points: nacre_topo::PlanePoints::Known(p),
                ..
            } if p[0].map(|r| r.to_f64()) == first && p[1].map(|r| r.to_f64()) == next)
        })
        .expect("the wall into the 180° corner");
    let Surface::Plane {
        points: nacre_topo::PlanePoints::Known(p),
        sense,
        ..
    } = m.surface(wall)
    else {
        unreachable!("found above");
    };
    assert!(
        nacre_exact::plane_name_exact(p[0], p[1], p[2])
            .expect("a wall is a plane")
            .narrow()
            .is_none(),
        "the fixture's premise: this wall's pre-motion name is wider than Rat"
    );
    assert_eq!(
        *sense,
        nacre_topo::Orientation::Forward,
        "a wall faces along its points"
    );
    assert!(
        m.surface_motion(wall).is_some(),
        "the turn is recorded, not folded"
    );
    let Some(cache) = m.surface_cache(wall).plane() else {
        unreachable!("a plane truth carries a plane cache");
    };
    assert_eq!(
        cache.normal().as_array().map(f64::to_bits),
        [
            -0.9807852804032304,
            0.16895317489845366,
            0.09754516100806414
        ]
        .map(f64::to_bits),
        "the nearest f64 of the turned wall normal: {:?}",
        cache.normal()
    );
    assert_eq!(
        cache.origin().as_array().map(f64::to_bits),
        [-1.8477590650225735, 0.6628271480711838, 0.3826834323650899].map(f64::to_bits),
        "the nearest f64 of the turned first corner: {:?}",
        cache.origin()
    );
}

/// **`Ceiling` has two walls, and this builds one of each** — otherwise the variant has no
/// population at all to be wrong about (the census corpus measures **zero** of it: every real model
/// there is two motions deep at most, and every coordinate decides on the first rung).
///
/// - **Cost.** A 7° turn and 300 rational translations put the history past
///   `CHEAP_REPLAY_COST_CAP`, so the cheap road never walks it — `CacheDecline::CostCap`.
/// - **Bits.** A coordinate that is exactly `0` decides only once its radius is under the
///   coincidence limit (`Realization::to_f64`). Turning 37° and back sixty times (120 nodes, inside
///   the cap) returns every corner to where it was, so the corners on `y = 0` are true zeros
///   carrying 120 turns of radius — more than the cheap road's two rungs can shrink below `2⁻¹⁸⁰` —
///   `RealizeError::Undecided`. (A coordinate that is not `0` decides inside the cap at 256 bits.)
///
/// **And the promise the variant makes is asserted, not assumed**: a road willing to pay still
/// answers. That is the whole difference between `Ceiling` and `Unrealized` — one says "ask again
/// with a bigger budget", the other says "there is no road" — and without this line the two would
/// be distinguishable only by which branch produced them.
///
/// `validate` runs on the cost-capped model too. Its vertices carry the construction's figure
/// rather than a realization — `Ceiling`, no proven bound; the checker must still find it clean.
#[test]
fn a_ceiling_is_reached_by_cost_and_by_bits_and_the_paid_door_still_answers() {
    // ── the cost wall ──────────────────────────────────────────────────────────────────────
    let mut m = Model::new();
    let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    // A 7° turn gives the box a history, so every translation after it is recorded.
    s = moved(&mut m, s, turn(Axis::Z, 7));
    for _ in 0..300 {
        let iso = Isometry::translation([
            Rat::new(1, 7).expect("1/7"),
            Rat::from_int(0),
            Rat::from_int(0),
        ]);
        s = moved(&mut m, s, iso);
    }

    let vs = live_vertices(&m);
    assert!(!vs.is_empty(), "no live vertices");
    for &vh in &vs {
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Ceiling { .. }),
            "past the cost cap the cheap road stops: {:?}",
            m.vertex_cache(vh)
        );
        assert!(
            matches!(
                realize_vertex_cache(&m, m.vertex(vh)),
                Err(CacheDecline::CostCap)
            ),
            "and says so by name"
        );
        assert!(
            realize_vertex(&m, vh, Precision::NearestF64)
                .expect("the paid door walks the chain")
                .to_f64()
                .is_some(),
            "a cost-capped vertex is not undecidable, only unpaid-for"
        );
    }
    assert!(
        nacre_validate::validate(&m).is_empty(),
        "a model of Ceiling vertices is still a valid b-rep"
    );

    // ── the bits wall ──────────────────────────────────────────────────────────────────────
    let mut m = Model::new();
    let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    for _ in 0..60 {
        s = moved(&mut m, s, turn(Axis::Z, 37));
        s = moved(&mut m, s, turn(Axis::Z, -37));
    }

    let vs = live_vertices(&m);
    let undecided = vs
        .iter()
        .filter(|&&vh| {
            matches!(m.vertex_cache(vh), PointCache::Ceiling { .. })
                && matches!(
                    realize_vertex_cache(&m, m.vertex(vh)),
                    Err(CacheDecline::Cannot(RealizeError::Undecided))
                )
        })
        .count();
    assert!(
        undecided > 0,
        "true zeros under 120 turns must be left undecided by the cheap road's two rungs"
    );
    for &vh in &vs {
        assert!(
            realize_vertex(&m, vh, Precision::NearestF64)
                .expect("the paid door walks the chain")
                .to_f64()
                .is_some(),
            "a vertex past the bits wall is not undecidable, only unpaid-for"
        );
    }
}

/// **The cheap road's second rung decides what the first cannot** — 70 turns of 37° leave six of a
/// box's eight corners undecided at 128 bits; at 256 every one decides, inside the cost cap where a
/// turn costs about a bit (192 + 53 < 256).
#[test]
fn seventy_turns_of_thirty_seven_degrees_are_realized_on_the_second_rung() {
    let mut m = Model::new();
    let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    for _ in 0..70 {
        s = moved(&mut m, s, turn(Axis::Z, 37));
    }
    let vs = live_vertices(&m);
    let first_rung_short = vs
        .iter()
        .filter(|&&vh| {
            realize_vertex(&m, vh, Precision::Bits(128)).is_ok_and(|r| r.to_f64().is_none())
        })
        .count();
    assert!(
        first_rung_short > 0,
        "the fixture's first rung decides everything — it shows nothing"
    );
    for &vh in &vs {
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Realized { .. }),
            "the second rung realizes it: {:?}",
            m.vertex_cache(vh)
        );
    }
}

/// **A frame node costs what it unfolds to.** A sketch on a face rides a frame node that names the
/// face's plane, and a replay walks that plane's whole chain behind it. On a wall of the 7°-and-200-
/// translations box the chain is past the cost cap, so the prism's corners are `Ceiling` on the cache
/// road — by cost, by name — and the paid door realizes every one of them.
#[test]
fn a_sketch_on_a_deep_face_waits_for_the_paid_door() {
    let mut m = translated_chain(200);
    let s = m.live_solids()[0];
    let wall = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .copied()
        .find(|&f| m.surface_motion(m.face(f).surface).is_some())
        .expect("a wall rides the chain");
    let frame = nacre_ops::face_sketch_frame(&m, wall).expect("a planar live face");
    let profile = nacre_ops::Profile2d::polygon(vec![
        p2(0.25, 0.25),
        p2(0.75, 0.25),
        p2(0.75, 0.75),
        p2(0.25, 0.75),
    ])
    .expect("a square");
    let OpOutput::Extrude { solid: prism, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 0.5,
        },
    )
    .expect("a prism on the deep wall") else {
        unreachable!()
    };
    let corners: Vec<_> = live_vertices(&m)
        .into_iter()
        .filter(|&vh| m.reachable_from(&[prism]).vertices.contains(&vh))
        .collect();
    assert!(!corners.is_empty(), "the prism has corners");
    for &vh in &corners {
        assert_eq!(
            realize_vertex_cache(&m, m.vertex(vh)).err(),
            Some(CacheDecline::CostCap),
            "the cheap road counts the frame's chain and stops: {:?}",
            m.vertex_cache(vh)
        );
        assert!(
            matches!(m.vertex_cache(vh), PointCache::Ceiling { .. }),
            "{:?}",
            m.vertex_cache(vh)
        );
    }
    let report = nacre_ops::refine_caches(&mut m);
    assert!(report.vertices.refined >= corners.len(), "{report:?}");
    for &vh in &corners {
        assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
    }
}

/// **A nameless datum costs what its vertices' chains cost.** Its witness — the plane the
/// judging table and the realization roads read — realizes its defining vertices through their own
/// carriers' chains, so a datum through a corner of the 7°-and-200-translations box and two corners
/// of a box that never moved sits behind that history. On the cheap road the datum's own cache and
/// the corners of a prism on it stop by cost, and the paid door raises them.
#[test]
fn a_nameless_datum_on_a_deep_history_waits_for_the_paid_door() {
    let mut m = translated_chain(200);
    let deep = m.live_solids()[0];
    let still = cuboid(&mut m, [10.0, 0.0, 0.0], [11.0, 1.0, 1.0]);
    let corner = |m: &Model, s: Handle<Solid>, k: usize| {
        let top = m.shell(m.solid(s).outer).faces[1];
        m.he_start(m.face(top).outer.half_edges[k])
    };
    let vs = [
        corner(&m, still, 0),
        corner(&m, still, 1),
        corner(&m, deep, 0),
    ];
    let OpOutput::DatumPlane { plane, frame } = apply(
        &mut m,
        &Operation::DatumPlane {
            def: nacre_ops::DatumDef::ThroughVertices(vs),
        },
    )
    .expect("a datum through mixed frames") else {
        unreachable!()
    };
    assert!(
        m.surface_name(plane).is_none(),
        "the datum is nameless — its vertices share no frame"
    );
    assert_eq!(
        m.surface_cache_standing(plane),
        nacre_topo::CacheStanding::Ceiling,
        "the datum's cache stops by cost"
    );
    let profile = nacre_ops::Profile2d::polygon(vec![
        p2(0.25, 0.25),
        p2(0.75, 0.25),
        p2(0.75, 0.75),
        p2(0.25, 0.75),
    ])
    .expect("a square");
    let OpOutput::Extrude { solid: prism, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 0.5,
        },
    )
    .expect("a prism on the datum") else {
        unreachable!()
    };
    let corners: Vec<_> = m.reachable_from(&[prism]).vertices.into_iter().collect();
    assert!(!corners.is_empty(), "the prism has corners");
    for &vh in &corners {
        assert_eq!(
            realize_vertex_cache(&m, m.vertex(vh)).err(),
            Some(CacheDecline::CostCap),
            "the cheap road counts the datum's vertices' chains and stops: {:?}",
            m.vertex_cache(vh)
        );
    }
    // A vertex the nameless datum carries directly — no frame node in between, so its cost is the
    // datum's own replay depth, which the datum's motion (none) does not show.
    let def = Vertex::ThreePlane([m.seeded_plane(Axis::X), m.seeded_plane(Axis::Y), plane]);
    assert_eq!(
        realize_vertex_cache(&m, &def).err(),
        Some(CacheDecline::CostCap),
        "a carrier costs its own replay depth, not its motion's"
    );
    let report = nacre_ops::refine_caches(&mut m);
    assert!(report.vertices.refined >= corners.len(), "{report:?}");
    assert_eq!(
        m.surface_cache_standing(plane),
        nacre_topo::CacheStanding::Realized,
        "the paid door realizes the datum"
    );
    for &vh in &corners {
        assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
    }
}

/// **A nameless datum costs all three of its vertices' chains, not the deepest one.** Its witness
/// replays each defining vertex through its own chain, so three boxes turned by different angles and
/// each moved 70 times give three corners well under the cost cap that together are over it: the
/// datum's cache and the corners of a prism on it stop by cost on the cheap road, and the paid door
/// raises them.
#[test]
fn a_nameless_datum_costs_the_sum_of_its_vertices_chains() {
    let mut m = Model::new();
    let mut corners = Vec::new();
    for (k, deg) in [7i128, 11, 13].into_iter().enumerate() {
        let x = 5.0 * k as f64;
        let mut s = cuboid(&mut m, [x, 0.0, 0.0], [x + 1.0, 1.0, 1.0]);
        s = moved(&mut m, s, turn(Axis::Z, deg));
        for _ in 0..70 {
            let iso = Isometry::translation([
                Rat::new(1, 7).expect("1/7"),
                Rat::from_int(0),
                Rat::from_int(0),
            ]);
            s = moved(&mut m, s, iso);
        }
        let top = m.shell(m.solid(s).outer).faces[1];
        corners.push(m.he_start(m.face(top).outer.half_edges[0]));
    }
    for &v in &corners {
        let (_, frame) = m
            .vertex_meet(v)
            .expect("each corner is exact in its own frame");
        let leaf = frame.expect("behind its box's chain");
        assert!(
            !m.chain_deeper_than(leaf, 192),
            "each corner alone is under the cap"
        );
    }
    let OpOutput::DatumPlane { plane, frame } = apply(
        &mut m,
        &Operation::DatumPlane {
            def: nacre_ops::DatumDef::ThroughVertices([corners[0], corners[1], corners[2]]),
        },
    )
    .expect("a datum through three frames") else {
        unreachable!()
    };
    assert!(m.surface_name(plane).is_none(), "the datum is nameless");
    assert_eq!(
        m.surface_cache_standing(plane),
        nacre_topo::CacheStanding::Ceiling,
        "the three chains together are past the cap"
    );
    let profile = nacre_ops::Profile2d::polygon(vec![
        p2(0.25, 0.25),
        p2(0.75, 0.25),
        p2(0.75, 0.75),
        p2(0.25, 0.75),
    ])
    .expect("a square");
    let OpOutput::Extrude { solid: prism, .. } = apply(
        &mut m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 0.5,
        },
    )
    .expect("a prism on the datum") else {
        unreachable!()
    };
    let on_it: Vec<_> = m.reachable_from(&[prism]).vertices.into_iter().collect();
    for &vh in &on_it {
        assert_eq!(
            realize_vertex_cache(&m, m.vertex(vh)).err(),
            Some(CacheDecline::CostCap),
            "{:?}",
            m.vertex_cache(vh)
        );
    }
    nacre_ops::refine_caches(&mut m);
    assert_eq!(
        m.surface_cache_standing(plane),
        nacre_topo::CacheStanding::Realized
    );
    for &vh in &on_it {
        assert!(matches!(m.vertex_cache(vh), PointCache::Realized { .. }));
    }
}

/// A box turned 7° and then carrying `n` recorded translation nodes — the turn is irrational, so
/// it is recorded, and once a history exists every motion after it is recorded too (a fresh box
/// would carry a translation into its statements). The chain is `n + 1` deep on the walls; the
/// z-caps, which a turn about `z` and a slide along `x` both fix, stay world-stated.
fn translated_chain(n: usize) -> Model {
    let mut m = Model::new();
    let s = chain_box(&mut m);
    let s = moved(&mut m, s, turn(Axis::Z, 7));
    moved_along_x(&mut m, s, n, 1);
    m
}

/// The box [`translated_chain`] moves.
fn chain_box(m: &mut Model) -> Handle<Solid> {
    cuboid(m, [0.0; 3], [2.0, 3.0, 4.0])
}

/// The upright cylinder the deep-cylinder locks move.
fn chain_cylinder(m: &mut Model) -> Handle<Solid> {
    nacre_ops::fixtures::cylinder(
        m,
        Point3::from_array([1.0, 0.5, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        0.75,
        2.0,
    )
    .solid
}

/// `s` moved `times` times by `sevenths / 7` along `x` — each move a recorded node once the body
/// has a history, so `times = 300` is past the cheap road's cost cap.
fn moved_along_x(
    m: &mut Model,
    mut s: Handle<Solid>,
    times: usize,
    sevenths: i128,
) -> Handle<Solid> {
    for _ in 0..times {
        let iso = Isometry::translation([
            Rat::new(sevenths, 7).expect("a seventh"),
            Rat::from_int(0),
            Rat::from_int(0),
        ]);
        s = moved(m, s, iso);
    }
    s
}

/// **The paid door raises every `Ceiling`, to exactly what the expensive road says, and
/// touches nothing else.**
///
/// The fixture is a 7° turn and 300 rational translations: past the cheap road's cost cap, so every
/// live vertex is `Ceiling` — and decidable at the first rung once something is willing to walk the
/// chain, so the door must raise all of them rather than report them as left behind.
#[test]
fn the_refine_door_raises_every_ceiling_to_the_realization() {
    let mut m = translated_chain(300);
    let vs = live_vertices(&m);
    let ceilings = vs
        .iter()
        .filter(|&&vh| matches!(m.vertex_cache(vh), PointCache::Ceiling { .. }))
        .count();
    assert!(ceilings > 0, "the fixture must produce Ceilings to raise");

    // What the expensive road says, asked *before* the door runs so this is an independent oracle
    // rather than a restatement of what the door wrote.
    let want: Vec<[f64; 3]> = vs
        .iter()
        .map(|&vh| {
            realize_vertex(&m, vh, Precision::NearestF64)
                .expect("the paid road realizes a translated corner")
                .to_f64()
                .expect("and names an f64")
                .0
        })
        .collect();

    let report = nacre_ops::refine_caches(&mut m).vertices;
    assert_eq!(report.refined, ceilings, "every Ceiling is raised");
    assert_eq!(report.left_undecided, 0, "and none is left behind");
    for (&vh, w) in vs.iter().zip(&want) {
        let PointCache::Realized { value: coord, .. } = *m.vertex_cache(vh) else {
            panic!("a raised vertex is Realization: {:?}", m.vertex_cache(vh));
        };
        assert_eq!(
            coord.as_array(),
            *w,
            "and holds the realization, bit for bit"
        );
    }

    // Idempotent: nothing is a `Ceiling` any more, so there is nothing to pay for.
    assert_eq!(nacre_ops::refine_caches(&mut m).vertices.refined, 0);
    assert!(
        nacre_validate::validate(&m).is_empty(),
        "and the refined model is still a valid b-rep"
    );
}

/// **`refine_caches_of` pays for the solids it is given, and leaves the others' cells alone.**
///
/// The shape an application makes: a solid and a copy of it (a script layer copies before every
/// consumption, so its intermediates stay live). The copy restates its source's surfaces — so the
/// two share surface handles — but owns its own vertices and edges, which the copy re-realized on
/// the cheap road and so stand at `Ceiling` past the 300-motion chain. Refining the source must
/// raise its own vertices and leave the copy's vertex caches and edge curves exactly as they were;
/// refining the whole model afterwards then raises the copy's and none of the source's.
#[test]
fn the_refine_door_pays_for_the_solids_it_is_given() {
    let mut m = translated_chain(300);
    let a = m.live_solids()[0];
    let b = match apply(&mut m, &Operation::Copy { solid: a }).expect("copy") {
        OpOutput::Copy { solid } => solid,
        other => panic!("{other:?}"),
    };
    let (ra, rb) = (m.reachable_from(&[a]), m.reachable_from(&[b]));

    // The two premises the rest stands on.
    assert!(
        rb.vertices
            .iter()
            .all(|&v| matches!(m.vertex_cache(v), PointCache::Ceiling { .. })),
        "the copy's vertices stand at Ceiling"
    );
    let surfaces = |r: &nacre_topo::Reachable| -> std::collections::HashSet<_> {
        r.faces.iter().map(|&f| m.face(f).surface).collect()
    };
    assert!(
        surfaces(&rb).is_subset(&surfaces(&ra)),
        "the copy carries its source's surfaces"
    );

    let curves = |m: &Model| -> Vec<String> {
        let mut es: Vec<_> = rb.edges.iter().copied().collect();
        es.sort_by_key(|e| e.index());
        es.iter()
            .map(|&e| format!("{:?}", m.edge_curve(e)))
            .collect()
    };
    let b_curves = curves(&m);

    let first = nacre_ops::refine_caches_of(&mut m, &[a]);
    assert_eq!(first.vertices.refined, ra.vertices.len(), "{first:?}");
    assert!(
        rb.vertices
            .iter()
            .all(|&v| matches!(m.vertex_cache(v), PointCache::Ceiling { .. })),
        "the copy's vertices were left alone"
    );
    assert_eq!(
        curves(&m),
        b_curves,
        "the copy's edge curves were left alone"
    );

    let rest = nacre_ops::refine_caches(&mut m);
    assert_eq!(rest.vertices.refined, rb.vertices.len(), "{rest:?}");
    assert!(
        nacre_validate::validate(&m).is_empty(),
        "and the refined model is still a valid b-rep"
    );
}

/// **The door raises every surface `Ceiling` too, and the planes it writes agree with the
/// vertices it writes** — two roads to one geometry: a plane cache from the carried name of its
/// statement, a vertex from the meet of its three carriers.
///
/// The fixture's walls ride the 7° turn and 300 translations — past the cheap road's cost cap, so
/// the funnel left them `Ceiling` with the producer's figure. Every corner is realized first, on
/// the expensive road, as the oracle (asked before the door, so it is not what the door wrote).
/// After the door each corner lies on each of its face's planes within what the two correct
/// roundings and the `f64` residual can account for. Before the door that same bound fails
/// somewhere — the figure is the previous cache moved in `f64`, 300 times — or the check would
/// measure nothing. (Checked against the corners' own caches it would not: those figures moved
/// with the planes', and two caches that drifted together agree.)
#[test]
fn the_refine_door_raises_every_surface_ceiling_onto_its_corners() {
    let mut m = translated_chain(300);
    let live_surfaces = |m: &Model| -> Vec<Handle<Surface>> {
        let mut out: Vec<_> = m
            .reachable()
            .faces
            .into_iter()
            .map(|f| m.face(f).surface)
            .collect();
        out.sort_by_key(|h| h.index());
        out.dedup();
        out
    };
    let ceilings = live_surfaces(&m)
        .into_iter()
        .filter(|&h| m.surface_cache_standing(h) == nacre_topo::CacheStanding::Ceiling)
        .count();
    assert!(
        ceilings > 0,
        "the fixture must leave surface Ceilings to raise"
    );

    let truth: std::collections::HashMap<Handle<Vertex>, Point3> = live_vertices(&m)
        .into_iter()
        .map(|vh| {
            let r = realize_vertex(&m, vh, Precision::NearestF64)
                .expect("the paid road realizes a translated corner");
            (vh, Point3::from_array(r.to_f64().expect("an f64").0))
        })
        .collect();
    // The largest corner residual over every face, against what the roundings allow.
    let worst_excess = |m: &Model| -> f64 {
        let half_ulp = |v: f64| (f64::from_bits(v.abs().to_bits() + 1) - v.abs()) / 2.0;
        let mut worst = f64::NEG_INFINITY;
        for f in m.reachable().faces {
            let face = m.face(f);
            let Some(pl) = m.surface_cache(face.surface).plane() else {
                continue;
            };
            let (o, n) = (pl.origin(), pl.normal());
            for he in &face.outer.half_edges {
                let v = truth[&m.edge(he.edge).vertices[0]];
                let d = v - o;
                let residual = n.dot(d).abs();
                // n off by half an ulp per component, the anchor and the corner by theirs, and
                // the dot product's own rounding.
                let allowed = 3f64.sqrt() * f64::EPSILON / 2.0 * d.norm()
                    + (0..3)
                        .map(|k| half_ulp(o.as_array()[k]) + half_ulp(v.as_array()[k]))
                        .sum::<f64>()
                    + 4.0 * f64::EPSILON * d.norm();
                worst = worst.max(residual - allowed);
            }
        }
        worst
    };
    assert!(
        worst_excess(&m) > 0.0,
        "before the door the producer's figures must miss somewhere, or this measures nothing"
    );

    let report = nacre_ops::refine_caches(&mut m);
    assert_eq!(
        report.surfaces.refined, ceilings,
        "every surface Ceiling is raised"
    );
    assert_eq!(report.surfaces.left_undecided, 0, "and none is left behind");
    for h in live_surfaces(&m) {
        assert_eq!(
            m.surface_cache_standing(h),
            nacre_topo::CacheStanding::Realized,
            "surface {} after the door",
            h.index()
        );
    }
    let excess = worst_excess(&m);
    assert!(
        excess <= 0.0,
        "a raised plane misses its realized corners by {excess:e} past the roundings"
    );

    // A second call raises nothing and moves no curve: no cache rises, and every edge cache —
    // curve, bound and standing — comes back bit for bit.
    let caches = |m: &Model| -> Vec<nacre_topo::EdgeCache> {
        (0..m.edge_count() as u32)
            .filter_map(|i| m.edge_handle_at(i))
            .map(|h| m.edge_cache(h).clone())
            .collect()
    };
    let first = caches(&m);
    let again = nacre_ops::refine_caches(&mut m);
    assert_eq!(
        (
            again.vertices.refined,
            again.surfaces.refined,
            again.edges.refined
        ),
        (0, 0, 0),
        "{again:?}"
    );
    assert_eq!(first, caches(&m), "a second door moves no edge cache");
}

/// **Same log, same door, same file — and the door shows in the file.** Two models built by
/// the same operations and refined export byte-identical STEP: the door is a function of the
/// definitions, so it cannot make two agreeing models disagree on the way out. And the refined
/// file is not the unrefined one — otherwise the agreement would say nothing about the door (the
/// same log exports the same bytes with or without it).
#[test]
fn a_refined_model_exports_the_same_bytes_twice() {
    let (mut a, mut b) = (translated_chain(300), translated_chain(300));
    // The whole file, header included: its time stamp is the caller's, so it cannot differ.
    let data = |m: &Model| nacre_step::to_step(m, crate::fixtures::STAMP).expect("export");
    let unrefined = data(&a);
    nacre_ops::refine_caches(&mut a);
    nacre_ops::refine_caches(&mut b);
    assert_eq!(data(&a), data(&b));
    assert_ne!(data(&a), unrefined, "the door must reach the file");
}

/// **The door raises a cylinder too** — a cylinder solid turned 7° and carried 300 recorded
/// translations is past the cheap road's cost cap, so its lateral cache is the producer's figure,
/// `Ceiling`. After the door it is `Realized`, and the seam corners — realized beforehand on the
/// expensive road, as the oracle — lie at the radius from its axis within what the roundings allow
/// (the seam point and the cylinder replay the same chain, so this checks the cache's frame and
/// rounding rather than the replay). Before the door the same bound fails, or it measures nothing.
#[test]
fn the_refine_door_raises_a_deep_cylinder() {
    let mut m = Model::new();
    let c = chain_cylinder(&mut m);
    let s = moved(&mut m, c, turn(Axis::Z, 7));
    let s = moved_along_x(&mut m, s, 300, 1);
    let lateral = m
        .shell(m.solid(s).outer)
        .faces
        .iter()
        .map(|&f| m.face(f).surface)
        .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }))
        .expect("a lateral face");
    assert_eq!(
        m.surface_cache_standing(lateral),
        nacre_topo::CacheStanding::Ceiling,
        "the fixture must leave the cylinder Ceiling"
    );
    let truth: Vec<Point3> = live_vertices(&m)
        .into_iter()
        .map(|vh| {
            let r = realize_vertex(&m, vh, Precision::NearestF64).expect("a seam point realizes");
            Point3::from_array(r.to_f64().expect("an f64").0)
        })
        .collect();
    let worst_excess = |m: &Model| -> f64 {
        let Some(cyl) = m.surface_cache(lateral).cylinder() else {
            unreachable!("a cylinder truth has a cylinder cache")
        };
        let (o, a, r) = (cyl.axis().origin(), cyl.axis().direction(), cyl.radius());
        let half_ulp = |v: f64| (f64::from_bits(v.abs().to_bits() + 1) - v.abs()) / 2.0;
        truth
            .iter()
            .map(|&v| {
                let d = v - o;
                let off = (d - a * a.dot(d)).norm();
                let allowed = 3f64.sqrt() * f64::EPSILON / 2.0 * d.norm()
                    + (0..3)
                        .map(|k| half_ulp(o.as_array()[k]) + half_ulp(v.as_array()[k]))
                        .sum::<f64>()
                    + half_ulp(r)
                    + 8.0 * f64::EPSILON * d.norm();
                (off - r).abs() - allowed
            })
            .fold(f64::NEG_INFINITY, f64::max)
    };
    assert!(
        worst_excess(&m) > 0.0,
        "before the door the producer's figure must miss somewhere, or this measures nothing"
    );
    let report = nacre_ops::refine_caches(&mut m);
    assert!(report.surfaces.refined >= 1, "{report:?}");
    assert_eq!(report.surfaces.left_undecided, 0, "{report:?}");
    assert_eq!(
        m.surface_cache_standing(lateral),
        nacre_topo::CacheStanding::Realized
    );
    let excess = worst_excess(&m);
    assert!(
        excess <= 0.0,
        "a raised cylinder misses its realized seam corners by {excess:e} past the roundings"
    );
}

/// **The door carries the edges with it** — the order problem.
///
/// An edge's curve is derived from its endpoints' coordinates when the edge is pushed. That is safe
/// only while coordinates never move after the fact; this door moves them. So the door re-derives,
/// and the proof is that a rebuild *afterwards*, on the door's own budget, finds nothing left to
/// do.
#[test]
fn the_refine_door_carries_the_edges_with_it() {
    let mut m = translated_chain(300);
    let before: Vec<_> = (0..m.edge_count() as u32)
        .filter_map(|i| m.edge_handle_at(i))
        .map(|h| (h, m.edge(h)))
        .map(|(h, _)| m.edge_curve(h))
        .collect();
    assert!(nacre_ops::refine_caches(&mut m).vertices.refined > 0);

    let after: Vec<_> = (0..m.edge_count() as u32)
        .filter_map(|i| m.edge_handle_at(i))
        .map(|h| (h, m.edge(h)))
        .map(|(h, _)| m.edge_curve(h))
        .collect();
    assert_ne!(
        before, after,
        "if the curves did not move, this fixture proves nothing about carrying them"
    );

    // The whole cache — curve, bound and standing.
    let caches = |m: &Model| -> Vec<nacre_topo::EdgeCache> {
        (0..m.edge_count() as u32)
            .filter_map(|i| m.edge_handle_at(i))
            .map(|h| m.edge_cache(h).clone())
            .collect()
    };
    let door = caches(&m);
    nacre_ops::rebuild_edges_paid(&mut m);
    assert_eq!(
        door,
        caches(&m),
        "the door already re-derived every live curve"
    );
}

/// One population for [`the_refine_door_leaves_every_deep_line_and_circle_nearest`]: a body, the
/// turn that gives it a history, and what is built on the moved body (the body itself, or the
/// solids standing on it) — the solids the door is handed and the lock reads.
type DeepEdges = (
    &'static str,
    fn(&mut Model) -> Handle<Solid>,
    Isometry,
    fn(&mut Model, Handle<Solid>) -> Vec<Handle<Solid>>,
);

/// The deep build of `fixture` — 300 moves of `1/7` after its turn — or its shallow twin, one move
/// of `300/7`: the same truth on a chain of two.
fn deep_edges_build(m: &mut Model, fixture: &DeepEdges, deep: bool) -> Vec<Handle<Solid>> {
    let (_, body, first, on) = fixture;
    let s = body(m);
    let s = moved(m, s, *first);
    let s = if deep {
        moved_along_x(m, s, 300, 1)
    } else {
        moved_along_x(m, s, 1, 300)
    };
    on(m, s)
}

/// A square prism on `frame`.
fn square_on(m: &mut Model, frame: SketchFrame) -> Handle<Solid> {
    let profile = Profile2d::polygon(vec![
        p2(0.25, 0.25),
        p2(0.75, 0.25),
        p2(0.75, 0.75),
        p2(0.25, 0.75),
    ])
    .expect("a square");
    extruded(m, frame, profile)
}

fn extruded(m: &mut Model, frame: SketchFrame, profile: Profile2d) -> Handle<Solid> {
    let OpOutput::Extrude { solid, .. } = apply(
        m,
        &Operation::Extrude {
            frame,
            profile,
            dist: 0.5,
        },
    )
    .expect("a prism") else {
        unreachable!()
    };
    solid
}

/// A square pad on the datum `3x + 4y = 12`, through three corners of a world box. No face of the
/// model lies on that plane, so the datum keeps its `Through` statement — a face by reference,
/// which makes every later move of the pad a recorded node — and its normal `(3, 4, 0) / 5` is a
/// rational unit, so the frame stands in the world and the pad's planes keep their names.
fn pad_on_a_fresh_datum(m: &mut Model) -> Handle<Solid> {
    let base = cuboid(m, [0.0; 3], [4.0, 3.0, 1.0]);
    let corner = |m: &Model, want: [f64; 3]| {
        m.reachable_from(&[base])
            .vertices
            .into_iter()
            .find(|&v| m.vertex_point(v).as_array() == want)
            .expect("a corner of the box")
    };
    let through = [[4.0, 0.0, 0.0], [0.0, 3.0, 0.0], [4.0, 0.0, 1.0]].map(|p| corner(m, p));
    let OpOutput::DatumPlane { frame, .. } = apply(
        m,
        &Operation::DatumPlane {
            def: nacre_ops::DatumDef::ThroughVertices(through),
        },
    )
    .expect("a datum") else {
        unreachable!()
    };
    square_on(m, frame)
}

/// `s` bored along its datum's normal by a cylinder stated in the world, then turned 7° about `x`:
/// the boolean takes the bore's rims onto the pad's named caps, which carry the pad's chain, and
/// the turn adds one node to the cylinder's empty chain and one to the caps' 300.
fn bored_and_turned(m: &mut Model, s: Handle<Solid>) -> Vec<Handle<Solid>> {
    let corners: Vec<_> = m
        .reachable_from(&[s])
        .vertices
        .into_iter()
        .map(|v| m.vertex_point(v))
        .collect();
    // The corners' sum moves by ulps with the set's order and with the deep chain's unrefined
    // caches; on a grid of 1/1024 the middle is one number on both models — each coordinate lies a
    // fifth of a step or more from a rounding edge.
    let mid = corners
        .iter()
        .fold(Vector3::from_array([0.0; 3]), |acc, p| {
            acc + Vector3::from_array(p.as_array())
        })
        .as_array()
        .map(|x| (x / corners.len() as f64 * 1024.0).round() / 1024.0);
    let axis = Vector3::from_array([0.6, 0.8, 0.0]);
    let bore = nacre_ops::fixtures::cylinder_with_seam(
        m,
        Point3::from_array(mid) - axis,
        axis,
        Vector3::from_array([0.0, 0.0, 1.0]),
        0.1,
        2.0,
    )
    .solid;
    let bored = boolean(m, BoolKind::Cut, s, bore).expect("a bore")[0];
    let turned = moved(m, bored, turn(Axis::X, 7));
    vec![turned]
}

/// A rod of radius 2 about `z` cut at `z = 5 + x/2` — its top rim a circle tilted `[1, 0]`.
fn oblique_cut_rod(m: &mut Model) -> Handle<Solid> {
    let rod = nacre_ops::fixtures::cylinder_with_seam(
        m,
        Point3::from_array([0.0, 3.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        2.0,
        10.0,
    )
    .solid;
    let pts = [(3.5, -3.0), (6.5, 3.0), (12.0, 3.0), (12.0, -3.0)]
        .map(|(u, v)| nacre_math::Point2::from_array([u, v]))
        .to_vec();
    let ring = nacre_ops::Ring2d::polygon_decimal(pts).expect("a polygon");
    let profile = nacre_ops::from_paths(vec![ring])
        .expect("one profile")
        .remove(0);
    let Ok(OpOutput::Extrude { solid: prism, .. }) = apply(
        m,
        &Operation::Extrude {
            frame: SketchFrame::world(m, Axis::Y),
            profile,
            dist: 6.0,
        },
    ) else {
        panic!("the prism extrudes")
    };
    boolean(m, BoolKind::Cut, rod, prism).expect("the rod cuts")[0]
}

/// **After the refine door, every line and circle on a deep chain is the nearest `f64` of its
/// truth.** Past the cheap road's cost cap an edge's direction or centre is left to a meet of
/// caches; the door re-derives every edge on the paid budget. Nine populations: boxes, cylinders,
/// a windowed boss, a bored plate and a rod cut obliquely (its top rim tilted) turned off the
/// quarters and moved 300 times — rotation and
/// translation nodes — a disk and a square sketched on a wall of the deep box — frame nodes — and
/// a bored pad whose rims the cheap road gives up on for their cap alone. A box turned about `x`
/// keeps its `x` walls stated in the world, which the moves along `x` then carry, so its corners
/// are met by the mixed road; turned about `z` they share one frame.
///
/// **A cap alone past the cost cap.** The pad stands on a `Through` datum, so its 300 moves are
/// recorded nodes under names that still fold; the bore is a cylinder stated in the world, which
/// the boolean takes onto those named caps; the closing 7° turn then adds one node to the
/// cylinder's empty chain and one to the caps' 300, and leaves the caps without a name.
///
/// Each edge is held to three things, collected and asserted once:
/// * **Before the door** some line and some circle of each population is off — else the fixture
///   measures nothing. A square or a disk on a nameless datum through a deep corner is not such
///   a population: its edges are the nearest before the door.
/// * **After it**, the instrument at 512 bits gives the same bits. A line is held to its two
///   endpoints' own realizations (`nacre_ops::line_direction_from_endpoints`): where both are met
///   in a shared frame that road shares nothing with the edge's plane coefficients, and an endpoint
///   met by the mixed road reads the same witness planes the edge road does, so the two are counted
///   apart. A circle is held to `nacre_ops::audit_rim_centre` — the same replay of the axis and the
///   same plane coefficients met again at 512 bits, plus the cached centre within its half ulps of
///   the cap and the axis — which sees a rung that stopped short but not a fault in the replay or
///   the witness plane.
/// * **A tilted rim** is not realized before the door — its tilt is the plane cache's normal's, the
///   cheap road having stopped — and is after it, its tilt the paid road's.
/// * **Against the shallow twin** — the same truth on a chain of two, realized by the cheap road
///   at push — every curve has the same bits: the depth changes nothing, which is what the circle
///   instrument cannot say alone.
///
/// And the door leaves nothing `validate` cannot hold: some vertex or curve cache states no bound
/// before it, and every one it walked is realized after.
#[test]
fn the_refine_door_leaves_every_deep_line_and_circle_nearest() {
    let fixtures: [DeepEdges; 9] = [
        ("box Z7", chain_box, turn(Axis::Z, 7), |_, s| vec![s]),
        ("box X7", chain_box, turn(Axis::X, 7), |_, s| vec![s]),
        ("cylinder Z7", chain_cylinder, turn(Axis::Z, 7), |_, s| {
            vec![s]
        }),
        ("cylinder X7", chain_cylinder, turn(Axis::X, 7), |_, s| {
            vec![s]
        }),
        (
            "windowed boss Y37",
            |m| nacre_ops::fixtures::windowed_boss(m, 0.6, -1.0),
            turn(Axis::Y, 37),
            |_, s| vec![s],
        ),
        (
            "bored plate X7",
            |m| {
                let plate = cuboid(m, [-3.0, -3.0, 0.0], [3.0, 3.0, 2.0]);
                let bore = nacre_ops::fixtures::cylinder(
                    m,
                    Point3::from_array([0.3, 0.2, -1.0]),
                    Vector3::from_array([0.0, 0.0, 1.0]),
                    1.25,
                    4.0,
                )
                .solid;
                boolean(m, BoolKind::Cut, plate, bore).expect("a bore")[0]
            },
            turn(Axis::X, 7),
            |_, s| vec![s],
        ),
        ("on a deep wall", chain_box, turn(Axis::Z, 7), |m, s| {
            let wall = m
                .shell(m.solid(s).outer)
                .faces
                .iter()
                .copied()
                .find(|&f| m.surface_motion(m.face(f).surface).is_some())
                .expect("a wall rides the chain");
            let frame = nacre_ops::face_sketch_frame(m, wall).expect("a planar live face");
            let circle = nacre_ops::from_paths(vec![
                nacre_ops::Ring2d::circle(p2(1.5, 0.5), 0.25).expect("a circle"),
            ])
            .expect("a disk")
            .remove(0);
            let disk = extruded(m, frame, circle);
            vec![disk, square_on(m, frame)]
        }),
        (
            "bored pad on a fresh datum",
            pad_on_a_fresh_datum,
            Isometry::translation([Rat::from_int(0); 3]),
            bored_and_turned,
        ),
        (
            "oblique-cut rod X7",
            oblique_cut_rod,
            turn(Axis::X, 7),
            |_, s| vec![s],
        ),
    ];
    // The cheap road's cost cap (`CHEAP_REPLAY_COST_CAP`).
    const CAP: usize = 192;
    #[derive(Default, Debug)]
    struct Count {
        lines: usize,
        unshared: usize,
        rulings: usize,
        circles: usize,
        cap_only: usize,
        tilted: usize,
        tilted_realized: usize,
        lines_off: usize,
        circles_off: usize,
    }
    let count = |m: &Model, solids: &[Handle<Solid>], bad: &mut Vec<String>, tag: &str| {
        let mut c = Count::default();
        let mut edges: Vec<_> = m.reachable_from(solids).edges.into_iter().collect();
        edges.sort_by_key(|e| e.index());
        for eh in edges {
            let [s0, s1] = m.edge(eh).surfaces;
            let cylinder = [s0, s1]
                .into_iter()
                .find(|&h| matches!(m.surface(h), Surface::Cylinder { .. }));
            match &m.edge_curve(eh) {
                nacre_geom::Curve::Line(l) => {
                    c.lines += 1;
                    c.rulings += usize::from(cylinder.is_some());
                    let e = m.edge(eh);
                    let d = m.vertex_point(e.vertices[1]) - m.vertex_point(e.vertices[0]);
                    let Some((u, shared)) = nacre_ops::line_direction_from_endpoints(m, eh, 512)
                    else {
                        bad.push(format!("{tag}: e{} undecided at 512 bits", eh.index()));
                        continue;
                    };
                    c.unshared += usize::from(!shared);
                    let u = if Vector3::from_array(u).dot(d) < 0.0 {
                        u.map(|x| 0.0 - x)
                    } else {
                        u
                    };
                    if u.map(f64::to_bits) != l.direction().as_array().map(f64::to_bits) {
                        c.lines_off += 1;
                    }
                }
                nacre_geom::Curve::Ellipse(circle) => {
                    c.circles += 1;
                    if circle.tilt().is_some() {
                        c.tilted += 1;
                        c.tilted_realized += usize::from(
                            m.edge_cache(eh).standing() == nacre_topo::CacheStanding::Realized,
                        );
                    }
                    let cyl = cylinder.expect("a circle has a cylinder carrier");
                    let cap = if cyl == s0 { s1 } else { s0 };
                    let cyl_deep = m
                        .surface_motion(cyl)
                        .is_some_and(|leaf| m.chain_deeper_than(leaf, CAP));
                    let cap_deep =
                        m.world_plane_name(cap).is_err() && m.plane_replay_depth(cap, CAP) > CAP;
                    c.cap_only += usize::from(cap_deep && !cyl_deep);
                    let a = nacre_ops::audit_rim_centre(m, eh, 512).expect("a readable rim");
                    match (a.centre, a.on_cap, a.on_axis) {
                        (Some(t), Some(on_cap), Some(on_axis)) => {
                            if t.map(f64::to_bits) != circle.center().as_array().map(f64::to_bits)
                                || !on_cap
                                || !on_axis
                            {
                                c.circles_off += 1;
                            }
                        }
                        _ => bad.push(format!("{tag}: e{} undecided at 512 bits", eh.index())),
                    }
                }
                nacre_geom::Curve::PairArc(_) => {
                    unreachable!("no operation makes an edge two cylinders share")
                }
            }
        }
        c
    };
    let curves = |m: &Model, solids: &[Handle<Solid>]| -> Vec<String> {
        let mut edges: Vec<_> = m.reachable_from(solids).edges.into_iter().collect();
        edges.sort_by_key(|e| e.index());
        edges
            .into_iter()
            .map(|e| format!("{:?}", m.edge_curve(e)))
            .collect()
    };
    let mut bad = Vec::new();
    let mut total = Count::default();
    for fixture in &fixtures {
        let tag = fixture.0;
        let mut m = Model::new();
        let solids = deep_edges_build(&mut m, fixture, true);
        let before = count(&m, &solids, &mut bad, tag);
        if before.lines > 0 && before.lines_off == 0 {
            bad.push(format!(
                "{tag}: no line is off before the door — it shows nothing"
            ));
        }
        if before.circles > 0 && before.circles_off == 0 {
            bad.push(format!(
                "{tag}: no circle is off before the door — it shows nothing"
            ));
        }
        if before.tilted > 0 && before.tilted_realized == before.tilted {
            bad.push(format!(
                "{tag}: every tilted rim is realized before the door — it shows nothing"
            ));
        }
        // What `validate` cannot hold: a vertex or a curve whose cache states no bound.
        let unheld = |m: &Model| -> usize {
            let reach = m.reachable_from(&solids);
            let realized = nacre_topo::CacheStanding::Realized;
            reach
                .vertices
                .iter()
                .filter(|&&v| m.vertex_cache(v).standing() != realized)
                .count()
                + reach
                    .edges
                    .iter()
                    .filter(|&&e| m.edge_cache(e).standing() != realized)
                    .count()
        };
        if unheld(&m) == 0 {
            bad.push(format!(
                "{tag}: every cache is realized before the door — it shows nothing"
            ));
        }
        let report = nacre_ops::refine_caches_of(&mut m, &solids);
        if unheld(&m) != 0 {
            bad.push(format!("{tag}: the door left caches validate cannot hold"));
        }
        if report.edges.left_unrealized != 0
            || report.edges.left_undecided != 0
            || report.vertices.left_undecided != 0
            || report.vertices.left_unrealized != 0
            || report.surfaces.left_undecided != 0
            || report.surfaces.left_unrealized != 0
        {
            bad.push(format!("{tag}: the door left {report:?}"));
        }
        let after = count(&m, &solids, &mut bad, tag);
        if after.lines_off + after.circles_off != 0 || after.tilted_realized != after.tilted {
            bad.push(format!("{tag}: after the door {after:?}"));
        }
        if tag == "box Z7" && after.unshared != 0 {
            bad.push(format!("{tag}: a corner took the mixed road"));
        }
        let mut twin = Model::new();
        let twin_solids = deep_edges_build(&mut twin, fixture, false);
        let (deep, shallow) = (curves(&m, &solids), curves(&twin, &twin_solids));
        if deep != shallow {
            let first = deep.iter().zip(&shallow).position(|(a, b)| a != b);
            bad.push(format!(
                "{tag}: the shallow twin differs ({} vs {} curves, first at {first:?})",
                deep.len(),
                shallow.len()
            ));
        }
        total.lines += after.lines;
        total.unshared += after.unshared;
        total.rulings += after.rulings;
        total.circles += after.circles;
        total.cap_only += after.cap_only;
        total.tilted += after.tilted;
    }
    let measured = (
        total.lines,
        total.unshared,
        total.rulings,
        total.circles,
        total.cap_only,
        total.tilted,
    );
    if measured != (70, 50, 2, 16, 2, 1) {
        bad.push(format!("the populations moved: {total:?}"));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The write door raises a `Ceiling` and refuses anything else — the type keeping "only ever more
/// accurate" true rather than the caller remembering it.
#[test]
#[cfg(debug_assertions)]
#[should_panic(expected = "only a Ceiling is raised")]
fn the_write_door_refuses_a_vertex_that_is_not_a_ceiling() {
    let mut m = boolean_corner();
    let vh = live_vertices(&m)
        .into_iter()
        .find(|&vh| matches!(m.vertex_cache(vh), PointCache::Realized { .. }))
        .expect("a boolean corner realizes its vertices");
    let coord = m.vertex_point(vh);
    m.refine_vertex_cache(vh, coord, [nacre_exact::Mag::ZERO; 3]);
}

/// The same chain, built with the prefix table emptied before every step — so every realization
/// folds from the base, without the accelerator.
fn translated_chain_cold(n: usize) -> Model {
    let mut m = Model::new();
    let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    m.clear_prefix_hp();
    s = moved(&mut m, s, turn(Axis::Z, 7));
    for _ in 0..n {
        m.clear_prefix_hp();
        let iso = Isometry::translation([
            Rat::new(1, 7).expect("1/7"),
            Rat::from_int(0),
            Rat::from_int(0),
        ]);
        s = moved(&mut m, s, iso);
    }
    m
}

/// **The accelerator changes the clock and nothing else.**
///
/// Two builds of one chain — one carrying prefixes forward, one emptying the table before every
/// step so each realization folds from the base — and every live vertex's cache must agree bit for
/// bit. That is the whole contract: the fold is a left fold, so resuming from the value after `k`
/// nodes reaches what folding all of them reaches.
///
/// This lock is worth only as much as the accelerator's reach, so it also asserts the table was
/// **used**: a run where nothing was ever remembered would pass while measuring nothing.
#[test]
fn the_prefix_table_changes_no_coordinate() {
    let warm = translated_chain(100);
    let cold = translated_chain_cold(100);

    assert!(
        warm.prefix_hp_len() > 0,
        "nothing was remembered — this lock would pass without the accelerator running at all"
    );
    let (vw, vc) = (live_vertices(&warm), live_vertices(&cold));
    assert_eq!(vw.len(), vc.len(), "the two builds disagree on topology");
    assert!(!vw.is_empty());
    for (&a, &b) in vw.iter().zip(&vc) {
        assert_eq!(
            warm.vertex_cache(a),
            cold.vertex_cache(b),
            "vertex {}: carrying the prefix forward moved the coordinate",
            a.index()
        );
    }
}

/// **Emptying the table is always safe** — the realization that follows reaches the same value.
#[test]
fn clearing_the_prefix_table_costs_only_time() {
    let mut m = translated_chain(60);
    let before: Vec<_> = live_vertices(&m)
        .into_iter()
        .map(|vh| (vh, *m.vertex_cache(vh)))
        .collect();
    m.clear_prefix_hp();
    assert_eq!(m.prefix_hp_len(), 0);
    for (vh, cached) in before {
        let (v, _) = realize_vertex(&m, vh, Precision::NearestF64)
            .expect("a translated corner realizes")
            .to_f64()
            .expect("and names an f64");
        assert_eq!(cached.value().as_array(), v, "vertex {}", vh.index());
    }
}

/// **The table is bounded by the live generation, on both axes.**
///
/// Depth does not grow it: a prefix is read by exactly one successor, so the entry that was used is
/// taken as the new one is left. Nor do booleans: an arrangement's vertex is nobody's prefix, and
/// filing it would add an entry per boolean that no lookup could ever hit.
#[test]
fn the_prefix_table_stays_one_generation() {
    for depth in [20usize, 60, 100] {
        let m = translated_chain(depth);
        assert_eq!(
            m.prefix_hp_len(),
            live_vertices(&m).len(),
            "depth {depth}: the table should hold one entry per live vertex, not per node"
        );
    }
    // A 37° history whose corners need the cheap road's second rung from about the 63rd turn: the
    // second rung files nothing, so the first rung's entry is still the one generation kept.
    let mut m = Model::new();
    let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    for _ in 0..100 {
        s = moved(&mut m, s, turn(Axis::Z, 37));
    }
    assert_eq!(
        m.prefix_hp_len(),
        live_vertices(&m).len(),
        "a chain on the second rung keeps one generation too"
    );

    let mut m = Model::new();
    for i in 0..8 {
        let a = cuboid(&mut m, [0.0; 3], [10.0, 10.0, 10.0]);
        let b = cuboid(
            &mut m,
            [3.3 + f64::from(i) * 0.01, 3.3, -1.0],
            [7.7, 7.7, 11.0],
        );
        boolean(&mut m, BoolKind::Cut, a, b).expect("cut");
    }
    assert_eq!(
        m.prefix_hp_len(),
        0,
        "a boolean's result vertices are nobody's prefix and must file nothing"
    );
}

/// **Where a motion does not extend a prefix, the accelerator misses and the answer is unchanged.**
///
/// Two of the three shapes are buildable here: a translation the statements absorb (a fresh
/// box's move is carried, so no node is recorded and the base itself moves) and a quarter turn
/// about a box's own normal (which fixes each plane, so `transform` restates rather than records).
/// Both must give the same coordinates as the same build with the table emptied throughout.
///
/// The third — a triple that straddles two histories and solves through the world road, whose
/// answer carries no leaf — is **not built here**. It needs two operands with different recorded
/// chains meeting on one corner, and no fixture here builds one; saying so is better than a lock
/// that quietly covers two cases while claiming three.
#[test]
fn a_motion_that_does_not_extend_a_prefix_is_unaffected() {
    for (what, exact_shift) in [("absorbed translation", true), ("quarter turn", false)] {
        let build = |clear: bool| {
            let mut m = Model::new();
            let mut s = cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
            for _ in 0..6 {
                if clear {
                    m.clear_prefix_hp();
                }
                let iso = if exact_shift {
                    Isometry::translation([
                        Rat::new(1, 2).expect("1/2"),
                        Rat::from_int(0),
                        Rat::from_int(0),
                    ])
                } else {
                    turn(Axis::Z, 90)
                };
                s = moved(&mut m, s, iso);
            }
            m
        };
        let (warm, cold) = (build(false), build(true));
        // The guard that keeps this from being a third copy of the lock above. Neither motion
        // records a node — one is absorbed into the statements, the other fixes every plane it
        // touches — so there is no chain, nothing is ever filed, and the miss is structural rather
        // than incidental. If either premise were wrong the table would be non-empty here and this
        // test would be measuring ordinary hits while claiming to measure exceptions.
        assert_eq!(
            warm.prefix_hp_len(),
            0,
            "{what}: a motion that records no node cannot file a prefix"
        );
        let (vw, vc) = (live_vertices(&warm), live_vertices(&cold));
        assert!(!vw.is_empty(), "{what}: no live vertices");
        for (&a, &b) in vw.iter().zip(&vc) {
            assert_eq!(
                warm.vertex_cache(a),
                cold.vertex_cache(b),
                "{what}: vertex {} moved",
                a.index()
            );
        }
    }
}

/// **The surface lock holds where the door derives and the cheap road would stop** — a block
/// with a `Through` face carried by 250 recorded quarter turns: every chain folds, so the push door
/// derives every surface cache from the truth (`Realized`) at a depth the cheap road would not
/// walk. The census's question (`realize_surface_cache`) must agree there too, or it cries wolf on
/// the first deep folding model the census meets.
#[test]
fn a_deep_folding_chain_is_realized_and_the_lock_agrees() {
    let mut m = Model::new();
    let mut s = crate::fixtures::through_block(&mut m, 1.0);
    let quarter = Isometry::rotation(Rotation {
        axis: Axis::Z,
        pivot: [Rat::new(1, 2).expect("1/2"); 3],
        angle: Angle::from_deg(Rat::from_int(90)).expect("a quarter"),
    });
    for _ in 0..250 {
        s = moved(&mut m, s, quarter);
    }
    let mut seen: Vec<_> = m
        .reachable()
        .faces
        .into_iter()
        .map(|f| m.face(f).surface)
        .collect();
    seen.sort_by_key(|h| h.index());
    seen.dedup();
    for h in seen {
        assert_eq!(
            m.surface_cache_standing(h),
            nacre_topo::CacheStanding::Realized,
            "surface {}",
            h.index()
        );
        let (cache, standing) =
            nacre_ops::realize_surface_cache(&m, h).expect("a road to every surface here");
        assert_eq!(
            standing,
            nacre_topo::CacheStanding::Realized,
            "surface {}",
            h.index()
        );
        assert_eq!(
            format!("{cache:?}"),
            format!("{:?}", m.surface_cache(h).to_geom()),
            "surface {}",
            h.index()
        );
    }
}

/// **A pierce or seam vertex on planes oblique to the axis realizes where its definition says.**
///
/// [`cylinder`]'s bore (radius 3 about `(2, 2)`, axis `+z`, seam `+x`, caps `z = 0` and `z = 4`)
/// with two datums oblique to the axis, `P: x + z = 4` and `Q: y + z = 4` — neither holds the axis
/// direction, so no plane of a pair is a wall. The oracle owes nothing to the realization:
/// - `[P, Q]`'s meet line `(2, 2, 2) + t(−1, −1, 1)` crosses the bore at `t = ∓3/√2`, the two
///   points at 45° and 225° about the axis — rank 0 is the 45° one, `z = 2 − 3/√2`;
/// - `[cap z = 4, P]`'s meet line is `x = 0` on the cap: `y = 2 ± √5`, off the axis by `(−2, ±√5)`,
///   at 132° and 228° from the seam — rank 0 is `y = 2 + √5`;
/// - `OnSeam([bore, P])` is the generator through `(5, 2)` met with `P`: `(5, 2, −1)`, exactly.
///
/// Rank 0 and 1 of each pair are asked; both realize and land on all three carriers.
#[test]
fn a_vertex_on_planes_oblique_to_the_axis_realizes_where_its_definition_says() {
    let mut m = cylinder();
    let datum = |m: &mut Model, n: [f64; 3]| -> Handle<Surface> {
        let plane = SketchPlane::from_origin_normal(
            Point3::from_array([2.0, 2.0, 2.0]),
            Vector3::from_array(n),
        )
        .expect("a plane");
        match apply(
            m,
            &Operation::DatumPlane {
                def: nacre_ops::DatumDef::Stated(plane),
            },
        ) {
            Ok(OpOutput::DatumPlane { plane, .. }) => plane,
            other => panic!("a datum: {other:?}"),
        }
    };
    let p = datum(&mut m, [1.0, 0.0, 1.0]);
    let q = datum(&mut m, [0.0, 1.0, 1.0]);
    let mut bore = None;
    let mut top = None;
    for i in 0..m.surface_count() as u32 {
        let Some(h) = m.surface_handle_at(i) else {
            continue;
        };
        match m.surface_cache(h) {
            nacre_topo::SurfaceCache::Cylinder { .. } => bore = Some(h),
            nacre_topo::SurfaceCache::Plane { cache: plane, .. } => {
                let plane = plane.value();
                let o = plane.origin().as_array();
                let n = plane.normal().as_array();
                if n[0] == 0.0 && n[1] == 0.0 && (o[2] - 4.0).abs() < 1e-12 {
                    top = Some(h);
                }
            }
        }
    }
    let (bore, top) = (bore.expect("the bore"), top.expect("the top cap"));
    let ordered = |a: Handle<Surface>, b: Handle<Surface>| {
        if a.index() < b.index() {
            [a, b]
        } else {
            [b, a]
        }
    };
    let s = 3.0 / 2f64.sqrt();
    let r5 = 5f64.sqrt();
    let want: [(Vertex, [f64; 3]); 5] = [
        (
            Vertex::Pierce {
                planes: ordered(p, q),
                cylinder: bore,
                rank: 0,
            },
            [2.0 + s, 2.0 + s, 2.0 - s],
        ),
        (
            Vertex::Pierce {
                planes: ordered(p, q),
                cylinder: bore,
                rank: 1,
            },
            [2.0 - s, 2.0 - s, 2.0 + s],
        ),
        (
            Vertex::Pierce {
                planes: ordered(top, p),
                cylinder: bore,
                rank: 0,
            },
            [0.0, 2.0 + r5, 4.0],
        ),
        (
            Vertex::Pierce {
                planes: ordered(top, p),
                cylinder: bore,
                rank: 1,
            },
            [0.0, 2.0 - r5, 4.0],
        ),
        (Vertex::OnSeam([bore, p]), [5.0, 2.0, -1.0]),
    ];
    for (def, at) in want {
        let vh = m.push_vertex(
            def,
            PointCache::Unrealized {
                value: Point3::from_array([0.0; 3]),
            },
        );
        let got = realize_vertex(&m, vh, Precision::NearestF64)
            .unwrap_or_else(|e| panic!("{def:?} refused: {e:?}"))
            .to_f64()
            .expect("decided")
            .0;
        for k in 0..3 {
            assert!(
                (got[k] - at[k]).abs() < 1e-12,
                "{def:?}: realized {got:?}, its definition says {at:?}"
            );
        }
    }
}
