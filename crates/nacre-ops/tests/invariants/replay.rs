//! **The replay contract, measured.**
//!
//! `replay`'s doc promises «the same log reproduces the same model **down to handle indices**».
//! The operations that name a solid, a face or a plane carry a handle — `Extrude` too, through its
//! `SketchFrame` — and `replay` starts from a fresh `Model::new()`, whose `StoreId` is another; so
//! the promise rests on `replay` re-anchoring a log's indices onto the arena it builds, where a
//! foreign handle would trip `Store::get`'s debug guard.
//!
//! This file is where the contract is *measured* rather than asserted by documentation.

use nacre_exact::{Isometry, Rat};
use nacre_math::Point2;
use nacre_ops::SketchFrame;
use nacre_ops::{BoolKind, OpOutput, Operation, Profile2d, apply, replay};
use nacre_topo::{Model, Vertex};

fn square(a: f64, b: f64) -> Profile2d {
    Profile2d::polygon(vec![
        Point2::from_array([a, a]),
        Point2::from_array([b, a]),
        Point2::from_array([b, b]),
        Point2::from_array([a, b]),
    ])
    .expect("a square is a fair profile")
}

/// A world-XY extrude **for `m`** — an extrude names its plane, and a handle only means something
/// in its own arena until `replay` re-anchors it.
fn extrude_op(m: &Model, a: f64, b: f64, dist: f64) -> Operation {
    Operation::Extrude {
        frame: SketchFrame::world(m, Axis::Z),
        profile: square(a, b),
        dist,
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// The comparator
// ─────────────────────────────────────────────────────────────────────────────

/// One named, indexed observation of a model's arena.
///
/// A signature is a **vector of these**, not one string or hash: when two models differ, the
/// interesting question is *where first*, and a comparator that answers only "different" hands
/// that work back to a human.
#[derive(Clone, PartialEq, Debug)]
struct SigItem {
    what: &'static str,
    at: usize,
    value: String,
}

/// **What "down to handle indices" actually means**, made observable.
///
/// Store lengths, then every cell in index order stated purely by *index* — a vertex's
/// defining surfaces, an edge's carriers and endpoints, a face's surface and half-edge
/// sequence, a shell's faces, a solid's shells, and the live set's order. Coordinates and
/// their proven bounds ride along as bits so a model that is topologically identical but
/// geometrically moved is still caught.
///
/// Surfaces are covered without iterating their (sealed) store: `surface_count` pins the
/// population, and every reference above pins identity — an orphan plane changes the count, a
/// mis-wired one changes a reference.
fn arena_sig(m: &Model) -> Vec<SigItem> {
    let mut out = Vec::new();
    let mut push =
        |what: &'static str, at: usize, value: String| out.push(SigItem { what, at, value });

    push("len.vertices", 0, m.vertex_count().to_string());
    push("len.edges", 0, m.edge_count().to_string());
    push("len.faces", 0, m.face_count().to_string());
    push("len.shells", 0, m.shell_count().to_string());
    push("len.solids", 0, m.solid_count().to_string());
    push("len.surfaces", 0, m.surface_count().to_string());

    let mut i = 0u32;
    while let Some(vh) = m.vertex_handle_at(i) {
        i += 1;
        let v = m.vertex(vh);
        let i = vh.index() as usize;
        let p = m.vertex_point(vh).as_array();
        push(
            "vertex.coord",
            i,
            format!(
                "{:x},{:x},{:x}",
                p[0].to_bits(),
                p[1].to_bits(),
                p[2].to_bits()
            ),
        );
        // The variant, not a stored tolerance: what the cache *knows* is part of the signature, so
        // a replay that produced the same coordinate by a different road — realized here, fallback
        // there — is caught rather than passing on the coordinate alone.
        push(
            "vertex.cache",
            i,
            match m.vertex_cache(vh) {
                nacre_topo::PointCache::Realized { .. } => "bounded",
                nacre_topo::PointCache::Ceiling { .. } => "ceiling",
                nacre_topo::PointCache::Unrealized { .. } => "unrealized",
            }
            .to_owned(),
        );
        push(
            "vertex.bound",
            i,
            match m.vertex_cache(vh).bound() {
                Some(b) => format!("{b:?}"),
                None => "-".to_owned(),
            },
        );
        push(
            "vertex.def",
            i,
            match *v {
                Vertex::ThreePlane(s) => {
                    format!("3p[{},{},{}]", s[0].index(), s[1].index(), s[2].index())
                }
                Vertex::OnSeam(s) => format!("seam[{},{}]", s[0].index(), s[1].index()),
                Vertex::Pierce {
                    planes,
                    cylinder,
                    rank,
                } => format!(
                    "pierce[{},{};{};{rank}]",
                    planes[0].index(),
                    planes[1].index(),
                    cylinder.index()
                ),
                Vertex::CylinderPair {
                    plane,
                    cylinders,
                    rank,
                } => format!(
                    "pair[{};{},{};{rank}]",
                    plane.index(),
                    cylinders[0].index(),
                    cylinders[1].index()
                ),
                Vertex::PairCurve { cylinders, rank } => format!(
                    "paircurve[{},{};{rank}]",
                    cylinders[0].index(),
                    cylinders[1].index()
                ),
            },
        );
    }
    let mut i = 0u32;
    while let Some(eh) = m.edge_handle_at(i) {
        i += 1;
        let e = m.edge(eh);
        let i = eh.index() as usize;
        push(
            "edge.carriers",
            i,
            format!("{},{}", e.surfaces[0].index(), e.surfaces[1].index()),
        );
        push(
            "edge.vertices",
            i,
            format!("{},{}", e.vertices[0].index(), e.vertices[1].index()),
        );
    }
    let mut i = 0u32;
    while let Some(fh) = m.face_handle_at(i) {
        i += 1;
        let f = m.face(fh);
        let i = fh.index() as usize;
        push("face.surface", i, f.surface.index().to_string());
        push("face.orientation", i, format!("{:?}", f.orientation));
        let loops: Vec<String> = std::iter::once(&f.outer)
            .chain(f.inner.iter())
            .map(|lp| {
                lp.half_edges
                    .iter()
                    .map(|he| format!("{}{}", he.edge.index(), if he.forward { "+" } else { "-" }))
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect();
        push("face.loops", i, loops.join(" | "));
    }
    let mut i = 0u32;
    while let Some(sh) = m.shell_handle_at(i) {
        i += 1;
        let shell = m.shell(sh);
        push(
            "shell.faces",
            sh.index() as usize,
            shell
                .faces
                .iter()
                .map(|h| h.index().to_string())
                .collect::<Vec<_>>()
                .join(","),
        );
    }
    let mut i = 0u32;
    while let Some(sh) = m.solid_handle_at(i) {
        i += 1;
        let solid = m.solid(sh);
        let i = sh.index() as usize;
        push("solid.outer", i, solid.outer.index().to_string());
        push(
            "solid.cavities",
            i,
            solid
                .cavities
                .iter()
                .map(|h| h.index().to_string())
                .collect::<Vec<_>>()
                .join(","),
        );
    }
    push(
        "live_solids",
        0,
        m.live_solids()
            .iter()
            .map(|h| h.index().to_string())
            .collect::<Vec<_>>()
            .join(","),
    );
    for &s in m.live_solids() {
        let v = nacre_props::mass_props(m, s)
            .map(|p| p.volume)
            .unwrap_or(f64::NAN);
        push("volume", s.index() as usize, format!("{:x}", v.to_bits()));
    }
    out
}

/// Assert two arenas agree, naming **the first place they do not**.
fn assert_same_arena(a: &Model, b: &Model, what: &str) {
    let (sa, sb) = (arena_sig(a), arena_sig(b));
    for (x, y) in sa.iter().zip(&sb) {
        assert_eq!(
            x, y,
            "{what}: arenas first differ at {}[{}] — {:?} vs {:?}",
            x.what, x.at, x.value, y.value
        );
    }
    assert_eq!(
        sa.len(),
        sb.len(),
        "{what}: arenas agree item-for-item but one has more ({} vs {})",
        sa.len(),
        sb.len()
    );
}

// ─────────────────────────────────────────────────────────────────────────────
// Fixtures — logs that carry a handle
// ─────────────────────────────────────────────────────────────────────────────

/// A pad, as a log — `[Extrude, Extrude on the top cap's frame, Fuse]`: the second extrude names
/// the cap's plane through its frame, the boolean names both solids.
fn pad_log() -> (Vec<Operation>, Model) {
    let mut m = Model::new();
    let ex = extrude_op(&m, 0.0, 2.0, 1.0);
    let OpOutput::Extrude { solid, faces } = apply(&mut m, &ex).expect("extrude") else {
        unreachable!()
    };
    let frame = nacre_ops::face_sketch_frame(&m, faces[1]).expect("the top cap's frame");
    let tool = Operation::Extrude {
        frame,
        profile: square(0.5, 1.5),
        dist: 0.5,
    };
    let OpOutput::Extrude { solid: boss, .. } = apply(&mut m, &tool).expect("the boss") else {
        unreachable!()
    };
    let fuse = Operation::Boolean {
        kind: BoolKind::Fuse,
        a: solid,
        b: boss,
    };
    apply(&mut m, &fuse).expect("pad on the live model");
    (vec![ex, tool, fuse], m)
}

/// `[Extrude, Extrude, Boolean]`.
fn boolean_log() -> (Vec<Operation>, Model) {
    let mut m = Model::new();
    let (e1, e2) = (extrude_op(&m, 0.0, 2.0, 1.0), extrude_op(&m, 1.0, 3.0, 1.0));
    let OpOutput::Extrude { solid: a, .. } = apply(&mut m, &e1).expect("a") else {
        unreachable!()
    };
    let OpOutput::Extrude { solid: b, .. } = apply(&mut m, &e2).expect("b") else {
        unreachable!()
    };
    let bo = Operation::Boolean {
        kind: BoolKind::Fuse,
        a,
        b,
    };
    apply(&mut m, &bo).expect("fuse on the live model");
    (vec![e1, e2, bo], m)
}

/// `[Extrude, Transform]`.
fn transform_log() -> (Vec<Operation>, Model) {
    let mut m = Model::new();
    let ex = extrude_op(&m, 0.0, 2.0, 1.0);
    let OpOutput::Extrude { solid, .. } = apply(&mut m, &ex).expect("extrude") else {
        unreachable!()
    };
    let xf = Operation::Transform {
        solid,
        isometry: Isometry::translation([Rat::from_int(5), Rat::from_int(0), Rat::from_int(0)]),
    };
    apply(&mut m, &xf).expect("translate on the live model");
    (vec![ex, xf], m)
}

// ─────────────────────────────────────────────────────────────────────────────
// The contract
// ─────────────────────────────────────────────────────────────────────────────
//
// `Model::is_live` and `faces.contains(&f)` compare handles by index only, so a
// foreign handle answers "yes, I am live" — `Store::get`'s guard is one step inside the door, not
// the door. `replay` re-anchors the log's indices onto the model it is building, so these three
// logs reproduce their scratch-built twins — arena for arena, in both profiles.

#[test]
fn a_pad_log_replays() {
    let (log, scratch) = pad_log();
    let replayed = replay(&log).expect("a pad log replays");
    assert_same_arena(&replayed, &scratch, "pad");
}

#[test]
fn a_boolean_log_replays() {
    let (log, scratch) = boolean_log();
    let replayed = replay(&log).expect("a boolean log replays");
    assert_same_arena(&replayed, &scratch, "boolean");
}

#[test]
fn a_transform_log_replays() {
    let (log, scratch) = transform_log();
    let replayed = replay(&log).expect("a transform log replays");
    assert_same_arena(&replayed, &scratch, "transform");
}

/// `[Extrude, Transform × 201]` — a 7° turn, which gives the prism a history, and then 200
/// translations, each recorded behind it: deep enough that the cheap road refuses on cost, so every
/// live vertex lands on `PointCache::Ceiling` and there is something for the refine door to raise.
fn deep_transform_log() -> (Vec<Operation>, Model) {
    let mut m = Model::new();
    let ex = extrude_op(&m, 0.0, 2.0, 1.0);
    let OpOutput::Extrude { solid, .. } = apply(&mut m, &ex).expect("extrude") else {
        unreachable!()
    };
    let mut log = vec![ex];
    let turn = Operation::Transform {
        solid,
        isometry: Isometry::rotation(Rotation {
            axis: Axis::Z,
            pivot: [Rat::from_int(0); 3],
            angle: Angle::from_deg(Rat::from_int(7)).expect("a whole-degree angle"),
        }),
    };
    let OpOutput::Transform { solid } = apply(&mut m, &turn).expect("turn") else {
        unreachable!()
    };
    log.push(turn);
    let mut solid = solid;
    for _ in 0..200 {
        let xf = Operation::Transform {
            solid,
            isometry: Isometry::translation([
                Rat::new(1, 7).expect("1/7"),
                Rat::from_int(0),
                Rat::from_int(0),
            ]),
        };
        let OpOutput::Transform { solid: next } = apply(&mut m, &xf).expect("translate") else {
            unreachable!()
        };
        log.push(xf);
        solid = next;
    }
    (log, m)
}

/// **The refine door lives outside the op log — but only after the log has ended.**
///
/// Two lines, because one alone would be satisfied by a digest that cannot see the cache at all:
///
/// - **Called on both, they still agree.** The door realizes each vertex from its *definition*, so
///   it cannot make two models that agreed disagree. That is what "outside the log" means: the
///   truth is untouched and the caches move the same way on both sides.
/// - **Called on one, they differ.** The negative control, and the reason `arena_sig` carries the
///   cache *variant*: without that row a raised coordinate would still show up (the coordinate row
///   moves), but a vertex that merely changed how it knows its coordinate would not.
///
/// What is deliberately **not** locked here: operating further on a refined model and
/// expecting the whole arena — caches included — to match the unrefined road's. It need not: a
/// later operation derives caches from the refined ones (a moved vertex's fallback figure, a
/// datum's cache anchor). The truth does match —
/// [`refining_mid_log_leaves_every_later_truth_as_it_was`].
#[test]
fn the_refine_door_is_outside_the_log_once_the_log_has_ended() {
    let (log, scratch) = deep_transform_log();
    let replayed = replay(&log).expect("a deep transform log replays");
    assert_same_arena(&replayed, &scratch, "deep transform");

    // Both sides: the door is a function of the definitions, so agreement survives it.
    let (mut a, mut b) = (replayed, scratch);
    let ra = nacre_ops::refine_caches(&mut a);
    let rb = nacre_ops::refine_caches(&mut b);
    assert!(
        ra.vertices.refined > 0,
        "the fixture must carry Ceilings, or this measures nothing"
    );
    assert_eq!(ra, rb, "the door does the same work on both sides");
    assert_same_arena(&a, &b, "deep transform, both refined");

    // One side only: the digest must notice. This is what the `vertex.cache` row is for.
    let (log, scratch) = deep_transform_log();
    let mut replayed = replay(&log).expect("a deep transform log replays");
    assert!(nacre_ops::refine_caches(&mut replayed).vertices.refined > 0);
    assert_ne!(
        arena_sig(&replayed),
        arena_sig(&scratch),
        "refining one side and not the other must be visible in the signature"
    );
}

/// The **truth** of an arena: [`arena_sig`] less the rows a cache holds (`vertex.coord`,
/// `vertex.cache`, `vertex.bound`, and `volume`, which `mass_props` integrates over caches), plus
/// what `arena_sig` reaches only by reference — every surface's truth (its points or handles, its
/// sense, its motion, a cylinder's definition) and every motion node on its chain.
fn truth_sig(m: &Model) -> Vec<SigItem> {
    let cache = ["vertex.coord", "vertex.cache", "vertex.bound", "volume"];
    let mut out: Vec<SigItem> = arena_sig(m)
        .into_iter()
        .filter(|i| !cache.contains(&i.what))
        .collect();
    let mut i = 0u32;
    while let Some(h) = m.surface_handle_at(i) {
        i += 1;
        let at = h.index() as usize;
        out.push(SigItem {
            what: "surface.truth",
            at,
            value: format!("{:?}", m.surface(h)),
        });
        let mut node = m.surface_motion(h);
        while let Some(n) = node {
            out.push(SigItem {
                what: "surface.chain",
                at,
                value: format!("{}: {:?}", n.index(), m.motion(n)),
            });
            node = m.motion(n).parent;
        }
    }
    out
}

/// The model [`refining_mid_log_leaves_every_later_truth_as_it_was`] builds — the deep prism, with
/// the refine door opened after it when `refine` — then a box moved onto it, a datum through the
/// box's corners, their fuse and a pad on the fused top. One construction for both roads: they
/// push the same cells in the same order, so a handle means the same thing on both.
fn refined_mid_log(refine: bool) -> Model {
    let (_, mut m) = deep_transform_log();
    if refine {
        let report = nacre_ops::refine_caches(&mut m);
        assert!(
            report.vertices.refined > 0 && report.surfaces.refined > 0,
            "the deep prism must carry vertex and surface Ceilings, or the door changes \
             nothing: {report:?}"
        );
    }
    let prism = m.live_solids()[0];
    let ex = extrude_op(&m, 1.0, 3.0, 1.0);
    let OpOutput::Extrude { solid: b, .. } = apply(&mut m, &ex).expect("a second box") else {
        unreachable!()
    };
    let OpOutput::Transform { solid: b } = apply(
        &mut m,
        &Operation::Transform {
            solid: b,
            // Onto the prism, which 200 steps of 1/7 took to x ≈ 28.6: the box spans
            // x ∈ [28⅓, 30⅓], y ∈ [1, 3], so the fuse has to judge the prism's corners.
            isometry: Isometry::translation([
                Rat::new(82, 3).expect("27⅓"),
                Rat::from_int(0),
                Rat::from_int(0),
            ]),
        },
    )
    .expect("the box moves") else {
        unreachable!()
    };
    // A datum through three corners of the moved box's top (the transform keeps face order,
    // and an extrude's second face is its far cap).
    let top = m.shell(m.solid(b).outer).faces[1];
    let corners: Vec<_> = m.face(top).outer.half_edges[..3]
        .iter()
        .map(|&he| m.he_start(he))
        .collect();
    apply(
        &mut m,
        &Operation::DatumPlane {
            def: nacre_ops::DatumDef::ThroughVertices([corners[0], corners[1], corners[2]]),
        },
    )
    .expect("a datum through the box's corners");
    let top_plane = m.face(top).surface;
    let OpOutput::Boolean { solids } = apply(
        &mut m,
        &Operation::Boolean {
            kind: BoolKind::Fuse,
            a: prism,
            b,
        },
    )
    .expect("the deep prism and the box fuse") else {
        unreachable!()
    };
    assert_eq!(solids.len(), 1, "the box overlaps the prism: one body");
    let face = solids
        .iter()
        .flat_map(|&s| m.shell(m.solid(s).outer).faces.clone())
        .find(|&f| m.face(f).surface == top_plane)
        .expect("the fuse keeps a face on the box's top plane");
    // The top's frame is the world's (u = x, v = y): a rectangle inside the box's top.
    nacre_ops::fixtures::pad(
        &mut m,
        face,
        Profile2d::polygon(vec![
            Point2::from_array([29.0, 1.5]),
            Point2::from_array([29.5, 1.5]),
            Point2::from_array([29.5, 2.0]),
            Point2::from_array([29.0, 2.0]),
        ])
        .expect("a rectangle"),
        0.5,
    )
    .expect("a pad on the fused top");
    m
}

/// **Refining in the middle of a log leaves every later truth as it was.**
///
/// The refine door rewrites vertex caches — `Ceiling` to `Realized` — and an operation after it
/// reads those caches; the door may run mid-log only if none of them decides a truth from one.
/// Asked directly, on a log that exercises the readers: a prism turned 7° and translated 200
/// times (every vertex past the cost cap, a `Ceiling`), then — after the door on one road only —
/// a second box moved by a non-dyadic amount onto the prism, a datum through three of its
/// corners, the fuse of the two (one body, so the prism's corners are judged) and a pad on the
/// result's top. The two arenas must agree on every truth row; they must differ on the cache
/// rows, or the door did nothing to measure against.
#[test]
fn refining_mid_log_leaves_every_later_truth_as_it_was() {
    let (plain, refined) = (refined_mid_log(false), refined_mid_log(true));
    let (tp, tr) = (truth_sig(&plain), truth_sig(&refined));
    for what in ["surface.truth", "surface.chain", "vertex.def"] {
        assert!(
            tp.iter().any(|i| i.what == what),
            "the truth signature carries no {what} rows"
        );
    }
    for (x, y) in tp.iter().zip(&tr) {
        assert_eq!(
            x, y,
            "the door moved a truth: {}[{}] — {:?} vs {:?}",
            x.what, x.at, x.value, y.value
        );
    }
    assert_eq!(
        tp.len(),
        tr.len(),
        "one road pushed more truth than the other"
    );
    assert_ne!(
        arena_sig(&plain),
        arena_sig(&refined),
        "the caches must differ, or this measured a door that changed nothing"
    );
}

/// Every vertex in the arena — superseded ones too, and those a rejected operation left behind —
/// asked again from its definition ([`nacre_ops::audit_vertex_caches`]). Returns what was counted,
/// so a caller can say the lock looked at something.
fn assert_caches_regenerate(m: &Model, what: &str) -> nacre_ops::VertexCacheAudit {
    let every = (0u32..).map_while(|i| m.vertex_handle_at(i));
    let audit = nacre_ops::audit_vertex_caches(m, every);
    assert!(
        audit.mismatches.is_empty(),
        "{what}: a vertex cache is not what its definition answers at the end of the log: {:?}",
        audit.mismatches
    );
    audit
}

/// **The vertex cache regenerates from the definition — at the end of a log, not only after
/// the operation that pushed the vertex.** The vertex sibling of the edges'
/// `edge_cache_discard_and_regenerate_bit_identical`, as a reader: a `Realized` cache is what the
/// definition answers again, bit for bit, and a `Ceiling` or `Unrealized` one is where the road
/// still stops for that reason (its figure regenerates from the log alone — [`arena_sig`]).
///
/// Asked after everything a log does between a push and the end: later operations push more
/// surfaces and motions, the prefix table hands entries over and drops them, results supersede
/// their inputs. Three logs — every variant; the deep prism, whose vertices stop on cost; and the
/// prism refined mid-log and built on, whose raised vertices must be what the paid road answers.
#[test]
fn vertex_caches_regenerate_from_their_definitions_at_the_end_of_a_log() {
    let (_, every) = every_variant_log();
    let a = assert_caches_regenerate(&every, "every variant");
    assert!(a.realized > 0, "every variant: nothing realized");
    assert_eq!(a.raised, 0, "every variant: nothing raised a vertex");

    let (_, deep) = deep_transform_log();
    let a = assert_caches_regenerate(&deep, "deep transform");
    assert!(a.ceiling > 0, "deep transform: no vertex stopped on cost");
    assert_eq!(a.raised, 0, "deep transform: nothing raised a vertex");

    let refined = refined_mid_log(true);
    let a = assert_caches_regenerate(&refined, "refined mid-log");
    assert!(a.raised > 0, "refined mid-log: the door raised nothing");
    println!(
        "refined mid-log: realized={} raised={} ceiling={} unrealized={}",
        a.realized, a.raised, a.ceiling, a.unrealized
    );
}

/// **The profiles agree.**
///
/// `StoreId` is `#[cfg(debug_assertions)]`, so without re-anchoring release would be quietly
/// correct (the index is right) while debug would panic. Re-anchoring makes debug reach the same
/// answer *by construction* rather than by the guard happening to be compiled out, so this
/// assertion is profile-independent.
#[test]
fn both_profiles_replay_a_handle_carrying_log_the_same_way() {
    for (name, (log, scratch)) in [
        ("pad", pad_log()),
        ("boolean", boolean_log()),
        ("transform", transform_log()),
    ] {
        let replayed = replay(&log).unwrap_or_else(|e| panic!("{name}: replay failed: {e:?}"));
        assert_same_arena(&replayed, &scratch, name);
    }
}

/// A log naming a cell this model does not have is a **named reject**, not a panic — and the
/// same `Err` in both profiles. (Built with a handle taken from a *larger* model, which is how
/// a truncated or spliced log looks from the inside.)
#[test]
fn a_log_naming_a_cell_that_does_not_exist_is_rejected_by_name() {
    // A two-solid model, so its solid handle 1 exists…
    let mut big = Model::new();
    let e1 = extrude_op(&big, 0.0, 2.0, 1.0);
    let e2 = extrude_op(&big, 5.0, 6.0, 1.0);
    apply(&mut big, &e1).expect("first");
    let OpOutput::Extrude { solid: second, .. } = apply(&mut big, &e2).expect("second") else {
        unreachable!()
    };
    // …but a log with only the first extrude leaves the replayed model one solid short.
    let log = vec![
        e1,
        Operation::Transform {
            solid: second,
            isometry: Isometry::translation([Rat::from_int(1), Rat::from_int(0), Rat::from_int(0)]),
        },
    ];
    match replay(&log) {
        Err(nacre_ops::OpError::LogHandleOutOfRange { cell, index }) => {
            assert_eq!(cell, nacre_ops::LogCell::Solid);
            assert_eq!(index, second.index());
        }
        other => panic!(
            "expected a named reject, got {:?}",
            other.map(|_| "a model")
        ),
    }
}

/// A fillet's edges are cells of the log too: an edge the replayed model does not have is rejected
/// by name, as a solid is.
#[test]
fn a_fillet_naming_an_edge_that_does_not_exist_is_rejected_by_name() {
    let mut big = Model::new();
    let e1 = extrude_op(&big, 0.0, 2.0, 1.0);
    let e2 = extrude_op(&big, 5.0, 6.0, 1.0);
    let OpOutput::Extrude { solid: first, .. } = apply(&mut big, &e1).expect("first") else {
        unreachable!()
    };
    let OpOutput::Extrude { solid: second, .. } = apply(&mut big, &e2).expect("second") else {
        unreachable!()
    };
    // An edge of the second solid: past every edge the first extrude alone makes.
    let sh = big.shell(big.solid(second).outer);
    let edge = big.face(sh.faces[0]).outer.half_edges[0].edge;
    let log = vec![
        e1,
        Operation::Fillet {
            solid: first,
            edges: vec![edge],
            radius: 0.25,
        },
    ];
    match replay(&log) {
        Err(nacre_ops::OpError::LogHandleOutOfRange { cell, index }) => {
            assert_eq!(cell, nacre_ops::LogCell::Edge);
            assert_eq!(index, edge.index());
        }
        other => panic!(
            "expected a named reject, got {:?}",
            other.map(|_| "a model")
        ),
    }
}

/// The comparator's own check: a value-only log reproduces its scratch-built twin item for item,
/// and replaying twice is stable.
#[test]
fn the_comparator_agrees_on_a_value_only_log() {
    let mut scratch = Model::new();
    let log = vec![
        extrude_op(&scratch, 0.0, 2.0, 1.0),
        extrude_op(&scratch, 3.0, 4.0, 0.5),
    ];
    for op in &log {
        apply(&mut scratch, op).expect("apply");
    }

    let a = replay(&log).expect("value-only logs replay today");
    let b = replay(&log).expect("value-only logs replay today");
    assert_same_arena(&a, &b, "replay twice");
    assert_same_arena(&a, &scratch, "replay vs scratch");
}

/// And it is not vacuous: two different models must differ, at a named place.
#[test]
fn the_comparator_notices_a_difference() {
    let a = replay(&[extrude_op(&Model::new(), 0.0, 2.0, 1.0)]).unwrap();
    let b = replay(&[extrude_op(&Model::new(), 0.0, 2.0, 2.0)]).unwrap();
    let (sa, sb) = (arena_sig(&a), arena_sig(&b));
    let first = sa
        .iter()
        .zip(&sb)
        .find(|(x, y)| x != y)
        .map(|(x, _)| (x.what, x.at));
    assert_eq!(
        first,
        Some(("vertex.coord", 4)),
        "a taller prism must first differ at a vertex coordinate"
    );
}

// ─────────────────────────────────────────────────────────────────────────────
// The property that was promised
// ─────────────────────────────────────────────────────────────────────────────

use nacre_exact::{Angle, Axis, Rotation};
use nacre_store::Handle;
use nacre_topo::{Face, Solid};
use proptest::prelude::*;
use std::sync::atomic::{AtomicUsize, Ordering};

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Profile2d {
    Profile2d::polygon(vec![
        Point2::from_array([x0, y0]),
        Point2::from_array([x1, y0]),
        Point2::from_array([x1, y1]),
        Point2::from_array([x0, y1]),
    ])
    .expect("an axis-aligned rectangle is a fair profile")
}

/// A **choice**, not an operation.
///
/// A generator cannot name a handle: the cell an operation refers to does not exist until the
/// operations before it have run. So the generator emits ordinals — "the 2nd live solid, its
/// 3rd face" — and [`run_recipe`] resolves them against the model as it grows. This is the
/// same shape as a log: an index that only means something relative to the arena it is read in.
#[derive(Clone, Debug)]
enum Step {
    Extrude {
        x: i8,
        y: i8,
        w: u8,
        dist: u8,
    },
    Pad {
        solid: usize,
        face: usize,
        inset: u8,
        dist: u8,
    },
    Pocket {
        solid: usize,
        face: usize,
        inset: u8,
        dist: u8,
    },
    Boolean {
        kind: u8,
        a: usize,
        b: usize,
    },
    Translate {
        solid: usize,
        d: [i8; 3],
    },
    Rotate {
        solid: usize,
        axis: u8,
        deg: u8,
    },
    Mirror {
        solid: usize,
        axis: u8,
        offset: i8,
    },
    Copy {
        solid: usize,
    },
    /// **A datum that names vertices — the step this generator most needs.**
    ///
    /// Re-anchoring is a bounds check, and a bounds check cannot see an in-range index that names
    /// the *wrong* cell. Every earlier handle-carrying step names a face, a solid or a surface —
    /// few, and little disturbed by a reject. Vertices are neither: a late reject leaves 63–84
    /// cells behind (measured), and most of them are vertices, so a log recorded across one and
    /// replayed would re-anchor a datum onto three different corners with no error at all. Only a
    /// generated session that actually places this step after a reject can say it does not happen.
    DatumThroughVertices {
        solid: usize,
        a: usize,
        b: usize,
        c: usize,
    },
}

fn step_strategy() -> impl Strategy<Value = Step> {
    prop_oneof![
        // Weighted like the other handle-carrying steps, and deliberately *not* filtered to
        // triples that succeed: its rejects are part of what the session must survive.
        3 => (0usize..4, 0usize..12, 0usize..12, 0usize..12)
            .prop_map(|(solid, a, b, c)| Step::DatumThroughVertices { solid, a, b, c }),
        4 => (-3i8..3, -3i8..3, 1u8..4, 1u8..4)
            .prop_map(|(x, y, w, dist)| Step::Extrude { x, y, w, dist }),
        3 => (0usize..4, 0usize..8, 0u8..3, 1u8..3)
            .prop_map(|(solid, face, inset, dist)| Step::Pad { solid, face, inset, dist }),
        3 => (0usize..4, 0usize..8, 0u8..3, 1u8..3)
            .prop_map(|(solid, face, inset, dist)| Step::Pocket { solid, face, inset, dist }),
        3 => (0u8..3, 0usize..4, 0usize..4)
            .prop_map(|(kind, a, b)| Step::Boolean { kind, a, b }),
        2 => (0usize..4, prop::array::uniform3(-3i8..3))
            .prop_map(|(solid, d)| Step::Translate { solid, d }),
        2 => (0usize..4, 0u8..3, 1u8..5)
            .prop_map(|(solid, axis, deg)| Step::Rotate { solid, axis, deg }),
        2 => (0usize..4, 0u8..3, -2i8..2)
            .prop_map(|(solid, axis, offset)| Step::Mirror { solid, axis, offset }),
        2 => (0usize..4).prop_map(|solid| Step::Copy { solid }),
    ]
}

fn axis_of(k: u8) -> Axis {
    match k % 3 {
        0 => Axis::X,
        1 => Axis::Y,
        _ => Axis::Z,
    }
}

/// Every face of a solid's outer shell, in shell order.
fn faces_of(m: &Model, s: Handle<Solid>) -> Vec<Handle<Face>> {
    m.shell(m.solid(s).outer).faces.clone()
}

/// What a [`Step`] asks of the model: one operation, or a feature on a face — the tool extruded off
/// the face's frame (into it for a pocket), then the boolean with the face's solid, which can only
/// be written once the tool exists.
enum Planned {
    One(Box<Operation>),
    Feature {
        face: Handle<Face>,
        body: Handle<Solid>,
        profile: Profile2d,
        dist: f64,
        kind: BoolKind,
    },
}

/// Turn a [`Step`] into what it asks of **this** model, or `None` if the model cannot host it at
/// all (no live solid to name). A step that resolves but will be *rejected* still resolves — the
/// reject is the operation's answer to give, not the generator's.
fn concretize(m: &Model, step: &Step) -> Option<Planned> {
    let live: Vec<Handle<Solid>> = m.live_solids().to_vec();
    let pick = |i: usize| live.get(i % live.len().max(1)).copied();
    Some(Planned::One(Box::new(match *step {
        Step::DatumThroughVertices { solid, a, b, c } => {
            let s = pick(solid)?;
            let mut vs = Vec::new();
            let sol = m.solid(s);
            for &sh in std::iter::once(&sol.outer).chain(sol.cavities.iter()) {
                for &fh in &m.shell(sh).faces {
                    let f = m.face(fh);
                    for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
                        for &he in &lp.half_edges {
                            let vh = m.he_start(he);
                            if !vs.contains(&vh) {
                                vs.push(vh);
                            }
                        }
                    }
                }
            }
            if vs.len() < 3 {
                return None;
            }
            let g = |i: usize| vs[i % vs.len()];
            Operation::DatumPlane {
                def: nacre_ops::DatumDef::ThroughVertices([g(a), g(b), g(c)]),
            }
        }
        Step::Extrude { x, y, w, dist } => {
            let (x, y, w) = (f64::from(x), f64::from(y), f64::from(w));
            Operation::Extrude {
                frame: SketchFrame::world(m, Axis::Z),
                profile: rect(x, y, x + w, y + w),
                dist: f64::from(dist),
            }
        }
        Step::Pad {
            solid,
            face,
            inset,
            dist,
        }
        | Step::Pocket {
            solid,
            face,
            inset,
            dist,
        } => {
            let s = pick(solid)?;
            let faces = faces_of(m, s);
            let f = *faces.get(face % faces.len().max(1))?;
            let i = f64::from(inset) * 0.25;
            let pad = matches!(step, Step::Pad { .. });
            // A pad sweeps out of the face, a pocket's tool into it.
            let (dist, kind) = if pad {
                (f64::from(dist), BoolKind::Fuse)
            } else {
                (-f64::from(dist), BoolKind::Cut)
            };
            return Some(Planned::Feature {
                face: f,
                body: s,
                profile: rect(i, i, i + 1.0, i + 1.0),
                dist,
                kind,
            });
        }
        Step::Boolean { kind, a, b } => {
            let (ha, hb) = (pick(a)?, pick(b)?);
            if ha == hb {
                return None; // a boolean of a solid with itself is not a case, it is a typo
            }
            Operation::Boolean {
                kind: match kind % 3 {
                    0 => BoolKind::Fuse,
                    1 => BoolKind::Cut,
                    _ => BoolKind::Common,
                },
                a: ha,
                b: hb,
            }
        }
        Step::Translate { solid, d } => Operation::Transform {
            solid: pick(solid)?,
            isometry: Isometry::translation([
                Rat::from_int(i128::from(d[0])),
                Rat::from_int(i128::from(d[1])),
                Rat::from_int(i128::from(d[2])),
            ]),
        },
        Step::Rotate { solid, axis, deg } => Operation::Transform {
            solid: pick(solid)?,
            isometry: Isometry::rotation(Rotation {
                axis: axis_of(axis),
                pivot: [Rat::from_int(0); 3],
                angle: Angle::from_deg(Rat::from_int(i128::from(deg) * 15))?,
            }),
        },
        Step::Mirror {
            solid,
            axis,
            offset,
        } => Operation::Mirror {
            solid: pick(solid)?,
            axis: axis_of(axis),
            offset: Rat::from_int(i128::from(offset)),
        },
        Step::Copy { solid } => Operation::Copy {
            solid: pick(solid)?,
        },
    })))
}

/// Apply what a step planned, returning the operations to log — all of them or, on a reject,
/// none (the caller re-syncs from the log, which drops a feature's tool with the rest).
fn apply_planned(m: &mut Model, planned: Planned) -> Result<Vec<Operation>, nacre_ops::OpError> {
    match planned {
        Planned::One(op) => apply(m, &op).map(|_| vec![*op]),
        Planned::Feature {
            face,
            body,
            profile,
            dist,
            kind,
        } => {
            let frame = nacre_ops::face_sketch_frame(m, face)?;
            let tool = Operation::Extrude {
                frame,
                profile,
                dist,
            };
            let OpOutput::Extrude { solid, .. } = apply(m, &tool)? else {
                unreachable!()
            };
            let join = Operation::Boolean {
                kind,
                a: body,
                b: solid,
            };
            apply(m, &join)?;
            Ok(vec![tool, join])
        }
    }
}

/// What a generated session did, so the population can be reported instead of guessed.
#[derive(Default, Debug)]
struct Stats {
    attempted: usize,
    accepted: usize,
    rejected: usize,
    unresolvable: usize,
    handle_carrying: usize,
    /// Vertex-naming datums accepted **after this session already rejected something** — the
    /// only shape in which "in range but the wrong vertex" could show itself, since a reject is
    /// what shifts the indices. Counted so the coverage cannot vanish silently.
    datum_after_reject: usize,
}

/// Interpret a recipe into `(log, model)` — **the discipline, executed.**
///
/// A rejected operation is not in the log, but it may already have pushed cells into the arena
/// (see [`a_late_reject_is_not_index_neutral`]). So after any reject the session throws its
/// model away and rebuilds it from the log. That is exactly the rule `docs/design.md` states
/// for a session that keeps recording after a reject, and it is what makes property (3)
/// (`replay(log)` reproduces the session) true rather than lucky.
fn run_recipe(steps: &[Step]) -> (Vec<Operation>, Model, Stats) {
    let mut model = Model::new();
    let mut log: Vec<Operation> = Vec::new();
    let mut st = Stats::default();

    // Seed: every session starts with something to name.
    let seed = extrude_op(&model, 0.0, 2.0, 1.0);
    apply(&mut model, &seed).expect("the seed extrude is unconditionally legal");
    log.push(seed);

    for step in steps {
        let Some(planned) = concretize(&model, step) else {
            st.unresolvable += 1;
            continue;
        };
        st.attempted += 1;
        match apply_planned(&mut model, planned) {
            Ok(ops) => {
                // Every variant names a cell (`Extrude` carries a frame), so this counts
                // accepted operations.
                st.handle_carrying += 1;
                st.accepted += 1;
                if st.rejected > 0
                    && matches!(
                        ops.as_slice(),
                        [Operation::DatumPlane {
                            def: nacre_ops::DatumDef::ThroughVertices(_)
                        }]
                    )
                {
                    st.datum_after_reject += 1;
                }
                log.extend(ops);
            }
            Err(_) => {
                st.rejected += 1;
                // Re-sync: the arena may carry residue from the declined operation.
                model = replay(&log).expect("a log of accepted operations replays");
            }
        }
    }

    // The seed extrude names the world plane, so `handle_carrying >= 1` holds before any generated
    // step runs — property (4) is satisfied by construction rather than by a fallback. The counter
    // is for the report.
    st.handle_carrying += 1;

    (log, model, st)
}

static CASES: AtomicUsize = AtomicUsize::new(0);
static ATTEMPTED: AtomicUsize = AtomicUsize::new(0);
static REJECTED: AtomicUsize = AtomicUsize::new(0);
static HANDLED: AtomicUsize = AtomicUsize::new(0);
static DATUM_AFTER_REJECT: AtomicUsize = AtomicUsize::new(0);
const CASE_COUNT: u32 = 32;

proptest! {
    #![proptest_config(ProptestConfig { cases: CASE_COUNT, ..ProptestConfig::default() })]

    /// **The replay gate.** Four properties on one generated session:
    ///
    /// 1. the session model is a valid b-rep,
    /// 2. `replay` is **idempotent** — replaying twice lands on the same arena,
    /// 3. `replay(log)` reproduces the session **down to handle indices** — the property the
    ///    contract advertises (every variant names a cell, so every log exercises it),
    /// 4. every case carries at least one handle-bearing operation, guaranteed by construction
    ///    in [`run_recipe`], so (3) is never vacuously true.
    ///
    /// The population deliberately includes rotations and mirrors, i.e. widths that CIP has to
    /// judge: property (5) is that such a step is either a valid result or a **named reject** —
    /// never a panic, which the harness enforces for free.
    #[test]
    fn a_generated_session_replays_to_itself(steps in prop::collection::vec(step_strategy(), 1..5)) {
        let (log, session, st) = run_recipe(&steps);

        prop_assert!(st.handle_carrying >= 1, "a case with no handle-carrying op proves nothing");

        let violations = nacre_validate::validate(&session);
        prop_assert!(violations.is_empty(), "session model is invalid: {violations:?}");
        assert_caches_regenerate(&session, "generated session");

        let once = replay(&log).expect("the accepted log replays");
        assert_same_arena(&once, &session, "replay(log) vs session");

        let twice = replay(&log).expect("replaying again is still a replay");
        assert_same_arena(&twice, &once, "replay idempotence");

        ATTEMPTED.fetch_add(st.attempted, Ordering::Relaxed);
        REJECTED.fetch_add(st.rejected, Ordering::Relaxed);
        HANDLED.fetch_add(st.handle_carrying, Ordering::Relaxed);
        DATUM_AFTER_REJECT.fetch_add(st.datum_after_reject, Ordering::Relaxed);
        if CASES.fetch_add(1, Ordering::Relaxed) + 1 == CASE_COUNT as usize {
            // A population that rejects everything measures nothing; print it, do not assume it.
            println!(
                "stat generated_population cases={CASE_COUNT} attempted={} rejected={} handle_carrying={} datum_after_reject={}",
                ATTEMPTED.load(Ordering::Relaxed),
                REJECTED.load(Ordering::Relaxed),
                HANDLED.load(Ordering::Relaxed),
                DATUM_AFTER_REJECT.load(Ordering::Relaxed),
            );
            // Reported, not asserted: a random generator cannot be *made* to produce a shape,
            // and a suite that fails when it does not is flaky rather than strict. The shape this
            // number watches for is guaranteed deterministically instead, by
            // [`a_datum_naming_vertices_survives_a_session_that_rejected`].
        }
    }
}

/// Property (6), in plain text: **every** variant in one log — each names a cell (`Extrude` its
/// plane, through its frame), and an extrude on a face's frame names a plane a previous operation
/// made, which is the re-anchoring a face feature leans on.
///
/// The generator reaches them by chance; this reaches them by name, so a variant that silently
/// stops being generated cannot take the coverage with it — and [`variant`] is exhaustive, so a
/// new variant does not compile until this fixture says how it is reached.
#[test]
fn a_log_using_every_variant_replays() {
    let (log, m) = every_variant_log();
    let replayed = replay(&log).expect("a log of every variant replays");
    assert_same_arena(&replayed, &m, "every variant");
}

/// **A leaf replays, moved twice.** Its corners are `CylinderPair` vertices; a turn about the caps'
/// normal leaves the caps their statement and gives the walls a node, and a move after it puts the
/// two on different chains — the shape whose corners are met with the plane in the world. The
/// replayed arena is the built one, definitions and caches item for item.
#[test]
fn a_leaf_moved_twice_replays() {
    let r = |n: i128| Rat::from_int(n);
    let arc = |c: [i128; 2]| nacre_ops::Edge2d::Arc {
        center: c.map(r).map(Into::into),
        r2: r(25).into(),
        ccw: false,
    };
    let ring = nacre_ops::Ring2d::new(
        vec![[r(0), r(0)], [r(5), r(5)]],
        vec![arc([5, 0]), arc([0, 5])],
    )
    .expect("a leaf");
    let profile = nacre_ops::from_paths(vec![ring])
        .expect("one profile")
        .remove(0);
    let mut m = Model::new();
    let mut log = Vec::new();
    let leaf = Operation::Extrude {
        frame: SketchFrame::world(&m, Axis::Z),
        profile,
        dist: 2.0,
    };
    let OpOutput::Extrude { solid, .. } = apply(&mut m, &leaf).expect("the leaf extrudes") else {
        unreachable!()
    };
    log.push(leaf);
    let mut solid = solid;
    for isometry in [
        Isometry::rotation(nacre_exact::Rotation {
            axis: Axis::Z,
            pivot: [r(1), r(-3), r(0)],
            angle: nacre_exact::Angle::from_deg(r(30)).expect("an angle"),
        }),
        Isometry::translation([r(0), r(0), r(3)]),
    ] {
        let op = Operation::Transform { solid, isometry };
        let OpOutput::Transform { solid: moved } = apply(&mut m, &op).expect("the move applies")
        else {
            unreachable!()
        };
        log.push(op);
        solid = moved;
    }
    let corners = (0..m.vertex_count() as u32)
        .filter_map(|i| m.vertex_handle_at(i))
        .filter(|&v| matches!(m.vertex(v), Vertex::CylinderPair { .. }))
        .count();
    assert!(corners > 0, "the leaf's corners are cylinder pairs");
    let replayed = replay(&log).expect("the leaf's log replays");
    assert_same_arena(&replayed, &m, "a leaf moved twice");
}

/// The log [`a_log_using_every_variant_replays`] replays, and the model it built — every variant of
/// [`Operation`], checked here so a fixture that stops reaching one fails where it is built.
fn every_variant_log() -> (Vec<Operation>, Model) {
    fn variant(op: &Operation) -> &'static str {
        match op {
            Operation::DatumPlane { .. } => "DatumPlane",
            Operation::Extrude { .. } => "Extrude",
            Operation::Boolean { .. } => "Boolean",
            Operation::Transform { .. } => "Transform",
            Operation::Mirror { .. } => "Mirror",
            Operation::Copy { .. } => "Copy",
            Operation::Fillet { .. } => "Fillet",
        }
    }
    let mut m = Model::new();
    let mut log = Vec::new();
    let mut run = |m: &mut Model, op: Operation| {
        let out = apply(m, &op).expect("each step of this fixture is legal");
        log.push(op);
        out
    };
    // A face feature, as a log: the tool off the face's frame (`dist < 0` into it), then the
    // boolean with the face's solid. Returns the result.
    let feature = |m: &mut Model,
                   run: &mut dyn FnMut(&mut Model, Operation) -> OpOutput,
                   body: Handle<Solid>,
                   face: Handle<Face>,
                   profile: Profile2d,
                   dist: f64,
                   kind: BoolKind| {
        let frame = nacre_ops::face_sketch_frame(m, face).expect("a planar live face");
        let OpOutput::Extrude { solid: tool, .. } = run(
            m,
            Operation::Extrude {
                frame,
                profile,
                dist,
            },
        ) else {
            unreachable!()
        };
        let OpOutput::Boolean { solids } = run(
            m,
            Operation::Boolean {
                kind,
                a: body,
                b: tool,
            },
        ) else {
            unreachable!()
        };
        assert_eq!(solids.len(), 1, "one body");
        solids[0]
    };

    let op = extrude_op(&m, 0.0, 2.0, 2.0);
    let OpOutput::Extrude { solid, faces } = run(&mut m, op) else {
        unreachable!()
    };
    // Every edit but `Copy` supersedes its input, so the fixture threads the *new* handle on.
    let a = feature(
        &mut m,
        &mut run,
        solid,
        faces[1],
        rect(0.25, 0.25, 1.75, 1.75),
        1.0,
        BoolKind::Fuse,
    );
    let OpOutput::Copy { solid: b } = run(&mut m, Operation::Copy { solid: a }) else {
        unreachable!()
    };
    let OpOutput::Transform { solid: b } = run(
        &mut m,
        Operation::Transform {
            solid: b,
            isometry: Isometry::translation([Rat::from_int(5), Rat::from_int(0), Rat::from_int(0)]),
        },
    ) else {
        unreachable!()
    };
    let OpOutput::Mirror { solid: b } = run(
        &mut m,
        Operation::Mirror {
            solid: b,
            axis: Axis::X,
            offset: Rat::from_int(9),
        },
    ) else {
        unreachable!()
    };
    // The boss's top cap, found by geometry rather than by index — the solid has been copied,
    // translated and mirrored since it was built, so no remembered handle survives.
    let corners = |m: &Model, f: Handle<Face>| -> Vec<[f64; 3]> {
        m.face(f)
            .outer
            .half_edges
            .iter()
            .map(|he| m.vertex_point(m.edge(he.edge).vertices[0]).as_array())
            .collect()
    };
    let cap = *faces_of(&m, b)
        .iter()
        .filter(|&&f| {
            let c = corners(&m, f);
            let z = c[0][2];
            c.iter().all(|p| p[2] == z)
        })
        .max_by(|&&x, &&y| corners(&m, x)[0][2].total_cmp(&corners(&m, y)[0][2]))
        .expect("the boss has a top cap");
    let c = corners(&m, cap);
    let (x0, x1) = (
        c.iter().map(|p| p[0]).fold(f64::MAX, f64::min),
        c.iter().map(|p| p[0]).fold(f64::MIN, f64::max),
    );
    let (y0, y1) = (
        c.iter().map(|p| p[1]).fold(f64::MAX, f64::min),
        c.iter().map(|p| p[1]).fold(f64::MIN, f64::max),
    );
    let (mx, my) = ((x0 + x1) / 2.0, (y0 + y1) / 2.0);
    let b = feature(
        &mut m,
        &mut run,
        b,
        cap,
        rect(mx - 0.25, my - 0.25, mx + 0.25, my + 0.25),
        -0.5, // into a 1-thick boss
        BoolKind::Cut,
    );
    let OpOutput::Boolean { solids } = run(
        &mut m,
        Operation::Boolean {
            kind: BoolKind::Fuse,
            a,
            b,
        },
    ) else {
        unreachable!()
    };
    // Three corners of the result's top cap name a plane — the variant whose handles are vertices.
    let top = *faces_of(&m, solids[0])
        .iter()
        .max_by(|&&x, &&y| corners(&m, x)[0][2].total_cmp(&corners(&m, y)[0][2]))
        .expect("a top face");
    let vs: Vec<_> = m
        .face(top)
        .outer
        .half_edges
        .iter()
        .map(|&he| m.he_start(he))
        .collect();
    run(
        &mut m,
        Operation::DatumPlane {
            def: nacre_ops::DatumDef::ThroughVertices([vs[0], vs[1], vs[2]]),
        },
    );
    // A block apart, one of its vertical edges rounded — the variant whose handles are edges.
    let op = extrude_op(&m, 20.0, 24.0, 4.0);
    let OpOutput::Extrude { solid: block, .. } = run(&mut m, op) else {
        unreachable!()
    };
    let corner = faces_of(&m, block)
        .iter()
        .flat_map(|&f| m.face(f).outer.half_edges.clone())
        .map(|he| he.edge)
        .find(|&e| {
            let [p, q] = m.edge(e).vertices.map(|v| m.vertex_point(v).as_array());
            p[0] == 24.0 && p[1] == 24.0 && q[0] == 24.0 && q[1] == 24.0
        })
        .expect("the block's vertical edge at (24, 24)");
    run(
        &mut m,
        Operation::Fillet {
            solid: block,
            edges: vec![corner],
            radius: 1.0,
        },
    );

    let mut kinds: Vec<&str> = log.iter().map(variant).collect();
    kinds.sort_unstable();
    kinds.dedup();
    assert_eq!(
        kinds,
        [
            "Boolean",
            "Copy",
            "DatumPlane",
            "Extrude",
            "Fillet",
            "Mirror",
            "Transform"
        ],
        "this fixture is supposed to exercise every variant an application writes"
    );
    (log, m)
}

// ─────────────────────────────────────────────────────────────────────────────
// What a reject leaves behind
// ─────────────────────────────────────────────────────────────────────────────

fn arena_lengths(m: &Model) -> [usize; 6] {
    [
        m.surface_count(),
        m.vertex_count(),
        m.edge_count(),
        m.face_count(),
        m.shell_count(),
        m.solid_count(),
    ]
}

/// **A reject is atomic on the live model, but not on the arena.**
///
/// `ops` says it in one line — "only `live_solids` is touched, the store stays append-only" —
/// and that line is the whole hazard: an operation that builds a tool prism and *then* declines
/// has already grown the stores. The declined operation is not in the log, so a session that
/// keeps recording afterwards hands `replay` indices it can never reproduce.
///
/// This measures the boundary rather than asserting it from memory: early rejects (decided from
/// the request alone) leave Δ = 0, late rejects (decided from geometry that had to be built)
/// leave Δ > 0. The numbers print so the claim is a measurement, not a belief.
#[test]
fn a_late_reject_is_not_index_neutral() {
    let mut early = 0usize;
    let mut late = 0usize;

    let probe = |name: &str, setup: &dyn Fn() -> (Model, Operation)| -> Option<usize> {
        let (mut m, op) = setup();
        let before = arena_lengths(&m);
        let live_before: Vec<_> = m.live_solids().to_vec();
        let err = apply(&mut m, &op).err()?;
        // Every reject, early or late, leaves the live model exactly as it was — this is the half
        // of the contract `ops` names ("no reject-after-commit") that holds. What follows measures
        // the other half.
        assert_eq!(
            m.live_solids().to_vec(),
            live_before,
            "{name}: a reject must not change the live model"
        );
        let after = arena_lengths(&m);
        let delta: usize = before.iter().zip(&after).map(|(b, a)| a - b).sum();
        let d: Vec<String> = before
            .iter()
            .zip(&after)
            .map(|(b, a)| (a - b).to_string())
            .collect();
        println!(
            "stat reject_delta {name} total={delta} s/v/e/f/sh/so=+{} err={err:?}",
            d.join("/+")
        );
        Some(delta)
    };

    let seeded = || {
        let mut m = Model::new();
        let __seed = extrude_op(&m, 0.0, 2.0, 1.0);
        let OpOutput::Extrude { solid, faces } = apply(&mut m, &__seed).expect("seed") else {
            unreachable!()
        };
        (m, solid, faces)
    };

    // ── Early: decided before any geometry is built ─────────────────────────
    let mut grown = Vec::new();
    for (name, setup) in [
        (
            "ZeroDistance",
            Box::new(|| {
                let m = Model::new();
                let op = extrude_op(&m, 0.0, 2.0, 0.0);
                (m, op)
            }) as Box<dyn Fn() -> _>,
        ),
        (
            "SolidNotLive",
            Box::new(|| {
                let (mut m, solid, _) = seeded();
                apply(&mut m, &Operation::Copy { solid }).expect("copy");
                apply(
                    &mut m,
                    &Operation::Transform {
                        solid,
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
                .expect("supersede it");
                (
                    m,
                    Operation::Transform {
                        solid, // now superseded
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
            }),
        ),
        (
            "Mirror SolidNotLive",
            Box::new(|| {
                let (mut m, solid, _) = seeded();
                apply(
                    &mut m,
                    &Operation::Transform {
                        solid,
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
                .expect("supersede it");
                (
                    m,
                    Operation::Mirror {
                        solid, // now superseded
                        axis: Axis::X,
                        offset: Rat::from_int(0),
                    },
                )
            }),
        ),
        (
            "Copy SolidNotLive",
            Box::new(|| {
                let (mut m, solid, _) = seeded();
                apply(
                    &mut m,
                    &Operation::Transform {
                        solid,
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
                .expect("supersede it");
                (m, Operation::Copy { solid })
            }),
        ),
        (
            "Boolean InputNotLive",
            Box::new(|| {
                let (mut m, solid, _) = seeded();
                let other = nacre_ops::fixtures::cuboid(&mut m, [5.0; 3], [6.0; 3]);
                apply(
                    &mut m,
                    &Operation::Transform {
                        solid,
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
                .expect("supersede it");
                (
                    m,
                    Operation::Boolean {
                        kind: BoolKind::Fuse,
                        a: solid, // now superseded
                        b: other,
                    },
                )
            }),
        ),
        (
            "Fillet SolidNotLive",
            Box::new(|| {
                let (mut m, solid, faces) = seeded();
                let edge = m.face(faces[0]).outer.half_edges[0].edge;
                apply(
                    &mut m,
                    &Operation::Transform {
                        solid,
                        isometry: Isometry::translation([Rat::from_int(1); 3]),
                    },
                )
                .expect("supersede it");
                (
                    m,
                    Operation::Fillet {
                        solid, // now superseded
                        edges: vec![edge],
                        radius: 0.5,
                    },
                )
            }),
        ),
    ] {
        let d = probe(name, &setup).unwrap_or_else(|| panic!("{name} was supposed to reject"));
        if d != 0 {
            grown.push(format!("{name} +{d}"));
        }
        early += 1;
    }
    // Every row is measured before one assertion, so a guard that moves names all the rows it
    // breaks, not the first.
    assert!(
        grown.is_empty(),
        "an early reject must not grow the arena: {grown:?}"
    );

    // ── Late: the geometry had to exist before the answer was known ─────────

    // A boolean reject — the late family: its arrangement runs before it declines. Corner
    // coincidence is genuinely non-manifold and the engine declines it (cf. `a_corner_coincident_cut_is_rejected_not_silently_wrong`).
    // The fixtures put cells in the arena outside any log (`apply` leaves the log to its
    // caller), which is exactly why this probe is not a replay test — it only asks what a reject
    // does to the model in front of it.
    let boolean_setup = || {
        let mut m = Model::new();
        let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [2.0; 3]);
        let b = nacre_ops::fixtures::cuboid(&mut m, [1.0; 3], [3.0; 3]);
        let OpOutput::Boolean { solids } = apply(
            &mut m,
            &Operation::Boolean {
                kind: BoolKind::Cut,
                a,
                b,
            },
        )
        .expect("the first cut is fine") else {
            unreachable!()
        };
        // C's + corner is R's concave corner: three shared planes meet there.
        let c = nacre_ops::fixtures::cuboid(&mut m, [-1.0; 3], [1.0; 3]);
        (
            m,
            Operation::Boolean {
                kind: BoolKind::Cut,
                a: solids[0],
                b: c,
            },
        )
    };
    match probe("Boolean(corner-coincident Cut)", &boolean_setup) {
        Some(d) => {
            assert!(d > 0, "a boolean reject builds geometry before deciding");
            late += 1;
        }
        None => panic!("the corner-coincident cut was supposed to be declined"),
    }

    // A fillet reject — its probes and tools are built before the band test declines: the top
    // edge of a plate 3 thick, at radius 4, whose side face is narrower than the band.
    let fillet_setup = || {
        let mut m = Model::new();
        let plate = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [10.0, 10.0, 3.0]);
        let at = |m: &Model, v| m.vertex_point(v).as_array().map(|x| x.round() as i64);
        let s = m.solid(plate).outer;
        let edge = m
            .shell(s)
            .faces
            .iter()
            .flat_map(|&f| m.face(f).outer.half_edges.clone())
            .map(|he| he.edge)
            .find(|&e| {
                let [u, v] = m.edge(e).vertices.map(|v| at(&m, v));
                let mut ends = [u, v];
                ends.sort();
                ends == [[0, 10, 3], [10, 10, 3]]
            })
            .expect("the plate's top edge");
        (
            m,
            Operation::Fillet {
                solid: plate,
                edges: vec![edge],
                radius: 4.0,
            },
        )
    };
    match probe("Fillet(band off its face)", &fillet_setup) {
        Some(d) => {
            assert!(d > 0, "a fillet reject builds its probes before deciding");
            late += 1;
        }
        None => panic!("the plate's fillet was supposed to be declined"),
    }

    println!("stat reject_delta_summary early={early} late={late}");
}

/// A session whose log builds the corner-coincident pair of `a_late_reject_is_not_index_neutral`
/// — `[0,2]³` cut by `[1,3]³`, and `[−1,1]³` — and the cut of the two that the engine declines
/// after its arrangement has run: a late reject with **every operand in the log**, so the only
/// cells the log does not hold are the reject's own. Returns the log, the model, the declined
/// operation, and the first cut's result.
fn a_log_before_a_late_reject() -> (Vec<Operation>, Model, Operation, Handle<Solid>) {
    let mut m = Model::new();
    let mut log = Vec::new();
    let mut run = |m: &mut Model, op: Operation| {
        let out = apply(m, &op).expect("each step before the reject is legal");
        log.push(op);
        out
    };
    let mut cube = |m: &mut Model, a: f64, b: f64, lift: i128| {
        let op = extrude_op(m, a, b, 2.0);
        let OpOutput::Extrude { solid, .. } = run(m, op) else {
            unreachable!()
        };
        if lift == 0 {
            return solid;
        }
        let OpOutput::Transform { solid } = run(
            m,
            Operation::Transform {
                solid,
                isometry: Isometry::translation([
                    Rat::from_int(0),
                    Rat::from_int(0),
                    Rat::from_int(lift),
                ]),
            },
        ) else {
            unreachable!()
        };
        solid
    };
    let a = cube(&mut m, 0.0, 2.0, 0);
    let b = cube(&mut m, 1.0, 3.0, 1);
    let c = cube(&mut m, -1.0, 1.0, -1);
    let OpOutput::Boolean { solids } = run(
        &mut m,
        Operation::Boolean {
            kind: BoolKind::Cut,
            a,
            b,
        },
    ) else {
        unreachable!()
    };
    // C's + corner is R's concave corner: three shared planes meet there.
    let declined = Operation::Boolean {
        kind: BoolKind::Cut,
        a: solids[0],
        b: c,
    };
    (log, m, declined, solids[0])
}

/// **The hazard, executed** — and the reason the re-sync in [`run_recipe`] is a rule and not
/// a convenience.
///
/// A session that hits a late reject and keeps recording *without* rebuilding from its log is
/// naming cells whose indices include residue the log does not contain. Exactly two outcomes
/// are acceptable, and this test enumerates them: a **named reject**, or a **success whose arena
/// diverges**. A panic is not on the list — the kernel declines what it cannot do (see
/// `docs/overview.md`), and an off-by-a-few log is squarely "cannot do".
#[test]
fn a_session_that_keeps_recording_after_a_late_reject_diverges() {
    let (mut log, mut m, declined, solid) = a_log_before_a_late_reject();

    // A late reject: the arrangement runs, then the cut declines. Not recorded — but its cells
    // stay. A boolean reject restores `live_solids`, so what is left is arena residue and nothing
    // else.
    let before = arena_lengths(&m);
    let err = apply(&mut m, &declined).expect_err("the corner-coincident cut declines");
    let residue: usize = arena_lengths(&m)
        .iter()
        .zip(&before)
        .map(|(a, b)| a - b)
        .sum();
    assert!(
        residue > 0,
        "the premise of this test is residue; got none ({err:?})"
    );

    // The session keeps going *without* re-syncing, and records what follows.
    let cp = Operation::Copy { solid };
    let OpOutput::Copy { solid: copy } = apply(&mut m, &cp).expect("copy") else {
        unreachable!()
    };
    log.push(cp);
    let mv = Operation::Transform {
        solid: copy,
        isometry: Isometry::translation([Rat::from_int(5), Rat::from_int(0), Rat::from_int(0)]),
    };
    apply(&mut m, &mv).expect("move the copy");
    log.push(mv);

    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| replay(&log)));
    match outcome {
        Err(_) => panic!(
            "replaying a log recorded past a late reject PANICKED — the kernel must decline, \
             not abort (docs/overview.md). This is a defect, not an acceptable outcome."
        ),
        Ok(Err(e)) => println!("stat past_reject_outcome named_reject {e:?}"),
        Ok(Ok(r)) => {
            let (sa, sb) = (arena_sig(&r), arena_sig(&m));
            let first = sa.iter().zip(&sb).find(|(x, y)| x != y);
            match first {
                Some((x, y)) => println!(
                    "stat past_reject_outcome diverged at {}[{}] {:?} vs {:?}",
                    x.what, x.at, x.value, y.value
                ),
                None if sa.len() != sb.len() => {
                    println!(
                        "stat past_reject_outcome diverged in length {} vs {}",
                        sa.len(),
                        sb.len()
                    )
                }
                None => panic!(
                    "replay AGREED with a session that recorded past a late reject. That is a \
                     finding, not a pass: the residue ({residue} cells) did not move any index \
                     this log names. Narrow the claim in docs/design.md to what is measured."
                ),
            }
        }
    }
}

/// **The positive control for re-anchoring: it does not weaken the door.**
///
/// `replay` launders a log's indices into its own model on purpose. The risk of a laundering step
/// is that it launders everything — so this checks the case it must *not* touch: a handle from
/// another model handed straight to `apply` dies in `Store::get`'s cross-store guard. `apply`'s
/// model belongs to the caller, so its handles do too, and a re-anchor there would turn a caller
/// bug into a silently different answer.
///
/// Note what this test is really pinning: the guard is not the first thing the handle meets.
/// `Model::is_live` compares by index and answers "yes, live" for the foreigner; the
/// panic comes one step later, at the first dereference. That asymmetry is deliberate and is
/// annotated at `Model::is_live` and at `face_sketch_frame` — `Handle` cannot carry the store in its `Eq` (it has no
/// `T: Eq` to lean on), and every hashed-handle map in `nacre-topo` depends on that.
#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "different Store")]
fn a_foreign_handle_dies_at_the_door() {
    let mut a = Model::new();
    let op_a = extrude_op(&a, 0.0, 2.0, 1.0);
    let OpOutput::Extrude { solid, .. } = apply(&mut a, &op_a).expect("a") else {
        unreachable!()
    };

    // `b` is built the same way, so `solid`'s *index* is live in `b` too — the handle is wrong
    // only in the one way that matters, and `is_live` cannot see it.
    let mut b = Model::new();
    let op_b = extrude_op(&b, 0.0, 2.0, 1.0);
    apply(&mut b, &op_b).expect("b");
    assert!(
        b.is_live(solid),
        "index-only equality: b agrees the foreign handle is live"
    );

    let _ = apply(
        &mut b,
        &Operation::Transform {
            solid, // minted by `a`
            isometry: Isometry::translation([Rat::from_int(1), Rat::from_int(0), Rat::from_int(0)]),
        },
    );
}

/// **An `Extrude` naming a surface that is not there is a named reject too.**
///
/// `Extrude` carries a `SketchFrame`, so `rebind` must re-anchor it rather than borrow it:
/// forgetting to would put a stale handle into the **most common** operation in any log. This
/// is the test that catches that.
#[test]
fn an_extrude_naming_a_surface_that_does_not_exist_is_rejected_by_name() {
    // A frame on a plane that only a datum creates — so a log that omits the datum names a
    // surface index the replayed model never reaches.
    let mut big = Model::new();
    let sp = nacre_ops::SketchPlane::from_origin_normal(
        nacre_math::Point3::from_array([0.0, 0.0, 1.0]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
    )
    .expect("a plane");
    let datum = Operation::DatumPlane {
        def: nacre_ops::DatumDef::Stated(sp),
    };
    let OpOutput::DatumPlane { plane, frame } = apply(&mut big, &datum).expect("stated") else {
        unreachable!()
    };
    assert!(
        plane.index() >= 3,
        "the fixture needs a plane past the seeds, or the log would resolve by accident"
    );

    let orphan = vec![Operation::Extrude {
        frame,
        profile: square(0.0, 2.0),
        dist: 1.0,
    }];
    match replay(&orphan) {
        Err(nacre_ops::OpError::LogHandleOutOfRange { cell, index }) => {
            assert_eq!(cell, nacre_ops::LogCell::Surface);
            assert_eq!(index, plane.index());
        }
        other => panic!(
            "expected a named reject, got {:?}",
            other.map(|_| "a model")
        ),
    }

    // With the datum in front of it, the same frame replays.
    let full = vec![
        datum,
        Operation::Extrude {
            frame,
            profile: square(0.0, 2.0),
            dist: 1.0,
        },
    ];
    let replayed = replay(&full).expect("the whole log replays");
    assert_eq!(replayed.live_solids().len(), 1);
}

/// **A vertex-naming datum, recorded after the session already rejected something.**
///
/// This is the one shape where re-anchoring could go wrong without any error: a late reject leaves
/// cells in the arena (measured here), so a replay that rebuilt from the log would find its
/// vertices at *different indices* than the recording session did. A bounds check cannot see that —
/// the wrong index is still in range — so the only witness is a session that contains both and an
/// arena comparison afterwards.
///
/// The session follows the discipline (`docs/design.md`): after a reject it throws its model away
/// and rebuilds from the log, which is what makes the indices agree. The point of the test is
/// that a datum naming *vertices* is not an exception to it.
#[test]
fn a_datum_naming_vertices_survives_a_session_that_rejected() {
    let (mut log, mut m, declined, _) = a_log_before_a_late_reject();

    // A late reject — the arrangement runs, then the cut declines. Its cells stay behind.
    let before = arena_lengths(&m);
    let err = apply(&mut m, &declined).expect_err("the corner-coincident cut declines");
    let residue: usize = arena_lengths(&m)
        .iter()
        .zip(&before)
        .map(|(a, b)| a - b)
        .sum();
    assert!(
        residue > 0,
        "the premise of this test is residue; got none ({err:?})"
    );

    // The discipline: rebuild from the log, so the session's indices are the log's indices.
    // The rebuilt model is a *different* arena, so `solid` from before it must not be reused —
    // the cross-store guard says so, loudly, and it is right to.
    m = replay(&log).expect("the log so far replays");
    let solid = m.live_solids()[0];

    // Now name three corners of a live solid — the step whose handles are vertices.
    let mut vs = Vec::new();
    let sol = m.solid(solid);
    for &sh in std::iter::once(&sol.outer).chain(sol.cavities.iter()) {
        for &fh in &m.shell(sh).faces {
            let f = m.face(fh);
            for lp in std::iter::once(&f.outer).chain(f.inner.iter()) {
                for &he in &lp.half_edges {
                    let vh = m.he_start(he);
                    if !vs.contains(&vh) {
                        vs.push(vh);
                    }
                }
            }
        }
    }
    // Corners of one face are coplanar with it, so this datum interns onto a plane the box
    // already holds — which is fine here: what is under test is the *handles*, not the variant.
    let datum = Operation::DatumPlane {
        def: nacre_ops::DatumDef::ThroughVertices([vs[0], vs[1], vs[2]]),
    };
    apply(&mut m, &datum).expect("three corners of a box name a plane");
    log.push(datum);

    let once = replay(&log).expect("the log replays");
    assert_same_arena(&once, &m, "replay(log) vs the session that rejected");
}

/// A model and the log that built it, grown together.
struct Session {
    m: Model,
    log: Vec<Operation>,
}

impl Session {
    fn extrude(&mut self, axis: Axis, profile: Profile2d, dist: f64) -> Handle<Solid> {
        let frame = SketchFrame::world(&self.m, axis);
        let op = Operation::Extrude {
            frame,
            profile,
            dist,
        };
        let OpOutput::Extrude { solid, .. } = apply(&mut self.m, &op).expect("an extrude") else {
            unreachable!()
        };
        self.log.push(op);
        solid
    }

    fn boolean(&mut self, kind: BoolKind, a: Handle<Solid>, b: Handle<Solid>) -> Handle<Solid> {
        let op = Operation::Boolean { kind, a, b };
        let OpOutput::Boolean { solids } = apply(&mut self.m, &op).expect("a boolean") else {
            unreachable!()
        };
        self.log.push(op);
        solids[0]
    }
}

/// **A corner that several names state gets the same name every time.** The arrangement keeps one
/// name of each corner and the arena records it, so a choice that is not a function of the corner
/// makes a second model out of the same log. Two ways a corner on a cylinder has several pierce
/// names, each against a half cylinder of radius 5 — and against a prism with an edge where that
/// ruling is and a corner where the wedge meets the rim, so the same corners are named by three
/// planes:
///
/// - **along a ruling** — the prism has a wall that ends on, touches or cuts the cylinder at the
///   ruling the flat face ends on, so three or more planes pass that ruling;
/// - **at a point of the rim** — the wedge's two slanted walls cross the cap in two lines that meet
///   on the rim, so no two of the three planes share a line and only the point is common.
#[test]
fn a_corner_with_several_names_replays() {
    let half_disk = || {
        let int = |c: [i128; 2]| c.map(Rat::from_int);
        let arc = nacre_ops::Edge2d::Arc {
            center: int([0, 0]).map(Into::into),
            r2: Rat::from_int(25).into(),
            ccw: true,
        };
        let ends = vec![int([5, 0]), int([-5, 0])];
        let ring = nacre_ops::Ring2d::new(ends, vec![arc, nacre_ops::Edge2d::Line]);
        nacre_ops::from_paths(vec![ring.expect("a half disk")])
            .expect("one profile")
            .remove(0)
    };
    let polygon = |corners: &[[f64; 2]]| {
        let corners = corners.iter().map(|&p| Point2::from_array(p)).collect();
        Profile2d::polygon(corners).expect("a fair polygon")
    };
    let prism = |height: f64, corners: &'static [[f64; 2]]| {
        move |s: &mut Session| s.extrude(Axis::Z, polygon(corners), height)
    };
    // `x = 1 + z/5` and `y = 2 + z/5` meet the cap `z = 10` at `(3, 4)`.
    let wedge = |x: &'static [[f64; 2]], y: &'static [[f64; 2]]| {
        move |s: &mut Session| {
            let along_y = s.extrude(Axis::Y, polygon(x), 9.0);
            let along_x = s.extrude(Axis::X, polygon(y), 9.0);
            s.boolean(BoolKind::Common, along_y, along_x)
        }
    };
    const X_ABOVE: &[[f64; 2]] = &[[5.0, 2.0], [15.0, 4.0], [15.0, 8.0], [5.0, 8.0]];
    const X_BELOW: &[[f64; 2]] = &[[5.0, 1.0], [15.0, 1.0], [15.0, 4.0], [5.0, 2.0]];
    const Y_ABOVE: &[[f64; 2]] = &[[3.0, 5.0], [8.0, 5.0], [8.0, 15.0], [5.0, 15.0]];
    const Y_BELOW: &[[f64; 2]] = &[[1.0, 5.0], [3.0, 5.0], [5.0, 15.0], [1.0, 15.0]];
    type Tool<'a> = (&'a str, &'a dyn Fn(&mut Session) -> Handle<Solid>);
    let tools: &[Tool<'_>] = &[
        (
            "a wall touching along the ruling",
            &prism(5.0, &[[-9.0, -9.0], [5.0, -9.0], [5.0, 2.0], [-9.0, 2.0]]),
        ),
        (
            "a wall ending on the ruling",
            &prism(10.0, &[[-9.0, 0.0], [5.0, 0.0], [5.0, 2.0], [-9.0, 2.0]]),
        ),
        (
            "a triangle with a corner on the ruling",
            &prism(5.0, &[[5.0, 0.0], [5.0, 9.0], [-4.0, 9.0]]),
        ),
        (
            "the same corner, both walls slanted",
            &prism(10.0, &[[5.0, 0.0], [9.0, 9.0], [-4.0, 9.0]]),
        ),
        ("a wedge outside the rim", &wedge(X_ABOVE, Y_ABOVE)),
        ("a wedge inside the rim", &wedge(X_BELOW, Y_BELOW)),
        ("a wedge across the rim, up", &wedge(X_ABOVE, Y_BELOW)),
        ("a wedge across the rim, down", &wedge(X_BELOW, Y_ABOVE)),
    ];
    let bodies: [(&str, &dyn Fn() -> Profile2d); 2] = [
        ("half cylinder", &half_disk),
        ("prism", &|| polygon(&[[-5.0, 0.0], [5.0, 0.0], [3.0, 4.0]])),
    ];
    for ((what, body), (name, tool)) in bodies
        .iter()
        .flat_map(|b| tools.iter().map(move |t| (b, t)))
    {
        for kind in [BoolKind::Fuse, BoolKind::Cut, BoolKind::Common] {
            for swapped in [false, true] {
                let mut s = Session {
                    m: Model::new(),
                    log: Vec::new(),
                };
                let body = s.extrude(Axis::Z, body(), 10.0);
                let tool = tool(&mut s);
                let (a, b) = if swapped { (tool, body) } else { (body, tool) };
                s.boolean(kind, a, b);
                let replayed = replay(&s.log).expect("the log replays");
                assert_same_arena(
                    &replayed,
                    &s.m,
                    &format!("{what}, {name}, {kind:?}, swapped = {swapped}"),
                );
            }
        }
    }
}
