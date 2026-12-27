//! Drawing a solid whose edges run on the curve two cylinders share: every sample of such an edge is
//! on both laterals' columns, so no band between two curves leans, however near they come.

use crate::fixtures::mesh_volume;
use crate::pair_edges::{moved, on_a_pair, rows, turned};
use nacre_exact::{Axis, Isometry, Rat};
use nacre_geom::Curve;
use nacre_ops::fixtures::{
    CylinderPairOf, RodOf, cylinder_common, drilled, halved_plug, roofed, sliver, trimmed_pipe,
};
use nacre_store::Handle;
use nacre_tess::{
    TessConfig, TessError, Tessellation, drawing_faults, tessellate, tessellate_solids,
};
use nacre_topo::{Edge, Model, Solid};
use nacre_validate::validate;
use std::f64::consts::{PI, TAU};

const FINE: TessConfig = TessConfig {
    tol: 1e-3,
    max_angle_deg: 0.5,
};

/// Neither budget asks: the coarsest circle's step alone.
const UNASKED: TessConfig = TessConfig {
    tol: f64::NAN,
    max_angle_deg: f64::NAN,
};

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d).expect("in range")
}

fn int(n: i128) -> Rat {
    Rat::from_int(n)
}

/// A hole along `dir`, its axis through `at`.
fn hole(dir: [i128; 3], at: [Rat; 3], radius: Rat) -> RodOf {
    RodOf {
        at,
        dir,
        seam: [0, 0, 1],
        radius,
    }
}

/// `m`, a valid model, [`drawn`].
fn faultless(name: &str, m: &Model, cfg: &TessConfig) -> Tessellation {
    assert_eq!(validate(m), vec![], "{name}");
    drawn(name, m, cfg)
}

/// `m` drawn: no leak, nothing facing in, nothing past the budget, on every edge's own curve.
fn drawn(name: &str, m: &Model, cfg: &TessConfig) -> Tessellation {
    let t = tessellate(m, cfg).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let faults = drawing_faults(m, &t, cfg);
    assert!(faults.is_empty(), "{name}: {faults:?}");
    t
}

/// **Every way the curve can run is drawn, whichever cylinder each edge counts its piece about** —
/// and halving the budget halves what the chords cut off, so what is drawn is the solid. Two equal
/// cylinders whose axes meet square share `16r³/3`.
#[test]
fn every_way_the_curve_runs_is_drawn() {
    let steps = [1.0, 0.5, 0.25].map(|k| TessConfig {
        tol: 1e-2 * k,
        max_angle_deg: 2.0 * k,
    });
    for row in rows() {
        let name = row.name;
        let (m, _) = row.built();
        let [one, half, quarter] = steps.map(|cfg| mesh_volume(&faultless(name, &m, &cfg)));
        assert!(one > 0.0, "{name}: {one}");
        assert!(
            (quarter - half).abs() < 0.5 * (half - one).abs(),
            "{name}: {one}, {half}, {quarter}"
        );
        if name.starts_with("equal, axes meeting") {
            let truth = 16.0 * 125.0 / 3.0;
            assert!((quarter - truth).abs() < 1e-4 * truth, "{name}: {quarter}");
        }
    }
}

/// The angles of an edge's samples about `axis_of` its curve's two cylinders, its vertices among
/// them, each ascending in one turn.
fn angles(m: &Model, t: &Tessellation, e: Handle<Edge>) -> [Vec<f64>; 2] {
    let Curve::PairArc(arc) = m.edge_curve(e) else {
        panic!("not a pair's")
    };
    let mut cylinders = arc.cylinders();
    // The upright one first.
    cylinders.sort_by(|a, b| {
        let up = |c: &nacre_geom::Cylinder| c.axis().direction().as_array()[2].abs();
        up(b).total_cmp(&up(a))
    });
    cylinders.map(|c| {
        let (x, z) = (c.ref_dir(), c.axis().direction());
        let angle = |&h: &Handle<nacre_tess::TessVertex>| {
            let d = t.vertices.get(h).pos - c.axis().origin();
            d.dot(z.cross(x)).atan2(d.dot(x))
        };
        t.by_edge[&e].iter().map(angle).collect()
    })
}

/// How far the angle farthest from every one of `others` is from it.
fn apart(angles: &[f64], others: &[f64]) -> f64 {
    let gap = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(TAU);
        d.min(TAU - d)
    };
    let nearest = |&a: &f64| others.iter().map(|&b| gap(a, b)).fold(PI, f64::min);
    angles.iter().map(nearest).fold(0.0, f64::max)
}

/// **The two rims a pair leaves stand on common generators of both cylinders**: on the one that
/// passes through, the same ones; on the other, each rim's are the other's across the common
/// perpendicular, which is `y` here. Whichever cylinder each edge counts its piece about.
#[test]
fn two_rims_of_one_pair_stand_on_common_generators() {
    let mut seen = 0;
    for row in rows() {
        let name = row.name;
        if !name.starts_with("through") && !name.starts_with("leaning") {
            continue;
        }
        let (m, s) = row.built();
        let t = faultless(name, &m, &TessConfig::default());
        let edges = on_a_pair(&m, s);
        let [[a0, b0], [a1, b1]] = [edges[0], edges[1]].map(|e| angles(&m, &t, e));
        assert_eq!(b0.len(), b1.len(), "{name}");
        // The first's seam is at `+x`, so `y` is a quarter turn on.
        let across: Vec<f64> = a1.iter().map(|&a| PI - a).collect();
        for (what, p, q) in [("inner", &b0, &b1), ("outer", &a0, &across)] {
            let off = apart(p, q).max(apart(q, p));
            assert!(off < 1e-9, "{name}, {what}: {off:e}");
        }
        seen += 1;
    }
    assert_eq!(seen, 6);
}

/// **A band is cut by a generator even where every generator meets a hole**, and the hole's edge
/// takes both its points: two holes across each other, each nine tenths as wide as the trunk. The
/// cut enters and leaves one hole over the same edge.
#[test]
fn a_trunk_whose_every_generator_meets_a_hole_is_drawn() {
    for dirs in [
        &[[1, 0, 0], [0, 1, 0]][..],
        &[[4, 3, 0], [-3, 4, 0]],
        &[[1, 0, 0], [4, 7, 0], [4, -7, 0]],
    ] {
        for about_holes in [false, true] {
            let at = |k: usize| [int(0), int(0), int(14 * k as i128)];
            let holes: Vec<RodOf> = (dirs.iter().enumerate())
                .map(|(k, &dir)| hole(dir, at(k), r(45, 10)))
                .collect();
            let mut m = Model::new();
            let ends = [int(-13), int(14 * dirs.len() as i128)];
            drilled(&mut m, int(5), ends, &holes, about_holes);
            let name = format!("{dirs:?}, about the holes {about_holes}");
            faultless(&name, &m, &TessConfig::default());
        }
    }
}

/// **A face has no end to the columns its holes stand on**: six holes in one trunk at a budget where
/// each alone asks near a thousand, together more than a circle may have.
#[test]
fn a_trunk_with_many_holes_is_drawn_at_a_fine_budget() {
    let holes: Vec<RodOf> = (0..6)
        .map(|k| hole([1, 0, 0], [int(0), r(k, 7), int(3 * k)], r(6 + k, 7)))
        .collect();
    let mut m = Model::new();
    drilled(&mut m, int(3), [int(-3), int(18)], &holes, false);
    let t = faultless("six holes", &m, &FINE);
    let samples: usize = (m.reachable().edges.iter())
        .filter(|&&e| matches!(m.edge_curve(e), Curve::PairArc(_)))
        .map(|e| t.by_edge[e].len())
        .sum();
    assert!(
        samples > 4096,
        "the premise: {samples} samples on one trunk"
    );
}

/// **The flips run to their end**: a small hole in a finely sampled band leaves a triangulation whose
/// flips are a good part of the square of its triangles.
#[test]
fn a_small_hole_in_a_finely_sampled_band_is_drawn() {
    let mut m = Model::new();
    let small = hole([1, 0, 0], [int(0), r(5968, 1000), int(0)], r(1, 10));
    drilled(&mut m, int(20), [int(-70), int(70)], &[small], false);
    faultless("a small hole", &m, &FINE);
}

/// **A budget past the finest sampling is refused by name**: more depths than a pair's curve may be
/// laid at, where the trunks' own circles still keep it (3,600 steps a turn).
#[test]
fn a_budget_past_the_finest_sampling_is_refused() {
    let mut m = Model::new();
    let steep = CylinderPairOf {
        dir: [1, 0, 20],
        ..CylinderPairOf::square([5, 2], 1)
    };
    cylinder_common(&mut m, steep);
    let finest = TessConfig {
        tol: f64::NAN,
        max_angle_deg: 0.1,
    };
    let drawn = tessellate(&m, &finest).map(|_| ());
    assert_eq!(drawn, Err(TessError::OverBudget));
}

/// **An arc laid with more samples than a circle may have still gets the ones its faces ask for**: a
/// pipe's rim goes over two runs of the curve, and the wall between its two ends is too thin to be
/// drawn without asking.
#[test]
fn a_thin_pipe_is_drawn_past_the_finest_sampling_of_one_arc() {
    let rod = |radius| RodOf {
        at: [int(0), int(1), int(0)],
        dir: [1, 0, 0],
        seam: [0, 1, 0],
        radius,
    };
    let mut m = Model::new();
    trimmed_pipe(&mut m, int(5), [int(2), r(19_999, 10_000)].map(rod));
    let cfg = TessConfig {
        tol: f64::NAN,
        max_angle_deg: 0.1,
    };
    let t = faultless("a thin pipe", &m, &cfg);
    let on_the_pair = |e: &&Handle<Edge>| matches!(m.edge_curve(**e), Curve::PairArc(_));
    let reach = m.reachable();
    let samples = (reach.edges.iter().filter(on_the_pair)).map(|e| t.by_edge[e].len());
    assert!(samples.min() > Some(4096), "the premise");
}

/// **A corner between the curve and its chord.** A roof's two planes meet on the trunk just under the
/// curve, so near it that one chord of the curve would pass under the corner and turn the triangle
/// over — on a trunk far thicker than the other cylinder, at the narrower roof. `w` thousandths is the
/// half-width, and the ridge stands `k` eighths of the way down.
#[test]
fn a_corner_between_the_curve_and_its_chord_does_not_turn_the_face_over() {
    for trunk in [5, 100, 5000] {
        for w in [1i128, 30] {
            for k in [1i128, 3, 5, 7] {
                let fall = r(w * w, 4_000_000);
                let part = |n| fall.checked_mul(r(n, 8)).expect("in range");
                let rise = int(2).checked_sub(part(8 - k)).expect("in range");
                let slope = part(k).checked_mul(r(1000, w)).expect("in range");
                let mut m = Model::new();
                roofed(&mut m, trunk, rise, slope);
                let name = format!("trunk {trunk}, half-width {w}, ridge {k}/8");
                faultless(&name, &m, &TessConfig::default());
            }
        }
    }
}

/// **Two curves as near as they like**: a pipe's two ends, down to a wall of `10⁻⁸`; two holes with
/// a thin wall between; a hole beside the trunk's rim; two holes that all but touch, on a trunk they
/// both cross; and a sliver whose curve lies on its plane's arc.
#[test]
fn curves_that_come_near_each_other_are_drawn() {
    let cfg = TessConfig::default();
    for (trunk, wide, off, dir) in [
        (5, 2, 0, [1, 0, 0]),
        (5, 2, 1, [1, 0, 0]),
        (5, 2, 1, [2, 0, 1]),
        (60, 50, 3, [1, 0, 0]),
        (5, 4, 0, [1, 0, 3]),
    ] {
        for exp in 1..=8 {
            let k = 10i128.pow(exp);
            let rod = |radius| RodOf {
                seam: [0, 1, 0],
                ..hole(dir, [int(0), int(off), int(0)], radius)
            };
            let mut m = Model::new();
            let pipe = [rod(int(wide)), rod(r(wide * k - 1, k))];
            trimmed_pipe(&mut m, int(trunk), pipe);
            faultless(
                &format!("a pipe {wide} wide in {trunk}, {off} off, along {dir:?}, wall 1/{k}"),
                &m,
                &cfg,
            );
        }
    }
    let first = hole([1, 0, 0], [int(0); 3], int(2));
    for (radius, y, z) in [
        (int(2), r(12, 5), r(16, 5)),
        (int(1), r(9, 5), r(12, 5)),
        (r(1, 2), r(3, 2), int(2)),
    ] {
        for k in [10i128, 30, 100, 300, 1000, 3000, 10_000, 100_000] {
            let z = z.checked_add(r(1, k)).expect("in range");
            let holes = [first, hole([1, 0, 0], [int(0), y, z], radius)];
            let mut m = Model::new();
            drilled(&mut m, int(5), [int(-3), int(9)], &holes, false);
            let name = format!("a wall of 0.8/{k} beside a hole of {radius:?}");
            faultless(&name, &m, &cfg);
        }
    }
    for exp in 0..=7 {
        let k = 10i128.pow(exp);
        let mut m = Model::new();
        let off = hole([1, 0, 0], [int(0), int(1), int(0)], int(2));
        let ends = [int(-3), r(2 * k + 1, k)];
        drilled(&mut m, int(5), ends, &[off], false);
        faultless(&format!("1/{k} from the rim"), &m, &cfg);
    }
    for dir in [[4, 3, 0], [0, 1, 0], [10, 1, 0], [1, 0, 0]] {
        for k in [1i128, 10, 30, 100, 300, 1000, 10_000] {
            let above = hole(dir, [int(0), int(0), r(4 * k + 1, k)], int(2));
            let mut m = Model::new();
            drilled(&mut m, int(5), [int(-3), int(9)], &[first, above], false);
            faultless(&format!("1/{k} under a hole along {dir:?}"), &m, &cfg);
        }
    }
    for exp in 0..=5 {
        let k = 10i128.pow(exp);
        let mut m = Model::new();
        sliver(&mut m, r(2 * k - 1, k));
        faultless(&format!("a sliver 1/{k} high"), &m, &cfg);
    }
}

/// **Any pair, where it stands and turned and moved away**, at the budgets a mesh has by itself and
/// with neither asked.
#[test]
fn random_pairs_are_drawn() {
    let mut x = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = |n: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        i128::from(x % n)
    };
    for k in 0..400 {
        let radii = [1 + next(60), 1 + next(60)];
        let offset = next((radii[0] + radii[1]) as u64);
        let dir = [1 + next(9), 0, next(12)];
        let of = CylinderPairOf {
            dir,
            ..CylinderPairOf::square(radii, offset)
        };
        let axis = [Axis::X, Axis::Y, Axis::Z][next(3) as usize];
        let deg = 1 + next(359);
        let mut m = Model::new();
        let s: Handle<Solid> = cylinder_common(&mut m, of);
        let mut name = format!("{of:?}");
        if k % 4 == 0 {
            let s = moved(&mut m, s, turned(axis, deg));
            let far = [10_000, -10_000, 10_000].map(int);
            moved(&mut m, s, Isometry::translation(far));
            name += &format!(" turned {deg}° about {axis:?} and moved");
        }
        for cfg in [TessConfig::default(), UNASKED] {
            drawn(&name, &m, &cfg);
        }
    }
}

/// **With neither budget asked no triangle of a bored trunk faces in**: three slanted bores through a
/// trunk far wider than any of them, where a diagonal wider than the coarsest circle's step would
/// carry a triangle over.
#[test]
fn slanted_bores_are_drawn_with_neither_budget_asked() {
    let bore = |dir, off, radius, z| RodOf {
        seam: [0, 1, 0],
        ..hole(dir, [int(0), r(off, 1000), r(z, 1000)], r(radius, 1000))
    };
    let bores = [
        bore([40, 0, 9], 15_700, 5, 5_857),
        bore([3, 0, -4], 15_117, 1, 46_383),
        bore([3, 0, -4], 16_573, 131, 116_183),
    ];
    let mut m = Model::new();
    drilled(&mut m, int(26), [r(-1, 10), r(1_513, 10)], &bores, true);
    faultless("three bores", &m, &UNASKED);
}

/// **A diagonal another face has drawn is parted where no flip avoids it**: a wide hole near a trunk's
/// side, whose laterals hold the same samples of its rim at a coarse budget.
#[test]
fn a_wide_hole_near_the_side_does_not_leak() {
    let at = [r(-80_428, 5_000), r(60_321, 5_000), r(6_854, 1_000)];
    let wide = hole([3, 4, 0], at, r(6_853, 1_000));
    let thirty = TessConfig {
        max_angle_deg: 30.0,
        ..UNASKED
    };
    for cfg in [UNASKED, thirty] {
        let mut m = Model::new();
        drilled(&mut m, int(27), [r(-1, 10), r(138, 10)], &[wide], true);
        faultless(&format!("{cfg:?}"), &m, &cfg);
    }
}

/// **A solid's triangles do not depend on what is drawn beside it**, on the same two cylinders cut
/// another way.
#[test]
fn solids_on_one_pair_are_drawn_as_each_alone_is() {
    let plug = CylinderPairOf::square([5, 2], 1);
    let mut m = Model::new();
    let solids = [cylinder_common(&mut m, plug), halved_plug(&mut m, plug)];
    let cfg = TessConfig::default();
    let pairs = solids.map(|s| {
        let e = on_a_pair(&m, s)[0];
        let mut on = m.edge(e).surfaces.map(|s| s.index());
        on.sort_unstable();
        on
    });
    assert_eq!(pairs[0], pairs[1], "the premise: one pair of handles");
    let both = tessellate(&m, &cfg).expect("drawn");
    for s in solids {
        let faces = m.reachable_from(&[s]).faces;
        let own = |t: &Tessellation| {
            let mut all: Vec<_> = (t.triangles.iter())
                .filter(|(_, x)| faces.contains(&x.face))
                .map(|(_, x)| {
                    let at = |h| t.vertices.get(h).pos.as_array().map(f64::to_bits);
                    (x.face.index(), x.vertices.map(at))
                })
                .collect();
            all.sort_unstable();
            all
        };
        let alone = tessellate_solids(&m, &[s], &cfg).expect("drawn");
        assert!(own(&alone) == own(&both), "{s:?}");
    }
}

/// **A solid listed twice is drawn as it is listed once.** A small hole beside a large one asks for
/// samples after its rims are laid.
#[test]
fn a_solid_listed_twice_is_drawn_once() {
    let holes = [
        hole([1, 0, 0], [int(0), r(1, 2), int(0)], int(2)),
        hole([4, 3, 0], [int(0), int(0), r(5, 2)], r(2, 5)),
    ];
    let mut m = Model::new();
    let s = drilled(&mut m, int(5), [int(-4), int(5)], &holes, false);
    let cfg = TessConfig::default();
    let [once, twice] = [&[s][..], &[s, s]].map(|list| {
        let t = tessellate_solids(&m, list, &cfg).expect("drawn");
        assert_eq!(drawing_faults(&m, &t, &cfg), Vec::<String>::new());
        t
    });
    let held = |t: &Tessellation| {
        let at: Vec<_> = (t.vertices.iter())
            .map(|(_, v)| {
                (
                    v.pos.as_array().map(f64::to_bits),
                    format!("{:?}", v.origin),
                )
            })
            .collect();
        let triangles: Vec<_> = (t.triangles.iter())
            .map(|(_, x)| (x.vertices, x.face))
            .collect();
        (at, triangles)
    };
    assert!(held(&once) == held(&twice));
    assert!(once.by_face == twice.by_face && once.by_edge == twice.by_edge);
}
