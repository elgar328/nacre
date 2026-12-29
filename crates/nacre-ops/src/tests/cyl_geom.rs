//! Unit tests of the lateral face's chart geometry: the band a closed trace sweeps.

use super::*;
use nacre_exact::Rat;

fn q(n: i128, d: i128) -> Rat {
    Rat::new(n, d).unwrap()
}

/// **The band a closed trace sweeps along its own axis.** The cylinder stands on the `z` axis,
/// radius 2. On `z = 5` the trace is the circle at station 5. On `z = y/4 + 5/2` it is an ellipse
/// over `z ∈ [2, 3]`, `t ± Δ` with `Δ = 2·(1/4)/1`. With the raw axis `(0, 0, 2)` the stations
/// halve and so does `Δ` — `|n·m|` doubles. With radius `√2` and `z = y + 5` the band is
/// `5 ± √2`, rounded outward to rationals. A plane along the axis sweeps no band.
#[test]
fn a_traces_band_is_its_axis_meet_widened_by_the_ellipses_reach() {
    let z = |v: i128| Rat::from_int(v);
    let cylinder = |dir: [Rat; 3], r2: Rat| {
        nacre_topo::CylinderRat::new(
            [z(0); 3],
            dir,
            [z(1), z(0), z(0)],
            nacre_exact::BigRat::from(r2),
        )
        .unwrap()
    };
    let up = cylinder([z(0), z(0), z(1)], z(4));
    assert_eq!(
        trace_band(&[z(0), z(0), z(1), z(-5)], &up),
        Some([z(5), z(5)])
    );
    let slant = [z(0), q(-1, 4), z(1), q(-5, 2)];
    assert_eq!(trace_band(&slant, &up), Some([z(2), z(3)]));
    let long = cylinder([z(0), z(0), z(2)], z(4));
    assert_eq!(trace_band(&slant, &long), Some([z(1), q(3, 2)]));
    let thin = cylinder([z(0), z(0), z(1)], z(2));
    let [lo, hi] = trace_band(&[z(0), z(-1), z(1), z(-5)], &thin).unwrap();
    let (below, above) = (z(5).checked_sub(lo).unwrap(), hi.checked_sub(z(5)).unwrap());
    for d in [below, above] {
        assert!(d.checked_mul(d).unwrap() >= z(2), "never narrower than √2");
        assert!(d < q(1415, 1000), "and near it");
    }
    assert_eq!(
        trace_band(&[z(1), z(0), z(0), z(-1)], &up),
        None,
        "along the axis"
    );
}

/// `body`, cut by the slant `z = 5 + x/2` (the obliquely cut rod's prism), and its one lateral face
/// with the cylinder's world statement.
fn slanted_lateral(
    body: fn(&mut Model) -> Handle<nacre_topo::Solid>,
) -> (Model, Handle<nacre_topo::Face>, nacre_topo::CylinderRat) {
    let mut m = Model::new();
    let b = body(&mut m);
    let p = crate::tests::slant_prism(&mut m, 0.5);
    let out = crate::boolean(&mut m, crate::BoolKind::Cut, b, p).expect("the slant cuts");
    let laterals: Vec<_> = m
        .reachable_from(&out)
        .faces
        .into_iter()
        .filter(|&f| {
            matches!(
                m.surface(m.face(f).surface),
                nacre_topo::Surface::Cylinder { .. }
            )
        })
        .collect();
    assert_eq!(laterals.len(), 1, "one lateral face");
    let def = m
        .world_cylinder_rat(m.face(laterals[0]).surface)
        .expect("a world statement");
    (m, laterals[0], def)
}

/// **A lateral bounded by a slanted rim reaches the rim's band, and has no heights** — the rod
/// (radius 2 about `(0, 3)`, `z ∈ [0, 10]`) cut along `z = 5 + x/2`: its rim sweeps `[4, 6]`, so
/// the face reaches `[0, 6]` (`lateral_axial_reach`), while its range by rim heights is `None` —
/// an ellipse has no one height (`lateral_t_range`). A window cut in the side first (`x ≥ 1`,
/// `z ∈ [2, 3]`) adds two circles at `z = 2, 3`; read past the slanted rim they would make a range
/// `[0, 3]` that stops short of the face. Both rims are whole, so the angle is the whole turn.
#[test]
fn a_lateral_with_a_slanted_rim_reaches_its_band_and_has_no_heights() {
    let notched = |m: &mut Model| {
        let r = crate::tests::slant_rod(m);
        let b = crate::fixtures::cuboid(m, [1.0, 2.0, 2.0], [3.0, 4.0, 3.0]);
        let out = crate::boolean(m, crate::BoolKind::Cut, r, b).expect("the window");
        out[0]
    };
    for body in [crate::tests::slant_rod as fn(&mut Model) -> _, notched] {
        let (m, f, def) = slanted_lateral(body);
        let face = m.face(f);
        assert_eq!(
            lateral_axial_reach(&m, face, &def),
            Some([Rat::from_int(0), Rat::from_int(6)])
        );
        assert_eq!(lateral_t_range(&m, face, &def), None);
        assert_eq!(lateral_theta_extent(&m, face, &def), Theta::Whole);
    }
}

/// **A half rod cut by the slant spans its half turn** — the rod less `y < 3`: its lateral's rims
/// are a half circle below and a half ellipse above, both from the generator through `(2, 3)` to
/// the one through `(−2, 3)`, so the angular extent is the arc from `+x̂` to `−x̂` counter-clockwise
/// about `+z`. The slanted rim's corners stand at `z = 6` and `z = 4`, off its axis meet `z = 5`,
/// so each is read by its direction off the axis (`rim_radial`), not by its offset from that meet.
#[test]
fn a_half_rod_cut_by_the_slant_spans_its_half_turn() {
    let half = |m: &mut Model| {
        let r = crate::tests::slant_rod(m);
        let b = crate::fixtures::cuboid(m, [-3.0, -1.0, -1.0], [3.0, 3.0, 11.0]);
        let out = crate::boolean(m, crate::BoolKind::Cut, r, b).expect("the half");
        out[0]
    };
    let (m, f, def) = slanted_lateral(half);
    let z = Rat::from_int(0);
    assert_eq!(
        lateral_theta_extent(&m, m.face(f), &def),
        Theta::Arc(RimArc {
            from: [Rat::from_int(2), z, z],
            to: [Rat::from_int(-2), z, z],
        })
    );
}

/// **[`pair_band`] holds every point of the two cylinders' curve**, and no more than the closed form gives:
/// at a right angle the band is the other's radius over the sine, met by the curve itself.
#[test]
fn a_pairs_band_holds_its_curve() {
    let cyl = |o: [i128; 3], d: [i128; 3], r: (i128, i128)| {
        let of = |v: [i128; 3]| v.map(Rat::from_int);
        let seam =
            nacre_exact::cross3_rat(&of(d), &of(if d[0] == 0 { [1, 0, 0] } else { [0, 1, 0] }));
        let r2 = nacre_exact::BigRat::from(q(r.0 * r.0, r.1 * r.1));
        nacre_topo::CylinderRat::new(of(o), of(d), seam.expect("a seam"), r2).expect("a cylinder")
    };
    let f = |v: [Rat; 3]| v.map(|x| x.to_f64());
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [1, 2, 0]
            .map(|i: usize| (i, (i + 1) % 3))
            .map(|(i, j)| a[i] * b[j] - a[j] * b[i])
    };
    let mut met = 0;
    for (o, d, r) in [
        ([0, 0, 2], [1, 0, 0], (1, 2)),
        ([0, 0, 2], [3, 0, 1], (1, 2)),
        ([1, 0, -1], [1, 2, 3], (2, 1)),
        ([0, 1, 5], [1, 1, -4], (1, 3)),
    ] {
        let this = cyl([0, 0, 0], [0, 0, 1], (1, 1));
        let other = cyl(o, d, r);
        for (a, b) in [(&this, &other), (&other, &this)] {
            let [lo, hi] = pair_band(b, a).expect("a band").map(|x| x.to_f64());
            let (o, m, s) = (f(a.origin()), f(a.dir()), f(a.ref_dir()));
            let unit = |v: [f64; 3]| v.map(|x| x / dot(v, v).sqrt());
            let (s, t) = (unit(s), unit(cross(m, s)));
            let (ra, rb) = (
                a.radius_f64().expect("a radius"),
                b.radius_f64().expect("a radius"),
            );
            let (o2, m2) = (f(b.origin()), unit(f(b.dir())));
            let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..20_000 {
                let (sn, c) = (f64::from(i) * std::f64::consts::TAU / 20_000.0).sin_cos();
                let foot: [f64; 3] =
                    core::array::from_fn(|i| o[i] + ra * (c * s[i] + sn * t[i]) - o2[i]);
                let (w, u) = (cross(foot, m2), cross(m, m2));
                let (qa, qb, qc) = (dot(u, u), dot(w, u), dot(w, w) - rb * rb);
                let root = (qb * qb - qa * qc).sqrt();
                if root.is_nan() {
                    continue;
                }
                least = least.min((-qb - root) / qa);
                most = most.max((-qb + root) / qa);
            }
            assert!(
                least >= lo - 1e-9 && most <= hi + 1e-9,
                "{least}..{most} in {lo}..{hi}"
            );
            met += usize::from((least - lo).abs() < 1e-6 && (most - hi).abs() < 1e-6);
        }
    }
    assert!(met >= 2, "the band is the curve's own reach: {met}");
}
