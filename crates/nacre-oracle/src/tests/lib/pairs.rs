//! Solids with edges on the curve two cylinders share, read by another kernel from the spline the
//! file holds for the curve.

use super::*;
use nacre_ops::fixtures::{CylinderPairOf, cylinder, cylinder_common, halved_bite, halved_plug};

/// **OCCT reads each as a sound solid of the volume the two cylinders share**, which is integrated
/// apart from either kernel: over the thinner's section, `∫ 4√(r_A² − y²)·√(r_B² − (y − d)²) dy`,
/// over the sine of the angle between the axes.
#[test]
fn a_solid_two_cylinders_share_matches_occt() {
    let square = CylinderPairOf::square;
    let common = |of| {
        let mut m = Model::new();
        cylinder_common(&mut m, of);
        m
    };
    let half = |of| {
        let mut m = Model::new();
        halved_plug(&mut m, of);
        m
    };
    let about_second = CylinderPairOf {
        about_second: true,
        ..square([5, 2], 1)
    };
    let leaning = CylinderPairOf {
        dir: [2, 0, 1],
        ..square([5, 2], 1)
    };
    let rows = [
        ("through", common(square([5, 2], 1)), 120.38028519044843, 3),
        ("leaning", common(leaning), 134.58925041832695, 3),
        ("part way", common(square([5, 2], 4)), 63.88372665745928, 2),
        ("equal", common(square([5, 5], 1)), 634.827_155_477_119, 2),
        (
            "touching",
            common(square([10, 5], 5)),
            1270.6644838213597,
            3,
        ),
        ("meeting", common(square([5, 5], 0)), 2000.0 / 3.0, 4),
        ("halved", half(square([5, 2], 1)), 60.19014259522421, 4),
        (
            "halved, about the second",
            half(about_second),
            60.19014259522421,
            4,
        ),
    ];
    let mut bite = Model::new();
    halved_bite(&mut bite, square([5, 2], 4));
    let rows = rows
        .into_iter()
        .chain([("part way, halved", bite, 63.88372665745928 / 2.0, 3)]);
    let mut bad = Vec::new();
    for (name, m, volume, faces) in rows {
        match occt_props_of(&m) {
            Ok(p) if approx(p.volume, volume) && p.faces == faces => {}
            other => bad.push(format!("{name}: {volume} {faces}, {other:?}")),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// **OCCT reads what another boolean leaves of such a solid at the volume we measure**, and two rods on
/// parallel axes, whose curve is two straight lines.
#[test]
fn a_second_boolean_on_two_cylinders_matches_occt() {
    use BoolKind::{Common, Cut, Fuse};
    // Base, axis, radius, height.
    type Rod = ([f64; 3], [f64; 3], f64, f64);
    type Then = (BoolKind, Rod);
    let rod = |m: &mut Model, (o, d, r, h): Rod| {
        cylinder(m, Point3::from_array(o), Vector3::from_array(d), r, h).solid
    };
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let post = ([0.0; 3], z, 1.0, 4.0);
    let beside = ([1.0, 0.0, 2.0], z, 1.0, 4.0);
    let branch = ([0.0, 0.0, 2.0], x, 0.5, 3.0);
    let through = ([-3.0, 0.0, 2.0], x, 0.5, 6.0);
    let equal = ([-3.0, 0.0, 2.0], x, 1.0, 6.0);
    let leaning = ([0.0, 0.0, 1.0], [0.6, 0.0, 0.8], 0.5, 4.0);
    let rows: [(&str, BoolKind, Rod, Option<Then>); 10] = [
        ("beside, fused", Fuse, beside, None),
        ("beside, cut", Cut, beside, None),
        (
            "beside, common",
            Common,
            ([1.0, 0.0, 2.0], z, 0.75, 4.0),
            None,
        ),
        (
            "beside, drilled",
            Fuse,
            beside,
            Some((Cut, ([0.2, -2.0, 1.0], y, 0.25, 4.0))),
        ),
        (
            "a tee, down the post",
            Fuse,
            branch,
            Some((Cut, ([0.0, 0.0, -1.0], z, 0.25, 6.0))),
        ),
        (
            "a tee, across the branch",
            Fuse,
            branch,
            Some((Cut, ([2.0, 0.0, -1.0], z, 0.25, 6.0))),
        ),
        (
            "two holes",
            Cut,
            through,
            Some((Cut, ([0.0, -2.0, 1.0], y, 0.25, 4.0))),
        ),
        (
            "a hole plugged",
            Cut,
            through,
            Some((Fuse, ([-3.0, 0.0, 2.0], x, 0.75, 6.0))),
        ),
        (
            "leaning, drilled",
            Fuse,
            leaning,
            Some((Cut, ([1.5, -2.0, 3.0], y, 0.25, 4.0))),
        ),
        (
            "equal, bitten",
            Fuse,
            equal,
            Some((Cut, ([2.0, 0.25, -1.0], z, 0.5, 6.0))),
        ),
    ];
    let mut bad = Vec::new();
    for (name, kind, other, more) in rows {
        let mut m = Model::new();
        let (a, b) = (rod(&mut m, post), rod(&mut m, other));
        let mut s = boolean_one(&mut m, kind, a, b).expect("the first");
        if let Some((kind, tool)) = more {
            let tool = rod(&mut m, tool);
            s = boolean_one(&mut m, kind, s, tool).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        }
        let ours = mass_props(&m, s).expect("props").volume;
        match occt_props_of(&m) {
            // The helper prints six digits.
            Ok(p) if (p.volume - ours).abs() <= 5e-6 * ours => {}
            other => bad.push(format!("{name}: {ours}, {other:?}")),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// **OCCT reads a drilled or bossed post at the volume we measure where a block's edge stands on the
/// line its wall touches the post along** — the block's other wall there holds the axis of the hole or
/// boss, so the line passes the two cylinders' curve. Across the curve and far from it.
#[test]
fn a_block_standing_on_a_line_it_touches_matches_occt() {
    use BoolKind::{Common, Cut, Fuse};
    let mut bad = Vec::new();
    for (body, first) in [("hole", Cut), ("boss", Fuse)] {
        for (place, z) in [("far", [3.0, 3.5]), ("across", [1.25, 2.75])] {
            for (what, kind) in [("fused", Fuse), ("cut", Cut), ("common", Common)] {
                let mut m = Model::new();
                let rod = |m: &mut Model, o: [f64; 3], d: [f64; 3], r, h| {
                    cylinder(m, Point3::from_array(o), Vector3::from_array(d), r, h).solid
                };
                let post = rod(&mut m, [0.0; 3], [0.0, 0.0, 1.0], 1.0, 4.0);
                let other = rod(&mut m, [-3.0, 0.0, 2.0], [1.0, 0.0, 0.0], 0.5, 6.0);
                let a = boolean_one(&mut m, first, post, other).expect("the first");
                let b = nacre_ops::fixtures::cuboid(&mut m, [0.25, 0.0, z[0]], [1.0, 2.0, z[1]]);
                let at = format!("{body}, {place}, {what}");
                let s = match boolean_one(&mut m, kind, a, b) {
                    Ok(s) => s,
                    Err(e) => {
                        bad.push(format!("{at}: {e:?}"));
                        continue;
                    }
                };
                let want = nacre_props::mass_props(&m, s).expect("mass").volume;
                match occt_props_of(&m) {
                    Ok(p) if approx(p.volume, want) => {}
                    other => bad.push(format!("{at}: {want}, {other:?}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
