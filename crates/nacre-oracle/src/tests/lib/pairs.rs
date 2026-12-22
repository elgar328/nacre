//! Solids with edges on the curve two cylinders share, read by another kernel from the spline the
//! file holds for the curve.

use super::*;
use nacre_ops::fixtures::{CylinderPairOf, cylinder_common, halved_bite, halved_plug};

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
