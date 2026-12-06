//! Whether a plane and a cylinder's pieces stand apart — the separating directions, the witnesses
//! of `pieces_clear`, and a plane against a face's boundary sections.

use super::*;

/// **Three directions, and each one is the only one that answers**.
///
/// `A` stands on the `z` axis through the origin, radius `1/5`, `z ∈ [0, 2]`. `B` lies along
/// `x`, same radius — and where it is put decides which direction sees it apart. The fourth
/// row is the one that matters most: a `B` that really runs through `A` is separated by
/// **none** of the three, which is what keeps a genuine crossing refused.
#[test]
fn each_separating_direction_is_the_only_one_for_some_pair() {
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let cyl = |o: [Rat; 3], m: [Rat; 3], e: [Rat; 3]| {
        nacre_topo::CylinderDef::new(o, m, e, nacre_exact::BigRat::from(q(1, 25))).unwrap() // radius 1/5, as r²
    };
    let a = cyl([z(0); 3], [z(0), z(0), z(1)], [z(1), z(0), z(0)]);
    let fp = |span: [i128; 2]| Footprint {
        span: Some([z(span[0]), z(span[1])]),
        theta: Theta::Whole,
    };
    let (x, dirs_of) = (fp([0, 2]), |b: &nacre_topo::CylinderDef| {
        separating_dirs(&a, &fp([0, 2]), b, &fp([0, 2]))
    });
    // `B` along `x`: its origin's `y`/`z` and its own span place it.
    let along_x =
        |y: i128, zz: i128| cyl([z(0), z(y), z(zz)], [z(1), z(0), z(0)], [z(0), z(0), z(1)]);
    let cases: [(nacre_topo::CylinderDef, [i128; 2], [bool; 3]); 4] = [
        // Clear of `A`'s span along `A`'s own axis, and nothing else.
        (along_x(0, 5), [-10, 10], [true, false, false]),
        // Off the end of `B`'s own span, and nothing else.
        (along_x(0, 1), [5, 10], [false, true, false]),
        // Beside it, across both axes — only the common perpendicular sees this.
        (along_x(5, 1), [-10, 10], [false, false, true]),
        // Straight through it: no direction separates them, and none may.
        (along_x(0, 1), [-10, 10], [false, false, false]),
    ];
    for (b, span, want) in cases {
        let dirs = dirs_of(&b);
        assert_eq!(dirs.len(), 3, "skew axes offer three directions");
        let got: Vec<bool> = dirs
            .iter()
            .map(|d| separated(&a, &x, &b, &fp(span), d) == Some(true))
            .collect();
        assert_eq!(got, want.to_vec(), "b at {:?} span {span:?}", b.origin());
    }
    // Parallel axes have no third direction to offer.
    let parallel = cyl([z(1), z(0), z(0)], [z(0), z(0), z(1)], [z(1), z(0), z(0)]);
    assert_eq!(separating_dirs(&a, &x, &parallel, &x).len(), 2);
    // A line on a cylinder names one more: its own radial direction.
    let line = Footprint {
        span: None,
        theta: Theta::At([z(1), z(0), z(0)]),
    };
    assert_eq!(
        separating_dirs(&a, &line, &parallel, &x),
        vec![a.dir(), parallel.dir(), [z(1), z(0), z(0)]]
    );
}

/// **Each of [`pieces_clear`]'s three witnesses is the only one that answers for some pair**, and a
/// pair that touches has none. Hand geometry, `[separated along some direction, one piece inside the
/// other's cylinder, parallel cross-section]` per pair:
/// - apart along `x`: a short crosswise cylinder beside a tall one;
/// - inside: a crosswise `r = 5` over `x ∈ [−5, 5]` within an `r = 20` about `z` — no direction
///   parts them;
/// - cross-section: two parallel unit cylinders `3/2` apart, each the half towards `+x`, whose
///   circles cross and whose halves do not;
/// - none: the crosswise `r = 3` over `x ∈ [−4, 4]` within `r = 5`, its rim on the outer lateral —
///   the box's corners land exactly on it, and strictly inside is what the witness asks.
#[test]
fn each_witness_of_pieces_clear_is_the_only_one_for_some_pair() {
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let cyl = |o: [Rat; 3], m: [Rat; 3], e: [Rat; 3], r2: Rat| {
        nacre_topo::CylinderDef::new(o, m, e, nacre_exact::BigRat::from(r2)).unwrap()
    };
    let (zx, xz) = (
        ([z(0), z(0), z(1)], [z(1), z(0), z(0)]),
        ([z(1), z(0), z(0)], [z(0), z(0), z(1)]),
    );
    let whole = |lo: i128, hi: i128| Footprint {
        span: Some([z(lo), z(hi)]),
        theta: Theta::Whole,
    };
    let right_half = Footprint {
        span: Some([z(0), z(1)]),
        theta: Theta::Arc(crate::planes::RimArc {
            from: [z(0), z(-1), z(0)],
            to: [z(0), z(1), z(0)],
        }),
    };
    let witnesses =
        |a: &nacre_topo::CylinderDef, x: &Footprint, b: &nacre_topo::CylinderDef, y: &Footprint| {
            [
                separating_dirs(a, x, b, y)
                    .iter()
                    .any(|d| separated(a, x, b, y, d) == Some(true)),
                piece_inside(a, x, b) || piece_inside(b, y, a),
                nacre_exact::parallel_rat(&a.dir(), &b.dir())
                    && cross_sections_clear(a, x, b, y) == Some(true),
            ]
        };
    let cases = [
        (
            cyl([z(0); 3], zx.0, zx.1, z(1)),
            whole(0, 3),
            cyl([z(2), z(0), q(1, 2)], xz.0, xz.1, q(1, 25)),
            whole(0, 1),
            [true, false, false],
        ),
        (
            cyl([z(0); 3], zx.0, zx.1, z(400)),
            whole(-20, 20),
            cyl([z(-5), z(0), z(0)], xz.0, xz.1, z(25)),
            whole(0, 10),
            [false, true, false],
        ),
        (
            cyl([z(0); 3], zx.0, zx.1, z(1)),
            right_half,
            cyl([q(3, 2), z(0), z(0)], zx.0, zx.1, z(1)),
            right_half,
            [false, false, true],
        ),
        (
            cyl([z(0); 3], zx.0, zx.1, z(25)),
            whole(-5, 5),
            cyl([z(-4), z(0), z(0)], xz.0, xz.1, z(9)),
            whole(0, 8),
            [false, false, false],
        ),
    ];
    for (a, x, b, y, want) in cases {
        let got = witnesses(&a, &x, &b, &y);
        assert_eq!(got, want, "a at {:?}, b at {:?}", a.origin(), b.origin());
        assert_eq!(pieces_clear(&a, &x, &b, &y), want.contains(&true));
    }
}

/// **The third direction is the face-level twin of the surface rung.** With a whole circle
/// and no span, `separated` along the common perpendicular says exactly what
/// [`nacre_exact::cylinders_clear`] says about the infinite surfaces — so the face test does
/// not disagree with the rung that runs before it, it only knows more when a face knows more.
#[test]
fn the_common_perpendicular_degenerates_to_the_surface_rule() {
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let cyl = |o: [Rat; 3], m: [Rat; 3], e: [Rat; 3]| {
        nacre_topo::CylinderDef::new(o, m, e, nacre_exact::BigRat::from(q(1, 25))).unwrap() // radius 1/5, as r²
    };
    let a = cyl([z(0); 3], [z(0), z(0), z(1)], [z(1), z(0), z(0)]);
    let unbounded = Footprint {
        span: None,
        theta: Theta::Whole,
    };
    // Offsets either side of the radius sum `2/5`, and exactly on it.
    for (n, d) in [(1i128, 2i128), (2, 5), (1, 3), (9, 10)] {
        let b = cyl(
            [z(0), q(n, d), z(0)],
            [z(1), z(0), z(0)],
            [z(0), z(0), z(1)],
        );
        let perp = separating_dirs(&a, &unbounded, &b, &unbounded)[2];
        let face = separated(&a, &unbounded, &b, &unbounded, &perp);
        let surface = nacre_exact::cylinders_clear(
            &a.origin(),
            &a.dir(),
            a.r2(),
            &b.origin(),
            &b.dir(),
            b.r2(),
        ) == nacre_exact::Orient::Positive;
        assert_eq!(face, Some(surface), "offset {n}/{d}");
    }
}

/// **A plane against a face's boundary sections: clear of them, reaching them, or touching one.**
/// The cylinder about the `z` axis, radius 2; each plane is `z = k·y + c`, its section's height
/// running over `c ± 2k`. Against a band bounded by the circles `z = 0` and `z = 10` (or `dir =
/// (0, 0, 2)`, which leaves the planes as they are): between them the section reaches the band,
/// beyond both it is clear, across a rim it reaches it, and ending exactly at a rim — one point,
/// `c − 2k = 0` — it touches. Against the one circle `z = 0` a section beside it is clear, across it
/// reaches, and ending on it from above or below touches. A boundary section that is the plane
/// itself reaches it (a face's own slanted cap), and two circles never touch.
#[test]
fn a_plane_stands_clear_of_reaching_or_touching_a_faces_boundary() {
    use crate::planes::BoundaryStand::{Clear, Sections, Touch};
    let q = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = |v: i128| Rat::from_int(v);
    let def = |dz: i128| {
        nacre_topo::CylinderDef::new(
            [z(0); 3],
            [z(0), z(0), z(dz)],
            [z(1), z(0), z(0)],
            nacre_exact::BigRat::from(z(4)),
        )
        .unwrap()
    };
    // `z = k·y + c` is `−k·y + z − c = 0`.
    let plane = |k: Rat, c: Rat| {
        [
            z(0),
            z(0).checked_sub(k).unwrap(),
            z(1),
            z(0).checked_sub(c).unwrap(),
        ]
    };
    let circle = |h: i128| [z(0), z(0), z(1), z(-h)];
    for dz in [1, 2] {
        let band = [circle(0), circle(10)];
        let at = |k: Rat, c: Rat| boundary_stand(&def(dz), &band, &plane(k, c));
        assert_eq!(at(q(1, 4), q(5, 2)), Some(Sections), "z ∈ [2, 3]");
        assert_eq!(at(q(1, 4), z(-5)), Some(Clear), "below the band");
        assert_eq!(at(q(1, 4), z(13)), Some(Clear), "above it");
        assert_eq!(
            at(z(3), z(5)),
            Some(Sections),
            "z ∈ [−1, 11]: across both rims"
        );
        assert_eq!(
            at(q(1, 4), q(1, 2)),
            Some(Touch),
            "z ∈ [0, 1]: a rim's point"
        );
        assert_eq!(at(q(1, 4), q(19, 2)), Some(Touch), "z ∈ [9, 10]");
        assert_eq!(at(z(0), z(5)), Some(Sections), "the circle z = 5, between");
        assert_eq!(at(z(0), z(10)), Some(Sections), "the rim's own plane");
    }
    let rim = [circle(0)];
    let at = |k: Rat, c: Rat| boundary_stand(&def(1), &rim, &plane(k, c));
    assert_eq!(at(q(1, 4), z(1)), Some(Clear), "z ∈ [1/2, 3/2]");
    assert_eq!(at(q(1, 4), z(-1)), Some(Clear), "z ∈ [−3/2, −1/2]");
    assert_eq!(at(z(3), z(5)), Some(Sections), "z ∈ [−1, 11]");
    assert_eq!(at(q(1, 4), q(2, 5)), Some(Sections), "z ∈ [−1/10, 9/10]");
    assert_eq!(at(q(1, 4), q(1, 2)), Some(Touch), "z ∈ [0, 1]");
    assert_eq!(at(q(1, 4), q(-1, 2)), Some(Touch), "z ∈ [−1, 0]");
    // The circle's own plane, with no other boundary to stand between: reached by being it.
    assert_eq!(at(z(0), z(0)), Some(Sections), "the circle z = 0 itself");
}

/// **A class carries closed traces no road nests** when an oblique section stands beside a circle
/// or a section of an axis that is not parallel — and not when the axes agree, nor beside rulings,
/// nor with no section at all.
#[test]
fn a_section_beside_another_axis_carries_traces_no_road_nests() {
    let z = |v: i128| Rat::from_int(v);
    let (up, up_long, along) = ([z(0), z(0), z(1)], [z(0), z(0), z(3)], [z(1), z(0), z(0)]);
    let (sec, across, cuts) = (ClassMeet::Sections, ClassMeet::Across, ClassMeet::Cuts);
    assert!(
        carries_unnested(&[(up, &sec), (along, &across)]),
        "a section beside a circle"
    );
    assert!(
        carries_unnested(&[(up, &sec), (along, &sec)]),
        "two sections of crossing axes"
    );
    assert!(
        !carries_unnested(&[(up, &sec), (up_long, &sec)]),
        "two sections of parallel axes"
    );
    assert!(
        !carries_unnested(&[(up, &sec), (along, &cuts)]),
        "a section beside rulings"
    );
    assert!(
        !carries_unnested(&[(up, &across), (along, &across)]),
        "no section: the class is not asked"
    );
}
