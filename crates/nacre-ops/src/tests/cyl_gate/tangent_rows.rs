//! The tangent wall's row — where it is written, its witness, its sides and its refusals.

use super::*;

/// **The tangency is *stated*** — and every field of that
/// statement is asserted here, because the verdict downstream is only as good as this row.
///
/// The frozen census shape (`cylinder-wall-tangent`): a `2³` cube and a cylinder of radius
/// `0.5` whose axis stands at `x = 0.5`, so the wall `x = 0` is **exactly** `r` away. Hand
/// geometry throughout — nothing below is copied from an engine run.
///
/// Called directly rather than through the gate's ledger: a process-global read by tests
/// running in parallel attributes one fixture's rows to another, and the row builder is a pure
/// function of the setup, so the honest reading is to hand it that setup.
#[test]
fn the_tangent_wall_states_itself_exactly() {
    let mut m = Model::new();
    let cube = crate::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 2.0, 2.0]);
    let cyl = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.5, 1.0, -1.0]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        nacre_math::Vector3::from_array([0.0, -1.0, 0.0]),
        0.5,
        4.0,
    )
    .solid;
    let (setup, cyl_surfs) =
        crate::arrangement::plane_index_setup_inner(&m, cube, cyl).expect("setup");
    let surf = cyl_surfs[0];
    let def = m.world_cylinder_rat(surf).expect("a world cylinder");
    let (o, r2) = (def.origin(), def.r2());
    // The tangent class, found the gate's own way: one clearance call per class.
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let c = (0..setup.geom.len())
        .find(|&k| {
            jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                nacre_exact::point_plane_clearance(&w, &o, r2) == nacre_exact::Orient::Zero
            })
        })
        .expect("the wall x = 0 is exactly r from the axis");
    let coeffs = jd.world_rat(c).expect("checked above");
    // No other plane of either operand holds the line `x = 0, y = 1` (a plane that did would
    // have to contain `+Z` and pass through `(0, 1)`).
    let at = tangent_point(&coeffs, &def).expect("rational");
    let holders = classes_holding_the_line(&jd, c, &at, &def.dir());
    assert!(holders.is_empty(), "{holders:?}");
    let rows = tangency_rows(
        &PaidVertices::default(),
        &m,
        &setup.planes,
        &setup.plane_ix,
        setup.n_a,
        c,
        0,
        &coeffs,
        &at,
        &def,
        SolidSide::B.bit(), // the cylinder is the second operand; the wall face is the cube's
        &jd,
        &mut Vec::new(),
    );
    assert_eq!(rows.len(), 1, "one wall face, one lateral face: {rows:?}");
    let t = &rows[0];
    assert_eq!((t.wall, t.cyl), (c, 0));
    assert_eq!(
        (t.wall_solid, t.cyl_solid),
        (SolidSide::A, SolidSide::B),
        "the cube is the first operand"
    );
    let read = t.reading.as_ref().expect("the row is read");
    // The cube's material is `x > 0` and the whole cylinder stands there too.
    assert!(read.lens_in_wall_solid, "{t:?}");
    // A solid cylinder operand keeps its material inside.
    assert_eq!(t.cyl_orient, 1, "{t:?}");
    // The face `x = 0` runs from `y = 0` to `y = 2` across the tangent line `y = 1`, and its
    // corners sit at `t = 1` and `t = 3` inside the lateral's span `[0, 4]`, which runs on either
    // side of the line: both solids run through it over `[1, 3]`.
    let through: Vec<[Option<Rat>; 2]> = tangent_stretches(&[t.clone().stated().expect("read")])
        .expect("rational")
        .iter()
        .map(|s| s.span.map(|q| q.as_rat()))
        .collect();
    assert_eq!(
        through,
        vec![[Some(Rat::from_int(1)), Some(Rat::from_int(3))]],
        "{t:?}"
    );
    // Half-faces that are no two valid solids' star — the wall's material said on both sides of it —
    // make no stretch and are refused.
    let mut rows = [0, 1].map(|_| t.clone().stated().expect("read"));
    rows[1].reading.lens_in_wall_solid = false;
    assert!(
        matches!(
            tangent_stretches(&rows),
            Err(BoolError::Rejected {
                reason: RejectReason::CylinderGateUndecided,
                ..
            })
        ),
        "{rows:?}"
    );
    // The foot of the perpendicular is `(0, 1, −1)`; the span's middle carries it to `t = 2`.
    let w = read.witness.as_array();
    assert!(
        (w[0] - 0.0).abs() < 1e-12 && (w[1] - 1.0).abs() < 1e-12 && (w[2] - 1.0).abs() < 1e-12,
        "the witness sits on the contact, mid-span: {w:?}"
    );
}

/// A half cylinder over the upper half of the unit disk, `z ∈ [0, 2]` (its lateral the half turn
/// `(1, 0) → (−1, 0)`), and a box `[lo, hi] × z ∈ [−0.5, 2.5]` — the box's height covers the
/// lateral's so the axis never clears a wall face first. The gate's tangency rows, or its refusal.
fn half_cylinder_and_box(lo: [f64; 2], hi: [f64; 2]) -> Result<Vec<Tangency>, BoolError> {
    let r = Rat::from_int;
    let mut m = Model::new();
    let half = crate::Ring2d::new(
        vec![[r(1), r(0)], [r(-1), r(0)]],
        vec![
            crate::Edge2d::Arc {
                center: [r(0), r(0)].map(Into::into),
                r2: r(1).into(),
                ccw: true,
            },
            crate::Edge2d::Line,
        ],
    )
    .expect("a half disk");
    let frame = crate::SketchFrame::world(&m, nacre_exact::Axis::Z);
    let Ok(crate::OpOutput::Extrude { solid: a, .. }) = crate::apply(
        &mut m,
        &crate::Operation::Extrude {
            frame,
            profile: crate::from_paths(vec![half]).unwrap().remove(0),
            dist: 2.0,
        },
    ) else {
        panic!("the half cylinder extrudes")
    };
    let b = crate::fixtures::cuboid(&mut m, [lo[0], lo[1], -0.5], [hi[0], hi[1], 2.5]);
    crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b).map(|s| s.tangencies)
}

/// Whether the rows make a stretch of the line the verdict reads.
fn make_a_stretch(rows: &[Tangency]) -> bool {
    !tangent_stretches(rows).expect("rational").is_empty()
}

/// **A tangency row is about the lateral face, not its surface.** The half cylinder's surface
/// is tangent to three box walls; the gate writes a row only where the face is:
///
/// - `y = −1` touches the surface at `(0, −1)`, on the half the lateral does not have — no row;
/// - `y = 1` touches it at `(0, 1)`, on the lateral — one row, decided;
/// - `x = 1` touches it on the lateral's **end** ruling `(1, 0)` — a row (ends are the face's
///   edge), with nothing running through on both sides: the box's wall runs across the line, but
///   the half cylinder ends on it, its flat `y = 0` beside — an edge of the arrangement, the
///   structure's to judge.
#[test]
fn a_tangency_row_is_written_only_where_the_lateral_face_is() {
    let missing = half_cylinder_and_box([-0.5, -1.0], [0.5, 2.0]).expect("setup");
    assert!(missing.is_empty(), "{missing:?}");
    let present = half_cylinder_and_box([-0.5, 1.0], [0.5, 2.0]).expect("setup");
    assert_eq!(present.len(), 1, "{present:?}");
    assert!(make_a_stretch(&present), "{present:?}");
    let end = half_cylinder_and_box([1.0, -1.0], [2.0, 2.0]).expect("setup");
    assert_eq!(end.len(), 1, "{end:?}");
    assert!(!make_a_stretch(&end), "{end:?}");
}

/// **The same U face, read over two spans.** The block `[0, 6] × [−3, 3] × [0, 2]` with the slot
/// `y ∈ [−2, 2]`, `z ∈ [1, 3]` has a U-shaped face on `x = 0`, and a boss of radius `5/2` with
/// its axis at `(5/2, 0)` is tangent to that plane along `(0, 0)`. The face crosses the line
/// where `z ∈ [0, 1]` and nowhere above — the U's gap:
///
/// - the boss over `z ∈ [6/5, 9/5]` meets the line only in the gap, so the face touches nothing
///   on the lateral and writes no row (its corners lie on both sides of the line all the same);
/// - the boss over `z ∈ [1/2, 9/5]` meets it where the face is, `z ∈ (1/2, 1)`: one row, the line
///   through the face's interior, its witness the middle of that stretch, `z = 3/4`.
#[test]
fn a_u_face_writes_a_row_only_over_the_span_it_crosses() {
    let rows = |z0: f64, h: f64| {
        let mut m = Model::new();
        let block = crate::fixtures::cuboid(&mut m, [0.0, -3.0, 0.0], [6.0, 3.0, 2.0]);
        let slot = crate::fixtures::cuboid(&mut m, [-1.0, -2.0, 1.0], [7.0, 2.0, 3.0]);
        let a = crate::boolean(&mut m, crate::BoolKind::Cut, block, slot).expect("the slot")[0];
        let b = crate::fixtures::cylinder_with_seam(
            &mut m,
            Point3::from_array([2.5, 0.0, z0]),
            nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
            nacre_math::Vector3::from_array([0.0, -1.0, 0.0]),
            2.5,
            h,
        )
        .solid;
        crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, a, b)
            .expect("the gate passes")
            .tangencies
    };
    let in_the_gap = rows(1.2, 0.6);
    assert!(in_the_gap.is_empty(), "{in_the_gap:?}");
    let across = rows(0.5, 1.3);
    assert_eq!(across.len(), 1, "{across:?}");
    assert!(make_a_stretch(&across), "{across:?}");
    let w = across[0].reading.witness.as_array();
    assert!(
        w[0].abs() < 1e-12 && w[1].abs() < 1e-12 && (w[2] - 0.75).abs() < 1e-12,
        "the witness sits on the contact: {w:?}"
    );
}

/// **The same question from the lateral's side: a row only where the lateral face is on the
/// line.** [`crate::fixtures::windowed_boss`] has no lateral face on `x = 1, y = 0` over
/// `z ∈ [1.5, 2.5]`, and the slab's face `x = 1` is tangent to the cylinder along that line:
///
/// - the slab over `z ∈ [1.7, 2.3]` meets the line only in the window, so nothing touches the
///   lateral and the pair writes no row — though the surface is tangent there and the face's
///   angular extent and axial span both hold the line;
/// - the slab over `z ∈ [1, 3]` meets it where the face is, `z ∈ (1, 1.5) ∪ (2.5, 3)`: one row,
///   the line through the wall face's interior.
///
/// Both window widths (corners at `x = √0.91` and at `x = 4/5`) and both `seam` sides (the rims'
/// vertices at the window's angle, or opposite it; the window is an inner loop either way).
#[test]
fn a_lateral_window_writes_a_row_only_where_the_lateral_is() {
    let rows = |w: f64, seam: f64, z: [f64; 2]| {
        let mut m = Model::new();
        let boss = crate::fixtures::windowed_boss(&mut m, w, seam);
        let slab = crate::fixtures::cuboid(&mut m, [-2.0, -2.0, z[0]], [1.0, 2.0, z[1]]);
        crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, slab, boss)
            .expect("the gate passes")
            .tangencies
    };
    for w in [0.3, 0.6] {
        for seam in [1.0, -1.0] {
            let inside = rows(w, seam, [1.7, 2.3]);
            assert!(inside.is_empty(), "w {w} seam {seam}: {inside:?}");
            let longer = rows(w, seam, [1.0, 3.0]);
            assert_eq!(longer.len(), 1, "w {w} seam {seam}: {longer:?}");
            assert!(make_a_stretch(&longer), "w {w} seam {seam}: {longer:?}");
        }
    }
}

/// **A row's witness is the first piece the line runs through, over its stretches in order, else
/// the first piece it meets** ([`row_witness`]). A through piece in a later stretch outranks a
/// boundary piece in an earlier one; a stretch the face clears has no piece and is passed over; and
/// a through piece with irrational ends keeps its stretch with no middle rather than falling back
/// to a rational piece before it.
#[test]
fn the_rows_witness_is_the_first_piece_the_line_runs_through() {
    use nacre_exact::QuadVal;
    let r = |n: i128, d: i128| Rat::new(n, d).unwrap();
    let z = Rat::from_int;
    let q = |v: i128| QuadVal::from_rat(z(v));
    let (along, through) = ([true, false], [true, true]);
    let contact = |pieces: &[([QuadVal; 2], [bool; 2])]| LineContact {
        contact: pieces.iter().map(|p| p.0).collect(),
        sides: pieces.iter().map(|p| p.1).collect(),
    };
    let (first, second) = ([q(0), q(4)], [q(4), q(8)]);
    let row_witness =
        |x: &[([QuadVal; 2], LineContact)]| row_witness(x).map(|(s, m)| (format!("{s:?}"), m));
    let name = |s: [QuadVal; 2]| format!("{s:?}");
    assert_eq!(
        row_witness(&[
            (first, contact(&[([q(0), q(1)], along)])),
            (
                second,
                contact(&[([q(4), q(5)], along), ([q(6), q(7)], through)])
            ),
        ]),
        Some((name(second), Some(r(13, 2)))),
        "a through piece in a later stretch"
    );
    assert_eq!(
        row_witness(&[
            (first, contact(&[])),
            (
                second,
                contact(&[([q(4), q(5)], along), ([q(6), q(7)], along)])
            ),
        ]),
        Some((name(second), Some(r(9, 2)))),
        "nothing through, an empty stretch passed over"
    );
    let irrational = QuadVal::new(z(2), r(1, 4), z(2)).expect("2 + √2/4");
    assert_eq!(
        row_witness(&[(
            first,
            contact(&[([q(0), q(1)], along), ([q(2), irrational], through)])
        )]),
        Some((name(first), None)),
        "an irrational through piece"
    );
    assert_eq!(row_witness(&[(first, contact(&[]))]), None, "no piece");
}

/// **A wall face the footprint reader cannot spell rides its tangency row with its own refusal,
/// whichever operand it is of.** The D rod and the slab of `d_rod_on_a_slab_bitten_aslant`, against
/// the class `x = 1` and the rod's cylinder: the gate's two readers of the class are asked here
/// directly (the row builder is a pure function of the setup, as
/// [`the_tangent_wall_states_itself_exactly`] says).
///
/// - [`wall_faces_clear`] finds the rod's own flat not clear (`Ok(false)`, the class is read row by
///   row), before the slab's unread face or after it; with that face alone it raises the refusal.
/// - [`tangency_rows`] writes one row for the slab's face against the rod's lateral in either
///   order: it carries that refusal, and its stretches through the line are not read (`None`) —
///   an unread face is unknown, not innocent.
#[test]
fn an_unread_wall_face_rides_its_tangency_row() {
    let z = Rat::from_int;
    for rod_first in [true, false] {
        let mut m = Model::new();
        let (rod, slab) = crate::tests::d_rod_on_a_slab_bitten_aslant(&mut m);
        let (a, b) = if rod_first { (rod, slab) } else { (slab, rod) };
        let (setup, cyl_surfs) =
            crate::arrangement::plane_index_setup_inner(&m, a, b).expect("setup");
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        // The class `x = 1` by its name: `y = −1` is tangent to the rod's cylinder too.
        let c = (0..setup.geom.len())
            .find(|&k| {
                jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                    w[0] != z(0)
                        && w[1] == z(0)
                        && w[2] == z(0)
                        && w[0].checked_add(w[3]) == Some(z(0))
                })
            })
            .expect("the class x = 1");
        let coeffs = jd.world_rat(c).expect("checked above");
        // The rod's cylinder runs along `z`; the bore that bit the slab runs across it.
        let (ci, _, def) = cyl_surfs
            .iter()
            .enumerate()
            .find_map(|(i, &s)| {
                let d = m.world_cylinder_rat(s).ok()?;
                (d.dir()[0] == z(0) && d.dir()[1] == z(0)).then_some((i, s, d))
            })
            .expect("the rod's cylinder");
        let (rod_side, slab_side) = if rod_first {
            (SolidSide::A, SolidSide::B)
        } else {
            (SolidSide::B, SolidSide::A)
        };
        let order = if rod_first { "rod first" } else { "slab first" };
        let spans = lateral_spans(&setup.planes, &setup.plane_ix, ci);
        let class_wide = |plane_ix: &[ClassIx]| {
            wall_faces_clear(
                &PaidVertices::default(),
                &m,
                &setup.planes,
                plane_ix,
                c,
                &coeffs,
                &def.origin(),
                &def.dir(),
                def.r2(),
                &spans,
            )
        };
        let got = class_wide(&setup.plane_ix);
        assert!(matches!(got, Ok(false)), "{order}: {got:?}");
        // The slab's face with the rod's flat off the class: nothing else settles it.
        let alone: Vec<ClassIx> = (0..setup.plane_ix.len())
            .map(|i| match setup.plane_ix[i] {
                ClassIx::Plane(k) if k == c && SolidSide::of_row(i, setup.n_a) == rod_side => {
                    ClassIx::Plane(usize::MAX)
                }
                ix => ix,
            })
            .collect();
        let got = class_wide(&alone);
        assert!(
            matches!(
                got,
                Err(BoolError::Rejected {
                    reason: RejectReason::CurvedOperandBoundary,
                    at: None,
                })
            ),
            "{order}, the unread face alone: {got:?}"
        );
        let at = tangent_point(&coeffs, &def).expect("rational");
        let rows = tangency_rows(
            &PaidVertices::default(),
            &m,
            &setup.planes,
            &setup.plane_ix,
            setup.n_a,
            c,
            ci,
            &coeffs,
            &at,
            &def,
            rod_side.bit(),
            &jd,
            &mut Vec::new(),
        );
        assert_eq!(rows.len(), 1, "{order}: {rows:?}");
        let t = &rows[0];
        assert_eq!((t.wall, t.cyl), (c, ci), "{order}");
        assert_eq!(
            (t.wall_solid, t.cyl_solid),
            (slab_side, rod_side),
            "{order}"
        );
        assert!(
            matches!(
                t.reading,
                Err(BoolError::Rejected {
                    reason: RejectReason::CurvedOperandBoundary,
                    at: None,
                })
            ),
            "{order}: {t:?}"
        );
    }
}

/// **A wall face's material side is read from its facing, whatever the face states of itself.**
/// The rounded plate's corner fillet (axis `x = 40, y = −20`, `r = 5`) is tangent to the class
/// `x = 45`, whose root is the plate's own side (outward `+x`); a block's face on `x = 45` is the
/// wall. Two placements give both signs and both answers: beside the plate (the block's face looks
/// `−x`, against the root, and the lens is outside the block) and over it (`+x`, the lens inside).
/// The wall face is never the root, so a reading that dropped the facing or the root's frame sign
/// would answer the first placement wrongly.
///
/// [`tangency_rows`] is asked with three tables that differ only in the wall face's row: as built
/// (one surface with the root — [`face_facing`]'s first tier), on another surface handle (its world
/// name is the root's — the second tier), and on another handle with no world name (the judge's
/// witnesses — the third). The rows are the same in all three.
#[test]
fn a_wall_face_reads_its_material_side_from_its_facing() {
    for (lo, hi, facing, lens_in) in [
        ([45.0, -30.0, 0.0], [50.0, -10.0, 12.0], -1i8, false),
        ([35.0, -30.0, 0.0], [45.0, -10.0, 12.0], 1, true),
    ] {
        let (m, setup, c, ci, _, def) = fillet_against_block(lo, hi);
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        let coeffs = jd.world_rat(c).expect("narrow");
        let in_class: Vec<usize> = (0..setup.planes.len())
            .filter(|&i| setup.plane_ix[i] == ClassIx::Plane(c))
            .collect();
        let wall = *in_class
            .iter()
            .find(|&&i| i >= setup.n_a)
            .expect("the block's face on x = 45");
        assert_ne!(wall, in_class[0], "the wall face is not the class root");
        let root_surf = jd.planes[c].surf;
        let other = setup
            .planes
            .iter()
            .find_map(|row| match row {
                FaceRow::Plane(p) if p.surf != root_surf => Some(p.surf),
                _ => None,
            })
            .expect("another plane");
        let mut named = setup.planes.clone();
        if let FaceRow::Plane(fi) = &mut named[wall] {
            fi.surf = other;
        }
        let mut judged = named.clone();
        if let FaceRow::Plane(fi) = &mut judged[wall] {
            fi.world = Err(nacre_topo::WorldFail::Unstated);
        }
        let at = tangent_point(&coeffs, &def).expect("rational");
        let rows_of = |faces: &[FaceRow]| {
            assert_eq!(face_facing(&jd, faces, wall, c), Ok(facing), "{lo:?}");
            tangency_rows(
                &PaidVertices::default(),
                &m,
                faces,
                &setup.plane_ix,
                setup.n_a,
                c,
                ci,
                &coeffs,
                &at,
                &def,
                SolidSide::A.bit(),
                &jd,
                &mut Vec::new(),
            )
        };
        let built = rows_of(&setup.planes);
        assert!(!built.is_empty(), "{lo:?}: the block's face writes a row");
        for t in &built {
            let read = t.reading.as_ref().expect("the row is read");
            assert_eq!(read.lens_in_wall_solid, lens_in, "{lo:?}: {t:?}");
        }
        assert_eq!(
            setup.planes[wall].plane().surf,
            root_surf,
            "{lo:?}: one surface with the root"
        );
        assert!(named[wall].plane().surf != root_surf && named[wall].plane().world.is_ok());
        assert!(judged[wall].plane().surf != root_surf && judged[wall].plane().world.is_err());
        for (tier, faces) in [("named", &named), ("judged", &judged)] {
            assert_eq!(
                format!("{:?}", rows_of(faces)),
                format!("{built:?}"),
                "{lo:?}: the {tier} table"
            );
        }
    }
}

/// The rounded plate of [`a_wall_face_reads_its_material_side_from_its_facing`] against a block
/// `[lo, hi]`, and the gate's setup (the plate first): the class `x = 45` and the corner fillet's
/// cylinder, tangent to it along `x = 45, y = −20`.
fn fillet_against_block(
    lo: [f64; 3],
    hi: [f64; 3],
) -> (
    Model,
    crate::arrangement::PlaneSetup,
    usize,
    usize,
    Handle<Surface>,
    nacre_topo::CylinderRat,
) {
    let z = Rat::from_int;
    let mut m = Model::new();
    let plate = crate::tests::rounded_plate(&mut m, 1, 0);
    let block = crate::fixtures::cuboid(&mut m, lo, hi);
    let (setup, cyl_surfs) =
        crate::arrangement::plane_index_setup_inner(&m, plate, block).expect("setup");
    let (c, coeffs) = {
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        let c = (0..setup.geom.len())
            .find(|&k| {
                jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                    w[0] != z(0)
                        && w[1] == z(0)
                        && w[2] == z(0)
                        && w[0].checked_mul(z(45)).and_then(|a| a.checked_add(w[3])) == Some(z(0))
                })
            })
            .expect("the class x = 45");
        (c, jd.world_rat(c).expect("checked above"))
    };
    let (ci, surf, def) = cyl_surfs
        .iter()
        .enumerate()
        .find_map(|(i, &s)| {
            let d = m.world_cylinder_rat(s).ok()?;
            (nacre_exact::point_plane_clearance(&coeffs, &d.origin(), d.r2())
                == nacre_exact::Orient::Zero)
                .then_some((i, s, d))
        })
        .expect("the fillet is tangent to x = 45");
    (m, setup, c, ci, surf, def)
}

/// **A tangency row refuses by the first cause that stopped it, named and placed as
/// [`tangency_rows`]' reading orders them.** The block beside the rounded plate of
/// [`a_wall_face_reads_its_material_side_from_its_facing`] writes one row, read; each edit below
/// reaches a cause no row of the corpus carries (the row builder is a pure function of the setup,
/// as [`the_tangent_wall_states_itself_exactly`] says), and they are stacked from the last cause to
/// the first, so every step moves the answer to the earlier cause's name and place:
///
/// 1. the fillet's lateral row without its face — its sides of the line cannot be read:
///    `CylinderGateUndecided` at the witness. With its span off the wall face, no row: wherever in
///    the span it lies, the two do not meet;
/// 2. and the lateral's stretch `[1/p, 12 − 1/q]` (`p`, `q` coprime near `2⁶⁴`), whose middle
///    leaves `Rat`: no witness, `WitnessNotRational` with no place;
/// 3. and the wall face on another handle with no world name and a degenerate witness triangle —
///    its facing is the judge's `Degenerate`: `DegenerateWitness`;
/// 4. and the class with no world statement — no lens' side: `CylinderGateUndecided`.
///
/// Each is raised in the gate's own file, as `raise_probe` reads it — the third arrives as a
/// `Result`'s reason, raised by `or_reject` at the gate's line.
///
/// Alone: the axis direction scaled by `2⁴⁰` stops the lateral's reading for its width, placed at
/// the witness; by `2⁶⁴ + 1` it stops the reading of whether
/// the line lies on the lateral at all. And the D rod's bitten slab face, which the footprint
/// reader cannot spell, carries its own refusal under the stack's last edit.
#[test]
fn a_tangency_row_refuses_by_its_first_cause() {
    let z = Rat::from_int;
    let (m, setup, c, ci, surf, def) =
        fillet_against_block([45.0, -30.0, 0.0], [50.0, -10.0, 12.0]);
    let coeffs = Judge::new(&setup.geom, setup.standard, &setup.notes)
        .stating(&setup.points)
        .world_rat(c)
        .expect("narrow");
    let lateral = (0..setup.planes.len())
        .find(|&i| matches!(&setup.planes[i], FaceRow::Cylinder(cf) if cf.surf == surf))
        .expect("the fillet's lateral");
    let wall = (setup.n_a..setup.planes.len())
        .find(|&i| setup.plane_ix[i] == ClassIx::Plane(c))
        .expect("the block's face on x = 45");
    let other = setup
        .planes
        .iter()
        .find_map(|row| match row {
            FaceRow::Plane(p) if p.surf != setup.planes[wall].plane().surf => Some(p.surf),
            _ => None,
        })
        .expect("another plane");
    let big = (1i128 << 64) + 1;
    let scaled = |by: i128| {
        nacre_topo::CylinderRat::new(
            def.origin(),
            def.dir().map(|v| v.checked_mul(z(by)).expect("fits")),
            def.ref_dir(),
            def.r2().clone(),
        )
        .expect("a cylinder")
    };
    // The line's point is the gate's, built from the class and the cylinder as stated; the axis
    // edits below turn its direction only.
    let at = tangent_point(&coeffs, &def).expect("rational");
    // The rows of an edited setup: the first `steps` edits of the stack, and the axis `dir`.
    let rows_over = |steps: usize, dir: &nacre_topo::CylinderRat, span: Option<[Rat; 2]>| {
        let mut faces = setup.planes.clone();
        // The lateral's statement is `dir` in the row as in the class: its corners are read in
        // the row's own.
        if let FaceRow::Cylinder(cf) = &mut faces[lateral] {
            cf.stated = Some(dir.clone());
            cf.def = Some(dir.clone());
        }
        let mut geom = setup.geom.clone();
        if steps >= 1
            && let FaceRow::Cylinder(cf) = &mut faces[lateral]
        {
            cf.face = None;
            cf.stretch = span.or(cf.stretch);
        }
        if steps >= 2
            && let FaceRow::Cylinder(cf) = &mut faces[lateral]
        {
            let q = big + 2;
            cf.stretch = Some([
                Rat::new(1, big).expect("a ratio"),
                Rat::new(12 * q - 1, q).expect("a ratio"),
            ]);
        }
        if steps >= 3
            && let FaceRow::Plane(fi) = &mut faces[wall]
        {
            fi.surf = other;
            fi.world = Err(nacre_topo::WorldFail::Unstated);
            let a = fi.tri_pt3[0].clone();
            fi.tri_pt3 = [a.clone(), a.clone(), a];
        }
        if steps >= 4 {
            geom[c].world = Err(nacre_topo::WorldFail::Unstated);
        }
        let jd = Judge::new(&geom, setup.standard, &setup.notes);
        tangency_rows(
            &PaidVertices::default(),
            &m,
            &faces,
            &setup.plane_ix,
            setup.n_a,
            c,
            ci,
            &coeffs,
            &at,
            dir,
            SolidSide::A.bit(),
            &jd,
            &mut Vec::new(),
        )
        .into_iter()
        .map(|t| t.reading.map(|r| r.witness))
        .collect::<Vec<_>>()
    };
    let rows = |steps, dir: &_| rows_over(steps, dir, None);
    let witness = Point3::from_array([45.0, -20.0, 6.0]);
    let refused = |reason, at: Option<Point3>| {
        vec![Err(BoolError::Rejected {
            reason,
            at: at.map(crate::RejectWhere::Point),
        })]
    };
    use RejectReason::{
        CylinderGateUndecided as Undecided, DegenerateWitness, WitnessNotRational as Width,
    };
    assert_eq!(rows(0, &def), vec![Ok(witness)], "as built");
    assert_eq!(
        rows_over(1, &def, Some([z(12), z(20)])),
        vec![],
        "an unread lateral whose whole span the wall face does not reach"
    );
    use crate::error::raise_probe::RAISED;
    for (steps, reason, place) in [
        (1, Undecided, Some(witness)),
        (2, Width, None),
        (3, DegenerateWitness, None),
        (4, Undecided, None),
    ] {
        let r0 = RAISED.len();
        assert_eq!(
            rows(steps, &def),
            refused(reason, place),
            "the first {steps} edits"
        );
        let files: Vec<&str> = RAISED
            .mine_since(r0)
            .into_iter()
            .filter(|&(r, _)| r == reason)
            .map(|(_, f)| f)
            .collect();
        assert!(
            !files.is_empty() && files.iter().all(|f| f.ends_with("planes/cyl_gate.rs")),
            "the first {steps} edits: {reason:?} raised at {files:?}"
        );
    }
    assert_eq!(
        rows(0, &scaled(1 << 40)),
        vec![Ok(witness)],
        "the lateral's corners are the model's"
    );
    assert_eq!(
        rows(0, &scaled(big)),
        refused(Width, None),
        "the line on the lateral"
    );

    let mut m = Model::new();
    let (rod, slab) = crate::tests::d_rod_on_a_slab_bitten_aslant(&mut m);
    let (setup, c, ci, _, def) = rod_against(&m, rod, slab);
    let coeffs = Judge::new(&setup.geom, setup.standard, &setup.notes)
        .stating(&setup.points)
        .world_rat(c)
        .expect("narrow");
    let at = tangent_point(&coeffs, &def).expect("rational");
    let mut geom = setup.geom.clone();
    geom[c].world = Err(nacre_topo::WorldFail::Unstated);
    let jd = Judge::new(&geom, setup.standard, &setup.notes);
    let got: Vec<_> = tangency_rows(
        &PaidVertices::default(),
        &m,
        &setup.planes,
        &setup.plane_ix,
        setup.n_a,
        c,
        ci,
        &coeffs,
        &at,
        &def,
        SolidSide::A.bit(),
        &jd,
        &mut Vec::new(),
    )
    .into_iter()
    .map(|t| t.reading.map(|r| r.witness))
    .collect();
    assert_eq!(
        got,
        refused(RejectReason::CurvedOperandBoundary, None),
        "the unread face first"
    );
}

/// **A tangent partner's record gathers its rows' halves of the line, joined, and refuses a join it
/// cannot order.** The block standing on `y ∈ [−20, −10]` beside the rounded plate puts a face on
/// `y = −20`, through the fillet's axis, which cuts the cylinder and holds the tangent line of
/// `x = 45`: the gate records that pair ([`SharedRuling`]). [`shared_rulings`] is asked with the
/// two records the gate keeps for it — the secant `y = −20` and the tangent `x = 45` holding the
/// line with it, checked against the gate's own record — and with the rows edited:
///
/// - two rows, one per lateral as two faces on the line would write, with `+τ` halves `[0, 1]`
///   and `[1, 2]`: one piece `[0, 2]`;
/// - `[1/p, 1]` and `[1/(p + 2), 2]` (`p` near `2⁶⁴`), whose ends `Rat` cannot subtract: `None`,
///   not an empty half, which would read as no face on that side.
#[test]
fn a_shared_line_gathers_its_rows_halves() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let plate = crate::tests::rounded_plate(&mut m, 1, 0);
    let block = crate::fixtures::cuboid(&mut m, [45.0, -20.0, 0.0], [50.0, -10.0, 12.0]);
    let setup = crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, plate, block)
        .expect("the gate passes it");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let t = (0..setup.geom.len())
        .find(|&k| {
            jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                w[0] != z(0)
                    && w[1] == z(0)
                    && w[2] == z(0)
                    && w[0].checked_mul(z(45)).and_then(|a| a.checked_add(w[3])) == Some(z(0))
            })
        })
        .expect("the class x = 45");
    let coeffs = jd.world_rat(t).expect("checked above");
    let ci = (0..setup.cyls.len())
        .find(|&i| {
            let d = &setup.cyls[i].def;
            nacre_exact::point_plane_clearance(&coeffs, &d.origin(), d.r2())
                == nacre_exact::Orient::Zero
        })
        .expect("the fillet is tangent to x = 45");
    let at = tangent_point(&coeffs, &setup.cyls[ci].def).expect("rational");
    let holders = classes_holding_the_line(&jd, t, &at, &setup.cyls[ci].def.dir());
    assert_eq!(holders.len(), 1, "y = −20 holds the line: {holders:?}");
    let meets: Vec<Vec<ClassMeet>> = (0..setup.cyls.len())
        .map(|i| {
            (0..setup.geom.len())
                .map(|k| match k {
                    _ if i != ci => ClassMeet::Across,
                    _ if k == holders[0] => ClassMeet::Cuts,
                    _ if k == t => ClassMeet::Tangent {
                        holders: holders.clone(),
                        at,
                    },
                    _ => ClassMeet::Across,
                })
                .collect()
        })
        .collect();
    let records = |rows: &[Tangency]| {
        shared_rulings(
            &setup.planes,
            &setup.plane_ix,
            &jd,
            &setup.cyls,
            &meets,
            rows,
        )
        .map(|out| {
            out.into_iter()
                .filter(|(i, _)| *i == ci)
                .map(|(_, sr)| sr)
                .collect::<Vec<_>>()
        })
    };
    let built = records(&setup.tangencies).expect("rational");
    assert_eq!(built.len(), 1, "{built:?}");
    assert_eq!(
        format!("{built:?}"),
        format!("{:?}", setup.cyls[ci].shared),
        "the gate's own record"
    );
    let row = setup
        .tangencies
        .iter()
        .find(|row| row.wall == t && row.cyl == ci)
        .expect("the block's row");
    let q = |v: Rat| nacre_exact::QuadVal::from_rat(v);
    let two_rows = |a: [Rat; 2], b: [Rat; 2]| {
        let mut rows = vec![row.clone(), row.clone()];
        rows[0].reading.wall[0] = vec![a.map(q)];
        rows[1].reading.wall[0] = vec![b.map(q)];
        records(&rows)
    };
    let joined = two_rows([z(0), z(1)], [z(1), z(2)]).expect("rational");
    let halves = joined[0]
        .tangent_halves
        .as_ref()
        .expect("a tangent partner");
    let rat = |side: &[[nacre_exact::QuadVal; 2]]| -> Vec<[Rat; 2]> {
        side.iter()
            .map(|piece| piece.map(|v| v.as_rat().expect("a rational end")))
            .collect()
    };
    assert_eq!(halves.len(), 1, "one wall solid: {halves:?}");
    assert_eq!(rat(&halves[0][0]), vec![[z(0), z(2)]]);
    // Rows of two wall solids are gathered apart — `A` on the `+τ` side, `B` on the `−τ` side
    // stay two solids' halves, where their union would read one face on both sides.
    let mut rows = vec![row.clone(), row.clone()];
    rows[0].wall_solid = SolidSide::A;
    rows[0].cyl_solid = SolidSide::B;
    rows[1].wall_solid = SolidSide::B;
    rows[1].cyl_solid = SolidSide::A;
    rows[0].reading.wall = [vec![[z(0), z(2)].map(q)], vec![]];
    rows[1].reading.wall = [vec![], vec![[z(0), z(2)].map(q)]];
    let apart = records(&rows).expect("rational");
    let halves = apart[0].tangent_halves.as_ref().expect("a tangent partner");
    assert_eq!(halves.len(), 2, "two wall solids: {halves:?}");
    assert_eq!(rat(&halves[0][0]), vec![[z(0), z(2)]], "A, +τ");
    assert!(halves[0][1].is_empty(), "A, −τ");
    assert!(halves[1][0].is_empty(), "B, +τ");
    assert_eq!(rat(&halves[1][1]), vec![[z(0), z(2)]], "B, −τ");
    let p = (1i128 << 64) + 1;
    assert!(
        two_rows(
            [Rat::new(1, p).expect("a ratio"), z(1)],
            [Rat::new(1, p + 2).expect("a ratio"), z(2)]
        )
        .is_none()
    );
}

/// **A tangent wall whose line's point leaves `Rat` is refused by the gate, by width, with no
/// place.** The class `x = 45` beside the rounded plate is tangent to the fillet (the gate passes
/// the pair as built: [`a_shared_line_gathers_its_rows_halves`]); its world name scaled by `2⁶⁴`
/// is the same plane, but the point's `n·n` leaves `i128` ([`tangent_point`]). [`class_meet`]
/// builds that point once for the pair, so the gate raises `WitnessNotRational` there — the
/// readers after it ([`shared_rulings`], [`tangency_rows`]) are handed a point and have no width
/// of their own to refuse it by.
#[test]
fn a_tangent_point_leaving_rat_is_refused_by_the_gate() {
    let z = Rat::from_int;
    let mut m = Model::new();
    let plate = crate::tests::rounded_plate(&mut m, 1, 0);
    let block = crate::fixtures::cuboid(&mut m, [45.0, -20.0, 0.0], [50.0, -10.0, 12.0]);
    let (setup, cyl_surfs) =
        crate::arrangement::plane_index_setup_inner(&m, plate, block).expect("setup");
    let gate = |geom: &[WorkingPlane]| {
        let jd = Judge::new(geom, setup.standard, &setup.notes);
        cylinder_gate(
            &m,
            &cyl_surfs,
            &setup.planes,
            &setup.plane_ix,
            setup.n_a,
            &jd,
            &PaidVertices::default(),
        )
        .map(|_| ())
    };
    assert_eq!(gate(&setup.geom), Ok(()), "as built");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let t = (0..setup.geom.len())
        .find(|&k| {
            jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                w[0] != z(0)
                    && w[1] == z(0)
                    && w[2] == z(0)
                    && w[0].checked_mul(z(45)).and_then(|a| a.checked_add(w[3])) == Some(z(0))
            })
        })
        .expect("the class x = 45");
    let scaled = jd
        .world_rat(t)
        .expect("checked above")
        .map(|v| v.checked_mul(z(1 << 64)).expect("fits"));
    let def = cyl_surfs
        .iter()
        .filter_map(|&s| m.world_cylinder_rat(s).ok())
        .find(|d| {
            nacre_exact::point_plane_clearance(&scaled, &d.origin(), d.r2())
                == nacre_exact::Orient::Zero
        })
        .expect("the scaled name is the same tangent plane");
    assert_eq!(tangent_point(&scaled, &def), None, "its point leaves Rat");
    let mut geom = setup.geom.clone();
    let world = geom[t].world.as_mut().expect("stated");
    world.name = nacre_exact::PlaneName::Narrow(scaled);
    assert_eq!(
        gate(&geom),
        Err(BoolError::Rejected {
            reason: RejectReason::WitnessNotRational,
            at: None,
        })
    );
}

/// **A lateral's sides of a ruling stop for width where a value leaves `Rat`.** The cylinder of
/// [`the_tangent_wall_states_itself_exactly`] stands at `x = 1/2`; a foot at `x = (2¹²⁷ − 1)/3`
/// cannot be taken off the axis.
#[test]
fn a_lateral_read_stops_for_its_width() {
    let mut m = Model::new();
    let cyl = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.5, 1.0, -1.0]),
        nacre_math::Vector3::from_array([0.0, 0.0, 1.0]),
        nacre_math::Vector3::from_array([0.0, -1.0, 0.0]),
        0.5,
        4.0,
    );
    let lateral = cyl.lateral;
    let def = m
        .world_cylinder_rat(m.face(lateral).surface)
        .expect("a world cylinder");
    let z = Rat::from_int;
    let foot = [Rat::new(i128::MAX, 3).expect("a value"), z(1), z(0)];
    assert_eq!(
        lateral_sides_on_ruling(&m, m.face(lateral), &def, &def, &foot).err(),
        Some(RejectReason::WitnessNotRational)
    );
}

/// **A wall face that could not be read refuses by its own row, and only by it.** The split bitten
/// slab's two faces on `x = 1`: the lower runs through the rod's line and reads; the upper carries
/// the bite, stands above the lateral, and cannot be read. A row reads its own two faces, so the
/// lower face's row is stated and the upper's carries the face's own footprint refusal — which
/// refuses the boolean: what the rows of a line make together is read only when all of them are.
#[test]
fn a_wall_face_that_could_not_be_read_refuses_by_its_own_row() {
    let mut m = Model::new();
    let (rod, slab) = crate::tests::d_rod_on_a_split_slab_bitten_aslant(&mut m);
    let (setup, c, ci, _, def) = rod_against(&m, rod, slab);
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let coeffs = jd.world_rat(c).expect("narrow");
    let spans = lateral_spans(&setup.planes, &setup.plane_ix, ci);
    let reads: Vec<_> = (setup.n_a..setup.planes.len())
        .filter(|&i| setup.plane_ix[i] == ClassIx::Plane(c))
        .map(|i| {
            let face = m.face(setup.planes[i].plane().face.expect("a face"));
            face_clears_footprint(
                &PaidVertices::default(),
                &m,
                face,
                &coeffs,
                &def.origin(),
                &def.dir(),
                def.r2(),
                &spans,
            )
        })
        .collect();
    let unread = BoolError::Rejected {
        reason: RejectReason::CurvedOperandBoundary,
        at: None,
    };
    assert_eq!(reads.len(), 2, "{reads:?}");
    assert!(
        reads.contains(&Ok(false)) && reads.contains(&Err(unread)),
        "{reads:?}"
    );
    let at = tangent_point(&coeffs, &def).expect("rational");
    let rows = tangency_rows(
        &PaidVertices::default(),
        &m,
        &setup.planes,
        &setup.plane_ix,
        setup.n_a,
        c,
        ci,
        &coeffs,
        &at,
        &def,
        SolidSide::A.bit(),
        &jd,
        &mut Vec::new(),
    );
    assert_eq!(rows.len(), 2, "one row per slab face: {rows:?}");
    let refusals: Vec<_> = rows.iter().map(|t| t.reading.as_ref().err()).collect();
    assert!(
        refusals.contains(&None) && refusals.contains(&Some(&unread)),
        "{refusals:?}"
    );
    assert_eq!(
        crate::arrangement::plane_index_setup::<nacre_exact::Rat>(&m, rod, slab).err(),
        Some(unread)
    );
}
