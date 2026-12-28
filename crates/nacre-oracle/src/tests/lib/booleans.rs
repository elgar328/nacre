//! Booleans against OCCT: coplanar contact, shared planes, tunnels, one cylinder under two solids.

use super::*;

/// Two overlapping unit boxes A = [0,1]³, B = [0.5,1.5]³ (overlap [0.5,1]³ =
/// 0.125). Hand-computable boolean volumes: union 1.875, difference A−B
/// 0.875, intersection 0.125 — so they calibrate the OCCT boolean harness
/// end to end (helper commands + single-solid export + parse).
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn boolean_volumes_match_occt() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0, 1.0, 1.0]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, a, b).unwrap();
    let cut = occt_boolean_of(&m, OcctBool::Cut, a, b).unwrap();
    let common = occt_boolean_of(&m, OcctBool::Common, a, b).unwrap();
    assert!(approx(fuse.volume, 1.875), "fuse {}", fuse.volume);
    assert!(approx(cut.volume, 0.875), "cut {}", cut.volume);
    assert!(approx(common.volume, 0.125), "common {}", common.volume);
}

/// A top-flush tool punching clean through the base — the pocket becomes a bore. Cut leaves
/// 1 − 0.5·0.5·1 = 0.75, and Fuse keeps the stub that pokes out below for 1.125.
///
/// **Area is the point.** The claim being checked is topological — that the exit face came out
/// annular so the bore's walls have something to close against — and volume cannot see that.
/// Cut: 0.75 + 0.75 + 4 + 2.0 (bore walls) = 7.5, against 6.0 for the untouched cube. Fuse:
/// 1.0 + 0.75 + 4 + 1.0 + 0.25 = 7.0.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn punch_through_bore_matches_occt() {
    let mut m = Model::new();
    let base = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let through = nacre_ops::fixtures::cuboid(&mut m, [0.25, 0.25, -0.5], [0.75, 0.75, 1.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, base, through).unwrap();
    assert!(approx(cut.volume, 0.75), "bore cut volume {}", cut.volume);
    assert!(approx(cut.area, 7.5), "bore cut area {}", cut.area);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, base, through).unwrap();
    assert!(
        approx(fuse.volume, 1.125),
        "stub fuse volume {}",
        fuse.volume
    );
    assert!(approx(fuse.area, 7.0), "stub fuse area {}", fuse.area);
}

/// The Cut twin of the corner-overhang boss: base [0,1]³ and a boss [0.5,1.5]²×[1,2] seated on
/// z=1 with an overhanging footprint. The boss lies entirely above the shared plane, so the cut
/// removes nothing and the base survives whole — volume 1.0. The interesting claim is "nothing
/// was removed", which is exactly the kind of answer worth hearing from a second kernel.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn cut_by_a_corner_overhanging_boss_matches_occt() {
    let mut m = Model::new();
    let base = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let corner = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 1.0], [1.5, 1.5, 2.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, base, corner).unwrap();
    assert!(approx(cut.volume, 1.0), "seated-boss cut {}", cut.volume);
}

/// A coplanar contact on a **cavitied** operand: a hollow box ([0,3]³ minus a [1,2]³ void, volume
/// 26) with a top-flush boss on z=3 ([0.5,0.75]²×[3,4], volume 0.0625). The union keeps the void ⇒
/// 26.0625. This is the independent check that every shell is carried: emitting outer-shell faces
/// only would lose the void, and the fuse would then read 27.0625 — the un-hollowed cube plus the
/// boss — with a clean `validate`, since what remains would still be a closed shell. Hand
/// arithmetic and nacre agreeing would prove nothing there; OCCT is a second kernel.
/// (`hollow_solid_step_volume_matches_occt` already pins that a void survives the STEP round trip,
/// so a failure here is about the boolean, not the transport.)
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn coplanar_boss_on_a_hollow_part_matches_occt() {
    let mut m = Model::new();
    let big = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [3.0; 3]);
    let inner = nacre_ops::fixtures::cuboid(&mut m, [1.0; 3], [2.0; 3]);
    let hollow = boolean_one(&mut m, BoolKind::Cut, big, inner).unwrap();
    let boss = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 3.0], [0.75, 0.75, 4.0]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, hollow, boss).unwrap();
    assert!(
        approx(fuse.volume, 26.0625),
        "hollow + coplanar boss fuse {}",
        fuse.volume
    );
}

/// A sever that leaves a surviving cavity, cross-checked against OCCT. A hollow box ([0,3]³
/// minus a [0.5,1.5]×[0.5,2.5]×[0.5,2.5] void, material 23) cut by a slab at x∈[2,2.2] severs
/// into two pieces (total material 21.2), the x<2 piece keeping the void. nacre assigns the
/// void by containment (`point_in_component`); OCCT is the second kernel confirming the total.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn severed_hollow_box_matches_occt() {
    let mut m = Model::new();
    let big = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [3.0; 3]);
    let inner = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.5], [1.5, 2.5, 2.5]);
    let hollow = boolean_one(&mut m, BoolKind::Cut, big, inner).unwrap();
    let slab = nacre_ops::fixtures::cuboid(&mut m, [2.0, -1.0, -1.0], [2.2, 4.0, 4.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, hollow, slab).unwrap();
    assert!(
        approx(cut.volume, 21.2),
        "severed hollow box {}",
        cut.volume
    );
}

/// same_ground union: A = [0,1]³ and B = [0.5,1.5]²×[0,1] overlap in volume and share the
/// z=0 / z=1 planes with overlapping footprints. The union is an L-footprint prism: area
/// (1 + 1 − 0.25) × height 1 = 1.75. OCCT confirms it independently — the oracle for nacre's
/// general 2D coplanar merge (the driver's union-cell reconstruct + interpenetrating-wall clip).
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn same_ground_union_matches_occt() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.0], [1.5, 1.5, 1.0]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, a, b).unwrap();
    assert!(
        approx(fuse.volume, 1.75),
        "same_ground fuse {}",
        fuse.volume
    );
}

/// Cut/Common of the same_ground config (A=[0,1]³, B=[0.5,1.5]²×[0,1]). A−B removes the
/// overlap column [0.5,1]²×[0,1] ⇒ L-prism 0.75; A∩B is that overlap box ⇒ 0.25. OCCT confirms
/// both independently — the oracle for nacre's same_ground MinusQ/InterQ caps + wall clip.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn same_ground_cut_common_matches_occt() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.0], [1.5, 1.5, 1.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, a, b).unwrap();
    let common = occt_boolean_of(&m, OcctBool::Common, a, b).unwrap();
    assert!(approx(cut.volume, 0.75), "same_ground cut {}", cut.volume);
    assert!(
        approx(common.volume, 0.25),
        "same_ground common {}",
        common.volume
    );
}

/// Single-shared-plane Fuse: A=[0,1]³ and B=[0.5,1.5]²×[0,2] share only z=0 with overlapping
/// footprints; B is taller and pokes through A's top. The union is a stepped prism: z0–1 footprint
/// 1.75 + z1–2 tower 1.0 = 2.75. OCCT confirms it independently — the oracle for nacre's mixed
/// coplanar-cap + transversal-exit route.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn single_shared_plane_fuse_matches_occt() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.0], [1.5, 1.5, 2.0]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, a, b).unwrap();
    assert!(
        approx(fuse.volume, 2.75),
        "single-shared fuse {}",
        fuse.volume
    );
}

/// Single-shared-plane Cut/Common (same config as the Fuse oracle above). b's tower above z=1 is
/// irrelevant to A−B and A∩B, so A−B = L-prism 0.75, A∩B = the overlap box 0.25 (same as
/// same_ground). OCCT confirms both independently — the oracle for nacre's tower-drop.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn single_shared_plane_cut_common_matches_occt() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5, 0.5, 0.0], [1.5, 1.5, 2.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, a, b).unwrap();
    let common = occt_boolean_of(&m, OcctBool::Common, a, b).unwrap();
    assert!(approx(cut.volume, 0.75), "single-shared cut {}", cut.volume);
    assert!(
        approx(common.volume, 0.25),
        "single-shared common {}",
        common.volume
    );
}

/// Spanning-slab single-shared variant: base=[0,1]³, slab=[-0.5,1.5]×[0.4,0.6]×[0.5,1] shares the
/// base top (z=1, same-normal) and overhangs two opposite x edges (four crossings). OCCT confirms
/// all three: Fuse 1.1, Cut 0.9, Common 0.1 — the oracle for the broader single-shared route.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn slab_overhang_matches_occt() {
    let mut m = Model::new();
    let base = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let slab = nacre_ops::fixtures::cuboid(&mut m, [-0.5, 0.4, 0.5], [1.5, 0.6, 1.0]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, base, slab).unwrap();
    let cut = occt_boolean_of(&m, OcctBool::Cut, base, slab).unwrap();
    let common = occt_boolean_of(&m, OcctBool::Common, base, slab).unwrap();
    assert!(approx(fuse.volume, 1.1), "slab fuse {}", fuse.volume);
    assert!(approx(cut.volume, 0.9), "slab cut {}", cut.volume);
    assert!(approx(common.volume, 0.1), "slab common {}", common.volume);
}

/// A flush-edge pocket: the cutter sits flush on two adjacent base faces (top z=1 and
/// front y=0), so its walls are coplanar with the part's walls along the shared boundary edge.
/// OCCT confirms base − cutter = 0.92 independently.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn flush_edge_pocket_cut_matches_occt() {
    let mut m = Model::new();
    let base = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let cutter = nacre_ops::fixtures::cuboid(&mut m, [0.3, 0.0, 0.5], [0.7, 0.4, 1.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, base, cutter).unwrap();
    assert!(approx(cut.volume, 0.92), "flush cut {}", cut.volume);
}

/// A through-tunnel Cut: a cutter spanning the bar's full height (top and bottom both flush)
/// makes two parallel coplanar contacts, cut into a tunnel.
/// OCCT confirms bar − tunnel = 0.84 independently.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn through_tunnel_cut_matches_occt() {
    let mut m = Model::new();
    let bar = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let cutter = nacre_ops::fixtures::cuboid(&mut m, [0.3, 0.3, 0.0], [0.7, 0.7, 1.0]);
    let cut = occt_boolean_of(&m, OcctBool::Cut, bar, cutter).unwrap();
    assert!(approx(cut.volume, 0.84), "tunnel cut {}", cut.volume);
}

/// Disjoint boxes fuse to a compound whose total volume is the sum — a sanity
/// check that the harness handles a non-overlapping (compound) result.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn disjoint_fuse_sums_volumes() {
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0, 1.0, 1.0]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [2.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
    let fuse = occt_boolean_of(&m, OcctBool::Fuse, a, b).unwrap();
    assert!(approx(fuse.volume, 2.0), "disjoint fuse {}", fuse.volume);
}

/// A severing `Cut` returns two nacre solids; OCCT returns a COMPOUND of two solids for the
/// same inputs. Their aggregate volume and area agree — nacre's multi-solid output
/// matches OCCT. The bar threads the cube and out both ends, leaving two 1×1×1 stubs.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn sever_cut_matches_occt_compound() {
    let mut m = Model::new();
    let cube = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [3.0; 3]);
    let bar = nacre_ops::fixtures::cuboid(&mut m, [1.0, 1.0, -1.0], [2.0, 2.0, 4.0]);
    // OCCT ground truth from the inputs, before nacre supersedes them.
    let occt = occt_boolean_of(&m, OcctBool::Cut, bar, cube).unwrap();
    let solids = boolean(&mut m, BoolKind::Cut, bar, cube).unwrap();
    assert_eq!(solids.len(), 2, "nacre severs into two solids");
    let vol: f64 = solids
        .iter()
        .map(|&s| mass_props(&m, s).unwrap().volume)
        .sum();
    let area: f64 = solids
        .iter()
        .map(|&s| mass_props(&m, s).unwrap().area)
        .sum();
    assert!(
        approx(vol, occt.volume),
        "volume {vol} vs occt {}",
        occt.volume
    );
    assert!(approx(area, occt.area), "area {area} vs occt {}", occt.area);
}

/// A `Transform`-translated solid composes correctly into a boolean: translate a cube by a
/// rational offset, then `Cut` an overlapping cube from it. The moved geometry's boolean matches OCCT on the same inputs —
/// so the geometry-rewrite produced a boolean-valid solid, not just a
/// volume-invariant one.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn translated_solid_cut_matches_occt() {
    use nacre_exact::{Isometry, Rat};
    use nacre_ops::{BoolKind, Operation, apply, boolean};
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    // Translate A by [3/10, 2/5, 1/2] ⇒ A' = [0.3,1.3]×[0.4,1.4]×[0.5,1.5].
    let iso = Isometry::translation([
        Rat::new(3, 10).unwrap(),
        Rat::new(2, 5).unwrap(),
        Rat::new(1, 2).unwrap(),
    ]);
    let out = apply(
        &mut m,
        &Operation::Transform {
            solid: a,
            isometry: iso,
        },
    )
    .unwrap();
    let nacre_ops::OpOutput::Transform { solid: a2 } = out else {
        panic!("expected Transform output");
    };
    // B overlaps A' at a corner.
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.8; 3], [1.8; 3]);
    // OCCT ground truth on the moved inputs, before nacre supersedes them.
    let occt = occt_boolean_of(&m, OcctBool::Cut, a2, b).unwrap();
    let solids = boolean(&mut m, BoolKind::Cut, a2, b).unwrap();
    let vol: f64 = solids
        .iter()
        .map(|&s| mass_props(&m, s).unwrap().volume)
        .sum();
    let area: f64 = solids
        .iter()
        .map(|&s| mass_props(&m, s).unwrap().area)
        .sum();
    assert!(
        approx(vol, occt.volume),
        "volume {vol} vs occt {}",
        occt.volume
    );
    assert!(approx(area, occt.area), "area {area} vs occt {}", occt.area);
}

/// A `Transform`-rotated solid is a well-formed b-rep:
/// rotate a cuboid 30° about Z through a rational axis point, then export just
/// that solid and ask OCCT for its volume/area. A rigid rotation leaves both
/// invariant, so OCCT must agree with nacre's `mass_props` — proving the
/// rotation rewrite produced a valid solid, not merely a volume-preserving
/// vertex shuffle. The same check on a rotated `Cut` result exercises the
/// rotation of arrangement-named vertices. Single-solid export (`to_step_solids` of one)
/// avoids summing the superseded input still resident in the arena.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn rotated_solid_props_match_occt() {
    use nacre_exact::{Angle, Axis, Isometry, Rat, Rotation};
    use nacre_ops::{Operation, apply};
    let rot30 = Isometry::rotation(Rotation {
        axis: Axis::Z,
        pivot: [Rat::from_int(1), Rat::from_int(1), Rat::from_int(0)],
        angle: Angle::from_deg(Rat::from_int(30)).unwrap(),
    });

    // (a) rotate a plain cuboid.
    let mut m = Model::new();
    let c = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [2.0, 3.0, 4.0]);
    let out = apply(
        &mut m,
        &Operation::Transform {
            solid: c,
            isometry: rot30,
        },
    )
    .unwrap();
    let nacre_ops::OpOutput::Transform { solid: c2 } = out else {
        panic!("expected Transform output");
    };
    let occt = occt_props(&nacre_step::to_step_solids(&m, &[c2], crate::STAMP).unwrap()).unwrap();
    let nacre = mass_props(&m, c2).unwrap();
    assert!(
        approx(nacre.volume, occt.volume),
        "volume {} vs occt {}",
        nacre.volume,
        occt.volume
    );
    assert!(
        approx(nacre.area, occt.area),
        "area {} vs occt {}",
        nacre.area,
        occt.area
    );

    // (b) rotate a Cut result.
    let mut m = Model::new();
    let a = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [1.0; 3]);
    let b = nacre_ops::fixtures::cuboid(&mut m, [0.5; 3], [1.5; 3]);
    let cut = boolean_one(&mut m, BoolKind::Cut, a, b).unwrap();
    let out = apply(
        &mut m,
        &Operation::Transform {
            solid: cut,
            isometry: rot30,
        },
    )
    .unwrap();
    let nacre_ops::OpOutput::Transform { solid: cut2 } = out else {
        panic!("expected Transform output");
    };
    let occt = occt_props(&nacre_step::to_step_solids(&m, &[cut2], crate::STAMP).unwrap()).unwrap();
    let nacre = mass_props(&m, cut2).unwrap();
    assert!(
        approx(nacre.volume, occt.volume),
        "cut volume {} vs occt {}",
        nacre.volume,
        occt.volume
    );
    assert!(
        approx(nacre.area, occt.area),
        "cut area {} vs occt {}",
        nacre.area,
        occt.area
    );
}

/// Fuse two solids, and compare with OCCT run on the same inputs first (`boolean` supersedes
/// them): the volume and the area, summed over every body either kernel returns.
fn fuse_matches_occt(m: &mut Model, a: Handle<Solid>, b: Handle<Solid>, bodies: usize) {
    let occt = occt_boolean_of(m, OcctBool::Fuse, a, b).unwrap();
    let solids = boolean(m, BoolKind::Fuse, a, b).unwrap();
    assert_eq!(solids.len(), bodies, "nacre's bodies");
    let vol: f64 = solids
        .iter()
        .map(|&s| mass_props(m, s).unwrap().volume)
        .sum();
    let area: f64 = solids.iter().map(|&s| mass_props(m, s).unwrap().area).sum();
    assert!(
        approx(vol, occt.volume),
        "volume {vol} vs occt {}",
        occt.volume
    );
    assert!(approx(area, occt.area), "area {area} vs occt {}", occt.area);
}

/// A boss whose corner stands on a bore's rim: the plate's top keeps the rim and the boss's
/// footprint as two holes meeting at that one point — a ring pinched there, whose winding is read
/// where the rim bulges past it. One body; OCCT agrees on volume and area.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_boss_on_a_bore_rim_matches_occt() {
    let mut m = Model::new();
    let plate = nacre_ops::fixtures::cuboid(&mut m, [0.0; 3], [40.0, 20.0, 5.0]);
    let hole = nacre_ops::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([8.0, 10.0, -1.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([0.0, -1.0, 0.0]),
        3.0,
        7.0,
    )
    .solid;
    let holed = boolean(&mut m, BoolKind::Cut, plate, hole).unwrap()[0];
    let boss = nacre_ops::fixtures::cuboid(&mut m, [8.0, 13.0, 5.0], [12.0, 17.0, 8.0]);
    fuse_matches_occt(&mut m, holed, boss, 1);
}

/// A prism whose corner touches a cylinder's lateral along a line from outside, standing on the
/// cylinder's base and lower than it: the base cap's ring is pinched at the corner. Two bodies
/// touching along the line; OCCT agrees on volume and area.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_line_contact_on_a_lateral_matches_occt() {
    let mut m = Model::new();
    let cyl = nacre_ops::fixtures::cylinder(
        &mut m,
        Point3::from_array([0.0; 3]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        1.0,
        2.0,
    )
    .solid;
    let prism = extrude(
        &mut m,
        SketchPlane::world_xy(),
        &[[1.0, 0.0], [3.0, -2.0], [4.0, 0.0], [3.0, 2.0]],
    );
    fuse_matches_occt(&mut m, cyl, prism, 2);
}

// ─── One cylinder surface under two solids ───────────────────────────────────────────────────

/// A profile swept `dist` from the world `z = 0` plane. Every profile below is drawn on the unit
/// circle about the origin, so every prism states that one cylinder and two operands' side faces
/// lie on one surface.
fn sweep_z(m: &mut Model, rings: Vec<nacre_ops::Ring2d>, dist: f64) -> Handle<Solid> {
    let profile = nacre_ops::from_paths(rings).unwrap().remove(0);
    let frame = SketchFrame::world(m, Axis::Z);
    let OpOutput::Extrude { solid, .. } = apply(
        m,
        &Operation::Extrude {
            frame,
            profile,
            dist,
        },
    )
    .unwrap() else {
        unreachable!()
    };
    solid
}

fn unit_circle() -> nacre_ops::Ring2d {
    nacre_ops::Ring2d::circle(nacre_math::Point2::from_array([0.0, 0.0]), 1.0).unwrap()
}

/// The part of the unit disk an arc of `turns` quarter turns from `start` to `end` cuts off,
/// closed by the chord from `end` back to `start`.
fn disk_piece(start: [i128; 2], turns: i32, end: [i128; 2]) -> nacre_ops::Ring2d {
    use nacre_exact::Rat;
    use nacre_math::Point2;
    let (arc, _) = nacre_ops::arc_turns(
        Point2::from_array([0.0, 0.0]),
        Point2::from_array([start[0] as f64, start[1] as f64]),
        turns,
    )
    .unwrap();
    let rat = |p: [i128; 2]| p.map(Rat::from_int);
    nacre_ops::Ring2d::new(
        vec![rat(end), rat(start)],
        vec![nacre_ops::Edge2d::Line, arc],
    )
    .unwrap()
}

/// The unit disk's half on `y ≥ 0` (`turns = 2` from `(1, 0)`) or on `y ≤ 0` (from `(−1, 0)`),
/// closed by the diameter.
fn half_disk(upper: bool) -> nacre_ops::Ring2d {
    let s = if upper { 1 } else { -1 };
    disk_piece([s, 0], 2, [-s, 0])
}

/// Every boolean of `build`'s two solids against OCCT on the same inputs: Fuse, both Cuts and
/// Common, the volume and area summed over the bodies, and nacre's body count (`bodies`, in that
/// order — OCCT reports no count). An empty result is empty in both: OCCT's boolean leaves no
/// shape ([`OracleError::GeometryFailed`]) while it reads each operand on its own, which tells the
/// empty result apart from an operand it could not read; any other OCCT failure fails the test.
fn all_booleans_match_occt(
    build: fn(&mut Model) -> (Handle<Solid>, Handle<Solid>),
    bodies: [usize; 4],
) {
    for ((kind, occt_kind, swap), want) in [
        (BoolKind::Fuse, OcctBool::Fuse, false),
        (BoolKind::Cut, OcctBool::Cut, false),
        (BoolKind::Cut, OcctBool::Cut, true),
        (BoolKind::Common, OcctBool::Common, false),
    ]
    .into_iter()
    .zip(bodies)
    {
        let mut m = Model::new();
        let (a, b) = build(&mut m);
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let occt = occt_boolean_of(&m, occt_kind, a, b);
        let reads = |h: Handle<Solid>| {
            let step = nacre_step::to_step_solids(&m, &[h], "oracle").unwrap();
            occt_props(&step).err()
        };
        let operand_errors = [reads(a), reads(b)];
        let solids = boolean(&mut m, kind, a, b).unwrap();
        assert_eq!(solids.len(), want, "{kind:?} swap {swap}: nacre's bodies");
        let vol: f64 = solids
            .iter()
            .map(|&s| mass_props(&m, s).unwrap().volume)
            .sum();
        let area: f64 = solids
            .iter()
            .map(|&s| mass_props(&m, s).unwrap().area)
            .sum();
        match occt {
            Ok(o) => {
                assert!(
                    approx(vol, o.volume),
                    "{kind:?} swap {swap}: volume {vol} vs occt {}",
                    o.volume
                );
                assert!(
                    approx(area, o.area),
                    "{kind:?} swap {swap}: area {area} vs occt {}",
                    o.area
                );
            }
            Err(OracleError::GeometryFailed(msg)) => {
                assert!(
                    operand_errors.iter().all(Option::is_none),
                    "{kind:?} swap {swap}: OCCT reads both operands: {operand_errors:?}\n{msg}"
                );
                assert!(
                    solids.is_empty(),
                    "{kind:?} swap {swap}: occt left no shape, nacre {vol}\n{msg}"
                );
            }
            Err(e) => panic!("{kind:?} swap {swap}: occt {e:?}"),
        }
    }
}

/// **Two identical circle prisms** — one cylinder, both solids' side faces on all of it.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn identical_circle_prisms_match_occt() {
    all_booleans_match_occt(
        |m| {
            (
                sweep_z(m, vec![unit_circle()], 2.0),
                sweep_z(m, vec![unit_circle()], 2.0),
            )
        },
        [1, 0, 0, 1],
    );
}

/// **One circle swept up and down** — the two side faces meet at the shared rim.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_circle_swept_both_ways_matches_occt() {
    all_booleans_match_occt(
        |m| {
            (
                sweep_z(m, vec![unit_circle()], 2.0),
                sweep_z(m, vec![unit_circle()], -2.0),
            )
        },
        [1, 1, 1, 0],
    );
}

/// **A bored plate and the bore's pin** — one surface, material on opposite sides.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_bored_plate_and_its_pin_match_occt() {
    all_booleans_match_occt(
        |m| {
            let plate = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, 0.0], [2.0, 2.0, 2.0]);
            let tool = sweep_z(m, vec![unit_circle()], 2.0);
            let bored = boolean(m, BoolKind::Cut, plate, tool).unwrap()[0];
            (bored, sweep_z(m, vec![unit_circle()], 2.0))
        },
        [1, 1, 1, 0],
    );
}

/// **A short half disk (`h = 2`) and a tall whole one (`h = 3`)** — the half's flat runs through
/// the axis, a ruling station on the shared cylinder, and the two statements of each ruling end at
/// different heights.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_short_half_disk_and_a_tall_whole_match_occt() {
    all_booleans_match_occt(
        |m| {
            (
                sweep_z(m, vec![half_disk(true)], 2.0),
                sweep_z(m, vec![unit_circle()], 3.0),
            )
        },
        [1, 0, 1, 1],
    );
}

/// **A plate notched by the upper half disk and the lower half pin** — the shared side face keeps
/// material outside on one side of the rulings and inside on the other; the Fuse is two bodies
/// touching along those rulings.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_notched_plate_and_the_half_pin_match_occt() {
    all_booleans_match_occt(
        |m| {
            let block = nacre_ops::fixtures::cuboid(m, [-2.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
            let notch = sweep_z(m, vec![half_disk(true)], 2.0);
            let notched = boolean(m, BoolKind::Cut, block, notch).unwrap()[0];
            (notched, sweep_z(m, vec![half_disk(false)], 2.0))
        },
        [2, 1, 1, 0],
    );
}

/// **Two chord segments of the disk meeting on one ruling** — beyond `x + y = 1` and beyond
/// `x − y = 1`; each lateral ends on the ruling `(1, 0)` from its own side. The Fuse is two bodies
/// touching along that ruling.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn two_chord_segments_on_one_ruling_match_occt() {
    all_booleans_match_occt(
        |m| {
            (
                sweep_z(m, vec![disk_piece([1, 0], 1, [0, 1])], 2.0),
                sweep_z(m, vec![disk_piece([0, -1], 1, [1, 0])], 2.0),
            )
        },
        [2, 1, 1, 0],
    );
}

/// **A bored block above the bore's pin** — the block on `z ∈ [2, 4]`, the pin on `z ∈ [0, 2]`: the
/// shared side face keeps material outside above the rim at `z = 2` and inside below it, and the
/// Fuse is two bodies touching on that circle.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_bored_block_above_its_pin_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let block = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, 2.0], [2.0, 2.0, 4.0]);
            let tool = sweep_z(m, vec![unit_circle()], 4.0);
            let bored = boolean(m, BoolKind::Cut, block, tool).unwrap()[0];
            (bored, sweep_z(m, vec![unit_circle()], 2.0))
        },
        [2, 1, 1, 0],
    );
}

/// `solid` with everything outside `z ∈ [lo, hi]` cut away by boxes wider than the unit disk — the
/// cut keeps the side face's cylinder.
fn trimmed_z(m: &mut Model, solid: Handle<Solid>, lo: f64, hi: f64) -> Handle<Solid> {
    let below = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, lo - 2.0], [2.0, 2.0, lo]);
    let solid = boolean(m, BoolKind::Cut, solid, below).unwrap()[0];
    let above = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, hi], [2.0, 2.0, hi + 2.0]);
    boolean(m, BoolKind::Cut, solid, above).unwrap()[0]
}

/// **Two upper half disks on `z ∈ [0, 2]` and `[1, 3]`** — the two statements of each ruling of the
/// diameter overlap on `[1, 2]`, and are cut at each other's ends before they fold.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn two_half_disks_overlapping_in_height_match_occt() {
    all_booleans_match_occt(
        |m| {
            let low = sweep_z(m, vec![half_disk(true)], 2.0);
            let high = sweep_z(m, vec![half_disk(true)], 3.0);
            (low, trimmed_z(m, high, 1.0, 3.0))
        },
        [1, 1, 1, 1],
    );
}

/// **An upper half disk on `z ∈ [0, 3]` around one on `[1, 2]`** — one statement of each ruling lies
/// inside the other with both its ends inside; the first less the second is two bodies.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_half_disk_around_a_shorter_one_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let tall = sweep_z(m, vec![half_disk(true)], 3.0);
            let inner = sweep_z(m, vec![half_disk(true)], 3.0);
            (tall, trimmed_z(m, inner, 1.0, 2.0))
        },
        [1, 2, 0, 1],
    );
}

// ─── Faces that meet their body only on contact lines ────────────────────────────────────────

/// A `4 × 4 × 2` block on `z ∈ [2, 4]` bored through by the square `[−1, 1]²`, and the square's
/// pin on `z ∈ [0, 2]` below it.
fn square_bore_and_pin(m: &mut Model) -> (Handle<Solid>, Handle<Solid>) {
    let block = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, 2.0], [2.0, 2.0, 4.0]);
    let tool = nacre_ops::fixtures::cuboid(m, [-1.0, -1.0, 0.0], [1.0, 1.0, 4.0]);
    let bored = boolean(m, BoolKind::Cut, block, tool).unwrap()[0];
    (
        bored,
        nacre_ops::fixtures::cuboid(m, [-1.0, -1.0, 0.0], [1.0, 1.0, 2.0]),
    )
}

/// **A square pin under its square bore** — the pin's top meets the block only on the bore's
/// outline, straight edges four faces use; the Fuse is two bodies.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_square_pin_under_its_bore_matches_occt() {
    all_booleans_match_occt(square_bore_and_pin, [2, 1, 1, 0]);
}

/// **A half-disk pin under its half-disk bore** — one cylinder handle; the pin's top meets the
/// block on the diameter and the arc alone.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_half_disk_pin_under_its_bore_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let block = nacre_ops::fixtures::cuboid(m, [-2.0, -2.0, 2.0], [2.0, 2.0, 4.0]);
            let tool = sweep_z(m, vec![half_disk(true)], 4.0);
            let bored = boolean(m, BoolKind::Cut, block, tool).unwrap()[0];
            (bored, sweep_z(m, vec![half_disk(true)], 2.0))
        },
        [2, 1, 1, 0],
    );
}

/// **The square pin with a `1 × 1 × 1` pocket in its top** — what meets the block only on the
/// bore's outline is the top with the pocket's walls and floor.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_pocketed_square_pin_under_its_bore_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let (bored, pin) = square_bore_and_pin(m);
            let pocket = nacre_ops::fixtures::cuboid(m, [-0.5, -0.5, 1.0], [0.5, 0.5, 2.0]);
            (bored, boolean(m, BoolKind::Cut, pin, pocket).unwrap()[0])
        },
        [2, 1, 1, 0],
    );
}

/// **A half disk whose flat fills a slab's window** — the contact runs along two of the
/// cylinder's rulings, where the window's side walls are tangent to it, and along two chords.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_half_disk_in_a_window_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let slab = nacre_ops::fixtures::cuboid(m, [-3.0, -1.0, -1.0], [3.0, 0.0, 3.0]);
            let window = nacre_ops::fixtures::cuboid(m, [-1.0, -1.0, 0.0], [1.0, 0.0, 2.0]);
            let frame = boolean(m, BoolKind::Cut, slab, window).unwrap()[0];
            (frame, sweep_z(m, vec![half_disk(true)], 2.0))
        },
        [2, 1, 1, 0],
    );
}

/// The rod of radius `r` about the axis `(x, 0)` along `z`, over `[z0, z1]`.
fn rod_z(m: &mut Model, x: f64, r: f64, [z0, z1]: [f64; 2]) -> Handle<Solid> {
    let foot = Point3::from_array([x, 0.0, z0]);
    let up = Vector3::from_array([0.0, 0.0, 1.0]);
    nacre_ops::fixtures::cylinder(m, foot, up, r, z1 - z0).solid
}

/// **Two rods side by side, touching along a line** over the heights they share — their union is two
/// bodies, and neither has an edge there.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn two_rods_touching_along_a_line_match_occt() {
    all_booleans_match_occt(
        |m| {
            (
                rod_z(m, -1.0, 1.0, [0.0, 2.0]),
                rod_z(m, 1.0, 1.0, [1.0, 3.0]),
            )
        },
        [2, 1, 1, 0],
    );
}

/// **A rod touching the wall of a bore wider than it** along a line.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_rod_touching_its_bore_along_a_line_matches_occt() {
    all_booleans_match_occt(
        |m| {
            let block = nacre_ops::fixtures::cuboid(m, [-7.0, -4.0, 0.0], [1.0, 4.0, 2.0]);
            let tool = rod_z(m, -3.0, 3.0, [-1.0, 3.0]);
            let bored = boolean(m, BoolKind::Cut, block, tool).unwrap()[0];
            (bored, rod_z(m, -1.0, 1.0, [0.5, 1.5]))
        },
        [2, 1, 1, 0],
    );
}

/// **A block hollowed by a round, less the round beside it** — the two wedges between the cylinders are
/// two bodies, each with its own edge on the line they touch along.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn the_wedges_between_two_cylinders_match_occt() {
    all_booleans_match_occt(
        |m| {
            let block = nacre_ops::fixtures::cuboid(m, [-1.0, -1.0, 0.0], [1.0, 1.0, 2.0]);
            let round = rod_z(m, -1.0, 1.0, [-1.0, 3.0]);
            let hollowed = boolean(m, BoolKind::Cut, block, round).unwrap()[0];
            (hollowed, rod_z(m, 1.0, 1.0, [0.0, 2.0]))
        },
        [1, 2, 1, 1],
    );
}

/// **A cube and a triangular prism touching along one line** that the planes `x = 1`, `y = 1`
/// and `x = y` hold.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn two_prisms_on_a_line_of_three_planes_match_occt() {
    all_booleans_match_occt(
        |m| {
            use nacre_exact::Rat;
            let cube = nacre_ops::fixtures::cuboid(m, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
            let rat = |p: [i128; 2]| p.map(Rat::from_int);
            let triangle = nacre_ops::Ring2d::new(
                vec![rat([1, 1]), rat([3, 3]), rat([1, 3])],
                vec![nacre_ops::Edge2d::Line; 3],
            )
            .unwrap();
            (cube, sweep_z(m, vec![triangle], 1.0))
        },
        [2, 1, 1, 0],
    );
}

/// **Two cylinders passing through each other**: a rod through a post, one that bites the post's
/// side, one wider than the post, one that ends inside it, one tilted, one the post's equal, whose
/// curve with it crosses itself at two points — Fuse, Cut and Common; and what the post shares with
/// one that touches its side from inside, where the curve crosses itself once.
/// Each of nacre's bodies is measured twice, by nacre and by OCCT from the STEP it exports, and
/// both sums are compared with OCCT's own boolean: the second reads the curve as it is written.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn cylinders_crossing_match_occt() {
    // The rod's base point, axis, seam direction, radius and length; the post is the unit cylinder
    // about `z` over `[0, 4]`. Then the bodies of the three results; none where nothing is asked:
    // the last post less its rod touches itself, and OCCT refuses the file of their union.
    type Rod = ([f64; 3], [f64; 3], [f64; 3], f64, f64);
    let x = [1.0, 0.0, 0.0];
    let z = [0.0, 0.0, 1.0];
    let slant = ([0.96, 0.0, 0.28], [-0.28, 0.0, 0.96]);
    let rows: [(&str, Rod, [usize; 3]); 7] = [
        ("through", ([-2.0, 0.0, 2.0], x, z, 0.5, 4.0), [1, 1, 1]),
        ("bite", ([-2.0, 0.8, 2.0], x, z, 0.5, 4.0), [1, 1, 1]),
        ("wider", ([-2.0, 0.0, 2.0], x, z, 1.25, 4.0), [1, 2, 1]),
        ("ends inside", ([0.0, 0.1, 2.0], x, z, 0.5, 4.0), [1, 1, 1]),
        (
            "tilted",
            ([-1.92, 0.1, 1.44], slant.0, slant.1, 0.4, 4.0),
            [1, 1, 1],
        ),
        ("equal", ([-2.0, 0.0, 2.0], x, z, 1.0, 4.0), [1, 2, 1]),
        ("eight", ([-2.0, 0.5, 2.0], x, z, 0.5, 4.0), [0, 0, 1]),
    ];
    let kinds = [
        (BoolKind::Fuse, OcctBool::Fuse),
        (BoolKind::Cut, OcctBool::Cut),
        (BoolKind::Common, OcctBool::Common),
    ];
    let cylinder = |m: &mut Model, (p, axis, seam, r, h): Rod| {
        nacre_ops::fixtures::cylinder_with_seam(
            m,
            Point3::from_array(p),
            Vector3::from_array(axis),
            Vector3::from_array(seam),
            r,
            h,
        )
        .solid
    };
    std::thread::scope(|scope| {
        for (name, rod, bodies) in rows {
            let asked = kinds.into_iter().zip(bodies).filter(|&(_, n)| n > 0);
            for ((kind, occt_kind), bodies) in asked {
                scope.spawn(move || {
                    let mut m = Model::new();
                    let post = cylinder(&mut m, ([0.0; 3], z, x, 1.0, 4.0));
                    let rod = cylinder(&mut m, rod);
                    let want = occt_boolean_of(&m, occt_kind, post, rod).unwrap();
                    let out = boolean(&mut m, kind, post, rod).unwrap();
                    assert_eq!(out.len(), bodies, "{name} {kind:?}: nacre's bodies");
                    let [volume, area] = out.iter().fold([0.0; 2], |[v, a], &s| {
                        let step = nacre_step::to_step_solids(&m, &[s], "oracle").unwrap();
                        let got = occt_props(&step).unwrap();
                        [v + got.volume, a + got.area]
                    });
                    let own = out.iter().fold([0.0; 2], |[v, a], &s| {
                        let got = mass_props(&m, s).unwrap();
                        [v + got.volume, a + got.area]
                    });
                    for [volume, area] in [[volume, area], own] {
                        assert!(
                            approx(volume, want.volume) && approx(area, want.area),
                            "{name} {kind:?}: volume {volume}, area {area} vs {want:?}"
                        );
                    }
                });
            }
        }
    });
}

/// **A rod whose side all but reaches the post's still reads back**: their curve turns sharply
/// there, so its spline has spans of very different lengths. Of nearly equal radii (the last row)
/// OCCT reads the wire as crossing itself once the knots run to the millions. OCCT's own boolean of
/// the two is percents off, so what is compared is the volume the rod's sections add up to, and as
/// loosely as OCCT adds up a face on such a curve.
#[test]
#[ignore = "requires OCCT DRAWEXE (run with --ignored)"]
fn a_rod_just_inside_a_posts_side_reads_back_in_occt() {
    use std::f64::consts::PI;
    let v3 = Vector3::from_array;
    // The two radii, and how far apart the two sides are.
    let rows = [(1.0, 0.5, 1e-16), (1e3, 500.0, 1e-13), (1e3, 999.0, 1e-12)];
    std::thread::scope(|scope| {
        for (post, rod, apart) in rows {
            scope.spawn(move || {
                let (r, off) = (rod - apart, post - rod);
                let mut m = Model::new();
                let mut cylinder = |p: [f64; 3], axis, seam, r, h| {
                    let p = Point3::from_array(p);
                    nacre_ops::fixtures::cylinder_with_seam(&mut m, p, v3(axis), v3(seam), r, h)
                        .solid
                };
                let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
                let upright = cylinder([0.0; 3], z, x, post, 4.0 * post);
                let across = cylinder([-3.0 * post, off, 2.0 * post], x, z, r, 6.0 * post);
                let out = boolean(&mut m, BoolKind::Common, upright, across).unwrap();
                let step = nacre_step::to_step_solids(&m, &out, "oracle").unwrap();
                let got = occt_props(&step).unwrap().volume;
                let n = 100_000;
                let section = |i: i32| {
                    let t = ((f64::from(i) + 0.5) / f64::from(n) - 0.5) * PI;
                    let y = off + r * t.sin();
                    4.0 * (post * post - y * y).max(0.0).sqrt() * (r * t.cos()).powi(2)
                };
                let want = (0..n).map(section).sum::<f64>() * PI / f64::from(n);
                assert!(
                    (got / want - 1.0).abs() < 2e-3,
                    "{post} and {rod}, {apart:e} apart: {got} vs {want}"
                );
            });
        }
    });
}
