//! **A face of a result meets its own boundary only where one loop passes a vertex more than once**
//! ([`crate::assembly::face_bounds_meet`]) — on hand-built faces of the plane `z = 0`, every corner
//! the meeting of that plane with one plane `x = i` and one `y = j`, and on hand-built laterals of a
//! 3-4-5 rod (`rod`) and a face of its wall `y = 4`, so each meet the arrangement could have failed
//! to cut is laid out by hand. A refusal is `FaceBoundsMeet`; the faces that pass are the ones the
//! arrangement does build. The arcs' cases run end to end: `tangent_lumps.rs`'s slab between two
//! slanted walls, whose touch points are vertices; a lateral's pinch:
//! `notches_meeting_at_a_point_build`.

use super::coplanar::mk_axis_plane;
use super::*;

/// The class `z = 0` (index `0`), the planes `x = 0..=4` (`1..=5`) and `y = 0..=4` (`6..=10`), two
/// slanted ones, `x + y = 2` (`11`) and `x − y = 2` (`12`), and the three lines of the triangle
/// `(1, 1), (7/3, 5/3), (5/3, 7/3)`: through `(1, 1)` and `(3, 2)` (`13`), through `(1, 1)` and
/// `(2, 3)` (`14`), and `x + y = 4` (`15`).
fn grid() -> Vec<WorkingPlane> {
    let mut m = Model::new();
    let mut p = vec![mk_axis_plane(&mut m, 2, 0.0, true)];
    for axis in [0, 1] {
        for d in 0..=4 {
            p.push(mk_axis_plane(&mut m, axis, d as f64, true));
        }
    }
    let pt = |x: f64, y: f64, z: f64| Point3::from_array([x, y, z]);
    p.push(plane_through(
        &mut m,
        [pt(2.0, 0.0, 0.0), pt(0.0, 2.0, 0.0), pt(2.0, 0.0, 1.0)],
    ));
    p.push(plane_through(
        &mut m,
        [pt(2.0, 0.0, 0.0), pt(3.0, 1.0, 0.0), pt(2.0, 0.0, 1.0)],
    ));
    for [a, b] in [
        [(1.0, 1.0), (3.0, 2.0)],
        [(1.0, 1.0), (2.0, 3.0)],
        [(4.0, 0.0), (0.0, 4.0)],
    ] {
        p.push(plane_through(
            &mut m,
            [pt(a.0, a.1, 0.0), pt(b.0, b.1, 0.0), pt(a.0, a.1, 1.0)],
        ));
    }
    p
}

/// The corner `(x, y)` of the grid.
fn at(x: usize, y: usize) -> NodeId {
    NodeId::three_planes(Canon3::three([0, 1 + x, 6 + y]))
}

fn corners(xy: &[(usize, usize)]) -> Vec<NodeId> {
    xy.iter().map(|&(x, y)| at(x, y)).collect()
}

/// What the arm answers of one face: `None` for a face it passes, the reason otherwise.
fn asked(outer: &[(usize, usize)], holes: &[&[(usize, usize)]]) -> Option<RejectReason> {
    ask(corners(outer), holes.iter().map(|h| corners(h)).collect())
}

fn ask(outer: Vec<NodeId>, holes: Vec<Vec<NodeId>>) -> Option<RejectReason> {
    let p = grid();
    let lf = face(0, outer, holes);
    match crate::assembly::face_bounds_meet(
        &crate::planes::test_judge(&p),
        &[],
        &Default::default(),
        &[lf],
    ) {
        Ok(()) => None,
        Err(BoolError::Rejected { reason, .. }) => Some(reason),
        Err(e) => panic!("not a rejection: {e:?}"),
    }
}

const SQUARE: &[(usize, usize)] = &[(0, 0), (4, 0), (4, 4), (0, 4)];

/// Each way a face's boundary can meet itself away from a vertex both pieces carry.
#[test]
fn a_face_whose_boundary_meets_itself_elsewhere_is_refused() {
    // Each case answers on its own, so switching one check off shows every case it alone holds.
    let mut rows: Vec<(&str, Option<RejectReason>)> = Vec::new();
    // A hole crossing the outer ring's edge `x = 4` between two of its vertices.
    let crossing: &[(usize, usize)] = &[(1, 1), (1, 2), (4, 2), (4, 1)];
    rows.push((
        "a crossing",
        asked(&[(0, 0), (3, 0), (3, 3), (0, 3)], &[crossing]),
    ));
    // A hole whose corner sits inside the outer ring's edge — and runs along it.
    let along: &[(usize, usize)] = &[(3, 1), (3, 2), (4, 2), (4, 1)];
    rows.push(("a vertex inside an edge", asked(SQUARE, &[along])));
    // A triangular hole whose corner `(2, 0)` rests on the outer ring's edge `y = 0`, its two edges
    // leaving it at an angle — a vertex inside an edge with nothing along it.
    let (slant, back, y1) = (11, 12, 7);
    let three = |a: usize, b: usize| NodeId::three_planes(Canon3::three([0, a, b]));
    let triangle = vec![three(slant, back), three(slant, y1), three(back, y1)];
    rows.push((
        "a vertex on an edge at an angle",
        ask(corners(SQUARE), vec![triangle]),
    ));
    // Two holes, each its own loop, through one vertex.
    let h1: &[(usize, usize)] = &[(1, 1), (1, 2), (2, 2), (2, 1)];
    let h2: &[(usize, usize)] = &[(2, 2), (2, 3), (3, 3), (3, 2)];
    rows.push(("two loops through one vertex", asked(SQUARE, &[h1, h2])));
    // One outer loop through `(1, 1)` twice, both parts wound outward: two lobes meeting there.
    let lobes = [
        (0, 0),
        (1, 0),
        (1, 1),
        (2, 1),
        (2, 2),
        (1, 2),
        (1, 1),
        (0, 1),
    ];
    rows.push(("two lobes", asked(&lobes, &[])));
    // One hole loop through `(2, 2)` twice, one part wound as a hole and one as material.
    let island = [
        (1, 1),
        (1, 2),
        (2, 2),
        (3, 2),
        (3, 3),
        (2, 3),
        (2, 2),
        (2, 1),
    ];
    rows.push(("a hole holding a lobe", asked(SQUARE, &[&island])));
    // An outer loop running out along `y = 1` and back over the same edge.
    let spike = [(0, 0), (2, 0), (2, 1), (3, 1), (2, 1), (2, 2), (0, 2)];
    rows.push(("an edge passed twice", asked(&spike, &[])));
    // An outer loop through `(1, 1)` twice, once up `x = 1` and once across `y = 1`: it crosses
    // itself there. Its parts wind `−1` and `+1`, as a notch's do.
    let crossed = [
        (0, 0),
        (1, 0),
        (1, 1),
        (1, 2),
        (2, 2),
        (2, 1),
        (1, 1),
        (0, 1),
    ];
    rows.push(("a loop crossing itself at a vertex", asked(&crossed, &[])));
    // `(2, 0)` twice, under two names: a corner of the outer ring and the hole triangle's corner
    // `x + y = 2 ∩ x − y = 2` — one point, a vertex of neither's edge under the other's name.
    let named_twice = corners(&[(0, 0), (2, 0), (4, 0), (4, 4), (0, 4)]);
    let triangle = vec![three(slant, back), three(slant, y1), three(back, y1)];
    rows.push((
        "an end standing on another end under another name",
        ask(named_twice, vec![triangle]),
    ));
    let wrong: Vec<_> = rows
        .iter()
        .filter(|(_, got)| *got != Some(RejectReason::FaceBoundsMeet))
        .collect();
    assert!(wrong.is_empty(), "cases answered otherwise: {wrong:?}");
}

/// **A hole loop whose two parts nest and cross at the vertex they share** — the square `(1, 1),
/// (1, 3), (3, 3), (3, 1)` and the triangle `(1, 1), (5/3, 7/3), (7/3, 5/3)` strictly inside it,
/// both wound as holes, one loop through `(1, 1)` twice: it arrives from `(3, 1)` and leaves for
/// `(5/3, 7/3)`, and arrives from `(7/3, 5/3)` and leaves for `(1, 3)`, so the two passes cross
/// there. Its parts wind
/// `−1` and `−1`, as two holes touching do.
#[test]
fn a_hole_loop_crossing_itself_at_a_vertex_is_refused() {
    use crate::combinatorics::Wall;
    let three = |a: usize, b: usize| NodeId::three_planes(Canon3::three([0, a, b]));
    let outer = vec![
        (at(0, 0), Wall::Plane(6)),
        (at(4, 0), Wall::Plane(5)),
        (at(4, 4), Wall::Plane(10)),
        (at(0, 4), Wall::Plane(1)),
    ];
    let hole = vec![
        (at(1, 1), Wall::Plane(2)),
        (at(1, 3), Wall::Plane(9)),
        (at(3, 3), Wall::Plane(4)),
        (at(3, 1), Wall::Plane(7)),
        (at(1, 1), Wall::Plane(14)),
        (three(14, 15), Wall::Plane(15)),
        (three(13, 15), Wall::Plane(13)),
    ];
    assert_eq!(
        ask_rings(outer, vec![hole]),
        Some(RejectReason::FaceBoundsMeet)
    );
}

/// The faces the arrangement builds pass: a plain ring with a hole, and two holes touching at a
/// vertex, written as one loop through it twice — both parts wound as holes.
#[test]
fn a_face_pinched_into_one_region_passes() {
    let hole: &[(usize, usize)] = &[(1, 1), (1, 3), (3, 3), (3, 1)];
    assert_eq!(asked(SQUARE, &[hole]), None, "a ring and its hole");
    let touching = [
        (1, 1),
        (1, 2),
        (2, 2),
        (2, 3),
        (3, 3),
        (3, 2),
        (2, 2),
        (2, 1),
    ];
    assert_eq!(
        asked(SQUARE, &[&touching]),
        None,
        "two holes touching at a vertex"
    );
}

/// A face of hand-laid rings: `outer` and `holes` as `(node, wall)` runs, each wall the one the
/// edge from that node rides.
fn ask_rings(
    outer: Vec<(NodeId, crate::combinatorics::Wall)>,
    holes: Vec<Vec<(NodeId, crate::combinatorics::Wall)>>,
) -> Option<RejectReason> {
    use crate::draft::{Bound, Ring};
    let ring = |r: Vec<(NodeId, crate::combinatorics::Wall)>| {
        let (nodes, walls) = r.into_iter().unzip();
        Bound::Ring(Ring::new(nodes, walls))
    };
    let p = grid();
    let lf = LocalFace {
        surf: crate::planes::ClassIx::Plane(0),
        outer: ring(outer),
        inner: holes.into_iter().map(ring).collect(),
        flip: false,
    };
    match crate::assembly::face_bounds_meet(
        &crate::planes::test_judge(&p),
        &[],
        &Default::default(),
        &[lf],
    ) {
        Ok(()) => None,
        Err(BoolError::Rejected { reason, .. }) => Some(reason),
        Err(e) => panic!("not a rejection: {e:?}"),
    }
}

/// **A pinch whose ring cannot be read is no proof of a meet.** The outer ring is pinched at
/// `(2, 2)` into the face's outline and a notch wound as a hole — one region — and the edge arriving
/// at the pinch from `(4, 2)` is an arc of a cylinder the table does not hold, so the ring's edges,
/// and with them which way each visit arrives and leaves, are unread. The verdict is the held
/// failure, not a meet.
#[test]
fn an_unread_pinch_is_held_not_a_meet() {
    use crate::combinatorics::Wall;
    let (y0, y1, y2) = (6, 7, 8);
    let (x0, x1, x2, x4) = (1, 2, 3, 5);
    let y4 = 10;
    let outer = vec![
        (at(0, 0), Wall::Plane(y0)),
        (at(4, 0), Wall::Plane(x4)),
        (
            at(4, 2),
            Wall::Arc {
                cyl: 0,
                ccw: true,
                plane: 0,
            },
        ),
        (at(2, 2), Wall::Plane(x2)),
        (at(2, 1), Wall::Plane(y1)),
        (at(1, 1), Wall::Plane(x1)),
        (at(1, 2), Wall::Plane(y2)),
        (at(2, 2), Wall::Plane(x2)),
        (at(2, 4), Wall::Plane(y4)),
        (at(0, 4), Wall::Plane(x0)),
    ];
    assert_eq!(
        ask_rings(outer, Vec::new()),
        Some(RejectReason::WitnessNotRational)
    );
}

/// **A pinch whose way out cannot be read is no meet.** The notch of the test above, all straight:
/// the pinch is named as where the line `x = 2` pierces a cylinder the table does not hold. The
/// ring's edges are built from the names and read; the two arrivals along `y = 2` are pinned by
/// the plane `x = 2`, but the two departures along `x = 2` itself are pinned by the cylinder, so
/// their directions — which way each visit leaves — are unread. The verdict is the held failure.
/// Counted as a pass instead, the pinch would still be held here: the node's other readings need
/// the same cylinder.
#[test]
fn a_pinch_whose_direction_is_unread_is_not_a_meet() {
    use crate::combinatorics::{QuadRoot, Wall};
    let (y0, y1, y2) = (6, 7, 8);
    let (x0, x1, x2, x4) = (1, 2, 3, 5);
    let y4 = 10;
    let pinch = NodeId::pierce(x2, 0, 0, QuadRoot::Lo);
    let outer = vec![
        (at(0, 0), Wall::Plane(y0)),
        (at(4, 0), Wall::Plane(x4)),
        (at(4, 2), Wall::Plane(y2)),
        (pinch, Wall::Plane(x2)),
        (at(2, 1), Wall::Plane(y1)),
        (at(1, 1), Wall::Plane(x1)),
        (at(1, 2), Wall::Plane(y2)),
        (pinch, Wall::Plane(x2)),
        (at(2, 4), Wall::Plane(y4)),
        (at(0, 4), Wall::Plane(x0)),
    ];
    // Premise: the edges read, and a departure from the pinch does not — the reading part 1 holds.
    let p = grid();
    let jd = crate::planes::test_judge(&p);
    let (nodes, walls): (Vec<NodeId>, Vec<Wall>) = outer.iter().cloned().unzip();
    let edges = crate::draft::Ring::new(nodes.clone(), walls)
        .edges(&jd, &[], Some(0))
        .expect("premise: the ring's edges are read from its names");
    let departures: Vec<bool> = (0..nodes.len())
        .filter(|&i| nodes[i] == pinch)
        .map(|i| crate::combinatorics::dir_at(&jd, &[], 0, &edges[i], pinch).is_ok())
        .collect();
    assert_eq!(
        departures,
        [false, false],
        "premise: no departure from the pinch is read"
    );
    assert_eq!(
        ask_rings(outer, Vec::new()),
        Some(RejectReason::WitnessNotRational)
    );
}

/// **A meet one reading proves is the answer, though another reading of the same pair is unread.**
/// The outer ring is two arcs of a cylinder the table does not hold, both counter-clockwise, from
/// `(2, 0)` to `(2, 4)` and back (the same turn, so not one point set); the hole's edge along
/// `y = 0` runs from `(1, 0)` to `(3, 0)`, through the ring's corner `(2, 0)`. Of an arc and that
/// edge, whether the edge's ends are on the arc is unread (the cylinder is not there), and whether
/// the arc's end `(2, 0)` is inside the edge is proven by its name — a meet.
#[test]
fn a_proven_meet_is_not_lost_to_an_unread_reading_of_the_same_pair() {
    use crate::combinatorics::Wall;
    let (y0, y1) = (6, 7);
    let (x1, x3) = (2, 4);
    let arc = Wall::Arc {
        cyl: 0,
        ccw: true,
        plane: 0,
    };
    let outer = vec![(at(2, 0), arc), (at(2, 4), arc)];
    let hole = vec![
        (at(1, 0), Wall::Plane(y0)),
        (at(3, 0), Wall::Plane(x3)),
        (at(3, 1), Wall::Plane(y1)),
        (at(1, 1), Wall::Plane(x1)),
    ];
    assert_eq!(
        ask_rings(outer, vec![hole]),
        Some(RejectReason::FaceBoundsMeet)
    );
}

/// **A straight edge and a ruling with the same two ends are one point set** — both pieces are
/// straight, so the loop goes out along a line and back over it. Asked by the ends alone: the
/// ruling's cylinder is not in the table, so nothing else about it can be read.
#[test]
fn a_segment_and_a_ruling_with_the_same_ends_meet() {
    use crate::combinatorics::Wall;
    let outer = vec![
        (at(0, 0), Wall::Plane(6)),
        (
            at(4, 0),
            Wall::Ruling {
                cyl: 0,
                side: 1,
                up: true,
                plane: 0,
            },
        ),
    ];
    assert_eq!(
        ask_rings(outer, Vec::new()),
        Some(RejectReason::FaceBoundsMeet)
    );
}

/// **The lateral of a 3-4-5 rod, and the planes that cut it** — the rod `r = 5` about `z` over
/// `z ∈ [0, 10]`, a box `x ≥ 3, z ≤ 5`, a box `y ≥ 4, z ≥ 5`, a prism under the plane
/// `x − 2z = −4` (`z = 2 + x/2`, a section that crosses the floor rim at `(−4, ±3, 0)`) and one
/// under `x − z = −1` (`z = x + 1`, crossing the rim at `z = 5` at `(4, ±3, 5)`) and one under
/// `x − z = −2` (`z = x + 2`, crossing it at `(3, ±4, 5)`, on the rulings of `x = 3`) and one under
/// `x − z = 0` (`z = x`, which touches the section at `z = 5` at `(5, 0, 5)`: their planes' line
/// `x = z = 5` is tangent to the cylinder). The table is the boolean's own: the cylinder class `0`
/// and the plane classes of the seven solids.
struct Rod {
    jd: Judge<'static, WorkingPlane>,
    cyls: Vec<crate::planes::WorkingCyl>,
    def: nacre_topo::CylinderRat,
    z: [usize; 3],
    x3: usize,
    x6: usize,
    y4: usize,
    slant: usize,
    steep: usize,
    kiss: usize,
    touch: usize,
}

fn rod() -> Rod {
    use nacre_exact::Rat;
    let mut m = Model::new();
    let rod = crate::fixtures::cylinder_with_seam(
        &mut m,
        Point3::from_array([0.0, 0.0, 0.0]),
        Vector3::from_array([0.0, 0.0, 1.0]),
        Vector3::from_array([1.0, 0.0, 0.0]),
        5.0,
        10.0,
    );
    let low = crate::fixtures::cuboid(&mut m, [3.0, -6.0, -1.0], [6.0, 6.0, 5.0]);
    let high = crate::fixtures::cuboid(&mut m, [-6.0, 4.0, 5.0], [6.0, 6.0, 11.0]);
    let slant = super::oblique_cut_rod::zx_prism(
        &mut m,
        &[(-1.0, -6.0), (5.0, 6.0), (12.0, 6.0), (12.0, -6.0)],
    );
    let steep = super::oblique_cut_rod::zx_prism(
        &mut m,
        &[(-5.0, -6.0), (7.0, 6.0), (12.0, 6.0), (12.0, -6.0)],
    );
    let kiss = super::oblique_cut_rod::zx_prism(
        &mut m,
        &[(-4.0, -6.0), (8.0, 6.0), (12.0, 6.0), (12.0, -6.0)],
    );
    let touch = super::oblique_cut_rod::zx_prism(
        &mut m,
        &[(-6.0, -6.0), (6.0, 6.0), (12.0, 6.0), (12.0, -6.0)],
    );
    let surf = m.face(rod.lateral).surface;
    let def = m.world_cylinder_rat(surf).expect("a world cylinder");
    let Some(realized) = m.surface_cache(surf).cylinder() else {
        panic!("a cylinder")
    };
    let cyls = vec![crate::planes::WorkingCyl {
        surf,
        def: def.clone(),
        realized: *realized,
        solids: [true, false],
        shared: Vec::new(),
        grazed: Vec::new(),
        records: Vec::new(),
        boxes: Vec::new(),
        parting: Vec::new(),
        through: Vec::new(),
        crossings: Vec::new(),
    }];
    let mut rows = Vec::new();
    for s in [rod.solid, low, high, slant, steep, kiss, touch] {
        rows.extend(
            crate::planes::collect_planes::<nacre_exact::Rat>(&m, s).expect("a face table"),
        );
    }
    let canon = crate::planes::plane_classes(&crate::planes::test_judge(&rows));
    let (planes, _, _) = crate::planes::dense_planes(&rows, &canon);
    let planes: &'static [WorkingPlane] = Box::leak(planes.into_boxed_slice());
    let jd = crate::planes::test_judge(planes);
    let ri = Rat::from_int;
    // The class whose plane is `n · x = d`, read off its own coefficients.
    let class = |n: [i128; 3], d: i128| -> usize {
        (0..planes.len())
            .find(|&c| {
                let w = jd.world_rat(c).expect("a named class");
                let k = (0..3).find(|&i| n[i] != 0).expect("a normal");
                (0..3).all(|i| w[i].checked_mul(ri(n[k])) == w[k].checked_mul(ri(n[i])))
                    && w[3].checked_mul(ri(n[k])) == w[k].checked_mul(ri(-d))
            })
            .expect("the table holds that plane")
    };
    Rod {
        z: [0, 5, 10].map(|h| class([0, 0, 1], h)),
        x3: class([1, 0, 0], 3),
        x6: class([1, 0, 0], 6),
        y4: class([0, 1, 0], 4),
        slant: class([1, 0, -2], -4),
        steep: class([1, 0, -1], -1),
        kiss: class([1, 0, -1], -2),
        touch: class([1, 0, -1], 0),
        jd,
        cyls,
        def,
    }
}

impl Rod {
    /// Which of plane `w`'s two rulings passes `(x, y)`: the sign of `(x − o) · (m × n)`, the
    /// convention [`crate::combinatorics::node_ruling_side`] reads.
    fn side(&self, w: usize, x: f64, y: f64) -> i8 {
        let n = self.jd.world_rat(w).expect("a named class");
        let m = self.def.dir().map(|c| c.to_f64());
        let (nx, ny, nz) = (n[0].to_f64(), n[1].to_f64(), n[2].to_f64());
        let mxn = [
            m[1] * nz - m[2] * ny,
            m[2] * nx - m[0] * nz,
            m[0] * ny - m[1] * nx,
        ];
        if mxn[0] * x + mxn[1] * y > 0.0 { 1 } else { -1 }
    }

    /// The corner where the section of `level` crosses plane `w`'s ruling through `(x, y)`.
    fn corner(&self, level: usize, w: usize, x: f64, y: f64) -> NodeId {
        crate::combinatorics::crossing_on_ruling(
            &self.jd,
            &self.def,
            level,
            w,
            0,
            self.side(w, x, y),
        )
        .expect("the ruling crosses the section")
    }

    /// The lens between the sections of `lo` and `hi`, which cross once on each side of the plane
    /// `x = 3`: counter-clockwise along `lo` from their meet on the side of the ruling `(3, −4)`,
    /// and back along `hi`.
    fn lens(&self, lo: usize, hi: usize) -> crate::draft::Bound {
        let on_b = |n| {
            crate::combinatorics::node_ruling_side(&self.jd, &self.def, self.x3, n)
                == Some(self.side(self.x3, 3.0, -4.0))
        };
        let meets = crate::combinatorics::section_meets(&self.jd, &self.def, 0, lo, hi)
            .expect("two sections");
        let (p, q) = match meets[..] {
            [p, q] if on_b(p) && !on_b(q) => (p, q),
            [p, q] if on_b(q) && !on_b(p) => (q, p),
            _ => panic!("the two sections cross once on each side of x = 3's plane: {meets:?}"),
        };
        ring(vec![(p, self.arc(lo, true)), (q, self.arc(hi, false))])
    }

    fn arc(&self, plane: usize, ccw: bool) -> crate::combinatorics::Wall {
        crate::combinatorics::Wall::Arc { cyl: 0, ccw, plane }
    }

    fn ruling(&self, plane: usize, x: f64, y: f64, up: bool) -> crate::combinatorics::Wall {
        crate::combinatorics::Wall::Ruling {
            cyl: 0,
            side: self.side(plane, x, y),
            up,
            plane,
        }
    }

    /// What the arm answers of one lateral face: `None` for a face it passes.
    fn ask(
        &self,
        outer: crate::draft::Bound,
        inner: Vec<crate::draft::Bound>,
    ) -> Option<RejectReason> {
        self.ask_on(crate::planes::ClassIx::Cyl(0), outer, inner)
    }

    /// What the arm answers of one face of class `surf`: `None` for a face it passes.
    fn ask_on(
        &self,
        surf: crate::planes::ClassIx,
        outer: crate::draft::Bound,
        inner: Vec<crate::draft::Bound>,
    ) -> Option<RejectReason> {
        let lf = LocalFace {
            surf,
            outer,
            inner,
            flip: false,
        };
        match crate::assembly::face_bounds_meet(&self.jd, &self.cyls, &Default::default(), &[lf]) {
            Ok(()) => None,
            Err(BoolError::Rejected { reason, .. }) => Some(reason),
            Err(e) => panic!("not a rejection: {e:?}"),
        }
    }
}

fn ring(r: Vec<(NodeId, crate::combinatorics::Wall)>) -> crate::draft::Bound {
    let (nodes, walls) = r.into_iter().unzip();
    crate::draft::Bound::Ring(crate::draft::Ring::new(nodes, walls))
}

fn rim(plane: usize, ccw: bool) -> crate::draft::Bound {
    crate::draft::Bound::Rim { plane, ccw }
}

/// **Two sections of a lateral meet where the line of their planes pierces it.** A band between the
/// floor rim and the slanted section `z = 2 + x/2` crosses itself at `(−4, ±3, 0)`; between the floor
/// and the roof it is whole. A lens between the floor and the slanted section — the two arcs
/// between the two points they cross at, with the same two ends — is one face: two sections by two
/// planes are two curves, and the corners they meet at are its own. Two lenses in a band, between
/// `z = 5` and `z = x + 2` over `x > 3` and between `z = 2 + x/2` and `z = x + 1` over `x > 2`, each
/// pass alone; together the arc at `z = 5` and the arc at `z = x + 1` cross at `(4, ±3, 5)`, inside
/// both (the other pairs of their arcs meet off them: `z = x + 2` and `z = 2 + x/2` at `x = 0`,
/// `z = x + 2` and `z = x + 1` nowhere, each lens's own corners on no plane of the other). And the
/// rim `z = x` touches the rim `z = 5` at `(5, 0, 5)`: a band between it and the roof passes, one
/// between it and `z = 5` meets there.
#[test]
fn two_sections_of_a_lateral_meet_where_their_planes_line_pierces_it() {
    let r = rod();
    let [z0, z5, z10] = r.z;
    assert_eq!(
        r.ask(rim(z0, true), vec![rim(r.slant, false)]),
        Some(RejectReason::FaceBoundsMeet),
        "the slanted rim crosses the floor rim"
    );
    assert_eq!(r.ask(rim(z0, true), vec![rim(z10, false)]), None, "a band");
    let meets =
        crate::combinatorics::section_meets(&r.jd, &r.def, 0, z0, r.slant).expect("two sections");
    let [p, q] = meets[..] else {
        panic!("the two sections cross twice: {meets:?}")
    };
    let lens = ring(vec![(p, r.arc(z0, true)), (q, r.arc(r.slant, false))]);
    assert_eq!(r.ask(lens, Vec::new()), None, "a lens between two sections");
    let band = |holes: Vec<crate::draft::Bound>| {
        r.ask(rim(z0, true), [vec![rim(z10, false)], holes].concat())
    };
    assert_eq!(band(vec![r.lens(z5, r.kiss)]), None, "the lens over x > 3");
    assert_eq!(
        band(vec![r.lens(r.slant, r.steep)]),
        None,
        "the lens over x > 2"
    );
    assert_eq!(
        band(vec![r.lens(z5, r.kiss), r.lens(r.slant, r.steep)]),
        Some(RejectReason::FaceBoundsMeet),
        "two lenses whose arcs cross inside both"
    );
    assert_eq!(
        r.ask(rim(r.touch, true), vec![rim(z10, false)]),
        None,
        "a band between z = x and the roof"
    );
    assert_eq!(
        r.ask(rim(r.touch, true), vec![rim(z5, false)]),
        Some(RejectReason::FaceBoundsMeet),
        "two rims touching at a point"
    );
    let touch =
        crate::combinatorics::section_meets(&r.jd, &r.def, 0, z5, r.touch).expect("two sections");
    assert_eq!(touch.len(), 1, "z = x touches z = 5 once: {touch:?}");
}

/// **A section meets a ruling where the ruling's line crosses its plane, and a corner is no
/// meet.** The panel `x ≥ 3` of the lateral (between the rulings of `x = 3` and the floor and roof
/// rims) is a face — every one of its corners is an arc meeting a ruling. A whole rim at `z = 5`
/// inside it crosses both rulings, and so does a hole whose arcs cross them; a hole whose corners
/// are on the rulings, inside their spans, touches them there; a hole whose corners are off them,
/// on their half of the cylinder and within their heights, does not.
#[test]
fn a_section_meets_a_ruling_where_its_line_crosses_and_a_corner_is_no_meet() {
    let r = rod();
    let [z0, z5, z10] = r.z;
    let (a, b) = ((3.0, 4.0), (3.0, -4.0));
    let panel = || {
        ring(vec![
            (r.corner(z0, r.x3, b.0, b.1), r.arc(z0, true)),
            (r.corner(z0, r.x3, a.0, a.1), r.ruling(r.x3, a.0, a.1, true)),
            (r.corner(z10, r.x3, a.0, a.1), r.arc(z10, false)),
            (
                r.corner(z10, r.x3, b.0, b.1),
                r.ruling(r.x3, b.0, b.1, false),
            ),
        ])
    };
    assert_eq!(r.ask(panel(), Vec::new()), None, "the panel's corners");
    assert_eq!(
        r.ask(panel(), vec![rim(z5, false)]),
        Some(RejectReason::FaceBoundsMeet),
        "a rim across the panel's rulings"
    );
    // The lens between the sections at `z = 5` and `z = x + 2`, which cross at `(3, ±4, 5)` and run
    // between them over `x > 3`: it touches the panel's boundary only at its two corners. Each is on
    // a ruling's span (the arm's second part) and an end of the arcs that meet the ruling there (its
    // third), so both name it.
    assert_eq!(
        r.ask(panel(), vec![r.lens(z5, r.kiss)]),
        Some(RejectReason::FaceBoundsMeet),
        "a hole whose corners are on the rulings"
    );
    // The lens between `z = 2 + x/2` and `z = x + 1` over `x > 2`: its arcs cross the rulings of
    // `x = 3` at `z = 3.5` and `z = 4`, inside the rulings' spans and inside the arcs.
    assert_eq!(
        r.ask(panel(), vec![r.lens(r.slant, r.steep)]),
        Some(RejectReason::FaceBoundsMeet),
        "a hole whose arcs cross the rulings"
    );
    // The lens between the sections at `z = 5` and `z = x + 1` as a second bound (wound as a region
    // of its own — the arm reads a bound's winding only at a node it passes twice), its corners
    // `(4, ±3, 5)` inside the panel: `(4, 3, 5)` is on the same half of the cylinder as the ruling
    // `(3, 4)` and within its height, and is not on it — it is not on the ruling's plane.
    let meets =
        crate::combinatorics::section_meets(&r.jd, &r.def, 0, z5, r.steep).expect("two sections");
    let [p, q] = meets[..] else {
        panic!("the two sections cross twice: {meets:?}")
    };
    let lens = ring(vec![(p, r.arc(z5, true)), (q, r.arc(r.steep, false))]);
    assert_eq!(r.ask(panel(), vec![lens]), None, "a lens inside the panel");
}

/// **On a plane face, a node inside a ruling's span is a meet.** The face of the wall `y = 4` inside
/// the rod, between the floor and roof and the rulings `x = ±3`, passes. A hole whose corners are on
/// the ruling `x = 3` at `z = 3.5` and `z = 4` — where the sections `z = 2 + x/2` and `z = x + 1`
/// cross it — touches the face's boundary there. Each corner is named as the point where its
/// slanted edge's plane crosses the ruling ([`crate::combinatorics::crossing_on_ruling`]), the name
/// the arm's third part gives the meet of that edge and the ruling, so the third part reads it as
/// the edge's own end; only the second part, the node inside the ruling's span, names it. The
/// corners' other edge runs along the ruling's line, as a wall `x = 3` or as a piece of the same
/// ruling, or carries on along the same slanted plane, the hole crossing the ruling at its corners.
/// Each hole winds `−1` against the outer ring's `+1`, the roles the arm's first part reads.
#[test]
fn a_node_inside_a_rulings_span_is_a_meet_on_a_plane_face() {
    use crate::combinatorics::Wall;
    let r = rod();
    let [z0, _, z10] = r.z;
    let y4 = r.y4;
    let face = crate::planes::ClassIx::Plane(y4);
    let (a, b) = ((3.0, 4.0), (-3.0, 4.0));
    let outer = || {
        ring(vec![
            (r.corner(z0, y4, b.0, b.1), Wall::Plane(z0)),
            (r.corner(z0, y4, a.0, a.1), r.ruling(y4, a.0, a.1, true)),
            (r.corner(z10, y4, a.0, a.1), Wall::Plane(z10)),
            (r.corner(z10, y4, b.0, b.1), r.ruling(y4, b.0, b.1, false)),
        ])
    };
    assert_eq!(r.ask_on(face, outer(), Vec::new()), None, "the wall's face");
    let node = |p: [usize; 3]| NodeId::three_planes(Canon3::three(p));
    let (m1, m2) = (
        r.corner(r.slant, y4, a.0, a.1),
        r.corner(r.steep, y4, a.0, a.1),
    );
    let apex = node([y4, r.steep, r.slant]);
    // Down the ruling's line from `m2` to `m1`, so the hole winds against the outer ring.
    let triangle = |along: Wall| {
        ring(vec![
            (m2, along),
            (m1, Wall::Plane(r.slant)),
            (apex, Wall::Plane(r.steep)),
        ])
    };
    let across = ring(vec![
        (apex, Wall::Plane(r.steep)),
        (m2, Wall::Plane(r.steep)),
        (node([y4, r.steep, r.x6]), Wall::Plane(r.x6)),
        (node([y4, r.slant, r.x6]), Wall::Plane(r.slant)),
        (m1, Wall::Plane(r.slant)),
    ]);
    // Each row answers on its own, so switching the arm off shows every row it alone holds.
    let rows = [
        (
            "a hole's edge along the ruling's line, on the wall x = 3",
            r.ask_on(face, outer(), vec![triangle(Wall::Plane(r.x3))]),
        ),
        (
            "a hole's edge along the ruling's line, a piece of the ruling",
            r.ask_on(face, outer(), vec![triangle(r.ruling(y4, a.0, a.1, false))]),
        ),
        (
            "a hole crossing the ruling at its corners",
            r.ask_on(face, outer(), vec![across]),
        ),
    ];
    let wrong: Vec<_> = rows
        .iter()
        .filter(|(_, got)| *got != Some(RejectReason::FaceBoundsMeet))
        .collect();
    assert!(wrong.is_empty(), "cases answered otherwise: {wrong:?}");
}

/// **A lateral pinched at a vertex is one face where each visit leaves by its own sector.** Two
/// notches touching at `(3, 4, 5)` — the material below `z = 5` past `x = 3` gone, and the material
/// above it past `y = 4` — leave the lateral one region whose one loop passes that point twice
/// (`notches_meeting_at_a_point_build`). Spelled as the chart walks it, every arrival leaves by the
/// way out the walk takes there ([`crate::combinatorics::chart_way_out`]); with the upper lobe
/// walked the other way round, the loop crosses itself there.
#[test]
fn a_pinched_lateral_passes_and_a_loop_crossing_itself_there_does_not() {
    let r = rod();
    let [z0, z5, z10] = r.z;
    let (a, b, c) = ((3.0, 4.0), (3.0, -4.0), (-3.0, 4.0));
    let x = r.corner(z5, r.x3, a.0, a.1);
    let (a0, b0, b5) = (
        r.corner(z0, r.x3, a.0, a.1),
        r.corner(z0, r.x3, b.0, b.1),
        r.corner(z5, r.x3, b.0, b.1),
    );
    let (a10, c10, c5) = (
        r.corner(z10, r.y4, a.0, a.1),
        r.corner(z10, r.y4, c.0, c.1),
        r.corner(z5, r.y4, c.0, c.1),
    );
    let walked = ring(vec![
        (a0, r.arc(z0, true)),
        (b0, r.ruling(r.x3, b.0, b.1, true)),
        (b5, r.arc(z5, true)),
        (x, r.ruling(r.y4, a.0, a.1, true)),
        (a10, r.arc(z10, false)),
        (c10, r.ruling(r.y4, c.0, c.1, false)),
        (c5, r.arc(z5, false)),
        (x, r.ruling(r.x3, a.0, a.1, false)),
    ]);
    assert_eq!(
        r.ask(walked, Vec::new()),
        None,
        "the pinch as the chart walks it"
    );
    let crossing = ring(vec![
        (a0, r.arc(z0, true)),
        (b0, r.ruling(r.x3, b.0, b.1, true)),
        (b5, r.arc(z5, true)),
        (x, r.arc(z5, true)),
        (c5, r.ruling(r.y4, c.0, c.1, true)),
        (c10, r.arc(z10, true)),
        (a10, r.ruling(r.y4, a.0, a.1, false)),
        (x, r.ruling(r.x3, a.0, a.1, false)),
    ]);
    assert_eq!(
        r.ask(crossing, Vec::new()),
        Some(RejectReason::FaceBoundsMeet),
        "the upper lobe walked the other way"
    );
}

/// **A lateral pinched where two sections cross leaves each visit by its lines' heights.** A hole
/// of two notches meeting at `(4, 3, 5)`, where the sections `z = 5` and `z = x + 1` cross: one
/// between them over `θ ∈ (−37°, 37°)` (`z = 5` its lower edge), one over `θ ∈ (37°, 53°)` (`z = 5`
/// its upper edge), closed by the ruling `(3, 4)`. At each visit the arrival and a way out leave
/// the node on one side, so which line is higher just past it decides the way out
/// ([`crate::combinatorics::chart_way_out`], with [`crate::combinatorics::line_order`]'s heights).
/// With the second notch walked the other way the loop crosses itself there — a meet no pair of
/// pieces sees, since the node is a corner of every piece at it.
#[test]
fn a_pinch_between_two_sections_leaves_by_their_heights() {
    let r = rod();
    let [z0, z5, z10] = r.z;
    let a = (3.0, 4.0);
    let meets =
        crate::combinatorics::section_meets(&r.jd, &r.def, 0, z5, r.steep).expect("two sections");
    let on_a = |n| {
        crate::combinatorics::node_ruling_side(&r.jd, &r.def, r.x3, n)
            == Some(r.side(r.x3, a.0, a.1))
    };
    let (x, y) = match meets[..] {
        [p, q] if on_a(p) && !on_a(q) => (p, q),
        [p, q] if on_a(q) && !on_a(p) => (q, p),
        _ => panic!("the two sections cross once on each side of x = 3's plane: {meets:?}"),
    };
    let (a5, a4) = (
        r.corner(z5, r.x3, a.0, a.1),
        r.corner(r.steep, r.x3, a.0, a.1),
    );
    let ask = |hole| r.ask(rim(z0, true), vec![rim(z10, false), hole]);
    let walked = ring(vec![
        (x, r.arc(z5, false)),
        (y, r.arc(r.steep, true)),
        (x, r.arc(z5, true)),
        (a5, r.ruling(r.x3, a.0, a.1, false)),
        (a4, r.arc(r.steep, false)),
    ]);
    assert_eq!(ask(walked), None, "the pinch as the chart walks it");
    let crossing = ring(vec![
        (x, r.arc(z5, false)),
        (y, r.arc(r.steep, true)),
        (x, r.arc(r.steep, true)),
        (a4, r.ruling(r.x3, a.0, a.1, true)),
        (a5, r.arc(z5, false)),
    ]);
    assert_eq!(
        ask(crossing),
        Some(RejectReason::FaceBoundsMeet),
        "the second notch walked the other way"
    );
}

/// **Two notches touching at one point of a rod's lateral build, in either order** — the 3-4-5
/// rod `r = 5` over `z ∈ [0, 10]` less `x ≥ 3, z ≤ 5` and `y ≥ 4, z ≥ 5`, which meet only at
/// `(3, 4, 5)`. The volume is the rod's less the two segments of the disk (`r² acos(d/r) −
/// d√(r² − d²)` at `d = 3` and `4`) five deep each, and the lateral is one face whose loop passes a
/// vertex twice — the premise the arm's first part reads on a real result.
#[test]
fn notches_meeting_at_a_point_build() {
    let segment = |d: f64| 25.0 * (d / 5.0).acos() - d * (25.0 - d * d).sqrt();
    let want = 250.0 * std::f64::consts::PI - 5.0 * (segment(3.0) + segment(4.0));
    for order in [0, 1] {
        let mut m = Model::new();
        let rod = crate::fixtures::cylinder_with_seam(
            &mut m,
            Point3::from_array([0.0, 0.0, 0.0]),
            Vector3::from_array([0.0, 0.0, 1.0]),
            Vector3::from_array([1.0, 0.0, 0.0]),
            5.0,
            10.0,
        )
        .solid;
        let low = crate::fixtures::cuboid(&mut m, [3.0, -6.0, -1.0], [6.0, 6.0, 5.0]);
        let high = crate::fixtures::cuboid(&mut m, [-6.0, 4.0, 5.0], [6.0, 6.0, 11.0]);
        let (first, second) = if order == 0 { (low, high) } else { (high, low) };
        let one = crate::boolean(&mut m, BoolKind::Cut, rod, first).expect("the first notch");
        let out = crate::boolean(&mut m, BoolKind::Cut, one[0], second).expect("the second");
        assert_eq!(out.len(), 1, "order {order}: one body");
        assert!(nacre_validate::validate(&m).is_empty(), "order {order}");
        let v = nacre_props::mass_props(&m, out[0]).expect("props").volume;
        assert!(
            (v - want).abs() < 1e-9 * want,
            "order {order}: {v} against {want}"
        );
        let at = super::at_point(&m, out[0], [3.0, 4.0, 5.0]);
        let pinched = at.faces.iter().any(|(f, loops)| {
            matches!(
                m.surface(m.face(*f).surface),
                nacre_topo::Surface::Cylinder { .. }
            ) && loops.contains(&2)
        });
        assert!(
            at.vertices.len() == 1 && pinched,
            "order {order}: the lateral passes (3, 4, 5), one vertex, twice: {:?} at {:?}",
            at.faces,
            at.vertices
        );
    }
}
