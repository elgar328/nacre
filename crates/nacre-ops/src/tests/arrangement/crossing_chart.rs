//! The chart of a cylinder another solid's cylinder crosses, held against the solids themselves.

use super::*;
use crate::arrangement::cyl_chart::{Chart, Line, chart_of, regions};
use crate::combinatorics::Said;
use crate::fixtures::{cuboid, cylinder_with_seam};
use crate::planes::LateralCrossing;
use nacre_exact::cylinder_pair::{
    Frame, Pair, PairCurve, PairMeet, PieceEnds, PlaceKind, PointKind, plane_cylinder_pair,
};
use nacre_exact::{BigRat, NumDef, Rat};

pub(super) type V = [f64; 3];
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A solid said twice: built by the kernel, and asked whether it holds a point.
#[derive(Clone, Copy, Debug)]
pub(super) enum Prim {
    /// Base, unit axis, unit seam, radius, height.
    Rod(V, V, V, f64, f64),
    Box(V, V),
    /// Above `z = c + kx`, below `z = 6`, over `|x| < 2`, `|y| < 3`.
    Roof(f64, f64),
}

impl Prim {
    pub(super) fn build(self, m: &mut Model) -> Handle<Solid> {
        match self {
            Prim::Rod(o, d, s, r, h) => {
                cylinder_with_seam(
                    m,
                    Point3::from_array(o),
                    Vector3::from_array(d),
                    Vector3::from_array(s),
                    r,
                    h,
                )
                .solid
            }
            Prim::Box(a, b) => cuboid(m, a, b),
            Prim::Roof(c, k) => super::pair_contact::zx_prism(
                m,
                -3.0,
                6.0,
                [
                    [c - 2.0 * k, -2.0],
                    [c + 2.0 * k, 2.0],
                    [6.0, 2.0],
                    [6.0, -2.0],
                ],
            ),
        }
    }
    fn holds(self, p: V) -> bool {
        match self {
            Prim::Rod(o, d, _, r, h) => {
                let w = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
                let z = dot(w, d);
                z > 0.0 && z < h && dot(w, w) - z * z < r * r
            }
            Prim::Box(a, b) => (0..3).all(|i| a[i] < p[i] && p[i] < b[i]),
            Prim::Roof(c, k) => {
                p[0].abs() < 2.0 && p[1].abs() < 3.0 && p[2] < 6.0 && p[2] > c + k * p[0]
            }
        }
    }
}

#[derive(Clone)]
pub(super) struct Body(pub(super) Prim, pub(super) Vec<(BoolKind, Prim)>);
impl Body {
    pub(super) fn build(&self, m: &mut Model) -> Handle<Solid> {
        let first = self.0.build(m);
        self.1.iter().fold(first, |a, &(kind, p)| {
            let b = p.build(m);
            let out = boolean(m, kind, a, b).expect("the operand builds");
            assert_eq!(out.len(), 1);
            out[0]
        })
    }
    fn holds(&self, p: V) -> bool {
        self.1
            .iter()
            .fold(self.0.holds(p), |a, (kind, b)| match kind {
                BoolKind::Fuse => a || b.holds(p),
                BoolKind::Cut => a && !b.holds(p),
                BoolKind::Common => a && b.holds(p),
            })
    }
}

/// A crossed class's part in a result: whose laterals cross it, class by class, and its faces, one
/// word each ([`word`]).
pub(super) type Shape = (Vec<SolidSide>, String);

/// A face by its boundary walks: `+` and `-` go round the cylinder, `o` does not.
fn word(windings: &[i64]) -> String {
    let mut w: Vec<char> = windings
        .iter()
        .map(|w| match w {
            1 => '+',
            -1 => '-',
            0 => 'o',
            _ => panic!("a walk goes round {w} times"),
        })
        .collect();
    w.sort_unstable();
    w.into_iter().collect()
}

/// The plane faces of `kind` on the two solids, and what the planes found of the cylinders.
fn traced(
    m: &Model,
    kind: BoolKind,
    [a, b]: [Handle<Solid>; 2],
    setup: &PlaneSetup,
    jd: &Judge<'_, WorkingPlane>,
) -> Result<(Vec<LocalFace>, Curved), BoolError> {
    let trace_in = combinatorics::trace_input(
        m,
        [(a, &setup.inc_a), (b, &setup.inc_b)],
        &setup.surf_ix,
        setup.planes.len(),
        jd,
        &setup.plane_ix,
        &setup.cyls,
    );
    trace_result_faces_full_for_test(
        m,
        kind,
        a,
        b,
        jd,
        &setup.planes,
        &setup.plane_ix,
        &setup.cyls,
        setup.n_a,
        &setup.class_owner,
        &trace_in,
    )
}

/// Every face of `kind` on the two solids, before any is a face of the model.
pub(super) fn result_faces(
    m: &Model,
    kind: BoolKind,
    solids: [Handle<Solid>; 2],
    setup: &PlaneSetup,
    jd: &Judge<'_, WorkingPlane>,
) -> Vec<LocalFace> {
    let (faces, curved) = traced(m, kind, solids, setup, jd).expect("traces");
    let whole = whole_result_faces(
        kind,
        jd,
        &setup.cyls,
        faces,
        &curved,
        &setup.planes,
        &setup.plane_ix,
    );
    whole.expect("the result's faces").0
}

/// **A chart with one ruling is cut at its slit** — a rod touching a block's wall its whole height.
/// The block less the rod keeps the two wedges beside the line, and the bore's face is cut there: one
/// walk, up one side of the line and down the other, and no cell across it. The part in common is
/// the rod's, its face running on across the line between two walks round.
#[test]
fn a_chart_with_one_ruling_is_cut_at_its_slit() {
    let block = Prim::Box([0.0; 3], [2.0; 3]);
    let rod = Prim::Rod([0.5, 1.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.5, 4.0);
    for (kind, want, across) in [(BoolKind::Cut, "o", 0), (BoolKind::Common, "+-", 2)] {
        let mut m = Model::new();
        let solids = [block, rod].map(|p| p.build(&mut m));
        let mut setup =
            plane_index_setup::<nacre_exact::Rat>(&m, solids[0], solids[1]).expect("the gate");
        // What the cut parts at the line is said before the arrangement (`WorkingCyl::parting`).
        let stretches = crate::assembly::tangent_stretches(&setup.tangencies).expect("one line");
        if kind == BoolKind::Cut {
            setup.cyls[0].parting.push(stretches[0].wall);
        }
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        let cyls = &setup.cyls;
        let (_, curved) = traced(&m, kind, solids, &setup, &jd).expect("traces");
        let chart = chart_of(&jd, cyls, 0, &curved).expect("a chart");
        assert_eq!(chart.events.len(), 1, "{kind:?}");
        let cells = chart.cells();
        let read = |c| chart.read_cell(&jd, cyls, 0, kind, c, &curved);
        let reads: Vec<_> = (cells.iter().map(read))
            .collect::<Result<_, _>>()
            .expect("the cells read");
        let found = regions::regions(&jd, cyls, 0, kind, &chart, &cells, &reads)
            .unwrap_or_else(|e| panic!("{kind:?}: {e:?}"));
        let faces: Vec<String> = found.windings(&chart).iter().map(|w| word(w)).collect();
        assert_eq!(faces, [want], "{kind:?}");
        let kept = reads.iter().position(|r| r.emit == Some(true));
        let kept = kept.expect("a cell is a face");
        let round = found.neighbours[kept]
            .iter()
            .filter(|&&y| y == kept)
            .count();
        assert_eq!(round, across, "{kind:?}");
    }
}

/// The solids whose lateral faces cross at a stretch of `x`.
fn crossed_by(x: &LateralCrossing) -> impl Iterator<Item = SolidSide> {
    [SolidSide::A, SolidSide::B]
        .into_iter()
        .filter(|s| x.sheets.iter().any(|of| of[s.ix()].there != [false; 2]))
}

/// Every cell of every crossed cylinder's chart, against the solids: its middle just inside and
/// just outside the cylinder says what is kept there and whether a face of the result is.
pub(super) fn check(name: &str, kind: BoolKind, a: &Body, b: &Body) -> Vec<Shape> {
    let mut m = Model::new();
    let (sa, sb) = (a.build(&mut m), b.build(&mut m));
    let setup = plane_index_setup::<nacre_exact::Rat>(&m, sa, sb)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let cyls = &setup.cyls;
    let (_, curved) = traced(&m, kind, [sa, sb], &setup, &jd)
        .unwrap_or_else(|e| panic!("{name}, {kind:?}: {e:?}"));
    let mut shapes = Vec::new();
    for k in 0..cyls.len() {
        if cyls[k].crossings.is_empty() {
            continue;
        }
        // A ruling two cylinders share is no line of the chart.
        for (c, x) in cyls[k].crossings.iter().enumerate() {
            for (p, piece) in x.pieces.iter().enumerate() {
                let (Some(run), PairCurve::Lines(feet)) = (piece.run.upright(), &x.curve) else {
                    continue;
                };
                let near = |n: &NumDef| n.nearest_f64().expect("a figure");
                let foot = [0, 1, 2].map(|i| near(&feet[piece.local][i]));
                let d = cyls[k].def.dir().map(|d| d.to_f64());
                let o = cyls[k].def.origin().map(|o| o.to_f64());
                let [lo, hi] = [0, 1].map(|i| near(&run.heights[i]));
                let up = dot(foot, d) - dot(o, d);
                let at = |z: f64| core::array::from_fn(|i| foot[i] + (z - up) * d[i]);
                sheets_stand(name, [a, b], cyls, k, (c, p), at(0.437 * lo + 0.563 * hi));
            }
        }
        let def = &cyls[k].def;
        let chart = chart_of(&jd, cyls, k, &curved).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let cells = chart.cells();
        let reads: Vec<_> = cells
            .iter()
            .map(|c| {
                chart
                    .read_cell(&jd, cyls, k, kind, c, &curved)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            })
            .collect();
        let found = regions::regions(&jd, cyls, k, kind, &chart, &cells, &reads)
            .unwrap_or_else(|e| panic!("{name}, {kind:?}, class {k}: {e:?}"));
        let seen = against_the_solids(name, kind, a, b, &chart, &jd, def, &cells, &reads, cyls, k);
        assert_eq!(
            seen,
            cells.len(),
            "{name}, {kind:?}, class {k}: cells sampled"
        );
        let mut faces: Vec<String> = found.windings(&chart).iter().map(|w| word(w)).collect();
        faces.sort_unstable();
        let by = cyls[k].crossings.iter().flat_map(crossed_by).collect();
        shapes.push((by, faces.join(" ")));
    }
    shapes
}

#[allow(clippy::too_many_arguments)]
fn against_the_solids(
    name: &str,
    kind: BoolKind,
    a: &Body,
    b: &Body,
    chart: &Chart,
    jd: &Judge<'_, WorkingPlane>,
    def: &nacre_topo::CylinderRat,
    cells: &[crate::arrangement::cyl_chart::Cell],
    reads: &[crate::arrangement::cyl_chart::CellRead<'_>],
    cyls: &[WorkingCyl],
    k: usize,
) -> usize {
    let f = |v: [Rat; 3]| v.map(|x| x.to_f64());
    let (o, dir, s) = (f(def.origin()), f(def.dir()), f(def.ref_dir()));
    let r = def.radius_f64().expect("a radius");
    let t = cross(dir, s);
    let frame = Frame::new(def);
    let at: Vec<_> = chart.events.iter().map(|e| e.at.1.clone()).collect();
    let rr = Rat::from_decimal(r).expect("a decimal radius");
    let big = |x: Rat| NumDef::rat(BigRat::from(x));
    let (oq, dq, sq) = (
        def.origin().map(big),
        def.dir().map(big),
        def.ref_dir().map(big),
    );
    let tq: [NumDef; 3] = core::array::from_fn(|i| {
        let (j, l) = ((i + 1) % 3, (i + 2) % 3);
        dq[j].mul(&sq[l]).sub(&dq[l].mul(&sq[j]))
    });
    let mut hit = vec![false; cells.len()];
    let n = 60i128;
    for i in -4 * n..=4 * n {
        // The tangent of half the angle, over both halves of the circle.
        let (p, q) = if i.abs() <= 2 * n {
            (i, 2 * n + 1)
        } else {
            ((4 * n + 1) * i.signum(), 2 * (4 * n - i.abs()) + 1)
        };
        let w = p * p + q * q;
        let (c, sn) = [q * q - p * p, 2 * p * q]
            .map(|x| Rat::new(x, w).expect("a small fraction"))
            .into();
        let point: [NumDef; 3] = core::array::from_fn(|i| {
            let across = big(c).mul(&sq[i]).add(&big(sn).mul(&tq[i]));
            oq[i].add(&big(rr).mul(&across))
        });
        let (ruling, _) = frame.ruling_of(&point);
        if at.iter().any(|x| x.about_seam(&ruling).is_eq()) {
            continue;
        }
        let slab = if at.is_empty() {
            0
        } else {
            (at.iter().filter(|x| x.about_seam(&ruling).is_lt()).count() + at.len() - 1) % at.len()
        };
        let (c, sn) = (c.to_f64(), sn.to_f64());
        let radial: V = core::array::from_fn(|i| c * s[i] + sn * t[i]);
        let foot: V = core::array::from_fn(|i| o[i] + r * radial[i]);
        let height = |l: usize| -> f64 {
            match chart.lines[l] {
                Line::Section(pc) => {
                    let w = jd.world_rat(pc).expect("stated").map(|x| x.to_f64());
                    -(dot([w[0], w[1], w[2]], foot) + w[3]) / dot([w[0], w[1], w[2]], dir)
                }
                Line::Branch {
                    crossing,
                    piece,
                    leg,
                } => {
                    let branch = cyls[k].crossings[crossing].pieces[piece].run.legs()[leg].branch;
                    let d2 = other_def(cyls, k, crossing);
                    let (o2, m2) = (f(d2.origin()), f(d2.dir()));
                    let r2 = d2.radius_f64().unwrap();
                    let w: V = core::array::from_fn(|i| foot[i] - o2[i]);
                    let (wx, dx) = (cross(w, m2), cross(dir, m2));
                    let (qa, qb, qc) = (
                        dot(dx, dx),
                        dot(wx, dx),
                        dot(wx, wx) - r2 * r2 * dot(m2, m2),
                    );
                    let root = (qb * qb - qa * qc).max(0.0).sqrt();
                    (if branch.upper { -qb + root } else { -qb - root }) / qa
                }
            }
        };
        let z: Vec<f64> = chart.slabs[slab].iter().map(|&l| height(l)).collect();
        assert!(z.is_sorted(), "{name}, class {k}, slab {slab}: {z:?}");
        for (i, &l) in chart.slabs[slab].iter().enumerate() {
            let alone = z[i.saturating_sub(1)..=(i + 1).min(z.len() - 1)]
                .iter()
                .filter(|&x| (x - z[i]).abs() < 1e-3)
                .count();
            if let (
                Line::Branch {
                    crossing, piece, ..
                },
                1,
            ) = (chart.lines[l], alone)
            {
                let p = core::array::from_fn(|c| foot[c] + z[i] * dir[c]);
                sheets_stand(name, [a, b], cyls, k, (crossing, piece), p);
            }
        }
        for (ci, cell) in cells.iter().enumerate().filter(|(_, c)| c.slab == slab) {
            let (z0, z1) = (z[cell.gap], z[cell.gap + 1]);
            if z1 - z0 < 1e-4 {
                continue;
            }
            let mid = 0.5 * (z0 + z1);
            let near = |e: f64| -> V {
                core::array::from_fn(|i| o[i] + (r + e) * radial[i] + mid * dir[i])
            };
            let kept = |p: V| crate::draft::keep(kind, a.holds(p), b.holds(p));
            let (inside, outside) = (kept(near(-1e-7)), kept(near(1e-7)));
            hit[ci] = true;
            assert_eq!(
                reads[ci].emit,
                Some(inside != outside),
                "{name}, {kind:?}, class {k}: a face at {:?}, {cell:?}",
                near(0.0)
            );
            // Where no face is there is nothing to read a side off.
            if !reads[ci].present {
                continue;
            }
            assert_eq!(
                reads[ci].inside_kept,
                Some(inside),
                "{name}, {kind:?}, class {k}: which side at {:?}",
                near(0.0)
            );
        }
    }
    hit.iter().filter(|&&h| h).count()
}

/// **The sheets a stretch of two cylinders' curve is recorded with are the faces the solids have about
/// `p`**, a point of it: a hundred-thousandth to either side along each cylinder, a solid has a face
/// where it is on one side of that cylinder and not on the other.
fn sheets_stand(
    name: &str,
    solids: [&Body; 2],
    cyls: &[WorkingCyl],
    k: usize,
    (crossing, piece): (usize, usize),
    p: V,
) {
    let x = &cyls[k].crossings[crossing];
    let round = [&cyls[k].def, other_def(cyls, k, crossing)].map(|c| {
        let f = |v: [Rat; 3]| v.map(|x| x.to_f64());
        let (o, d) = (f(c.origin()), f(c.dir()));
        let d = d.map(|x| x / dot(d, d).sqrt());
        (o, d, c.radius_f64().expect("a radius"))
    });
    // The foot of a point on an axis, and the unit way out from it.
    let out = |(o, d, _): (V, V, f64), p: V| {
        let w: V = core::array::from_fn(|i| p[i] - o[i]);
        let t = dot(w, d);
        let across: V = core::array::from_fn(|i| w[i] - t * d[i]);
        let r = dot(across, across).sqrt();
        (
            core::array::from_fn(|i| o[i] + t * d[i]),
            across.map(|x| x / r),
        )
    };
    let there = |on: usize, inside: bool| -> [bool; 2] {
        let [n, m]: [V; 2] = [on, 1 - on].map(|c| out(round[c], p).1);
        let c = dot(n, m);
        let step = if inside { -1e-5 } else { 1e-5 } / (1.0 - c * c).sqrt();
        let near: V = core::array::from_fn(|i| p[i] + step * (m[i] - c * n[i]));
        let (foot, way): (V, V) = out(round[on], near);
        let at = |r: f64| core::array::from_fn(|i| foot[i] + r * way[i]);
        let r = round[on].2;
        solids.map(|s| s.holds(at(r - 1e-8)) != s.holds(at(r + 1e-8)))
    };
    let seen = [0, 1].map(|on| [true, false].map(|inside| there(on, inside)));
    for s in 0..2 {
        let got = x.sheets[piece][s];
        assert_eq!(
            [got.here, got.there],
            seen.map(|at| at.map(|of| of[s])),
            "{name}, class {k}: the sheets of solid {s} about {p:?}"
        );
    }
}

/// The other cylinder of a crossing: the one class whose crossings read the same curve back.
fn other_def(cyls: &[WorkingCyl], k: usize, crossing: usize) -> &nacre_topo::CylinderRat {
    let x = &cyls[k].crossings[crossing];
    &cyls[x.other].def
}

pub(super) const X: V = [1.0, 0.0, 0.0];
pub(super) const Y: V = [0.0, 1.0, 0.0];
pub(super) const Z: V = [0.0, 0.0, 1.0];

/// The layouts: a name, two solids, and what each crossed class's faces read as ([`word`]) in the
/// Fuse, the two Cuts and the Common.
fn rows() -> Vec<(&'static str, Body, Body, Vec<[&'static str; 4]>)> {
    let boss = |seam| Body(Prim::Rod([0.0; 3], Z, seam, 1.0, 4.0), vec![]);
    let pin = |o, d, s, r, h| Body(Prim::Rod(o, d, s, r, h), vec![]);
    let up = [-0.28, 0.0, 0.96];
    let tilt = [0.96, 0.0, 0.28];
    vec![
        (
            "through",
            boss(X),
            pin([-2.0, 0.0, 2.0], X, Z, 0.5, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "through, seam off",
            boss(Y),
            pin([-2.0, 0.0, 2.0], X, Y, 0.5, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "ends inside",
            boss(Y),
            pin([0.0, 0.1, 2.0], X, Y, 0.5, 4.0),
            vec![["+-o", "+-o", "o", "o"], ["+-", "+-", "+-", "+-"]],
        ),
        (
            "bite",
            boss(X),
            pin([-2.0, 0.8, 2.0], X, Y, 0.5, 4.0),
            vec![["+-o", "+-o", "o", "o"], ["+-o", "o", "+-o", "o"]],
        ),
        (
            "bite, seams across",
            boss(Y),
            pin([-2.0, 0.8, 2.0], X, [0.0, -1.0, 0.0], 0.5, 4.0),
            vec![["+-o", "+-o", "o", "o"], ["+-o", "o", "+-o", "o"]],
        ),
        (
            "tilted",
            boss(X),
            pin([-1.92, 0.1, 1.44], tilt, up, 0.4, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "wider",
            Body(Prim::Rod([0.0, 0.0, -4.0], Z, X, 0.5, 8.0), vec![]),
            pin([-3.0, 0.0, 0.0], X, Y, 2.0, 6.0),
            vec![
                ["+- +-", "+- +-", "+-", "+-"],
                ["+-oo", "o o", "+-oo", "o o"],
            ],
        ),
        (
            "two pins",
            boss(X),
            Body(
                Prim::Box([1.5, -0.4, 0.2], [2.5, 0.9, 3.8]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-1.9, 0.0, 1.0], X, Z, 0.3, 4.0)),
                    (BoolKind::Fuse, Prim::Rod([-1.9, 0.2, 3.0], X, Z, 0.4, 4.0)),
                ],
            ),
            vec![
                ["+-oooo", "+-oooo", "o o o o", "o o o o"],
                ["+- +-", "+-", "+- +-", "+-"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        // Two curves that turn on one ruling of the boss.
        (
            "two pins, one above the other",
            boss(X),
            Body(
                Prim::Box([1.5, -0.6, 0.2], [2.5, 0.9, 3.8]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-1.9, 0.0, 1.0], X, Z, 0.3, 4.0)),
                    (BoolKind::Fuse, Prim::Rod([-1.9, 0.0, 3.0], X, Z, 0.3, 4.0)),
                ],
            ),
            vec![
                ["+-oooo", "+-oooo", "o o o o", "o o o o"],
                ["+- +-", "+-", "+- +-", "+-"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        // One curve starts on the ruling where the other stops, at `y = 0.1`.
        (
            "two pins, one turn shared",
            boss(X),
            Body(
                Prim::Box([1.5, -0.6, 0.2], [2.5, 0.9, 3.8]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-1.9, -0.2, 1.0], X, Z, 0.3, 4.0)),
                    (BoolKind::Fuse, Prim::Rod([-1.9, 0.4, 3.0], X, Z, 0.3, 4.0)),
                ],
            ),
            vec![
                ["+-oooo", "+-oooo", "o o o o", "o o o o"],
                ["+- +-", "+-", "+- +-", "+-"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "bitten band",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![
                    (
                        BoolKind::Fuse,
                        Prim::Box([0.5, -2.0, -1.0], [3.0, 2.0, 0.5]),
                    ),
                    (BoolKind::Fuse, Prim::Box([0.5, -2.0, 3.5], [3.0, 2.0, 5.0])),
                ],
            ),
            pin([-3.0, 0.0, 2.0], X, Z, 0.2, 6.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "bore and tunnel",
            Body(
                Prim::Box([-10.0, -10.0, -1.5], [10.0, 10.0, 1.5]),
                vec![(
                    BoolKind::Cut,
                    Prim::Rod([0.0, 0.0, -10.0], Z, [0.0, -1.0, 0.0], 3.0, 20.0),
                )],
            ),
            pin([0.0, -25.0, 0.0], Y, Z, 1.0, 50.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +- +-", "+- +-", "+- +- +-", "+- +-"],
            ],
        ),
        (
            "window beside",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Box([-2.0, -0.6, 2.8], [2.0, 0.6, 3.6]))],
            ),
            pin([-2.0, 0.0, 1.4], X, Y, 0.5, 4.0),
            vec![
                ["+-oooo", "+-oooo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        // The roof's section crosses the rim at `y = ±4/5`, and the pin turns at `y = 4/5`.
        (
            "a turn where two sections cross",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Roof(3.7, 0.5))],
            ),
            pin([-2.0, 0.1, 1.5], X, Y, 0.7, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "two bosses on a bar",
            Body(
                Prim::Box([-3.0, -0.5, -1.0], [3.0, 0.5, 0.5]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-2.0, 0.0, 0.1], Z, X, 0.8, 4.0)),
                    (BoolKind::Fuse, Prim::Rod([2.0, 0.1, 0.1], Z, Y, 0.7, 4.0)),
                ],
            ),
            pin([-4.0, 0.0, 2.0], X, Z, 0.4, 8.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +- +-", "+- +-", "+- +- +-", "+- +-"],
            ],
        ),
        // One cylinder class holds a face of each solid, and the second solid's pin crosses the first's.
        (
            "both solids on one cylinder",
            boss(X),
            Body(
                Prim::Box([1.5, -0.4, 1.0], [2.5, 0.4, 7.5]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-2.0, 0.0, 2.0], X, Z, 0.3, 4.0)),
                    (
                        BoolKind::Fuse,
                        Prim::Box([-0.4, -0.35, 6.0], [2.0, 0.35, 7.0]),
                    ),
                    (BoolKind::Fuse, Prim::Rod([0.0, 0.0, 3.0], Z, X, 1.0, 3.5)),
                ],
            ),
            vec![
                ["+-oo", "+-oo", "+- o o", "+- o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        // Each solid's pin crosses the other's face of the cylinder they share.
        (
            "each crosses the other on one cylinder",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![
                    (
                        BoolKind::Fuse,
                        Prim::Box([-0.4, -0.4, -1.0], [0.4, 2.5, 0.3]),
                    ),
                    (
                        BoolKind::Fuse,
                        Prim::Box([-0.4, 1.5, -1.0], [0.4, 2.5, 5.6]),
                    ),
                    (
                        BoolKind::Fuse,
                        Prim::Rod([0.0, 2.0, 5.0], [0.0, -1.0, 0.0], X, 0.3, 4.0),
                    ),
                ],
            ),
            Body(
                Prim::Box([1.5, -0.4, 1.0], [2.5, 0.4, 7.5]),
                vec![
                    (BoolKind::Fuse, Prim::Rod([-2.0, 0.0, 2.0], X, Z, 0.3, 4.0)),
                    (
                        BoolKind::Fuse,
                        Prim::Box([-0.4, -0.35, 6.0], [2.0, 0.35, 7.0]),
                    ),
                    (BoolKind::Fuse, Prim::Rod([0.0, 0.0, 3.0], Z, X, 1.0, 3.5)),
                ],
            ),
            vec![
                ["+-oooo", "+-oo o o", "+-oo o o", "+- o o o o"],
                ["+- +-", "+- +-", "+-", "+-"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "blind bore",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Rod([0.0, 0.0, 3.0], Z, Y, 0.5, 2.0))],
            ),
            pin([-2.0, 0.1, 1.5], X, Y, 0.3, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "a roof across the rim",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Roof(3.7, 0.5))],
            ),
            pin([-2.0, 0.1, 1.5], X, Y, 0.3, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +-", "+-", "+- +-", "+-"],
            ],
        ),
        (
            "the pin crosses the roofed side",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Roof(3.25, 0.5))],
            ),
            pin([-0.2, 0.1, 2.5], X, Z, 0.5, 3.0),
            vec![["+-o", "+-o", "o", "o"], ["+-", "+-", "+-", "+-"]],
        ),
        // Two side faces on one cylinder class, and a pin across both.
        (
            "fork",
            Body(
                Prim::Rod([0.0; 3], Z, X, 1.0, 4.0),
                vec![(BoolKind::Cut, Prim::Box([-0.2, -2.0, 1.0], [0.2, 2.0, 5.0]))],
            ),
            pin([-2.0, 0.0, 2.5], X, Z, 0.3, 4.0),
            vec![
                ["+-oo", "+-oo", "o o", "o o"],
                ["+- +- +-", "+- +-", "+- +- +-", "+- +-"],
            ],
        ),
    ]
}

/// [`rows`] whose curve crosses itself: at two points, and at one, each from two seams.
fn singular_rows() -> Vec<(&'static str, Body, Body, Vec<[&'static str; 4]>)> {
    let rod = |o, d, s, r, h| Body(Prim::Rod(o, d, s, r, h), vec![]);
    let cross = vec![
        ["+- +-", "+- +-", "o o", "o o"],
        ["+- +-", "o o", "+- +-", "o o"],
    ];
    // Through the thin side the two loops are one walk: up to the point and back.
    let eight = vec![["+-o", "+-o", "o o", "o o"], ["+- +-", "o", "+- +-", "o"]];
    vec![
        (
            "cross",
            rod([0.0; 3], Z, X, 1.0, 6.0),
            rod([-3.0, 0.0, 3.0], X, Z, 1.0, 6.0),
            cross.clone(),
        ),
        (
            "cross, seams at the points",
            rod([0.0; 3], Z, Y, 1.0, 6.0),
            rod([-3.0, 0.0, 3.0], X, Y, 1.0, 6.0),
            cross,
        ),
        (
            "eight",
            rod([0.0; 3], Z, X, 2.0, 8.0),
            rod([-4.0, 1.0, 4.0], X, Z, 1.0, 8.0),
            eight.clone(),
        ),
        (
            "eight, seams at the point",
            rod([0.0; 3], Z, Y, 2.0, 8.0),
            rod([-4.0, 1.0, 4.0], X, Y, 1.0, 8.0),
            eight,
        ),
    ]
}

/// Each operation with its operands both ways round, and the column of [`rows`] it reads.
pub(super) const WAYS: [(BoolKind, bool, usize); 6] = [
    (BoolKind::Fuse, false, 0),
    (BoolKind::Fuse, true, 0),
    (BoolKind::Cut, false, 1),
    (BoolKind::Cut, true, 2),
    (BoolKind::Common, false, 3),
    (BoolKind::Common, true, 3),
];

/// The lines [`volumes`] sums along, and two axes across them: square to no axis, plane or side of a
/// layout, so no height jumps from one line to the next.
const ALONG: V = [0.48, 0.64, 0.6];
const ACROSS: [V; 2] = [[0.8, -0.6, 0.0], [0.36, 0.48, -0.8]];

impl Prim {
    /// The slabs of a solid with flat sides alone: a normal, and the two values between which it is.
    fn slabs(self) -> Option<[(V, f64, f64); 3]> {
        match self {
            Prim::Rod(..) => None,
            Prim::Box(a, b) => Some([(X, a[0], b[0]), (Y, a[1], b[1]), (Z, a[2], b[2])]),
            // Its slant and its top are no pair, so each side's far end is where the other ends it.
            Prim::Roof(c, k) => Some([(X, -2.0, 2.0), (Y, -3.0, 3.0), (Z, c - 2.0 * k, 6.0)]),
        }
    }

    /// Where the line `p + t·ALONG` enters the solid and leaves it. Every one of them is convex, so
    /// it is one stretch.
    fn stretch(self, p: V) -> Option<[f64; 2]> {
        // Where the line is between two planes of one normal.
        let between = |(n, lo, hi): (V, f64, f64)| {
            let (a, b) = (dot(p, n), dot(ALONG, n));
            let ends = [(lo - a) / b, (hi - a) / b];
            [ends[0].min(ends[1]), ends[0].max(ends[1])]
        };
        let mut parts: Vec<[f64; 2]> = self.slabs().into_iter().flatten().map(between).collect();
        match self {
            Prim::Rod(o, d, _, r, h) => {
                let from = dot(o, d);
                parts.push(between((d, from, from + h)));
                let w: V = core::array::from_fn(|i| p[i] - o[i]);
                let (wd, ud) = (dot(w, d), dot(ALONG, d));
                let (a, b, c) = (
                    1.0 - ud * ud,
                    dot(w, ALONG) - wd * ud,
                    dot(w, w) - wd * wd - r * r,
                );
                let root = (b * b - a * c).max(0.0).sqrt();
                parts.push([(-b - root) / a, (-b + root) / a]);
            }
            Prim::Roof(c, k) => parts.push(between(([-k, 0.0, 1.0], c, f64::INFINITY))),
            Prim::Box(..) => {}
        }
        let lo = parts.iter().map(|s| s[0]).fold(f64::NEG_INFINITY, f64::max);
        let hi = parts.iter().map(|s| s[1]).fold(f64::INFINITY, f64::min);
        (lo < hi).then_some([lo, hi])
    }

    /// The furthest the solid reaches against and along the unit `e`.
    fn reach(self, e: V) -> [f64; 2] {
        let mut out = [0.0; 2];
        match self {
            Prim::Rod(o, d, _, r, h) => {
                let (from, to) = (dot(o, e), dot(o, e) + h * dot(d, e));
                let wide = r * (1.0 - dot(d, e).powi(2)).max(0.0).sqrt();
                out = [from.min(to) - wide, from.max(to) + wide];
            }
            Prim::Box(..) | Prim::Roof(..) => {
                for (n, lo, hi) in self.slabs().into_iter().flatten() {
                    let ends = [lo * dot(n, e), hi * dot(n, e)];
                    out[0] += ends[0].min(ends[1]);
                    out[1] += ends[0].max(ends[1]);
                }
            }
        }
        out
    }
}

/// The volumes of `a`, of `b` and of what they share, off the solids' own statement: over a grid of
/// parallel lines, each cut where it enters or leaves a primitive and every stretch between two cuts
/// asked at its middle.
pub(super) fn volumes(a: &Body, b: &Body) -> [f64; 3] {
    const N: usize = 400;
    let prims: Vec<Prim> = [a, b]
        .iter()
        .flat_map(|s| std::iter::once(s.0).chain(s.1.iter().map(|&(_, p)| p)))
        .collect();
    let [(x0, dx), (y0, dy)] = ACROSS.map(|e| {
        let (lo, hi) = prims
            .iter()
            .map(|p| p.reach(e))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), [l, h]| {
                (lo.min(l), hi.max(h))
            });
        (lo, (hi - lo) / N as f64)
    });
    let mut sum = [0.0; 3];
    let mut cuts = Vec::new();
    for i in 0..N * N {
        let (x, y) = (
            x0 + ((i % N) as f64 + 0.5) * dx,
            y0 + ((i / N) as f64 + 0.5) * dy,
        );
        let foot: V = core::array::from_fn(|k| x * ACROSS[0][k] + y * ACROSS[1][k]);
        cuts.clear();
        cuts.extend(prims.iter().filter_map(|p| p.stretch(foot)).flatten());
        cuts.sort_unstable_by(f64::total_cmp);
        for w in cuts.windows(2) {
            let t = 0.5 * (w[0] + w[1]);
            let mid = core::array::from_fn(|k| foot[k] + t * ALONG[k]);
            let (in_a, in_b) = (a.holds(mid), b.holds(mid));
            for (s, held) in sum.iter_mut().zip([in_a, in_b, in_a && in_b]) {
                if held {
                    *s += (w[1] - w[0]) * dx * dy;
                }
            }
        }
    }
    sum
}

/// The way each half-edge of `solids` runs an edge on two cylinders, by that edge.
fn uses_of_pieces(
    m: &Model,
    solids: &[Handle<Solid>],
) -> std::collections::BTreeMap<u32, Vec<bool>> {
    let cylinder = |h| matches!(m.surface(h), nacre_topo::Surface::Cylinder { .. });
    let mut uses: std::collections::BTreeMap<u32, Vec<bool>> = Default::default();
    for &f in &m.reachable_from(solids).faces {
        let f = m.face(f);
        for he in std::iter::once(&f.outer)
            .chain(&f.inner)
            .flat_map(|l| &l.half_edges)
        {
            let e = m.edge(he.edge);
            if e.surfaces.iter().all(|&s| cylinder(s)) {
                let own = |&v: &_| matches!(m.vertex(v), nacre_topo::Vertex::PairCurve { .. });
                let cut = |&v: &_| matches!(m.vertex(v), nacre_topo::Vertex::CylinderPair { .. });
                assert!(
                    e.vertices.iter().all(|v| own(v) || cut(v)),
                    "an end on the curve"
                );
                uses.entry(he.edge.index()).or_default().push(he.forward);
            }
        }
    }
    uses
}

/// **What a boolean builds of two crossing solids is what the solids say.**
#[test]
fn a_crossing_is_built() {
    for (name, a, b, _) in &rows() {
        built_as_the_solids_say(name, a, b);
    }
}

/// **A crossing a rounding away from a touch is refused by the touch's name.** The rod's side is
/// half an ulp of its radius inside the post's, so the curve is there and exact, and the `f64`
/// cylinders its edge is computed from only touch. A hundred-billionth inside, it builds.
#[test]
fn a_crossing_too_near_a_touch_for_its_curve_is_refused_as_one() {
    let post = Body(Prim::Rod([0.0; 3], Z, X, 1.0, 4.0), Vec::new());
    let rod = |r: f64| Body(Prim::Rod([-3.0, 0.5, 2.0], X, Z, r, 6.0), Vec::new());
    for (kind, swap, _) in WAYS {
        let mut m = Model::new();
        let near = rod(0.499_999_999_999_999_94);
        let solids = [post.build(&mut m), near.build(&mut m)];
        let [a, b] = if swap { [solids[1], solids[0]] } else { solids };
        assert_eq!(
            boolean(&mut m, kind, a, b),
            Err(reject(RejectReason::CylinderPairContact)),
            "{kind:?}, swapped {swap}"
        );
        assert_eq!(m.live_solids(), solids, "a refusal keeps the operands");
    }
    built_as_the_solids_say("a hundred-billionth", &post, &rod(0.5 - 1e-11));
}

/// **Shells bounded by whole pieces alone are told apart** — a room two bores make inside a host,
/// closed by the hosts' own walls; and two rods' common part beside a box.
#[test]
fn a_shell_with_no_vertex_and_no_cap_is_told_from_the_others() {
    let cube = |c: f64, bores: &[Prim]| {
        let bores = bores.iter().map(|&p| (BoolKind::Cut, p)).collect();
        Body(Prim::Box([-c; 3], [c; 3]), bores)
    };
    let drum = |seam, bore| {
        Body(
            Prim::Rod([0.0, 0.0, -2.0], Z, seam, 3.0, 4.0),
            vec![(BoolKind::Cut, bore)],
        )
    };
    let up = Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0);
    let across = |y: f64, z: f64, r: f64| Prim::Rod([-3.5, y, z], X, Z, r, 7.0);
    let fuse = |p| (BoolKind::Fuse, p);
    let rows = [
        (
            "same box",
            cube(2.0, &[up]),
            cube(2.0, &[across(0.0, 0.0, 0.6)]),
        ),
        (
            "offset",
            cube(2.0, &[up]),
            cube(2.0, &[across(0.7, 0.0, 0.6)]),
        ),
        (
            "other box",
            cube(2.0, &[up]),
            cube(2.5, &[across(0.1, 0.0, 0.6)]),
        ),
        (
            "round host",
            drum(X, up),
            drum(Y, Prim::Rod([-2.0, 0.0, 0.0], X, Z, 0.6, 4.0)),
        ),
        (
            "two cavities",
            cube(2.0, &[up]),
            cube(2.0, &[across(0.0, 1.0, 0.4), across(0.0, -1.0, 0.4)]),
        ),
        (
            "a box beside",
            Body(
                Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0),
                vec![
                    fuse(Prim::Box([-4.0, -4.0, 2.5], [4.0, 4.0, 3.5])),
                    fuse(Prim::Box([0.0, 2.0, 0.7], [0.8, 3.0, 2.6])),
                ],
            ),
            Body(
                Prim::Rod([-4.0, 0.0, 0.0], X, Z, 0.5, 8.0),
                vec![
                    fuse(Prim::Box([3.5, -4.0, -1.0], [4.5, 4.0, 1.0])),
                    fuse(Prim::Box([-0.5, 2.2, -0.8], [3.6, 2.8, 0.9])),
                ],
            ),
        ),
    ];
    for (name, a, b) in &rows {
        built_as_the_solids_say(name, a, b);
    }
}

/// **A crossing whose anchor is just under a power of two** — `x = 0.99999999999999994`, nearer
/// the `f64` below one than one — is placed once: the point its piece states and the one its vertex
/// realizes are one `f64`.
#[test]
fn an_anchor_under_a_power_of_two_is_one_point() {
    let post = Body(Prim::Rod([1.5, 0.0, 0.0], Z, X, 0.8, 4.0), Vec::new());
    let rod = Prim::Rod([0.5, -1.0, 2.0], Y, X, 0.499_999_999_999_999_94, 8.0);
    built_as_the_solids_say("an anchor under one", &post, &Body(rod, Vec::new()));
}

/// **What touches a side face is said to touch it**: a point on a whole piece is on the boundary, a
/// ray that starts on the face has no side of it, and a ray that lies in a flat face's plane and
/// reaches the face says nothing. A closed shell stops such a ray at the face next to it too, so no
/// boolean tells the last two.
#[test]
fn a_touch_of_a_side_face_or_a_ray_in_a_faces_plane_is_no_answer() {
    use combinatorics::{BoundEdges, ChartPoint, CompFace, CompSurf, CurvedHit, LateralLoop};
    use nacre_exact::Rat;
    use nacre_exact::quad::{CylinderMeet, line_meet_exact};
    let mut m = Model::new();
    let post = Prim::Rod([0.0; 3], Z, X, 1.0, 4.0).build(&mut m);
    let rod = Prim::Rod([-2.0, 0.0, 2.0], X, Z, 0.6, 4.0).build(&mut m);
    let setup =
        plane_index_setup::<nacre_exact::Rat>(&m, post, rod).expect("the crossing is recorded");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let faces: Vec<CompFace> = result_faces(&m, BoolKind::Cut, [post, rod], &setup, &jd)
        .iter()
        .map(|f| crate::assembly::comp_face(&jd, &setup.cyls, f).expect("a face"))
        .collect();
    let whole = |l: &_| matches!(l, LateralLoop::Rim(_));
    let (def, loops) = faces
        .iter()
        .find_map(|f| match (&f.surf, &f.outer) {
            (CompSurf::Cylinder(def), BoundEdges::Lateral(loops)) => {
                loops.iter().any(whole).then_some((def, loops))
            }
            _ => None,
        })
        .expect("the post's side");
    let ri = Rat::from_int;
    let wall = [ri(0), ri(1), ri(0), ri(0)];
    // The two places `y = 0` crosses the post at the height `tenths`.
    let at = |tenths: i128| {
        let z = Rat::new(tenths, 10).expect("a height");
        let across = [ri(0), ri(0), ri(1), ri(0).checked_sub(z).expect("fits")];
        let Ok(CylinderMeet::Pair { line, s }) = line_meet_exact(&wall, &across, def) else {
            panic!("a wall through the axis")
        };
        (across, line, s)
    };
    // The curve is at `z = 2 ± 0.6` there, and the face goes on past it.
    for (tenths, want) in [
        (26, nacre_geom::intersect::RingSide::OnBoundary),
        (30, nacre_geom::intersect::RingSide::Inside),
    ] {
        let (across, line, s) = at(tenths);
        for s in s {
            let x = ChartPoint::realized(across, line.clone(), s);
            assert_eq!(combinatorics::loop_parity(&jd, def, loops, &x), Ok(want));
        }
    }
    let (across, _, _) = at(30);
    assert_eq!(
        combinatorics::lateral_face_crossings(&jd, [&wall, &across], def, loops, |_, _| {
            Some(nacre_exact::Orient::Zero)
        }),
        Some(CurvedHit::Graze)
    );
    // Along the plane of the post's upper cap, from either place its side meets that plane.
    let cap = faces
        .iter()
        .find(|f| matches!(f.surf, CompSurf::Plane(q) if jd.world_rat(q).is_some_and(|p| p == at(40).0)))
        .expect("the upper cap");
    let (across, line, s) = at(40);
    let said = |from| {
        let ray = combinatorics::RootRay {
            walls: [wall, across],
            line: line.clone(),
            from,
        };
        combinatorics::root_in_faces(&jd, &setup.cyls, &ray, std::slice::from_ref(cap))
    };
    for s in s {
        assert_eq!(said(s), Ok(combinatorics::Said::Abstain));
    }
}

/// **A point a side face names is on the result's boundary** — just inside the cylinder there and
/// just outside, one is the result's and the other is not. A crossed side face has more than one
/// stretch on a ruling, and what a hole takes is between two of them.
#[test]
fn a_point_a_side_face_names_is_on_the_boundary() {
    let mut gaps = [0; 2];
    for (name, a, b, _) in rows().iter().chain(&singular_rows()) {
        for (kind, swap, _) in WAYS {
            let (x, y) = if swap { (b, a) } else { (a, b) };
            let mut m = Model::new();
            let (sa, sb) = (x.build(&mut m), y.build(&mut m));
            let setup = plane_index_setup::<nacre_exact::Rat>(&m, sa, sb)
                .expect("the crossing is recorded");
            let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
            let holds = |p: V| match kind {
                BoolKind::Fuse => x.holds(p) || y.holds(p),
                BoolKind::Cut => x.holds(p) && !y.holds(p),
                BoolKind::Common => x.holds(p) && y.holds(p),
            };
            for f in &result_faces(&m, kind, [sa, sb], &setup, &jd) {
                let ClassIx::Cyl(k) = f.surf else { continue };
                let def = &setup.cyls[k].def;
                let (o, d) = (def.origin(), def.dir());
                let [o, d]: [V; 2] = [o, d].map(|v| v.map(|c| c.to_f64()));
                let f = crate::assembly::comp_face(&jd, &setup.cyls, f).expect("a face");
                let probes = combinatorics::lateral_probes(&jd, std::slice::from_ref(&f));
                let combinatorics::BoundEdges::Lateral(loops) = &f.outer else {
                    panic!("{name}: a side face")
                };
                let ringed = |l: &_| matches!(l, combinatorics::LateralLoop::Ring(_));
                assert!(
                    !probes.is_empty() || loops.iter().any(ringed),
                    "{name}, {kind:?}, swapped {swap}: a face with no point"
                );
                gaps[usize::from(loops.len() > 2)] += probes.len();
                for x in &probes {
                    let combinatorics::Probe::Root(ray) = x else {
                        panic!("{name}: a point of a side face is a root")
                    };
                    let at = ray.line.stated_at(&ray.from);
                    let p: V = at.map(|c| c.nearest_f64().expect("a coordinate"));
                    let w: V = core::array::from_fn(|i| p[i] - o[i]);
                    let t = dot(w, d) / dot(d, d);
                    let beside =
                        |far: f64| holds(core::array::from_fn(|i| p[i] + far * (w[i] - t * d[i])));
                    assert_ne!(
                        beside(-1e-6),
                        beside(1e-6),
                        "{name}, {kind:?}, swapped {swap}: {p:?}"
                    );
                }
            }
        }
    }
    assert!(
        gaps.iter().all(|&n| n > 0),
        "faces with and without a hole: {gaps:?}"
    );
}

/// **A slanted rim is as high as it is on the ruling**, not as its plane is on the axis: every
/// height between it and the edge the pin left below is a point of the face, on both rulings of each
/// wall. The rim is on `z = 2.2 + 1.4x`; half way to its low side it is at `1.5`, and the middle of
/// the pin's `1.15` and the axis' `2.2` is above that.
#[test]
fn a_slanted_rim_is_read_on_the_ruling() {
    let mut m = Model::new();
    let post = Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 7.0).build(&mut m);
    let steep = super::pair_contact::zx_prism(
        &mut m,
        -3.0,
        6.0,
        [[-0.6, -2.0], [5.0, 2.0], [6.0, 2.0], [6.0, -2.0]],
    );
    let post = boolean(&mut m, BoolKind::Cut, post, steep).expect("the slanted end")[0];
    let pin = Prim::Rod([0.0, -2.0, 0.0], Y, X, 1.25, 4.0).build(&mut m);
    let solids = [post, pin];
    let setup = plane_index_setup::<nacre_exact::Rat>(&m, solids[0], solids[1])
        .expect("the crossing is recorded");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let offered: Vec<_> = result_faces(&m, BoolKind::Cut, solids, &setup, &jd)
        .iter()
        .filter(|f| matches!(f.surf, ClassIx::Cyl(_)))
        .map(|f| crate::assembly::comp_face(&jd, &setup.cyls, f).expect("a face"))
        .map(|f| combinatorics::lateral_probes(&jd, &[f]).len())
        .collect();
    // The post's two stubs have two loops, two rulings each, one gap, two heights, two roots of the
    // wall; the pin's two patches have one loop, and one of a wall's rulings is on each.
    assert_eq!(offered, [16, 16, 8, 8]);
}

/// **A point a side face names says what a cap's centre does** — of a rod-shaped void in a host, the
/// one shape that has both: every such point that is counted agrees with the centres, and at least
/// one is. They lie on two planes along the axis and two across it, so an edge of the other
/// component that is in the way of one is not in the way of all.
///
/// A ray that lies in the plane of the other component's cap is not counted, so no cap of the void is
/// at a height the drum's side face names.
#[test]
fn a_point_of_a_side_face_says_what_a_caps_centre_does() {
    let host = Prim::Box([-3.0; 3], [3.0; 3]);
    let drum = Prim::Rod([0.0, 0.0, -3.0], Z, X, 3.0, 6.0);
    let rod = |o, axis, seam| Prim::Rod(o, axis, seam, 0.5, 2.0);
    let rows = [
        // How many of the two components have a side face.
        ("along z", host, rod([0.0, 0.0, -1.0], Z, X), 1),
        ("along x", host, rod([-1.0, 0.7, 0.4], X, Z), 1),
        (
            "tilted",
            host,
            rod([-0.9, 0.3, -0.2], [0.96, 0.0, 0.28], [-0.28, 0.0, 0.96]),
            1,
        ),
        ("one axis", drum, rod([0.0, 0.0, -1.1], Z, Y), 2),
        ("beside the axis", drum, rod([1.0, 0.5, -1.1], Z, Y), 2),
        ("across", drum, rod([-1.0, 0.2, 0.1], X, Z), 2),
    ];
    for (name, host, void, want) in rows {
        let mut m = Model::new();
        let (sa, sb) = (host.build(&mut m), void.build(&mut m));
        let setup = plane_index_setup::<nacre_exact::Rat>(&m, sa, sb).expect("an enclosed void");
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        let cyls = &setup.cyls;
        let faces = result_faces(&m, BoolKind::Cut, [sa, sb], &setup, &jd);
        let (label, n) = crate::assembly::face_components(&jd, cyls, &faces).expect("components");
        assert_eq!(n, 2, "{name}");
        let of = |c: usize| -> combinatorics::ComponentFaces {
            let mine = faces.iter().zip(&label).filter(|&(_, &l)| l == c);
            mine.map(|(f, _)| crate::assembly::comp_face(&jd, cyls, f).expect("a face"))
                .collect()
        };
        let both = [of(0), of(1)];
        let mut sided = 0;
        for c in 0..2 {
            let says = |x: &combinatorics::Probe| {
                combinatorics::probe_in_component(&jd, cyls, x, &both[1 - c]).expect("an answer")
            };
            let probes = combinatorics::lateral_probes(&jd, &both[c]);
            if probes.is_empty() {
                continue;
            }
            sided += 1;
            for k in 0..2 {
                let mut planes: Vec<_> = probes
                    .iter()
                    .map(|x| match x {
                        combinatorics::Probe::Root(ray) => ray.walls[k],
                        _ => panic!("{name}: a point of a side face is a root"),
                    })
                    .collect();
                planes.sort_unstable();
                planes.dedup();
                assert!(planes.len() >= 2, "{name}: one plane under every ray");
            }
            let counted = |x: &Vec<combinatorics::Probe>| -> Vec<Said> {
                let says = x.iter().map(&says);
                says.filter(|s| matches!(s, Said::In | Said::Out)).collect()
            };
            let caps = combinatorics::coord_probes(&jd, cyls, &both[c]).expect("caps");
            let mut said = counted(&probes);
            assert!(
                !said.is_empty(),
                "{name}: no point of component {c} is counted"
            );
            said.extend(counted(&caps));
            assert!(said.iter().all(|s| s == &said[0]), "{name}: {c}, {said:?}");
        }
        assert_eq!(sided, want, "{name}");
    }
}

/// The three operations on `a` and `b`, both ways round, all built ([`answers`]).
pub(super) fn built_as_the_solids_say(name: &str, a: &Body, b: &Body) {
    for (at, answer) in answers(name, a, b) {
        answer.unwrap_or_else(|e| panic!("{at}: {e:?}"));
    }
}

/// A solid of a result: its vertices, edges and faces, and its volume.
pub(super) type Part = ([usize; 3], f64);

/// What each of [`WAYS`] says of `a` and `b`, by its name. Where one builds, the mesh's volume is the
/// one the two solids' own statements give — signed, so a shell whose curves all run the wrong way is
/// not its own answer — the model is valid, and every piece the two share is one edge that two side
/// faces run opposite ways.
pub(super) fn answers(
    name: &str,
    a: &Body,
    b: &Body,
) -> Vec<(String, Result<Vec<Part>, BoolError>)> {
    let [va, vb, both] = volumes(a, b);
    // The sum, on two solids whose volumes a road that builds no crossing has.
    let mut m = Model::new();
    for (body, sum) in [(a, va), (b, vb)] {
        let solid = body.build(&mut m);
        let exact = nacre_props::mass_props(&m, solid).expect("props").volume;
        assert!(
            (sum - exact).abs() < 2e-3 * exact,
            "{name}: the lines sum to {sum}, the operand holds {exact}"
        );
    }
    let answer = |(kind, swap, _)| {
        let (x, y) = if swap { (b, a) } else { (a, b) };
        let at = format!("{name}, {kind:?}, swapped {swap}");
        let mut m = Model::new();
        let (sa, sb) = (x.build(&mut m), y.build(&mut m));
        let setup = plane_index_setup::<nacre_exact::Rat>(&m, sa, sb)
            .unwrap_or_else(|e| panic!("{at}: {e:?}"));
        let whole = setup.geom.iter().all(|p| p.pair_points.is_empty());
        let pieces: usize = setup
            .cyls
            .iter()
            .flat_map(|c| &c.crossings)
            .map(|x| x.pieces.len())
            .sum();
        let out = match crate::boolean(&mut m, kind, sa, sb) {
            Ok(out) => out,
            Err(e) => return (at, Err(e)),
        };
        assert_eq!(nacre_validate::validate(&m), [], "{at}");
        let want = match kind {
            BoolKind::Fuse => va + vb - both,
            BoolKind::Cut => (if swap { vb } else { va }) - both,
            BoolKind::Common => both,
        };
        let got = crate::tests::mesh_volume(&m, &out);
        assert!(
            (got - want).abs() < 1e-3 * (va + vb),
            "{at}: the mesh holds {got}, the solids {want}"
        );
        let uses = uses_of_pieces(&m, &out);
        // Each is recorded on both its classes.
        if whole {
            assert_eq!(2 * uses.len(), pieces, "{at}: a piece is one edge");
        } else {
            // A merge that takes the plane away joins the pieces it parted.
            assert!(2 * uses.len() <= pieces, "{at}: an edge of no piece");
        }
        for (e, mut ways) in uses {
            ways.sort_unstable();
            assert_eq!(ways, [false, true], "{at}: edge {e}");
        }
        let part = |&s: &Handle<Solid>| {
            let r = m.reachable_from(&[s]);
            let count = [r.vertices.len(), r.edges.len(), r.faces.len()];
            let volume = nacre_props::mass_props(&m, s).expect("props").volume;
            (count, volume)
        };
        let mut parts: Vec<Part> = out.iter().map(part).collect();
        parts.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
        (at, Ok(parts))
    };
    WAYS.into_iter().map(answer).collect()
}

/// Two solids whose side faces cross on a curve a plane of one of them cuts.
fn cut_rows() -> Vec<(&'static str, Body, Body)> {
    let rod = |o, d, s, r, h| Prim::Rod(o, d, s, r, h);
    let one = |p| Body(p, Vec::new());
    let cut = |p, ps: &[Prim]| Body(p, ps.iter().map(|&q| (BoolKind::Cut, q)).collect());
    let fused = |p, ps: &[Prim]| Body(p, ps.iter().map(|&q| (BoolKind::Fuse, q)).collect());
    let post = || rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0);
    let low = |h| rod([0.0, 0.0, -3.0], Z, X, 1.0, h);
    let bar = |r, y, z| rod([-3.5, y, z], X, Z, r, 7.0);
    let flat = |x| Prim::Box([x, -2.0, -4.0], [2.0, 2.0, 4.0]);
    let slot = |x| Prim::Box([x, -0.25, -4.0], [2.0, 0.25, 4.0]);
    let slant = [0.0, 0.6, 0.8];
    let lean = |x, y, r| rod([x, y, -3.2], slant, X, r, 8.0);
    let stadium = || {
        fused(
            Prim::Box([-1.0, -0.7, -1.0], [1.0, 0.7, 1.0]),
            &[
                rod([-1.0, 0.0, -1.0], Z, X, 0.7, 2.0),
                rod([1.0, 0.0, -1.0], Z, X, 0.7, 2.0),
            ],
        )
    };
    vec![
        (
            "a flat across a drill",
            cut(post(), &[flat(0.8)]),
            one(bar(0.7, 0.0, 0.0)),
        ),
        (
            "a flat, the drill off the axis",
            cut(post(), &[flat(0.8)]),
            one(rod([-3.5, 0.5, 0.0], X, Z, 0.4, 7.0)),
        ),
        (
            "a flat along a drill",
            cut(post(), &[flat(0.8)]),
            one(rod([0.1, -3.5, 0.7], Y, Z, 0.4, 7.0)),
        ),
        (
            "a key seat across a drill",
            cut(post(), &[slot(0.6)]),
            one(bar(0.5, 0.0, 0.0)),
        ),
        (
            "a key seat, the drill off the axis",
            cut(post(), &[slot(0.6)]),
            one(bar(0.4, 0.2, 0.1)),
        ),
        (
            "a pin that ends in the side",
            one(post()),
            one(rod([0.9, 0.0, 0.0], X, Z, 0.7, 4.0)),
        ),
        (
            "a pin that ends in the side off the axis",
            one(post()),
            one(rod([0.9, 0.2, 0.0], X, Z, 0.7, 4.0)),
        ),
        (
            "a cap across a drill",
            one(low(3.2)),
            one(bar(0.7, 0.0, 0.0)),
        ),
        (
            "a cap on a drill's axis",
            one(low(3.0)),
            one(bar(0.7, 0.0, 0.0)),
        ),
        (
            "a cap on an equal drill's axis",
            one(low(3.0)),
            one(bar(1.0, 0.0, 0.0)),
        ),
        (
            "a thick bar off the cap",
            one(low(3.2)),
            one(bar(1.3, 1.0, 0.0)),
        ),
        (
            "a slot, the drill on the tangent line",
            stadium(),
            one(rod([1.0, -3.5, 0.0], Y, Z, 0.4, 7.0)),
        ),
        (
            "a slot, the drill through its cap",
            stadium(),
            one(rod([1.2, -3.5, 0.8], Y, Z, 0.4, 7.0)),
        ),
        (
            "a flat on an eight",
            cut(post(), &[flat(0.5)]),
            one(bar(0.6, 0.4, 0.0)),
        ),
        (
            "a flat on two equal cylinders",
            cut(post(), &[flat(0.5)]),
            one(bar(1.0, 0.0, 0.0)),
        ),
        (
            "a flat on each",
            cut(post(), &[flat(0.8)]),
            cut(
                bar(0.7, 0.0, 0.0),
                &[Prim::Box([-4.0, -2.0, 0.5], [4.0, 2.0, 2.0])],
            ),
        ),
        (
            "a flat, a drill that ends inside",
            cut(post(), &[flat(0.5)]),
            one(rod([0.5, 0.0, 0.0], X, Z, 0.7, 4.0)),
        ),
        (
            "three flats",
            cut(
                post(),
                &[
                    flat(0.8),
                    Prim::Box([-2.0, -2.0, -4.0], [-0.7, 2.0, 4.0]),
                    Prim::Box([-2.0, 0.5, -4.0], [2.0, 2.0, 4.0]),
                ],
            ),
            one(bar(0.9, 0.0, 0.0)),
        ),
        (
            "a step across a drill",
            fused(
                rod([0.0; 3], Z, X, 1.5, 2.0),
                &[rod([0.2, 0.0, 2.0], Z, X, 1.0, 2.0)],
            ),
            one(bar(0.6, 0.2, 1.8)),
        ),
        (
            "a flat, and a step behind",
            cut(
                post(),
                &[flat(0.8), Prim::Box([-2.0, -2.0, 0.3], [-0.6, 2.0, 4.0])],
            ),
            one(bar(0.9, 0.0, 0.0)),
        ),
        (
            "a half post, an equal drill along",
            cut(post(), &[Prim::Box([-2.0, 0.0, -4.0], [2.0, 2.0, 4.0])]),
            one(bar(1.0, 0.0, 0.0)),
        ),
        (
            "a half post, an equal drill",
            cut(post(), &[flat(0.0)]),
            one(bar(1.0, 0.0, 0.0)),
        ),
        // The drill's section touches the half post's straight side, at a corner it comes back to.
        (
            "a half post, a bar with a void",
            cut(post(), &[flat(0.0)]),
            cut(
                bar(0.6, 0.4, 0.0),
                &[Prim::Box([0.02, 0.45, 0.1], [0.42, 0.65, 0.2])],
            ),
        ),
        (
            "a half post, a pipe",
            cut(post(), &[flat(0.0)]),
            cut(bar(0.6, 0.4, 0.0), &[bar(0.3, 0.4, 0.0)]),
        ),
        (
            "a pin wider than a window, from inside it",
            cut(
                rod([0.0; 3], Z, X, 1.0, 4.0),
                &[Prim::Box([0.5, -0.6, 1.5], [2.0, 0.6, 2.5])],
            ),
            one(rod([0.7, 0.0, 2.0], X, Z, 0.65, 2.3)),
        ),
        // What the bar takes of the cap has corners on the curve alone, and the column's top stands
        // beside it on one plane.
        (
            "a post and a column beside it, a bar",
            fused(
                low(3.2),
                &[
                    Prim::Box([-1.5, -1.5, -3.0], [1.5, 3.0, -2.0]),
                    Prim::Box([-0.4, 2.0, -2.0], [0.4, 3.0, 0.2]),
                ],
            ),
            one(bar(0.7, 0.0, 0.0)),
        ),
        (
            "a cap touching a drill",
            one(low(3.7)),
            one(bar(0.7, 0.0, 0.0)),
        ),
        (
            "a square bar through a slanted end",
            cut(post(), &[Prim::Roof(0.5, 1.5)]),
            one(Prim::Box([-2.7, -0.463, -0.2], [3.3, 0.637, 0.5])),
        ),
        (
            "a flat across a leaning drill",
            cut(post(), &[flat(0.6)]),
            one(lean(0.2, -2.4, 0.5)),
        ),
        // The bar's section touches the slanted end's rim, and a hole's section lies in it.
        (
            "a slanted end, a bar with a void along it",
            cut(post(), &[Prim::Roof(0.0, 0.5)]),
            cut(
                bar(0.6, 0.4, 0.0),
                &[rod([-0.125, 0.4, 0.15], X, Z, 0.15, 0.15)],
            ),
        ),
        (
            "a slanted end, a bar with a void across it",
            cut(post(), &[Prim::Roof(0.0, 1.0)]),
            cut(
                bar(0.6, 0.4, 0.0),
                &[rod([0.0, 0.45, -0.1], Z, X, 0.075, 0.4)],
            ),
        ),
        // Of the post less the drill, one piece has corners on the curve alone, and is placed by a
        // point inside its side face.
        (
            "a slanted end, a wide leaning drill",
            cut(post(), &[Prim::Roof(0.5, 0.75)]),
            one(rod([0.0, -3.5, -4.8], slant, X, 1.3, 10.0)),
        ),
        // The cap holds its post's circle and the drill's section, each about an axis of its own.
        (
            "a leaning drill across the cap's rim",
            one(low(3.2)),
            one(lean(0.7, -2.4, 0.4)),
        ),
        (
            "a leaning drill inside the cap",
            one(low(3.2)),
            one(lean(0.0, -2.4, 0.3)),
        ),
        (
            "a leaning drill round the cap",
            one(low(3.2)),
            one(lean(0.0, -2.4, 2.0)),
        ),
    ]
}

/// **A plane through the curve cuts it there**: what a boolean builds is what the solids say.
#[test]
fn a_curve_a_plane_cuts_is_built() {
    use RejectReason::{NonManifoldResultEdge, NonManifoldVertex};
    // What is left meets itself at a point, or along the line the drill touches the cap on.
    let refusals = &[
        ("a flat on an eight, Cut, swapped false", NonManifoldVertex),
        (
            "a half post, an equal drill along, Cut, swapped true",
            NonManifoldVertex,
        ),
        (
            "a half post, a bar with a void, Cut, swapped false",
            NonManifoldVertex,
        ),
        ("a half post, a pipe, Cut, swapped false", NonManifoldVertex),
        (
            "a slanted end, a bar with a void across it, Cut, swapped false",
            NonManifoldVertex,
        ),
        (
            "a cap touching a drill, Cut, swapped false",
            NonManifoldResultEdge,
        ),
    ];
    let row = |(name, a, b): &(&'static str, Body, Body)| {
        for (at, answer) in answers(name, a, b) {
            let refused = refusals.iter().find(|(row, _)| *row == at);
            if let Some((_, want)) = refused {
                let got = answer.map_err(|e| match e {
                    BoolError::Rejected { reason, .. } => Some(reason),
                    _ => None,
                });
                assert!(matches!(&got, Err(Some(r)) if r == want), "{at}: {got:?}");
                continue;
            }
            answer.unwrap_or_else(|e| panic!("{at}: {e:?}"));
        }
    };
    std::thread::scope(|s| {
        let rows = cut_rows();
        for r in rows {
            s.spawn(move || row(&r));
        }
    });
}

/// What an operation makes: each solid's vertices, edges and faces in order, or why it makes none.
type Made = Result<Vec<[usize; 3]>, RejectReason>;

/// **Two solids whose side faces cross on a curve that crosses itself are built as they say they
/// are** — the points the curve crosses itself at are vertices and what is between them edges. The
/// counts of every solid are written down, and its volume is the exact one: of the two common parts
/// that have a closed form, that; of the rest, what the other operations leave. One solid that would
/// touch itself at such a point is refused as that (`NonManifoldVertex`); two that touch each other
/// there are two solids, each with a vertex of its own.
#[test]
fn a_curve_that_crosses_itself_is_built() {
    let rod = |o, d, s, r, h| Prim::Rod(o, d, s, r, h);
    let one = |p| Body(p, Vec::new());
    let cut = |p, ps: &[Prim]| Body(p, ps.iter().map(|&q| (BoolKind::Cut, q)).collect());
    let fused = |p, ps: &[Prim]| Body(p, ps.iter().map(|&q| (BoolKind::Fuse, q)).collect());
    let pinched: Made = Err(RejectReason::NonManifoldVertex);
    let off = [0.6, 0.8, 0.0];
    let off_x = [0.0, 0.6, 0.8];
    // Two equal cylinders share `16r³/3`, and more by the slant; the eight's part is
    // `∫ 2√(4 − y²)·2√(1 − (y − 1)²) dy` over `0 < y < 2`.
    let steinmetz = 16.0 / 3.0;
    let thin = 44.0 * 2f64.sqrt() / 3.0 - 6.0 * (3.0 + 2.0 * 2f64.sqrt()).ln();
    let cross: [Made; 4] = [
        Ok(vec![[6, 8, 8]]),
        Ok(vec![[3, 3, 3]; 2]),
        Ok(vec![[3, 3, 3]; 2]),
        Ok(vec![[2, 4, 4]]),
    ];
    // The thick one less the thin one is left with two wedges on the point.
    let eight: [Made; 4] = [
        Ok(vec![[5, 6, 7]]),
        pinched.clone(),
        Ok(vec![[2, 2, 3]; 2]),
        Ok(vec![[1, 2, 3]]),
    ];
    let post = |s| rod([0.0; 3], Z, s, 1.0, 6.0);
    let bar = |s| rod([-3.0, 0.0, 3.0], X, s, 1.0, 6.0);
    let fat = |s| rod([0.0; 3], Z, s, 2.0, 8.0);
    let slim = |s| rod([-4.0, 1.0, 4.0], X, s, 1.0, 8.0);
    let slant = [0.8, 0.0, 0.6];
    let pipe = |o, d, s| cut(rod(o, d, s, 2.0, 12.0), &[rod(o, d, s, 1.0, 12.0)]);
    let cube = Prim::Box([-4.0, -4.0, 0.0], [4.0, 4.0, 6.0]);
    let long = rod([-5.0, 0.0, 3.0], X, Z, 1.0, 10.0);
    let plug = [3, 3, 3];
    let stub = [2, 2, 3];
    // What two such cylinders share where each solid has the whole of its own.
    type Row = (&'static str, Body, Body, [Made; 4], Option<f64>);
    let rows: Vec<Row> = vec![
        (
            "cross",
            one(post(X)),
            one(bar(Z)),
            cross.clone(),
            Some(steinmetz),
        ),
        (
            "cross, seams at the points",
            one(post(Y)),
            one(bar(Y)),
            cross.clone(),
            Some(steinmetz),
        ),
        (
            "cross, seams off",
            one(post(off)),
            one(bar(off_x)),
            cross.clone(),
            Some(steinmetz),
        ),
        (
            "slanted cross",
            one(post(X)),
            one(rod([-2.24, 0.0, 1.32], slant, Y, 1.0, 5.6)),
            cross.clone(),
            Some(steinmetz / 0.8),
        ),
        (
            "eight",
            one(fat(X)),
            one(slim(Z)),
            eight.clone(),
            Some(thin),
        ),
        (
            "eight, seams at the point",
            one(fat(Y)),
            one(slim(Y)),
            eight.clone(),
            Some(thin),
        ),
        (
            "eight, seams off",
            one(fat(off)),
            one(slim(off_x)),
            eight.clone(),
            Some(thin),
        ),
        (
            "slanted eight",
            one(rod([0.0; 3], Z, X, 2.0, 6.0)),
            one(rod([-2.8, 1.0, 0.9], slant, Y, 1.0, 7.0)),
            eight,
            Some(thin / 0.8),
        ),
        // The bore is the rod's equal, and the pipe's outside is crossed by it in two whole loops.
        (
            "a rod across a pipe",
            pipe([0.0; 3], Z, X),
            one(rod([-6.0, 0.0, 6.0], X, Z, 1.0, 12.0)),
            [
                pinched.clone(),
                Ok(vec![[8, 10, 7]]),
                Ok(vec![stub, stub, [2, 4, 4]]),
                Ok(vec![plug; 2]),
            ],
            None,
        ),
        (
            "two pipes",
            pipe([0.0; 3], Z, X),
            pipe([-6.0, 0.0, 6.0], X, Z),
            [
                Ok(vec![[16, 20, 20]]),
                Ok(vec![plug, plug, [5, 5, 4], [5, 5, 4]]),
                Ok(vec![plug, plug, [5, 5, 4], [5, 5, 4]]),
                Ok(vec![[8, 12, 8]]),
            ],
            None,
        ),
        (
            "a rod across a bore",
            cut(cube, &[rod([0.0, 0.0, -1.0], Z, X, 1.0, 8.0)]),
            one(long),
            [
                pinched.clone(),
                Ok(vec![[14, 20, 10]]),
                Ok(vec![stub, stub, [2, 4, 4]]),
                Ok(vec![plug; 2]),
            ],
            None,
        ),
        // The union leaves the room as two, which touch at the points.
        (
            "a rod across a closed room",
            cut(cube, &[rod([0.0, 0.0, 1.0], Z, X, 1.0, 4.0)]),
            one(long),
            [
                pinched.clone(),
                Ok(vec![[14, 20, 12]]),
                Ok(vec![stub, stub, [2, 4, 4]]),
                Ok(vec![plug; 2]),
            ],
            None,
        ),
        // One rod, and on one body a post it equals, one it touches the inside of, and a thinner one.
        (
            "three posts",
            fused(
                Prim::Box([-2.0, -4.0, 0.0], [12.0, 3.0, 1.0]),
                &[
                    rod([0.0, 0.0, 0.5], Z, X, 1.0, 6.5),
                    rod([5.0, -1.0, 0.5], Z, Y, 2.0, 6.5),
                    rod([10.0, 0.0, 0.5], Z, X, 0.6, 6.5),
                ],
            ),
            one(rod([-3.0, 0.0, 4.0], X, Z, 1.0, 16.0)),
            [
                Ok(vec![[21, 28, 19]]),
                pinched,
                Ok(vec![plug, plug, [4, 4, 4]]),
                Ok(vec![[1, 2, 3], [2, 2, 3], [2, 4, 4]]),
            ],
            None,
        ),
        // The second body has the rod, and above it a stud on the first one's cylinder.
        (
            "one cylinder in both",
            one(post(X)),
            fused(
                Prim::Box([3.5, -1.5, 1.5], [4.5, 1.5, 8.5]),
                &[
                    rod([-3.0, 0.0, 3.0], X, Z, 1.0, 7.0),
                    Prim::Box([-1.5, -1.5, 7.5], [4.5, 1.5, 8.5]),
                    rod([0.0, 0.0, 8.0], Z, Y, 1.0, 2.0),
                ],
            ),
            [
                Ok(vec![[20, 28, 17]]),
                Ok(vec![plug; 2]),
                Ok(vec![plug, [17, 23, 12]]),
                Ok(vec![[2, 4, 4]]),
            ],
            Some(steinmetz),
        ),
    ];
    for (name, a, b, made, common) in &rows {
        let got = answers(name, a, b);
        let mut m = Model::new();
        let [va, vb] = [a, b].map(|x| {
            let solid = x.build(&mut m);
            nacre_props::mass_props(&m, solid).expect("props").volume
        });
        let sum = |parts: &[Part]| parts.iter().map(|p| p.1).sum::<f64>();
        let Ok(shared) = &got[4].1 else {
            panic!("{name}: every row has a common part")
        };
        let shared = common.unwrap_or(sum(shared));
        for ((kind, swap, col), (at, answer)) in WAYS.into_iter().zip(&got) {
            let counts = answer
                .as_ref()
                .map(|parts| parts.iter().map(|p| p.0).collect());
            let counts = counts.map_err(|e| match e {
                BoolError::Rejected { reason, .. } => *reason,
                e => panic!("{at}: {e:?}"),
            });
            assert_eq!(counts, made[col], "{at}");
            let Ok(parts) = answer else { continue };
            let want = match kind {
                BoolKind::Fuse => va + vb - shared,
                BoolKind::Cut => (if swap { vb } else { va }) - shared,
                BoolKind::Common => shared,
            };
            let near = |x: f64, y: f64| (x - y).abs() < 1e-9 * (va + vb);
            assert!(near(sum(parts), want), "{at}: {parts:?}, and {want}");
            // Solids alike are each other's image here, and none is inside out.
            for w in parts.windows(2).filter(|w| w[0].0 == w[1].0) {
                let alike = *name != "three posts" && *name != "two pipes";
                assert!(!alike || near(w[0].1, w[1].1), "{at}: {parts:?}");
            }
            assert!(parts.iter().all(|p| p.1 > 0.0), "{at}: {parts:?}");
        }
    }
}

/// **What two cylinders share is the solid built of their curve by hand** — the counts and the
/// volume, where the curve crosses itself at two points and at one.
#[test]
fn a_common_part_is_the_one_its_curve_bounds() {
    use crate::fixtures::{CylinderPairOf, cylinder_common};
    for (radii, offset) in [([5, 5], 0), ([10, 5], 5)] {
        let mut m = Model::new();
        let by_hand = cylinder_common(&mut m, CylinderPairOf::square(radii, offset));
        let [r, s] = radii.map(|r| r as f64);
        let post = Prim::Rod([0.0, 0.0, -20.0], Z, X, r, 40.0).build(&mut m);
        let bar = Prim::Rod([-20.0, offset as f64, 0.0], X, Y, s, 40.0).build(&mut m);
        let out = boolean(&mut m, BoolKind::Common, post, bar).expect("they cross");
        let [built] = out[..] else {
            panic!("one common part")
        };
        let [want, got] = [by_hand, built].map(|s| {
            let r = m.reachable_from(&[s]);
            let count = [r.vertices.len(), r.edges.len(), r.faces.len()];
            let volume = nacre_props::mass_props(&m, s).expect("props").volume;
            (count, volume)
        });
        assert_eq!(got.0, want.0, "{radii:?}");
        assert!(
            (got.1 - want.1).abs() < 1e-9 * want.1,
            "{radii:?}: {got:?}, {want:?}"
        );
    }
}

/// **A result that touches a side face bounded by a cylinders' curve is refused as that** — a wedge
/// on the rod's body, its edge on the post past the rod: a point of the edge is inside the post's
/// face, which the curve bounds as whole pieces of a ring where the two are equal and as closed ones
/// where the rod is thicker, and one rim. Read off the rim alone, the face's box is flat at the rim
/// and the edge is nowhere near it. The post less that body, and what they share, keep no such face,
/// and a thousandth off the post every operation builds.
#[test]
fn an_edge_touching_a_face_the_curve_bounds_is_refused() {
    let touching = Err(RejectReason::SelfTouchingResult);
    for (name, r) in [("cross", 1.0), ("plain", 1.2)] {
        for (tip, fused) in [(1.0, touching), (1.001, Ok(1))] {
            for (kind, swap, _) in WAYS {
                let mut m = Model::new();
                let post = Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0).build(&mut m);
                let body = Body(
                    Prim::Rod([0.0, -3.5, 0.0], Y, Z, r, 7.0),
                    vec![
                        (
                            BoolKind::Fuse,
                            Prim::Box([-1.5, 2.5, -1.5], [3.5, 3.5, 2.5]),
                        ),
                        (BoolKind::Fuse, Prim::Box([2.5, -1.5, 1.5], [3.5, 3.5, 2.5])),
                    ],
                );
                let body = body.build(&mut m);
                // The edge is along `y` at `x = tip`, `z = 2`.
                let wedge = super::pair_contact::zx_prism(
                    &mut m,
                    -1.5,
                    3.0,
                    [[2.0, tip], [1.6, tip + 2.0], [2.4, tip + 2.0]],
                );
                let body = boolean(&mut m, BoolKind::Fuse, body, wedge).expect("on the arm")[0];
                let [volume, own] =
                    [post, body].map(|s| nacre_props::mass_props(&m, s).expect("props").volume);
                let (a, b) = if swap { (body, post) } else { (post, body) };
                let at = format!("{name}, {tip}, {kind:?}, swapped {swap}");
                let out = boolean(&mut m, kind, a, b);
                let said = match &out {
                    Ok(out) => Ok(out.len()),
                    Err(BoolError::Rejected { reason, .. }) => Err(*reason),
                    Err(e) => panic!("{at}: {e:?}"),
                };
                if kind == BoolKind::Fuse {
                    assert_eq!(said, fused, "{at}");
                }
                let Ok(out) = out else {
                    assert_eq!(kind, BoolKind::Fuse, "{at}: {said:?}");
                    continue;
                };
                assert_eq!(nacre_validate::validate(&m), [], "{at}");
                let got: f64 = out
                    .iter()
                    .map(|&s| nacre_props::mass_props(&m, s).expect("props").volume)
                    .sum();
                let bounds = match kind {
                    BoolKind::Fuse => volume.max(own)..volume + own,
                    BoolKind::Cut => 0.0..if swap { own } else { volume },
                    BoolKind::Common => 0.0..volume.min(own),
                };
                assert!(bounds.contains(&got), "{at}: {got}");
            }
        }
    }
}

/// The cross's result faces as a later stage is handed them, broken by `break_it`, and what
/// that stage says of them.
fn of_a_broken_cross<T>(
    kind: BoolKind,
    break_it: impl FnOnce(&mut Vec<LocalFace>),
    ask: impl FnOnce(&mut Model, &PlaneSetup, &Judge<'_, WorkingPlane>, &[LocalFace], &HeldRims) -> T,
) -> T {
    let mut m = Model::new();
    let post = Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0).build(&mut m);
    let bar = Prim::Rod([-3.0, 0.0, 0.0], X, Z, 1.0, 6.0).build(&mut m);
    let setup =
        plane_index_setup::<nacre_exact::Rat>(&m, post, bar).expect("the crossing is recorded");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    let (faces, curved) = traced(&m, kind, [post, bar], &setup, &jd).expect("traces");
    let (planes, ix) = (&setup.planes, &setup.plane_ix);
    let (mut faces, rims, _) =
        whole_result_faces(kind, &jd, &setup.cyls, faces, &curved, planes, ix)
            .expect("the result's faces");
    break_it(&mut faces);
    ask(&mut m, &setup, &jd, &faces, &rims)
}

/// The ring of pieces of a face of [`of_a_broken_cross`], if it has one.
fn ring_of_pieces(f: &mut LocalFace) -> Option<&mut crate::draft::Ring> {
    let of_pieces = |r: &crate::draft::Ring| {
        let piece = |w: &_| matches!(w, combinatorics::Wall::Piece { .. });
        r.walls.iter().any(piece)
    };
    std::iter::once(&mut f.outer)
        .chain(&mut f.inner)
        .find_map(|b| match b {
            crate::draft::Bound::Ring(r) if of_pieces(r) => Some(r),
            _ => None,
        })
}

/// **Two side faces that say one piece unlike are the stages disagreeing.** Each half of the cross
/// says the pieces its own way, so no boolean hands these over: the vertices of a face's edges under
/// each other's names, a third face on a piece, and a wall of another kind in a ring of them.
#[test]
fn faces_that_disagree_on_a_piece_are_refused() {
    let stages = Some(reject(RejectReason::CylinderStagesDisagree));
    let built = |which: Option<usize>| {
        let break_it = |faces: &mut Vec<LocalFace>| {
            let Some(which) = which else { return };
            let mut rings = faces.iter_mut().filter_map(ring_of_pieces);
            for n in &mut rings.nth(which).expect("a ring of pieces").nodes {
                let combinatorics::NodeKind::PairPoint(point) = n.kind() else {
                    panic!("a point of the curve")
                };
                *n = NodeId::pair_point(1 - point);
            }
            let ring = faces.iter_mut().filter_map(ring_of_pieces).nth(which);
            for w in &mut ring.expect("a ring of pieces").walls {
                if let combinatorics::Wall::Piece { name, .. } = w {
                    let [a, b] = name.ends().expect("two points");
                    *name = crate::planes::PieceName::new(name.cyls(), name.place(), Some([b, a]));
                }
            }
        };
        of_a_broken_cross(BoolKind::Fuse, break_it, |m, setup, jd, faces, rims| {
            let mut memo = crate::realize::PlaneMemo::default();
            let cyls = &setup.cyls;
            let seam = seam_table(m, faces, cyls, jd, &mut memo).expect("the corners");
            let none = crate::assembly::Tangencies::none();
            crate::assembly::reconstruct(m, jd, &seam, faces, cyls, rims, none, &mut memo)
        })
    };
    assert_eq!(built(None).expect("the union").len(), 1);
    // The faces before the last two are the first to use their pieces, and mint them so.
    assert_eq!(built(Some(3)).err(), stages);

    let third = |faces: &mut Vec<LocalFace>| {
        let mut with = faces.clone();
        let ringed = with.iter_mut().position(|f| ring_of_pieces(f).is_some());
        faces.push(faces[ringed.expect("a ring of pieces")].clone());
    };
    let said = of_a_broken_cross(BoolKind::Common, third, |_, setup, jd, faces, _| {
        crate::assembly::face_components(jd, &setup.cyls, faces).err()
    });
    assert_eq!(said, stages);

    let mixed = |faces: &mut Vec<LocalFace>| {
        let ring = faces.iter_mut().find_map(ring_of_pieces);
        let last = ring.and_then(|r| r.walls.last_mut());
        *last.expect("a wall") = combinatorics::Wall::Plane(0);
    };
    let said = of_a_broken_cross(BoolKind::Common, mixed, |_, setup, jd, faces, _| {
        let read = |f| crate::assembly::comp_face(jd, &setup.cyls, f).err();
        faces.iter().find_map(read)
    });
    assert_eq!(said, Some(reject(RejectReason::RingNaming)));
}

/// **A walk whose pieces do not chain is the stages disagreeing**: a piece of the curve said to run
/// between its two points the other way.
#[test]
fn pieces_that_do_not_chain_are_refused() {
    for k in [0, 1] {
        for kind in [BoolKind::Fuse, BoolKind::Common] {
            let mut m = Model::new();
            let post = Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 6.0).build(&mut m);
            let bar = Prim::Rod([-3.0, 0.0, 0.0], X, Z, 1.0, 6.0).build(&mut m);
            let mut setup = plane_index_setup::<nacre_exact::Rat>(&m, post, bar)
                .expect("the crossing is recorded");
            let ends = &mut setup.cyls[k].crossings[0].pieces[0].ends;
            ends.as_mut().expect("a piece between two points").reverse();
            let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
            let (faces, curved) = traced(&m, kind, [post, bar], &setup, &jd).expect("traces");
            let (planes, ix) = (&setup.planes, &setup.plane_ix);
            let said = whole_result_faces(kind, &jd, &setup.cyls, faces, &curved, planes, ix);
            let stages = reject(RejectReason::CylinderStagesDisagree);
            assert_eq!(said.err(), Some(stages), "class {k}, {kind:?}");
        }
    }
}

/// **The figure of a point a curve crosses itself at is the point**: what stands for the vertex where
/// the realization declines, which nothing else reads.
#[test]
fn a_point_the_curve_crosses_itself_at_has_its_own_figure() {
    let mut figures = of_a_broken_cross(
        BoolKind::Common,
        |_| {},
        |_, setup, jd, _, _| {
            [0, 1].map(|rank| {
                let node = NodeId::pair_point(rank);
                let at = node_figure(jd, &setup.cyls, node).expect("a figure");
                at.as_array()
            })
        },
    );
    figures.sort_by(|a, b| a.partial_cmp(b).expect("numbers"));
    assert_eq!(figures, [[0.0, -1.0, 0.0], [0.0, 1.0, 0.0]]);
}

#[test]
fn every_cell_beside_a_crossing_is_what_the_solids_say() {
    for (name, a, b, faces) in rows().iter().chain(&singular_rows()) {
        for (kind, swap, col) in WAYS {
            let (x, y) = if swap { (b, a) } else { (a, b) };
            let got = check(name, kind, x, y);
            // The classes the solid written first is on, then the other's.
            let by = if swap { SolidSide::A } else { SolidSide::B };
            let (mut seen, rest): (Vec<_>, Vec<_>) = got.iter().partition(|g| g.0.contains(&by));
            seen.extend(rest);
            let seen: Vec<&str> = seen.iter().map(|g| g.1.as_str()).collect();
            let want: Vec<&str> = faces.iter().map(|f| f[col]).collect();
            assert_eq!(seen, want, "{name}, {kind:?}, swapped {swap}");
        }
    }
}

/// **An edge along a ruling that a piece crosses inside it is asked a stretch at a time**, cut at the
/// piece's lower crossing and its upper; one that ends where the piece does, or is on a ruling the
/// piece is not over, is asked as any other. An edge that meets the piece and is outside on both sides
/// of it is on the boundary.
#[test]
fn an_edge_a_piece_crosses_inside_is_cut_there() {
    use combinatorics::{LateralLoop, PieceLoop, QuadRoot};
    use nacre_geom::intersect::RingSide::{Inside, OnBoundary, Outside};
    // The pin leaves the post on one side, at `z = 2 ± 0.5` over the ruling `x = 1`.
    let mut m = Model::new();
    let post = Prim::Rod([0.0; 3], Z, X, 1.0, 4.0).build(&mut m);
    let pin = Prim::Rod([0.0, 0.0, 2.0], X, Z, 0.5, 3.0).build(&mut m);
    let crossed =
        plane_index_setup::<nacre_exact::Rat>(&m, post, pin).expect("the crossing is recorded");
    let upright = |c: &&WorkingCyl| c.def.dir()[0] == Rat::from_int(0);
    let post = crossed.cyls.iter().find(upright).expect("the post's side");
    let [crossing] = &post.crossings[..] else {
        panic!("one other cylinder")
    };
    let [ref piece] = crossing.pieces[..] else {
        panic!("one piece")
    };

    let mut m = Model::new();
    let steps = Body(
        Prim::Box([-3.0, -3.0, 0.0], [3.0, 3.0, 4.0]),
        vec![
            (
                BoolKind::Cut,
                Prim::Box([-4.0, -4.0, 1.5], [-2.0, -2.0, 5.0]),
            ),
            (BoolKind::Cut, Prim::Box([2.0, -4.0, 2.0], [4.0, -2.0, 5.0])),
            (BoolKind::Cut, Prim::Box([2.0, 2.0, 2.5], [4.0, 4.0, 5.0])),
        ],
    );
    let steps = steps.build(&mut m);
    let low = Prim::Box([-1.0; 3], [1.0; 3]).build(&mut m);
    let setup = plane_index_setup::<nacre_exact::Rat>(&m, steps, low).expect("flat solids");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
    // The class of the plane whose normal is along axis `k`, at `tenths` on it.
    let plane = |k: usize, tenths: i128| {
        let far = Rat::new(tenths, 10).expect("a height");
        let on = |c: &usize| {
            jd.world_rat(*c).is_some_and(|p| {
                (0..3).all(|i| (i == k) == (p[i] != Rat::from_int(0)))
                    && p[k].checked_mul(far).and_then(|x| x.checked_add(p[3]))
                        == Some(Rat::from_int(0))
            })
        };
        (0..jd.planes.len()).find(on).expect("a plane there")
    };
    let end = |tenths| NodeId::pierce(plane(2, tenths), plane(1, 10), 0, QuadRoot::Lo);
    let loops = [
        LateralLoop::Rim(plane(2, 40)),
        LateralLoop::Piece(Box::new(PieceLoop::of(crossing, piece))),
    ];
    let said = |loops: &[LateralLoop], at: [i128; 3], [u, v]: [i128; 2]| {
        let ends = [end(u), end(v)];
        combinatorics::ruling_meets_lateral(
            &jd,
            &setup.cyls,
            &post.def,
            loops,
            at.map(Rat::from_int),
            ends,
        )
    };
    for (at, ends, want) in [
        ([1, 0, 0], [0, 40], Ok(Inside)),
        ([1, 0, 0], [0, 20], Ok(Inside)),
        ([1, 0, 0], [20, 40], Ok(Inside)),
        ([1, 0, 0], [0, 15], Ok(Inside)),
        ([1, 0, 0], [25, 40], Ok(Inside)),
        ([1, 0, 0], [15, 25], Ok(Outside)),
        ([-1, 0, 0], [0, 40], Ok(Inside)),
        ([0, 1, 0], [0, 40], Ok(Inside)),
    ] {
        assert_eq!(said(&loops, at, ends), want, "{at:?}, {ends:?}");
        let [u, v] = ends;
        let back = said(&loops, at, [v, u]);
        assert_eq!(back, want, "{at:?}, {ends:?} the other way");
    }
    // The piece bounding a face from both sides: outside beside it, and on the boundary at it.
    let piece = || LateralLoop::Piece(Box::new(PieceLoop::of(crossing, piece)));
    let slit = [piece(), piece()];
    assert_eq!(said(&slit, [1, 0, 0], [0, 20]), Ok(OnBoundary));
    assert_eq!(said(&slit, [1, 0, 0], [15, 25]), Ok(Outside));
}

/// **The two classes of a crossing name each piece alike, and say how each runs it** — held against
/// the points of the pieces themselves: where the piece starts, and where planes just beside that
/// cut it, are on the piece the name says in the lower class's reading and on no other, and come
/// there in the order, or against the order, the record says. A point the curve crosses itself at has
/// one name, and is there the point of that number.
#[test]
fn both_readings_of_a_crossing_name_its_pieces_alike() {
    let (mut renamed, mut ways, mut points_renamed) = (0, [0; 2], 0);
    for (name, a, b, _) in rows().iter().chain(&singular_rows()) {
        for (a, b) in [(a, b), (b, a)] {
            let mut m = Model::new();
            let (sa, sb) = (a.build(&mut m), b.build(&mut m));
            let setup = plane_index_setup::<nacre_exact::Rat>(&m, sa, sb)
                .expect("the crossing is recorded");
            for (j, high) in setup.cyls.iter().enumerate() {
                for y in high.crossings.iter().filter(|y| y.other < j) {
                    let low = &setup.cyls[y.other];
                    let x = low
                        .crossings
                        .iter()
                        .find(|x| x.other == j)
                        .unwrap_or_else(|| panic!("{name}: the other class's record"));
                    assert!(x.pieces.iter().all(|p| p.local == p.place && p.same));
                    let places = |x: &LateralCrossing| -> Vec<usize> {
                        x.pieces.iter().map(|p| p.place).collect()
                    };
                    assert_eq!(places(x), places(y), "{name}");
                    let exchanged: Vec<_> = (x.sheets.iter())
                        .map(|of| of.map(crate::planes::Sheets::exchanged))
                        .collect();
                    assert_eq!(exchanged, y.sheets, "{name}");
                    // The curve, solved again as the higher class states it.
                    let pair = Pair::new(&high.def, &low.def);
                    let curve = pair.curve();
                    let PairCurve::Curve { points, pieces, .. } = &curve else {
                        panic!("{name}: a curve")
                    };
                    let PairCurve::Curve {
                        points: low_points, ..
                    } = &x.curve
                    else {
                        panic!("{name}: a curve")
                    };
                    for (i, point) in points.iter().enumerate() {
                        if point.kind != PointKind::Singular {
                            continue;
                        }
                        let same = |at: &[NumDef; 3]| {
                            (0..3).all(|k| point.at[k].cmp_value(&at[k]).is_eq())
                        };
                        let rank = y.named.iter().position(|n| same(&n.at)).expect("named");
                        assert!(
                            same(&low_points[rank].at),
                            "{name}: point {i} is another there"
                        );
                        points_renamed += usize::from(rank != i);
                    }
                    for p in &y.pieces {
                        let start = match pieces[p.local].ends {
                            PieceEnds::Closed { anchor, .. } => anchor,
                            PieceEnds::Open { from, .. } => from,
                            PieceEnds::Returns(at) => at,
                        };
                        let start = &points[start].at;
                        let mut on = vec![start.clone()];
                        for axis in 0..3 {
                            let c = start[axis].nearest_f64().expect("a coordinate");
                            for d in [-0.03, 0.03] {
                                let mut plane = [Rat::from_int(0); 4];
                                plane[axis] = Rat::from_int(1);
                                plane[3] = Rat::from_decimal(-((c + d) * 1e3).round() / 1e3)
                                    .expect("a decimal");
                                let PairMeet::Points(cut) =
                                    plane_cylinder_pair(&plane, &high.def, &low.def)
                                else {
                                    panic!("{name}: a plane that holds the curve")
                                };
                                on.extend(
                                    cut.into_iter()
                                        .filter(|q| curve.place(&pair, p.local, q).is_some()),
                                );
                            }
                        }
                        let here = |q: &[NumDef; 3]| curve.place(&pair, p.local, q).expect("on it");
                        on.sort_by(|q, r| here(q).order(&here(r)).expect("one piece"));
                        on.dedup_by(|q, r| {
                            here(q).order(&here(r)) == Some(std::cmp::Ordering::Equal)
                        });
                        assert!(on.len() >= 3, "{name}: {} points", on.len());
                        let there: Vec<_> = on
                            .iter()
                            .map(|q| {
                                let PairCurve::Curve { pieces, .. } = &x.curve else {
                                    panic!("{name}: a curve")
                                };
                                let on: Vec<_> = (0..pieces.len())
                                    .filter_map(|i| x.curve.place(&x.pair, i, q))
                                    .collect();
                                // Where the curve crosses itself every piece there has it.
                                assert!(
                                    on.len() == 1 || on[0].kind == PlaceKind::Singular,
                                    "{name}: on one piece"
                                );
                                on.into_iter()
                                    .find(|at| at.piece == p.place)
                                    .unwrap_or_else(|| panic!("{name}: which piece"))
                            })
                            .collect();
                        // Round the piece once, the other reading turns back once: at its own start.
                        let falls = (0..there.len())
                            .filter(|&i| {
                                let next = &there[(i + 1) % there.len()];
                                there[i].order(next) == Some(std::cmp::Ordering::Greater)
                            })
                            .count();
                        let same = falls == 1;
                        assert!(same || falls == there.len() - 1, "{name}: {falls} falls");
                        assert_eq!(p.same, same, "{name}: the way it runs");
                        renamed += usize::from(p.local != p.place);
                        ways[usize::from(same)] += 1;
                    }
                }
            }
        }
    }
    assert!(
        renamed > 0 && ways.iter().all(|&w| w > 0) && points_renamed > 0,
        "pieces under two numbers {renamed}, run the two ways {ways:?}, points {points_renamed}"
    );
}

/// **A section cuts the curve where no boundary of either face is on it**: the tab's top cuts the boss
/// beside the pin, and its circle runs through the pin's loops.
#[test]
fn a_section_no_side_face_ends_on_cuts_the_curve() {
    let boss = Body(Prim::Rod([0.0; 3], Z, X, 1.0, 4.0), vec![]);
    let pin = Body(
        Prim::Rod([-2.0, 0.0, 2.0], X, Z, 0.5, 4.0),
        vec![
            (BoolKind::Fuse, Prim::Box([1.5, -0.6, 1.0], [2.5, 3.0, 3.0])),
            (BoolKind::Fuse, Prim::Box([-0.3, 0.8, 0.5], [2.0, 3.0, 2.1])),
        ],
    );
    for (at, answer) in answers("a tab beside a pin", &boss, &pin) {
        answer.unwrap_or_else(|e| panic!("{at}: {e:?}"));
    }
}

/// A boss on a slab beside a block turned by 5°, whose wall has no world statement, and a pin along
/// `x` through the boss.
fn beside_a_turned_block(
    m: &mut Model,
    block_at: f64,
    pin_from: f64,
) -> (Handle<Solid>, Handle<Solid>) {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    let q = |x: f64| Rat::from_decimal(x).expect("a decimal");
    let boss = Prim::Rod([0.0; 3], Z, X, 1.0, 4.0).build(m);
    let slab = cuboid(m, [-1.5, -3.0, -1.0], [9.0, 3.0, 0.5]);
    let block = cuboid(m, [6.5, block_at, 0.0], [7.5, block_at + 1.0, 1.2]);
    let turn = Isometry::rotation(Rotation {
        axis: Axis::Z,
        pivot: [7.0, block_at, 0.0].map(q),
        angle: Angle::from_deg(Rat::from_int(5)).expect("an angle"),
    });
    let block = crate::transform::transform(m, block, &turn).expect("the block turns");
    let on_slab = boolean(m, BoolKind::Fuse, slab, block).expect("it stands on the slab")[0];
    let a = boolean(m, BoolKind::Fuse, on_slab, boss).expect("so does the boss")[0];
    let pin = Prim::Rod([pin_from, 0.0, 2.0], X, Z, 0.5, 2.0 - pin_from).build(m);
    (a, pin)
}

/// **A plane that cannot be asked where it stands against the curve leaves the pair refused** — the
/// block's wall is off both cylinders' faces, and its plane runs through the pin's loop on the boss.
#[test]
fn a_plane_with_no_world_statement_across_the_curve_is_refused_before_the_arrangement() {
    let mut m = Model::new();
    let (a, b) = beside_a_turned_block(&mut m, 0.6, -2.0);
    for (a, b) in [(a, b), (b, a)] {
        assert_eq!(
            plane_index_setup::<nacre_exact::Rat>(&m, a, b).err(),
            Some(reject(RejectReason::CylinderPairContact))
        );
    }
}

/// **Such a plane beside one of the two cylinders is nowhere on the curve, and is not asked** — the
/// block's wall leaves the boss on one side and runs through the pin past it.
#[test]
fn a_plane_with_no_world_statement_beside_one_cylinder_leaves_the_crossing() {
    let mut m = Model::new();
    let (a, b) = beside_a_turned_block(&mut m, 1.75, -12.0);
    for (a, b) in [(a, b), (b, a)] {
        let setup =
            plane_index_setup::<nacre_exact::Rat>(&m, a, b).expect("the crossing is recorded");
        let unstated = |c: &usize| setup.geom[*c].world.is_err();
        let beside: Vec<[bool; 2]> = (0..setup.geom.len())
            .filter(unstated)
            .map(|c| [0, 1].map(|k| setup.cyls[k].beside(c).is_some()))
            .collect();
        assert!(
            beside.iter().any(|b| b[0] != b[1]),
            "beside one alone: {beside:?}"
        );
        for cyl in &setup.cyls {
            let pieces: Vec<usize> = cyl.crossings.iter().map(|x| x.pieces.len()).collect();
            assert_eq!(pieces, [2]);
        }
    }
}

/// **A point a curve crosses itself at is crossed once on its ruling**: whatever loops its pieces close
/// into, a place above or below it is on the side the places on the rulings beside are on, and the
/// point itself is on them. Seen from both cylinders of an eight — on the thin one a branch goes once
/// round, from the point's ruling to it — and from four seams.
#[test]
fn the_ruling_a_curve_crosses_itself_on_reads_as_the_ones_beside() {
    use combinatorics::{ChartPoint, LateralLoop, PieceLoop};
    use nacre_exact::quad::{CylinderMeet, line_meet_exact};
    use nacre_geom::intersect::RingSide::{Inside, OnBoundary};
    let ri = Rat::from_int;
    let mut seen = [0; 2];
    // The radii, how far off the post's axis the bar's is, and the loops the pieces close into.
    for (name, r, s, off, closed) in [
        ("two ellipses", 5.0, 5.0, 0.0, 7),
        ("the fat side of an eight", 10.0, 5.0, 5.0, 3),
        ("the thin side of an eight", 5.0, 10.0, -5.0, 3),
    ] {
        for seam in [X, Y, [0.0, -1.0, 0.0], [0.6, 0.8, 0.0]] {
            let mut m = Model::new();
            let post = Prim::Rod([0.0, 0.0, -20.0], Z, seam, r, 40.0);
            let bar = Prim::Rod([-20.0, off, 0.0], X, Z, s, 40.0);
            let apart = Prim::Box([50.0; 3], [51.0; 3]);
            let setups = [post, bar].map(|p| {
                let (a, b) = (p.build(&mut m), apart.build(&mut m));
                plane_index_setup::<nacre_exact::Rat>(&m, a, b).expect("apart")
            });
            let [def, other] = [0, 1].map(|i| &setups[i].cyls[0].def);
            let jd = Judge::new(&setups[0].geom, setups[0].standard, &setups[0].notes);
            let pair = Pair::new(def, other);
            let curve = pair.curve();
            let PairCurve::Curve { pieces, .. } = &curve else {
                panic!("a curve")
            };
            let n = pieces.len();
            let x = LateralCrossing {
                other: 1,
                pair: pair.clone(),
                curve: curve.clone(),
                pieces: Vec::new(),
                sheets: Vec::new(),
                named: Default::default(),
                points: Vec::new(),
                own: Default::default(),
            };
            let mut loops_seen = 0;
            for set in 1u32..1 << n {
                let loops: Vec<LateralLoop> = (0..n)
                    .filter(|i| set >> i & 1 == 1)
                    .map(|local| {
                        let piece =
                            crate::arrangement::pair_contact::whole_piece(&x.pair, &x.curve, local);
                        LateralLoop::Piece(Box::new(PieceLoop::of(&x, &piece)))
                    })
                    .collect();
                // On the ruling over `(a, b)` of the post's section, at the height `z`.
                let said = |[a, b]: [i128; 2], z: i128| {
                    let wall = [ri(b), ri(-a), ri(0), ri(0)];
                    let across = [ri(0), ri(0), ri(1), ri(-z)];
                    let Ok(CylinderMeet::Pair { line, s }) = line_meet_exact(&wall, &across, def)
                    else {
                        panic!("a wall through the axis")
                    };
                    let right = |s: &nacre_exact::quad::QuadVal| {
                        let p = line
                            .stated_at(s)
                            .map(|c| c.nearest_f64().expect("a coordinate"));
                        p[0] * a as f64 + p[1] * b as f64 > 0.0
                    };
                    let s = s.into_iter().find(right).expect("one of the two");
                    combinatorics::loop_parity(
                        &jd,
                        def,
                        &loops,
                        &ChartPoint::realized(across, line, s),
                    )
                };
                let singular: &[i128] = if name == "two ellipses" {
                    &[1, -1]
                } else {
                    &[1]
                };
                let zs = [-12, -2, 2, 12];
                let beside = |b: i128, d: i128| zs.map(|z| said([d, 100 * b], z).expect("read"));
                if singular.iter().any(|&b| beside(b, -1) != beside(b, 1)) {
                    // Pieces that close into no loop part nothing.
                    continue;
                }
                loops_seen += 1;
                for &b in singular {
                    assert_eq!(said([0, b], 0), Ok(OnBoundary), "{name}, {seam:?}, {set:b}");
                    let on = zs.map(|z| said([0, b], z).expect("read"));
                    assert_eq!(on, beside(b, 1), "{name}, {seam:?}, {set:b}, {b}");
                    for a in on {
                        seen[usize::from(a == Inside)] += 1;
                        assert_ne!(a, OnBoundary);
                    }
                }
            }
            assert_eq!(loops_seen, closed, "{name}, {seam:?}, pieces {n}");
        }
    }
    assert!(seen[0] > 0 && seen[1] > 0, "{seen:?}");
}

/// **A ring that has a corner of the curve and corners on a plane with no world statement is read by its
/// corners' places**: a post on a plate whose far corner a plane turned by 60° takes off, drilled
/// through the post and the plate's walls. The plate's underside keeps both kinds of corner in the union
/// and in the plate less the drill.
#[test]
fn a_ring_with_a_silent_corner_and_one_of_the_curve_is_read_by_its_places() {
    use nacre_exact::{Angle, Axis, Isometry, Rotation};
    let whole = Body(
        Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 3.2),
        vec![(
            BoolKind::Fuse,
            Prim::Box([-1.5, -1.5, -0.5], [1.2, 3.0, 0.2]),
        )],
    );
    let drill = Body(Prim::Rod([-3.5, 0.0, 0.0], X, Z, 0.7, 7.0), Vec::new());
    // The corner is clear of the drill, so what they share is what the whole plate has.
    let [plate, drilled, both] = volumes(&whole, &drill);
    // The turned plane is `x + √3·y = 6`: a triangle off the plate's corner `(1.2, 3)`.
    let root = 3f64.sqrt();
    let plate_left = plate - 0.5 * (1.2 - (6.0 - 3.0 * root)) * (3.0 - 4.8 / root) * 0.7;
    let turn = Isometry::rotation(Rotation {
        axis: Axis::Z,
        pivot: [Rat::from_int(0); 3],
        angle: Angle::from_deg(Rat::from_int(60)).expect("an angle"),
    });
    for (kind, swap, _) in WAYS {
        let at = format!("{kind:?}, swapped {swap}");
        let mut m = Model::new();
        let plate = whole.build(&mut m);
        let block = cuboid(&mut m, [3.0, -3.0, -1.0], [5.0, 3.0, 1.0]);
        let block = crate::transform::transform(&mut m, block, &turn).expect("the block turns");
        let plate = boolean(&mut m, BoolKind::Cut, plate, block).expect("the corner goes")[0];
        let drill = drill.build(&mut m);
        let (x, y) = if swap { (drill, plate) } else { (plate, drill) };
        let out = boolean(&mut m, kind, x, y);
        let want = match (kind, swap) {
            (BoolKind::Common, _) => both,
            (BoolKind::Cut, true) => drilled - both,
            (BoolKind::Cut, false) => plate_left - both,
            (BoolKind::Fuse, _) => plate_left + drilled - both,
        };
        let out = out.unwrap_or_else(|e| panic!("{at}: {e:?}"));
        assert_eq!(nacre_validate::validate(&m), [], "{at}");
        let got: f64 = out
            .iter()
            .map(|&s| nacre_props::mass_props(&m, s).expect("props").volume)
            .sum();
        assert!((got - want).abs() < 2e-3 * want, "{at}: {got}, not {want}");
    }
}

/// **A point of the curve that two flat faces' planes hold is one point**: a post cut by a flat at
/// `x = 3/5` and by its cap at `z = 1/4`, and a drill about `(1/5, 0)` whose side passes the corner
/// `(3/5, 4/5, 1/4)` the two leave. It is built as with a cap a little above.
#[test]
fn a_point_of_the_curve_on_two_planes_is_built() {
    let drill = Body(Prim::Rod([-3.5, 0.2, 0.0], X, Z, 0.65, 7.0), Vec::new());
    let post = |top: f64| {
        Body(
            Prim::Rod([0.0, 0.0, -3.0], Z, X, 1.0, 3.0 + top),
            vec![(BoolKind::Cut, Prim::Box([0.6, -2.0, -4.0], [2.0, 2.0, 4.0]))],
        )
    };
    for (name, top) in [("a cap above the corner", 0.375), ("a cap at it", 0.25)] {
        for (at, answer) in answers(name, &post(top), &drill) {
            answer.unwrap_or_else(|e| panic!("{at}: {e:?}"));
        }
    }
}

/// **Every name of a point of two cylinders' curve is folded** — those of the planes the class table
/// puts through it, on both cylinders: from the operands, and by a tie alone, though the tied name says
/// two planes and one cylinder. And a line through such a point holds it, one beside it does not. The
/// point is `(3, 4, 3/2)`, a corner of a block and then a point inside an edge of one.
#[test]
fn every_name_of_a_point_of_the_curve_is_folded() {
    for (low, held) in [(4.0, 3), (2.0, 2)] {
        let mut m = Model::new();
        let shaft = Body(
            Prim::Rod([0.0, 0.0, -20.0], Z, X, 5.0, 40.0),
            vec![(BoolKind::Cut, Prim::Rod([-9.0, 2.0, 0.0], X, Y, 2.5, 18.0))],
        )
        .build(&mut m);
        let block = Body(Prim::Box([3.0, low, 1.5], [8.0, 9.0, 6.0]), Vec::new()).build(&mut m);
        let setup = plane_index_setup::<nacre_exact::Rat>(&m, shaft, block)
            .expect("the crossing is recorded");
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        let zero = |v: NumDef| v.sign() == nacre_exact::Orient::Zero;
        let place = [3, 4].map(|v| NumDef::from(Rat::from_int(v)));
        let (k, x, rank, planes) = (setup.cyls.iter().enumerate())
            .flat_map(|(k, c)| c.crossings.iter().map(move |x| (k, x)))
            .flat_map(|(k, x)| (x.named.iter().enumerate()).map(move |(r, n)| (k, x, r, &n.planes)))
            .find(|&(_, x, rank, planes)| {
                let at = &setup.points[x.points[rank]].at;
                planes.len() == held
                    && (0..2).all(|i| zero(at[i].sub(&place[i])))
                    && at[2].sign() == nacre_exact::Orient::Positive
            })
            .expect("the block's planes pass the curve there");
        let point = combinatorics::NodeId::pair_point(x.points[rank]);
        let mut pairs = Vec::new();
        for (i, &a) in planes.iter().enumerate() {
            pairs.extend(planes[i + 1..].iter().map(|&b| [a.min(b), a.max(b)]));
        }
        let names: Vec<_> = pairs
            .iter()
            .flat_map(|&[a, b]| [k, x.other].map(|c| (a, b, c)))
            .filter_map(|(a, b, c)| combinatorics::pierce_of_pair(&jd, &setup.cyls, c, point, a, b))
            .collect();
        let on_both = [k, x.other].map(|c| {
            let on = |n: &&_| combinatorics::pierce_name(**n).is_some_and(|(_, cyl, _)| cyl == c);
            names.iter().filter(on).count()
        });
        assert!(on_both.iter().all(|&n| n > 0), "{on_both:?}");
        for &tied in &names {
            let mut table = Aliases::default();
            table
                .record_same_point(&jd, &setup.cyls, point, tied)
                .expect("one point");
            for &n in &names {
                assert_eq!(table.canon_point(n), point, "{n:?}, tied by {tied:?}");
            }
        }
        // Before any tie the table has them from the operands.
        let trace_in = combinatorics::trace_input(
            &m,
            [(shaft, &setup.inc_a), (block, &setup.inc_b)],
            &setup.surf_ix,
            setup.planes.len(),
            &jd,
            &setup.plane_ix,
            &setup.cyls,
        );
        let mut seeded = Aliases::default();
        seed_from_operands(&mut seeded, &jd, &setup.cyls, &trace_in).expect("one point");
        for &n in &names {
            assert_eq!(seeded.canon_point(n), point, "{n:?}, from the operands");
        }
        let on = |a, b| {
            let mut points = std::collections::HashMap::new();
            combinatorics::pierce_on_line(&jd, &setup.cyls, &mut points, point, a, b)
        };
        let beside = (0..setup.planes.len()).find(|c| !planes.contains(c));
        let beside = beside.expect("the block's far walls");
        for [a, b] in pairs {
            assert_eq!(on(a, b), Some(true));
            assert_eq!(on(a, beside), Some(false));
        }
    }
}
