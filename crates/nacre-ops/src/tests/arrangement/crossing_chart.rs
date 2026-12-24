//! The chart of a cylinder another solid's cylinder crosses, held against the solids themselves.

use super::*;
use crate::arrangement::cyl_chart::{Chart, Line, branches, chart_of, regions};
use crate::fixtures::{cuboid, cylinder_with_seam};
use crate::planes::LateralCrossing;
use nacre_exact::cylinder_pair::{
    Frame, Pair, PairCurve, PairMeet, PieceEnds, plane_cylinder_pair,
};
use nacre_exact::{BigRat, NumDef, Rat};

type V = [f64; 3];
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
#[derive(Clone, Copy)]
enum Prim {
    /// Base, unit axis, unit seam, radius, height.
    Rod(V, V, V, f64, f64),
    Box(V, V),
    /// Above `z = c + x/2`, below `z = 6`, over `|x| < 2`, `|y| < 3`.
    Roof(f64),
}

impl Prim {
    fn build(self, m: &mut Model) -> Handle<Solid> {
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
            Prim::Roof(c) => super::pair_contact::zx_prism(
                m,
                -3.0,
                6.0,
                [[c - 1.0, -2.0], [c + 1.0, 2.0], [6.0, 2.0], [6.0, -2.0]],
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
            Prim::Roof(c) => {
                p[0].abs() < 2.0 && p[1].abs() < 3.0 && p[2] < 6.0 && p[2] > c + p[0] / 2.0
            }
        }
    }
}

#[derive(Clone)]
struct Body(Prim, Vec<(BoolKind, Prim)>);
impl Body {
    fn build(&self, m: &mut Model) -> Handle<Solid> {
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

/// A crossed class's part in a result: whose laterals cross it, and its faces, one word each ([`word`]).
type Shape = (Vec<SolidSide>, String);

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

/// Every cell of every crossed cylinder's chart, against the solids: its middle just inside and
/// just outside the cylinder says what is kept there and whether a face of the result is.
fn check(name: &str, kind: BoolKind, a: &Body, b: &Body) -> Vec<Shape> {
    let mut m = Model::new();
    let (sa, sb) = (a.build(&mut m), b.build(&mut m));
    let setup = plane_index_setup(&m, sa, sb).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let cyls = &setup.cyls;
    let trace_in = combinatorics::trace_input(
        &m,
        [(sa, &setup.inc_a), (sb, &setup.inc_b)],
        &setup.surf_ix,
        setup.planes.len(),
        &jd,
        &setup.plane_ix,
        cyls,
    );
    let (_, curved) = trace_result_faces_full_for_test(
        &m,
        kind,
        sa,
        sb,
        &jd,
        &setup.planes,
        &setup.plane_ix,
        cyls,
        setup.n_a,
        &setup.class_owner,
        &trace_in,
    )
    .unwrap_or_else(|e| panic!("{name}, {kind:?}: {e:?}"));
    let mut shapes = Vec::new();
    for k in 0..cyls.len() {
        if cyls[k].crossings.is_empty() {
            continue;
        }
        let def = &cyls[k].def;
        let chart = chart_of(&jd, cyls, k, &curved).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let cells = chart.cells();
        let reads: Vec<_> = cells
            .iter()
            .map(|c| {
                chart
                    .read_cell(&jd, k, def, &cyls[k].crossings, kind, c, &curved)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            })
            .collect();
        let found = regions::regions(&jd, def, kind, &chart, &cells, &reads)
            .unwrap_or_else(|e| panic!("{name}, {kind:?}, class {k}: {e:?}"));
        let seen = against_the_solids(name, kind, a, b, &chart, &jd, def, &cells, &reads, cyls, k);
        assert_eq!(
            seen,
            cells.len(),
            "{name}, {kind:?}, class {k}: cells sampled"
        );
        let mut faces: Vec<String> = found.windings(&chart).iter().map(|w| word(w)).collect();
        faces.sort_unstable();
        let by = cyls[k].crossings.iter().map(|x| x.by).collect();
        shapes.push((by, faces.join(" ")));
    }
    // On the product's road the same charts are drawn and the boolean stops before its faces, a class
    // no curve crosses among them or not.
    assert_eq!(
        boolean(&mut m, kind, sa, sb).err(),
        Some(reject(RejectReason::CylinderPairContact)),
        "{name}, {kind:?}"
    );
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
    let at: Vec<_> = chart
        .events
        .iter()
        .map(|e| branches::ruling_at(&frame, e))
        .collect();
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
                Line::Branch { crossing, branch } => {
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

/// The other cylinder of a crossing: the one class whose crossings read the same curve back.
fn other_def(cyls: &[WorkingCyl], k: usize, crossing: usize) -> &nacre_topo::CylinderRat {
    let x = &cyls[k].crossings[crossing];
    &cyls[x.other].def
}

const X: V = [1.0, 0.0, 0.0];
const Y: V = [0.0, 1.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];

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
                vec![(BoolKind::Cut, Prim::Roof(3.7))],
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
                vec![(BoolKind::Cut, Prim::Roof(3.7))],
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
                vec![(BoolKind::Cut, Prim::Roof(3.25))],
            ),
            pin([-0.2, 0.1, 2.5], X, Z, 0.5, 3.0),
            vec![["+-o", "+-o", "o", "o"], ["+-", "+-", "+-", "+-"]],
        ),
    ]
}

#[test]
fn every_cell_beside_a_crossing_is_what_the_solids_say() {
    for (name, a, b, faces) in &rows() {
        for (kind, swap, col) in [
            (BoolKind::Fuse, false, 0),
            (BoolKind::Fuse, true, 0),
            (BoolKind::Cut, false, 1),
            (BoolKind::Cut, true, 2),
            (BoolKind::Common, false, 3),
            (BoolKind::Common, true, 3),
        ] {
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

/// **The two classes of a crossing name each piece alike, and say how each runs it** — held against
/// the points of the pieces themselves: the anchor of the piece, and where planes just beside the
/// anchor cut it, are on the piece the name says in the lower class's reading and on no other, and
/// come there in the order, or against the order, the record says.
#[test]
fn both_readings_of_a_crossing_name_its_pieces_alike() {
    let (mut renamed, mut ways) = (0, [0; 2]);
    for (name, a, b, _) in &rows() {
        for (a, b) in [(a, b), (b, a)] {
            let mut m = Model::new();
            let (sa, sb) = (a.build(&mut m), b.build(&mut m));
            let setup = plane_index_setup(&m, sa, sb).expect("the crossing is recorded");
            for (j, high) in setup.cyls.iter().enumerate() {
                for y in high.crossings.iter().filter(|y| y.other < j) {
                    let low = &setup.cyls[y.other];
                    let x = low
                        .crossings
                        .iter()
                        .find(|x| {
                            let places = |x: &LateralCrossing| -> Vec<usize> {
                                x.pieces.iter().map(|p| p.place).collect()
                            };
                            x.other == j && x.by != y.by && places(x) == places(y)
                        })
                        .unwrap_or_else(|| panic!("{name}: the other class's record"));
                    assert!(x.pieces.iter().all(|p| p.local == p.place && p.same));
                    // The curve, solved again as the higher class states it.
                    let pair = Pair::new(&high.def, &low.def);
                    let curve = pair.curve();
                    let PairCurve::Curve { points, pieces, .. } = &curve else {
                        panic!("{name}: a curve")
                    };
                    for p in &y.pieces {
                        let PieceEnds::Closed { anchor, .. } = pieces[p.local].ends else {
                            panic!("{name}: a closed piece")
                        };
                        let start = &points[anchor].at;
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
                                let mut on =
                                    (0..pieces.len()).filter_map(|i| x.curve.place(&x.pair, i, q));
                                let at = on.next().expect("on the curve");
                                assert_eq!(at.piece, p.place, "{name}: which piece");
                                assert!(on.next().is_none(), "{name}: on one piece");
                                at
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
        renamed > 0 && ways.iter().all(|&w| w > 0),
        "pieces under two numbers {renamed}, run the two ways {ways:?}"
    );
}

/// **A section across the curve is refused before the arrangement** — one that no boundary of either
/// face is on: the tab's top cuts the boss beside the pin, and its circle runs through the pin's
/// loops.
#[test]
fn a_section_across_the_curve_is_refused_before_the_arrangement() {
    let boss = Body(Prim::Rod([0.0; 3], Z, X, 1.0, 4.0), vec![]);
    let pin = Body(
        Prim::Rod([-2.0, 0.0, 2.0], X, Z, 0.5, 4.0),
        vec![
            (BoolKind::Fuse, Prim::Box([1.5, -0.6, 1.0], [2.5, 3.0, 3.0])),
            (BoolKind::Fuse, Prim::Box([-0.3, 0.8, 0.5], [2.0, 3.0, 2.1])),
        ],
    );
    for (a, b) in [(&boss, &pin), (&pin, &boss)] {
        let mut m = Model::new();
        let (a, b) = (a.build(&mut m), b.build(&mut m));
        assert_eq!(
            plane_index_setup(&m, a, b).err(),
            Some(reject(RejectReason::CylinderPairContact))
        );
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
            plane_index_setup(&m, a, b).err(),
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
        let setup = plane_index_setup(&m, a, b).expect("the crossing is recorded");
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
