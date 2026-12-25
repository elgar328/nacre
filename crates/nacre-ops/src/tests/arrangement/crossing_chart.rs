//! The chart of a cylinder another solid's cylinder crosses, held against the solids themselves.

use super::*;
use crate::arrangement::cyl_chart::{Chart, Line, branches, chart_of, regions};
use crate::combinatorics::Said;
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
fn result_faces(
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

/// Every cell of every crossed cylinder's chart, against the solids: its middle just inside and
/// just outside the cylinder says what is kept there and whether a face of the result is.
fn check(name: &str, kind: BoolKind, a: &Body, b: &Body) -> Vec<Shape> {
    let mut m = Model::new();
    let (sa, sb) = (a.build(&mut m), b.build(&mut m));
    let setup = plane_index_setup(&m, sa, sb).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
    let cyls = &setup.cyls;
    let (_, curved) = traced(&m, kind, [sa, sb], &setup, &jd)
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

/// Each operation with its operands both ways round, and the column of [`rows`] it reads.
const WAYS: [(BoolKind, bool, usize); 6] = [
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
            Prim::Roof(c) => Some([(X, -2.0, 2.0), (Y, -3.0, 3.0), (Z, c - 1.0, 6.0)]),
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
            Prim::Roof(c) => parts.push(between(([-0.5, 0.0, 1.0], c, f64::INFINITY))),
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
            Prim::Box(..) | Prim::Roof(_) => {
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
fn volumes(a: &Body, b: &Body) -> [f64; 3] {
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
                assert_eq!(e.vertices[0], e.vertices[1], "a whole piece is one edge");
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
    let setup = plane_index_setup(&m, post, rod).expect("the crossing is recorded");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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
    for (name, a, b, _) in &rows() {
        for (kind, swap, _) in WAYS {
            let (x, y) = if swap { (b, a) } else { (a, b) };
            let mut m = Model::new();
            let (sa, sb) = (x.build(&mut m), y.build(&mut m));
            let setup = plane_index_setup(&m, sa, sb).expect("the crossing is recorded");
            let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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
    let setup = plane_index_setup(&m, solids[0], solids[1]).expect("the crossing is recorded");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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
        let setup = plane_index_setup(&m, sa, sb).expect("an enclosed void");
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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

/// The three operations on `a` and `b`, both ways round. The mesh's volume is the one the two
/// solids' own statements give — signed, so a shell whose curves all run the wrong way is not its
/// own answer — the model is valid, and every piece the two share is one edge that two side faces
/// run opposite ways.
fn built_as_the_solids_say(name: &str, a: &Body, b: &Body) {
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
    for (kind, swap, _) in WAYS {
        let (x, y) = if swap { (b, a) } else { (a, b) };
        let at = format!("{name}, {kind:?}, swapped {swap}");
        let mut m = Model::new();
        let (sa, sb) = (x.build(&mut m), y.build(&mut m));
        let pieces: usize = plane_index_setup(&m, sa, sb)
            .unwrap_or_else(|e| panic!("{at}: {e:?}"))
            .cyls
            .iter()
            .flat_map(|c| &c.crossings)
            .map(|x| x.pieces.len())
            .sum();
        let out = crate::boolean(&mut m, kind, sa, sb);
        let out = out.unwrap_or_else(|e| panic!("{at}: {e:?}"));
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
        assert_eq!(2 * uses.len(), pieces, "{at}: a piece is one edge");
        for (e, mut ways) in uses {
            ways.sort_unstable();
            assert_eq!(ways, [false, true], "{at}: edge {e}");
        }
    }
}

#[test]
fn every_cell_beside_a_crossing_is_what_the_solids_say() {
    for (name, a, b, faces) in &rows() {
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

/// **An edge along a ruling that a piece crosses inside it is the stages disagreeing**, by the
/// piece's lower crossing or its upper alike; one that ends where the piece does, or is on a ruling
/// the piece is not over, is asked as any other.
///
/// The pair rule refuses every solid with such an edge, so no boolean hands one over: the edges'
/// planes here are another model's.
#[test]
fn an_edge_a_piece_crosses_inside_is_refused() {
    use combinatorics::{LateralLoop, PieceLoop, QuadRoot};
    use nacre_geom::intersect::RingSide::{Inside, Outside};
    // The pin leaves the post on one side, at `z = 2 ± 0.5` over the ruling `x = 1`.
    let mut m = Model::new();
    let post = Prim::Rod([0.0; 3], Z, X, 1.0, 4.0).build(&mut m);
    let pin = Prim::Rod([0.0, 0.0, 2.0], X, Z, 0.5, 3.0).build(&mut m);
    let crossed = plane_index_setup(&m, post, pin).expect("the crossing is recorded");
    let upright = |c: &&WorkingCyl| c.def.dir()[0] == Rat::from_int(0);
    let post = crossed.cyls.iter().find(upright).expect("the post's side");
    let [crossing] = &post.crossings[..] else {
        panic!("one other cylinder")
    };
    let [piece] = crossing.pieces[..] else {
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
    let setup = plane_index_setup(&m, steps, low).expect("flat solids");
    let jd = Judge::new(&setup.geom, setup.standard, &setup.notes);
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
    let said = |at: [i128; 3], [u, v]: [i128; 2]| {
        let ends = [end(u), end(v)];
        combinatorics::ruling_meets_lateral(&jd, &post.def, &loops, at.map(Rat::from_int), ends)
    };
    let stages = Err(RejectReason::CylinderStagesDisagree);
    for (at, ends, want) in [
        ([1, 0, 0], [0, 40], stages),
        ([1, 0, 0], [0, 20], stages),
        ([1, 0, 0], [20, 40], stages),
        ([1, 0, 0], [0, 15], Ok(Inside)),
        ([1, 0, 0], [25, 40], Ok(Inside)),
        ([1, 0, 0], [15, 25], Ok(Outside)),
        ([-1, 0, 0], [0, 40], Ok(Inside)),
        ([0, 1, 0], [0, 40], Ok(Inside)),
    ] {
        assert_eq!(said(at, ends), want, "{at:?}, {ends:?}");
        let [u, v] = ends;
        assert_eq!(said(at, [v, u]), want, "{at:?}, {ends:?} the other way");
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
                plane_index_setup(&m, a, b).expect("apart")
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
                by: SolidSide::B,
                pair: pair.clone(),
                curve: curve.clone(),
                pieces: Vec::new(),
            };
            let mut loops_seen = 0;
            for set in 1u32..1 << n {
                let loops: Vec<LateralLoop> = (0..n)
                    .filter(|i| set >> i & 1 == 1)
                    .map(|local| {
                        let piece = crate::planes::CrossingPiece {
                            local,
                            place: local,
                            same: true,
                        };
                        LateralLoop::Piece(Box::new(PieceLoop::of(&x, piece)))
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
