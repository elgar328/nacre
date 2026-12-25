//! **Solids with edges on the curve two cylinders share** — test-only (`test-util`), and pushed
//! cell by cell: a boolean makes such an edge of a whole piece alone, and these have the
//! others too, cut by a plane. Read as [`super::fixtures`].
//!
//! Each is the material inside some surfaces and outside others, so which way a loop goes is read off
//! the outward normals of an edge's two carriers, and off nothing the kernel says of the curve.

use super::*;
use nacre_exact::cylinder_pair::{PairCurve, PieceEnds, pair_curve};
use nacre_topo::{CylinderRat, EdgePiece};

/// Two cylinders about lines that do not meet end to end: `radii[0]` about the `z` axis, seam at
/// `+x`, and `radii[1]` along `dir` through `(0, offset, 0)`, seam at `+y`.
#[derive(Clone, Copy, Debug)]
pub struct CylinderPairOf {
    pub radii: [i128; 2],
    pub offset: i128,
    /// Across `y`, and not along `z`.
    pub dir: [i128; 3],
    /// Push the second first, so that a stored pair is in the opposite order.
    pub second_first: bool,
    /// Count the pieces of the pair's curve about the second.
    pub about_second: bool,
    /// Count every piece but the first about the other cylinder than the first's
    /// ([`cylinder_common`]).
    pub mixed: bool,
    /// Say the second was slid along itself, so the two are read in no frame but the world's.
    pub second_slid: bool,
}

impl CylinderPairOf {
    /// Along `x`, the first pushed first.
    pub fn square(radii: [i128; 2], offset: i128) -> CylinderPairOf {
        CylinderPairOf {
            radii,
            offset,
            dir: [1, 0, 0],
            second_first: false,
            about_second: false,
            mixed: false,
            second_slid: false,
        }
    }

    /// The two in the order their pieces are counted in.
    fn read<T>(&self, [a, b]: [T; 2]) -> [T; 2] {
        if self.about_second { [b, a] } else { [a, b] }
    }

    fn statements(&self) -> [CylinderRat; 2] {
        let r = |v: [i128; 3]| v.map(Rat::from_int);
        let of = |at, dir, seam, radius| {
            CylinderRat::new(
                r(at),
                r(dir),
                r(seam),
                nacre_exact::BigRat::square_of(Rat::from_int(radius)),
            )
            .expect("a cylinder")
        };
        [
            of([0; 3], [0, 0, 1], [1, 0, 0], self.radii[0]),
            of([0, self.offset, 0], self.dir, [0, 1, 0], self.radii[1]),
        ]
    }

    fn push(&self, m: &mut Model) -> [Handle<Surface>; 2] {
        let f = |v: [i128; 3]| Vector3::from_array(v.map(|x| x as f64));
        let [first, mut second] = self.statements();
        if self.second_slid {
            let back: [i128; 3] =
                core::array::from_fn(|i| if i == 1 { self.offset } else { -self.dir[i] });
            second = CylinderRat::new(
                back.map(Rat::from_int),
                second.dir(),
                second.ref_dir(),
                second.r2().clone(),
            )
            .expect("a cylinder");
        }
        let figure = |at: [i128; 3], dir, seam, radius: i128| {
            nacre_geom::Cylinder::from_axis(
                Point3::from_array(at.map(|x| x as f64)),
                f(dir),
                f(seam),
                radius as f64,
            )
            .expect("a cylinder")
        };
        let mut all = [
            (figure([0; 3], [0, 0, 1], [1, 0, 0], self.radii[0]), first),
            (
                figure([0, self.offset, 0], self.dir, [0, 1, 0], self.radii[1]),
                second,
            ),
        ];
        if self.second_first {
            all.reverse();
        }
        let slid = self.second_slid.then(|| {
            let by = self.dir.map(Rat::from_int);
            m.push_motion(nacre_topo::Motion::Translate { offset: by }, None)
        });
        let mut motions = [None, slid];
        if self.second_first {
            motions.reverse();
        }
        let mut motions = motions.into_iter();
        let mut put = all.map(|(figure, def)| {
            let motion = motions.next().flatten();
            crate::realize::push_cylinder_realized(m, figure, def, motion)
        });
        if self.second_first {
            put.reverse();
        }
        put
    }
}

/// **All two cylinders share**: a face on each side of the thicker the other cylinder leaves by, and
/// between them the thinner's — one band where it passes through, one face pinched at a point where
/// the two touch inside, one on each side where they are equal and meet on their axes. Where the
/// thinner passes only part way in, one face on each. The equal pair's axes meet.
pub fn cylinder_common(m: &mut Model, pair: CylinderPairOf) -> Handle<Solid> {
    let [a, b] = pair.push(m);
    let read = pair.read([a, b]);
    let [c0, c1] = pair.read(pair.statements());
    let PairCurve::Curve { points, pieces, .. } = pair_curve(&c0, &c1) else {
        panic!("the axes are not parallel");
    };
    let vertices: Vec<_> = (0..points.len())
        .map(|rank| {
            pushed(
                m,
                Vertex::PairCurve {
                    cylinders: read,
                    rank: rank as u8,
                },
            )
        })
        .collect();
    let edges: Vec<_> = pieces
        .iter()
        .enumerate()
        .map(|(place, piece)| {
            let [from, to] = match piece.ends {
                PieceEnds::Open { from, to } => [from, to],
                PieceEnds::Returns(at) | PieceEnds::Closed { anchor: at, .. } => [at, at],
            };
            let edge = stretch(m, read, [vertices[from], vertices[to]], place);
            if pair.mixed && place > 0 {
                recounted(m, read, edge)
            } else {
                edge
            }
        })
        .collect();

    // A side of a cylinder is where the other's axis leaves it.
    let [ma, mb] = [a, b].map(|s| m.surface_cache(s).cylinder().unwrap().axis().direction());
    let whole = pieces.len() == 1;
    let sided = |m: &Model, own: Vector3, other: Vector3| -> Vec<Vec<Handle<Edge>>> {
        let out = other - own * other.dot(own);
        [1.0, -1.0]
            .map(|side| {
                edges
                    .iter()
                    .copied()
                    .filter(|&e| (middle(m, e).0 - Point3::origin()).dot(out) * side > 0.0)
                    .collect::<Vec<_>>()
            })
            .into_iter()
            .collect()
    };
    let mut faces = Vec::new();
    for (s, own, other, thin) in [
        (a, ma, mb, pair.radii[0] < pair.radii[1]),
        (b, mb, ma, pair.radii[1] < pair.radii[0]),
    ] {
        if whole || thin {
            faces.push(face(m, s, &edges, &[a, b], &[]));
        } else {
            for own in sided(m, own, other) {
                faces.push(face(m, s, &own, &[a, b], &[]));
            }
        }
    }
    closed(m, faces)
}

/// The upper half of [`cylinder_common`] of a pair as [`CylinderPairOf::square`] has it at radii 5
/// and 2 and offset 1: the plane `z = 0` cuts each closed piece, so its edges on the pair's curve run
/// between two points a plane meets the two at.
pub fn halved_plug(m: &mut Model, pair: CylinderPairOf) -> Handle<Solid> {
    assert_eq!((pair.radii, pair.offset, pair.dir), ([5, 2], 1, [1, 0, 0]));
    let [a, b] = pair.push(m);
    let read = pair.read([a, b]);
    let floor = m.seeded_plane(nacre_exact::Axis::Z);
    let corners = corners(m, floor, read, 4);
    let corner = |m: &Model, x: f64, y: f64| {
        *corners
            .iter()
            .find(|&&v| {
                let p = m.vertex_point(v).as_array();
                p[0] * x > 0.0 && (p[1] - y).abs() < 1e-9
            })
            .expect("a corner")
    };
    let mut edges = Vec::new();
    for x in [1.0, -1.0] {
        let (low, high) = (corner(m, x, -1.0), corner(m, x, 3.0));
        // The arc about `+z`: up `y` on the `+x` side.
        let arc = if x > 0.0 { [low, high] } else { [high, low] };
        edges.push(plain(m, [floor, a], arc));
        edges.push(over(m, read, [low, high], |p| p[2] > 0.0));
    }
    for y in [-1.0, 3.0] {
        let ends = [corner(m, 1.0, y), corner(m, -1.0, y)];
        edges.push(plain(m, [floor, b], ends));
    }
    let on = |m: &Model, s: Handle<Surface>, x: Option<f64>| -> Vec<Handle<Edge>> {
        edges
            .iter()
            .copied()
            .filter(|&e| m.edge(e).surfaces.contains(&s))
            .filter(|&e| x.is_none_or(|x| middle(m, e).0.as_array()[0] * x > 0.0))
            .collect()
    };
    let sides = [a, b, floor];
    let faces = vec![
        {
            let own = on(m, a, Some(1.0));
            face(m, a, &own, &sides, &[])
        },
        {
            let own = on(m, a, Some(-1.0));
            face(m, a, &own, &sides, &[])
        },
        {
            let own = on(m, b, None);
            face(m, b, &own, &sides, &[])
        },
        {
            let own = on(m, floor, None);
            face(m, floor, &own, &sides, &[])
        },
    ];
    closed(m, faces)
}

/// The half over `x = 0` of [`cylinder_common`] of a pair as [`CylinderPairOf::square`] has it at
/// radii 5 and 2 and offset 4: the thinner passes only part way in, and the plane cuts the one
/// piece where its two runs about the thicker part.
pub fn halved_bite(m: &mut Model, pair: CylinderPairOf) -> Handle<Solid> {
    assert_eq!((pair.radii, pair.offset, pair.dir), ([5, 2], 4, [1, 0, 0]));
    let [a, b] = pair.push(m);
    let read = pair.read([a, b]);
    let wall = m.seeded_plane(nacre_exact::Axis::X);
    let found = corners(m, wall, read, 2);
    let upper = usize::from(m.vertex_point(found[1]).as_array()[2] > 0.0);
    // The arc of the thinner about `+x` runs under it from its upper corner to its lower one.
    let ends = [found[upper], found[1 - upper]];
    let edges = [
        over(m, read, ends, |p| p[0] > 0.0),
        plain(m, [wall, a], ends),
        plain(m, [wall, b], ends),
    ];
    let sides = [a, b, wall];
    let faces = sides
        .map(|s| {
            let own: Vec<_> = edges
                .iter()
                .copied()
                .filter(|&e| m.edge(e).surfaces.contains(&s))
                .collect();
            face(m, s, &own, &sides, &[])
        })
        .to_vec();
    closed(m, faces)
}

/// A cylinder about the line through `at` along `dir`, seam at `seam`.
#[derive(Clone, Copy, Debug)]
pub struct RodOf {
    pub at: [Rat; 3],
    pub dir: [i128; 3],
    pub seam: [i128; 3],
    pub radius: Rat,
}

impl RodOf {
    /// About the `z` axis, seam at `+x`.
    fn upright(radius: Rat) -> RodOf {
        RodOf {
            at: [Rat::from_int(0); 3],
            dir: [0, 0, 1],
            seam: [1, 0, 0],
            radius,
        }
    }

    fn statement(&self) -> CylinderRat {
        CylinderRat::new(
            self.at,
            self.dir.map(Rat::from_int),
            self.seam.map(Rat::from_int),
            nacre_exact::BigRat::square_of(self.radius),
        )
        .expect("a cylinder")
    }

    fn push(&self, m: &mut Model) -> Handle<Surface> {
        let f = |v: [i128; 3]| Vector3::from_array(v.map(|x| x as f64));
        let figure = nacre_geom::Cylinder::from_axis(
            Point3::from_array(self.at.map(Rat::to_f64)),
            f(self.dir),
            f(self.seam),
            self.radius.to_f64(),
        )
        .expect("a cylinder");
        crate::realize::push_cylinder_realized(m, figure, self.statement(), None)
    }
}

/// The closed edges where two rods meet, one passing right through the other, each with a vertex of
/// its own. The pieces are counted about the first.
fn rings(m: &mut Model, on: [Handle<Surface>; 2], rods: [&RodOf; 2]) -> Vec<Handle<Edge>> {
    let [p, q] = rods.map(RodOf::statement);
    let PairCurve::Curve { points, pieces, .. } = pair_curve(&p, &q) else {
        panic!("the axes are not parallel");
    };
    let vertices: Vec<_> = (0..points.len())
        .map(|rank| {
            let def = Vertex::PairCurve {
                cylinders: on,
                rank: rank as u8,
            };
            pushed(m, def)
        })
        .collect();
    let ring = |(place, piece): (usize, &nacre_exact::cylinder_pair::Piece)| {
        let PieceEnds::Closed { anchor, .. } = piece.ends else {
            panic!("one passes through the other");
        };
        stretch(m, on, [vertices[anchor]; 2], place)
    };
    pieces.iter().enumerate().map(ring).collect()
}

/// A trunk of radius `r` about `z` between `z = low` and `z = high`, with a hole right through it
/// along each of `holes`. They touch neither a cap nor each other. The pieces are counted about the
/// trunk, or about the holes.
pub fn drilled(
    m: &mut Model,
    r: Rat,
    [low, high]: [Rat; 2],
    holes: &[RodOf],
    about_holes: bool,
) -> Handle<Solid> {
    let trunk = RodOf::upright(r);
    let a = trunk.push(m);
    let (floor, roof) = (
        slanted(m, low, Rat::from_int(0)),
        slanted(m, high, Rat::from_int(0)),
    );
    let bores: Vec<_> = holes.iter().map(|h| h.push(m)).collect();
    let without: Vec<_> = std::iter::once(floor)
        .chain(bores.iter().copied())
        .collect();
    let within = [a, roof];
    let mut edges: Vec<_> = [floor, roof]
        .into_iter()
        .map(|p| {
            let v = pushed(m, Vertex::OnSeam([a, p]));
            plain(m, [p, a], [v, v])
        })
        .collect();
    let mut faces = vec![
        face(m, floor, &edges[..1], &within, &without),
        face(m, roof, &edges[1..], &within, &without),
    ];
    for (hole, &b) in holes.iter().zip(&bores) {
        let own = if about_holes {
            rings(m, [b, a], [hole, &trunk])
        } else {
            rings(m, [a, b], [&trunk, hole])
        };
        faces.push(face(m, b, &own, &within, &without));
        edges.extend(own);
    }
    faces.push(face(m, a, &edges, &within, &without));
    closed(m, faces)
}

/// What a trunk of radius `r` about `z` and a pipe between `outer` and the thinner `inner`, about one
/// line, share: both ends of the pipe are rings on the trunk.
pub fn trimmed_pipe(m: &mut Model, r: Rat, [outer, inner]: [RodOf; 2]) -> Handle<Solid> {
    let trunk = RodOf::upright(r);
    let a = trunk.push(m);
    let [b, c] = [outer, inner].map(|rod| rod.push(m));
    let [on_b, on_c] = [(b, outer), (c, inner)].map(|(s, rod)| rings(m, [a, s], [&trunk, &rod]));
    let (within, without) = ([a, b], [c]);
    let along = m
        .surface_cache(b)
        .cylinder()
        .expect("a cylinder")
        .axis()
        .direction();
    let mut faces = vec![
        face(m, b, &on_b, &within, &without),
        face(m, c, &on_c, &within, &without),
    ];
    for side in [1.0, -1.0] {
        let own: Vec<_> = on_b
            .iter()
            .chain(&on_c)
            .copied()
            .filter(|&e| (middle(m, e).0 - Point3::origin()).dot(along) * side > 0.0)
            .collect();
        faces.push(face(m, a, &own, &within, &without));
    }
    closed(m, faces)
}

/// What is over the plane `z = floor` of [`cylinder_common`] at radii 5 and 2 and offset 1: a cap whose
/// two edges on the pair's curve leave the plane's arcs at a slope that goes to nothing as the plane
/// rises to 2.
pub fn sliver(m: &mut Model, floor: Rat) -> Handle<Solid> {
    let [a, b] = CylinderPairOf::square([5, 2], 1).push(m);
    let z = floor.to_f64();
    let floor = slanted(m, floor, Rat::from_int(0));
    let corners = corners(m, floor, [a, b], 4);
    let corner = |m: &Model, x: f64, y: f64| {
        let there = |&&v: &&Handle<Vertex>| {
            let p = m.vertex_point(v).as_array();
            p[0] * x > 0.0 && (p[1] - 1.0) * y > 0.0
        };
        *corners.iter().find(there).expect("a corner")
    };
    let mut edges = Vec::new();
    for x in [1.0, -1.0] {
        let (low, high) = (corner(m, x, -1.0), corner(m, x, 1.0));
        // The arc about `+z`: up `y` on the `+x` side.
        let arc = if x > 0.0 { [low, high] } else { [high, low] };
        edges.push(plain(m, [floor, a], arc));
        edges.push(over(m, [a, b], [low, high], |p| p[2] > z));
    }
    for y in [-1.0, 1.0] {
        let ends = [corner(m, 1.0, y), corner(m, -1.0, y)];
        edges.push(plain(m, [floor, b], ends));
    }
    let faces = [(a, 1.0), (a, -1.0), (b, 0.0), (floor, 0.0)].map(|(s, side)| {
        let own = beside(m, &edges, s, side);
        face(m, s, &own, &[a, b], &[floor])
    });
    closed(m, faces.to_vec())
}

/// What is over a roof of [`cylinder_common`] at radii `trunk` and 2 and offset 1: on the trunk, a
/// triangle of the pair's curve and an ellipse of each of the roof's two planes. The ridge is along
/// `x`, `rise` from the narrower cylinder's axis in the direction `(3, 4)/5` of `(y, z)`, and either
/// plane falls away from it by `slope`.
pub fn roofed(m: &mut Model, trunk: i128, rise: Rat, slope: Rat) -> Handle<Solid> {
    let [a, b] = CylinderPairOf::square([trunk, 2], 1).push(m);
    let fifths = |n| Rat::new(n, 5).expect("in range");
    let times = |p: Rat, q: Rat| p.checked_mul(q).expect("in range");
    let plus = |p: Rat, q: Rat| p.checked_add(q).expect("in range");
    let over_z = |p: Rat, z: Rat| times(p, Rat::new(z.denom(), z.numer()).expect("not flat"));
    let minus = Rat::from_int(-1);
    let mut roof = |slope: Rat| {
        // Its normal `(3, 4)/5 + slope·(−4, 3)/5`: `y·(Y − 1) + z·Z = rise`.
        let y = plus(fifths(3), times(slope, fifths(-4)));
        let z = plus(fifths(4), times(slope, fifths(3)));
        slanted(m, over_z(plus(rise, y), z), times(minus, over_z(y, z)))
    };
    let (left, right) = (roof(slope), roof(times(minus, slope)));
    let out = |p: [f64; 3]| (p[1] - 1.0) * 0.6 + p[2] * 0.8;
    let across = |p: [f64; 3]| (p[1] - 1.0) * 0.8 - p[2] * 0.6;
    let corner = |m: &mut Model, plane, x: f64, side: f64| {
        let all = corners(m, plane, [a, b], 4);
        let there = |v: &Handle<Vertex>| {
            let p = m.vertex_point(*v).as_array();
            p[0] * x > 0.0 && across(p) * side > 0.0 && out(p) > 0.0
        };
        all.into_iter().find(there).expect("a corner")
    };
    let tips = [0, 1].map(|rank| {
        let def = Vertex::Pierce {
            planes: [left, right],
            cylinder: a,
            rank,
        };
        pushed(m, def)
    });
    let mut edges = vec![plain(m, [left, right], tips)];
    let mut feet = Vec::new();
    for tip in tips {
        let x = m.vertex_point(tip).as_array()[0];
        let (low, high) = (corner(m, left, x, -1.0), corner(m, right, x, 1.0));
        // The arcs about `+z`: up `y` on the `+x` side.
        let arcs = [(left, [low, tip]), (right, [tip, high])];
        for (plane, [from, to]) in arcs {
            let ends = if x > 0.0 { [from, to] } else { [to, from] };
            edges.push(plain(m, [plane, a], ends));
        }
        let rise = rise.to_f64();
        edges.push(over(m, [a, b], [low, high], |p| out(p) > rise));
        feet.push([low, high]);
    }
    for (i, plane) in [left, right].into_iter().enumerate() {
        edges.push(plain(m, [plane, b], [feet[0][i], feet[1][i]]));
    }
    let faces = [(a, 1.0), (a, -1.0), (b, 0.0), (left, 0.0), (right, 0.0)].map(|(s, side)| {
        let own = beside(m, &edges, s, side);
        // The material is over either plane, so each plane's face ends where the other rises.
        let (within, without) = if s == left {
            (vec![a, b, right], vec![left])
        } else if s == right {
            (vec![a, b, left], vec![right])
        } else {
            (vec![a, b], vec![left, right])
        };
        face(m, s, &own, &within, &without)
    });
    closed(m, faces.to_vec())
}

/// Those of `edges` on `s` with their middle on that side of `x = 0`, or all of them for `0`.
fn beside(m: &Model, edges: &[Handle<Edge>], s: Handle<Surface>, side: f64) -> Vec<Handle<Edge>> {
    let there = |&e: &Handle<Edge>| {
        m.edge(e).surfaces.contains(&s)
            && (side == 0.0 || middle(m, e).0.as_array()[0] * side > 0.0)
    };
    edges.iter().copied().filter(there).collect()
}

/// The plane through `(0, 0, z)` that rises by `slope` along `y`, facing up.
fn slanted(m: &mut Model, z: Rat, slope: Rat) -> Handle<Surface> {
    let i = Rat::from_int;
    let up = z.checked_add(slope).expect("in range");
    let named = [[i(0), i(0), z], [i(1), i(0), z], [i(0), i(1), up]];
    let figure = nacre_geom::Plane::from_point_normal(
        Point3::from_array([0.0, 0.0, z.to_f64()]),
        Vector3::from_array([0.0, -slope.to_f64(), 1.0]),
    )
    .expect("a plane");
    crate::realize::push_plane_realized(m, figure, named, None, Orientation::Forward).0
}

/// The two cylinders in the order their pieces are counted in, and the points of their curve on the
/// planes `z = 1` and `y = offset`. Two of a piece's points can be inside one run of it: no
/// coordinate plane cuts there.
pub fn cylinder_pair_points(
    m: &mut Model,
    pair: CylinderPairOf,
) -> ([Handle<Surface>; 2], Vec<Handle<Vertex>>) {
    let pushed_pair = pair.push(m);
    let read = pair.read(pushed_pair);
    let mut found = Vec::new();
    for (normal, points) in [
        ([0.0, 0.0, 1.0], [[0, 0, 1], [1, 0, 1], [0, 1, 1]]),
        (
            [0.0, 1.0, 0.0],
            [[0, 0], [1, 0], [0, 1]].map(|[z, x]| [x, pair.offset, z]),
        ),
    ] {
        let figure = nacre_geom::Plane::from_point_normal(
            Point3::from_array(points[0].map(|x| x as f64)),
            Vector3::from_array(normal),
        )
        .expect("a plane");
        let named = points.map(|p| p.map(Rat::from_int));
        let (plane, _) =
            crate::realize::push_plane_realized(m, figure, named, None, Orientation::Forward);
        let count = (0..8)
            .take_while(|&rank| {
                matches!(
                    m.cylinder_pair_point(plane, read, rank),
                    Some(nacre_topo::PairPoint::Point(..))
                )
            })
            .count();
        found.extend(corners(m, plane, read, count as u8));
    }
    (read, found)
}

/// The points a plane and two cylinders share.
fn corners(
    m: &mut Model,
    plane: Handle<Surface>,
    cylinders: [Handle<Surface>; 2],
    count: u8,
) -> Vec<Handle<Vertex>> {
    (0..count)
        .map(|rank| {
            let def = Vertex::CylinderPair {
                plane,
                cylinders,
                rank,
            };
            pushed(m, def)
        })
        .collect()
}

/// The stretch of the pair's curve between two points of one piece whose middle is `there`: one of
/// the two ways round, on whichever piece runs through both.
fn over(
    m: &mut Model,
    pair: [Handle<Surface>; 2],
    [p, q]: [Handle<Vertex>; 2],
    there: impl Fn([f64; 3]) -> bool,
) -> Handle<Edge> {
    let given = |_: &Model| nacre_topo::EdgeGiven::NONE;
    let place = (0..2)
        .find(|&k| m.derive_edge_curve(pair, [p, q], of(k), given).is_ok())
        .expect("a piece through both");
    let ends = [[p, q], [q, p]]
        .into_iter()
        .find(|&ends| {
            let e = stretch(m, pair, ends, place);
            there(middle(m, e).0.as_array())
        })
        .expect("one way is there");
    stretch(m, pair, ends, place)
}

/// `edge`, a stretch of `pair`'s curve, with its piece counted about the other cylinder: the
/// stretch between the same two vertices that passes `edge`'s middle.
fn recounted(m: &mut Model, [a, b]: [Handle<Surface>; 2], edge: Handle<Edge>) -> Handle<Edge> {
    let there = middle(m, edge).0;
    let [from, to] = m.edge(edge).vertices;
    for place in 0..4 {
        for ends in [[from, to], [to, from]] {
            let mut memo = crate::realize::PlaneMemo::default();
            let pushed = crate::realize::push_edge_realized(m, [b, a], ends, of(place), &mut memo);
            let Ok(e) = pushed else {
                continue;
            };
            let nacre_geom::Curve::PairArc(c) = m.edge_curve(e) else {
                continue;
            };
            let near = |k: i32| c.point_at(c.length() * f64::from(k) / 2000.0) - there;
            if (0..=2000).any(|k| near(k).norm() < 2e-2) {
                return e;
            }
        }
    }
    panic!("no piece about the other passes {there:?}")
}

fn of(place: usize) -> EdgePiece {
    EdgePiece::Of {
        about_second: false,
        place: place as u8,
    }
}

fn pushed(m: &mut Model, def: Vertex) -> Handle<Vertex> {
    crate::realize::push_vertex_realized(
        m,
        def,
        nacre_topo::PointCache::Unrealized {
            value: Point3::origin(),
        },
        crate::realize::ChainLink::Fresh,
    )
}

fn stretch(
    m: &mut Model,
    pair: [Handle<Surface>; 2],
    ends: [Handle<Vertex>; 2],
    place: usize,
) -> Handle<Edge> {
    let mut memo = crate::realize::PlaneMemo::default();
    crate::realize::push_edge_realized(m, pair, ends, of(place), &mut memo)
        .expect("a stretch of the pair's curve")
}

fn plain(m: &mut Model, on: [Handle<Surface>; 2], ends: [Handle<Vertex>; 2]) -> Handle<Edge> {
    let mut memo = crate::realize::PlaneMemo::default();
    crate::realize::push_edge_realized(m, on, ends, EdgePiece::Only, &mut memo)
        .expect("an edge on the plane")
}

/// A point inside an edge, and which way the edge runs there.
fn middle(m: &Model, e: Handle<Edge>) -> (Point3, Vector3) {
    let [from, to] = m.edge(e).vertices.map(|v| m.vertex_point(v));
    match m.edge_curve(e) {
        nacre_geom::Curve::Line(l) => (from.lerp(to, 0.5), l.direction()),
        nacre_geom::Curve::Ellipse(c) => {
            let turn = (c.angle_of(to) - c.angle_of(from)).rem_euclid(core::f64::consts::TAU);
            let at = c.angle_of(from) + turn / 2.0;
            (c.point_at(at), c.point_at(at + 1e-6) - c.point_at(at))
        }
        nacre_geom::Curve::PairArc(c) => {
            let at = c.length() / 2.0;
            (c.point_at(at), c.point_at(at + 1e-6) - c.point_at(at))
        }
    }
}

/// The face on `s` with `edges` around it, the material inside every one of `within` and outside
/// every one of `without`: a loop keeps the face on its left, and the face is on the material's side
/// of the edge's other carrier. The first edge's loop is the outer one.
fn face(
    m: &mut Model,
    s: Handle<Surface>,
    edges: &[Handle<Edge>],
    within: &[Handle<Surface>],
    without: &[Handle<Surface>],
) -> Handle<Face> {
    let out = |m: &Model, s: Handle<Surface>, p| {
        let normal = m.surface_cache(s).to_geom().normal_at(p).unwrap();
        if without.contains(&s) {
            normal * -1.0
        } else {
            normal
        }
    };
    let mut rest: Vec<HalfEdge> = edges
        .iter()
        .map(|&edge| {
            let (p, along) = middle(m, edge);
            let across = *m
                .edge(edge)
                .surfaces
                .iter()
                .find(|&&c| c != s)
                .expect("another carrier");
            assert!(within.contains(&across) || without.contains(&across));
            HalfEdge {
                edge,
                forward: out(m, s, p).cross(along).dot(out(m, across, p)) < 0.0,
            }
        })
        .collect();
    let mut loops = Vec::new();
    while !rest.is_empty() {
        let mut half_edges = vec![rest.remove(0)];
        while let Some(i) = rest
            .iter()
            .position(|&he| m.he_ends(he)[0] == m.he_ends(*half_edges.last().unwrap())[1])
        {
            half_edges.push(rest.remove(i));
        }
        loops.push(Loop { half_edges });
    }
    let outer = loops.remove(0);
    m.push_face(Face {
        surface: s,
        outer,
        inner: loops,
        orientation: if without.contains(&s) {
            Orientation::Reversed
        } else {
            Orientation::Forward
        },
    })
}

fn closed(m: &mut Model, faces: Vec<Handle<Face>>) -> Handle<Solid> {
    let outer = m.push_shell(Shell { faces });
    m.push_solid(Solid {
        outer,
        cavities: vec![],
    })
}
