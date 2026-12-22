//! **Solids with edges on the curve two cylinders share** — test-only (`test-util`), and pushed
//! cell by cell: no operation makes such an edge yet. Read as [`super::fixtures`].
//!
//! Each is what two half spaces' worth of material share, so which way a loop goes is read off the
//! outward normals of an edge's two carriers, and off nothing the kernel says of the curve.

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
            stretch(m, read, [vertices[from], vertices[to]], place)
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
            faces.push(face(m, s, &edges, &[a, b]));
        } else {
            for own in sided(m, own, other) {
                faces.push(face(m, s, &own, &[a, b]));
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
    for (place, x) in [1.0, -1.0].into_iter().enumerate() {
        let (low, high) = (corner(m, x, -1.0), corner(m, x, 3.0));
        // The arc about `+z`: up `y` on the `+x` side.
        let arc = if x > 0.0 { [low, high] } else { [high, low] };
        edges.push(plain(m, [floor, a], arc));
        let place = [place, 1 - place]
            .into_iter()
            .find(|&k| {
                m.derive_edge_curve(read, [low, high], of(k), |_| nacre_topo::EdgeGiven::NONE)
                    .is_ok()
            })
            .expect("a piece through both");
        edges.push(over(m, read, [low, high], place, 2));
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
            face(m, a, &own, &sides)
        },
        {
            let own = on(m, a, Some(-1.0));
            face(m, a, &own, &sides)
        },
        {
            let own = on(m, b, None);
            face(m, b, &own, &sides)
        },
        {
            let own = on(m, floor, None);
            face(m, floor, &own, &sides)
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
        over(m, read, ends, 0, 0),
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
            face(m, s, &own, &sides)
        })
        .to_vec();
    closed(m, faces)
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

/// The stretch of a piece between two points of it that keeps over the coordinate plane both are
/// on: one of the two ways round.
fn over(
    m: &mut Model,
    pair: [Handle<Surface>; 2],
    [p, q]: [Handle<Vertex>; 2],
    place: usize,
    axis: usize,
) -> Handle<Edge> {
    let ends = [[p, q], [q, p]]
        .into_iter()
        .find(|&ends| {
            let e = stretch(m, pair, ends, place);
            middle(m, e).0.as_array()[axis] > 0.0
        })
        .expect("one way is over the plane");
    stretch(m, pair, ends, place)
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

/// The face on `s` with `edges` around it, the material inside every one of `sides`: a loop keeps
/// the face on its left, and the face is on the inner side of the edge's other carrier.
fn face(
    m: &mut Model,
    s: Handle<Surface>,
    edges: &[Handle<Edge>],
    sides: &[Handle<Surface>],
) -> Handle<Face> {
    let out = |m: &Model, s: Handle<Surface>, p| m.surface_cache(s).to_geom().normal_at(p).unwrap();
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
            assert!(sides.contains(&across));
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
        orientation: Orientation::Forward,
    })
}

fn closed(m: &mut Model, faces: Vec<Handle<Face>>) -> Handle<Solid> {
    let outer = m.push_shell(Shell { faces });
    m.push_solid(Solid {
        outer,
        cavities: vec![],
    })
}
