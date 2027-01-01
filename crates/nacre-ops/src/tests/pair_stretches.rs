//! The stretches of the curve two cylinders share: cut at points planes hold, read by each of the two
//! classes, and joined again.
//!
//! Every answer is held against samples of the curve in `f64`: a point is on a leg where the angle it
//! stands at is on the leg's arc and the branch is at its height.

use super::*;
use crate::planes::PieceName;
use nacre_topo::CylinderRat;
use nacre_topo::Model;
use std::f64::consts::TAU;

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

fn approx(p: &[NumDef; 3]) -> V {
    [0, 1, 2].map(|i| p[i].nearest_f64().expect("a point of the curve"))
}

fn close(a: V, b: V) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() < 1e-6)
}

/// A long rod: an axis through a point, the seam's direction and the radius.
type Rod = (V, V, V, f64);

/// The pairs, by how their curve comes: the second cylinder through the first, the first through the
/// second, one closed piece turning on both, crossing itself twice, crossing itself once, and askew.
const PAIRS: [[Rod; 2]; 6] = {
    const X: V = [1.0, 0.0, 0.0];
    const Y: V = [0.0, 1.0, 0.0];
    const Z: V = [0.0, 0.0, 1.0];
    const O: V = [0.0; 3];
    [
        [(O, Z, X, 2.0), (O, X, Y, 1.0)],
        [(O, Z, Y, 1.0), (O, X, Z, 2.0)],
        [(O, Z, X, 2.0), ([0.0, 1.5, 0.0], X, Z, 1.0)],
        [(O, Z, X, 1.0), (O, X, Y, 1.0)],
        [(O, Z, X, 2.0), ([0.0, 1.0, 0.0], X, Y, 1.0)],
        [
            (O, Z, X, 2.0),
            ([0.0, 0.25, 0.0], [0.96, 0.0, 0.28], Y, 1.0),
        ],
    ]
};

/// Planes `[n, d]`, `n·x + d = 0`, over eight: the third and the fourth through points a curve above
/// crosses itself at.
const CUTS: [[i128; 4]; 8] = [
    [8, 0, 0, -4],
    [0, 8, 0, -2],
    [8, 0, 0, 0],
    [0, 0, 8, 0],
    [0, 0, 8, -3],
    [8, 3, -5, -1],
    [0, 8, 0, -15],
    [0, 0, 8, -8],
];

/// The two rods of a pair, what the planes find of them, and their curve read both ways.
struct Fixture {
    model: Model,
    setup: PlaneSetup,
    cyls: Vec<WorkingCyl>,
    low: Reading,
    high: Reading,
    rounds: [Round; 2],
}

impl Fixture {
    fn of(rods: [Rod; 2]) -> Fixture {
        let mut model = Model::new();
        let [a, b] = rods.map(|(o, d, seam, r)| {
            let base = [0, 1, 2].map(|i| o[i] - 25.0 * d[i]);
            crate::fixtures::cylinder_with_seam(
                &mut model,
                nacre_math::Point3::from_array(base),
                nacre_math::Vector3::from_array(d),
                nacre_math::Vector3::from_array(seam),
                r,
                50.0,
            )
            .solid
        });
        let (setup, surfs) = plane_index_setup_inner(&model, a, b).expect("setup");
        let defs: Vec<CylinderRat> = surfs
            .iter()
            .map(|&s| model.world_cylinder_rat(s).expect("a world cylinder"))
            .collect();
        Fixture {
            cyls: crate::tests::hand_stated_cyls(&defs),
            low: Reading::of(&defs[0], &defs[1]),
            high: Reading::of(&defs[1], &defs[0]),
            rounds: [&defs[0], &defs[1]].map(Round::of),
            model,
            setup,
        }
    }

    /// The curve's named points and its stretches as the two classes read them, cut by `cuts`.
    fn cut(&self, cuts: &[[i128; 4]]) -> (Vec<NamedPoint>, [Vec<CrossingPiece>; 2]) {
        let jd = Judge::new(&self.setup.geom, self.setup.standard, &self.setup.notes);
        let faces: Vec<LateralFace<'_>> = [0, 1]
            .into_iter()
            .flat_map(|k| lateral_faces_of(&self.model, &self.setup, &jd, &self.cyls, k).unwrap())
            .map(|(_, f)| f)
            .collect();
        let [a, b] = &faces[..] else {
            panic!("two side faces")
        };
        let both = [Both::new(&jd, a, b)];
        let planes: Vec<(usize, [Rat; 4])> = (0..)
            .zip(cuts)
            .map(|(c, w)| (c, w.map(|n| Rat::new(n, 8).unwrap())))
            .collect();
        let named = named_points(&both, None, &self.low.curve, &planes, [a.def, b.def])
            .expect("points alone");
        let low: Vec<CrossingPiece> = stretches(&self.low, &named)
            .expect("read")
            .into_iter()
            .map(|s| s.piece)
            .collect();
        let high = mirrored(&self.low, &self.high, &named, &low).expect("one curve");
        (named, [low, high])
    }

    fn reading(&self, k: usize) -> &Reading {
        [&self.low, &self.high][k]
    }

    /// The two cylinders, `k` first.
    fn rounds(&self, k: usize) -> [&Round; 2] {
        [&self.rounds[k], &self.rounds[1 - k]]
    }

    /// The legs of a stretch as class `k` reads it, held to run without a gap from its first named
    /// point to its second — round to where they start where it has none — each the way its piece is
    /// run.
    fn drawn(&self, k: usize, named: &[V], piece: &CrossingPiece) -> Vec<Drawn> {
        let r = self.reading(k);
        let PairCurve::Curve { pieces, .. } = &r.curve else {
            panic!("a curve")
        };
        let run = &pieces[piece.local].branches;
        for leg in piece.run.legs() {
            assert!(run.contains(&(leg.branch, leg.along)));
        }
        let legs: Vec<Drawn> = piece
            .run
            .legs()
            .iter()
            .map(|l| Drawn::of(r, self.rounds(k), l))
            .collect();
        assert_one_run(&legs.iter().collect::<Vec<_>>(), ends_of(named, piece));
        legs
    }

    /// Points of the curve, off every named point.
    fn samples(&self, named: &[V]) -> Vec<V> {
        let [a, b] = &self.rounds;
        (0..90)
            .map(|i| (f64::from(i) + 0.37) / 90.0 * TAU)
            .flat_map(|t| {
                let v = cross(a.m, a.u);
                let (x, y) = (a.r2.sqrt() * t.cos(), a.r2.sqrt() * t.sin());
                a.crossings(b, [0, 1, 2].map(|i| a.o[i] + x * a.u[i] + y * v[i]))
            })
            .filter(|&p| (dot(b.normal(p), b.normal(p)) - b.r2).abs() < 1e-9)
            .filter(|&p| named.iter().all(|&n| !close(n, p)))
            .collect()
    }
}

/// A cylinder in `f64`: a point of its axis, the axis and the seam's direction, and the radius
/// squared.
struct Round {
    o: V,
    m: V,
    u: V,
    r2: f64,
}

impl Round {
    fn of(def: &CylinderRat) -> Round {
        let unit = |v: [Rat; 3]| {
            let v = v.map(|c| c.to_f64());
            v.map(|c| c / dot(v, v).sqrt())
        };
        Round {
            o: def.origin().map(|c| c.to_f64()),
            m: unit(def.dir()),
            u: unit(def.ref_dir()),
            r2: def.radius_f64().expect("a radius").powi(2),
        }
    }

    /// `p` from the axis, square to it.
    fn normal(&self, p: V) -> V {
        let w = [0, 1, 2].map(|i| p[i] - self.o[i]);
        let along = dot(w, self.m);
        [0, 1, 2].map(|i| w[i] - along * self.m[i])
    }

    /// The angle of `p` about the axis, from the seam, in turns.
    fn turns(&self, p: V) -> f64 {
        let n = self.normal(p);
        (dot(n, cross(self.m, self.u)).atan2(dot(n, self.u)) / TAU).rem_euclid(1.0)
    }

    /// Where the ruling through `p` crosses `other`: the lower crossing and the upper.
    fn crossings(&self, other: &Round, p: V) -> [V; 2] {
        // `|n + t·q|² = r²`, `n` and `q` the point and the axis square to the other's.
        let n = other.normal(p);
        let along = dot(self.m, other.m);
        let q = [0, 1, 2].map(|i| self.m[i] - along * other.m[i]);
        let (a, b, c) = (dot(q, q), dot(n, q), dot(n, n) - other.r2);
        let root = (b * b - a * c).max(0.0).sqrt();
        [-root, root].map(|s| {
            let t = (s - b) / a;
            [0, 1, 2].map(|i| p[i] + t * self.m[i])
        })
    }
}

/// A leg in `f64`.
#[derive(Debug)]
struct Drawn {
    upper: bool,
    along: bool,
    /// The angles of its arc in turns and the points there; `None` over every ruling.
    arc: Option<[(f64, V); 2]>,
}

impl Drawn {
    fn of(r: &Reading, rounds: [&Round; 2], leg: &Leg) -> Drawn {
        let upper = leg.branch.upper;
        let arc = leg.ends.as_ref().map(|e| {
            [&e[0], &e[1]].map(|e| {
                let at = approx(&r.pair.point_on(upper, e).expect("on the branch"));
                (rounds[0].turns(at), at)
            })
        });
        Drawn {
            upper,
            along: leg.along,
            arc,
        }
    }

    /// Where it starts and ends, the way it is run.
    fn ends(&self) -> Option<[V; 2]> {
        let [(_, lo), (_, hi)] = self.arc?;
        Some(if self.along { [lo, hi] } else { [hi, lo] })
    }

    fn holds(&self, rounds: [&Round; 2], p: V) -> bool {
        if !close(
            rounds[0].crossings(rounds[1], p)[usize::from(self.upper)],
            p,
        ) {
            return false;
        }
        let Some([(lo, _), (hi, _)]) = self.arc else {
            return true;
        };
        let past = |t: f64| (t - lo).rem_euclid(1.0);
        let len = if (hi - lo).abs() < 1e-9 {
            1.0
        } else {
            past(hi)
        };
        past(rounds[0].turns(p)) < len
    }

    /// The way it runs at `p` in space.
    fn heading(&self, rounds: [&Round; 2], p: V) -> V {
        let n = rounds.map(|r| r.normal(p));
        let tangent = cross(n[0], n[1]);
        let about = dot(tangent, cross(rounds[0].m, n[0])) > 0.0;
        tangent.map(|c| if about == self.along { c } else { -c })
    }
}

/// The points of `named` a stretch runs between, the way its reading runs it.
fn ends_of(named: &[V], piece: &CrossingPiece) -> Option<[V; 2]> {
    let [a, b] = piece.ends?.map(|r| named[r]);
    Some(if piece.same { [a, b] } else { [b, a] })
}

/// Whether `legs` run without a gap from `ends[0]` to `ends[1]`, or round to where they start.
fn assert_one_run(legs: &[&Drawn], ends: Option<[V; 2]>) {
    let walked: Option<Vec<[V; 2]>> = legs.iter().map(|l| l.ends()).collect();
    let Some(walked) = walked else {
        assert!(legs.len() == 1 && ends.is_none(), "a leg over every ruling");
        return;
    };
    for w in walked.windows(2) {
        assert!(close(w[0][1], w[1][0]), "{:?} then {:?}", w[0], w[1]);
    }
    let (first, last) = (walked[0][0], walked[walked.len() - 1][1]);
    let [from, to] = ends.unwrap_or([first, first]);
    assert!(
        close(first, from) && close(last, to),
        "{first:?}..{last:?} is not {from:?}..{to:?}"
    );
}

/// The subsets of the planes a pair is cut by: none, each alone, and all.
fn cuttings() -> Vec<Vec<[i128; 4]>> {
    let mut out = vec![Vec::new()];
    out.extend(CUTS.map(|c| vec![c]));
    out.push(CUTS.to_vec());
    out
}

/// **The stretches are the curve, cut at its named points**: every point of the curve is on one of
/// them and on one leg of it, a stretch runs from its first named point to its second without a gap,
/// and the two classes read each as one set of points, run the same way exactly where they say so.
#[test]
fn the_stretches_of_a_curve_cover_it_once() {
    // Uncut, once cut and cut into more, of a closed piece, of one between two points and of one that
    // returns; and a stretch that leaves a branch and comes back to it.
    let mut met = [[0usize; 3]; 3];
    let mut back = 0;
    for rods in PAIRS {
        let f = Fixture::of(rods);
        for cuts in cuttings() {
            let (named, read) = f.cut(&cuts);
            let at: Vec<V> = named.iter().map(|n| approx(&n.at)).collect();
            let drawn = [0, 1].map(|k| -> Vec<Vec<Drawn>> {
                read[k].iter().map(|p| f.drawn(k, &at, p)).collect()
            });
            let PairCurve::Curve { pieces, .. } = &f.low.curve else {
                panic!("a curve")
            };
            for (i, p) in pieces.iter().enumerate() {
                let of = read[0].iter().filter(|s| s.local == i);
                let whole = read[0].iter().any(|s| s.local == i && s.ends.is_none());
                let n = if whole { 0 } else { of.count() };
                let kind = match p.ends {
                    PieceEnds::Closed { .. } => 0,
                    PieceEnds::Open { .. } => 1,
                    PieceEnds::Returns(_) => 2,
                };
                met[kind][n.min(2)] += 1;
            }
            back += read[0]
                .iter()
                .filter(|s| {
                    s.run.legs().len() > 1
                        && s.run.legs()[0].branch == s.run.legs()[s.run.legs().len() - 1].branch
                })
                .count();
            for p in f.samples(&at) {
                let on = |k: usize| -> Vec<(usize, &Drawn)> {
                    drawn[k]
                        .iter()
                        .enumerate()
                        .flat_map(|(s, legs)| legs.iter().map(move |l| (s, l)))
                        .filter(|(_, l)| l.holds(f.rounds(k), p))
                        .collect()
                };
                let (low, high) = (on(0), on(1));
                let ([(s, l)], [(t, m)]) = (&low[..], &high[..]) else {
                    panic!("{p:?} on {low:?} and {high:?}, {cuts:?}")
                };
                assert_eq!(s, t, "{p:?}");
                let ways = [l.heading(f.rounds(0), p), m.heading(f.rounds(1), p)];
                assert_eq!(dot(ways[0], ways[1]) > 0.0, read[1][*t].same, "{p:?}");
            }
        }
    }
    // A piece that ends at a point the curve crosses itself at is never without an end.
    assert_eq!([met[1][0], met[2][0]], [0, 0], "{met:?}");
    let seen = [
        met[0][0], met[0][1], met[0][2], met[1][1], met[1][2], met[2][1], met[2][2], back,
    ];
    assert!(seen.iter().all(|&n| n > 0), "{met:?}, {back}");
}

/// **A piece joined of stretches is read as they are, one after another**: by either class, whichever
/// way the names were joined, and closed as the whole piece.
#[test]
fn a_joined_piece_is_its_stretches_one_after_another() {
    // Of stretches joined: some of a piece, all of one that closes, and all of one that ends.
    let mut met = [0usize; 3];
    for rods in PAIRS {
        let mut f = Fixture::of(rods);
        for cuts in cuttings() {
            let (named, read) = f.cut(&cuts);
            let at: Vec<V> = named.iter().map(|n| approx(&n.at)).collect();
            let named = std::sync::Arc::new(named);
            for (k, pieces) in read.iter().enumerate() {
                let r = f.reading(k);
                let x = LateralCrossing {
                    other: 1 - k,
                    own: Default::default(),
                    pair: r.pair.clone(),
                    curve: r.curve.clone(),
                    pieces: pieces.clone(),
                    sheets: vec![Default::default(); pieces.len()],
                    named: named.clone(),
                    points: Vec::new(),
                };
                f.cyls[k].crossings = vec![x];
            }
            let drawn = [0, 1].map(|k| -> Vec<Vec<Drawn>> {
                read[k].iter().map(|p| f.drawn(k, &at, p)).collect()
            });
            let check = |name: PieceName, of: &[usize]| {
                for k in [0, 1] {
                    let (_, whole) = f.cyls[k].piece_named(name).expect("a piece of its");
                    assert_eq!((whole.place, whole.ends), (name.place(), name.ends()));
                    let mut of = of.to_vec();
                    if !whole.same {
                        of.reverse();
                    }
                    let apart: Vec<&Leg> = of.iter().flat_map(|&s| read[k][s].run.legs()).collect();
                    assert_eq!(
                        format!("{:?}", whole.run.legs()),
                        format!("{apart:?}"),
                        "{name:?}"
                    );
                    let apart: Vec<&Drawn> = of.iter().flat_map(|&s| &drawn[k][s]).collect();
                    assert_one_run(&apart, ends_of(&at, &whole));
                }
            };
            let name = |s: usize| PieceName::new([0, 1], read[0][s].place, read[0][s].ends);
            for start in 0..read[0].len() {
                // The stretches of its piece from `start` on, as the lower reading runs them.
                let mut run = vec![start];
                loop {
                    let (first, last) = (name(run[0]), name(run[run.len() - 1]));
                    let Some([a, b]) = first.ends().zip(last.ends()).map(|(f, l)| [f[0], l[1]])
                    else {
                        check(first.closed(), &run);
                        break;
                    };
                    let on = run[1..].iter().fold(first, |n, &s| n.joined(name(s), true));
                    let back = run[..run.len() - 1]
                        .iter()
                        .rev()
                        .fold(last, |n, &s| n.joined(name(s), false));
                    assert_eq!((on, on.ends()), (back, Some([a, b])));
                    check(on, &run);
                    let next = (0..read[0].len()).find(|&s| {
                        name(s).place() == first.place() && name(s).ends().unwrap()[0] == b
                    });
                    match next {
                        _ if a == b => {
                            // Closed, it starts anywhere: at the stretch its class has first.
                            let first = (0..run.len()).min_by_key(|&i| run[i]).unwrap();
                            run.rotate_left(first);
                            check(on.closed(), &run);
                            met[1] += usize::from(run.len() > 1);
                            break;
                        }
                        None => {
                            met[2] += usize::from(run.len() > 1);
                            break;
                        }
                        Some(s) => run.push(s),
                    }
                    met[0] += 1;
                }
            }
        }
    }
    assert!(met.iter().all(|&n| n > 0), "{met:?}");
}

/// **A place is one row of the operation's table, whatever curves pass it**, and the row says every
/// cylinder through the place and every class a curve named it by. Of three cylinders on `(3, 4, 1.5)`
/// the first makes a crossing with each of the others: the rows stand in the order of their places, a
/// class has each of its points once, and each crossing's points are the rows of its places, on both of
/// its cylinders.
#[test]
fn a_place_two_curves_share_is_one_point() {
    let Fixture {
        mut setup,
        low,
        high,
        ..
    } = Fixture::of(PAIRS[0]);
    let q = |v: f64| Rat::from_decimal(v).unwrap();
    let defs = [
        ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0),
        ([0.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2.5),
        ([1.0, 0.0, 1.5], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 2.0),
    ]
    .map(|(o, m, e, r)| {
        let [o, m, e] = [o, m, e].map(|v: V| v.map(q));
        CylinderRat::new(o, m, e, nacre_exact::BigRat::square_of(q(r))).unwrap()
    });
    let mut cyls = crate::tests::hand_stated_cyls(&defs);
    let point = |at: V, planes: &[usize]| NamedPoint {
        at: at.map(|v| NumDef::from(q(v))),
        planes: planes.to_vec(),
    };
    let shared = [3.0, 4.0, 1.5];
    let one = vec![point(shared, &[1]), point([-3.0, 4.0, 1.5], &[0])];
    let two = vec![point([3.0, -4.0, 1.5], &[0]), point(shared, &[0])];
    for (other, named) in [(1, one), (2, two)] {
        let named = std::sync::Arc::new(named);
        for (k, other, r) in [(0, other, &low), (other, 0, &high)] {
            cyls[k].crossings.push(LateralCrossing {
                other,
                own: Default::default(),
                pair: r.pair.clone(),
                curve: r.curve.clone(),
                pieces: Vec::new(),
                sheets: Vec::new(),
                named: named.clone(),
                points: Vec::new(),
            });
        }
    }
    let surfaces = Surfaces::of(&setup, &cyls);
    // A class the point is known to be on is not asked, and every other one is.
    let off = Place::of([-3.0, 4.0, 1.5].map(|x| NumDef::from(Rat::try_from_f64(x).unwrap())));
    assert_eq!(surfaces.cylinders(&off, &[]), [0, 1]);
    assert_eq!(surfaces.cylinders(&off, &[2]), [0, 1, 2]);
    let points = state_pair_points(&mut cyls, &mut setup.geom, &surfaces, &[]);
    let said: Vec<_> = (points.iter())
        .map(|p| (approx(&p.at), p.on.clone(), p.planes.clone()))
        .collect();
    assert_eq!(
        said,
        [
            ([-3.0, 4.0, 1.5], vec![0, 1], vec![0]),
            ([3.0, -4.0, 1.5], vec![0, 2], vec![0]),
            (shared, vec![0, 1, 2], vec![0, 1]),
        ]
    );
    let on: Vec<_> = setup.geom.iter().map(|p| p.pair_points.clone()).collect();
    assert_eq!(on[..2], [vec![0, 1, 2], vec![2]]);
    assert!(on[2..].iter().all(Vec::is_empty));
    let of =
        |k: usize| -> Vec<&[usize]> { cyls[k].crossings.iter().map(|x| &x.points[..]).collect() };
    assert_eq!(of(0), [[2, 0], [1, 2]]);
    assert_eq!((of(1), of(2)), (vec![&[2, 0][..]], vec![&[1, 2][..]]));
}
