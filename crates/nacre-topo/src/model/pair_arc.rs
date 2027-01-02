//! The curve two cylinders share, read off their truths: what an edge's piece names on it
//! ([`EdgePiece`]), and the [`PairArc`] that piece is realized as.
//!
//! **What is discrete is read here, exactly**: which runs an edge goes through, in what order and
//! which way, and whether an end is where a run ends. Its numbers are the two cylinder caches' and
//! what the two statements say stands between them ([`PairBetween`]).

use super::reading::{PairFrame, ReadFrame, ReadPair, Seen};
use super::*;
use nacre_exact::cylinder_pair::{
    Arc as Rulings, ArcEnd, Pair, PairCurve, PairMeet, PiecePlace, PlaceKind, PointKind,
    plane_cylinder_pair,
};
use nacre_exact::{Num, NumDef, Orient};
use nacre_geom::{PairArc, PairBetween, PairEnd, PairReach, PairRun};
use std::sync::Arc;

type P3 = [NumDef; 3];

/// Two cylinders read together ([`Model::pair_frame`]), in the order they are read in: their curve
/// and what its pieces are placed by, all as `frame` shows them.
#[derive(Clone, Debug)]
pub(crate) struct PairReading {
    pair: PairIn,
    curve: PairCurve,
    /// The first origin and axis direction, then the second's.
    axes: [[P3; 2]; 2],
    frame: ReadFrame,
    /// `None` where no `f64`s say it.
    between: Option<PairBetween>,
}

/// The pair's form in the numbers it is read in.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // the wide one, rational, is the common one
enum PairIn {
    Rational(Pair),
    Stated(Pair<NumDef>),
}

/// A vertex's point as the pair's frame shows it, or that its name has none.
enum SeenPoint {
    Point(Seen<P3>, ReadFrame),
    NoPoint,
}

impl SeenPoint {
    fn stated(self) -> PairPoint {
        match self {
            SeenPoint::Point(p, frame) => PairPoint::Point(frame.back(&p), frame.chain()),
            SeenPoint::NoPoint => PairPoint::NoPoint,
        }
    }
}

/// What an edge's carriers, ends and piece say its curve is ([`Model::edge_shape`]).
#[derive(Clone, Debug)]
pub(crate) enum EdgeShape {
    /// The one curve its two carriers and its ends say.
    Only,
    /// A stretch of the curve two cylinders share.
    Stretch(PairStretch),
}

/// A stretch of a pair's curve as [`PairArc::new`] is given it.
#[derive(Clone, Debug)]
pub(crate) struct PairStretch {
    /// The carriers in the order the pair is read in.
    cylinders: [Handle<Surface>; 2],
    reach: [PairReach; 2],
    runs: Vec<PairRun>,
    /// Whether each end is where its run ends.
    joint: [bool; 2],
    /// As [`PairReading`]'s.
    between: Option<PairBetween>,
}

impl PairReading {
    fn of<N: Num>(read: &ReadPair<N>, form: impl Fn(Pair<N>) -> PairIn) -> PairReading {
        let [c0, c1] = &read.cylinders;
        let pair = Pair::new(c0, c1);
        PairReading {
            curve: pair.curve(),
            pair: form(pair),
            axes: [c0, c1].map(|c| [c.origin(), c.dir()].map(|v| v.map(|x| x.stated()))),
            frame: read.frame,
            between: PairBetween::of([&**c0, &**c1]),
        }
    }

    fn place(&self, piece: usize, p: &P3) -> Option<PiecePlace> {
        match &self.pair {
            PairIn::Rational(pair) => self.curve.place(pair, piece, p),
            PairIn::Stated(pair) => self.curve.place(pair, piece, p),
        }
    }

    /// The stretch of the piece `piece` from `ends[0]` to `ends[1]`; `None` where there is no such
    /// piece, or it does not run from the one to the other.
    ///
    /// The signs that tell the runs apart are [`PairArc::new`]'s, there with why.
    fn stretch(
        &self,
        cylinders: [Handle<Surface>; 2],
        piece: u8,
        ends: &[Seen<P3>; 2],
    ) -> Option<PairStretch> {
        let PairCurve::Curve {
            points,
            arcs,
            pieces,
        } = &self.curve
        else {
            return None;
        };
        let k = usize::from(piece);
        let at = ends.each_ref().map(|p| self.place(k, p));
        let [Some(from), Some(to)] = &at else {
            return None;
        };
        // A piece that ends at a singular point is not run past it.
        self.curve.stretch(from, to)?;

        let [[o0, m0], [o1, m1]] = &self.axes;
        let c = cross(m0, m1);
        let across = cross(m0, &c);
        let lowest = |e: &ArcEnd| {
            let height = match e {
                ArcEnd::Turn { at, .. } => along(at, o1, &c),
                ArcEnd::Singular(i) => along(&points[*i].at, o0, &c),
            };
            height.sign() == Orient::Negative
        };
        let mut reach = [PairReach::First; 2];
        for arc in arcs {
            if let Rulings::Between(ends) = arc {
                for e in ends {
                    reach[usize::from(lowest(e))] = match e {
                        ArcEnd::Turn { .. } => PairReach::Second,
                        ArcEnd::Singular(_) => PairReach::Both,
                    };
                }
            }
        }

        let branches = &pieces.get(k)?.branches;
        let mut runs: Vec<PairRun> = Vec::new();
        // Where each branch's runs start.
        let mut starts: Vec<usize> = Vec::new();
        for (branch, forward) in branches {
            starts.push(runs.len());
            let [leaves, comes] = match &arcs[branch.arc] {
                Rulings::Round => [false; 2],
                Rulings::Between([from, to]) => [lowest(from), lowest(to)],
            };
            let there = PairRun {
                first: !leaves,
                second: branch.upper,
                forward: *forward,
            };
            let mut own = vec![there];
            if leaves == comes {
                own.push(PairRun {
                    first: !there.first,
                    ..there
                });
            }
            if !forward {
                own.reverse();
            }
            runs.extend(own);
        }
        let n = runs.len();

        // The run an end is in and whether it is where that run ends. Joint `j` is where run `j`
        // starts and the one before it stops: a start is in the one, an end in the other.
        let run_of = |at: &PiecePlace, p: &P3, stops: bool| -> Option<(usize, bool)> {
            let joint = |j: usize| (if stops { (j + n - 1) % n } else { j % n }, true);
            Some(match at.kind {
                PlaceKind::Singular => joint(if stops { n } else { 0 }),
                PlaceKind::Turn => joint(starts[at.branch]),
                PlaceKind::Inside => {
                    let base = starts[at.branch];
                    match along(p, o0, &across).sign() {
                        // The ruling its branch's two runs part at; a round arc has two such.
                        Orient::Zero => joint(match &arcs[branches[at.branch].0.arc] {
                            Rulings::Round => {
                                base + usize::from(along(p, o0, &c).sign() == Orient::Negative)
                            }
                            Rulings::Between(_) => base + 1,
                        }),
                        side => {
                            let own = base..starts.get(at.branch + 1).copied().unwrap_or(n);
                            let on = |r: &usize| runs[*r].first == (side == Orient::Positive);
                            (own.into_iter().find(on)?, false)
                        }
                    }
                }
            })
        };
        let (start, joint_from) = run_of(from, &ends[0], false)?;
        let (stop, joint_to) = run_of(to, &ends[1], true)?;
        let count = if start == stop && !joint_from && !joint_to {
            // Along a run the first angle's cosine only falls or only rises.
            let falls = runs[start].forward == runs[start].first;
            let step = along(&ends[1], o0, &c).sub(&along(&ends[0], o0, &c)).sign();
            let ahead = Orient::from_positive(!falls);
            if step == ahead { 1 } else { n + 1 }
        } else {
            (stop + n - start) % n + 1
        };
        Some(PairStretch {
            cylinders,
            reach,
            runs: (0..count).map(|i| runs[(start + i) % n]).collect(),
            joint: [joint_from, joint_to],
            between: self.between,
        })
    }
}

impl Model {
    /// The pair read together, in the order given; `None` where it has no frame. Read once where an
    /// edge on it was pushed ([`Model::keep_pair_reading`]).
    fn pair_reading(&self, cylinders: [Handle<Surface>; 2]) -> Option<Arc<PairReading>> {
        if let Some(kept) = self.pair_readings.get(&cylinders) {
            return Some(kept.clone());
        }
        Some(Arc::new(match self.pair_frame(cylinders)? {
            PairFrame::Rational(read) => PairReading::of(&read, PairIn::Rational),
            PairFrame::Stated(read) => PairReading::of(&read, PairIn::Stated),
        }))
    }

    /// Keep what an edge about to be pushed reads of its two cylinders, so the next edge on them
    /// does not read it again.
    pub(crate) fn keep_pair_reading(&mut self, surfaces: [Handle<Surface>; 2], piece: EdgePiece) {
        let Some(cylinders) = piece.read_about(surfaces) else {
            return;
        };
        if let Some(reading) = self.pair_reading(cylinders) {
            self.pair_readings.insert(cylinders, reading);
        }
    }

    /// **What a [`Vertex::PairCurve`] definition names** — the `rank`-th vertex point of the two
    /// cylinders' curve, read in the pair's frame ([`Model::pair_frame`]), or
    /// [`PairPoint::NoPoint`] where the curve has none there. `None` where the pair has no frame.
    ///
    /// `validate` and the realization read this, so "does this definition name a point" is decided
    /// here alone. A point where the two only touch is no vertex: no edge ends there.
    #[doc(hidden)]
    pub fn pair_curve_point(&self, cylinders: [Handle<Surface>; 2], rank: u8) -> Option<PairPoint> {
        self.pair_curve_seen(cylinders, rank).map(SeenPoint::stated)
    }

    fn pair_curve_seen(&self, cylinders: [Handle<Surface>; 2], rank: u8) -> Option<SeenPoint> {
        let reading = self.pair_reading(cylinders)?;
        let PairCurve::Curve { points, .. } = &reading.curve else {
            return Some(SeenPoint::NoPoint);
        };
        Some(match points.get(usize::from(rank)) {
            Some(p) if p.kind != PointKind::Isolated => {
                SeenPoint::Point(Seen(p.at.clone()), reading.frame)
            }
            _ => SeenPoint::NoPoint,
        })
    }

    /// **What a [`Vertex::CylinderPair`] definition names on a pair whose axes are not parallel** —
    /// the `rank`-th of the points its plane and its cylinders share
    /// ([`nacre_exact::cylinder_pair::plane_cylinder_pair`]), or [`PairPoint::NoPoint`] where there
    /// are fewer. `None` where the pair has no frame, or the plane is not read in it.
    ///
    /// The realization and an edge that ends there read this.
    #[doc(hidden)]
    pub fn cylinder_pair_point(
        &self,
        plane: Handle<Surface>,
        cylinders: [Handle<Surface>; 2],
        rank: u8,
    ) -> Option<PairPoint> {
        (self.cylinder_pair_seen(plane, cylinders, rank)).map(SeenPoint::stated)
    }

    fn cylinder_pair_seen(
        &self,
        plane: Handle<Surface>,
        cylinders: [Handle<Surface>; 2],
        rank: u8,
    ) -> Option<SeenPoint> {
        let stated = |read: &ReadPair<NumDef>| {
            let plane = self.stated_plane_in_frame(plane, read.frame.chain())?;
            Some(ranked(read, plane, rank))
        };
        match self.pair_frame(cylinders)? {
            PairFrame::Rational(read) => {
                let own = match read.frame.chain() {
                    None => (self.world_plane_name(plane).ok()).and_then(|n| n.narrow().copied()),
                    chain => self.plane_in_frame(plane, chain),
                };
                match own {
                    Some(plane) => Some(ranked(&read, plane, rank)),
                    None => stated(&read.stated()),
                }
            }
            PairFrame::Stated(read) => stated(&read),
        }
    }

    /// **What an edge's truth says its curve is** — the one answer to whether its piece names one.
    ///
    /// - [`EdgeDecline::NoPiece`]: a piece named where the carriers' curve has none, past the last,
    ///   or not running from the first end to the second;
    /// - [`EdgeDecline::TwoCylinders`]: two cylinders whose curve has pieces and none named, or one
    ///   cylinder twice;
    /// - [`EdgeDecline::Unstated`]: two cylinders, or an end of a stretch, not read in one frame. An
    ///   end is read by the pair's own points — where a plane crosses it or a vertex of its curve.
    pub(crate) fn edge_shape(
        &self,
        surfaces: [Handle<Surface>; 2],
        vertices: [Handle<Vertex>; 2],
        piece: EdgePiece,
    ) -> Result<EdgeShape, EdgeDecline> {
        let cylinder = |s| matches!(self.surface(s), Surface::Cylinder { .. });
        let only = match piece {
            EdgePiece::Only => Ok(EdgeShape::Only),
            EdgePiece::Of { .. } => Err(EdgeDecline::NoPiece),
        };
        if !surfaces.iter().all(|&s| cylinder(s)) {
            return only;
        }
        if surfaces[0] == surfaces[1] {
            return Err(EdgeDecline::TwoCylinders);
        }
        if self
            .cylinder_pair_relation(surfaces[0], surfaces[1])
            .ok_or(EdgeDecline::Unstated)?
        {
            return only;
        }
        let EdgePiece::Of { place, .. } = piece else {
            return Err(EdgeDecline::TwoCylinders);
        };
        let cylinders = piece.read_about(surfaces).expect("a piece of a pair");
        let reading = self.pair_reading(cylinders).ok_or(EdgeDecline::Unstated)?;
        let end = |v: Handle<Vertex>| {
            let ours = |c: [Handle<Surface>; 2]| Edge::carrier_pair(c[0], c[1]) == surfaces;
            let point = match *self.vertex(v) {
                Vertex::PairCurve { cylinders, rank } if ours(cylinders) => {
                    self.pair_curve_seen(cylinders, rank)
                }
                Vertex::CylinderPair {
                    plane,
                    cylinders,
                    rank,
                } if ours(cylinders) => self.cylinder_pair_seen(plane, cylinders, rank),
                _ => None,
            };
            match point {
                Some(SeenPoint::Point(p, _)) => Ok(p),
                Some(SeenPoint::NoPoint) => Err(EdgeDecline::NoPiece),
                None => Err(EdgeDecline::Unstated),
            }
        };
        let ends = [end(vertices[0])?, end(vertices[1])?];
        reading
            .stretch(cylinders, place, &ends)
            .map(EdgeShape::Stretch)
            .ok_or(EdgeDecline::NoPiece)
    }

    /// Does the edge's piece name a stretch of its carriers' curve between its ends? `None` where
    /// they are not read in one frame. The pushing door asks the same ([`Model::push_edge`]).
    #[doc(hidden)]
    pub fn edge_piece_stands(&self, e: Handle<Edge>) -> Option<bool> {
        let e = self.edge(e);
        match self.edge_shape(e.surfaces, e.vertices, e.piece) {
            Ok(_) => Some(true),
            Err(EdgeDecline::Unstated) => None,
            Err(_) => Some(false),
        }
    }

    /// The stretch realized: the two cylinder caches' numbers and the two ends', each with its own
    /// bound, and what stands between the two cylinders, as they were read.
    pub(crate) fn pair_arc_cache(
        &self,
        stretch: &PairStretch,
        vertices: [Handle<Vertex>; 2],
    ) -> Result<EdgeCache, EdgeDecline> {
        let [first, second] = stretch.cylinders.map(|s| match self.surface_cache(s) {
            SurfaceCache::Cylinder { cache } => cache,
            SurfaceCache::Plane { .. } => unreachable!("a pair is of two cylinders"),
        });
        let mut joint = stretch.joint.into_iter();
        let ends = vertices.map(|v| {
            let p = self.vertex_point(v);
            match joint.next() {
                Some(true) => PairEnd::Joint(p),
                _ => PairEnd::Inside(p),
            }
        });
        let between = stretch.between.ok_or(EdgeDecline::Degenerate)?;
        let arc = PairArc::new(
            *first.value(),
            *second.value(),
            &between,
            stretch.reach,
            &stretch.runs,
            ends,
        )
        .ok_or(EdgeDecline::Degenerate)?;
        let [from, to] = vertices.map(|v| self.vertex_cache(v).road());
        let known =
            first
                .road()
                .and(second.road())
                .and(from.and(to))
                .map(|((a, b), (from, to))| PairArcBound {
                    cylinders: [a, b],
                    ends: [from, to],
                });
        Ok(EdgeCache::PairArc {
            cache: Box::new(Cache::known(arc, known)),
        })
    }
}

/// The `rank`-th of the points the plane and the pair share.
fn ranked<N: Num>(read: &ReadPair<N>, plane: [N; 4], rank: u8) -> SeenPoint {
    let [c0, c1] = &read.cylinders;
    let PairMeet::Points(mut points) = plane_cylinder_pair(&read.frame.plane(plane), c0, c1) else {
        return SeenPoint::NoPoint;
    };
    let rank = usize::from(rank);
    if rank < points.len() {
        SeenPoint::Point(Seen(points.swap_remove(rank)), read.frame)
    } else {
        SeenPoint::NoPoint
    }
}

/// `(p − o)·v`.
fn along(p: &P3, o: &P3, v: &P3) -> NumDef {
    let [x, y, z] = [0, 1, 2].map(|i| p[i].sub(&o[i]).mul(&v[i]));
    x.add(&y).add(&z)
}

fn cross(a: &P3, b: &P3) -> P3 {
    [(1, 2), (2, 0), (0, 1)].map(|(j, k)| a[j].mul(&b[k]).sub(&a[k].mul(&b[j])))
}
