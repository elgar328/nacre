//! Where on a piece a point is, and what lies between two: [`PairCurve::place`] and
//! [`PairCurve::stretch`].
//!
//! The expectation is a trace of the curve that knows nothing of rulings or branches. With both
//! angles measured from the axes' common perpendicular, a point of the curve has
//! `r_A·cos φ_A − r_B·cos φ_B = δ`, and with the angles given it is one linear equation away. For
//! `r_A ≥ r_B` and `0 ≤ δ ≤ r_A − r_B` every `φ_B` has two `φ_A`, one of each sign: each sign is a
//! piece, and `φ_B` runs along it one way — cut in two at `φ_B = π` where the radii are equal, as
//! the two signs meet there too.

use super::curve::{read, spans};
use super::*;
use core::f64::consts::{PI, TAU};

/// Two traced parameters this near are one point.
const SAME: f64 = 1e-9;
/// A step along the trace past any rounding, and short of the nearest two points of a test.
const STEP: f64 = 1e-8;

/// The trace of a pair: `a` the cylinder that is not the thinner.
struct Trace {
    /// Each cylinder's origin, unit axis `u`, `u × n` and radius.
    a: ([f64; 3], [f64; 3], [f64; 3], f64),
    b: ([f64; 3], [f64; 3], [f64; 3], f64),
    /// The common perpendicular, from `a` toward `b`.
    n: [f64; 3],
    delta: f64,
}

/// A piece of the trace: `φ_A` above zero, and which half of `φ_B` where it is one half.
type Traced = (bool, Option<bool>);

impl Trace {
    fn new(c0: &CylinderRat, c1: &CylinderRat) -> Trace {
        let radius = |c: &CylinderRat| c.r2().narrow().expect("a small radius").to_f64().sqrt();
        let (a, b) = if radius(c0) >= radius(c1) {
            (c0, c1)
        } else {
            (c1, c0)
        };
        let axis = |c: &CylinderRat| {
            let (o, m, _, _) = frame_f64(c);
            let length = fdot(m, m).sqrt();
            (o, m.map(|x| x / length))
        };
        let ((oa, ua), (ob, ub)) = (axis(a), axis(b));
        let across = fcross(ua, ub);
        let between = core::array::from_fn(|k| ob[k] - oa[k]);
        let sine = fdot(across, across).sqrt();
        let signed = fdot(between, across) / sine;
        let n = across.map(|x| x / if signed < 0.0 { -sine } else { sine });
        let (ra, rb, delta) = (radius(a), radius(b), signed.abs());
        assert!(delta <= ra - rb + 1e-12, "a pair this trace is not of");
        Trace {
            a: (oa, ua, fcross(ua, n), ra),
            b: (ob, ub, fcross(ub, n), rb),
            n,
            delta,
        }
    }

    fn pieces(&self) -> Vec<Traced> {
        let halves: &[Option<bool>] = if self.a.3 == self.b.3 {
            &[Some(false), Some(true)]
        } else {
            &[None]
        };
        [false, true]
            .into_iter()
            .flat_map(|sign| halves.iter().map(move |half| (sign, *half)))
            .collect()
    }

    /// The point of a piece at `φ_B = t`.
    fn point(&self, (above, _): Traced, t: f64) -> [f64; 3] {
        let ((oa, _, va, ra), (ob, ub, vb, rb)) = (self.a, self.b);
        // `(1 ∓ cos φ_A)/2` each as its own sum: `1 − cos²` loses the sine beside a singular point.
        let half = |gap: f64, part: f64| (gap + 2.0 * rb * part * part).max(0.0) / (2.0 * ra);
        let short = half(ra - rb - self.delta, (t / 2.0).sin());
        let long = half(ra - rb + self.delta, (t / 2.0).cos());
        let sine = 2.0 * (short * long).sqrt();
        let sine = if above { sine } else { -sine };
        let foot: [f64; 3] =
            core::array::from_fn(|k| ob[k] + rb * (t.cos() * self.n[k] + t.sin() * vb[k]));
        let w = core::array::from_fn(|k| foot[k] - oa[k]);
        let along = (ra * sine - fdot(w, va)) / fdot(ub, va);
        core::array::from_fn(|k| foot[k] + along * ub[k])
    }

    /// `(sin φ_A, sin φ_B, φ_B)` of a point of the curve.
    fn angles(&self, p: [f64; 3]) -> (f64, f64, f64) {
        let read = |(o, _, v, r): ([f64; 3], [f64; 3], [f64; 3], f64)| {
            let w = core::array::from_fn(|k| p[k] - o[k]);
            (fdot(w, v) / r, fdot(w, self.n) / r)
        };
        let ((sine_a, cosine_a), (sine_b, cosine_b)) = (read(self.a), read(self.b));
        let off = self.a.3 * cosine_a - self.b.3 * cosine_b - self.delta;
        assert!(off.abs() < 1e-12, "a point off the trace: {off}");
        (sine_a, sine_b, sine_b.atan2(cosine_b).rem_euclid(TAU))
    }
}

/// The chart angle and the height of a point about `c`, the height in lengths of its stated axis.
fn chart_f64(p: [f64; 3], c: &CylinderRat) -> (f64, f64) {
    let (o, m, e1, e2) = frame_f64(c);
    let w = core::array::from_fn(|k| p[k] - o[k]);
    let theta = fdot(w, e2).atan2(fdot(w, e1)).rem_euclid(TAU);
    (theta, fdot(w, m) / fdot(m, m))
}

/// One piece of a pair against its trace.
struct Followed {
    traced: Traced,
    /// The piece, by its index.
    index: usize,
    /// Where on the trace the piece starts, and whether it runs toward greater `φ_B`.
    from: f64,
    greater: bool,
    /// How much of the trace it runs through.
    length: f64,
}

struct Followings {
    c0: CylinderRat,
    c1: CylinderRat,
    trace: Trace,
    pieces: Vec<Piece>,
    spans: Vec<Option<(f64, f64)>>,
    followed: Vec<Followed>,
}

impl Followings {
    fn new(c0: &CylinderRat, c1: &CylinderRat) -> Followings {
        let got = read(c0, c1);
        let trace = Trace::new(c0, c1);
        let mut out = Followings {
            c0: c0.clone(),
            c1: c1.clone(),
            spans: spans(&got.arcs, &got.points, c0),
            pieces: got.pieces.clone(),
            followed: Vec::new(),
            trace,
        };
        for traced in out.trace.pieces() {
            // The way the chart angle goes with the trace, against the way the branch is run.
            let (mut index, mut greater) = (None, None);
            for k in 0..360 {
                let t = match traced.1 {
                    None => TAU * (f64::from(k) + 0.37) / 360.0,
                    Some(half) => PI * ((f64::from(k) + 0.37) / 360.0 + f64::from(u8::from(half))),
                };
                let (piece, branch) = out.branch_at(traced, t);
                assert_eq!(
                    *index.get_or_insert(piece),
                    piece,
                    "a trace over two pieces"
                );
                let theta = |t: f64| chart_f64(out.trace.point(traced, t), c0).0;
                let turned = (theta(t + 1e-5) - theta(t - 1e-5) + PI).rem_euclid(TAU) - PI;
                if turned.abs() > 1e-8 {
                    let way = (turned > 0.0) == out.pieces[piece].branches[branch].1;
                    assert_eq!(*greater.get_or_insert(way), way, "a piece run both ways");
                }
            }
            let index = index.expect("a piece");
            let start = match out.pieces[index].ends {
                PieceEnds::Open { from, .. } => from,
                PieceEnds::Returns(point) => point,
                PieceEnds::Closed { anchor, .. } => anchor,
            };
            out.followed.push(Followed {
                traced,
                index,
                from: out.trace.angles(f3(&got.points[start].at)).2,
                greater: greater.expect("a way"),
                length: if traced.1.is_some() { PI } else { TAU },
            });
        }
        let mut indices: Vec<usize> = out.followed.iter().map(|f| f.index).collect();
        indices.sort_unstable();
        assert!(indices.into_iter().eq(0..out.pieces.len()), "every piece");
        out
    }

    /// The piece, and the index of its branch, a point of the trace is on, by its chart angle and
    /// its side of the middle of the ruling's two heights. Not at a turn.
    fn branch_at(&self, traced: Traced, t: f64) -> (usize, usize) {
        let (theta, z) = chart_f64(self.trace.point(traced, t), &self.c0);
        let [a, b, _] = quadratic_f64(&self.c0, &self.c1, theta);
        let upper = z > -b / (2.0 * a);
        // Near a turn the angle is that of the arc's end, to the square of the step.
        let over = |span: &Option<(f64, f64)>| {
            span.is_none_or(|(from, to)| {
                let whole = (to - from).rem_euclid(TAU);
                let whole = if whole < 1e-12 { TAU } else { whole };
                (theta - from + SAME).rem_euclid(TAU) < whole + 2.0 * SAME
            })
        };
        let arcs: Vec<usize> = (0..self.spans.len())
            .filter(|&k| over(&self.spans[k]))
            .collect();
        assert_eq!(arcs.len(), 1, "one arc at {theta}");
        self.pieces
            .iter()
            .enumerate()
            .find_map(|(k, piece)| {
                let on = |(b, _): &(Branch, bool)| (b.arc, b.upper) == (arcs[0], upper);
                Some((k, piece.branches.iter().position(on)?))
            })
            .expect("a branch of no piece")
    }

    /// Where a point is on the pieces it is on: which, how far from its start, and what the
    /// curve does there.
    fn expected(&self, p: &[NumDef; 3]) -> Vec<(usize, f64, PlaceKind)> {
        let (sine_a, sine_b, t) = self.trace.angles(f3(p));
        let (still_a, still_b) = (sine_a.abs() < SAME, sine_b.abs() < SAME);
        // A ruling of the first touches where the angle about the second is `0` or `π`.
        let a_first = self.c0.r2().0 >= self.c1.r2().0;
        let kind = match (still_a && still_b, if a_first { still_b } else { still_a }) {
            (true, _) => PlaceKind::Singular,
            (false, true) => PlaceKind::Turn,
            (false, false) => PlaceKind::Inside,
        };
        let on = |f: &&Followed| {
            kind == PlaceKind::Singular
                || (sine_a > 0.0) == f.traced.0
                    && f.traced.1.is_none_or(|half| half == (sine_b < 0.0))
        };
        self.followed
            .iter()
            .filter(on)
            .map(|f| {
                let gone = if f.greater { t - f.from } else { f.from - t };
                // The point a piece comes back to is its start.
                let gone = (gone + SAME).rem_euclid(TAU) - SAME;
                (f.index, gone.max(0.0), kind)
            })
            .collect()
    }

    /// The branch a piece is on `gone` from its start.
    fn branch_after(&self, index: usize, gone: f64) -> usize {
        let f = self.of(index);
        let t = if f.greater {
            f.from + gone
        } else {
            f.from - gone
        };
        let (piece, branch) = self.branch_at(f.traced, t);
        assert_eq!(piece, index);
        branch
    }

    fn of(&self, index: usize) -> &Followed {
        self.followed
            .iter()
            .find(|f| f.index == index)
            .expect("every piece is followed")
    }

    /// The stretch from one place to another, by walking the trace.
    fn walked(&self, index: usize, from: f64, to: f64) -> Option<Stretch> {
        let length = self.of(index).length;
        let to = match self.pieces[index].ends {
            _ if from + SAME < to => to,
            PieceEnds::Closed { .. } => to + TAU,
            PieceEnds::Returns(_) if to < SAME => TAU,
            _ => return None,
        };
        let whole = (to - from - length).abs() < SAME;
        let mut samples = vec![from + STEP];
        samples.extend((0..90).map(|k| from + (to - from) * (f64::from(k) + 0.5) / 90.0));
        samples.push(to - STEP);
        let mut branches: Vec<usize> = samples
            .into_iter()
            .map(|gone| self.branch_after(index, gone))
            .collect();
        branches.dedup();
        Some(Stretch { branches, whole })
    }
}

/// What a piece is, for a row to say which it has.
fn shape(piece: &Piece, arcs: &[Arc]) -> &'static str {
    let round = matches!(arcs[piece.branches[0].0.arc], Arc::Round);
    match (piece.ends, piece.branches.len()) {
        (PieceEnds::Open { .. }, 1) => "open",
        (PieceEnds::Returns(_), 1) => "returns on one branch",
        (PieceEnds::Returns(_), 2) => "returns through a turn",
        (PieceEnds::Closed { at, .. }, _) => match at {
            AnchorAt::ArcStart => "from the start of its arc",
            AnchorAt::ArcEnd => "from the end of its arc",
            AnchorAt::Seam if round => "round from the seam",
            AnchorAt::Seam => "across the seam",
        },
        ends => panic!("{ends:?}"),
    }
}

/// The pairs, each in statements that put the seam at another place of the curve, with what its
/// pieces are: through, through at an angle, one singular point, and two.
fn pairs() -> Vec<(CylinderRat, CylinderRat, Vec<&'static str>)> {
    let (x, z) = ([1, 0, 0], [0, 0, 1]);
    let (start, end) = ("from the start of its arc", "from the end of its arc");
    let (across, round) = ("across the seam", "round from the seam");
    let (turn, one) = ("returns through a turn", "returns on one branch");
    // `y` from −1 to 3 is where the thicker is cut: twice about it, once on either side.
    let thin = cyl([0, 1, 0], x, [0, 1, 0], 4);
    let slanted = cyl([0, 1, 0], [3, 0, 4], [0, 1, 0], 4);
    let half = cyl([0, 5, 0], x, [0, 1, 0], 25);
    let alike = cyl([0; 3], x, [0, 1, 0], 25);
    let mut out = Vec::new();
    for thin in [thin, slanted] {
        for (axis, seam, want) in [
            (z, x, [start, across]),
            (z, [4, 3, 0], [start, end]),
            (z, [-4, 3, 0], [start, start]),
            (z, [0, 1, 0], [start, start]),
            ([0, 0, -2], [1, 0, 7], [start, across]),
        ] {
            out.push((cyl([0; 3], axis, seam, 25), thin.clone(), want.to_vec()));
        }
        out.push((thin, cyl([0; 3], z, x, 25), vec![round, round]));
    }
    for (axis, seam) in [
        (z, x),
        (z, [1, 1, 0]),
        (z, [0, 1, 0]),
        ([0, 0, -1], [1, -2, 0]),
    ] {
        out.push((cyl([0; 3], axis, seam, 100), half.clone(), vec![turn; 2]));
    }
    for seam in [[0, 1, 0], [0, 1, 2], [0, -1, 0]] {
        let half = cyl([0, 5, 0], x, seam, 25);
        out.push((half, cyl([0; 3], z, x, 100), vec![one; 2]));
    }
    for seam in [x, [1, 1, 0], [0, 1, 0]] {
        out.push((cyl([0; 3], z, seam, 25), alike.clone(), vec!["open"; 4]));
    }
    out.push((alike, cyl([0; 3], z, x, 25), vec!["open"; 4]));
    out
}

/// A pair's points to ask of: its vertices, its turns, and the points planes cut on it — among
/// them the seam's, and points close to a turn on either side of it.
fn asked(c0: &CylinderRat, c1: &CylinderRat) -> Vec<[NumDef; 3]> {
    let got = read(c0, c1);
    let mut out: Vec<[NumDef; 3]> = got.points.iter().map(|p| p.at.clone()).collect();
    for arc in &got.arcs {
        let Arc::Between(ends) = arc else { continue };
        out.extend(ends.iter().filter_map(|end| match end {
            ArcEnd::Turn { at, .. } => Some(at.clone()),
            ArcEnd::Singular(_) => None,
        }));
    }
    let e1 = crate::off_axis_scaled(&c0.ref_dir(), &c0.dir()).expect("small numbers");
    let e2 = crate::cross3_rat(&c0.dir(), &e1).expect("small numbers");
    let off = crate::dot_rat(&e2, &c0.origin()).expect("small numbers");
    let near = Rat::new((3 << 40) - 1, 1 << 40).expect("a rational");
    let mut planes = vec![
        [e2[0], e2[1], e2[2], ri(0).checked_sub(off).expect("small")],
        [ri(0), ri(1), ri(0), ri(0).checked_sub(near).expect("small")],
    ];
    planes.extend([[0, 0, 1, 0], [1, 2, 0, -3], [1, 1, 3, -2], [0, 2, 1, -1]].map(plane));
    out.extend(planes.iter().filter_map(|p| meet(p, c0, c1)).flatten());
    out
}

/// **Every point is on the pieces the trace has it on, on the branch it has it on, and in its
/// order; and between any two a piece runs through what the trace does.**
#[test]
fn a_place_is_where_the_trace_has_it() {
    let mut kinds = [0; 3];
    for (n, (c0, c1, want)) in pairs().into_iter().enumerate() {
        let (curve, pair) = (pair_curve(&c0, &c1), Pair::new(&c0, &c1));
        let PairCurve::Curve { arcs, pieces, .. } = &curve else {
            panic!("axes that are not parallel");
        };
        let shapes: Vec<&str> = pieces.iter().map(|p| shape(p, arcs)).collect();
        assert_eq!(shapes, want, "pair {n}");
        let trace = Followings::new(&c0, &c1);

        let mut on: Vec<Vec<(PiecePlace, f64)>> = vec![Vec::new(); pieces.len()];
        for (i, p) in asked(&c0, &c1).iter().enumerate() {
            let expected = trace.expected(p);
            assert!(!expected.is_empty());
            for (index, places) in on.iter_mut().enumerate() {
                let got = curve.place(&pair, index, p);
                if let Some(got) = &got {
                    // Known to be on the curve, and so not asked: one place.
                    let known = curve.place_on_curve(&pair, index, p).expect("the same");
                    assert_eq!(
                        known.order(got),
                        Some(Ordering::Equal),
                        "pair {n}: point {i}"
                    );
                }
                let Some((_, gone, kind)) = expected.iter().find(|e| e.0 == index) else {
                    assert!(got.is_none(), "pair {n}: point {i} is not on piece {index}");
                    continue;
                };
                let got = got.unwrap_or_else(|| panic!("pair {n}: point {i} on piece {index}"));
                // Just past the point, or before it where the piece ends there.
                let ends = gone + STEP > trace.of(index).length;
                let beside = if ends { gone - STEP } else { gone + STEP };
                let branch = trace.branch_after(index, beside);
                assert_eq!(
                    (got.piece, got.branch, got.kind),
                    (index, branch, *kind),
                    "pair {n}: point {i} on piece {index}"
                );
                kinds[*kind as usize] += 1;
                places.push((got, *gone));
            }
        }
        for (index, places) in on.iter().enumerate() {
            assert!(places.len() > 4, "pair {n}: too few points on {index}");
            for (a, from) in places {
                for (b, to) in places {
                    let order = if (from - to).abs() < SAME {
                        Ordering::Equal
                    } else {
                        from.total_cmp(to)
                    };
                    assert_eq!(
                        a.order(b),
                        Some(order),
                        "pair {n}, piece {index}: {from} {to}"
                    );
                    assert_eq!(
                        curve.stretch(a, b),
                        trace.walked(index, *from, *to),
                        "pair {n}, piece {index}: {from} to {to}"
                    );
                }
            }
            let next = &on[(index + 1) % on.len()][0].0;
            assert_eq!(places[0].0.order(next), None);
            assert_eq!(curve.stretch(&places[0].0, next), None);
        }
    }
    assert!(kinds.iter().all(|k| *k > 30), "{kinds:?}");
}

/// **The whole of a piece, stated**: from its start to its end, and from each of its turns.
#[test]
fn a_whole_piece_is_run_from_its_start_to_its_end() {
    let whole = |branches: &[usize]| {
        Some(Stretch {
            branches: branches.to_vec(),
            whole: true,
        })
    };
    let mut seen = std::collections::BTreeSet::new();
    for (c0, c1, _) in pairs() {
        let (curve, pair) = (pair_curve(&c0, &c1), Pair::new(&c0, &c1));
        let PairCurve::Curve {
            points,
            arcs,
            pieces,
        } = &curve
        else {
            panic!("axes that are not parallel");
        };
        for (index, piece) in pieces.iter().enumerate() {
            let place = |p: &[NumDef; 3]| curve.place(&pair, index, p).expect("on the piece");
            let itself = |p: &[NumDef; 3]| curve.stretch(&place(p), &place(p));
            let kind = shape(piece, arcs);
            seen.insert(kind);
            let start = match piece.ends {
                PieceEnds::Open { from, to } => {
                    let (from, to) = (place(&points[from].at), place(&points[to].at));
                    let there = curve.stretch(&from, &to).expect("the way it runs");
                    assert_eq!(Some(there), whole(&[0]));
                    assert_eq!(curve.stretch(&to, &from), None);
                    assert_eq!(curve.stretch(&from, &from), None);
                    assert_eq!(curve.stretch(&to, &to), None);
                    continue;
                }
                PieceEnds::Returns(point) => point,
                PieceEnds::Closed { anchor, .. } => anchor,
            };
            let from_start: &[usize] = match kind {
                "round from the seam" | "returns on one branch" => &[0],
                "across the seam" => &[0, 1, 0],
                "from the end of its arc" => &[1, 0],
                _ => &[0, 1],
            };
            assert_eq!(itself(&points[start].at), whole(from_start), "{kind}");
            let Arc::Between(ends) = &arcs[piece.branches[0].0.arc] else {
                continue;
            };
            for (k, end) in ends.iter().enumerate() {
                let ArcEnd::Turn { at, .. } = end else {
                    continue;
                };
                let want = if matches!(piece.ends, PieceEnds::Returns(_)) {
                    None
                } else {
                    // At the start of the arc the lower branch starts, and at its end the upper.
                    whole(if k == 0 { &[0, 1] } else { &[1, 0] })
                };
                assert_eq!(itself(at), want, "{kind}");
            }
        }
    }
    assert_eq!(seen.len(), 7, "{seen:?}");
}

/// **Two points the trace cannot tell apart are in order on their branch**: those two planes
/// `2⁻⁶⁰` apart cut, against the way the trace moves across the planes.
#[test]
fn two_close_points_are_in_order() {
    let step = Rat::new(1, 1 << 60).expect("a rational");
    let (mut after, mut before) = (0, 0);
    for (n, (c0, c1, _)) in pairs().into_iter().enumerate() {
        let (curve, pair) = (pair_curve(&c0, &c1), Pair::new(&c0, &c1));
        let trace = Followings::new(&c0, &c1);
        let normal = [1, 2, 3];
        let at = Rat::new(-17, 10).expect("a rational");
        let [low, high] = [at, at.checked_sub(step).expect("small")]
            .map(|d| meet(&[ri(1), ri(2), ri(3), d], &c0, &c1).expect("points"));
        assert_eq!(low.len(), high.len());
        for (p, q) in low.iter().zip(&high) {
            let apart = f3(p).iter().zip(f3(q)).any(|(x, y)| (x - y).abs() > 1e-14);
            assert!(!apart, "farther apart than the trace can tell");
            let expected = trace.expected(p);
            let [(index, gone, PlaceKind::Inside)] = expected[..] else {
                panic!("inside one branch: {expected:?}");
            };
            // Does the piece run toward the second plane here?
            let f = trace.of(index);
            let t = if f.greater {
                f.from + gone
            } else {
                f.from - gone
            };
            let height = |t: f64| fdot(normal.map(f64::from), trace.trace.point(f.traced, t));
            let rise = height(t + 1e-5) - height(t - 1e-5);
            assert!(rise.abs() > 1e-7, "pair {n}: the plane is along the curve");
            let want = if (rise > 0.0) == f.greater {
                after += 1;
                Ordering::Less
            } else {
                before += 1;
                Ordering::Greater
            };
            let [a, b] = [p, q].map(|p| curve.place(&pair, index, p).expect("on the piece"));
            assert_eq!(a.order(&b), Some(want), "pair {n}");
            assert_eq!(b.order(&a), Some(want.reverse()));
            assert_eq!(a.branch, b.branch);
        }
    }
    assert!(after > 10 && before > 10, "{after} {before}");
}

/// **A point off the curve has no place**: off the one cylinder, off the other, off both — by
/// `2⁻⁶⁰`, and on the first one's axis — and no point has one on a piece that is not there.
#[test]
fn a_point_off_the_curve_has_no_place() {
    let step = NumDef::from(Rat::new(1, 1 << 60).expect("a rational"));
    for (c0, c1, _) in pairs() {
        let (curve, pair) = (pair_curve(&c0, &c1), Pair::new(&c0, &c1));
        let PairCurve::Curve { points, pieces, .. } = &curve else {
            panic!("axes that are not parallel");
        };
        let moved = |p: &[NumDef; 3], by: [Rat; 3]| -> [NumDef; 3] {
            core::array::from_fn(|k| p[k].add(&NumDef::from(by[k]).mul(&step)))
        };
        for p in &points[..] {
            let off = [
                // Along the one axis the point stays on that cylinder, and leaves the other.
                moved(&p.at, c0.dir()),
                moved(&p.at, c1.dir()),
                moved(&p.at, v3([1, 1, 1])),
                c0.origin().map(NumDef::from),
            ];
            for (k, q) in off.iter().enumerate() {
                let on = |c: &CylinderRat| {
                    let side = cylinder_radial_side_stated(q, &c.origin(), &c.dir(), c.r2());
                    side == Orient::Zero
                };
                assert!(!(on(&c0) && on(&c1)), "row {k} is on the curve");
                assert!((0..pieces.len()).all(|i| curve.place(&pair, i, q).is_none()));
            }
            assert!(curve.place(&pair, pieces.len(), &p.at).is_none());
        }
    }
    let (c0, c1) = (
        upright(1, [1, 0, 0]),
        cyl([1, 0, 0], [0, 0, 1], [1, 0, 0], 1),
    );
    let (curve, pair) = (pair_curve(&c0, &c1), Pair::new(&c0, &c1));
    let PairCurve::Lines(feet) = &curve else {
        panic!("parallel axes");
    };
    assert!(curve.place(&pair, 0, &feet[0]).is_none());
}

/// The model's corpus: a point a plane cuts is on one piece, or on every piece that ends where it
/// is, and there on the branch whose height it has.
#[test]
fn the_models_corpus_has_its_places() {
    let (mut inside, mut singular) = (0, 0);
    for (n, case) in corpus().iter().enumerate() {
        let (c0, c1) = (&case.c0, &case.c1);
        let curve = pair_curve(c0, c1);
        let (PairCurve::Curve { pieces, .. }, PairMeet::Points(points)) =
            (&curve, plane_cylinder_pair(&case.plane, c0, c1))
        else {
            continue;
        };
        let pair = Pair::new(c0, c1);
        for p in &points {
            let places: Vec<PiecePlace> = (0..pieces.len())
                .filter_map(|k| curve.place(&pair, k, p))
                .collect();
            let Some(first) = places.first() else {
                // The one point of a curve that is on no piece is the one the two touch at.
                let PairCurve::Curve { points, .. } = &curve else {
                    unreachable!()
                };
                let isolated =
                    |q: &CurvePoint| q.kind == PointKind::Isolated && same_point(&q.at, p);
                assert!(points.iter().any(isolated), "row {n}: a point on no piece");
                continue;
            };
            if first.kind == PlaceKind::Singular {
                singular += 1;
                assert!(places.len() > 1, "row {n}");
                continue;
            }
            assert_eq!(places.len(), 1, "row {n}");
            let (ruling, z) = pair.frame.ruling_of(p);
            let heights = pair.heights(&ruling).expect("the axes cross");
            let upper = pieces[first.piece].branches[first.branch].0.upper;
            if first.kind == PlaceKind::Inside {
                inside += 1;
                let height = &heights[usize::from(upper)];
                assert_eq!(height.cmp_value(&z), Ordering::Equal, "row {n}");
            } else {
                assert_eq!(heights.len(), 1, "row {n}");
            }
        }
    }
    assert!(inside > 300 && singular > 0, "{inside} {singular}");
}
