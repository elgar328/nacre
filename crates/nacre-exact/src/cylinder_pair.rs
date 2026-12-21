//! **The points a plane and two cylinders share**, each stated exactly, in one order.
//!
//! The order is the first cylinder's chart order: the angle about its axis, the seam first, and
//! at one angle the height along its stated axis direction. Nothing here asks how the two axes
//! lie to each other.
//!
//! **The frame.** With the first cylinder's origin `O`, axis `m`, `e₁` the part of its `ref_dir`
//! across the axis and `e₂ = m × e₁`, a point is `O + a·e₁ + b·e₂ + z·m` and the cylinder is
//! `E₁a² + E₂b² = r²` (`Eᵢ = |eᵢ|²`). The second cylinder is one quadratic form in `(1, a, b, z)`.
//! All of it is rational ([`Pair`]).
//!
//! **One coordinate carries the order.** The second cylinder, with `z` taken from the plane, is
//! a conic `G(a, b) = g₂b² + g₁(a)·b + g₀(a)`; where the plane runs along the axis and has no `z`
//! to give, `G` is the plane itself. On the first cylinder `b² = −c/E₂` with `c = E₁a² − r²`, so
//! `G = 0` reads `h + E₂g₁·b = 0` for `h = E₂g₀ − g₂c`, and a shared point's `a` is a root of
//! `R(a) = h² + g₁²·c·E₂`, of degree four at most. Its distinct real roots, ascending, are the
//! candidates; each is one stated number, and `b` and `z` are expressions over it.
//!
//! **At a root `a`.** `−c/E₂` negative: no point, the root is off the cylinder. Zero: `b = 0`,
//! the seam (`a > 0`) or the ruling opposite it. Positive: `b = −h/(E₂g₁)` where `g₁(a) ≠ 0`,
//! and both `b = ±√(−c/E₂)` where it is zero — the one place a root sits under `b`, and there
//! `a` is a root of a polynomial of degree two at most.
//!
//! **The order.** The seam; the half `b > 0` by `a` descending; the opposite ruling; the half
//! `b < 0` by `a` ascending. Two roots are never compared: their index is their order.
//!
//! **The height.** A plane across the axis gives `z` from `(a, b)`. A plane along it holds the
//! whole ruling at `(a, b)`, and the second cylinder cuts that ruling in the roots of a quadratic
//! in `z` ([`Pair::heights`]), the lower first.
//!
//! **No point to name.** `R` zero as a polynomial: the plane holds a whole curve of the pair. A
//! ruling the plane holds lying whole in the second cylinder — which parallel axes alone allow.
//!
//! **The pair without a plane.** [`pair_curve`] reads what the two cylinders share by
//! themselves: the rulings of parallel axes, or a curve as its smooth pieces and the points
//! that are its vertices, in the same chart order.

use crate::quad::{SeamClass, seam_class};
use crate::{BigRat, CylinderRat, NumDef, Orient, Rat};
use num_bigint::BigInt;
use num_traits::{One, Zero};

/// What a plane and two cylinders have in common.
#[derive(Clone, Debug)]
pub enum PairMeet {
    /// The points, in the chart order of the first cylinder.
    Points(Vec<[NumDef; 3]>),
    /// The plane holds a whole curve of the pair: there is no point to name.
    Curve,
}

type Q = num_rational::Ratio<BigInt>;
type V3 = [Q; 3];

fn q(r: Rat) -> Q {
    BigRat::from_rat(r).0
}

fn rat_leaf(x: &Q) -> NumDef {
    NumDef::rat(BigRat(x.clone()))
}

fn dot(a: &V3, b: &V3) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

fn cross(a: &V3, b: &V3) -> V3 {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

/// `s·u − t·v`.
fn comb(s: &Q, u: &V3, t: &Q, v: &V3) -> V3 {
    core::array::from_fn(|k| s * &u[k] - t * &v[k])
}

/// `Σ p[i]·xⁱ` at a stated `x`.
fn at(p: &[Q], x: &NumDef) -> NumDef {
    let mut coeffs = p.iter().rev();
    let Some(top) = coeffs.next() else {
        return rat_leaf(&Q::zero());
    };
    coeffs.fold(rat_leaf(top), |acc, c| acc.mul(x).add(&rat_leaf(c)))
}

fn poly_mul(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut out = vec![Q::zero(); (a.len() + b.len()).saturating_sub(1)];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

/// `s·a + t·b`.
fn poly_comb(s: &Q, a: &[Q], t: &Q, b: &[Q]) -> Vec<Q> {
    (0..a.len().max(b.len()))
        .map(|k| {
            let term = |c: &Q, p: &[Q]| p.get(k).map_or_else(Q::zero, |x| c * x);
            term(s, a) + term(t, b)
        })
        .collect()
}

/// **Two cylinders in the frame of the first**: the module doc's frame, and the second cylinder
/// as one form over it. A plane's conic, a ruling's heights and the height where a ruling
/// touches are readings of that form.
struct Pair {
    o: V3,
    m: V3,
    e1: V3,
    e2: V3,
    /// `E₁` and `E₂`.
    ee1: Q,
    ee2: Q,
    /// The first cylinder's squared radius.
    r2: Q,
    /// The first origin from the second, and the second axis.
    w0: V3,
    mb: V3,
    /// Symmetric: `Σ form[i][j]·xᵢxⱼ` at `x = (1, a, b, z)` is `|w|²|m′|² − (w·m′)² − r′²|m′|²`
    /// for the point's offset `w` from the second origin and the second axis `m′` — zero on the
    /// second cylinder. `form[3][3] = |m × m′|²`, zero exactly where the axes are parallel, and
    /// the rest of its row is zero with it.
    form: [[Q; 4]; 4],
}

impl Pair {
    fn new(c0: &CylinderRat, c1: &CylinderRat) -> Pair {
        let (o, m, f) = (c0.origin().map(q), c0.dir().map(q), c0.ref_dir().map(q));
        let e1 = comb(&dot(&m, &m), &f, &dot(&f, &m), &m);
        let e2 = cross(&m, &e1);
        let w0 = comb(&Q::one(), &o, &Q::one(), &c1.origin().map(q));
        let mb = c1.dir().map(q);
        let mbmb = dot(&mb, &mb);
        let basis = [&w0, &e1, &e2, &m];
        let along = basis.map(|v| dot(v, &mb));
        let mut form: [[Q; 4]; 4] = Default::default();
        for i in 0..4 {
            for j in i..4 {
                form[i][j] = &mbmb * dot(basis[i], basis[j]) - &along[i] * &along[j];
                form[j][i] = form[i][j].clone();
            }
        }
        form[0][0] -= &c1.r2().0 * &mbmb;
        Pair {
            ee1: dot(&e1, &e1),
            ee2: dot(&e2, &e2),
            r2: c0.r2().0.clone(),
            o,
            m,
            e1,
            e2,
            w0,
            mb,
            form,
        }
    }

    /// The point `O + a·e₁ + b·e₂ + z·m`.
    fn point(&self, a: &NumDef, b: &NumDef, z: &NumDef) -> [NumDef; 3] {
        core::array::from_fn(|i| {
            rat_leaf(&self.o[i])
                .add(&rat_leaf(&self.e1[i]).mul(a))
                .add(&rat_leaf(&self.e2[i]).mul(b))
                .add(&rat_leaf(&self.m[i]).mul(z))
        })
    }

    /// `form[i]` against `(1, a, b, 0)`.
    fn row(&self, i: usize, a: &NumDef, b: &NumDef) -> NumDef {
        rat_leaf(&self.form[i][0])
            .add(&rat_leaf(&self.form[i][1]).mul(a))
            .add(&rat_leaf(&self.form[i][2]).mul(b))
    }

    /// **The heights at which the ruling through `(a, b)` meets the second cylinder**, ascending:
    /// the roots of the form as a quadratic in `z`. `None` where the whole ruling lies in it,
    /// which parallel axes alone allow.
    fn heights(&self, a: &NumDef, b: &NumDef) -> Option<Vec<NumDef>> {
        // The two halves of the form agree, so each cross term is stated once, doubled.
        let f = &self.form;
        let twice = |x: &Q| rat_leaf(&(x + x));
        let over_a = twice(&f[0][1]).add(&rat_leaf(&f[1][1]).mul(a));
        let over_b = twice(&f[0][2])
            .add(&twice(&f[1][2]).mul(a))
            .add(&rat_leaf(&f[2][2]).mul(b));
        let q0 = rat_leaf(&f[0][0]).add(&over_a.mul(a)).add(&over_b.mul(b));
        let q2 = &self.form[3][3];
        if q2.is_zero() {
            // The coefficient of `z` is zero with it: the ruling is in the cylinder or clear of it.
            return (q0.sign() != Orient::Zero).then(Vec::new);
        }
        let half = self.row(3, a, b);
        Some(NumDef::real_roots(&[q0, half.add(&half), rat_leaf(q2)]))
    }

    /// The height midway between the two of [`Pair::heights`]: the height of a ruling that
    /// touches, where the two are one. Nothing is decided here — the caller knows it touches.
    /// The axes are not parallel.
    fn middle(&self, a: &NumDef, b: &NumDef) -> NumDef {
        self.row(3, a, b).mul(&rat_leaf(&-self.form[3][3].recip()))
    }
}

/// **The points `plane`, `c0` and `c1` share, in `c0`'s chart order** — the angle about its axis,
/// the seam first, and at one angle the height along its stated axis direction.
///
/// `plane` is `[n, d]` for `n·x + d = 0`, `n` not zero. Coordinates are in the frame the three
/// are stated in. Exact and total: the arithmetic is unbounded, and every branch is a sign the
/// number machine decides.
pub fn plane_cylinder_pair(plane: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat) -> PairMeet {
    let pair = Pair::new(c0, c1);
    let [n0, n1, n2, d] = plane.map(q);
    let n = [n0, n1, n2];
    meet_on(
        &pair,
        &[
            dot(&n, &pair.o) + d,
            dot(&n, &pair.e1),
            dot(&n, &pair.e2),
            dot(&n, &pair.m),
        ],
    )
}

/// [`plane_cylinder_pair`] for a plane stated over the frame: `p₀ + p₁a + p₂b + p₃z = 0`.
fn meet_on(pair: &Pair, p: &[Q; 4]) -> PairMeet {
    let two = Q::from_integer(BigInt::from(2));
    // `c = E₁a² − r²`.
    let c = [-pair.r2.clone(), Q::zero(), pair.ee1.clone()];
    let across = !p[3].is_zero();
    let (g2, g1, g0) = if across {
        // `z` from the plane turns each basis vector into `p₃·vᵢ − pᵢ·m`: the form times `p₃²`.
        let f = &pair.form;
        let g = |i: usize, j: usize| {
            &p[3] * (&p[3] * &f[i][j] - &p[i] * &f[3][j] - &p[j] * &f[i][3])
                + &p[i] * &p[j] * &f[3][3]
        };
        (
            g(2, 2),
            vec![&two * g(0, 2), &two * g(1, 2)],
            vec![g(0, 0), &two * g(0, 1), g(1, 1)],
        )
    } else {
        (
            Q::zero(),
            vec![p[2].clone()],
            vec![p[0].clone(), p[1].clone()],
        )
    };
    // `h = E₂g₀ − g₂c`, and `R = h² + g₁²·c·E₂`.
    let h = poly_comb(&pair.ee2, &g0, &-g2, &c);
    let r = poly_comb(
        &Q::one(),
        &poly_mul(&h, &h),
        &pair.ee2,
        &poly_mul(&poly_mul(&g1, &g1), &c),
    );
    if r.iter().all(Q::is_zero) {
        return PairMeet::Curve;
    }
    let stated: Vec<NumDef> = r.iter().map(rat_leaf).collect();
    let roots = NumDef::real_roots(&stated);

    // The points of the first cylinder on the conic, as `(a, b)`, keyed by the chart order.
    let (zero, inv_ee2) = (rat_leaf(&Q::zero()), rat_leaf(&pair.ee2.recip()));
    let mut on_rim: Vec<((SeamClass, usize), NumDef, NumDef)> = Vec::new();
    for (j, a) in roots.iter().enumerate() {
        // `b² = −c/E₂`: a root that makes it negative is off the cylinder.
        let Some(root) = at(&c, a).neg().mul(&inv_ee2).sqrt() else {
            continue;
        };
        if root.sign() == Orient::Zero {
            // `a` is not zero where `b` is: the point is on the circle.
            let Some(sector) = seam_class(Orient::Zero, a.sign()) else {
                continue;
            };
            on_rim.push(((sector, j), a.clone(), zero.clone()));
            continue;
        }
        // The quotient is refused exactly where `g₁` is zero at this root, and there the conic
        // holds both points of the cylinder over `a`.
        match at(&h, a).neg().div(&at(&g1, a).mul(&rat_leaf(&pair.ee2))) {
            Some(b) if b.sign() == Orient::Negative => {
                on_rim.push(((SeamClass::Lower, j), a.clone(), b));
            }
            // Descending in `a`.
            Some(b) => on_rim.push(((SeamClass::Upper, usize::MAX - j), a.clone(), b)),
            None => {
                on_rim.push(((SeamClass::Upper, usize::MAX - j), a.clone(), root.clone()));
                on_rim.push(((SeamClass::Lower, j), a.clone(), root.neg()));
            }
        }
    }
    on_rim.sort_by_key(|(key, ..)| *key);

    let mut points = Vec::new();
    if across {
        let inv = rat_leaf(&-p[3].recip());
        for (_, a, b) in &on_rim {
            let z = rat_leaf(&p[0])
                .add(&rat_leaf(&p[1]).mul(a))
                .add(&rat_leaf(&p[2]).mul(b))
                .mul(&inv);
            points.push(pair.point(a, b, &z));
        }
        return PairMeet::Points(points);
    }
    // The plane holds the ruling at `(a, b)`.
    for (_, a, b) in &on_rim {
        let Some(heights) = pair.heights(a, b) else {
            return PairMeet::Curve;
        };
        points.extend(heights.iter().map(|z| pair.point(a, b, z)));
    }
    PairMeet::Points(points)
}

/// **How two cylinders meet**, read on the first one.
///
/// A ruling of the first cylinder at `(a, b)` meets the second in the roots of a quadratic in
/// the height, and that quadratic's discriminant is `4|m′|²·(K² − L²)`: `L(a, b) = u·(m × m′)`
/// for the ruling's foot `u` from the second origin — linear in `a` and `b`, rational — and
/// `K² = r′²·|m × m′|²`. `|L|/|m × m′|` is the ruling's distance from the second axis. So on
/// the first cylinder's circle:
/// - the rulings that touch the second cylinder are on two parallel lines, `L = K` and
///   `L = −K`, each a quadratic over `K` to solve, and a point is a radical over `K`;
/// - `L` is a cosine about the circle, with one highest and one lowest ruling, and the rulings
///   that cut the second cylinder twice are those with `|L| < K`. Going about the axis from the
///   highest, the circle falls through `K`, then through `−K`, and rises through `−K`, then
///   through `K` — whichever of the four are there — and a line that touches the circle touches
///   it at the highest or the lowest ruling;
/// - so the order of the points about the axis, and which arcs between them carry the curve,
///   are read from which crossing each is. Where the seam falls among them is the side of the
///   cosine it is on (the sign of `L`'s coefficient of `b`) and its `L` against `K` and `−K`.
///   No two points are compared, and no arc is sampled.
#[derive(Clone, Debug)]
pub enum PairCurve {
    /// Two statements of one surface.
    OneSurface,
    /// Parallel axes: the rulings the two share — none, one where they touch, or two — as their
    /// feet on the plane across the first axis through its origin, in its chart order.
    Lines(Vec<[NumDef; 3]>),
    /// Axes that are not parallel. All three lists are empty where the two do not meet.
    Curve {
        /// The points that are vertices, in the first cylinder's chart order.
        points: Vec<CurvePoint>,
        /// Two for each arc of the circle whose rulings cut the second cylinder twice: the lower
        /// crossing and the upper, along the first axis. The arcs are numbered from the seam by
        /// where they start.
        branches: Vec<Branch>,
        /// The smooth pieces of the curve, each the edge it will be.
        pieces: Vec<Piece>,
    },
}

/// A point of the curve that is a vertex.
#[derive(Clone, Debug)]
pub struct CurvePoint {
    pub at: [NumDef; 3],
    pub kind: PointKind,
}

/// Why a point of the curve is a vertex.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointKind {
    /// The two cylinders touch from outside: the point is all there is of the curve near it.
    Isolated,
    /// The two cylinders touch and cross: four branch ends meet.
    Singular,
    /// The first point, in the chart order, of a closed piece through no singular point — the
    /// one vertex such a piece is given. On the seam it is the lowest point the piece has
    /// there; off it, the ruling the piece starts at.
    Anchor,
}

/// One crossing of the rulings over one arc.
#[derive(Clone, Debug)]
pub struct Branch {
    pub arc: usize,
    /// The upper crossing along the first axis, or the lower.
    pub upper: bool,
    /// Where the arc starts and where it ends, going about the axis.
    pub ends: [BranchEnd; 2],
}

/// What a branch comes to at an end of its arc.
#[derive(Clone, Debug)]
pub enum BranchEnd {
    /// The ruling touches the second cylinder: the arc's other branch goes on from this point.
    /// It cuts nothing, and is a vertex only where it is a piece's anchor.
    Turn([NumDef; 3]),
    /// A singular point, by its index in the points.
    Singular(usize),
    /// The arc is the whole circle: the branch closes on itself.
    Winds,
}

/// A smooth piece of the curve: branches joined at their turns, cut at singular points.
#[derive(Clone, Debug)]
pub struct Piece {
    /// The branches in the order the piece runs through them, each with whether it is run in
    /// the direction of its arc.
    pub branches: Vec<(usize, bool)>,
    /// The singular points it runs from and to, by index — one twice where it comes back to the
    /// point it left. `None`: a closed piece through no singular point.
    pub ends: Option<[usize; 2]>,
    /// The anchor of a closed piece through no singular point, by its index in the points.
    pub anchor: Option<usize>,
}

/// The places a ruling can touch at, in the round about the axis from the highest ruling, two
/// apart: the highest, falling through `K` and through `−K`, the lowest, rising through `−K` and
/// through `K`. The place between two of them is one past the first.
const HIGHEST: u8 = 0;
const FALLS_OVER: u8 = 2;
const FALLS_UNDER: u8 = 4;
const LOWEST: u8 = 6;
const RISES_UNDER: u8 = 8;
const RISES_OVER: u8 = 10;
const ROUND: u8 = 12;

/// A ruling of the first cylinder that touches the second.
struct Touch {
    /// Its place in the round.
    place: u8,
    at: [NumDef; 3],
    /// A line touching the circle here, where two rulings would cross it.
    tangent: bool,
    /// The arc that starts here has `|L| < K`.
    opens: bool,
}

/// **The curve two cylinders share**: what it is made of, and where it gets its vertices.
/// Exact and total.
pub fn pair_curve(c0: &CylinderRat, c1: &CylinderRat) -> PairCurve {
    let pair = Pair::new(c0, c1);
    let (ee1, ee2, cc) = (&pair.ee1, &pair.ee2, &pair.form[3][3]);
    if cc.is_zero() {
        // Any plane across the axes gives the shared rulings; `z = 0` the pair alone states.
        let across = [Q::zero(), Q::zero(), Q::zero(), Q::one()];
        return match meet_on(&pair, &across) {
            PairMeet::Points(feet) => PairCurve::Lines(feet),
            PairMeet::Curve => PairCurve::OneSurface,
        };
    }
    let c = cross(&pair.m, &pair.mb);
    let (l0, l1, l2) = (dot(&pair.w0, &c), dot(&pair.e1, &c), dot(&pair.e2, &c));
    // `L` on the circle is `l₀ ± ρ` at its ends, `ρ² = r²·(l₁²/E₁ + l₂²/E₂)`.
    let spread = &l1 * &l1 / ee1 + &l2 * &l2 / ee2;
    let rho2 = &pair.r2 * &spread;
    let k2 = &c1.r2().0 * cc;
    let k = rat_leaf(&k2)
        .sqrt()
        .expect("a positive rational has a root");

    let touching = |a: &NumDef, b: &NumDef| pair.point(a, b, &pair.middle(a, b));

    // A line `L = ±K` over the circle: its nearest point to the centre is `κ·(l₁/E₁, l₂/E₂)`
    // for `κ = (±K − l₀)/spread`, and its two points are that `∓ τ·(l₂, −l₁)`.
    let (toward_a, toward_b) = (
        rat_leaf(&(&l1 / ee1 / &spread)),
        rat_leaf(&(&l2 / ee2 / &spread)),
    );
    let along = rat_leaf(&(&spread * (ee1 * &l2 * &l2 + ee2 * &l1 * &l1)).recip());
    let (l1n, l2n) = (rat_leaf(&l1), rat_leaf(&l2));
    let mut touches: Vec<Touch> = Vec::new();
    for upper_line in [true, false] {
        let level = if upper_line {
            k.sub(&rat_leaf(&l0))
        } else {
            k.neg().sub(&rat_leaf(&l0))
        };
        let reach = rat_leaf(&rho2).sub(&level.mul(&level));
        let (fa, fb) = (level.mul(&toward_a), level.mul(&toward_b));
        match reach.sign() {
            Orient::Negative => {}
            Orient::Zero => {
                // The line touches the circle at the highest ruling or the lowest, and the
                // curve crosses itself there exactly where `|L| < K` on both sides.
                let highest = level.sign() == Orient::Positive;
                touches.push(Touch {
                    place: if highest { HIGHEST } else { LOWEST },
                    at: touching(&fa, &fb),
                    tangent: true,
                    opens: upper_line == highest,
                });
            }
            Orient::Positive => {
                let tau = reach
                    .mul(&along)
                    .sqrt()
                    .expect("decided positive just above");
                // `L` falls about the axis at the point `−τ·(l₂, −l₁)` from the foot and rises
                // at the other.
                let (ta, tb) = (tau.mul(&l2n), tau.mul(&l1n));
                touches.push(Touch {
                    place: if upper_line { FALLS_OVER } else { FALLS_UNDER },
                    at: touching(&fa.sub(&ta), &fb.add(&tb)),
                    tangent: false,
                    opens: upper_line,
                });
                touches.push(Touch {
                    place: if upper_line { RISES_OVER } else { RISES_UNDER },
                    at: touching(&fa.add(&ta), &fb.sub(&tb)),
                    tangent: false,
                    opens: !upper_line,
                });
            }
        }
    }

    // The seam's place in the same round.
    let seam_a = rat_leaf(&(&pair.r2 / ee1))
        .sqrt()
        .expect("a positive rational has a root");
    let at_seam = rat_leaf(&l0).add(&l1n.mul(&seam_a));
    let (over, under) = (at_seam.sub(&k).sign(), at_seam.add(&k).sign());
    let seam: u8 = match l2n.sign() {
        Orient::Negative => match (over, under) {
            (Orient::Positive, _) => HIGHEST + 1,
            (Orient::Zero, _) => FALLS_OVER,
            (Orient::Negative, Orient::Positive) => FALLS_OVER + 1,
            (Orient::Negative, Orient::Zero) => FALLS_UNDER,
            (Orient::Negative, Orient::Negative) => FALLS_UNDER + 1,
        },
        Orient::Positive => match (over, under) {
            (_, Orient::Negative) => LOWEST + 1,
            (_, Orient::Zero) => RISES_UNDER,
            (Orient::Negative, Orient::Positive) => RISES_UNDER + 1,
            (Orient::Zero, Orient::Positive) => RISES_OVER,
            (Orient::Positive, Orient::Positive) => RISES_OVER + 1,
        },
        Orient::Zero if l1n.sign() == Orient::Positive => HIGHEST,
        Orient::Zero => LOWEST,
    };
    touches.sort_by_key(|t| (t.place + ROUND - seam) % ROUND);

    // The two points of the curve on the seam ruling, the lower first, where it cuts twice.
    let on_seam = || -> Vec<[NumDef; 3]> {
        let zero = rat_leaf(&Q::zero());
        pair.heights(&seam_a, &zero)
            .expect("the axes are not parallel")
            .iter()
            .map(|z| pair.point(&seam_a, &zero, z))
            .collect()
    };
    let anchor = |at: [NumDef; 3]| CurvePoint {
        at,
        kind: PointKind::Anchor,
    };

    let count = touches.len();
    if count == 0 {
        // No ruling touches: every one cuts twice or none does, and `L` is `l₀` somewhere.
        if rat_leaf(&(&k2 - &l0 * &l0)).sign() != Orient::Positive {
            return PairCurve::Curve {
                points: Vec::new(),
                branches: Vec::new(),
                pieces: Vec::new(),
            };
        }
        let winds = |upper: bool| Branch {
            arc: 0,
            upper,
            ends: [BranchEnd::Winds, BranchEnd::Winds],
        };
        let piece = |branch: usize| Piece {
            branches: vec![(branch, true)],
            ends: None,
            anchor: Some(branch),
        };
        return PairCurve::Curve {
            points: on_seam().into_iter().map(anchor).collect(),
            branches: vec![winds(false), winds(true)],
            pieces: vec![piece(0), piece(1)],
        };
    }

    // An arc from touch `i` to the next is a closed piece of its own where both are turns.
    let first_on_seam = touches[0].place == seam;
    let closes =
        |i: usize| touches[i].opens && !touches[i].tangent && !touches[(i + 1) % count].tangent;
    // Its anchor is the turn it starts at — the first in the chart order — but for the arc
    // that runs across the seam, which is anchored on it: at the turn that is the seam, or at
    // the lower of the piece's two points there.
    let anchored_at = |i: usize| -> Option<usize> {
        if i + 1 < count {
            Some(i)
        } else {
            first_on_seam.then_some(0)
        }
    };
    let mut points: Vec<CurvePoint> = Vec::new();
    let across_seam = closes(count - 1) && !first_on_seam;
    if across_seam {
        points.extend(on_seam().into_iter().next().map(anchor));
    }
    // Per touch: the point it is, if it is one.
    let mut point_of: Vec<Option<usize>> = Vec::with_capacity(count);
    for (e, touch) in touches.iter().enumerate() {
        let kind = if touch.tangent && touch.opens {
            PointKind::Singular
        } else if touch.tangent {
            PointKind::Isolated
        } else if (0..count).any(|i| closes(i) && anchored_at(i) == Some(e)) {
            PointKind::Anchor
        } else {
            point_of.push(None);
            continue;
        };
        point_of.push(Some(points.len()));
        points.push(CurvePoint {
            at: touch.at.clone(),
            kind,
        });
    }

    let end = |e: usize| match point_of[e] {
        Some(index) if touches[e].tangent => BranchEnd::Singular(index),
        _ => BranchEnd::Turn(touches[e].at.clone()),
    };
    let singular = |e: usize| point_of[e].filter(|_| touches[e].tangent);
    let (mut branches, mut pieces): (Vec<Branch>, Vec<Piece>) = (Vec::new(), Vec::new());
    for i in (0..count).filter(|&i| touches[i].opens) {
        let (next, arc, lower) = ((i + 1) % count, branches.len() / 2, branches.len());
        let upper = lower + 1;
        for upper in [false, true] {
            branches.push(Branch {
                arc,
                upper,
                ends: [end(i), end(next)],
            });
        }
        match (singular(i), singular(next)) {
            (None, None) => pieces.push(Piece {
                branches: vec![(lower, true), (upper, false)],
                ends: None,
                anchor: match anchored_at(i) {
                    Some(e) => point_of[e],
                    None => Some(0),
                },
            }),
            (Some(s), None) => pieces.push(Piece {
                branches: vec![(lower, true), (upper, false)],
                ends: Some([s, s]),
                anchor: None,
            }),
            (None, Some(s)) => pieces.push(Piece {
                branches: vec![(lower, false), (upper, true)],
                ends: Some([s, s]),
                anchor: None,
            }),
            (Some(from), Some(to)) => {
                for branch in [lower, upper] {
                    pieces.push(Piece {
                        branches: vec![(branch, true)],
                        ends: Some([from, to]),
                        anchor: None,
                    });
                }
            }
        }
    }
    PairCurve::Curve {
        points,
        branches,
        pieces,
    }
}

#[cfg(test)]
#[path = "tests/cylinder_pair.rs"]
mod tests;
