use super::*;
use crate::scalar::{
    Exact, Field, Num, W, dot, dot_sign, normal, parallel, point_side, vec_add, vec_scale, vec_sub,
    whole_cross, whole_dot,
};
/// **A cylinder's unit cross-section frame in its own numbers** — `û₁ = ref_dir/‖ref_dir‖`,
/// `û₂ = (dir × ref_dir)/(‖dir‖‖ref_dir‖)`, both exact, ⊥ the axis and to each other.
///
/// `None` — and the three causes are told apart on purpose:
/// * `ref_dir` is **parallel to the axis** (a zero vector included — [`parallel_rat`] says so):
///   the statement pins no cross-section at all;
/// * `ref_dir` is **not perpendicular** to the axis ([`dot_sign_rat`], exact and total). The
///   general recipe would project it, and that is deliberately **not** done here: a caller who
///   needs the frame of a `CylinderRat` gets a frame whose `û·dir = 0` is a *fact*, not a
///   derivation, because everything downstream (`quad::cylinder_radial_side` reduces to
///   `‖dir‖²·r²·(û·û − 1)`) is sound only when that holds exactly.
/// * the number does not hold a norm ([`Num::root_recip`]: over [`Rat`] an irrational one), or the
///   arithmetic left `i128`.
///
/// Every cylinder the modelling road states satisfies the first two by construction — a sketch
/// frame is checked orthonormal exactly, and `ref_dir` is either its `x̂` or a rim chord divided
/// by its own radius — so `None` there means the third cause alone.
#[doc(hidden)]
pub fn cyl_unit_frame<N: Num>(dir: &[N; 3], ref_dir: &[N; 3]) -> Option<([N; 3], [N; 3])> {
    if parallel(ref_dir, dir) || dot_sign(ref_dir, dir) != Orient::Zero {
        return None;
    }
    let cross = scalar::cross3(dir, ref_dir)?;
    let inv_e = dot(ref_dir, ref_dir)?.root_recip()?;
    let inv_m = dot(dir, dir)?.root_recip()?;
    Some((
        vec_scale(ref_dir, &inv_e)?,
        vec_scale(&cross, &inv_e.checked_mul(&inv_m)?)?,
    ))
}

/// **A cylinder's cache frame, correctly rounded** — the unit axis `dir/‖dir‖` and the unit
/// reference direction `e₁/‖e₁‖`, `e₁ = (dir·dir)·ref_dir − (ref_dir·dir)·dir` the part of `ref_dir`
/// perpendicular to the axis, each component the `f64` nearest the true value
/// ([`unit_vector_f64`]). The cache's twin of [`cyl_unit_frame`], which answers only where the
/// norms are rational; this one answers where they are irrational too.
///
/// Projected, not refused: the cache's `ref_dir` is the seam's direction across the axis, and a
/// statement whose `ref_dir` leans along the axis still names that direction. The two vectors are
/// lifted to integers first (a positive common denominator does not move a direction), so a wide
/// statement does not fall out of `Rat` on the way. `None` for a zero axis, a `ref_dir` parallel
/// to it, or a component whose nearest `f64` is not normal ([`unit_vector_f64`]).
#[doc(hidden)]
pub fn cyl_unit_frame_f64(dir: &[Rat; 3], ref_dir: &[Rat; 3]) -> Option<([f64; 3], [f64; 3])> {
    let (m, e1, _) = axis_and_across_ints(dir, ref_dir);
    Some((unit_vector_f64(&m)?, unit_vector_f64(&e1)?))
}

/// **A cylinder's axis and the part of its `ref_dir` across it, as integers** — `m` the axis lifted
/// to integers (a positive common denominator does not move a direction), `e₁ = (m·m)e − (e·m)m`
/// for `e` the `ref_dir` lifted the same way, and `m·m`. The one spelling
/// [`cyl_unit_frame_f64`] and [`rim_tilt_f64`] share.
fn axis_and_across_ints(
    dir: &[Rat; 3],
    ref_dir: &[Rat; 3],
) -> (
    [num_bigint::BigInt; 3],
    [num_bigint::BigInt; 3],
    num_bigint::BigInt,
) {
    use num_bigint::BigInt;
    let ints = |v: &[Rat; 3]| -> [BigInt; 3] {
        let den: BigInt = v.iter().map(|r| BigInt::from(r.denom())).product();
        (*v).map(|r| BigInt::from(r.numer()) * (&den / BigInt::from(r.denom())))
    };
    let (m, e) = (ints(dir), ints(ref_dir));
    let (mm, em) = (dot_ints(&m, &m), dot_ints(&e, &m));
    let e1: [BigInt; 3] = core::array::from_fn(|k| &mm * &e[k] - &em * &m[k]);
    (m, e1, mm)
}

/// `a·b` of two integer vectors.
fn dot_ints(a: &[num_bigint::BigInt; 3], b: &[num_bigint::BigInt; 3]) -> num_bigint::BigInt {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

/// **The tilt a plane gives a cylinder's circle, correctly rounded** — the `[t₀, t₁]` with which
/// the plane's section of the cylinder rises along the unit axis `a` as `t₀ cos θ + t₁ sin θ`, θ
/// turning from the unit `ref_dir` part `u` across the axis toward `w = a × u` (the frame
/// [`cyl_unit_frame_f64`] rounds): `t = −r·(n·u, n·w) / (n·a)` for the normal `n` of the plane
/// `name` names, whose length and sign cancel. With `A` the axis and `U` the `ref_dir`'s part across it, both at any
/// scale, each is a rational times a root: `t₀ = −(n·U)/(n·A)·√(r²·A·A/U·U)` and
/// `t₁ = −(n·(A×U))/(n·A)·√(r²/U·U)`, read as the nearest `f64` of `±√(q²s)` ([`sqrt_f64`]) — so
/// a zero is `+0.0` exactly. `None` where the plane holds the axis direction (`n·A = 0`: no
/// section), or where a component's nearest `f64` is not normal, as every `_f64` realization
/// answers; a zero axis or a `ref_dir` along it is no statement ([`CylinderRat::new`]).
#[doc(hidden)]
pub fn rim_tilt_f64(name: &PlaneName, def: &CylinderRat) -> Option<[f64; 2]> {
    use num_bigint::BigInt;
    use num_traits::{Signed, Zero};
    let [n0, n1, n2, _] = name.coeff_ints();
    let normal = &[n0, n1, n2];
    let dot = dot_ints;
    let (m, u, mm) = axis_and_across_ints(&def.dir(), &def.ref_dir());
    let uu = dot(&u, &u);
    let na = dot(normal, &m);
    if mm.is_zero() || uu.is_zero() || na.is_zero() {
        return None;
    }
    let mxu: [BigInt; 3] = [
        &m[1] * &u[2] - &m[2] * &u[1],
        &m[2] * &u[0] - &m[0] * &u[2],
        &m[0] * &u[1] - &m[1] * &u[0],
    ];
    let r2 = def.r2().0.clone();
    // `−(p/na)·√(r²·k/uu)`, signed: the root of `p²·r²·k / (na²·uu)`.
    let read = |p: BigInt, k: BigInt| -> Option<f64> {
        if p.is_zero() {
            return Some(0.0);
        }
        let negative = p.is_negative() != na.is_negative();
        let sq = num_rational::Ratio::new(&p * &p * k, &na * &na * &uu) * &r2;
        let root = sqrt_f64(&BigRat(sq))?;
        // `−q·√s`: the sign of `q = p/na`, turned.
        Some(if negative { root } else { -root })
    };
    Some([
        read(dot(normal, &u), mm.clone())?,
        read(dot(normal, &mxu), BigInt::from(1))?,
    ])
}

/// **Where a plane meets the line `o + t·m`, as the parameter `t`** — `t = −(n·o + d)/(n·m)` for
/// the plane `n·x + d = 0`. The one exact spelling of a cylinder axis meeting a
/// cap: every exact question of where a plane crosses an axis asks this, and [`axis_plane_meet`]
/// is the point it names. (The `f64` meets that remain are construction fallbacks, where the
/// truth is not stated in the world.)
///
/// `None` when the plane is parallel to the line (`n·m = 0`, no meeting point) or checked `Rat`
/// arithmetic leaves `i128`.
#[doc(hidden)]
pub fn axis_param_of_plane<N: Num>(coeffs: &[N; 4], o: &[N; 3], m: &[N; 3]) -> Option<N> {
    let n = normal(coeffs);
    let nm = dot(n, m)?;
    if nm.is_nought() {
        return None;
    }
    let no_d = dot(n, o)?.checked_add(&coeffs[3])?;
    no_d.negated()?.checked_div(&nm)
}

/// **The point where a plane meets the line `o + t·m`** — `o + t·m` at [`axis_param_of_plane`]'s
/// `t`, exact: a cap's circle centre on a cylinder's axis, and, with `m` the plane's normal, the
/// foot of the perpendicular from `o`. `None` where that `t` is, or where a coordinate leaves
/// `i128`.
#[doc(hidden)]
pub fn axis_plane_meet<N: Num>(coeffs: &[N; 4], o: &[N; 3], m: &[N; 3]) -> Option<[N; 3]> {
    let t = axis_param_of_plane(coeffs, o, m)?;
    vec_add(o, &vec_scale(m, &t)?)
}

/// **The part of `v` perpendicular to the direction `m`** — `v − (v·m / m·m)·m`, exact: a point's
/// radial vector about a cylinder's axis is this of the point less the axis origin, and a reach's
/// radial term peaks along this of the direction asked. `None` for `m = 0` or where a value leaves
/// `i128`. A `v` already across `m` is returned as it is, with no arithmetic past the dot product —
/// the common case of a plane across a cylinder's axis.
#[doc(hidden)]
pub fn off_axis<N: Num>(v: &[N; 3], m: &[N; 3]) -> Option<[N; 3]> {
    let inv = N::int(1).checked_div(&dot(m, m)?)?;
    let vm = dot(v, m)?;
    if vm.is_nought() {
        return Some(v.clone());
    }
    let k = vm.checked_mul(&inv)?;
    vec_sub(v, &vec_scale(m, &k)?)
}

/// **The part of `v` across the direction `m`, scaled by `m·m`** — `(m·m)v − (v·m)m`, exact:
/// [`off_axis`] times `m·m`, with no division. A
/// cylinder's seam direction is this of its `ref_dir` about its axis, and the part of one axis
/// origin's offset across a parallel axis is this too. `0` for `v` along `m` (and for `m = 0`);
/// `None` where a value leaves `i128`.
///
/// For every cylinder the kit builds, `ref_dir` is already across the axis, so the corpus cannot
/// tell this from `(m·m)·ref_dir` — the unit tests are what lock it. A cylinder's constructor asks only
/// `ref_dir × dir ≠ 0`: a slanted `ref_dir` is a representable statement, and this is the step that
/// keeps its seam on the rim.
#[doc(hidden)]
pub fn off_axis_scaled<N: Num>(v: &[N; 3], m: &[N; 3]) -> Option<[N; 3]> {
    let (mm, vm) = (dot(m, m)?, dot(v, m)?);
    vec_sub(&vec_scale(v, &mm)?, &vec_scale(m, &vm)?)
}

/// **How a point's distance from a plane compares with `r`**, the radius stated as its square
/// `r2` — [`Orient::Negative`] inside the slab of half-width `r` about the plane, [`Orient::Zero`]
/// exactly at distance `r`, [`Orient::Positive`] clear of it. Exact and total.
///
/// `sign((n·p + d)² − r²|n|²)`, which is `sign(dist² − r²)` scaled by the positive `|n|²` — no
/// normalization and no square root. Stated in **plane** vocabulary on purpose: the cylinder
/// gate asks it about an axis point (a wall parallel to the axis is the same distance from every
/// point of it), but nothing here is about cylinders.
///
/// **Not homogeneous in `p`** — the `d` term is why — so `p`'s denominator and the radius'
/// ride into the formula instead of dropping out: for `coeffs = C/Dc`, `p = P/Dp`, `r² = R/S`
/// the answer is `sign(S(C₀₋₂·P + C₃·Dp)² − R|C₀₋₂|²Dp²)` (`Dc²` *is* a positive common factor
/// and does cancel). Dropping `Dp` instead — the obvious spelling — states a different
/// proposition, and disagrees with the truth on 1.3% of mixed-denominator inputs (measured).
///
/// **Precondition:** `r2 ≥ 0`; a negative squared radius has no distance to compare with.
#[doc(hidden)]
pub fn point_plane_clearance<N: Num>(coeffs: &[N; 4], p: &[N; 3], r2: &N::Square) -> Orient {
    debug_assert!(
        r2.orient() != Orient::Negative,
        "clearance compares against a non-negative squared radius"
    );
    let ((c, _dc), (pp, dp)) = (N::lift(coeffs), N::lift(p));
    let n = normal(&c);
    let (rn, rd) = N::square_lift(r2);
    let d = whole_dot(n, &pp) + &c[3] * &dp;
    (&rd * (&d * &d) - &rn * whole_dot(n, n) * (&dp * &dp)).orient()
}

/// **Does `p` satisfy these coefficients exactly?** — `n·p + c = 0`, at any width.
///
/// The consumer-side net for [`cylinder_strip_side`]'s on-plane precondition. A plane has two
/// exact descriptions — its coefficients and the triangle its points span — and they need not
/// agree; a face merged into a class by a judgement to the coincidence precision can therefore have
/// vertices that do not satisfy the class root's exact name. Asking here turns that into a fact the caller can
/// refuse on, instead of a `debug_assert` that says nothing in a release build.
///
/// A point whose coordinates the number holds is [`point_side`]'s question; over `Rat`, a
/// [`MeetPoint::Wide`] one is asked in integers.
#[doc(hidden)]
pub fn point_on_plane_exact<N: Num>(coeffs: &[N; 4], p: &N::Point) -> bool {
    if let Some(p) = N::point_nums(p) {
        return point_side(coeffs, &p) == Orient::Zero;
    }
    let ((c, _dc), (pp, dp)) = (N::lift(coeffs), N::point_lift(p));
    // (C₀₋₂·P + C₃·Dp) / (Dc·Dp) — the denominators are positive, so only the numerator decides.
    (whole_dot(normal(&c), &pp) + &c[3] * &dp).is_nought()
}

/// Which side of the **strip** a cylinder cuts out of a plane parallel to its axis a point lies
/// on — see [`cylinder_strip_side`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum StripSide {
    /// Clear of the strip, on the `+(n × m)` side.
    Plus,
    /// Clear of the strip, on the `−(n × m)` side.
    Minus,
    /// Inside the strip, boundary included — the point is within `r` of the axis.
    ///
    /// For a piece with **width** this is "reaches the strip but does not span a boundary":
    /// wholly between the two rulings, or touching one at a single point.
    Inside,
    /// **The piece spans a boundary** — its interior lies strictly on both sides of one ruling.
    ///
    /// A point can never be this (it has no width), so every answer
    /// [`cylinder_strip_side`] and [`cylinder_strip_side_branch`] give is one of the three above,
    /// unchanged. Only [`cylinder_strip_side_margin`] with `rho > 0` produces it.
    Crosses,
}

/// **Where a point on a plane parallel to a cylinder's axis stands relative to the strip the
/// cylinder cuts out of that plane.** Exact and total, at any width.
///
/// A plane with `n · m = 0` meets the solid cylinder in a strip of half-width `h = √(r² − d²)`
/// (empty when the plane clears, `d ≥ r`), running along the axis direction. Decomposing
/// `p − o` into three **mutually orthogonal** parts — along `n` (magnitude `d`), along `m`, and
/// along `e = n × m` — gives `dist(p, axis)² = d² + t²` where `t` is the `e` component. So with
/// `U = (p − o) · e = t·|e|` and `|e| = |n||m|`:
///
/// ```text
/// clear of the strip  ⟺  U² > (r²|n|² − (n·o + c)²) · |m|²
/// ```
///
/// No normalization and **no square root** — `h` never has to be formed.
///
/// **This is one of two axes, not a rule of its own.** What the cylinder occupies in this plane
/// is a *rectangle*: this strip across, and the lateral face's axis-parameter span along
/// ([`point_axis_side`]). Clearing either axis clears the rectangle, so a caller asking whether a
/// face misses the cylinder asks both and stops at the first that separates.
///
/// **`U = 0` answers [`StripSide::Inside`] before the magnitude test.** With a non-empty strip
/// that is the truth (the point sits on the axis' own in-plane line). With an empty one it is
/// merely conservative — and a caller that cares has already passed the plane through
/// [`point_plane_clearance`], which is the cheaper question and the one that decides
/// emptiness. That ordering makes this function total with no precondition to forget.
///
/// **Preconditions:** `r2 ≥ 0` (the radius stated as its square); `n · m = 0` (a plane that is not
/// parallel to the axis cuts a conic, not a strip); and **`p` lies on that plane** — the decomposition takes the perpendicular
/// distance from the *axis*, so an off-plane point would be judged against a distance that is not
/// its own. All three are `debug_assert`ed.
#[doc(hidden)]
pub fn cylinder_strip_side<N: Num>(
    coeffs: &[N; 4],
    p: &N::Point,
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
) -> StripSide {
    // **A door, so the two can never drift.** A point is a disk of radius zero, and at that
    // radius the margin form's answers collapse onto this one exactly: `Crosses` needs a strictly
    // positive width to be possible at all, and the remaining comparison is term-for-term this
    // function's own.
    cylinder_strip_side_margin(coeffs, p, &N::int(0).wide(), o, m, r2)
}

/// The three squared quantities the strip questions compare, in **one common positive scale** —
/// the whole derivation, shared by every door below.
///
/// With `e = n × m` (so `|e|² = |n|²|m|²`, the two being perpendicular):
///
/// ```text
/// U  = (p − o)·e        W² = (r²|n|² − (n·o + c)²)|m|²        ρ'² = ρ²|e|²
/// ```
///
/// A disk of radius `ρ` about `p` sweeps `U ± ρ'`, and the cylinder's two rulings stand at
/// `U = ±W`; every question below is a comparison among those three. The radii arrive **squared**
/// (`r2 = r²`, `rho2 = ρ²`, the form every radius takes in this family), so cleared of
/// denominators the scale is `dp²·d_o²·rd·sd` times the `1/(dc²dm²)` the plane's and direction's
/// own denominators contribute — positive throughout, so only signs survive.
struct StripScale<N: Num> {
    /// `sign(U)` — which side of the axis plane the centre is on.
    u_sign: Orient,
    /// `U²`, `W²` and `ρ'²` in the common scale. `ww` is negative exactly when the plane clears
    /// the cylinder altogether, and then there is no strip.
    uu: W<N>,
    ww: W<N>,
    rr: W<N>,
}

fn strip_scale<N: Num>(
    coeffs: &[N; 4],
    p: &N::Point,
    rho2: &N::Square,
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
) -> StripScale<N> {
    debug_assert!(
        r2.orient() != Orient::Negative,
        "a squared radius is not negative"
    );
    debug_assert!(
        rho2.orient() != Orient::Negative,
        "a squared margin is not negative"
    );
    debug_assert!(
        dot_sign(normal(coeffs), m) == Orient::Zero,
        "the strip only exists on a plane parallel to the axis"
    );
    // `_dc` and `_dm` go unused, and that is the derivation showing: the plane's and the
    // direction's own denominators enter only as positive squares in the common denominator, so
    // they cancel. The point's and the origin's do **not** — the `c` term breaks homogeneity in
    // `p`, the same way it does in `point_plane_clearance`.
    let (c, _dc) = N::lift(coeffs);
    let (oo, d_o) = N::lift(o);
    let (mm, _dm) = N::lift(m);
    let (pp, dp) = N::point_lift(p);
    let ((rn, rd), (sn, sd)) = (N::square_lift(r2), N::square_lift(rho2));
    let n = normal(&c);
    debug_assert!(
        (whole_dot(n, &pp) + &c[3] * &dp).is_nought(),
        "the point must lie on the plane — the decomposition takes its distance from the axis's, \
         so an off-plane point would be measured against a distance that is not its own"
    );
    // e = n × m, and w = (p − o) scaled by dp·d_o — both whole, both carrying their own
    // positive factor, which is why only the sign of the combination below matters.
    let e = whole_cross(n, &mm);
    let w: [W<N>; 3] = core::array::from_fn(|i| &pp[i] * &d_o - &oo[i] * &dp);
    let u = whole_dot(&w, &e);
    // `n·o + c` over the common denominator `dc·d_o`, and the two squared magnitudes.
    let g = whole_dot(n, &oo) + &c[3] * &d_o;
    let (nn, m2) = (whole_dot(n, n), whole_dot(&mm, &mm));
    StripScale {
        u_sign: u.orient(),
        uu: &u * &u * &rd * &sd,
        ww: (&rn * &nn * (&d_o * &d_o) - &g * &g * &rd) * &m2 * (&dp * &dp) * &sd,
        rr: &sn * &nn * &m2 * (&dp * &dp) * (&d_o * &d_o) * &rd,
    }
}

/// **Where a disk of squared radius `rho2` about `p`, lying on the plane, stands relative to the
/// strip.** Exact and total, at any width and any margin.
///
/// The four answers are what a piece with **extent** can say where a point could only say three:
/// clear on the `+` side, clear on the `−` side, reaching the strip without spanning a boundary,
/// or **spanning** one. Consumers fold them differently — the footprint rule treats the last two
/// alike ("did not clear"), while the tangency road needs `Crosses` apart, because a piece that
/// spans the line by itself is exactly the straddle two separate corners would otherwise have to
/// witness between them.
///
/// ```text
/// clear    |U| > W + ρ'        crosses   | |U| − W | < ρ'        else inside
/// ```
///
/// Each is a comparison of a rational against `2√(xy)` for rational `x, y`, so **one sign case
/// and one further squaring** closes it — no radical tower, no new number type. `Crosses` is
/// strict on purpose: a disk touching a ruling at one point spans nothing, which is the same
/// answer a corner sitting on the line gives.
#[doc(hidden)]
pub fn cylinder_strip_side_margin<N: Num>(
    coeffs: &[N; 4],
    p: &N::Point,
    rho2: &N::Square,
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
) -> StripSide {
    cylinder_strip_side_extent(
        coeffs,
        &StripReach {
            lo: (p, rho2),
            hi: None,
        },
        o,
        m,
        r2,
    )
}

/// **A piece's reach across the strip, as its two ends** — each end a point on the plane and the
/// **square** of the margin the doors add to it (`ρ²`, the form every radius takes in this family).
///
/// `hi = None` is the symmetric piece a point or a disk is: one end answers both. An arc's ends
/// differ, and stating them is the only way that shape can ask these questions at all.
#[doc(hidden)]
pub struct StripReach<'a, N: Num = Rat> {
    pub lo: (&'a N::Point, &'a N::Square),
    pub hi: Option<(&'a N::Point, &'a N::Square)>,
}

/// **Where a piece whose extent across the strip is stated by its two *ends* stands** — the
/// general form of [`cylinder_strip_side_margin`], and the only one an **arc** can use.
///
/// An end is a point on the plane and a squared margin: the low end is `U(p_lo) − ρ_lo'`, the high end
/// `U(p_hi) + ρ_hi'`. A point is both ends with no margin, a disk is one point with the same
/// margin twice — those pass `hi = None` — and an arc's two ends differ, because its angular
/// extent reaches further one way than the other.
///
/// **`Plus`/`Minus` are exact for every shape; `Crosses` is claimed only where it is proved.**
/// Spanning a boundary is a *positive* fact the tangency road acts on, so under-reporting it is the
/// safe direction — and for an asymmetric extent this door reports [`StripSide::Inside`] rather
/// than prove it. The symmetric case (`hi = None`) keeps its complete answer. An arc that genuinely
/// spans a ruling is therefore "reached the strip, spanned nothing", which every consumer folds as
/// "did not clear"; the day a caller needs the stronger claim from an arc, the proof is `A < W < B`
/// on the two ends and it goes here.
#[doc(hidden)]
pub fn cylinder_strip_side_extent<N: Num>(
    coeffs: &[N; 4],
    reach: &StripReach<'_, N>,
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
) -> StripSide {
    let (lo, hi) = (reach.lo, reach.hi);
    let side = |o: Orient| match o {
        Orient::Positive => StripSide::Plus,
        Orient::Negative => StripSide::Minus,
        Orient::Zero => StripSide::Inside,
    };
    let s = strip_scale(coeffs, lo.0, lo.1, o, m, r2);
    // The plane clears the cylinder: no strip exists, so nothing can reach it.
    if s.ww.orient() == Orient::Negative {
        return side(s.u_sign);
    }
    let Some(hi) = hi else {
        // Symmetric: one scale answers both boundaries, and `Crosses` with it.
        // `|U| > W + ρ'` — the whole clearance, in the one comparison the scalar family shares.
        if crate::quad::sqrt_exceeds_root_sum(&s.uu, &s.ww, &s.rr) {
            return side(s.u_sign);
        }
        let span = &s.uu + &s.ww - &s.rr;
        if span.orient() == Orient::Negative
            || (&span * &span).order(&(W::int(4) * &s.uu * &s.ww)).is_lt()
        {
            return StripSide::Crosses;
        }
        return StripSide::Inside;
    };
    // Asymmetric: each end answers in its own scale, which is sound because each verdict is a
    // self-contained comparison of that end against `±W`.
    //
    // `U_lo − ρ_lo' > W` is `|U_lo| > W + ρ_lo'` with `U_lo` on the `+` side — the same line,
    // read once per end.
    if s.u_sign == Orient::Positive && crate::quad::sqrt_exceeds_root_sum(&s.uu, &s.ww, &s.rr) {
        return StripSide::Plus;
    }
    let t = strip_scale(coeffs, hi.0, hi.1, o, m, r2);
    if t.ww.orient() == Orient::Negative {
        return side(t.u_sign);
    }
    if t.u_sign == Orient::Negative && crate::quad::sqrt_exceeds_root_sum(&t.uu, &t.ww, &t.rr) {
        return StripSide::Minus;
    }
    StripSide::Inside
}

/// **Which side of the plane at axis parameter `t` a point stands on.** Exact and total, at any
/// width.
///
/// **This is the second separating axis of one rectangle, not a second rule.** A wall parallel
/// to a cylinder's axis meets that cylinder in a rectangle of the wall's own plane: the strip
/// across ([`cylinder_strip_side`], the first axis) and the lateral face's axis-parameter span
/// along (this one). A face misses the rectangle as soon as it clears *either* axis, because a
/// rectangle is the intersection of the two bands — so the two are read together and neither
/// stands as a rule of its own.
///
/// The parameter is written in the **raw** direction's scale — `axis(t) = o + t·m` with `m`
/// unnormalized, the scale `axis_param_of_plane` produces and a lateral face's span is stored in.
/// Re-scaling to a unit axis here would silently mismatch those spans.
///
/// With `s = (p − o)·m / (m·m)` the point's own parameter and `m·m > 0`,
///
/// ```text
/// sign(s − t) = sign((p − o)·m − t·(m·m))
/// ```
///
/// so no division is formed and no square root ever appears. [`Orient::Zero`] is the point sitting
/// exactly on that plane — which the footprint reading treats as *clear*, the uniform-slab theorem
/// speaking of the **open** slab.
///
/// **Precondition:** `m ≠ 0` (`debug_assert`ed) — a zero direction names no axis. Unlike the strip
/// test there is no on-plane precondition: a point's axis parameter is defined wherever it sits.
#[doc(hidden)]
pub fn point_axis_side<N: Num>(p: &N::Point, o: &[N; 3], m: &[N; 3], t: N) -> Orient {
    let ((oo, d_o), (mm, d_m)) = (N::lift(o), N::lift(m));
    let (pp, dp) = N::point_lift(p);
    let (tn, td) = t.ratio();
    let m2 = whole_dot(&mm, &mm);
    debug_assert!(
        !m2.is_nought(),
        "a zero direction names no axis, so no parameter along it"
    );
    // `w = p − o` over the common denominator `dp·d_o`, whole throughout.
    let w: [W<N>; 3] = core::array::from_fn(|i| &pp[i] * &d_o - &oo[i] * &dp);
    // sign((p−o)·m − t·|m|²) with the positive common denominator `dp·d_o·d_m²·td` cleared:
    //   (W·M)·d_m·td  vs  tn·|M|²·dp·d_o
    // Every cleared factor is positive — [`Num::lift`] and [`Num::ratio`] give positive
    // denominators — so the comparison is the sign it claims to be.
    let lhs = whole_dot(&w, &mm) * &d_m * &td;
    let rhs = &tn * &m2 * &dp * &d_o;
    (lhs - rhs).orient()
}

/// **A branch point's coordinates as `(A + B√C) / D`** — whole throughout, `D > 0`, `C ≥ 0`.
///
/// The two footprint predicates below are the same questions [`cylinder_strip_side`] and
/// [`point_axis_side`] ask; only the point's *description* differs. A `Vertex::Pierce` has no
/// coordinates in the number itself — it is `line.base() + s·line.dir()` with `s` quadratic-irrational
/// — so its coordinates carry a `√c`, and every quantity those predicates form from a point is
/// a polynomial in them, hence of the shape `X + Y√C` whose sign the tower already answers.
///
/// **The radicand is made whole here, once.** `√(p/q) = √(p·q)/q`, so `s` is rewritten over a
/// single positive denominator with a **whole** radicand `C = p·q`; every sum downstream then
/// carries one `C` and never has to reconcile two spellings of the same surd.
#[expect(clippy::type_complexity)]
fn lift_branch<N: Num>(
    line: &quad::MeetLine<N>,
    s: &quad::QuadVal<N>,
) -> ([W<N>; 3], [W<N>; 3], W<N>, W<N>) {
    // `s = (Sa + Sb√C) / Ds`, whole and `Ds > 0`: fold the radical's denominator into the
    // part without it (`√(cp/cq) = √(cp·cq)/cq`), then clear both coefficients' denominators.
    let (cp, cq) = s.c().ratio();
    let big_c = &cp * &cq;
    let ((san, sad), (sbn, sbd)) = (s.a().ratio(), s.b().ratio());
    let s_a = &san * &cq * &sbd;
    let s_b = &sbn * &sad;
    let d_s = &cq * &sad * &sbd;
    // `p = base + s·dir` over `db·Ds·dd`, which is positive because every factor is.
    let (bb, db) = N::lift(&line.base());
    let (dd, d_d) = N::lift(&line.dir());
    let den = &db * &d_s * &d_d;
    let a = core::array::from_fn(|i| &bb[i] * &d_s * &d_d + &s_a * &dd[i] * &db);
    let b = core::array::from_fn(|i| &s_b * &dd[i] * &db);
    (a, b, den, big_c)
}

/// **[`cylinder_strip_side`] asked of a branch point** — the same three-way answer, the same
/// expression, and **total** for the same reason: a sign has no width, so the road to it runs in
/// [`Num::Whole`] rather than checked `Rat` (the discipline [`quad::cylinder_radial_side`] states).
///
/// **Preconditions** are that function's, and the on-plane one is the caller's to establish —
/// `quad::plane_side(coeffs, line, s) == Orient::Zero` is the branch spelling of it.
#[doc(hidden)]
pub fn cylinder_strip_side_branch<N: Num>(
    coeffs: &[N; 4],
    line: &quad::MeetLine<N>,
    s: &quad::QuadVal<N>,
    o: &[N; 3],
    m: &[N; 3],
    r2: &N::Square,
) -> StripSide {
    debug_assert!(
        r2.orient() != Orient::Negative,
        "a squared radius is not negative"
    );
    debug_assert!(
        dot_sign(normal(coeffs), m) == Orient::Zero,
        "the strip only exists on a plane parallel to the axis"
    );
    let (c, _dc) = N::lift(coeffs);
    let (oo, d_o) = N::lift(o);
    let (mm, _dm) = N::lift(m);
    let (pa, pb, dp, big_c) = lift_branch(line, s);
    let (rn, rd) = N::square_lift(r2);
    let n = normal(&c);
    // Exactly the other road's `e` and `w`, with `w` a **pair**: the point's part without the
    // radical and its `√C` part travel together through every linear step.
    let e = whole_cross(n, &mm);
    let wa: [W<N>; 3] = core::array::from_fn(|i| &pa[i] * &d_o - &oo[i] * &dp);
    let wb: [W<N>; 3] = core::array::from_fn(|i| &pb[i] * &d_o);
    let (ua, ub) = (whole_dot(&wa, &e), whole_dot(&wb, &e));
    let u_sign = quad::sign1_int(&ua, &ub, &big_c);
    if u_sign == Orient::Zero {
        return StripSide::Inside;
    }
    let g = whole_dot(n, &oo) + &c[3] * &d_o;
    let (nn, m2) = (whole_dot(n, n), whole_dot(&mm, &mm));
    // `U² = (Ua² + Ub²C) + 2·Ua·Ub·√C`, and the right-hand side has no radical — so the difference
    // is one `X + Y√C` and the tower reads its sign. `rd` is the squared radius' denominator.
    let rhs = (&rn * &nn * (&d_o * &d_o) - &g * &g * &rd) * &m2 * (&dp * &dp);
    let x = (&ua * &ua + &ub * &ub * &big_c) * &rd - rhs;
    let y = W::int(2) * &ua * &ub * &rd;
    match quad::sign1_int(&x, &y, &big_c) {
        Orient::Positive if u_sign == Orient::Positive => StripSide::Plus,
        Orient::Positive => StripSide::Minus,
        _ => StripSide::Inside,
    }
}

/// **[`point_axis_side`] asked of a branch point** — same expression, same total contract.
#[doc(hidden)]
pub fn point_axis_side_branch<N: Num>(
    line: &quad::MeetLine<N>,
    s: &quad::QuadVal<N>,
    o: &[N; 3],
    m: &[N; 3],
    t: N,
) -> Orient {
    let ((oo, d_o), (mm, d_m)) = (N::lift(o), N::lift(m));
    let (pa, pb, dp, big_c) = lift_branch(line, s);
    let (tn, td) = t.ratio();
    let m2 = whole_dot(&mm, &mm);
    debug_assert!(
        !m2.is_nought(),
        "a zero direction names no axis, so no parameter along it"
    );
    let wa: [W<N>; 3] = core::array::from_fn(|i| &pa[i] * &d_o - &oo[i] * &dp);
    let wb: [W<N>; 3] = core::array::from_fn(|i| &pb[i] * &d_o);
    let x = whole_dot(&wa, &mm) * &d_m * &td - &tn * &m2 * &dp * &d_o;
    let y = whole_dot(&wb, &mm) * &d_m * &td;
    quad::sign1_int(&x, &y, &big_c)
}

/// **A cylinder's exact statement** — a point on its axis, the axis direction, the seam direction
/// and the **squared** radius, every one exact and written in one kind of number: rationals
/// ([`CylinderRat`]), or numbers that may hold an angle ([`NumDef`]).
///
/// The two directions are kept as given, not normalized (a unit vector is irrational in general).
/// The seam is the line of the surface on the `+ref_dir` side of the axis, where the angle about the
/// axis is zero. The radius is held squared: the squared distance from the axis to a rational point
/// is rational, the radius need not be — [`Cylinder::radius_rat`] gives it exactly when it is rational,
/// [`Cylinder::radius_f64`] as a number.
///
/// Built only by [`Cylinder::new`], which refuses a statement that names no cylinder.
// The component form is the cylinder's analogue of a plane's *points* — a direct lift of the
// caller's vocabulary, never a derived product (the shape refused for plane coefficients). The f64
// cache holds the realized unit frame; this holds what the cylinder *is*. The seam is model
// geometry, not a chart choice: the rational half-angle chart puts its excluded point on it. The
// fields are private so a literal cannot bypass the check.
#[derive(Clone, Debug)]
pub struct Cylinder<N: Num> {
    origin: [N; 3],
    dir: [N; 3],
    ref_dir: [N; 3],
    /// `r²`, not `r`: the square of the distance from the axis to any rational point on the
    /// surface is rational, the radius itself need not be, and no exact predicate ever asks for
    /// the radius unsquared. A radius wanted as a number is a realization ([`Self::radius_f64`]),
    /// or the exact rational when the square has one ([`Self::radius_rat`]). **Wide**, because
    /// the square of a stated `Rat` need not fit `i128` (a 16-digit decimal below `1e-4`) and a
    /// statement is never refused for the width of its square.
    r2: N::Square,
}

/// A cylinder stated in rationals.
pub type CylinderRat = Cylinder<Rat>;

// Rational statements alone are compared with `==`: a rational has one spelling, so there the same
// statement is the same numbers. Over any number, whether two statements are one surface is
// [`Cylinder::same_surface`].
impl PartialEq for Cylinder<Rat> {
    fn eq(&self, o: &Self) -> bool {
        self.origin == o.origin && self.dir == o.dir && self.ref_dir == o.ref_dir && self.r2 == o.r2
    }
}

impl Eq for Cylinder<Rat> {}

impl core::hash::Hash for Cylinder<Rat> {
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        (&self.origin, &self.dir, &self.ref_dir, &self.r2).hash(state);
    }
}

impl<N: Num> Cylinder<N> {
    /// [`Cylinder::new`] over any number — `None` for the same three statements, each decided
    /// exactly: neither the width of the numbers nor an angle in them is a cause.
    // The parallelism test is [`parallel`], which answers at any width, so it cannot decline.
    // Checked `Rat` would answer `None` on overflow — conflating *no cylinder* with *the arithmetic
    // ran out*, and callers read `None` as the first: a statement whose axis carries a small
    // component with a long decimal (denominator ~10²⁰, whose square leaves `i128`) would crash a
    // constructor's `expect`. Measured population: 80% of computed near-axis-aligned directions, 0%
    // of hand-written short decimals.
    #[doc(hidden)]
    pub fn stated_in(origin: [N; 3], dir: [N; 3], ref_dir: [N; 3], r2: N::Square) -> Option<Self> {
        if dir.iter().all(N::is_nought) || r2.orient() != Orient::Positive {
            return None;
        }
        if parallel(&ref_dir, &dir) {
            return None;
        }
        Some(Cylinder {
            origin,
            dir,
            ref_dir,
            r2,
        })
    }

    /// A point on the axis, exact.
    pub fn origin(&self) -> [N; 3] {
        self.origin.clone()
    }

    /// The axis direction, raw (unnormalized), exact. Nonzero by construction.
    pub fn dir(&self) -> [N; 3] {
        self.dir.clone()
    }

    /// The seam reference direction, raw, exact — not parallel to `dir` by construction. The
    /// seam is the lateral line on the `+ref_dir` side of the axis.
    pub fn ref_dir(&self) -> [N; 3] {
        self.ref_dir.clone()
    }

    /// The squared radius, exact. Positive by construction.
    pub fn r2(&self) -> &N::Square {
        &self.r2
    }

    /// The statement in rationals, where every number of it is seen to be one.
    #[doc(hidden)]
    pub fn rational(&self) -> Option<CylinderRat> {
        let v = |x: &[N; 3]| Some([x[0].rat()?, x[1].rat()?, x[2].rat()?]);
        Some(Cylinder {
            origin: v(&self.origin)?,
            dir: v(&self.dir)?,
            ref_dir: v(&self.ref_dir)?,
            r2: N::square_rat(&self.r2)?,
        })
    }

    /// The cylinder's image under `x ↦ −x`.
    #[doc(hidden)]
    pub fn mirrored_x(&self) -> Self {
        let across = |v: &[N; 3]| {
            let x = v[0].negated().expect("a stated coordinate has a negative");
            [x, v[1].clone(), v[2].clone()]
        };
        Cylinder {
            origin: across(&self.origin),
            dir: across(&self.dir),
            ref_dir: across(&self.ref_dir),
            r2: self.r2.clone(),
        }
    }

    /// Whether the two statements give the same numbers — what `==` is over [`Rat`], where a number
    /// has one spelling.
    #[doc(hidden)]
    pub fn same_numbers(&self, other: &Self) -> bool {
        let same = |a: &[N; 3], b: &[N; 3]| a.iter().zip(b).all(|(x, y)| x.same(y));
        same(&self.origin, &other.origin)
            && same(&self.dir, &other.dir)
            && same(&self.ref_dir, &other.ref_dir)
            && self.r2.same(&other.r2)
    }

    /// **Are these two statements one surface?** — one axis line and one squared radius, whatever
    /// else the statements say: where the origin sits on the line, the axis's sign and length,
    /// the seam direction, and how each number is spelled. Exact and total — a pair is one surface
    /// or it is proved not to be, for numbers of any width.
    pub fn same_surface(&self, other: &Self) -> bool {
        one_surface(
            (&self.origin, &self.dir, &self.r2),
            (&other.origin, &other.dir, &other.r2),
        )
    }
}

impl Cylinder<NumDef> {
    /// The cylinder a modeling door stated, with its rational axis in the numbers of the rest.
    #[doc(hidden)]
    pub fn of_def(c: &CylinderDef) -> Cylinder<NumDef> {
        Cylinder {
            origin: c.origin.clone(),
            dir: c.dir.map(NumDef::from),
            ref_dir: c.ref_dir.clone(),
            r2: c.r2.clone(),
        }
    }

    /// The image of this cylinder under a rigid map: its point carried, its two directions turned,
    /// its squared radius kept — still a cylinder, so nothing is asked of it again.
    #[doc(hidden)]
    pub fn carried(&self, map: &Rigid) -> Cylinder<NumDef> {
        Cylinder {
            origin: map.point(&self.origin),
            dir: map.dir(&self.dir),
            ref_dir: map.dir(&self.ref_dir),
            r2: self.r2.clone(),
        }
    }
}

/// [`Cylinder::same_surface`] of two axes (a point and a direction) with their squared radii.
fn one_surface<N: Num>(
    (o_a, m_a, r2_a): (&[N; 3], &[N; 3], &N::Square),
    (o_b, m_b, r2_b): (&[N; 3], &[N; 3], &N::Square),
) -> bool {
    r2_a.same(r2_b) && parallel(m_a, m_b) && quad::on_axis(o_b, o_a, m_a)
}

impl Cylinder<Rat> {
    /// The checked constructor — `None` when the statement means no cylinder, and **only then**:
    /// a zero `dir`, a non-positive squared radius `r2`, or a `ref_dir` with no component
    /// perpendicular to the axis (`ref_dir × dir = 0`, which a zero `ref_dir` satisfies too). The
    /// width of the numbers is never a cause.
    pub fn new(origin: [Rat; 3], dir: [Rat; 3], ref_dir: [Rat; 3], r2: BigRat) -> Option<Self> {
        Cylinder::stated_in(origin, dir, ref_dir, r2)
    }

    /// The radius as an exact rational, when the squared radius has one — true of every radius a
    /// caller stated as a number, and of any arc through rational points whose `|start − centre|²`
    /// is a rational's square. `None` is not a refusal: the cylinder is as well-defined as any
    /// other, its radius merely has no rational spelling.
    pub fn radius_rat(&self) -> Option<Rat> {
        sqrt_rat_big(&self.r2)
    }

    /// The radius realized as an `f64`, correctly rounded — `√r²`'s nearest `f64`, exact or
    /// approached. The cache's number. `None` where that `f64` is not normal (a
    /// radius below `2⁻¹⁰²²` or past `f64::MAX`): no `f64` says it.
    pub fn radius_f64(&self) -> Option<f64> {
        sqrt_f64(&self.r2)
    }
}

/// **A cylinder's statement** — a point on its axis, the axis direction, the seam direction and
/// the **squared** radius. The point, the seam direction and the squared radius are stated
/// numbers ([`NumDef`]): a circle whose centre is `(√2, 1)` is a cylinder like any other, and its
/// statement is neither rounded nor refused for it.
///
/// The axis direction is rational: an axis is a sketch plane's normal, and a plane is stated
/// through rational points.
///
/// The directions are kept as given, not normalized. The seam is the line of the surface on the
/// `+ref_dir` side of the axis, where the angle about the axis is zero. The radius is held
/// squared; [`Self::radius_f64`] gives it as a number.
///
/// **Two equalities.** `==` (and the hash) is the equality of *statements* — the same numbers
/// written the same way ([`NumDef::same_statement`]) — which is what a model keys a surface by:
/// two statements are merged only where they are spelled alike. Whether two statements are one
/// surface is [`Self::same_surface`], which compares values.
///
/// Built only by [`CylinderDef::new`], which refuses a statement that names no cylinder.
// The rational reading ([`CylinderDef::rat`]) is a projection, formed when asked and never stored
// beside the statement: one truth, and nothing to keep in step with it.
#[derive(Clone, Debug)]
pub struct CylinderDef {
    origin: [NumDef; 3],
    dir: [Rat; 3],
    ref_dir: [NumDef; 3],
    r2: NumDef,
}

impl PartialEq for CylinderDef {
    fn eq(&self, o: &CylinderDef) -> bool {
        let same =
            |a: &[NumDef; 3], b: &[NumDef; 3]| a.iter().zip(b).all(|(x, y)| x.same_statement(y));
        self.dir == o.dir
            && same(&self.origin, &o.origin)
            && same(&self.ref_dir, &o.ref_dir)
            && self.r2.same_statement(&o.r2)
    }
}

impl Eq for CylinderDef {}

impl core::hash::Hash for CylinderDef {
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.dir.hash(state);
        for x in self.origin.iter().chain(&self.ref_dir) {
            x.hash_statement(state);
        }
        self.r2.hash_statement(state);
    }
}

impl From<&CylinderRat> for CylinderDef {
    fn from(c: &CylinderRat) -> CylinderDef {
        CylinderDef {
            origin: c.origin.map(NumDef::from),
            dir: c.dir,
            ref_dir: c.ref_dir.map(NumDef::from),
            r2: NumDef::rat(c.r2.clone()),
        }
    }
}

impl From<CylinderRat> for CylinderDef {
    fn from(c: CylinderRat) -> CylinderDef {
        CylinderDef::from(&c)
    }
}

impl CylinderDef {
    /// The checked constructor — `None` when the statement means no cylinder, and **only then**:
    /// a zero `dir`, a non-positive squared radius `r2`, or a `ref_dir` with no component
    /// perpendicular to the axis (`ref_dir × dir = 0`, which a zero `ref_dir` satisfies too). Each
    /// is decided exactly; neither the width of the numbers nor a radical in them is a cause.
    pub fn new(
        origin: [NumDef; 3],
        dir: [Rat; 3],
        ref_dir: [NumDef; 3],
        r2: NumDef,
    ) -> Option<Self> {
        let zero = Rat::from_int(0);
        if dir.iter().all(|c| *c == zero) || r2.sign() != Orient::Positive {
            return None;
        }
        if parallel(&ref_dir, &dir.map(NumDef::from)) {
            return None;
        }
        Some(CylinderDef {
            origin,
            dir,
            ref_dir,
            r2,
        })
    }

    /// A point on the axis.
    pub fn origin(&self) -> &[NumDef; 3] {
        &self.origin
    }

    /// The axis direction, raw (unnormalized), exact. Nonzero by construction.
    pub fn dir(&self) -> [Rat; 3] {
        self.dir
    }

    /// The seam reference direction, raw — not parallel to `dir` by construction. The seam is
    /// the lateral line on the `+ref_dir` side of the axis.
    pub fn ref_dir(&self) -> &[NumDef; 3] {
        &self.ref_dir
    }

    /// The squared radius. Positive by construction.
    pub fn r2(&self) -> &NumDef {
        &self.r2
    }

    /// **The statement in rationals, where it is written in them** — every number a rational
    /// leaf, and the point and the seam direction ones [`Rat`] holds.
    ///
    /// The two causes are asked in [`Carry`]'s order: whether the statement is rational at all
    /// (`Irrational` — some number is written with a radical, a polynomial's root or an angle's
    /// cosine, even one whose value is rational), then whether `Rat` holds it (`Width`). So such a
    /// statement is never named for a width.
    #[doc(hidden)]
    pub fn rat(&self) -> Result<CylinderRat, Carry> {
        fn leaves(v: &[NumDef; 3]) -> Option<[&BigRat; 3]> {
            Some([v[0].as_rat()?, v[1].as_rat()?, v[2].as_rat()?])
        }
        fn narrow(v: [&BigRat; 3]) -> Option<[Rat; 3]> {
            Some([v[0].narrow()?, v[1].narrow()?, v[2].narrow()?])
        }
        let stated = leaves(&self.origin)
            .zip(leaves(&self.ref_dir))
            .zip(self.r2.as_rat());
        let ((origin, ref_dir), r2) = stated.ok_or(Carry::Irrational)?;
        Ok(CylinderRat {
            origin: narrow(origin).ok_or(Carry::Width)?,
            dir: self.dir,
            ref_dir: narrow(ref_dir).ok_or(Carry::Width)?,
            r2: r2.clone(),
        })
    }

    /// **Are these two statements one surface?** — one axis line and one squared radius, whatever
    /// else the statements say: where the origin sits on the line, the axis's sign and length,
    /// the seam direction, and how each number is spelled. Exact and total.
    pub fn same_surface(&self, other: &CylinderDef) -> bool {
        let [m_a, m_b] = [self, other].map(|c| c.dir.map(NumDef::from));
        one_surface(
            (&self.origin, &m_a, &self.r2),
            (&other.origin, &m_b, &other.r2),
        )
    }

    /// The radius realized as an `f64`, correctly rounded — `√r²`'s nearest `f64`. The cache's
    /// number. `None` where that `f64` is not normal (a radius below `2⁻¹⁰²²` or past
    /// `f64::MAX`): no `f64` says it.
    pub fn radius_f64(&self) -> Option<f64> {
        match self.r2.as_rat() {
            Some(r2) => sqrt_f64(r2),
            None => self.r2.sqrt()?.nearest_f64(),
        }
    }
}

#[cfg(test)]
#[path = "tests/cylinder.rs"]
mod tests;
