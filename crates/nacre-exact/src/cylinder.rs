use super::*;
/// **A cylinder's rational unit cross-section frame** — `û₁ = ref_dir/‖ref_dir‖`,
/// `û₂ = (dir × ref_dir)/(‖dir‖‖ref_dir‖)`, both exact rationals ⊥ the axis and to each other.
///
/// `None` — and the three causes are told apart on purpose:
/// * `ref_dir` is **parallel to the axis** (a zero vector included — [`parallel_rat`] says so):
///   the statement pins no cross-section at all;
/// * `ref_dir` is **not perpendicular** to the axis ([`dot_sign_rat`], exact and total). The
///   general recipe would project it, and that is deliberately **not** done here: a caller who
///   needs the frame of a `CylinderRat` gets a frame whose `û·dir = 0` is a *fact*, not a
///   derivation, because everything downstream (`quad::cylinder_radial_side` reduces to
///   `‖dir‖²·r²·(û·û − 1)`) is sound only when that holds exactly.
/// * a norm is **irrational**, or the arithmetic left `i128` ([`inv_sqrt_rat`]).
///
/// Every cylinder the modelling road states satisfies the first two by construction — a sketch
/// frame is checked orthonormal exactly, and `ref_dir` is either its `x̂` or a rim chord divided
/// by its own radius — so `None` there means the third cause alone.
#[doc(hidden)]
pub fn cyl_unit_frame(dir: &[Rat; 3], ref_dir: &[Rat; 3]) -> Option<([Rat; 3], [Rat; 3])> {
    if parallel_rat(ref_dir, dir) || dot_sign_rat(ref_dir, dir) != Orient::Zero {
        return None;
    }
    let cross = cross3_rat(dir, ref_dir)?;
    let inv_e = inv_sqrt_rat(dot_rat(ref_dir, ref_dir)?)?;
    let inv_m = inv_sqrt_rat(dot_rat(dir, dir)?)?;
    Some((
        vec_scale_rat(ref_dir, inv_e)?,
        vec_scale_rat(&cross, inv_e.checked_mul(inv_m)?)?,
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
/// the plane `n·x + d = 0`, in checked `Rat`. The one exact spelling of a cylinder axis meeting a
/// cap: every exact question of where a plane crosses an axis asks this, and [`axis_plane_meet`]
/// is the point it names. (The `f64` meets that remain are construction fallbacks, where the
/// truth is not stated in the world.)
///
/// `None` when the plane is parallel to the line (`n·m = 0`, no meeting point) or the arithmetic
/// leaves `i128`.
#[doc(hidden)]
pub fn axis_param_of_plane(coeffs: &[Rat; 4], o: &[Rat; 3], m: &[Rat; 3]) -> Option<Rat> {
    let n = [coeffs[0], coeffs[1], coeffs[2]];
    let nm = dot_rat(&n, m)?;
    if nm == Rat::from_int(0) {
        return None;
    }
    let no_d = dot_rat(&n, o)?.checked_add(coeffs[3])?;
    Rat::from_int(0)
        .checked_sub(no_d)?
        .checked_mul(Rat::new(nm.denom(), nm.numer())?)
}

/// **The point where a plane meets the line `o + t·m`** — `o + t·m` at [`axis_param_of_plane`]'s
/// `t`, exact: a cap's circle centre on a cylinder's axis, and, with `m` the plane's normal, the
/// foot of the perpendicular from `o`. `None` where that `t` is, or where a coordinate leaves
/// `i128`.
#[doc(hidden)]
pub fn axis_plane_meet(coeffs: &[Rat; 4], o: &[Rat; 3], m: &[Rat; 3]) -> Option<[Rat; 3]> {
    let t = axis_param_of_plane(coeffs, o, m)?;
    vec_add_rat(o, &vec_scale_rat(m, t)?)
}

/// **The part of `v` perpendicular to the direction `m`** — `v − (v·m / m·m)·m`, exact: a point's
/// radial vector about a cylinder's axis is this of the point less the axis origin, and a reach's
/// radial term peaks along this of the direction asked. `None` for `m = 0` or where a value leaves
/// `i128`. A `v` already across `m` is returned as it is, with no arithmetic past the dot product —
/// the common case of a plane across a cylinder's axis.
#[doc(hidden)]
pub fn off_axis_rat(v: &[Rat; 3], m: &[Rat; 3]) -> Option<[Rat; 3]> {
    let mm = dot_rat(m, m)?;
    let inv = Rat::new(mm.denom(), mm.numer())?;
    let vm = dot_rat(v, m)?;
    if vm == Rat::from_int(0) {
        return Some(*v);
    }
    let k = vm.checked_mul(inv)?;
    vec_sub_rat(v, &vec_scale_rat(m, k)?)
}

/// **The part of `v` across the direction `m`, scaled by `m·m`** — `(m·m)v − (v·m)m`, exact:
/// [`off_axis_rat`] times `m·m`, with no division, so it is rational wherever the inputs are. A
/// cylinder's seam direction is this of its `ref_dir` about its axis, and the part of one axis
/// origin's offset across a parallel axis is this too. `0` for `v` along `m` (and for `m = 0`);
/// `None` where a value leaves `i128`.
///
/// For every cylinder the kit builds, `ref_dir` is already across the axis, so the corpus cannot
/// tell this from `(m·m)·ref_dir` — the unit tests are what lock it. `CylinderRat::new` asks only
/// `ref_dir × dir ≠ 0`: a slanted `ref_dir` is a representable statement, and this is the step that
/// keeps its seam on the rim.
#[doc(hidden)]
pub fn off_axis_scaled_rat(v: &[Rat; 3], m: &[Rat; 3]) -> Option<[Rat; 3]> {
    let (mm, vm) = (dot_rat(m, m)?, dot_rat(v, m)?);
    vec_sub_rat(&vec_scale_rat(v, mm)?, &vec_scale_rat(m, vm)?)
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
pub fn point_plane_clearance_rat(coeffs: &[Rat; 4], p: &[Rat; 3], r2: &BigRat) -> Orient {
    use num_bigint::BigInt;
    debug_assert!(
        !r2.is_negative(),
        "clearance compares against a non-negative squared radius"
    );
    let (c, _dc) = lift(coeffs);
    let (pp, dp) = lift(p);
    let (rn, rd): (BigInt, BigInt) = (r2.numer().clone(), r2.denom().clone());
    let dot: BigInt = (0..3).map(|i| &c[i] * &pp[i]).sum::<BigInt>() + &c[3] * &dp;
    let nn: BigInt = (0..3).map(|i| &c[i] * &c[i]).sum();
    big_orient(&(&rd * (&dot * &dot) - &rn * nn * (&dp * &dp)))
}

/// **Does `p` satisfy these coefficients exactly?** — `n·p + c = 0`, at any width.
///
/// The consumer-side net for [`cylinder_strip_side`]'s on-plane precondition. A plane has two
/// exact descriptions — its coefficients and the triangle its points span — and they need not
/// agree; a face merged into a class by *rounded* coefficients can therefore have vertices that
/// do not satisfy the class root's exact name. Asking here turns that into a fact the caller can
/// refuse on, instead of a `debug_assert` that says nothing in a release build.
///
/// A `Narrow` point is [`plane_side_rat`]'s question; a `Wide` one is asked in integers.
#[doc(hidden)]
pub fn point_on_plane_exact(coeffs: &[Rat; 4], p: &MeetPoint) -> bool {
    use num_bigint::BigInt;
    if let MeetPoint::Narrow(p) = p {
        return plane_side_rat(coeffs, p) == Orient::Zero;
    }
    let (c, _dc) = lift(coeffs);
    let (pp, dp) = p.lift();
    // (C₀₋₂·P + C₃·Dp) / (Dc·Dp) — the denominators are positive, so only the numerator decides.
    (0..3).map(|i| &c[i] * &pp[i]).sum::<BigInt>() + &c[3] * &dp == BigInt::from(0)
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
/// [`point_plane_clearance_rat`], which is the cheaper question and the one that decides
/// emptiness. That ordering makes this function total with no precondition to forget.
///
/// **Preconditions:** `r2 ≥ 0` (the radius stated as its square); `n · m = 0` (a plane that is not
/// parallel to the axis cuts a conic, not a strip); and **`p` lies on that plane** — the decomposition takes the perpendicular
/// distance from the *axis*, so an off-plane point would be judged against a distance that is not
/// its own. All three are `debug_assert`ed.
#[doc(hidden)]
pub fn cylinder_strip_side(
    coeffs: &[Rat; 4],
    p: &MeetPoint,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
) -> StripSide {
    // **A door, so the two can never drift.** A point is a disk of radius zero, and at that
    // radius the margin form's answers collapse onto this one exactly: `Crosses` needs a strictly
    // positive width to be possible at all, and the remaining comparison is term-for-term this
    // function's own.
    cylinder_strip_side_margin(coeffs, p, &BigRat::zero(), o, m, r2)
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
struct StripScale {
    /// `sign(U)` — which side of the axis plane the centre is on.
    u_sign: Orient,
    /// `U²`, `W²` and `ρ'²` in the common scale. `ww` is negative exactly when the plane clears
    /// the cylinder altogether, and then there is no strip.
    uu: num_bigint::BigInt,
    ww: num_bigint::BigInt,
    rr: num_bigint::BigInt,
}

fn strip_scale(
    coeffs: &[Rat; 4],
    p: &MeetPoint,
    rho2: &BigRat,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
) -> StripScale {
    use num_bigint::BigInt;
    debug_assert!(!r2.is_negative(), "a squared radius is not negative");
    debug_assert!(!rho2.is_negative(), "a squared margin is not negative");
    debug_assert!(
        dot_sign_rat(&[coeffs[0], coeffs[1], coeffs[2]], m) == Orient::Zero,
        "the strip only exists on a plane parallel to the axis"
    );
    // `_dc` and `_dm` go unused, and that is the derivation showing: the plane's and the
    // direction's own denominators enter only as positive squares in the common denominator, so
    // they cancel. The point's and the origin's do **not** — the `c` term breaks homogeneity in
    // `p`, the same way it does in `point_plane_clearance_rat`.
    let (c, _dc) = lift(coeffs);
    let (oo, d_o) = lift(o);
    let (mm, _dm) = lift(m);
    let (pp, dp) = p.lift();
    let (rn, rd): (BigInt, BigInt) = (r2.numer().clone(), r2.denom().clone());
    let (sn, sd): (BigInt, BigInt) = (rho2.numer().clone(), rho2.denom().clone());
    let n = [c[0].clone(), c[1].clone(), c[2].clone()];
    let dot = |x: &[BigInt; 3], y: &[BigInt; 3]| -> BigInt {
        (0..3).map(|i| &x[i] * &y[i]).sum::<BigInt>()
    };
    debug_assert!(
        (0..3).map(|i| &n[i] * &pp[i]).sum::<BigInt>() + &c[3] * &dp == BigInt::from(0),
        "the point must lie on the plane — the decomposition takes its distance from the axis's, \
         so an off-plane point would be measured against a distance that is not its own"
    );
    // e = n × m, and w = (p − o) scaled by dp·d_o — both integer, both carrying their own
    // positive factor, which is why only the sign of the combination below matters.
    let e: [BigInt; 3] = core::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &n[j] * &mm[k] - &n[k] * &mm[j]
    });
    let w: [BigInt; 3] = core::array::from_fn(|i| &pp[i] * &d_o - &oo[i] * &dp);
    let u = dot(&w, &e);
    // `n·o + c` over the common denominator `dc·d_o`, and the two squared magnitudes.
    let g = dot(&n, &oo) + &c[3] * &d_o;
    let nn = dot(&n, &n);
    let m2 = dot(&mm, &mm);
    StripScale {
        u_sign: big_orient(&u),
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
pub fn cylinder_strip_side_margin(
    coeffs: &[Rat; 4],
    p: &MeetPoint,
    rho2: &BigRat,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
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
pub struct StripReach<'a> {
    pub lo: (&'a MeetPoint, &'a BigRat),
    pub hi: Option<(&'a MeetPoint, &'a BigRat)>,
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
pub fn cylinder_strip_side_extent(
    coeffs: &[Rat; 4],
    reach: &StripReach<'_>,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
) -> StripSide {
    use num_bigint::BigInt;
    let (lo, hi) = (reach.lo, reach.hi);
    let side = |o: Orient| match o {
        Orient::Positive => StripSide::Plus,
        Orient::Negative => StripSide::Minus,
        Orient::Zero => StripSide::Inside,
    };
    let s = strip_scale(coeffs, lo.0, lo.1, o, m, r2);
    // The plane clears the cylinder: no strip exists, so nothing can reach it.
    if s.ww.sign() == num_bigint::Sign::Minus {
        return side(s.u_sign);
    }
    let Some(hi) = hi else {
        // Symmetric: one scale answers both boundaries, and `Crosses` with it.
        // `|U| > W + ρ'` — the whole clearance, in the one comparison the scalar family shares.
        if crate::quad::sqrt_exceeds_root_sum(&s.uu, &s.ww, &s.rr) {
            return side(s.u_sign);
        }
        let four = BigInt::from(4);
        let span = &s.uu + &s.ww - &s.rr;
        if span.sign() == num_bigint::Sign::Minus || &span * &span < &four * &s.uu * &s.ww {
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
    if t.ww.sign() == num_bigint::Sign::Minus {
        return side(t.u_sign);
    }
    if t.u_sign == Orient::Negative && crate::quad::sqrt_exceeds_root_sum(&t.uu, &t.ww, &t.rr) {
        return StripSide::Minus;
    }
    StripSide::Inside
}

/// **Does that disk reach *one named* ruling?** — `side` names the ruling in **this** family's
/// vocabulary: the sign of `(p − o)·(n × m)`, the same one [`StripSide::Plus`] is written about.
///
/// **[`crate::quad::ruling_side_signed`]'s sign is the opposite one** — it measures against
/// `m × n` — so a caller holding that sign must negate before asking here. Stated
/// rather than absorbed: a predicate that silently accepted either convention would answer about
/// the wrong ruling for whichever caller it was not written for.
///
/// The strip form above answers about **both** boundaries at once, which is what a face-clearance
/// question wants. A caller holding the class's actual edges may carry only one of the two
/// rulings, and asking about the strip would then count a circle that reaches the ruling **not
/// present**. Same derivation, one boundary: `|σW − U| ≤ ρ'`, closed (a touch counts).
#[doc(hidden)]
pub fn cylinder_ruling_reached(
    coeffs: &[Rat; 4],
    p: &MeetPoint,
    rho2: &BigRat,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
    side: i8,
) -> bool {
    cylinder_ruling_reached_extent(
        coeffs,
        &StripReach {
            lo: (p, rho2),
            hi: None,
        },
        o,
        m,
        r2,
        side,
        true,
    )
}

/// **Does a piece whose reach across the strip is stated by its two *ends* touch the named
/// ruling?** — the general form of [`cylinder_ruling_reached`], and the only one an **arc** can use.
///
/// The piece occupies `[U_lo − ρ_lo', U_hi + ρ_hi']` across the strip; the ruling sits at `σW`. It
/// is touched unless the whole reach lies on one side, which is two comparisons of the same shape
/// — each a signed sum of three roots, and each falling to [`quad::sqrt_root_sum_cmp`] once the
/// signs of `U` and `σ` say which term goes where.
///
/// `hi = None` is the symmetric piece (a point, a disk); then one scale answers both ends.
///
/// **`touch_counts` names the boundary rather than assuming one**. [`cylinder_ruling_reached`] is
/// closed — a piece touching the ruling at one point has *reached* it — and that is the right
/// reading for a clearance. The arrangement's net wants the other one: what it cannot mint is a
/// **crossing**, and a touch it leaves to the rule that refuses two cylinders' side faces meeting.
/// Two propositions, one door, and the caller says which.
#[doc(hidden)]
pub fn cylinder_ruling_reached_extent(
    coeffs: &[Rat; 4],
    reach: &StripReach<'_>,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
    side: i8,
    touch_counts: bool,
) -> bool {
    use num_bigint::Sign;
    let (lo, hi) = (reach.lo, reach.hi);
    let s_lo = strip_scale(coeffs, lo.0, lo.1, o, m, r2);
    if s_lo.ww.sign() == Sign::Minus {
        return false; // the plane clears the cylinder — it has no ruling here at all
    }
    let sigma = side.signum();
    // `U_lo − √rr > σ√ww`: the whole reach starts above the ruling. When a touch does **not**
    // count, "starts above" includes starting exactly on it, so the comparison relaxes.
    if strip_end_beyond(&s_lo, s_lo.u_sign, sigma, touch_counts) {
        return false;
    }
    let s_hi = match hi {
        None => s_lo,
        Some(h) => {
            let t = strip_scale(coeffs, h.0, h.1, o, m, r2);
            if t.ww.sign() == Sign::Minus {
                return false;
            }
            t
        }
    };
    // `U_hi + √rr < σ√ww` is the same question with `U` and `σ` both negated.
    !strip_end_beyond(&s_hi, -s_hi.u_sign, -sigma, touch_counts)
}

/// Is `su·√uu − √rr > σ·√ww` (or `≥`, when `strict` is false)? — one end of a reach against the
/// named ruling, with the signs of `U` and `σ` deciding which side of the identity each root
/// belongs on, and the boundary named rather than assumed.
fn strip_end_beyond(s: &StripScale, su: Orient, sigma: i8, strict: bool) -> bool {
    use crate::quad::sqrt_root_sum_cmp as cmp;
    use num_bigint::Sign;
    let nil = |x: &num_bigint::BigInt| x.sign() == Sign::NoSign;
    let ord = |a: &num_bigint::BigInt, b: &num_bigint::BigInt| if strict { a > b } else { a >= b };
    match (su, sigma) {
        // `√uu ? √rr + √ww`
        (Orient::Positive, 1) => cmp(&s.uu, &s.rr, &s.ww, strict),
        // `√uu ? √rr`
        (Orient::Positive, 0) => ord(&s.uu, &s.rr),
        // `√uu + √ww ? √rr`, i.e. not `√rr ?̄ √uu + √ww` with the boundary flipped
        (Orient::Positive, _) => !cmp(&s.rr, &s.uu, &s.ww, !strict),
        // `√ww ? √rr`
        (Orient::Zero, -1) => ord(&s.ww, &s.rr),
        // `0 ? √rr`, and `0 ? √rr + √ww` — only an equality can hold, and only when not strict.
        (Orient::Zero, 0) => !strict && nil(&s.rr),
        (Orient::Zero, _) => !strict && nil(&s.rr) && nil(&s.ww),
        // `√ww ? √uu + √rr`
        (Orient::Negative, -1) => cmp(&s.ww, &s.uu, &s.rr, strict),
        // `−√uu ? √rr (+ √ww)` — likewise, only as an equality of zeros.
        (Orient::Negative, 0) => !strict && nil(&s.uu) && nil(&s.rr),
        (Orient::Negative, _) => !strict && nil(&s.uu) && nil(&s.rr) && nil(&s.ww),
    }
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
pub fn point_axis_side(p: &MeetPoint, o: &[Rat; 3], m: &[Rat; 3], t: Rat) -> Orient {
    use num_bigint::BigInt;
    let (oo, d_o) = lift(o);
    let (mm, d_m) = lift(m);
    let (pp, dp) = p.lift();
    let (tn, td) = (BigInt::from(t.numer()), BigInt::from(t.denom()));
    let dot = |x: &[BigInt; 3], y: &[BigInt; 3]| -> BigInt {
        (0..3).map(|i| &x[i] * &y[i]).sum::<BigInt>()
    };
    let m2 = dot(&mm, &mm);
    debug_assert!(
        m2 != BigInt::from(0),
        "a zero direction names no axis, so no parameter along it"
    );
    // `w = p − o` over the common denominator `dp·d_o`, integer throughout.
    let w: [BigInt; 3] = core::array::from_fn(|i| &pp[i] * &d_o - &oo[i] * &dp);
    // sign((p−o)·m − t·|m|²) with the positive common denominator `dp·d_o·d_m²·td` cleared:
    //   (W·M)·d_m·td  vs  tn·|M|²·dp·d_o
    // Every cleared factor is positive — `lift` builds denominators from an lcm of
    // `Rat` denominators, and `Rat` keeps its sign in the numerator — so the comparison is the
    // sign it claims to be.
    let lhs = dot(&w, &mm) * &d_m * &td;
    let rhs = &tn * &m2 * &dp * &d_o;
    big_orient(&(lhs - rhs))
}

/// **A branch point's coordinates as `(A + B√C) / D`** — integer throughout, `D > 0`, `C ≥ 0`.
///
/// The two footprint predicates below are the same questions [`cylinder_strip_side`] and
/// [`point_axis_side`] ask; only the point's *description* differs. A `Vertex::Pierce` has no
/// rational coordinates at all — it is `line.base() + s·line.dir()` with `s` quadratic-irrational
/// — so its coordinates live in `ℚ(√c)`, and every quantity those predicates form from a point is
/// a polynomial in them, hence of the shape `X + Y√C` whose sign the tower already answers.
///
/// **The radicand is integerised here, once.** `√(p/q) = √(p·q)/q`, so `s` is rewritten over a
/// single positive denominator with an **integer** radicand `C = p·q`; every sum downstream then
/// carries one `C` and never has to reconcile two spellings of the same surd.
fn lift_branch(
    line: &quad::MeetLine,
    s: &quad::QuadVal,
) -> (
    [num_bigint::BigInt; 3],
    [num_bigint::BigInt; 3],
    num_bigint::BigInt,
    num_bigint::BigInt,
) {
    use num_bigint::BigInt;
    // `s = (Sa + Sb√C) / Ds`, integer and `Ds > 0`: fold the radical's denominator into the
    // rational part (`√(cp/cq) = √(cp·cq)/cq`), then clear both coefficients' denominators.
    let (cp, cq) = (BigInt::from(s.c().numer()), BigInt::from(s.c().denom()));
    let big_c = &cp * &cq;
    let (san, sad) = (BigInt::from(s.a().numer()), BigInt::from(s.a().denom()));
    let (sbn, sbd) = (BigInt::from(s.b().numer()), BigInt::from(s.b().denom()));
    let s_a = &san * &cq * &sbd;
    let s_b = &sbn * &sad;
    let d_s = &cq * &sad * &sbd;
    // `p = base + s·dir` over `db·Ds·dd`, which is positive because every factor is.
    let (bb, db) = lift(&line.base());
    let (dd, d_d) = lift(&line.dir());
    let den = &db * &d_s * &d_d;
    let a: [BigInt; 3] = core::array::from_fn(|i| &bb[i] * &d_s * &d_d + &s_a * &dd[i] * &db);
    let b: [BigInt; 3] = core::array::from_fn(|i| &s_b * &dd[i] * &db);
    (a, b, den, big_c)
}

/// **[`cylinder_strip_side`] asked of a branch point** — the same three-way answer, the same
/// expression, and **total** for the same reason: a sign has no width, so the road to it runs in
/// `BigInt` rather than checked `Rat` (the discipline [`quad::cylinder_radial_side`] states).
///
/// **Preconditions** are that function's, and the on-plane one is the caller's to establish —
/// `quad::plane_side(coeffs, line, s) == Orient::Zero` is the branch spelling of it.
#[doc(hidden)]
pub fn cylinder_strip_side_branch(
    coeffs: &[Rat; 4],
    line: &quad::MeetLine,
    s: &quad::QuadVal,
    o: &[Rat; 3],
    m: &[Rat; 3],
    r2: &BigRat,
) -> StripSide {
    use num_bigint::BigInt;
    debug_assert!(!r2.is_negative(), "a squared radius is not negative");
    debug_assert!(
        dot_sign_rat(&[coeffs[0], coeffs[1], coeffs[2]], m) == Orient::Zero,
        "the strip only exists on a plane parallel to the axis"
    );
    let (c, _dc) = lift(coeffs);
    let (oo, d_o) = lift(o);
    let (mm, _dm) = lift(m);
    let (pa, pb, dp, big_c) = lift_branch(line, s);
    let (rn, rd): (BigInt, BigInt) = (r2.numer().clone(), r2.denom().clone());
    let n = [c[0].clone(), c[1].clone(), c[2].clone()];
    let dot = |x: &[BigInt; 3], y: &[BigInt; 3]| -> BigInt {
        (0..3).map(|i| &x[i] * &y[i]).sum::<BigInt>()
    };
    // Exactly the rational road's `e` and `w`, with `w` a **pair**: the point's rational part
    // and its `√C` part travel together through every linear step.
    let e: [BigInt; 3] = core::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &n[j] * &mm[k] - &n[k] * &mm[j]
    });
    let wa: [BigInt; 3] = core::array::from_fn(|i| &pa[i] * &d_o - &oo[i] * &dp);
    let wb: [BigInt; 3] = core::array::from_fn(|i| &pb[i] * &d_o);
    let (ua, ub) = (dot(&wa, &e), dot(&wb, &e));
    let u_sign = quad::sign1_int(&ua, &ub, &big_c);
    if u_sign == Orient::Zero {
        return StripSide::Inside;
    }
    let g = dot(&n, &oo) + &c[3] * &d_o;
    let nn = dot(&n, &n);
    let m2 = dot(&mm, &mm);
    // `U² = (Ua² + Ub²C) + 2·Ua·Ub·√C`, and the right-hand side is rational — so the difference
    // is one `X + Y√C` and the tower reads its sign. `rd` is the squared radius' denominator.
    let rhs = (&rn * &nn * (&d_o * &d_o) - &g * &g * &rd) * &m2 * (&dp * &dp);
    let x = (&ua * &ua + &ub * &ub * &big_c) * &rd - rhs;
    let y = BigInt::from(2) * &ua * &ub * &rd;
    match quad::sign1_int(&x, &y, &big_c) {
        Orient::Positive if u_sign == Orient::Positive => StripSide::Plus,
        Orient::Positive => StripSide::Minus,
        _ => StripSide::Inside,
    }
}

/// **[`point_axis_side`] asked of a branch point** — same expression, same total contract.
#[doc(hidden)]
pub fn point_axis_side_branch(
    line: &quad::MeetLine,
    s: &quad::QuadVal,
    o: &[Rat; 3],
    m: &[Rat; 3],
    t: Rat,
) -> Orient {
    use num_bigint::BigInt;
    let (oo, d_o) = lift(o);
    let (mm, d_m) = lift(m);
    let (pa, pb, dp, big_c) = lift_branch(line, s);
    let (tn, td) = (BigInt::from(t.numer()), BigInt::from(t.denom()));
    let dot = |x: &[BigInt; 3], y: &[BigInt; 3]| -> BigInt {
        (0..3).map(|i| &x[i] * &y[i]).sum::<BigInt>()
    };
    let m2 = dot(&mm, &mm);
    debug_assert!(
        m2 != BigInt::from(0),
        "a zero direction names no axis, so no parameter along it"
    );
    let wa: [BigInt; 3] = core::array::from_fn(|i| &pa[i] * &d_o - &oo[i] * &dp);
    let wb: [BigInt; 3] = core::array::from_fn(|i| &pb[i] * &d_o);
    let x = dot(&wa, &mm) * &d_m * &td - &tn * &m2 * &dp * &d_o;
    let y = dot(&wb, &mm) * &d_m * &td;
    quad::sign1_int(&x, &y, &big_c)
}

/// **A cylinder's exact statement** — a point on its axis, the axis direction, the seam direction
/// and the **squared** radius, all exact rationals.
///
/// The two directions are kept as given, not normalized (a unit vector is irrational in general).
/// The seam is the line of the surface on the `+ref_dir` side of the axis, where the angle about the
/// axis is zero. The radius is held squared: the squared distance from the axis to a rational point
/// is rational, the radius need not be — [`Self::radius_rat`] gives it exactly when it is rational,
/// [`Self::radius_f64`] as a number.
///
/// Built only by [`CylinderRat::new`], which refuses a statement that names no cylinder.
// The component form is the cylinder's analogue of a plane's *points* — a direct lift of the
// caller's vocabulary, never a derived product (the shape refused for plane coefficients). The f64
// cache holds the realized unit frame; this holds what the cylinder *is*. The seam is model
// geometry, not a chart choice: the rational half-angle chart puts its excluded point on it. The
// fields are private so a literal cannot bypass the check.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct CylinderRat {
    origin: [Rat; 3],
    dir: [Rat; 3],
    ref_dir: [Rat; 3],
    /// `r²`, not `r`: the square of the distance from the axis to any rational point on the
    /// surface is rational, the radius itself need not be, and no exact predicate ever asks for
    /// the radius unsquared. A radius wanted as a number is a realization ([`Self::radius_f64`]),
    /// or the exact rational when the square has one ([`Self::radius_rat`]). **Wide**, because
    /// the square of a stated `Rat` need not fit `i128` (a 16-digit decimal below `1e-4`) and a
    /// statement is never refused for the width of its square.
    r2: BigRat,
}

impl CylinderRat {
    /// The checked constructor — `None` when the statement means no cylinder, and **only then**:
    /// a zero `dir`, a non-positive squared radius `r2`, or a `ref_dir` with no component
    /// perpendicular to the axis (`ref_dir × dir = 0`, which a zero `ref_dir` satisfies too). The
    /// width of the numbers is never a cause.
    // The parallelism test runs in `parallel_rat`, which clears denominators and answers in
    // integers, so it cannot decline. Checked `Rat` would answer `None` on overflow — conflating
    // *no cylinder* with *the arithmetic ran out*, and callers read `None` as the first: a statement
    // whose axis carries a small component with a long decimal (denominator ~10²⁰, whose square
    // leaves `i128`) would crash a constructor's `expect`. Measured population: 80% of computed
    // near-axis-aligned directions, 0% of hand-written short decimals.
    pub fn new(origin: [Rat; 3], dir: [Rat; 3], ref_dir: [Rat; 3], r2: BigRat) -> Option<Self> {
        let zero = Rat::from_int(0);
        if dir.iter().all(|c| *c == zero) || !r2.is_positive() {
            return None;
        }
        if parallel_rat(&ref_dir, &dir) {
            return None;
        }
        Some(CylinderRat {
            origin,
            dir,
            ref_dir,
            r2,
        })
    }

    /// A point on the axis, exact.
    pub fn origin(&self) -> [Rat; 3] {
        self.origin
    }

    /// The axis direction, raw (unnormalized), exact. Nonzero by construction.
    pub fn dir(&self) -> [Rat; 3] {
        self.dir
    }

    /// The seam reference direction, raw, exact — not parallel to `dir` by construction. The
    /// seam is the lateral line on the `+ref_dir` side of the axis.
    pub fn ref_dir(&self) -> [Rat; 3] {
        self.ref_dir
    }

    /// The squared radius, exact. Positive by construction.
    pub fn r2(&self) -> &BigRat {
        &self.r2
    }

    /// **Are these two statements one surface?** — one axis line and one squared radius, whatever
    /// else the statements say: where the origin sits on the line, the axis's sign and length,
    /// the seam direction. Exact and total — a pair is one surface or it is proved not to be, for
    /// numbers of any width.
    pub fn same_surface(&self, other: &CylinderRat) -> bool {
        self.r2 == other.r2
            && parallel_rat(&self.dir, &other.dir)
            && crate::quad::on_axis(&other.origin, &self.origin, &self.dir)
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
        if cross_is_zero(&ref_dir, &dir) {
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
    /// (`Irrational` — some number is written with a radical, even one whose value is rational),
    /// then whether `Rat` holds it (`Width`). So a statement with a radical in it is never named
    /// for a width.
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
        let apart: [NumDef; 3] = core::array::from_fn(|k| other.origin[k].sub(&self.origin[k]));
        self.r2.cmp_value(&other.r2) == core::cmp::Ordering::Equal
            && parallel_rat(&self.dir, &other.dir)
            && cross_is_zero(&apart, &self.dir)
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

/// Is `v × d` the zero vector — `v` along `d`, or zero? Decided exactly.
fn cross_is_zero(v: &[NumDef; 3], d: &[Rat; 3]) -> bool {
    let d = d.map(NumDef::from);
    (0..3).all(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        v[j].mul(&d[k]).sub(&v[k].mul(&d[j])).sign() == Orient::Zero
    })
}

#[cfg(test)]
#[path = "tests/cylinder.rs"]
mod tests;
