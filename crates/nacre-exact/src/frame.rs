use super::*;
/// **A plane's own frame, exactly** — the origin it is drawn from and the raw direction its `u`
/// axis runs along, both rational, plus the normal reduced to its primitive direction.
///
/// ```text
/// origin  = the world origin projected onto the plane
/// n       = [a, b, c] divided by its content (sign kept)
/// u_raw   = ẑ × n = (−b, a, 0),  or  ŷ × n = (c, 0, 0) when the normal is vertical
/// ```
///
/// **`u_raw` is not projected and need not be a unit vector.** The general recipe for laying
/// a reference direction into a plane is `(n·n)·ref − (ref·n)·n`, and it is unnecessary here: a
/// cross product is perpendicular to both its arguments, so `ẑ × n` is *already* in the plane.
/// Skipping it is the difference between coefficients that grow cubically and ones that do not —
/// measured over the faces a face-based operation actually targets, projecting left 21% of them
/// inside `i128` and this leaves **100%**.
///
/// **The sign is kept, unlike [`canonical_plane_coeffs`].** That function answers *"are these
/// the same plane"*, where direction is noise. A frame's `n` **is** a direction: negating it
/// negates `û` and `ŵ` together, which is a half-turn about `v` — a different frame, not the same
/// one written differently.
///
/// **The branch is exact, not toleranced**, and it matches `nacre-ops`' f64 `frame_axes` term
/// for term. DXF's arbitrary-axis convention switches on `|n_x| < 1/64` because a float-only
/// kernel cannot ask the real question; `a == 0 && b == 0` is the real question.
///
/// `None` when the plane is degenerate, when the origin projection is not rational, or when the
/// squared lengths the realization needs do not fit `i128` — all three are honest declines the
/// caller sees and decides on.
#[doc(hidden)]
pub fn plane_frame(coeffs: [Rat; 4]) -> Option<PlaneFrame> {
    let (origin, ref_dir) = plane_frame_default(coeffs)?;
    plane_frame_named(coeffs, origin, ref_dir)
}

/// **The frame of a plane named `c` that a frame node states** — the one spelling of it, so the
/// realization a judge replays, the fold a motion chain keeps, and a caller asking which placement
/// is the normal form cannot derive two different frames. `named` is the node's stated origin and
/// `+u`; `None` is the derived convention ([`plane_frame_default`]).
///
/// `flip` is spent on the coefficients **first**, and a derived placement is read from the
/// result: `+u` is the arbitrary axis of the frame's own `ŵ`, so a flip turns `û` with `ŵ` and
/// leaves `v̂` — a half-turn about `v̂`, and on a wall "up" stays up. That is the one convention
/// every road can spell: the judged road proves no coefficient's sign — a component whose true
/// value is zero is proved zero only when its realization happens to be exact — so a `+u` tied to
/// the canonical name's sign (first nonzero component positive) has no spelling there. A named
/// placement states `+u`, so there the flip leaves `û` and turns `v̂` with `ŵ`.
///
/// A named `ref_dir` need not lie in the plane — any direction not parallel to the normal names
/// `+u` by its in-plane part — while [`plane_frame_named`] takes `ref_dir` as `û` unprojected. So
/// it is projected here, exactly (`(n·n)·r − (r·n)·n`, the wide road's own formula), and only when
/// it is off the plane: an in-plane statement keeps its letters, and an overflowing projection is
/// `None` — the realization then hands the frame to the wide road, and a frame node stating it
/// has no fold. Unprojected, an off-plane `ref_dir` builds a frame whose `û` leaves the plane — a
/// square extruded on `z = 0` with `ref_dir = (1, 1, 0.5)` comes out a different solid that
/// `validate` passes, and with `(1, 0, 3)` one it rejects face by face.
#[doc(hidden)]
pub fn plane_frame_placed(
    c: [Rat; 4],
    named: Option<([Rat; 3], [Rat; 3])>,
    flip: bool,
) -> Option<PlaneFrame> {
    let c = if flip { vec_neg_rat(&c)? } else { c };
    let (origin, ref_dir) = match named {
        Some((origin, ref_dir)) => {
            let n = [c[0], c[1], c[2]];
            let ref_dir = if dot_sign_rat(&ref_dir, &n) == Orient::Zero {
                ref_dir
            } else {
                off_axis_scaled(&ref_dir, &n)?
            };
            (origin, ref_dir)
        }
        None => plane_frame_default(c)?,
    };
    plane_frame_named(c, origin, ref_dir)
}

/// **Where a plane's frame sits when nobody names it** — `(origin, ref_dir)`.
///
/// The origin is the world origin projected onto the plane and `ref_dir` is `ẑ × n`
/// (`ŷ × n` when the normal is vertical), which is the arbitrary-axis convention a *face* takes.
/// A caller who names their own sketch origin and `+u` passes those to [`plane_frame_named`]
/// instead — a named plane can insist on axes no derivation would produce, and the script layer's
/// `ZX` (whose `+u` is `+ẑ`, not `ẑ × n = −x̂`) is exactly such a case.
#[doc(hidden)]
pub fn plane_frame_default(coeffs: [Rat; 4]) -> Option<([Rat; 3], [Rat; 3])> {
    let origin = plane_origin_projection(coeffs)?;
    let n = reduce_direction([coeffs[0], coeffs[1], coeffs[2]])?;
    let zero = Rat::from_int(0);
    let ref_dir = if n[0] == zero && n[1] == zero {
        [n[2], zero, zero]
    } else {
        [zero.checked_sub(n[1])?, n[0], zero]
    };
    Some((origin, ref_dir))
}

/// **A plane's frame with the origin and `+u` direction its author chose.**
///
/// `ref_dir` must lie in the plane and not be zero; it need **not** be a unit vector, and it is
/// reduced to its primitive form here so that two spellings of one direction (`[10,10,0]` and
/// `[20,20,0]`) name **one** frame. That reduction is what makes a frame node interning-friendly.
///
/// `None` on a degenerate plane or direction, when the origin projection is not rational, or when
/// the squared lengths the realization divides by do not fit `i128`.
#[doc(hidden)]
pub fn plane_frame_named(
    coeffs: [Rat; 4],
    origin: [Rat; 3],
    ref_dir: [Rat; 3],
) -> Option<PlaneFrame> {
    let n = reduce_direction([coeffs[0], coeffs[1], coeffs[2]])?;
    let u_raw = reduce_direction(ref_dir)?;
    let (uu, nn) = (dot_rat(&u_raw, &u_raw)?, dot_rat(&n, &n)?);
    // **`v_raw` is exact, and taking it exactly is what makes the axes come out exactly.**
    // Realizing `v̂` as `ŵ × û` in f64 costs two roundings that do not cancel: a plain wall whose
    // `v` is exactly `ẑ` came out `0.999999999999999_7`, which is a frame that is not quite
    // orthonormal and an exact path quietly lost. `n ⊥ u_raw` by construction, so
    // `|v_raw|² = |n|²·|u_raw|²` — one inverse square root of an exact rational, and the same
    // wall lands on `1.0`.
    //
    // Its components are bounded by `|n|·|u_raw|`, so the one `checked_mul` below covers them:
    // if the squared length fits, so does every component.
    //
    // `v̂` exactly when it fits, and an honest fallback when it does not.
    // `|v_raw|² = |n|²·|u_raw|²` is a product of two squared lengths, so it needs **twice** the
    // width they do — measured, that halves the per-component budget from ~62 bits to ~31 and
    // declines 774 of 780 planes built from a wide normal. When it does not fit, the realization
    // falls back to `v̂ = ŵ × û`, which costs two roundings that do not cancel instead of one. A
    // graceful step down in accuracy, never a wrong frame. (Filling `vv` with something else would
    // not be a fallback but a corruption: `v̂` would come out the wrong *length* and the basis
    // would not be orthonormal.)
    let v = (|| {
        let vv = nn.checked_mul(uu)?;
        Some((cross3_rat(&n, &u_raw)?, vv))
    })();
    Some(PlaneFrame {
        origin,
        u_raw,
        n,
        uu,
        nn,
        v,
    })
}

/// A plane's own frame, exactly — what [`plane_frame`] derives.
///
/// The `*_raw` vectors are rational and **not** unit length; `uu`/`nn` are their squared lengths,
/// carried because they are what the realization divides by and because computing them here is
/// what proves the frame fits `i128` before anything tries to use it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[doc(hidden)]
pub struct PlaneFrame {
    pub origin: [Rat; 3],
    pub u_raw: [Rat; 3],
    pub n: [Rat; 3],
    pub uu: Rat,
    pub nn: Rat,
    /// `(v_raw, |v_raw|²)` when both fit `i128` — `v̂` is then one inverse square root of an exact
    /// rational, and a wall whose `v` is exactly `ẑ` lands on `1.0`. `None` when the product
    /// `|n|²·|u_raw|²` overflows, and the realization takes `v̂ = ŵ × û` instead.
    pub v: Option<([Rat; 3], Rat)>,
}

/// A direction vector divided by its content — the **primitive** integer vector along it, with
/// its sign kept. `None` for the zero vector or on overflow.
///
/// Steps ① and ② of [`canonical_plane_coeffs`] and deliberately not step ③: see [`plane_frame`]
/// for why a direction may not have its sign normalized.
fn reduce_direction(v: [Rat; 3]) -> Option<[Rat; 3]> {
    let mut lcm: i128 = 1;
    for c in v {
        let d = c.denom();
        let g = gcd_u128(lcm.unsigned_abs(), d.unsigned_abs()) as i128;
        lcm = lcm.checked_div(g)?.checked_mul(d)?;
    }
    let mut num = [0i128; 3];
    for (i, c) in v.iter().enumerate() {
        num[i] = c.numer().checked_mul(lcm.checked_div(c.denom())?)?;
    }
    let g = num.iter().fold(0u128, |g, n| gcd_u128(g, n.unsigned_abs()));
    if g == 0 {
        return None; // the zero vector is not a direction
    }
    for n in &mut num {
        *n /= g as i128;
    }
    Some(num.map(Rat::from_int))
}

/// The exact data of a wide sketch frame — [`PlaneFrame`]'s arbitrary-precision
/// twin. Built once when a motion chain is flattened; realized on demand.
///
/// `origin = origin_num / origin_den` (one exact rational, common denominator `n·n`); the
/// `*_raw` vectors and squared lengths mirror `PlaneFrame` field for field. All integers, all
/// exact — the constructor cannot fail, which is the point.
#[derive(Clone, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub struct WideFrame {
    pub origin_num: [num_bigint::BigInt; 3],
    pub origin_den: num_bigint::BigInt,
    pub u_raw: [num_bigint::BigInt; 3],
    pub n: [num_bigint::BigInt; 3],
    pub v_raw: [num_bigint::BigInt; 3],
    pub uu: num_bigint::BigInt,
    pub nn: num_bigint::BigInt,
    pub vv: num_bigint::BigInt,
}

impl WideFrame {
    /// The **canonical placement's** frame for the plane `n·x + d = 0`: origin at the world
    /// origin's projection (`(−d/n·n)·n`, kept as `num/den`), axes by the arbitrary-axis
    /// convention (`u_raw = ẑ×n`, or `ŷ×n` when the normal is exactly vertical — the same
    /// exact branch [`plane_frame_default`] takes). The narrow twin of this
    /// derivation is `plane_frame_default` + `plane_frame_named`; here nothing can overflow,
    /// so unlike them this cannot decline on width.
    ///
    /// The realization is scale-free (each axis is divided by its own length; the origin uses
    /// this `n` with this `n·n`), so `n` need not be primitive.
    ///
    /// `None` only for a zero normal — not a plane.
    pub fn canonical(n: [num_bigint::BigInt; 3], d: &num_bigint::BigInt) -> Option<WideFrame> {
        use num_bigint::BigInt;
        let zero = BigInt::from(0);
        if n.iter().all(|c| *c == zero) {
            return None;
        }
        let u_raw = if n[0] == zero && n[1] == zero {
            [n[2].clone(), zero.clone(), zero.clone()] // ŷ × n — the vertical-normal branch
        } else {
            [-&n[1], n[0].clone(), zero.clone()] // ẑ × n
        };
        let cross = |a: &[BigInt; 3], b: &[BigInt; 3]| -> [BigInt; 3] {
            [
                &a[1] * &b[2] - &a[2] * &b[1],
                &a[2] * &b[0] - &a[0] * &b[2],
                &a[0] * &b[1] - &a[1] * &b[0],
            ]
        };
        let dot = |a: &[BigInt; 3]| -> BigInt { a.iter().map(|c| c * c).sum() };
        let v_raw = cross(&n, &u_raw);
        let (uu, nn) = (dot(&u_raw), dot(&n));
        // `n ⊥ u_raw` by construction, so `|v_raw|² = |n|²·|u_raw|²` exactly — the same
        // identity the narrow frame relies on.
        let vv = &nn * &uu;
        let neg_d = -d;
        let origin_num = [&neg_d * &n[0], &neg_d * &n[1], &neg_d * &n[2]];
        Some(WideFrame {
            origin_num,
            origin_den: nn.clone(),
            u_raw,
            n,
            v_raw,
            uu,
            nn,
            vv,
        })
    }

    /// A **named placement's** frame in arbitrary precision — the fallback for a caller-stated
    /// `(origin, ref_dir)` whose narrow `PlaneFrame` overflows `i128` (its squared lengths do;
    /// the caller's values themselves are `Rat` by construction).
    ///
    /// Unlike the arbitrary-axis `u_raw`, a general `ref_dir` may have a normal component, so
    /// it is projected out exactly: `u_raw = (n·n)·r − (r·n)·n` — after which `n ⊥ u_raw` and
    /// the `|v|² = |n|²·|u|²` identity holds as in [`WideFrame::canonical`].
    ///
    /// `None` for a zero normal or a `ref_dir` parallel to it — the same declines the narrow
    /// route makes, never a width one.
    pub fn named(
        n: [num_bigint::BigInt; 3],
        d: &num_bigint::BigInt,
        origin: &[Rat; 3],
        ref_dir: &[Rat; 3],
    ) -> Option<WideFrame> {
        use num_bigint::BigInt;
        use num_integer::Integer;
        let zero = BigInt::from(0);
        if n.iter().all(|c| *c == zero) {
            return None;
        }
        // Clear a rational vector's denominators — scale-free, so only the direction matters.
        let lift = |v: &[Rat; 3]| -> ([BigInt; 3], BigInt) {
            let den = [
                BigInt::from(v[0].denom()),
                BigInt::from(v[1].denom()),
                BigInt::from(v[2].denom()),
            ];
            let l = den.iter().fold(BigInt::from(1), |acc, x| acc.lcm(x));
            (
                core::array::from_fn(|k| BigInt::from(v[k].numer()) * (&l / &den[k])),
                l,
            )
        };
        let (r, _) = lift(ref_dir);
        let dot2 = |a: &[BigInt; 3], b: &[BigInt; 3]| -> BigInt {
            a.iter().zip(b).map(|(x, y)| x * y).sum()
        };
        let nn = dot2(&n, &n);
        let rn = dot2(&r, &n);
        let u_raw: [BigInt; 3] = core::array::from_fn(|k| &nn * &r[k] - &rn * &n[k]);
        if u_raw.iter().all(|c| *c == zero) {
            return None; // ref_dir parallel to the normal
        }
        let cross = |a: &[BigInt; 3], b: &[BigInt; 3]| -> [BigInt; 3] {
            [
                &a[1] * &b[2] - &a[2] * &b[1],
                &a[2] * &b[0] - &a[0] * &b[2],
                &a[0] * &b[1] - &a[1] * &b[0],
            ]
        };
        let v_raw = cross(&n, &u_raw);
        let uu = dot2(&u_raw, &u_raw);
        let vv = &nn * &uu;
        // The caller's origin, over one common denominator. `d` is unused beyond the plane's
        // identity — the origin is stated, not derived, and its on-plane invariant is checked
        // where the claim is made: `SketchFrame::named` rejects an off-plane origin by exact
        // residual (`plane_residual_sign`) before any frame is built, and `PlaneDef` holds it
        // structurally (`origin = points[0]`).
        let _ = d;
        let (origin_num, origin_den) = lift(origin);
        Some(WideFrame {
            origin_num,
            origin_den,
            u_raw,
            n,
            v_raw,
            uu,
            nn,
            vv,
        })
    }

    /// The frame of a plane named `name` that a frame node states — [`plane_frame_placed`]'s
    /// convention at any width.
    pub fn placed(
        name: &PlaneName,
        named: Option<([Rat; 3], [Rat; 3])>,
        flip: bool,
    ) -> Option<WideFrame> {
        match named {
            None => WideFrame::canonical_of(name, flip),
            Some((origin, ref_dir)) => WideFrame::named_of(name, &origin, &ref_dir, flip),
        }
    }

    /// [`WideFrame::canonical`] from a plane's stored name, with the frame's `flip` spent here
    /// (negating the coefficients before the placement is derived, so `û` turns with `ŵ` — as on
    /// the narrow route). `Narrow` names lift; `Wide` ones are already the right width.
    pub fn canonical_of(name: &PlaneName, flip: bool) -> Option<WideFrame> {
        let [c0, c1, c2, c3] = name_bigints(name, flip);
        WideFrame::canonical([c0, c1, c2], &c3)
    }

    /// [`WideFrame::named`] from a plane's stored name — see [`WideFrame::canonical_of`].
    pub fn named_of(
        name: &PlaneName,
        origin: &[Rat; 3],
        ref_dir: &[Rat; 3],
        flip: bool,
    ) -> Option<WideFrame> {
        let [c0, c1, c2, c3] = name_bigints(name, flip);
        WideFrame::named([c0, c1, c2], &c3, origin, ref_dir)
    }
}

/// A [`PlaneName`]'s coefficients as `BigInt`s, negated when `flip` — the sign a
/// frame node carries is spent on the coefficients before anything is derived from them, exactly
/// as the narrow route spends it.
fn name_bigints(name: &PlaneName, flip: bool) -> [num_bigint::BigInt; 4] {
    let mut cs = name.coeff_ints();
    if flip {
        for c in &mut cs {
            *c = -&*c;
        }
    }
    cs
}
