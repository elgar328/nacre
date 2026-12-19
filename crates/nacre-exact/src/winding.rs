use super::*;
/// The exact square root of a non-negative rational, or `None` when it is irrational.
///
/// A fraction in lowest terms is a perfect square exactly when its numerator and denominator both
/// are — they share no factor to trade — so this is two integer square roots and two checks.
/// `√v` when it is rational — numerator and denominator both perfect squares — else `None`
/// (also for `v < 0`). The sketch's arcs ask this of `|start − centre|²`: a radius the kernel can
/// state is a rational one, and this is the only place that question is answered.
/// **The sign of `a + b·π`** for integers `a`, `b`, exactly. π is irrational, so the sum is zero
/// only when both are; otherwise `f(x) = a + b·x` is monotone and its sign at π is the sign it has
/// at both ends of a rational bracket around π — here π's decimal expansion to 37 places. If the
/// two ends disagree, π sits where `f` changes sign and the answer is `None`: undecidable at this
/// width, never a guess.
///
/// The consumer is the prism builder's winding question: a ring whose arcs are quarter turns has
/// twice its signed area equal to such a sum (`nacre-ops`, `Ring2d::winding_sign`).
#[doc(hidden)]
pub fn sign_a_plus_b_pi_int(a: &num_bigint::BigInt, b: &num_bigint::BigInt) -> Option<Orient> {
    use num_bigint::BigInt;
    use num_traits::Zero;
    if b.is_zero() {
        return Some(big_orient(a));
    }
    let den: BigInt = "10000000000000000000000000000000000000"
        .parse()
        .expect("10^37");
    let lo: BigInt = "31415926535897932384626433832795028841"
        .parse()
        .expect("π low");
    let hi: BigInt = "31415926535897932384626433832795028842"
        .parse()
        .expect("π high");
    // f(x) at x = num/den has the sign of a·den + b·num.
    let at = |num: &BigInt| big_orient(&(a * &den + b * num));
    let (s_lo, s_hi) = (at(&lo), at(&hi));
    (s_lo == s_hi && s_lo != Orient::Zero).then_some(s_lo)
}

/// A circular arc for [`winding_sign_quarter_arcs`]: `start → end` about `center`,
/// counter-clockwise when `ccw`; `start == end` is the whole circle. `r2` is the squared radius —
/// the form the sketch truth holds, and the one the area term wants.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub struct QuarterArc {
    pub center: [Rat; 2],
    pub r2: Rat,
    pub start: [Rat; 2],
    pub end: [Rat; 2],
    pub ccw: bool,
}

/// **Which way a closed ring of straight steps and quarter-turn arcs runs**, exactly: `Positive`
/// is counter-clockwise (`+x → +y`). Twice the signed area is `∮ x dy − y dx`; a straight step
/// `p → q` contributes the shoelace term `p × q`, an arc `S → E` about `C` through the signed
/// angle `φ` contributes `C × (E − S) + r²·φ` (parametrize `p = C + r·u(t)`: `x dy − y dx =
/// r·(C × u′) + r²` dt). With every `φ` a multiple of `π/2` the total is `a + b·π`, whose sign
/// [`sign_a_plus_b_pi_int`] decides.
///
/// **Integers, not `Rat`.** Every coordinate goes over one common denominator and the sums run
/// in `BigInt`: two 17-digit decimals multiplied already leave `i128` (the reason [`orient2d_rat`]
/// carries a `BigInt` arm), and a winding read that failed open on overflow would build a solid
/// inside out. The area is doubled so `r²·k/2` stays integral. `None` for an arc that is not a
/// quarter-turn multiple (no producer makes one today — the kit's fillet is axis-aligned, so its
/// `arc_to_rat` arcs are quarter-turns; the type allows more) or for a sum that lands inside the π
/// bracket.
#[doc(hidden)]
pub fn winding_sign_quarter_arcs(lines: &[[[Rat; 2]; 2]], arcs: &[QuarterArc]) -> Option<Orient> {
    use num_bigint::{BigInt, Sign};
    use num_integer::Integer;
    let mut den = BigInt::from(1);
    let mut fold = |r: &Rat| den = den.lcm(&BigInt::from(r.denom()));
    for [p, q] in lines {
        for c in p.iter().chain(q.iter()) {
            fold(c);
        }
    }
    for a in arcs {
        for c in a.center.iter().chain(a.start.iter()).chain(a.end.iter()) {
            fold(c);
        }
        fold(&a.r2);
    }
    let int = |r: &Rat| -> BigInt { BigInt::from(r.numer()) * (&den / BigInt::from(r.denom())) };
    let pt = |p: &[Rat; 2]| -> [BigInt; 2] { [int(&p[0]), int(&p[1])] };
    let cross2 = |a: &[BigInt; 2], b: &[BigInt; 2]| -> BigInt { &a[0] * &b[1] - &a[1] * &b[0] };
    let dot2 = |a: &[BigInt; 2], b: &[BigInt; 2]| -> BigInt { &a[0] * &b[0] + &a[1] * &b[1] };
    let sub2 = |a: &[BigInt; 2], b: &[BigInt; 2]| -> [BigInt; 2] { [&a[0] - &b[0], &a[1] - &b[1]] };
    // `a_int` collects 2·(shoelace + C × (E − S)), `b_int` collects r²·k — units of den².
    let (mut a_int, mut b_int) = (BigInt::from(0), BigInt::from(0));
    for [p, q] in lines {
        a_int += 2 * cross2(&pt(p), &pt(q));
    }
    for arc in arcs {
        let (c, s0, e0) = (pt(&arc.center), pt(&arc.start), pt(&arc.end));
        a_int += 2 * cross2(&c, &sub2(&e0, &s0));
        // The counter-clockwise quarter turns from S to E.
        let quarters_ccw: i128 = if s0 == e0 {
            4
        } else {
            let (v1, v2) = (sub2(&s0, &c), sub2(&e0, &c));
            match (dot2(&v1, &v2).sign(), cross2(&v1, &v2).sign()) {
                (Sign::NoSign, Sign::Plus) => 1,
                (Sign::Minus, Sign::NoSign) => 2,
                (Sign::NoSign, Sign::Minus) => 3,
                _ => return None,
            }
        };
        // φ = k·π/2 signed by the direction walked — a whole turn is ±4 either way, a partial arc
        // walked clockwise is the complement, negated; 2·r²·φ = (r²·k)·π.
        let k = match (arc.ccw, quarters_ccw) {
            (true, q) => q,
            (false, 4) => -4,
            (false, q) => q - 4,
        };
        // `r²` is stated, so `int` puts it in units of `den`; one more `den` brings it to the
        // `den²` the area terms carry.
        b_int += int(&arc.r2) * &den * BigInt::from(k);
    }
    sign_a_plus_b_pi_int(&a_int, &b_int)
}

/// [`sign_a_plus_b_pi_int`] for rationals: `a + b·π` and `(a·db + b·da·π)` share a sign since
/// `da·db > 0`.
#[doc(hidden)]
pub fn sign_a_plus_b_pi(a: Rat, b: Rat) -> Option<Orient> {
    use num_bigint::BigInt;
    let (an, ad) = (BigInt::from(a.numer()), BigInt::from(a.denom()));
    let (bn, bd) = (BigInt::from(b.numer()), BigInt::from(b.denom()));
    sign_a_plus_b_pi_int(&(an * &bd), &(bn * &ad))
}

/// **The sign of `a + b·π`** for stated numbers, exactly. `a` and `b` are algebraic and π is not,
/// so the sum is zero only when both are — which their own signs say. Where one is zero the other
/// decides, and where they agree their sign is the sum's. Where they disagree the sum is a
/// non-zero number whose sign an interval shows at some finite precision: `a`, `b` and π are read
/// at `p` bits and `p` doubles until the interval clears zero.
///
/// `None` only where that climb passes the precision the other π-reading ladder stops at (a cost
/// alarm: `−a/b` would have to agree with π to ten thousand digits) or the interval machine
/// cannot follow a value.
#[doc(hidden)]
pub fn sign_a_plus_b_pi_stated(a: &NumDef, b: &NumDef) -> Option<Orient> {
    let (sa, sb) = (a.sign(), b.sign());
    if sb == Orient::Zero || sa == sb {
        return Some(sa);
    }
    if sa == Orient::Zero {
        return Some(sb);
    }
    let mut prec = 128;
    while prec <= crate::realize::TRIG_LADDER_CAP {
        let pi = HP_CONSTS.with_borrow_mut(|cc| cc.pi(prec, HP_RM));
        // π is rounded once; twice that rounding is a bound with room to spare.
        let error = HpBounded::round_off(&pi, prec).times(Mag::of(2.0));
        let pi = HpBounded::new(pi, error);
        let sum = a.hp(prec)?.add(&b.hp(prec)?.mul(&pi, prec), prec);
        if let Some(positive) = sum.sign() {
            return Some(Orient::from_positive(positive));
        }
        prec *= 2;
    }
    None
}

/// [`QuarterArc`] with its numbers as stated.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct QuarterArcDef {
    pub center: [NumDef; 2],
    pub r2: NumDef,
    pub start: [NumDef; 2],
    pub end: [NumDef; 2],
    pub ccw: bool,
}

/// [`winding_sign_quarter_arcs`] for a ring whose numbers are stated: the same sum `a + b·π`,
/// with `a` and `b` expressions and the sign [`sign_a_plus_b_pi_stated`]'s.
///
/// **Two roads, one answer.** A ring stated in rationals `Rat` holds is summed in integers first —
/// the cheap road. Where that road has no answer (its fixed bracket around π, or a number it
/// cannot hold) the sum is formed in the stated numbers, whose signs are total. `None` for an arc
/// that is not a quarter-turn multiple, and for [`sign_a_plus_b_pi_stated`]'s cost alarm.
#[doc(hidden)]
pub fn winding_sign_quarter_arcs_stated(
    lines: &[[[NumDef; 2]; 2]],
    arcs: &[QuarterArcDef],
) -> Option<Orient> {
    let narrow = |p: &[NumDef; 2]| Some([p[0].as_rat()?.narrow()?, p[1].as_rat()?.narrow()?]);
    let in_rat = || {
        let lines = lines
            .iter()
            .map(|[p, q]| Some([narrow(p)?, narrow(q)?]))
            .collect::<Option<Vec<_>>>()?;
        let arcs = arcs
            .iter()
            .map(|a| {
                Some(QuarterArc {
                    center: narrow(&a.center)?,
                    r2: a.r2.as_rat()?.narrow()?,
                    start: narrow(&a.start)?,
                    end: narrow(&a.end)?,
                    ccw: a.ccw,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        winding_sign_quarter_arcs(&lines, &arcs)
    };
    in_rat().or_else(|| winding_sign_in_stated_numbers(lines, arcs))
}

/// The sum of [`winding_sign_quarter_arcs_stated`] formed in the stated numbers — the road
/// behind the integer one.
pub(crate) fn winding_sign_in_stated_numbers(
    lines: &[[[NumDef; 2]; 2]],
    arcs: &[QuarterArcDef],
) -> Option<Orient> {
    let two = NumDef::from(Rat::from_int(2));
    let cross2 = |a: &[NumDef; 2], b: &[NumDef; 2]| a[0].mul(&b[1]).sub(&a[1].mul(&b[0]));
    let dot2 = |a: &[NumDef; 2], b: &[NumDef; 2]| a[0].mul(&b[0]).add(&a[1].mul(&b[1]));
    let sub2 = |a: &[NumDef; 2], b: &[NumDef; 2]| [a[0].sub(&b[0]), a[1].sub(&b[1])];
    // `a` collects 2·(shoelace + C × (E − S)), `b` collects r²·k.
    let zero = NumDef::from(Rat::from_int(0));
    let (mut a, mut b) = (zero.clone(), zero);
    for [p, q] in lines {
        a = a.add(&two.mul(&cross2(p, q)));
    }
    for arc in arcs {
        let (c, s0, e0) = (&arc.center, &arc.start, &arc.end);
        a = a.add(&two.mul(&cross2(c, &sub2(e0, s0))));
        // The counter-clockwise quarter turns from S to E; one point is one point by value.
        let whole = s0[0].cmp_value(&e0[0]).is_eq() && s0[1].cmp_value(&e0[1]).is_eq();
        let quarters_ccw: i128 = if whole {
            4
        } else {
            let (v1, v2) = (sub2(s0, c), sub2(e0, c));
            match (dot2(&v1, &v2).sign(), cross2(&v1, &v2).sign()) {
                (Orient::Zero, Orient::Positive) => 1,
                (Orient::Negative, Orient::Zero) => 2,
                (Orient::Zero, Orient::Negative) => 3,
                _ => return None,
            }
        };
        let k = match (arc.ccw, quarters_ccw) {
            (true, q) => q,
            (false, 4) => -4,
            (false, q) => q - 4,
        };
        b = b.add(&arc.r2.mul(&NumDef::from(Rat::from_int(k))));
    }
    sign_a_plus_b_pi_stated(&a, &b)
}
