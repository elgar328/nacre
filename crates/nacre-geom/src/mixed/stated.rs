//! The mixed-ring predicates asked of the numbers as stated.
//!
//! The same questions as the rational road in the parent module, by the same rules, with every
//! number a [`NumDef`]: a point of a line against a circle is `p + t·d` with `t` an expression
//! that carries its radical, and every sign is [`NumDef::sign`], which is total. So nothing here
//! overflows and nothing is undecided; what it costs is the sign of an expression where the
//! rational road pays for one of a `Rat`.

use nacre_exact::{NumDef, Orient, Rat};

use super::Edge2d;
use crate::intersect::{RingSide, ray_step_crossing};

type Pt = [NumDef; 2];

fn int(n: i128) -> NumDef {
    NumDef::from(Rat::from_int(n))
}

/// Are two points one point — the equality of values, not of statements.
pub(super) fn same_point(a: &Pt, b: &Pt) -> bool {
    a[0].cmp_value(&b[0]).is_eq() && a[1].cmp_value(&b[1]).is_eq()
}

fn sub(a: &Pt, b: &Pt) -> Pt {
    [a[0].sub(&b[0]), a[1].sub(&b[1])]
}

fn dot(a: &Pt, b: &Pt) -> NumDef {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1]))
}

fn dist2(a: &Pt, b: &Pt) -> NumDef {
    let d = sub(a, b);
    dot(&d, &d)
}

/// The sign of `(b − a) × (c − a)`.
fn orient(a: &Pt, b: &Pt, c: &Pt) -> Orient {
    let (u, v) = (sub(b, a), sub(c, a));
    u[0].mul(&v[1]).sub(&u[1].mul(&v[0])).sign()
}

/// Whether the **collinear** point `p` lies within segment `ab`'s extent.
fn on_segment(a: &Pt, b: &Pt, p: &Pt) -> bool {
    let within = |k: usize| {
        let (lo, hi) = if a[k].cmp_value(&b[k]).is_le() {
            (&a[k], &b[k])
        } else {
            (&b[k], &a[k])
        };
        p[k].cmp_value(lo).is_ge() && p[k].cmp_value(hi).is_le()
    };
    within(0) && within(1)
}

/// Is `p` strictly inside the straight run `prev → next` — collinear, between, and neither end.
pub(super) fn flat_corner(prev: &Pt, p: &Pt, next: &Pt) -> bool {
    !same_point(p, prev)
        && !same_point(p, next)
        && orient(prev, p, next) == Orient::Zero
        && on_segment(prev, next, p)
}

/// Whether the edges `[u, s]` and `[s, v]`, which share `s`, double back over one another.
fn spike(u: &Pt, s: &Pt, v: &Pt) -> bool {
    orient(u, s, v) == Orient::Zero && (on_segment(u, s, v) || on_segment(s, v, u))
}

/// Segment against segment: a proper crossing or any touching contact.
fn segments_meet(p1: &Pt, p2: &Pt, q1: &Pt, q2: &Pt) -> bool {
    let d1 = orient(q1, q2, p1);
    let d2 = orient(q1, q2, p2);
    let d3 = orient(p1, p2, q1);
    let d4 = orient(p1, p2, q2);
    let z = Orient::Zero;
    if d1 != z && d2 != z && d3 != z && d4 != z && d1 != d2 && d3 != d4 {
        return true;
    }
    (d1 == z && on_segment(q1, q2, p1))
        || (d2 == z && on_segment(q1, q2, p2))
        || (d3 == z && on_segment(p1, p2, q1))
        || (d4 == z && on_segment(p1, p2, q2))
}

/// One step with its two vertices in hand.
struct Step<'a> {
    from: &'a Pt,
    to: &'a Pt,
    seg: &'a Edge2d,
}

fn step<'a>(vertices: &'a [Pt], segs: &'a [Edge2d], i: usize) -> Step<'a> {
    Step {
        from: &vertices[i],
        to: &vertices[(i + 1) % vertices.len()],
        seg: &segs[i],
    }
}

impl Step<'_> {
    fn is_closed(&self) -> bool {
        same_point(self.from, self.to)
    }
}

/// An arc as the predicates read it: centre, squared radius, and its two ends in
/// counter-clockwise order.
struct Arc<'a> {
    c: &'a Pt,
    r2: &'a NumDef,
    s: &'a Pt,
    e: &'a Pt,
}

impl<'a> Arc<'a> {
    fn of(step: &Step<'a>) -> Option<Arc<'a>> {
        match step.seg {
            Edge2d::Arc { center, r2, ccw } => {
                let (s, e) = if *ccw {
                    (step.from, step.to)
                } else {
                    (step.to, step.from)
                };
                Some(Arc {
                    c: center,
                    r2,
                    s,
                    e,
                })
            }
            Edge2d::Line => None,
        }
    }

    fn is_full(&self) -> bool {
        same_point(self.s, self.e)
    }

    /// Is `p` — a point on this circle — on the arc, ends included? The rule is the rational
    /// road's (`Arc::contains` in the parent module).
    fn contains(&self, p: &Pt) -> bool {
        if self.is_full() {
            return true;
        }
        let (c, s, e) = (self.c, self.s, self.e);
        match orient(c, s, e) {
            Orient::Positive => {
                orient(c, s, p) != Orient::Negative && orient(c, p, e) != Orient::Negative
            }
            // Not strictly inside the short complement `e → s`.
            Orient::Negative => {
                !(orient(c, e, p) == Orient::Positive && orient(c, p, s) == Orient::Positive)
            }
            Orient::Zero => orient(c, s, p) != Orient::Negative,
        }
    }

    /// Does the arc leave its end `v` strictly upward?
    fn departs_up(&self, v: &Pt, ccw_from_v: bool) -> bool {
        match v[0].cmp_value(&self.c[0]) {
            core::cmp::Ordering::Equal => v[1].cmp_value(&self.c[1]).is_lt(),
            core::cmp::Ordering::Greater => ccw_from_v,
            core::cmp::Ordering::Less => !ccw_from_v,
        }
    }
}

/// The parameters `t` at which the line `p + t·d` meets the circle, in increasing order — none,
/// the one of a tangent, or the two of a crossing. `d` is not the zero direction.
fn line_circle(p: &Pt, d: &Pt, c: &Pt, r2: &NumDef) -> Vec<NumDef> {
    // |p + t·d − c|² = r²  ⇒  (d·d)t² + 2(d·w)t + (w·w − r²) = 0,  w = p − c.
    let w = sub(p, c);
    let aa = dot(d, d);
    let bb = int(2).mul(&dot(d, &w));
    let cc = dot(&w, &w).sub(r2);
    let disc = bb.mul(&bb).sub(&int(4).mul(&aa).mul(&cc));
    let two_a = int(2).mul(&aa);
    let over = |n: &NumDef| n.div(&two_a).expect("a direction that is not zero");
    let mid = over(&bb.neg());
    match disc.sign() {
        Orient::Negative => vec![],
        Orient::Zero => vec![mid],
        Orient::Positive => {
            let half = over(&disc.sqrt().expect("a positive discriminant"));
            vec![mid.sub(&half), mid.add(&half)]
        }
    }
}

fn skipped(x: &Pt, skip: &[&Pt]) -> bool {
    skip.iter().any(|v| same_point(x, v))
}

/// Does the closed segment `p → q` meet the arc anywhere except at the points in `skip`?
fn segment_meets_arc(p: &Pt, q: &Pt, arc: &Arc<'_>, skip: &[&Pt]) -> bool {
    let d = sub(q, p);
    if same_point(p, q) {
        // A segment of one point meets the arc where that point is on it.
        return dist2(p, arc.c).cmp_value(arc.r2).is_eq() && !skipped(p, skip) && arc.contains(p);
    }
    let one = int(1);
    line_circle(p, &d, arc.c, arc.r2).iter().any(|t| {
        if t.sign() == Orient::Negative || t.cmp_value(&one).is_gt() {
            return false; // outside the segment
        }
        let x = [p[0].add(&t.mul(&d[0])), p[1].add(&t.mul(&d[1]))];
        !skipped(&x, skip) && arc.contains(&x)
    })
}

/// Do two arcs meet anywhere except at the points in `skip`? Touching counts.
fn arcs_meet(a: &Arc<'_>, b: &Arc<'_>, skip: &[&Pt]) -> bool {
    if same_point(a.c, b.c) {
        if !a.r2.cmp_value(b.r2).is_eq() {
            return false; // concentric, distinct radii: disjoint circles
        }
        // One circle: the arcs overlap iff an end of one lies on the other — except when they are
        // one arc whose two ends are both skipped, where no end is left to witness the overlap.
        if !a.is_full() && same_point(a.s, b.s) && same_point(a.e, b.e) {
            return true;
        }
        for (x, y) in [(a, b), (b, a)] {
            for v in [x.s, x.e] {
                if !skipped(v, skip) && y.contains(v) {
                    return true;
                }
            }
        }
        // Two whole circles with no vertex to name a point: they coincide entirely.
        return a.is_full() && b.is_full();
    }
    // Distinct centres: every common point is on the radical line, whose base is
    // `c_a + (h/|d|²)·d`, `h = (|d|² + r_a² − r_b²)/2`, and whose direction is `d⊥`.
    let d = sub(b.c, a.c);
    let d2 = dot(&d, &d);
    let h = d2.add(a.r2).sub(b.r2);
    let k = h
        .div(&int(2).mul(&d2))
        .expect("two centres that are not one point");
    let base = [a.c[0].add(&k.mul(&d[0])), a.c[1].add(&k.mul(&d[1]))];
    let perp = [d[1].neg(), d[0].clone()];
    line_circle(&base, &perp, a.c, a.r2).iter().any(|t| {
        let x = [base[0].add(&t.mul(&perp[0])), base[1].add(&t.mul(&perp[1]))];
        !skipped(&x, skip) && a.contains(&x) && b.contains(&x)
    })
}

/// Do two steps meet anywhere but at the vertices in `skip`?
fn steps_meet(a: &Step<'_>, b: &Step<'_>, skip: &[&Pt]) -> bool {
    match (Arc::of(a), Arc::of(b)) {
        (None, None) => segments_meet(a.from, a.to, b.from, b.to),
        (None, Some(arc)) => segment_meets_arc(a.from, a.to, &arc, skip),
        (Some(arc), None) => segment_meets_arc(b.from, b.to, &arc, skip),
        (Some(x), Some(y)) => arcs_meet(&x, &y, skip),
    }
}

pub(super) fn point_in_ring(p: &Pt, vertices: &[Pt], segs: &[Edge2d]) -> RingSide {
    let n = vertices.len();
    let mut inside = false;
    for i in 0..n {
        let st = step(vertices, segs, i);
        match Arc::of(&st) {
            None => {
                let (a, b) = (st.from, st.to);
                let side = orient(a, b, p);
                if side == Orient::Zero && on_segment(a, b, p) {
                    return RingSide::OnBoundary;
                }
                match ray_step_crossing(a[1].sub(&p[1]).sign(), b[1].sub(&p[1]).sign(), side) {
                    Some(true) => inside = !inside,
                    Some(false) => {}
                    None => return RingSide::OnBoundary,
                }
            }
            Some(arc) => {
                // The probe on the arc is boundary, whatever the ray says.
                if dist2(p, arc.c).cmp_value(arc.r2).is_eq() && arc.contains(p) {
                    return RingSide::OnBoundary;
                }
                // The ray's line `y = p.y` against the circle: `x = c.x ± √(r² − dy²)`.
                let dy = p[1].sub(&arc.c[1]);
                let disc = arc.r2.sub(&dy.mul(&dy));
                let tangent = disc.sign() == Orient::Zero;
                let xs = match disc.sign() {
                    Orient::Negative => vec![],
                    Orient::Zero => vec![arc.c[0].clone()],
                    Orient::Positive => {
                        let root = disc.sqrt().expect("a positive discriminant");
                        vec![arc.c[0].sub(&root), arc.c[0].add(&root)]
                    }
                };
                let ccw = matches!(st.seg, Edge2d::Arc { ccw: true, .. });
                for x in xs {
                    // Strictly right of the probe; the probe itself was boundary above.
                    if !x.cmp_value(&p[0]).is_gt() {
                        continue;
                    }
                    let pt = [x, p[1].clone()];
                    if !arc.contains(&pt) {
                        continue;
                    }
                    // Which vertex of the step is this point, if any?
                    let at_from = same_point(&pt, st.from);
                    let at_to = same_point(&pt, st.to);
                    let mut toggles = 0u8;
                    if at_from && arc.departs_up(st.from, ccw) {
                        toggles += 1;
                    }
                    // Arrives at `to` from above ⇔ the reversed step leaves `to` upward.
                    if at_to && arc.departs_up(st.to, !ccw) {
                        toggles += 1;
                    }
                    if !at_from && !at_to && !tangent {
                        toggles += 1; // an interior crossing of the ray's line
                    }
                    if toggles % 2 == 1 {
                        inside = !inside;
                    }
                }
            }
        }
    }
    if inside {
        RingSide::Inside
    } else {
        RingSide::Outside
    }
}

pub(super) fn rings_cross(a: (&[Pt], &[Edge2d]), b: (&[Pt], &[Edge2d])) -> bool {
    (0..a.0.len())
        .any(|i| (0..b.0.len()).any(|j| steps_meet(&step(a.0, a.1, i), &step(b.0, b.1, j), &[])))
}

pub(super) fn ring_self_intersection(vertices: &[Pt], segs: &[Edge2d]) -> Option<(usize, usize)> {
    let n = vertices.len();
    for i in 0..n {
        let st = step(vertices, segs, i);
        let whole_circle = st.is_closed() && matches!(st.seg, Edge2d::Arc { .. });
        if st.is_closed() && !(whole_circle && n == 1) {
            return Some((i, i));
        }
    }
    let pt = |i: usize| &vertices[i % n];
    for i in 0..n {
        for j in (i + 1)..n {
            let (a, b) = (step(vertices, segs, i), step(vertices, segs, j));
            let hit = match (Arc::of(&a), Arc::of(&b)) {
                // Straight against straight: the polygon predicate's spelling, pair for pair.
                (None, None) => {
                    if j == i + 1 {
                        spike(pt(i), pt(i + 1), pt(i + 2))
                    } else if i == 0 && j == n - 1 {
                        spike(pt(1), pt(0), pt(n - 1))
                    } else {
                        segments_meet(pt(i), pt(i + 1), pt(j), pt(j + 1))
                    }
                }
                // An arc is involved: the steps may meet at the vertices they share by index and
                // nowhere else.
                _ => {
                    let mut shared: Vec<&Pt> = Vec::new();
                    if j == i + 1 {
                        shared.push(pt(i + 1));
                    }
                    if i == 0 && j == n - 1 && !skipped(pt(0), &shared) {
                        shared.push(pt(0));
                    }
                    steps_meet(&a, &b, &shared)
                }
            };
            if hit {
                return Some((i, j));
            }
        }
    }
    None
}
