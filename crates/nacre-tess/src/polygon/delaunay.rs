//! **Constrained Delaunay by edge flipping** (Lawson 1977; Chew 1989).
//!
//! The decomposition next door produces a *correct* triangulation, not a pretty one:
//! a y-monotone piece leaves the stack algorithm almost no freedom, so its output is
//! full of slivers. Quality is a separate question with a textbook answer — among
//! **all** triangulations respecting a given set of constrained edges, the constrained
//! Delaunay one maximises the smallest angle, and any triangulation reaches it by
//! flipping the free edges that fail the incircle test, in finitely many steps.
//!
//! So [`super::monotone`] settles whether the face triangulates, and this settles the rest: that
//! every edge and facet keeps the caller's budget where flipping can make it, and then quality.
//! Nothing here creates or removes a vertex or a triangle, and no constrained edge is ever
//! touched, so watertightness, the triangle count and the boundary all come through untouched by
//! construction.
//!
//! **Measured, because the obvious expectation was wrong.** The mean smallest angle
//! roughly doubles — on a cylinder cap at `tol` 1e-4, `0.51° → 1.05°`; at 1e-2,
//! `5.04° → 7.12°` — but the *worst* triangle on a cap does not move at all.
//!
//! Two independent reasons, and the second is the one that matters.
//!
//! First, a cap's vertices are a regular polygon, and a regular polygon's vertices are
//! **cocircular**: the circle through any three of them is *the* circle, and the fourth
//! sits exactly on it. `incircle` answers zero at every candidate — every triangulation
//! of them is Delaunay, so the criterion has no opinion and nothing flips. What fires
//! there at all is only the residue of the arc having been sampled in `f64`.
//!
//! Second — and this is why no other algorithm would do better either — **the sliver is
//! forced**. A 315-gon's interior angle is `180·313/315 = 178.86°`, and *every*
//! triangulation has at least two **ears**, vertices belonging to a single triangle
//! (the same two-ears theorem that fails on bridged rings). An
//! ear's whole interior angle goes to that one triangle, leaving `1.14°` for the other
//! two, so some angle is below `0.57°`. The measured worst is `0.457°`: at the floor,
//! not short of it.
//!
//! Getting a fat triangle out of a 315-gon therefore needs a vertex *inside* it, and on a **cap**
//! the only reason to want one is quality — the cap's boundary already samples all the curvature
//! there is. Delaunay refinement is not the step missing from this file; it is a different layer's
//! decision.
//!
//! **What the crack-free contract forbids is a vertex on the *boundary*, not one inside.** The
//! chart above does add interior points where a face's own boundary fails to sample its curvature
//! and [`super::insert_interior`] places them — never splitting a constrained edge.
//! This file still creates and removes nothing; it runs after those points have arrived, and their
//! arrival is what gives it something to flip.

use super::{Element, P2};
use nacre_predicates::{incircle, orient2d};
use std::collections::{HashMap, HashSet};

/// Flip free edges until the budget and then the incircle test have nothing left to ask.
///
/// `constrained` holds the ring edges as `(min, max)` pairs — the polygon's boundary
/// and its holes' — and they are the edges a flip may not take. Triangles must arrive
/// counter-clockwise and leave the same way.
///
/// `weight` says what is wrong with an edge or a facet — outside the mesh's budget on its surface,
/// or a diagonal another face has drawn (the caller's — this file knows only the chart). What it
/// weighs is the mesh's contract and Delaunay its taste, so the contract decides first: a flip
/// replaces three elements — the diagonal and the two facets beside it — and is taken when the
/// three weigh less after it than before, or as much and the incircle test asks for it (strictly,
/// so cocircular points do not flip back and forth). The caller judges each element in one spelling
/// whichever side asks, so the weight of the whole mesh moves by exactly the quad's difference: it
/// never grows, and a flip that keeps it lowers the Delaunay lifting potential, so the pair falls
/// lexicographically and the pass ends. Where every facet is inside, this is the edge rule — a
/// diagonal that weighs more goes for one that weighs less whatever the incircle says, and two that
/// weigh alike follow the incircle.
///
/// Why facets: the budget on edges alone does not hold a facet to its surface — three samples in a
/// row along a curve oblique to a cylinder's axis make a triangle whose every edge is within it and
/// whose facet lies in the curve's plane. And why the count rather than a veto on any flip into a
/// facet outside: the sweep's own triangles can be outside, and reaching a mesh with none passes
/// through flips that leave as many outside as they found (the rejected rules are in
/// `docs/design.md`). On a lateral the budget and the incircle test also disagree where a band is
/// tall and its rims are not level — an ellipse's rim beside a circle's: the circumcircles of so
/// tall a strip invite a diagonal that skips a sample (measured: `4°` on a rod cut obliquely, the
/// budget `2°`).
pub(super) fn refine(
    uv: &[P2],
    tris: &mut [[usize; 3]],
    constrained: &HashSet<(usize, usize)>,
    weight: &dyn Fn(Element) -> usize,
) {
    // Which triangle contains each *directed* edge. In a triangulation every directed
    // edge belongs to exactly one triangle, so this is a function — and the neighbour
    // across `a → b` is simply whoever owns `b → a`.
    let mut owner: HashMap<(usize, usize), usize> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        for k in 0..3 {
            owner.insert((t[k], t[(k + 1) % 3]), i);
        }
    }

    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut queued: HashSet<(usize, usize)> = HashSet::new();
    let mut stack: Vec<(usize, usize)> = Vec::new();
    for t in tris.iter() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if !constrained.contains(&key(a, b)) && queued.insert(key(a, b)) {
                stack.push((a, b));
            }
        }
    }

    // The pass terminates, but a bound costs one counter and turns "we believe it does" into "it
    // did" — a mis-signed predicate would otherwise spin here forever. It is generous, not proven:
    // flips toward Delaunay take up to the square of the points, and a finely cut band with one
    // small hole takes more than sixty-four a triangle. `u64`, as the product passes a 32-bit
    // `usize`. What the pass leaves outside the budget the caller's own check still refuses.
    let count = tris.len() as u64;
    let mut flips_left = count * (count + 64);
    while let Some((a, b)) = stack.pop() {
        queued.remove(&key(a, b));
        if flips_left == 0 {
            return;
        }
        flips_left -= 1;
        let (Some(&t1), Some(&t2)) = (owner.get(&(a, b)), owner.get(&(b, a))) else {
            continue; // a boundary edge, or one this loop has already replaced
        };
        let third = |t: [usize; 3], x: usize, y: usize| {
            t.into_iter()
                .find(|&v| v != x && v != y)
                .expect("a triangle")
        };
        let (c, d) = (third(tris[t1], a, b), third(tris[t2], a, b));

        // The quad `a → d → b → c` must be convex, or the flip would fold a triangle
        // over. Asking whether the *replacements* are properly wound is the same
        // question and needs no separate case analysis.
        if orient2d(uv[a], uv[d], uv[c]) <= 0.0 || orient2d(uv[d], uv[b], uv[c]) <= 0.0 {
            continue;
        }
        // What the three elements this flip replaces weigh, now and after.
        let edge = |x: usize, y: usize| weight(Element::Edge([(x, uv[x]), (y, uv[y])]));
        let facet = |x: usize, y: usize, z: usize| {
            weight(Element::Facet([(x, uv[x]), (y, uv[y]), (z, uv[z])]))
        };
        let before = edge(a, b) + facet(a, b, c) + facet(b, a, d);
        // `(a, b, c)` is counter-clockwise because `t1` is, so this asks exactly what
        // the Delaunay condition asks: is the opposite vertex inside the circumcircle?
        let delaunay = incircle(uv[a], uv[b], uv[c], uv[d]) > 0.0;
        // Nothing outside now and nothing the taste asks for: no flip can do better.
        if before == 0 && !delaunay {
            continue;
        }
        let after = edge(c, d) + facet(a, d, c) + facet(d, b, c);
        if !(after < before || (after == before && delaunay)) {
            continue;
        }

        for t in [t1, t2] {
            for k in 0..3 {
                owner.remove(&(tris[t][k], tris[t][(k + 1) % 3]));
            }
        }
        tris[t1] = [a, d, c];
        tris[t2] = [d, b, c];
        for t in [t1, t2] {
            for k in 0..3 {
                owner.insert((tris[t][k], tris[t][(k + 1) % 3]), t);
            }
        }
        // The quad's four sides may want flipping now that their facets changed; the new diagonal
        // `c–d` does not — flipping it back would raise the count, or keep it against the
        // incircle test, which is now negative.
        for (x, y) in [(a, d), (d, b), (b, c), (c, a)] {
            if !constrained.contains(&key(x, y)) && queued.insert(key(x, y)) {
                stack.push((x, y));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The smallest angle anywhere in the mesh, in degrees — the quantity constrained
    /// Delaunay maximises, and therefore the one worth measuring.
    pub(in crate::polygon) fn min_angle(uv: &[P2], tris: &[[usize; 3]]) -> f64 {
        let mut worst = 180.0f64;
        for t in tris {
            for k in 0..3 {
                let (o, p, q) = (uv[t[k]], uv[t[(k + 1) % 3]], uv[t[(k + 2) % 3]]);
                let (u, v) = ([p[0] - o[0], p[1] - o[1]], [q[0] - o[0], q[1] - o[1]]);
                let dot = u[0] * v[0] + u[1] * v[1];
                let cross = u[0] * v[1] - u[1] * v[0];
                worst = worst.min(cross.abs().atan2(dot).to_degrees());
            }
        }
        worst
    }

    fn edges_of(tris: &[[usize; 3]]) -> HashSet<(usize, usize)> {
        tris.iter()
            .flat_map(|t| (0..3).map(move |k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]))))
            .collect()
    }

    /// **An ear the incircle test keeps goes when its facet is outside the budget.** Three
    /// consecutive points of a unit arc and one far below: the far point is outside the arc's
    /// circle, so Delaunay keeps the diagonal that cuts off the ear — the shape of three ellipse
    /// samples on a tall lateral band, whose facet lies in the cut plane. A caller that says that
    /// one facet is outside gets the other diagonal: fewer elements outside after the flip than
    /// before.
    #[test]
    fn an_ear_outside_the_budget_is_flipped_away() {
        let h = 0.1f64;
        // p₀, q, p₂, p₁ — counter-clockwise, p₁ the arc's middle sample, q far below.
        let uv: Vec<P2> = vec![
            [-h.sin(), h.cos()],
            [0.0, -5.0],
            [h.sin(), h.cos()],
            [0.0, 1.0],
        ];
        let start = vec![[0, 1, 2], [0, 2, 3]];
        let constrained: HashSet<(usize, usize)> =
            [(0, 1), (1, 2), (2, 3), (0, 3)].into_iter().collect();

        let mut taste = start.clone();
        refine(&uv, &mut taste, &constrained, &|_| 0);
        assert_eq!(taste, start, "Delaunay keeps the ear");

        let ear = |e: Element| match e {
            Element::Facet(c) => {
                let mut i = c.map(|(i, _)| i);
                i.sort_unstable();
                usize::from(i == [0, 2, 3])
            }
            Element::Edge(_) => 0,
        };
        let mut tris = start;
        refine(&uv, &mut tris, &constrained, &ear);
        let edges = edges_of(&tris);
        assert!(
            edges.contains(&(1, 3)) && !edges.contains(&(0, 2)),
            "{tris:?}"
        );
    }

    /// **As many outside before and after: the incircle test decides.** The splinter fan below,
    /// with every facet outside the budget — no flip changes the count, so the pass is plain
    /// Delaunay and ends where it ends with no budget at all.
    #[test]
    fn with_as_many_outside_either_way_delaunay_decides() {
        let k = 12;
        let mut uv: Vec<P2> = (0..=k).map(|i| [i as f64, 0.0]).collect();
        uv.extend((0..=k).rev().map(|i| [i as f64, 1.0]));
        let n = uv.len();
        let fan: Vec<[usize; 3]> = (1..n - 1).map(|i| [0, i, i + 1]).collect();
        let constrained: HashSet<(usize, usize)> = (0..n)
            .map(|i| (i.min((i + 1) % n), i.max((i + 1) % n)))
            .collect();
        let mut free = fan.clone();
        refine(&uv, &mut free, &constrained, &|_| 0);
        let mut every_facet_out = fan;
        refine(&uv, &mut every_facet_out, &constrained, &|e| {
            usize::from(matches!(e, Element::Facet(_)))
        });
        assert_eq!(every_facet_out, free);
    }

    /// A long strip with vertices down both sides: fan it from one corner and the
    /// triangles are splinters, flip it and they are near-right-angled halves of the
    /// squares they sit in. Delaunay maximises the smallest angle, and here that is a
    /// large, visible number rather than a technicality.
    ///
    /// **The obvious fixture — a regular n-gon — would have proved nothing**, and that
    /// is worth knowing rather than discovering twice: its vertices are *cocircular*,
    /// so every triangulation of them is Delaunay, `incircle` answers exactly zero at
    /// every candidate, and not one flip fires. A cylinder cap is precisely that shape,
    /// which is why the flip pass improves the caps' *average* triangle (their sampled
    /// coordinates are only approximately cocircular) but cannot touch their worst one.
    #[test]
    fn a_fan_of_splinters_becomes_a_delaunay_strip() {
        let k = 12;
        let mut uv: Vec<P2> = (0..=k).map(|i| [i as f64, 0.0]).collect();
        uv.extend((0..=k).rev().map(|i| [i as f64, 1.0]));
        let n = uv.len();
        // The worst legal triangulation: every triangle hangs off vertex 0.
        let mut tris: Vec<[usize; 3]> = (1..n - 1).map(|i| [0, i, i + 1]).collect();
        let constrained: HashSet<(usize, usize)> = (0..n)
            .map(|i| (i.min((i + 1) % n), i.max((i + 1) % n)))
            .collect();

        let before = min_angle(&uv, &tris);
        let count = tris.len();
        refine(&uv, &mut tris, &constrained, &|_| 0);
        let after = min_angle(&uv, &tris);

        assert_eq!(
            tris.len(),
            count,
            "a flip neither adds nor removes a triangle"
        );
        assert!(
            tris.iter()
                .all(|t| orient2d(uv[t[0]], uv[t[1]], uv[t[2]]) > 0.0),
            "every triangle is still counter-clockwise"
        );
        assert!(
            after > 40.0 && after > 5.0 * before,
            "min angle {before:.2}° → {after:.2}°"
        );
    }

    /// The regular polygon, kept as a *negative* result: cocircular points leave the
    /// Delaunay condition with nothing to say, so the mesh must come back untouched.
    /// Nothing is wrong when that happens — it is what the theorem says.
    #[test]
    fn cocircular_points_admit_every_triangulation() {
        // Every integer point on `x² + y² = 25²`, counter-clockwise. Sampling a circle
        // with `cos`/`sin` would *not* do — the rounding leaves the points only nearly
        // cocircular, which is exactly why a cylinder cap does see some flips.
        let uv: Vec<P2> = [
            [25, 0],
            [24, 7],
            [20, 15],
            [15, 20],
            [7, 24],
            [0, 25],
            [-7, 24],
            [-15, 20],
            [-20, 15],
            [-24, 7],
            [-25, 0],
            [-24, -7],
            [-20, -15],
            [-15, -20],
            [-7, -24],
            [0, -25],
            [7, -24],
            [15, -20],
            [20, -15],
            [24, -7],
        ]
        .into_iter()
        .map(|p: [i32; 2]| [p[0] as f64, p[1] as f64])
        .collect();
        let n = uv.len();
        let before: Vec<[usize; 3]> = (1..n - 1).map(|i| [0, i, i + 1]).collect();
        let mut tris = before.clone();
        let constrained: HashSet<(usize, usize)> = (0..n)
            .map(|i| (i.min((i + 1) % n), i.max((i + 1) % n)))
            .collect();
        refine(&uv, &mut tris, &constrained, &|_| 0);
        assert_eq!(
            tris, before,
            "a flip fired on points the incircle test cannot separate"
        );
    }

    /// Flipping must not touch the boundary, or the mesh would stop matching the face.
    #[test]
    fn constrained_edges_survive() {
        let uv: Vec<P2> = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [0.0, 1.0]];
        let mut tris = vec![[0, 1, 2], [0, 2, 3]];
        let constrained: HashSet<(usize, usize)> =
            [(0, 1), (1, 2), (2, 3), (0, 3)].into_iter().collect();
        refine(&uv, &mut tris, &constrained, &|_| 0);
        let edges: HashSet<(usize, usize)> = tris
            .iter()
            .flat_map(|t| (0..3).map(move |k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]))))
            .collect();
        for e in &constrained {
            assert!(edges.contains(e), "constrained edge {e:?} was flipped away");
        }
    }
}
