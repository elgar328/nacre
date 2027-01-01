use super::*;
use crate::planes::WorldNum;
/// Dense plane ids for a face table: `(geom, plane_ix)` where `plane_ix[face]` indexes `geom`.
///
/// **The numbering is monotone in `canon`.** Roots are ranked in increasing order, so
/// `canon[i] < canon[j]` iff `plane_ix[i] < plane_ix[j]` — every comparison, sort and lex-min over
/// plane indices is order-isomorphic to the sparse form. Nothing found in the engine turns out to
/// depend on that (the two candidates — `loop_winding`'s lex-min node and `crossings`' pre-dedup
/// sort — are by coordinate and by set, respectively), but the audit cannot be proved exhaustive
/// over ~175 sites, so the numbering removes the question instead of answering it.
pub(crate) fn dense_planes<N: WorldNum>(
    planes: &[FaceRow<N>],
    canon: &[usize],
) -> (Vec<WorkingPlane<N>>, Vec<ClassIx>, Vec<Handle<Surface>>) {
    // Both kinds densify from the union-find roots: plane classes in root order, cylinder
    // classes by first-seen root — the order their handles were first seen in, since a class's
    // root is its lowest row.
    let mut roots: Vec<usize> = canon
        .iter()
        .enumerate()
        .filter(|&(i, _)| matches!(planes[i], FaceRow::Plane(_)))
        .map(|(_, &c)| c)
        .collect();
    roots.sort_unstable();
    roots.dedup();
    let mut cyl_ix: HashMap<usize, usize> = HashMap::new();
    let plane_ix = canon
        .iter()
        .enumerate()
        .map(|(i, c)| match &planes[i] {
            FaceRow::Plane(_) => ClassIx::Plane(
                roots
                    .binary_search(c)
                    .expect("a class root is in the root set"),
            ),
            FaceRow::Cylinder(_) => {
                let n = cyl_ix.len();
                ClassIx::Cyl(*cyl_ix.entry(*c).or_insert(n))
            }
        })
        .collect();
    let geom = roots
        .iter()
        .map(|&r| {
            let pi = planes[r].plane();
            // `name_stored_ints` puts a moved name in its chain's canonical handedness; an unmoved
            // plane's rows are world rows only because its witness carries no chain.
            debug_assert!(
                pi.rotated || pi.tri_pt3.iter().all(|w| w.chain.is_empty()),
                "an unmoved plane's witness carries a motion chain: {:?}",
                pi.surf
            );
            WorkingPlane {
                base_rat: pi.base_rat,
                world: pi.world.clone(),
                chain_id: chain_id_of(pi.motion),
                name_ints: nacre_judge::predicate::name_stored_ints(
                    pi.name.as_ref(),
                    &pi.tri_pt3,
                    pi.orient_sign,
                ),
                plane: pi.plane,
                surf: pi.surf,
                tri_pt3: pi.tri_pt3.clone(),
                rotated: pi.rotated,
                frame_sign: pi.orient_sign,
                pair_points: Vec::new(),
                pair_lines: Vec::new(),
            }
        })
        .collect();
    // Each cylinder class's representative surface — its root row's — in `ClassIx::Cyl` numbering
    // order, rebuilt from the same map so the two cannot drift.
    let mut cyls: Vec<(usize, Handle<Surface>)> = cyl_ix
        .into_iter()
        .map(|(root, k)| match &planes[root] {
            FaceRow::Cylinder(cf) => (k, cf.surf),
            FaceRow::Plane(_) => unreachable!("a cylinder row's root is a cylinder row"),
        })
        .collect();
    cyls.sort_unstable_by_key(|&(k, _)| k);
    (geom, plane_ix, cyls.into_iter().map(|(_, s)| s).collect())
}

/// **Every lateral row read in its class's statement** — a row whose class root is another row
/// (another handle stating the same surface) is restated in the root's statement
/// ([`CylFaceInfo::restated_in`]); a class on one handle is left as it was collected.
pub(crate) fn restate_in_classes<N: WorldNum>(planes: &mut [FaceRow<N>], canon: &[usize]) {
    for i in 0..planes.len() {
        let root = canon[i];
        if root == i {
            continue;
        }
        let (FaceRow::Cylinder(row), FaceRow::Cylinder(top)) = (&planes[i], &planes[root]) else {
            continue;
        };
        if row.surf == top.surf {
            continue;
        }
        let class = top
            .stated
            .clone()
            .expect("rows class across handles by their statements");
        let FaceRow::Cylinder(row) = &mut planes[i] else {
            unreachable!()
        };
        row.restated_in(&class);
    }
}

/// Whether three `WitnessPoint` are **exactly collinear** (zero-area triangle), decided on their
/// pre-rotation rational `base` coordinates. A rigid rotation preserves collinearity, and three
/// vertices of one solid share a rotation chain, so their bases are comparable; all three
/// coordinate-plane projections of `(b−a)×(c−a)` must vanish (exact `Rat`, no tolerance). An
/// i128 overflow returns `false` (treat as non-collinear): a genuinely-collinear triangle then
/// stays and is at worst rejected, never falsely skipped (which would drop a
/// real crossing — silent-wrong). Unrotated vertices carry `base == coord`, so this is the exact
/// zero-area (collinear) test on the vertices' rotation definitions.
#[cfg(test)]
pub(crate) fn pt3_base_collinear(a: &WitnessPoint, b: &WitnessPoint, c: &WitnessPoint) -> bool {
    let (a, b, c) = (&a.base, &b.base, &c.base);
    let proj_zero = |i: usize, j: usize| -> Option<bool> {
        let det = b[i]
            .checked_sub(a[i])?
            .checked_mul(c[j].checked_sub(a[j])?)?
            .checked_sub(
                b[j].checked_sub(a[j])?
                    .checked_mul(c[i].checked_sub(a[i])?)?,
            )?;
        Some(det.is_nought())
    };
    matches!(
        (proj_zero(1, 2), proj_zero(2, 0), proj_zero(0, 1)),
        (Some(true), Some(true), Some(true))
    )
}

/// Each outer-shell edge with its bound vertices and the two combined-plane
/// indices of its adjacent faces, in first-seen (deterministic) order.
///
/// Every loop of every face is walked, holes included: a hole-ring edge is used
/// once by the holed face's inner loop and once by the neighbouring wall's outer
/// loop, so it too has exactly two incident faces. Walking `outer` before `inner`
/// on each face leaves the order of a hole-free solid untouched.
///
/// The pair is returned as `[usize; 2]`, so no caller can index a third slot: an
/// edge with any other incidence count is a non-manifold shell and rejects here.
#[allow(clippy::type_complexity)]
pub(crate) fn edge_incidence(
    model: &Model,
    solid: Handle<Solid>,
    surf_ix: &HashMap<Handle<Face>, usize>,
) -> Result<Vec<(Handle<Edge>, [Handle<Vertex>; 2], [usize; 2])>, BoolError> {
    let mut order: Vec<Handle<Edge>> = Vec::new();
    let mut map: HashMap<Handle<Edge>, ([Handle<Vertex>; 2], Vec<usize>)> = HashMap::new();
    for sh in solid_shell_handles(model, solid) {
        for &fh in &model.shell(sh).faces {
            let face = model.face(fh);
            let pidx = surf_ix[&fh];
            for he in face_half_edges(face) {
                let bounds = model.edge(he.edge).vertices;
                let entry = map.entry(he.edge).or_insert_with(|| {
                    order.push(he.edge);
                    (bounds, Vec::new())
                });
                entry.1.push(pidx);
            }
        }
    }
    order
        .into_iter()
        .map(|e| {
            let (b, p) = map.remove(&e).unwrap();
            match p[..] {
                [x, y] => Ok((e, b, [x, y])),
                // `validate` calls this `NonManifoldEdge` too, but `boolean` never runs
                // `validate` on its inputs, so the guard stays. No firing test.
                _ => Err(reject(RejectReason::NonManifoldEdge)),
            }
        })
        .collect()
}

/// Every half-edge of a face: its outer loop first, then each hole ring in order.
pub(crate) fn face_half_edges(face: &Face) -> impl Iterator<Item = &HalfEdge> {
    face.outer
        .half_edges
        .iter()
        .chain(face.inner.iter().flat_map(|l| l.half_edges.iter()))
}

/// Union-find root of `x` in `parent` (with path compression) — the one `find` every
/// slice-indexed union-find in this crate asks (the alias table keys points by name and has its
/// own). Which element is the root is the caller's union rule: the plane table
/// below attaches the larger root under the smaller, so its roots are each class's smallest
/// index and the same log replays to the same model.
pub(crate) fn uf_find(parent: &mut [usize], x: usize) -> usize {
    let mut r = x;
    while parent[r] != r {
        r = parent[r];
    }
    let mut c = x;
    while parent[c] != r {
        let next = parent[c];
        parent[c] = r;
        c = next;
    }
    r
}

/// Canonicalize the combined face table by surface: two planes that are the same plane are
/// merged into one class, so a wall of `a` coplanar with a wall of `b` names a **single line** in
/// a shared plane π. Without it a wall and its coplanar twin order against each other as one
/// (`order_along(R, R) == 0`); canonicalizing turns that self-comparison into a real order.
/// Returns `canon` where `canon[i]` is the class root (the smallest index in the class).
///
/// Two truths decide, and nothing else: a shared `Surface` handle (interning made one plane one
/// handle), then [`Judge::planes_coplanar`] between one face per distinct surface (world names,
/// else the exact definitions). The caches — the plane cache's coefficients, the face corners'
/// coordinates — are rounded images, so two different planes can share one exactly, and a merge
/// they vouched for put one solid's wall on another's plane. O(n²) over distinct surfaces.
///
/// Cylinder rows class the same way: a shared handle, then one surface under two statements
/// ([`nacre_exact::CylinderRat::same_surface`] on the rows' own world statements) — the origin's
/// place on the axis, the axis's sign and length and the seam are the statement's, not the
/// surface's. A row with no world statement classes with its own handle alone.
pub(crate) fn plane_classes<N: WorldNum>(jd: &Judge<'_, FaceRow<N>>) -> Vec<usize> {
    let planes = jd.planes;
    let n = planes.len();
    let mut parent: Vec<usize> = (0..n).collect();
    // **Merge by `Surface` handle first, then compare only one face per distinct surface.**
    //
    // Coplanarity is an equivalence, and a shared handle *is* the same plane — exactly, by
    // identity, in O(1). So faces that share one are already one class, and asking the
    // geometric question of each of them separately asks the same question many times.
    //
    // The answer cannot move: union-find's result is the transitive closure of the pairs it was
    // given, and a class's root stays its minimum index, so dropping *redundant* pairs leaves
    // the partition and its roots alone. No tolerance is involved — a shared handle is identity.
    //
    // **Measured, and smaller than the pair count suggests.** On the 80-fin fold's largest
    // boolean, 406 faces carry 172 distinct surfaces: 82,215 pairs become 14,706, and over the
    // fold 7.52M become 2.30M — 3.3x fewer. But the scan only got ~1.4x faster (0.96s → 0.69s
    // over the fold, ~1.03x end to end), because **the pairs this drops are the cheapest ones**:
    // each was answered by a handle comparison, the cheapest test there is. What is left is the
    // geometrically distinct pairs, which are the ones that were expensive all along. Counting
    // removed operations overstates the saving whenever the removed ones are the cheap ones.
    let mut rep: HashMap<Handle<Surface>, usize> = HashMap::new();
    let mut reps: Vec<usize> = Vec::new();
    for (i, row) in planes.iter().enumerate() {
        let FaceRow::Plane(p) = row else { continue };
        match rep.get(&p.surf) {
            Some(&r) => {
                let (ri, rj) = (uf_find(&mut parent, r), uf_find(&mut parent, i));
                if ri != rj {
                    parent[ri.max(rj)] = ri.min(rj);
                }
            }
            None => {
                rep.insert(p.surf, i);
                reps.push(i);
            }
        }
    }

    // Cylinders: the same two steps. A plane and a cylinder never share a handle, so one map
    // serves both kinds; the pairs asked are cylinder against cylinder.
    let mut cyl_reps: Vec<(usize, &nacre_exact::Cylinder<N>)> = Vec::new();
    for (i, row) in planes.iter().enumerate() {
        let FaceRow::Cylinder(cf) = row else { continue };
        match rep.get(&cf.surf) {
            Some(&r) => parent[i] = r,
            None => {
                rep.insert(cf.surf, i);
                let Some(own) = &cf.stated else { continue };
                if let Some(&(r, _)) = cyl_reps.iter().find(|(_, d)| d.same_surface(own)) {
                    parent[i] = r;
                } else {
                    cyl_reps.push((i, own));
                }
            }
        }
    }

    for a in 0..reps.len() {
        for b in (a + 1)..reps.len() {
            let (i, j) = (reps[a], reps[b]);
            if jd.planes_coplanar(i, j) {
                let (ri, rj) = (uf_find(&mut parent, i), uf_find(&mut parent, j));
                if ri != rj {
                    // Attach the larger root under the smaller so a class's root is its min index.
                    parent[ri.max(rj)] = ri.min(rj);
                }
            }
        }
    }
    (0..n).map(|i| uf_find(&mut parent, i)).collect()
}
