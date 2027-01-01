use super::*;
use crate::planes::WorldNum;
/// Merge every group of coplanar, same-facing result faces into one face per connected piece — the
/// first half of the mandatory post-boolean defeature; the second, dissolving straight-angle
/// vertices ([`dissolve_straight_angles`]), runs once the lateral faces are in the list too
/// (`arrangement::whole_result_faces`).
///
/// **Erase the interior, do not stitch the exterior.** When two faces become one region the boundary
/// between them stops being a boundary, so the merge is: take every directed ring edge in the group,
/// drop the ones that appear as an opposed pair (`a→b` together with `b→a`), and re-thread what is
/// left. Nothing has to be spliced, which is what lets one rule cover every way the pieces can meet
/// — sharing an edge, a hole filled exactly by a neighbour, a hole filled by *several* neighbours,
/// and any chain of those (one erase settles them all at once). Stitching loops instead has to
/// special-case "exactly two hole-free faces across one edge" and leaves the rest unmerged — a
/// flush tool cap would stay two faces forever.
///
/// A group is one plane class, one outward direction, one `flip` — mixing any of those would fold
/// material the wrong way — split further into **edge-connected components**, because faces that
/// merely lie on the same plane without touching must each survive on their own.
///
/// Reused, not reinvented: `canon` for coplanarity, `n_out.dot > 0` for facing,
/// [`combinatorics::loop_winding`] to tell an outer ring from a hole, [`combinatorics::point_in_ring`] to give
/// each hole its owner — the same two exact predicates `arrangement::nest_cells` uses for the same
/// question, neither of which reads a coordinate.
///
/// **An edge is interior only if no other face uses it** — `others` are the result's faces this
/// pass does not merge (the laterals), counted among each edge's users and never grouped or
/// returned. Two bodies standing on one floor either side of a tangent ruling, each lateral ending
/// on the line from its own side, put four faces on that edge: the floor's two pieces bound
/// different material there and stay two faces.
///
/// Abstains rather than guesses — the group is emitted as it came — where two faces claim one side
/// of an edge, where an opposed pair is ambiguous, or where the cyclic order at a node the region
/// passes twice cannot be read ([`merge_component`]).
pub(crate) fn unify_coplanar_faces<N: WorldNum>(
    faces: Vec<LocalFace>,
    others: &[LocalFace],
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<Vec<LocalFace>, BoolError> {
    let n = faces.len();
    // One plane class, one flip.
    //
    // No outward-direction component and no `canon` lookup in the key: `plane_idx` names a plane,
    // so its class is itself, and an outward component's dot product is `|n|² > 0` — identically
    // true. `flip` is in the key, and `assemble_fuse_cut` derives a result face's `Orientation`
    // from exactly `(the plane's frame, flip)`, so two faces in one group orient the same way by
    // construction.
    let group_key = |lf: &LocalFace| -> (usize, bool) { (lf.surf.plane(), lf.flip) };

    // Edge-connected components within a group.
    let mut comp: Vec<usize> = (0..n).collect();
    let mut carriers: HashMap<NodeEdge, Vec<usize>> = HashMap::new();
    for (fi, lf) in faces.iter().enumerate() {
        // Holes count here too: a tool cap sitting flush inside another face touches it only
        // along that hole, so leaving `inner` out would put the two in different components and
        // nothing would merge at all.
        for ring in lf.poly_rings() {
            for t in 0..ring.len() {
                carriers.entry(NodeEdge::of(ring, t)).or_default().push(fi);
            }
        }
    }
    // The edges a face this pass does not merge uses (the laterals): on one of them a third face
    // stands.
    let lateral_edges: HashSet<NodeEdge> = others
        .iter()
        .flat_map(LocalFace::poly_rings)
        .flat_map(|ring| (0..ring.len()).map(move |t| NodeEdge::of(ring, t)))
        .collect();
    // **Joined only across an edge exactly two faces use** — the merge erases the edges it joins
    // across, and an edge another face also uses must stay. That is not `face_components`' rule,
    // which joins faces bounding one material round any edge: the floor under two wings that meet
    // along a knife is two faces of one body, and the knife is an edge of all four
    // (`arrangement::knife_parts`). Erasing it would lay one face under both wings.
    for (e, fs) in &carriers {
        if let [a, b] = fs[..]
            && !lateral_edges.contains(e)
            && group_key(&faces[a]) == group_key(&faces[b])
        {
            let (ri, rj) = (uf_find(&mut comp, a), uf_find(&mut comp, b));
            if ri != rj {
                comp[ri] = rj;
            }
        }
    }
    // **A circle joins two faces too, and it is the only fact that says so.** A cap disk's
    // boundary is a `Bound::Circle` with **no nodes at all** (the arrangement's `bound_of`: "a
    // circle cell has no nodes — its boundary is the cylinder class itself"), so the edge table
    // above cannot see it and the disk sits alone in its own component. What connects it to the
    // face it lies in is that the other one holds *the same cylinder class* as a hole — and one
    // plane class with one cylinder class names **one circle**, so that coincidence is adjacency.
    // No position test is needed, which is why this is a table lookup and not a predicate.
    let mut circle_outer: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut circle_hole: HashMap<usize, Vec<usize>> = HashMap::new();
    for (fi, lf) in faces.iter().enumerate() {
        if let Bound::Circle { cyl } = lf.outer {
            circle_outer.entry(cyl).or_default().push(fi);
        }
        for b in &lf.inner {
            if let Bound::Circle { cyl } = b {
                circle_hole.entry(*cyl).or_default().push(fi);
            }
        }
    }
    for (cyl, outs) in &circle_outer {
        let Some(ins) = circle_hole.get(cyl) else {
            continue; // a disk whose circle no member holds as a hole: nothing to join
        };
        for (&o, &i) in outs.iter().flat_map(|o| ins.iter().map(move |i| (o, i))) {
            if group_key(&faces[o]) == group_key(&faces[i]) {
                let (ri, rj) = (uf_find(&mut comp, o), uf_find(&mut comp, i));
                if ri != rj {
                    comp[ri] = rj;
                }
            }
        }
    }

    // Group members by component, in face order so the result is replay-stable.
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n];
    for fi in 0..n {
        let r = uf_find(&mut comp, fi);
        members[r].push(fi);
    }

    let mut merged: Vec<LocalFace> = Vec::new();
    let mut kept: Vec<Option<LocalFace>> = faces.into_iter().map(Some).collect();
    for mem in &members {
        if mem.len() < 2 {
            continue; // nothing to merge; the face (if any) is emitted as-is below
        }
        // A face whose **outer** bound is curved contributes no node edge, so the re-threading
        // below has nothing of it to thread. A **disk whose circle another member holds as a
        // hole** is an interior seam `merge_component` erases; a **disk whose circle no member
        // holds** is the merged region's own outer bound, which `merge_component` states as a
        // circle (a boss's cap that a pin's disk fills at its hole — left unmerged, the cut of a
        // stacked pin has the pin's seam vertex naming a cylinder
        // the result has no face on, `VertexNamesAbsentSurface`, measured). What still cannot be
        // threaded is a lateral's whole rim (no plane face carries one); spelling it keeps "a rim
        // never merges" an *invariant* rather than an accident of which producer exists.
        //
        // Merging is a **correctness** matter, not tidiness: unmerged, the corners on the erased
        // boundary stay corners, keep naming a surface the result drops, and the assembly refuses
        // the whole boolean (`VertexNamesAbsentSurface`, measured on both the contact fuse and the
        // contact cut).
        if mem.iter().any(|&fi| {
            kept[fi]
                .as_ref()
                .is_some_and(|lf| matches!(lf.outer, Bound::Rim { .. } | Bound::Piece { .. }))
        }) {
            continue;
        }
        let group: Vec<&LocalFace> = mem
            .iter()
            .map(|&fi| kept[fi].as_ref().expect("member present"))
            .collect();
        // Abstention: the group's faces are emitted as-is — the whole-result judgement
        // (`self_touch_reject`, run before any cell is minted) owns what the shape is named for.
        let Some(rings) = merge_component(&group, jd, cyls)? else {
            continue;
        };
        let (plane_idx, flip) = (group[0].surf.plane(), group[0].flip);
        merged.extend(rings.into_iter().map(|(outer, inner)| LocalFace {
            surf: crate::planes::ClassIx::Plane(plane_idx),
            outer,
            inner,
            flip,
        }));
        for &fi in mem {
            kept[fi] = None;
        }
    }
    let mut out: Vec<LocalFace> = kept.into_iter().flatten().collect();
    out.extend(merged);
    Ok(out)
}

/// A ring's directed edges **with the carrier each rides**.
fn ring_edges_walled(ring: &Ring) -> impl Iterator<Item = ((NodeId, NodeId), Wall)> + '_ {
    (0..ring.len()).map(move |i| {
        (
            (ring.nodes[i], ring.nodes[(i + 1) % ring.len()]),
            ring.walls[i],
        )
    })
}

/// An outer bound with the bounds that belong to it — what one merged region looks like before it
/// becomes a `LocalFace`. The inner side is [`Bound`] rather than [`Ring`] because a member's
/// **circle** hole rides through the merge (a bore under a plate the merge is unifying); it has
/// no nodes, so it is carried rather than re-threaded. The outer is a [`Bound`] too: a region whose
/// boundary is a member's whole circle (a boss cap whose pin hole the pin's disk filled) has no
/// ring to thread either, and is stated as the circle it is.
type RegionRings = (Bound, Vec<Bound>);

/// One edge-connected group → its faces after erasing the interior boundary: each outer ring with
/// the bounds that belong to it — ring holes re-threaded, circle holes carried.
///
/// `Ok(None)` is **abstention**: two of the group's faces claim the same directed edge (they
/// overlap rather than tile), an opposed pair is ambiguous, a circle has more than one owner, or
/// the cyclic order at a node left with two ways out cannot be read. The caller emits the group
/// as-is. A node left with two ways out is not itself a reason: the merged region passes that
/// point twice — a face pinched there — and the walk takes the way that keeps the region on its
/// left (step 3). A region that only *touches itself* there threads too, and is the whole-result
/// judgement's to name: the 45° fold arrives here and leaves as `SelfTouchingResult`. So does an
/// edge the group walks both ways that another face uses too — two floors joined elsewhere on
/// their plane and meeting on a tangent ruling the laterals end on: erased, the laterals' edge lies
/// inside the merged floor, which the self-touch verdict names with the line as its witness.
/// Abstaining there instead leaves the floors as two faces of one plane, which the straight-angle
/// pass refuses by a name that says nothing of the touch (measured).
///
/// **Why abstaining is safe is not "merging is only tidiness"** — the contact fuse refutes
/// that: unmerged coplanar faces leave the corners on a
/// dropped wall naming a plane the result has no face on, and the assembly refuses the whole
/// boolean. What makes abstention safe is narrower: emitting the group as-is leaves the pipeline
/// exactly where it would stand *without this pass*, so nothing can come out of it that would not
/// have come out without the pass at all. The whole-result judgements ([`self_touch_reject`],
/// the closed-shell guard, the every-vertex-named-by-its-faces check) then name the shape with
/// their own sentences — and with a witness, which a capability name raised from here has none
/// of.
fn merge_component<N: WorldNum>(
    group: &[&LocalFace],
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
) -> Result<Option<Vec<RegionRings>>, BoolError> {
    // 1. Collect directed edges **with their walls in the key**: between one pair of pierce
    //    vertices a chord and an arc — or two complementary arcs — are *different edges*, and
    //    a node-pair key made them collide (measured: the flush half-disk pair abstained here
    //    and shipped a stated plane-self edge for the whole-result guard to refuse).
    let mut cnt: HashMap<((NodeId, NodeId), Wall), usize> = HashMap::new();
    for lf in group {
        for ring in lf.poly_rings() {
            for (e, wall) in ring_edges_walled(ring) {
                *cnt.entry((e, wall)).or_insert(0) += 1;
            }
        }
    }
    // 2a. First pass: erase exact interior pairs — the same edge walked back with the
    //     **reversed carrier** (`Wall::reversed`: the same arc back flips `ccw`, the
    //     complementary arc keeps it, which is what tells the curved twins apart; a plane
    //     wall is direction-blind). Erased 1:1 by `min` of the two multiplicities, never by
    //     fiat.
    let snapshot: Vec<((NodeId, NodeId), Wall)> = cnt.keys().copied().collect();
    let mut visited: HashSet<((NodeId, NodeId), Wall)> = HashSet::new();
    for k in snapshot {
        if !visited.insert(k) {
            continue;
        }
        let ((a, b), w) = k;
        let rk = ((b, a), w.reversed());
        visited.insert(rk);
        let c1 = cnt.get(&k).copied().unwrap_or(0);
        let c2 = cnt.get(&rk).copied().unwrap_or(0);
        let m = c1.min(c2);
        if m > 0 {
            if c1 == m {
                cnt.remove(&k);
            } else {
                cnt.insert(k, c1 - m);
            }
            if c2 == m {
                cnt.remove(&rk);
            } else {
                cnt.insert(rk, c2 - m);
            }
        }
    }
    // **Two faces claiming one side is an abstention, not a refusal**: this guard protects *the
    // merge*, not the result. Emitting the group as-is leaves the pipeline exactly where it would stand without
    // this cleaning pass, and the whole-result judgements (`self_touch_reject`, the closed-shell
    // guard, `check_result_topology`'s plane-self edge guard) name the shape with their own
    // sentences — and with a witness. Asked **carrier-aware and after the exact erase**, so a
    // chord and an arc sharing a direction (the flush pair) are not a collision.
    if cnt.values().any(|&c| c > 1) {
        return Ok(None);
    }
    // (A "carried three or more times" check is not here: counting *distinct directed keys* per
    // node pair, of which there are at most two, it could never fire.)
    //
    // 2b. Second pass, wall-agnostic and **plane-only**: a pencil alias — one line under two
    //     of its planes' names — arrives opposed with two different plane walls and stays
    //     interior exactly as it always was. Only a 1:1 singleton pair may erase; an opposed
    //     *curved* leftover is not the same edge (complementary arcs) and stays a boundary;
    //     any multiplicity across an opposed pair is ambiguous and the merge abstains.
    let mut by_dir: HashMap<(NodeId, NodeId), Vec<Wall>> = HashMap::new();
    for k in cnt.keys() {
        by_dir.entry(k.0).or_default().push(k.1);
    }
    let mut erased: HashSet<(NodeId, NodeId)> = HashSet::new();
    for (&e, ws) in &by_dir {
        let re = (e.1, e.0);
        if erased.contains(&e) || erased.contains(&re) {
            continue;
        }
        let Some(rws) = by_dir.get(&re) else {
            continue;
        };
        if ws.len() == 1
            && rws.len() == 1
            && matches!(ws[0], Wall::Plane(_))
            && matches!(rws[0], Wall::Plane(_))
        {
            erased.insert(e);
            erased.insert(re);
        } else if ws.len() != 1 || rws.len() != 1 {
            return Ok(None); // multiplicity across an opposed pair: ambiguous
        }
        // An opposed 1:1 with a curved wall on either side is two different edges — both stay
        // boundaries and thread below. (A ruling piece opposed to a plane segment of the same
        // recorded line would be one edge; measured, no such pair reaches here in the suite or
        // the census.)
    }
    // 3. Re-thread what survives, keeping the material on the left. Each surviving directed edge
    //    is collected in ring order, so the walk below is the same on every replay; the wall rides
    //    with the step, so the threaded cycle never re-derives a carrier from node names.
    let wc = group[0].surf.plane();
    type Key = ((NodeId, NodeId), Wall);
    // Each node's way out, and — for the rare node left with a second — all of them, in ring
    // order.
    let mut next: HashMap<NodeId, Key> = HashMap::new();
    let mut more: HashMap<NodeId, Vec<Key>> = HashMap::new();
    for ring in group.iter().flat_map(|lf| lf.poly_rings()) {
        for k in ring_edges_walled(ring) {
            if cnt.contains_key(&k) && !erased.contains(&k.0) {
                match next.entry(k.0.0) {
                    std::collections::hash_map::Entry::Vacant(e) => {
                        e.insert(k);
                    }
                    std::collections::hash_map::Entry::Occupied(e) => {
                        more.entry(k.0.0).or_insert_with(|| vec![*e.get()]).push(k);
                    }
                }
            }
        }
    }
    let ways_out = |v: NodeId| -> Option<&[Key]> {
        more.get(&v)
            .map(Vec::as_slice)
            .or_else(|| next.get(&v).map(std::slice::from_ref))
    };
    // **A node left with two ways out is a point the region passes twice** — a face pinched
    //    there, or a hole touching the outer at a vertex, which is the same face. The next edge is
    //    the one bounding the sector the walk arrived in: with the region on the left of travel
    //    (step 4 reads an outer ring as winding +1 in `wc`'s frame), the first way out clockwise
    //    from the edge it came in on (`combinatorics::way_out`) — the cyclic order the
    //    arrangement's own cell walk reads. Asked only at such a node, so a group with none threads as a
    //    sequence of single steps. A node whose order cannot be read leaves the group as it is
    //    (the abstention above).
    // The edge as the ring that carries it states it — looked up only at such a node.
    let edge_of = |k: &Key| -> Option<combinatorics::RingEdge<N>> {
        group
            .iter()
            .flat_map(|lf| lf.poly_rings())
            .find_map(|ring| {
                let i = ring_edges_walled(ring).position(|e| e == *k)?;
                ring.edges(jd, cyls, Some(wc)).ok()?.get(i).cloned()
            })
    };
    let mut starts: Vec<NodeId> = next.keys().copied().collect();
    starts.sort_unstable();
    let mut used: HashSet<Key> = HashSet::new();
    let mut cycles: Vec<Ring> = Vec::new();
    for node in starts {
        for &start in ways_out(node).unwrap_or_default() {
            if used.contains(&start) {
                continue;
            }
            let (mut nodes, mut walls) = (Vec::new(), Vec::new());
            let mut cur = start;
            loop {
                used.insert(cur);
                nodes.push(cur.0.0);
                walls.push(cur.1);
                let v = cur.0.1;
                let ways = ways_out(v).ok_or_else(|| reject(RejectReason::CoplanarMerge))?;
                let step = if let [only] = ways {
                    *only
                } else {
                    let Some(chosen) = (|| {
                        let back = combinatorics::dir_at(jd, cyls, wc, &edge_of(&cur)?, v)
                            .ok()?
                            .reversed();
                        let mut dirs = Vec::with_capacity(ways.len());
                        for w in ways {
                            dirs.push(combinatorics::dir_at(jd, cyls, wc, &edge_of(w)?, v).ok()?);
                        }
                        Some(ways[combinatorics::way_out(jd, wc, &back, &dirs).ok()?])
                    })() else {
                        return Ok(None);
                    };
                    chosen
                };
                if step == start {
                    break;
                }
                if used.contains(&step) {
                    return Err(reject(RejectReason::CoplanarMerge)); // walk re-entered another cycle
                }
                cur = step;
            }
            // The floor every ring reader shares ([`combinatorics::ring_floor`]) — one arc from
            // a node back to itself is what a cap merges back to under a wedge whose apex is on
            // its rim.
            let self_loop = nodes.len() == 1 && matches!(walls[0], Wall::Arc { .. });
            let floor = combinatorics::ring_floor(
                walls.iter().any(|w| matches!(w, Wall::Arc { .. })),
                self_loop,
            );
            if nodes.len() < floor {
                return Err(reject(RejectReason::CoplanarMerge));
            }
            cycles.push(Ring::new(nodes, walls));
        }
    }
    // 4. Winding tells an outer ring from a hole; the plane is the frame both are read in.
    // (`plane_idx` names a plane, so there is nothing to fold first.)
    let mut outers: Vec<Ring> = Vec::new();
    let mut holes: Vec<Ring> = Vec::new();
    for cyc in cycles {
        // Built from the walls the cycle carries, not from the node names, which break the
        // merge at a four-plane concurrency: a canonical name need not mention the plane its edge
        // rides, and two names can share nothing but `wc`.
        let ring = cyc.edges(jd, cyls, Some(wc))?;
        match combinatorics::loop_winding(jd, cyls, wc, &ring)? {
            1 => outers.push(cyc),
            -1 => holes.push(cyc),
            _ => return Err(reject(RejectReason::CoplanarMerge)),
        }
    }
    // **A circle another member holds as its own outer bound is not a hole — it is the seam
    // between the two, and merging erases it.** That is the disk-into-face case: the face around
    // it holds the circle as a hole, the disk *is* the circle, and the merged region is simply the
    // face without it. Erasing here rather than in the caller keeps one rule in one place, and
    // costs the owner search below one question fewer.
    //
    // **A circle no member holds as a hole is a region's outer bound**: the disk it
    // bounds joined the group through its *own* holes (a boss cap whose pin hole the pin's disk
    // fills) or through node edges inside it, and what is left after the seams are erased is a
    // region bounded by that circle — stated as the circle, with no ring to thread.
    //
    // Exactly one outer per circle, and at most one hole, or this abstains: two disks on one
    // circle (coincident faces) or a circle held as a hole twice is a shape this pass does not
    // arrange, and the whole-result judgements name it with their own sentences.
    let mut erased: Vec<usize> = Vec::new();
    let mut disk_outers: Vec<usize> = Vec::new();
    {
        let mut outer_of: HashMap<usize, usize> = HashMap::new();
        for lf in group {
            if let Bound::Circle { cyl } = lf.outer {
                *outer_of.entry(cyl).or_insert(0) += 1;
            }
        }
        for (&cyl, &outers) in &outer_of {
            let holes = group
                .iter()
                .flat_map(|lf| lf.inner.iter())
                .filter(|b| matches!(b, Bound::Circle { cyl: c } if *c == cyl))
                .count();
            match (outers, holes) {
                (1, 1) => erased.push(cyl),
                (1, 0) => disk_outers.push(cyl),
                _ => return Ok(None),
            }
        }
    }
    // In class order, so the result is replay-stable whatever the table's iteration order.
    disk_outers.sort_unstable();
    if outers.is_empty() && disk_outers.is_empty() {
        return Err(reject(RejectReason::CoplanarMerge)); // everything erased: not a region
    }
    // 5. Each hole belongs to the outer bound that contains it — the same question `nest_cells`
    //    asks of the arrangement's cells, answered by the same predicates.
    let mut faces: Vec<RegionRings> = outers
        .into_iter()
        .map(|o| (Bound::Ring(o), Vec::new()))
        .chain(
            disk_outers
                .into_iter()
                .map(|cyl| (Bound::Circle { cyl }, Vec::new())),
        )
        .collect();
    for hole in holes {
        // Every node is a probe, not just the first: which vertex can cast a clear ray is a fact
        // about that vertex, and settling for `nodes[0]` is what lost whole bands of rotation
        // angles here. `nesting::cell_inside` holds that retry now — one witness list walked to
        // the end — for this caller and the arrangement's alike.
        let mut owner = None;
        for (i, (outer, _)) in faces.iter().enumerate() {
            // A region bounded by a **circle** asks the disk's question of the hole's nodes —
            // the one `nest_cells` asks of a ring under a disk.
            let outer = match outer {
                Bound::Ring(o) => o,
                Bound::Circle { cyl } => {
                    let hole_edges = hole.edges(jd, cyls, Some(wc))?;
                    // The same engine the arrangement's nesting asks, through the same
                    // door.
                    if crate::nesting::cell_inside(
                        jd,
                        cyls,
                        wc,
                        crate::nesting::Cell::Ring(&hole_edges),
                        crate::nesting::Cell::Disk(&cyls[*cyl].def),
                    )? {
                        if owner.is_some() {
                            // Two outers hold this hole: the joined regions overlap.
                            return Err(reject(RejectReason::CoplanarMerge));
                        }
                        owner = Some(i);
                    }
                    continue;
                }
                Bound::Rim { .. } | Bound::Piece { .. } => return Ok(None),
            };
            let ring = outer.edges(jd, cyls, Some(wc))?;
            // A mixed outer takes the rational road - the (None, None) arm of the
            // arrangement's `cell_in_cell`, mirrored: each rational node of the hole is
            // a probe against the mixed walk, then each pierce corner by its ray, and the
            // vocabulary is that arm's — a list that ran out is `NoClearRay`. It has no
            // population today (0 raises at this site); named so the first arrives under
            // the right word.
            // The rational road serves a mixed outer **and a hole with no three-plane corner**
            // (a slot's stadium, four tangent corners and nothing else): its witnesses
            // are the hole's rational corners, pierce ones included
            // (`combinatorics::pierce_coords_rat`). Handing an empty probe list to the ray road
            // would say `NoClearRay` for a ray never cast; the engine names an empty offer
            // `RingHasNoWitness` and an exhausted one `NoClearRay`, which are different facts.
            // The same engine the arrangement's nesting asks — one rule, one set of
            // witnesses.
            let hole_edges = hole.edges(jd, cyls, Some(wc))?;
            // A hole and an outer of one coplanar group can share a node — they are pieces of one
            // boundary — so «share a node ⇒ not comparable» is not this road's rule, and the engine
            // does not carry it (it stays in the arrangement's own adapter, where it has always
            // been). Here the question is only whether the hole sits in this outer.
            let hit = crate::nesting::cell_inside(
                jd,
                cyls,
                wc,
                crate::nesting::Cell::Ring(&hole_edges),
                crate::nesting::Cell::Ring(&ring),
            )?;
            if hit {
                if owner.is_some() {
                    // Two outers hold this hole: the joined regions overlap.
                    return Err(reject(RejectReason::CoplanarMerge));
                }
                owner = Some(i);
            }
        }
        faces[owner.ok_or_else(|| reject(RejectReason::CoplanarMerge))?]
            .1
            .push(Bound::Ring(hole));
    }
    // **The members' circle holes ride through.** A circle has no nodes, so the re-threading
    // above cannot see it, and without this loop the hole drops and the shell opens (measured).
    // **True of nodes, with a consequence that does not follow**: "no node" is
    // not "no boundary point that can be named" — a circle
    // has four exact ones — its rim over the cylinder's own unit frame. The kernel already mints
    // that very point as a seam vertex; what the arrangement drops is the node, not the point.
    // **The engine's precondition holds here too, for a different reason**: these bounds are
    // faces of one *valid* solid lying on one plane, so no two of their loops cross — a crossing
    // would be a self-intersection the solid does not have.
    //
    // Which merged region owns a circle is a **question, not a fact about counts**: the group can
    // come apart into several outer rings, so the disk is tested against each through the engine
    // (`nesting::cell_inside` — the same door the arrangement's own nesting uses, which is also
    // where the converse a centre alone cannot give lives). None, or more than one, is refused
    // rather than guessed.
    let mut circles: Vec<usize> = group
        .iter()
        .flat_map(|lf| lf.inner.iter())
        .filter_map(|b| match b {
            Bound::Circle { cyl } => Some(*cyl),
            _ => None,
        })
        .collect();
    circles.sort_unstable();
    // One rim belongs to one face; a duplicate would make the mint count one face twice.
    circles.dedup();
    circles.retain(|c| !erased.contains(c));
    for cyl in circles {
        let def = &cyls[cyl].def;
        let mut owner = None;
        for (i, (outer, _)) in faces.iter().enumerate() {
            // A ring outer is asked by the disk's witnesses; a circle outer by the two disks' own
            // question ([`crate::nesting::disk_in_disk`]).
            let inside = match outer {
                Bound::Ring(o) => {
                    let ring = o.edges(jd, cyls, Some(wc))?;
                    crate::nesting::cell_inside(
                        jd,
                        cyls,
                        wc,
                        crate::nesting::Cell::Disk(def),
                        crate::nesting::Cell::Ring(&ring),
                    )?
                }
                Bound::Circle { cyl: oc } => {
                    crate::nesting::disk_in_disk(jd, wc, def, &cyls[*oc].def)?
                }
                Bound::Rim { .. } | Bound::Piece { .. } => return Ok(None),
            };
            if inside {
                if owner.is_some() {
                    return Err(reject(RejectReason::CoplanarMerge));
                }
                owner = Some(i);
            }
        }
        let owner = owner.ok_or_else(|| reject(RejectReason::CoplanarMerge))?;
        // …and it must be in the region's **material**, not in one of its holes. No producer
        // makes a hole inside a hole today; asking is one call, and assuming is the shape that
        // answers about geometry that is not there.
        for hole in faces[owner].1.iter() {
            if let Some(h) = hole.ring() {
                let ring = h.edges(jd, cyls, Some(wc))?;
                if crate::nesting::cell_inside(
                    jd,
                    cyls,
                    wc,
                    crate::nesting::Cell::Disk(def),
                    crate::nesting::Cell::Ring(&ring),
                )? {
                    return Err(reject(RejectReason::CoplanarMerge));
                }
            }
        }
        faces[owner].1.push(Bound::Circle { cyl });
    }
    Ok(Some(faces))
}

/// Drop straight-angle vertices: a node whose only two neighbours across **all** rings continue
/// along the same line.
///
/// **The test is the two incident edges' walls**, which the rings carry — not combinatorial on
/// the names ("the node is on a line iff some pair of its planes is shared by both neighbours"),
/// which is sound only while every vertex lies on exactly three planes. The walls say it
/// outright — equal walls, or one line in two spellings ([`combinatorics::SharedLines`]: a ruling
/// piece along a lateral and a plane segment past its cap, where the gate recorded the plane pair's
/// line on that cylinder; on a lateral face, a chart station's ruling and the tangent wall's own).
/// Measured over the `nacre-ops` suite, per call and node: two spellings meet at a node 1,455 times
/// — 1,239 in the whole result's pass (120 of them two rulings on a lateral), 216 in the
/// per-solid one — and the node drops 702 times (the rest a third neighbour or another face's bend
/// keeps); the census meets them once, and keeps the node.
///
/// Dropping from every incident ring at once keeps a vertex that is a real corner somewhere
/// (degree > 2), which is what stops a T-junction from opening.
///
/// **Arc-bearing rings flow through here, and the carrier keeps equality honest**.
/// With one sentinel wall for every arc, two *consecutive arcs* would compare as "same wall" and
/// the pierce vertex between them would dissolve. `Wall`'s derived equality rules that out: arcs
/// of different circles, or of one circle in different directions, compare unequal. The one pair
/// still equal — two *same-direction* arcs of one
/// circle — is the pair for which "no turn" is geometrically true on this face, so equality
/// answers right there too; a crossing at such a vertex is kept by the other faces' rings
/// (degree > 2), the function's own rule. The pair is a tool resting on a cap across its rim: the
/// cap class splits the rim at the tool's planes, a Cut merges the cap back, and those nodes
/// dissolve here, from the cap's ring and the lateral's at once — which is why the assembly reads
/// the result's rims off these faces afterwards (`draft::held_rims`), not off the split.
///
/// **A ring of one piece of two cylinders' curve keeps its node** — a loop of an eight, back to the
/// point the curve crosses itself at. Its one wall reads as no turn there, and a ring left with no
/// node is kept where its face has no whole spelling of it, as a rim has.
///
/// **The whole result is one call, its laterals in it** (`arrangement::whole_result_faces`),
/// because the rule is about every ring through a node. Over the plane faces alone it would still
/// hold at a rim — a lateral turns at a rim node only where a ruling ends there, and the cap's arc
/// gives that node a neighbour off the ruling's line — but not along a ruling: a flat that ends on
/// a lateral along a ruling another class's crossings split runs straight through the split's
/// nodes, the lateral's ruling edge keeps them, and the edge between is used once.
///
/// **Lateral faces participate, keyed by their own class** (the label's miss-first cell).
/// Both callers hand over laterals — the whole result's, and the per-solid caller every face of a
/// group — and the wall key is `(node, ClassIx)` rather than a plane index, so a curved face
/// compares its walls in its own key space. The drop proposition is the same sentence there: two
/// ruling edges on one wall are collinear exactly as two plane edges are, two same-direction arcs of one
/// circle are smooth continuation, and a cusp (the `ccw` flip) lands in `bent`. A rim circle
/// divided only by another solid's T-nodes dissolves whole — a box standing across a cylinder's
/// cap, cut away, leaves the cap a disk again — and closes as the whole circle it is (below). One
/// risk is *recorded*: a merged arc can exceed a half circle, which the edge key's CCW twin rule
/// and `mass_props` read — the crossing census's exact-volume assertions are the standing
/// measurement of that contract. (The whole-circle arms merge no arc: a ring either keeps two
/// nodes or more, or closes.)
///
/// **Run until nothing drops.** The two faces of one edge can be cut at different points of it, and a
/// node both are cut at then has a third neighbour until the one only one of them is cut at is gone.
/// Every pass but the last drops a node, so it ends.
pub(crate) fn dissolve_straight_angles(
    out: &mut [LocalFace],
    which: &[usize],
    shared: &combinatorics::SharedLines,
) {
    let mut bent = HashSet::new();
    while dissolve_pass(out, which, shared, &mut bent) {}
}

/// One pass of [`dissolve_straight_angles`]; whether it dropped a node. A node a face bends at goes
/// into `bent` and is kept by every later pass: a merged edge spelled by its plane pair no longer
/// says which way it runs, so a turn back at its end would read as one line then.
fn dissolve_pass(
    out: &mut [LocalFace],
    which: &[usize],
    shared: &combinatorics::SharedLines,
    bent: &mut HashSet<NodeId>,
) -> bool {
    // The walls are per `(node, face plane)`. Globally they cannot be: the two result faces
    // that share a 3D edge each ride *the other's* plane as their wall, so a node in the middle of
    // that edge always sees two walls overall and would never dissolve. On each face separately it
    // sees one, which is exactly "the ring runs straight through here".
    // Per node: its neighbours, and whether any face bends there. `first_wall` remembers one wall
    // per `(node, face)` and `bent` records the first disagreement — flat maps, because a nested
    // one per node costs more than the whole pass is worth (measured: 4% of a fold).
    let mut nbrs: HashMap<NodeId, HashSet<NodeId>> = HashMap::new();
    let mut first_wall: HashMap<(NodeId, ClassIx), Wall> = HashMap::new();
    // «One line» is not transitive — a plane wall is one line with a ruling piece walked either
    // way, while the two pieces walked opposite ways are a cusp — so a key that meets a second,
    // different wall keeps every wall it meets and asks each new one against all of them. Equal
    // walls, the common case, never reach this map.
    let mut more_walls: HashMap<(NodeId, ClassIx), Vec<Wall>> = HashMap::new();
    for &fi in which {
        let lf = &out[fi];
        for ring in lf.poly_rings() {
            let k = ring.len();
            for i in 0..k {
                let (a, b) = (ring.nodes[i], ring.nodes[(i + 1) % k]);
                nbrs.entry(a).or_default().insert(b);
                nbrs.entry(b).or_default().insert(a);
                for nd in [a, b] {
                    if matches!(ring.walls[i], Wall::Piece { .. }) && shared.keeps(nd) {
                        bent.insert(nd);
                    }
                    match first_wall.entry((nd, lf.surf)) {
                        std::collections::hash_map::Entry::Occupied(e) => {
                            let w = ring.walls[i];
                            if *e.get() != w {
                                let seen = more_walls.entry((nd, lf.surf)).or_default();
                                if !shared.one_line(lf.surf, *e.get(), w)
                                    || seen.iter().any(|&o| !shared.one_line(lf.surf, o, w))
                                {
                                    bent.insert(nd);
                                }
                                seen.push(w);
                            }
                        }
                        std::collections::hash_map::Entry::Vacant(e) => {
                            e.insert(ring.walls[i]);
                        }
                    }
                }
            }
        }
    }
    let mut drop: HashSet<NodeId> = HashSet::new();
    for (&node, ns) in &nbrs {
        // Two edges, and on **every** face it appears in they ride one wall. Two edges are two
        // neighbours — or one neighbour met by both, the ring of two arcs of one circle (a rim a
        // tool crossed twice), which a "two neighbours" proxy misses.
        if (ns.len() == 2 || ns.len() == 1) && !bent.contains(&node) {
            drop.insert(node);
        }
    }
    if drop.is_empty() {
        return false;
    }
    // **A ring keeps one node or none only as its own circle's arcs.** A rim crossed four times
    // dissolves to nothing and closes as that circle; one node left is the arc from that node back to
    // itself — the spelling of a circle the split cut at one point, which every later stage reads.
    // Any other ring the drops would leave so (another circle's arcs, the walls of a line) has no
    // such spelling, so its drops are taken back — to a fixpoint, because a node taken back for one
    // ring is kept in every ring (one set), and taking back only ever shrinks the set — and **then**
    // the rings that lose every node close. Converting inside the loop could leave a disk on one face
    // while another keeps a node on the same circle. Measured: the suite takes 8 drops back, all in
    // the per-solid pass; the census none.
    //
    // **The closed circle is spelled by the face, not by the ring** — one edge, `(cylinder k,
    // plane c)`, bounds a cap as `Bound::Circle { cyl: k }` and a lateral as `Bound::Rim { plane:
    // c, ccw }`; the lateral's `ccw` is its arcs' own, which the chart gives a whole rim too. The
    // cap's spelling on a lateral says nothing (the face *is* that cylinder; which plane it ends on
    // is lost) and the assembly cannot build it. `closed` is the one place both the take-back and
    // the conversion read, so "can it close" and "how" cannot part. An arc wall that disagrees with
    // its face — the cap's plane, the lateral's cylinder — closes nothing: the ring stays as its
    // producer wrote it, the assembly mints that arc as an edge of its own ([`NodeEdge`]'s
    // plane), and the closed-shell guard names the open shell it leaves (`OpenResultShell`).
    let closed = |ring: &Ring, surf: ClassIx| -> Option<Bound> {
        // No node of the ring is one the curve ends at ([`SharedLines::keeps`]), so stretches of one
        // piece make the whole of a closed one.
        if let Wall::Piece { name, forward } = *ring.walls.first()? {
            let same = |&w: &Wall| shared.one_line(surf, ring.walls[0], w);
            return ring.walls.iter().all(same).then_some(Bound::Piece {
                name: name.closed(),
                forward,
            });
        }
        let Wall::Arc { cyl, ccw, plane } = *ring.walls.first()? else {
            return None;
        };
        if !ring.walls.iter().all(|&w| w == ring.walls[0]) {
            return None;
        }
        match surf {
            ClassIx::Plane(c) => (plane == c).then_some(Bound::Circle { cyl }),
            ClassIx::Cyl(k) => (cyl == k).then_some(Bound::Rim { plane, ccw }),
        }
    };
    loop {
        let mut back: Vec<NodeId> = Vec::new();
        for &fi in which {
            let lf = &out[fi];
            for b in std::iter::once(&lf.outer).chain(lf.inner.iter()) {
                if let Some(ring) = b.ring() {
                    if !ring.nodes.iter().any(|nd| drop.contains(nd)) {
                        continue;
                    }
                    let kept = ring.nodes.iter().filter(|nd| !drop.contains(nd)).count();
                    if kept <= 1 && closed(ring, lf.surf).is_none() {
                        back.extend(ring.nodes.iter().copied());
                    }
                }
            }
        }
        if back.is_empty() {
            break;
        }
        for nd in back {
            drop.remove(&nd);
        }
    }
    if drop.is_empty() {
        return false;
    }
    for &fi in which {
        let lf = &mut out[fi];
        let surf = lf.surf;
        for b in std::iter::once(&mut lf.outer).chain(lf.inner.iter_mut()) {
            if let Bound::Ring(ring) = b
                && ring.nodes.iter().all(|nd| drop.contains(nd))
                && let Some(whole) = closed(ring, surf)
            {
                *b = whole;
            }
        }
        for ring in lf.poly_rings_mut() {
            if !ring.nodes.iter().any(|nd| drop.contains(nd)) {
                continue; // untouched rings keep their allocation
            }
            let k = ring.len();
            let kept: Vec<usize> = (0..k).filter(|&i| !drop.contains(&ring.nodes[i])).collect();
            let mut nodes = Vec::with_capacity(kept.len());
            let mut walls = Vec::with_capacity(kept.len());
            for (t, &i) in kept.iter().enumerate() {
                // Edges `i` up to the next kept node are one edge now, on one line or one arc.
                // Where one line is spelled both ways — a ruling piece along the lateral and a
                // plane segment past its cap — the merged edge is spelled by the plane pair: that
                // spelling is true of the whole line, the ruling's only where the lateral is. Two
                // rulings of one line on a lateral keep the first — both name that one line of
                // the cylinder.
                let next = kept[(t + 1) % kept.len()];
                let mut wall = ring.walls[i];
                let mut j = (i + 1) % k;
                while j != next {
                    match (&mut wall, ring.walls[j]) {
                        (_, plane @ Wall::Plane(_)) => wall = plane,
                        (Wall::Piece { name, forward }, Wall::Piece { name: next, .. }) => {
                            // The lower class's reading runs it from the first to the second.
                            *name = name.joined(next, *forward);
                        }
                        _ => {}
                    }
                    j = (j + 1) % k;
                }
                nodes.push(ring.nodes[i]);
                walls.push(wall);
            }
            *ring = Ring::new(nodes, walls);
        }
    }
    true
}
