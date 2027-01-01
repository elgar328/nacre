use super::*;
use crate::planes::WorldNum;
use nacre_exact::cylinder_pair::PieceEnds;
use std::collections::hash_map::Entry;
/// Rebuild the result solids from the arrangement's faces. Pushes into the arena; it does not take
/// the operands at all, which is the point — the live set is its caller's to move.
#[allow(clippy::too_many_arguments)]
pub(crate) fn reconstruct<N: WorldNum>(
    model: &mut Model,
    jd: &Judge<'_, WorkingPlane<N>>,
    seam: &[SeamVertex],
    faces: &[LocalFace],
    cyls: &[crate::planes::WorkingCyl<N>],
    rims: &crate::draft::HeldRims,
    tangencies: Tangencies<'_, N>,
    memo: &mut crate::realize::PlaneMemo,
) -> Result<Vec<Handle<Solid>>, BoolError> {
    let planes = jd.planes;
    // No faces means no result — `Common` of two solids that miss each other, `Cut` of a box that
    // is wholly inside what cuts it. That is an answer, not a failure: a solid is bounded by faces,
    // so a non-empty result cannot have none. The inputs are still consumed, exactly as they are on
    // any other successful boolean — this returns `Ok`, so the caller's retire runs.
    if faces.is_empty() {
        return Ok(Vec::new());
    }
    let Named {
        grouping,
        group_of,
        per_solid,
        defs: def_triple,
    } = name_result_vertices(jd, seam, faces, cyls, rims)?;
    let faces: &[LocalFace] = per_solid.as_deref().unwrap_or(faces);
    // **The tangency verdict stands beside the self-touch sieve, and for the same reason** —
    // both are whole-result judgements that need the grouping and must speak *before* a handle is
    // minted, so a refusal leaves the arena as it found it.
    tangency_reject(&tangencies, &group_of, jd, cyls, faces)?;

    // Vertices (deterministic: first appearance across faces in order).
    let mut vh: HashMap<(usize, NodeId), Handle<Vertex>> = HashMap::new();
    let mut node_handle =
        |model: &mut Model, g: usize, node: NodeId| -> Result<Handle<Vertex>, BoolError> {
            if let Some(&h) = vh.get(&(g, node)) {
                return Ok(h);
            }
            // A face references a seam node that was not welded into `seam` — a reconstruction
            // dropped a crossing. Reject (never panic): an unmodeled flush topology must decline
            // honestly, not abort the kernel (DNA).
            let handle = {
                let sv = seam
                    .iter()
                    .find(|s| s.triple == node)
                    .ok_or_else(|| reject(RejectReason::MissingSeam))?;
                // A vertex that is a corner of no face at all has no name in the result's own
                // planes — a degeneracy, and the honest answer is the one this reason already
                // carries ("a corner with no turn").
                let Some(def) = def_triple.get(&(g, node)) else {
                    return Err(reject(RejectReason::StraightAngle));
                };
                // **The seam table already asked this vertex's question.** It realized the
                // node's own definition through the push funnel's rule (`realize::point_cache`),
                // so where the naming defines the vertex by that same definition its answer is
                // pushed as it stands; asking twice paid a second realization on every vertex
                // (fold 40, rotated: 211 → 237 ms). Where four planes concur the naming may
                // pick another triple through the same point, and that definition is realized
                // afresh, with the seam's coordinate as its figure.
                let v = def.vertex(jd, planes, cyls)?;
                if Def::of_name(jd, cyls, node) == Some(*def) {
                    #[expect(
                        clippy::disallowed_methods,
                        reason = "the seam table's cache, realized by `realize::point_cache` for \
                                  this very definition"
                    )]
                    crate::realize::push_vertex_prerealized(model, v, sv.cache)
                } else {
                    crate::realize::push_vertex_realized(
                        model,
                        v,
                        PointCache::Unrealized {
                            value: *sv.cache.value(),
                        },
                        crate::realize::ChainLink::Fresh,
                    )
                }
            };
            vh.insert((g, node), handle);
            Ok(handle)
        };
    // Materialize all vertex handles first. Outer then inner, rings in order: `vh`'s
    // first-appearance order fixes the vertex handles, and replay depends on it.
    let mut materialized = Ok(());
    'mat: for (fi, lf) in faces.iter().enumerate() {
        for &node in lf.poly_rings().flat_map(|r| r.iter()) {
            if let Err(e) = node_handle(model, group_of[fi], node) {
                materialized = Err(e);
                break 'mat;
            }
        }
    }
    materialized?;

    // **The rim table**: a whole circle has no node and no triple, so it is not welded through
    // the seam table at all — it is minted here, once per `(group, cylinder class, plane class)`,
    // with its `OnSeam` vertex, and every face that meets that rim asks for the same pair back.
    // That sharing is what makes the rim edge's use count two (the cap face once, the lateral
    // once) rather than two separate edges — the closed-shell guard counted it so. A cut
    // circle has no entry: its boundary is its arcs between nodes, minted by the rings that walk
    // them.
    //
    // The group is in the key for the reason it is in `vh`'s: two result solids must not share a
    // handle.
    //
    // **A closed piece of two cylinders' curve is minted beside it**, by its name: its one vertex is
    // the piece's anchor. A piece between two named points of the curve has those as nodes
    // and is minted with the rings.
    let mut rim: RimTable = HashMap::new();
    let mut whole: HashMap<(usize, PieceName), Handle<Edge>> = HashMap::new();
    let rims_built = (|| -> Result<(), BoolError> {
        for (fi, lf) in faces.iter().enumerate() {
            let g = group_of[fi];
            for b in std::iter::once(&lf.outer).chain(lf.inner.iter()) {
                // A circle its solid still cuts never reaches here ([`closed_shell_reject`]).
                let (k, c) = match b.on(lf.surf)? {
                    FaceBound::Ring(_) => continue,
                    FaceBound::Piece { name, .. } => {
                        if let Entry::Vacant(slot) = whole.entry((g, name)) {
                            slot.insert(whole_piece_edge(model, cyls, name, memo)?);
                        }
                        continue;
                    }
                    FaceBound::Cap { cyl, plane } | FaceBound::Rim { cyl, plane, .. } => {
                        (cyl, plane)
                    }
                };
                if rim.contains_key(&(g, k, c)) {
                    continue;
                }
                let (lat, plane) = (cyls[k].surf, planes[c].surf);
                // The seam point of this rim: the axis meets the plane at the rim's centre, and
                // `θ = 0` is the `+ref_dir` generator — on a plane across the axis the `+ref_dir`
                // side of the centre, as a circle prism spells it; on one oblique to it the rim's
                // own point there, lifted along the axis onto the plane.
                let realized = cyls[k].realized;
                let cap = match model.surface_cache(plane) {
                    nacre_topo::SurfaceCache::Plane { cache: p, .. } => p.value(),
                    // **Spelled out rather than `_`, so a third surface kind is a compile
                    // error here.**
                    //
                    // The arm is unreachable today: `plane` comes from `jd.planes`, the
                    // *plane* class table (`WorkingPlane` holds a `geom::Plane`), while a
                    // cylinder's rows live in `cyls` (`WorkingCyl`) — and `c` indexes the
                    // cutting plane of a rim key. The reject is kept rather than
                    // `unreachable!` because that is a **table** invariant, not a type one:
                    // `planes`'s `unreachable!("a cylinder truth carries a cylinder
                    // cache")` is the type-guaranteed shape, and this is not that.
                    //
                    // `RejectReason::ThreePlanes` does not describe a cap whose truth is a
                    // cylinder; it is harmless only because nothing reaches it. An author
                    // who makes it reachable owes it a real name.
                    nacre_topo::SurfaceCache::Cylinder { .. } => {
                        return Err(reject(RejectReason::ThreePlanes));
                    }
                };
                let centre = nacre_geom::intersect::line_plane(&realized.axis(), cap)
                    .ok_or_else(|| reject(RejectReason::ThreePlanes))?;
                // Which rim it is, the truth says (`plane_cylinder_relation`, exact); the numbers
                // only place it.
                let oblique = model.plane_cylinder_relation(plane, lat)
                    == Some(nacre_exact::AxisRelation::Oblique);
                let tilted = oblique
                    .then(|| {
                        nacre_geom::Ellipse::from_unit_frame(
                            centre,
                            realized.axis().direction(),
                            realized.ref_dir(),
                            realized.radius(),
                        )?
                        .tilted_into(cap.normal())
                    })
                    .flatten();
                let point = match tilted {
                    Some(rim) => rim.point_at(0.0),
                    None => centre + realized.ref_dir() * realized.radius(),
                };
                let v = crate::realize::push_vertex_realized(
                    model,
                    Vertex::OnSeam([lat, plane]),
                    PointCache::Unrealized { value: point },
                    crate::realize::ChainLink::Fresh,
                );
                let e = crate::realize::push_edge_realized(
                    model,
                    [lat, plane],
                    [v, v],
                    nacre_topo::EdgePiece::Only,
                    memo,
                )
                .map_err(edge_refused)?;
                rim.insert((g, k, c), (v, e));
            }
        }
        Ok(())
    })();
    rims_built?;

    // **An edge's carriers are the two faces that use it — read off the whole result, not
    // guessed from one side.** The obvious per-face answer ("my plane, plus the wall my
    // arrangement says the edge rides") is wrong exactly where the resolved four-plane
    // concurrency lives: three planes through one LINE make each face's wall a *third* plane
    // that legitimately contains the edge but does not bound it here — measured, the two faces
    // sharing such an edge named two different walls. The faces themselves are the ground
    // truth, and every ring is already in hand, so one pre-scan reads it.
    // **A ruling edge reads its carriers the same way, from the same table.** A straight
    // edge is its two ends ([`NodeEdge`]), whichever vocabulary a face states it in, so a ruling and
    // a plane-pair line between one vertex pair are one edge and one entry here: a panel pushes
    // its cylinder, a plane face its plane. Deriving a ruling's plane from the two ends' *names*
    // (the plane they share) states the line only while a point's name is the pair that minted
    // it: once the alias table represents a tangent corner by another pair — a class through the
    // axis crossing the cylinder there — the shared plane is that class, which contains the line
    // but does not bound the edge. And a ruling no panel uses at all — two planes meeting on the
    // cylinder's line, the lateral gone from both sides — is carried by those two planes, which
    // no rule starting from the cylinder can state.
    let mut pair_surfs: HashMap<(usize, NodeEdge), Vec<Handle<Surface>>> = HashMap::new();
    for (fi, lf) in faces.iter().enumerate() {
        let g = group_of[fi];
        // A whole circle contributes no node edge — its rim is minted with its carriers stated
        // (`[lateral, plane]`); what a curved face does walk as a ring (a chain, a panel, a hole)
        // is read here like any ring.
        let fsurf = match lf.surf {
            ClassIx::Plane(fc) => planes[fc].surf,
            ClassIx::Cyl(k) => cyls[k].surf,
        };
        for r in lf.poly_rings() {
            for t in 0..r.nodes.len() {
                match r.walls[t] {
                    Wall::Plane(_) | Wall::Ruling { .. } => {
                        pair_surfs
                            .entry((g, NodeEdge::of(r, t)))
                            .or_default()
                            .push(fsurf);
                    }
                    // An arc edge shares its vertex pair with the chord between the same pierce
                    // vertices, and pushing this face's surface here would pollute the chord's
                    // line-key entry into the fallback arm — the arc states its carriers directly
                    // instead (`edge_for`'s arc arm).
                    Wall::Arc { .. } | Wall::Piece { .. } => continue,
                }
            }
        }
    }

    // Edges keyed by the group and the edge's node-space identity ([`NodeEdge`] — one weld per key,
    // the key the closed-shell guard counted).
    let mut edge_of: HashMap<(usize, NodeEdge), Handle<Edge>> = HashMap::new();
    // A ring's two consecutive nodes are distinct arrangement vertices, so their points differ and
    // the line through them exists. Reject rather than panic if it does not: an aborting kernel is
    // below the floor (`overview.md`: out-of-coverage input declines honestly). `SeamAlias`
    // catches the known way this happens — two triples on one point — at the seam table, where the
    // names are still in hand, so this is a backstop with no firing test (cf. `NonManifoldEdge`).
    let mut edge_for = |model: &mut Model,
                        memo: &mut crate::realize::PlaneMemo,
                        key: (usize, NodeEdge),
                        va: Handle<Vertex>,
                        vb: Handle<Vertex>,
                        wall: Wall|
     -> Result<Handle<Edge>, BoolError> {
        if let Wall::Piece { name, forward } = wall {
            let ends = if forward { [va, vb] } else { [vb, va] };
            if let Some(&e) = edge_of.get(&key) {
                // The ends a face's ring names are the edge's: the two classes name one point alike.
                // The edge checks its own ends when it is pushed, and nothing else checks the
                // second face's.
                if model.edge(e).vertices != ends {
                    return Err(reject(RejectReason::CylinderStagesDisagree));
                }
                return Ok(e);
            }
            let e = piece_edge(model, cyls, name, ends, memo)?;
            edge_of.insert(key, e);
            return Ok(e);
        }
        if let Wall::Arc { cyl, ccw, plane } = wall {
            // **An arc edge is minted in CCW order** — `[A, B]` is the piece from A to
            // B counter-clockwise about the axis, so the two complementary arcs between one
            // pierce pair are `[A, B]` and `[B, A]`: the vertex order is the last bit the
            // endpoints alone cannot give ([`NodeEdge`]'s note). The carriers are the wall's own
            // — the cylinder and the plane of the rim the arc lies on — so there is nothing for
            // the scan to read, which also keeps the chord's line key clean (`pair_surfs`
            // skips arc edges for the same reason).
            //
            // **Not the face's surface**: a lateral's is its cylinder, and an arc stated off
            // it would be `[cyl, cyl]`. The wall names the arc's plane on a cap and a lateral
            // alike, so whichever face mints the arc states one pair, and the key holds the
            // plane ([`NodeEdge`]'s note): a second face naming another plane mints another edge.
            let (from, to) = if ccw { (va, vb) } else { (vb, va) };
            let rim_plane = planes[plane].surf;
            if let Some(&e) = edge_of.get(&key) {
                return Ok(e);
            }
            let e = crate::realize::push_edge_realized(
                model,
                [cyls[cyl].surf, rim_plane],
                [from, to],
                nacre_topo::EdgePiece::Only,
                memo,
            )
            .map_err(edge_refused)?;
            edge_of.insert(key, e);
            return Ok(e);
        }
        // **A straight edge is one edge, whichever vocabulary states it**: keyed by its two
        // ends, carried by the surfaces of the two faces that use it (the scan above) — one
        // expression for a plane-pair line and a ruling alike, so which face mints it first
        // cannot change what it says. Two faces on one plane state `(P, P)`, which the result
        // check refuses as the merge that did not happen (`CoplanarMerge`); two on one cylinder
        // state `(C, C)`, which `push_edge` refuses. Every edge has exactly two uses — the
        // closed-shell guard proved it before a handle was minted — so the scan holds two surfaces
        // for every straight edge. A scan that disagrees is a count the guard missed, refused by
        // the name the guard gives that count rather than carried by carriers made up here.
        //
        // `(C, C)` is true of no face — a cylinder has no seam edge. Between two different panels
        // it would be a leftover inner boundary, and this scan, holding surfaces only, cannot tell
        // the two apart; measured population 0 over the suite, the census, the ignored sweep and
        // `reject_census`. Carriers derived from the plane the two end names share (above) are
        // refused by the assembly's self-check as `EdgeCarrierMismatch` — `validate`'s rule is
        // that the stated carriers are the surfaces of the two faces using the edge.
        if let Some(&e) = edge_of.get(&key) {
            return Ok(e);
        }
        let surfaces = match pair_surfs[&key][..] {
            [a, b] => Edge::carrier_pair(a, b),
            ref us => {
                return Err(reject(if us.len() > 2 {
                    RejectReason::NonManifoldResultEdge
                } else {
                    RejectReason::OpenResultShell
                }));
            }
        };
        let e = crate::realize::push_edge_realized(
            model,
            surfaces,
            [va, vb],
            nacre_topo::EdgePiece::Only,
            memo,
        )
        .map_err(edge_refused)?;
        edge_of.insert(key, e);
        Ok(e)
    };

    let mut face_handles = Vec::new();
    let mut assembled: Result<(), BoolError> = Ok(());
    'faces: for (fi, lf) in faces.iter().enumerate() {
        let g = group_of[fi];
        let face_surf = match lf.surf {
            ClassIx::Plane(c) => planes[c].surf,
            ClassIx::Cyl(k) => cyls[k].surf,
        };
        let mut ring = |model: &mut Model,
                        memo: &mut crate::realize::PlaneMemo,
                        r: &Ring|
         -> Result<Loop, BoolError> {
            let handles: Vec<Handle<Vertex>> = r.nodes.iter().map(|nd| vh[&(g, *nd)]).collect();
            let k = handles.len();
            let mut half_edges: Vec<HalfEdge> = Vec::with_capacity(k);
            for t in 0..k {
                let (va, vb) = (handles[t], handles[(t + 1) % k]);
                let e = edge_for(model, memo, (g, NodeEdge::of(r, t)), va, vb, r.walls[t])?;
                // An arc runs the way its wall says — `ccw`, against the edge's CCW-stored
                // order. For two distinct ends that is the same as asking which end the edge starts
                // at (`edge_for` minted it `[from, to]` by that bit); for a rim cut at one point,
                // the arc from the node back to itself, the ends are one vertex and say neither.
                let forward = match r.walls[t] {
                    Wall::Arc { ccw, .. } => ccw,
                    Wall::Piece { forward, .. } => forward,
                    Wall::Plane(_) | Wall::Ruling { .. } => model.edge(e).vertices[0] == va,
                };
                half_edges.push(HalfEdge { edge: e, forward });
            }
            Ok(Loop { half_edges })
        };
        // **Which way a rim circle is walked.** `derive_edge_curve` builds it on the
        // cylinder cache's frame (`Ellipse::from_unit_frame(centre, axis, ref_dir, r)`), so its
        // parameter runs **CCW about the cylinder's axis** — the cache's, which runs the same way
        // as the statement's `def.dir()` (the cylinder door asserts it). A loop must run CCW about
        // its own face's outward normal, so a bound on a face whose normal agrees with the axis is
        // walked forward and one whose normal opposes it backward
        // (`crate::planes::arc_ccw_in_frame` with `ccw = true`) — exactly how a circle prism's
        // caps walk their rims (top cap forward, base cap backward). A *hole* runs the other way
        // again, because an inner loop keeps the material on its left by winding against the outer.
        //
        // The face's outward normal is the way its plane faces when the face is `Forward` and the
        // reverse when `Reversed` — the `flip` decision made below — so the sign is read off
        // `frame_sign` and `flip` here rather than carried in from anywhere, and the facing read
        // against the axis is the **unflipped** one: `flip` is applied once to every kind of bound
        // right below, and reading it here too would toggle the winding twice.
        //
        // **`world_rat` alone cannot answer this; its sense can.** Every other axial
        // decision on this road asks *where* a plane crosses the axis — a question about the plane,
        // whose answer does not depend on which way its coefficients are written. This one asks
        // which way the class's **frame** points relative to the axis. `world_rat` is the plane's
        // **name**, canonicalised, and carries no direction: measured over the suite, `world_rat ·
        // m` came out positive on all 436 calls while this sign varied, so reading the name alone
        // would have inverted the winding on 203 of them. The name **with its sense**
        // ([`crate::planes::plus_t_is_above`]) is the frame, exactly — read off the truth, where
        // the `f64` plane and axis caches are two rounded images of it.
        let faces_up = |k: usize| -> Result<bool, BoolError> {
            let plane = &planes[lf.surf.plane()];
            crate::planes::frame_faces_up_the_axis(plane, &cyls[k].def)
                .ok_or_else(|| reject(plane.world_absent()))
        };
        let circle_loop =
            |model: &mut Model, cyl: usize, cls: usize, hole: bool| -> Result<Loop, BoolError> {
                let (_, e) = *rim
                    .get(&(g, cyl, cls))
                    .ok_or_else(|| reject(RejectReason::MissingSeam))?;
                let _ = model;
                let mut forward = crate::planes::arc_ccw_in_frame(faces_up(cyl)?, true);
                if hole {
                    forward = !forward;
                }
                Ok(Loop {
                    half_edges: vec![HalfEdge { edge: e, forward }],
                })
            };
        // One bound's loop, unflipped (`flip` is applied once to every kind of bound below). A
        // lateral's whole rim is its closed edge walked the way the chart walked it: `ccw` — the
        // face above it, the lower rim — runs with the edge's own CCW parametrization.
        let mut build = |model: &mut Model, b: &Bound, hole: bool| -> Result<Loop, BoolError> {
            // Each whole circle is spelled by its face ([`Bound::on`]).
            match b.on(lf.surf)? {
                FaceBound::Ring(r) => ring(model, memo, r),
                FaceBound::Cap { cyl, plane } => circle_loop(model, cyl, plane, hole),
                FaceBound::Rim { cyl, plane, ccw } => {
                    let &(_, edge) = rim
                        .get(&(g, cyl, plane))
                        .ok_or_else(|| reject(RejectReason::MissingSeam))?;
                    Ok(Loop {
                        half_edges: vec![HalfEdge { edge, forward: ccw }],
                    })
                }
                FaceBound::Piece { name, forward } => {
                    let &edge = whole
                        .get(&(g, name))
                        .ok_or_else(|| reject(RejectReason::MissingSeam))?;
                    Ok(Loop {
                        half_edges: vec![HalfEdge { edge, forward }],
                    })
                }
            }
        };
        let mut inner: Vec<Loop> = match lf
            .inner
            .iter()
            .map(|b| build(model, b, true))
            .collect::<Result<Vec<_>, BoolError>>()
        {
            Ok(v) => v,
            Err(e) => {
                assembled = Err(e);
                break 'faces;
            }
        };
        let mut outer = match build(model, &lf.outer, false) {
            Ok(lp) => lp,
            Err(e) => {
                assembled = Err(e);
                break 'faces;
            }
        };
        if lf.flip {
            // Cut's inside-A B-pieces, and a bore's wall: reverse every loop and toggle the
            // orientation below, so the outward normal points into the removed region and
            // each loop still keeps material on its left. One place for every bound kind — a curved
            // loop reversed only by its own builder can come out with its rim used twice in the
            // same sense (`NonOpposedEdge`).
            for lp in std::iter::once(&mut outer).chain(inner.iter_mut()) {
                lp.half_edges.reverse();
                for he in &mut lp.half_edges {
                    he.forward = !he.forward;
                }
            }
        }
        // The plane's frame *is* the root face's orientation: `frame_sign` carries that face's
        // `Forward`/`Reversed` as a sign (read off the stored flag) — not a face field indexed by
        // a plane (`planes[plane_idx].orient`), the shape of every bug this split exists to
        // prevent.
        // A cylinder's stored normal points away from its axis, and that *is* the face's outward
        // normal for a boss — so its "framed" sense is `Forward`, and `flip` (material outside
        // the wall: a hole) is what reverses it. Planes read their class's frame instead.
        let framed = match lf.surf {
            ClassIx::Cyl(_) => Orientation::Forward,
            ClassIx::Plane(c) if planes[c].frame_sign > 0 => Orientation::Forward,
            ClassIx::Plane(_) => Orientation::Reversed,
        };
        let orientation = if lf.flip {
            match framed {
                Orientation::Forward => Orientation::Reversed,
                Orientation::Reversed => Orientation::Forward,
            }
        } else {
            framed
        };
        face_handles.push(model.push_face(Face {
            surface: face_surf,
            outer,
            inner,
            orientation,
        }));
    }
    // A face that could not be built stops the assembly here.
    assembled?;
    // Every weld was counted before a handle was minted ([`closed_shell_reject`]).
    // **The grouping the naming decided, made into shells.** What it says:
    // one component is the whole result; several mean either an enclosed void (a cavity, an
    // inward-oriented shell) or a severed operand (two or more material-enclosing shells), and a
    // surviving cavity belongs to the piece whose outer shell nests it. See [`group_faces`] — and
    // for why the *group*, not the component, is the unit the handles above were minted per.
    let Grouping {
        labels,
        n,
        positives,
        mut comps_of,
        ..
    } = grouping;
    let mut by_comp: Vec<Vec<Handle<Face>>> = vec![Vec::new(); n];
    for (i, &fh) in face_handles.iter().enumerate() {
        by_comp[labels[i]].push(fh);
    }
    let shells: Vec<Handle<Shell>> = by_comp
        .iter()
        .map(|faces| {
            model.push_shell(Shell {
                faces: faces.clone(),
            })
        })
        .collect();
    // Emit each material solid (with its cavities) in a canonical, replay-stable order keyed on
    // geometry, so a downstream op can index the returned Vec deterministically. One material
    // needs no key and must not pay for one — `comp_key` walks every face of the piece.
    let order: Vec<usize> = if positives.len() == 1 {
        vec![0]
    } else {
        let keys: Vec<Vec<[f64; 3]>> = positives
            .iter()
            .map(|&c| comp_key(model, &by_comp[c]))
            .collect();
        let mut order: Vec<usize> = (0..positives.len()).collect();
        order.sort_by(|&x, &y| {
            keys[x]
                .partial_cmp(&keys[y])
                .expect("finite vertex coordinates")
        });
        order
    };
    let out: Result<Vec<Handle<Solid>>, BoolError> = Ok(order
        .into_iter()
        .map(|oi| {
            let c = positives[oi];
            let comps = comps_of
                .remove(&c)
                .expect("every material component owns a component list");
            // A cavity shell's faces already point into the void (the material is outside it, so
            // the material-on-correct-side reconstruction winds them inward) — measured, no flip.
            let cavities = comps
                .iter()
                .copied()
                .filter(|&x| x != c)
                .map(|x| shells[x])
                .collect();
            model.push_solid(Solid {
                outer: shells[c],
                cavities,
            })
        })
        .collect());
    // **Every result vertex is named by the faces that meet it** — the naming's own rule, asked
    // of what was minted, and `validate`'s `VertexNamesAbsentSurface`. It implies the solid-wide
    // property transform and replay stand on (`transform::foreign_named_vertex`). It is a shipped
    // check, not a debug_assert: a vertex whose definition names a surface no face at it lies on
    // is a wrong name with the right volume, which a release build would otherwise ship silently
    // (the coplanar merge dissolves such corners, the straight-angle cleaning reads one line's two
    // spellings as one, and the naming restates the rest; a box less a ring under it, the ring's bore
    // touching the box's bottom edge, reaches it). ops cannot lean on `validate`, so the check
    // is here. The garbage-solid residue is the same class every late reject leaves (see the
    // raise above).
    if let Ok(solids) = &out {
        for &s in solids {
            if let Some(vh) = vertex_named_off_its_faces(model, s) {
                return Err(crate::reject_at(
                    RejectReason::VertexNamesAbsentSurface,
                    crate::RejectWhere::Point(model.vertex_point(vh)),
                ));
            }
        }
    }
    out
}

/// **The edge of a closed piece of two cylinders' curve**, from its anchor back to it.
fn whole_piece_edge<N: WorldNum>(
    model: &mut Model,
    cyls: &[crate::planes::WorkingCyl<N>],
    name: PieceName,
    memo: &mut crate::realize::PlaneMemo,
) -> Result<Handle<Edge>, BoolError> {
    let stages = || reject(RejectReason::CylinderStagesDisagree);
    let [lo, hi] = name.cyls();
    let (crossing, piece) = cyls[lo].piece_named(name).ok_or_else(stages)?;
    let PieceEnds::Closed { anchor, .. } = crossing.piece(piece.local).ends else {
        return Err(stages());
    };
    // The nearest `f64`s of the exact point, which stand where the realization declines.
    let at = &crossing.named[anchor].at;
    let [Some(x), Some(y), Some(z)] = [&at[0], &at[1], &at[2]].map(|c| c.nearest_f64()) else {
        return Err(reject(RejectReason::EdgeCurveUnderived));
    };
    let on = [cyls[lo].surf, cyls[hi].surf];
    // A curve has a few pieces and points at most.
    let small = |i: usize| u8::try_from(i).map_err(|_| stages());
    let vertex = Vertex::PairCurve {
        cylinders: on,
        rank: small(anchor)?,
    };
    let value = Point3::from_array([x, y, z]);
    let v = crate::realize::push_vertex_realized(
        model,
        vertex,
        PointCache::Unrealized { value },
        crate::realize::ChainLink::Fresh,
    );
    // The figure is not read once the vertex is realized, so a wrong one would show nowhere else.
    // A realization states a coordinate it cannot tell from zero as zero.
    debug_assert!(
        !matches!(model.vertex_cache(v), PointCache::Realized { value: at, .. }
            if (0..3).any(|k| at[k] != value[k] && at[k] != 0.0)),
        "a crossing's anchor is not where its vertex realizes",
    );
    piece_edge(model, cyls, name, [v, v], memo)
}

/// **The edge of a piece of two cylinders' curve**, from `ends[0]` to `ends[1]` the way the
/// piece runs — stated, as the piece is named, about the lower class. On parallel axes the curve is
/// two straight lines, and the edge's ends tell which.
fn piece_edge<N: WorldNum>(
    model: &mut Model,
    cyls: &[crate::planes::WorkingCyl<N>],
    name: PieceName,
    ends: [Handle<Vertex>; 2],
    memo: &mut crate::realize::PlaneMemo,
) -> Result<Handle<Edge>, BoolError> {
    let on = name.cyls().map(|k| cyls[k].surf);
    let (crossing, _) = cyls[name.cyls()[0]]
        .piece_named(name)
        .ok_or_else(|| reject(RejectReason::CylinderStagesDisagree))?;
    let edge = match &crossing.curve {
        nacre_exact::cylinder_pair::PairCurve::Lines(_) => nacre_topo::EdgePiece::Only,
        _ => nacre_topo::EdgePiece::Of {
            about_second: false,
            place: u8::try_from(name.place())
                .map_err(|_| reject(RejectReason::CylinderStagesDisagree))?,
        },
    };
    crate::realize::push_edge_realized(model, on, ends, edge, memo).map_err(|d| match d {
        // The curve crosses, and the two cylinders' `f64` numbers cannot be told from a touch's.
        nacre_topo::EdgeDecline::Degenerate => reject(RejectReason::CylinderPairContact),
        d => edge_refused(d),
    })
}

/// The lowest-handle vertex of `solid` whose definition names a surface none of the faces using
/// it lies on, `None` when every vertex is named by its own faces.
///
/// **Stricter than the edge rule, on purpose.** An arc between two coplanar faces states its
/// cylinder and ships ([`check_result_topology`]), but a vertex at its end whose cylinder has no
/// lateral there is refused here: the merge that should have erased that boundary is a
/// correctness matter (`unify_coplanar_faces`), and widening the question to the edges' carriers
/// would lose the implication this check gives transform — an edge's carrier need not be a face
/// surface of the solid.
pub(crate) fn vertex_named_off_its_faces(
    model: &Model,
    solid: Handle<Solid>,
) -> Option<Handle<Vertex>> {
    let src = model.solid(solid);
    let mut at: HashMap<Handle<Vertex>, Vec<Handle<Surface>>> = HashMap::new();
    for sh in std::iter::once(src.outer).chain(src.cavities.iter().copied()) {
        for &fh in &model.shell(sh).faces {
            let face = model.face(fh);
            for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
                for he in &lp.half_edges {
                    for &vh in &model.edge(he.edge).vertices {
                        let surfs = at.entry(vh).or_default();
                        if !surfs.contains(&face.surface) {
                            surfs.push(face.surface);
                        }
                    }
                }
            }
        }
    }
    at.iter()
        .filter(|(vh, surfs)| !model.vertex(**vh).carriers().all(|c| surfs.contains(&c)))
        .map(|(&vh, _)| vh)
        .min_by_key(|vh| vh.index())
}

/// An unordered edge key: the two nodes in a fixed order, so `{a,b}` and `{b,a}` collide.
/// (`pub(crate)` for the twin-match fence, which counts exactly these keys.)
pub(crate) fn norm_edge(a: NodeId, b: NodeId) -> (NodeId, NodeId) {
    if a <= b { (a, b) } else { (b, a) }
}

/// **What an edge the assembly asked for and could not have means here** — one reject per
/// [`nacre_topo::EdgeDecline`] cause. Every edge the assembly pushes joins two distinct nodes on
/// classes the gate admitted, or is a whole circle or a piece of two cylinders' curve, so
/// every cause is a broken promise, named for the promise — but a curve too near a touch, which
/// [`piece_edge`] names itself.
fn edge_refused(d: nacre_topo::EdgeDecline) -> crate::BoolError {
    use nacre_topo::EdgeDecline::*;
    reject(match d {
        Coincident => RejectReason::ZeroLengthEdge,
        Unstated => RejectReason::ObliqueCircleClass,
        TwoCylinders | NoPiece | Degenerate => RejectReason::EdgeCurveUnderived,
    })
}
