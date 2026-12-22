use super::*;
/// One row per face of a solid's outer shell: a plane's or a cylinder's. `DegenerateFace` where an
/// outer loop's points never turn and no curved edge on a stated plane gives it area.
pub(crate) fn collect_planes(
    model: &Model,
    solid: Handle<Solid>,
) -> Result<Vec<FaceRow>, BoolError> {
    let mut out = Vec::new();
    for sh in solid_shell_handles(model, solid) {
        for &fh in &model.shell(sh).faces {
            let face = model.face(fh);
            let plane = match model.surface_cache(face.surface) {
                nacre_topo::SurfaceCache::Plane { cache: p, .. } => *p.value(),
                // A cylinder face sits in the table — its row keeps the shared facts
                // (surface, face, stated outward sign, motion leaf) and none of the plane
                // vocabulary. Whether it may *flow* is the population gate's question, asked
                // in `arrangement::plane_index_setup`, not a door slam here.
                nacre_topo::SurfaceCache::Cylinder { .. } => {
                    let nacre_topo::Surface::Cylinder { motion, .. } = model.surface(face.surface)
                    else {
                        unreachable!(
                            "push_cylinder_raw pairs them, so a cylinder cache has a cylinder truth"
                        )
                    };
                    // **The world statement, not the stated frame's** — a translated cylinder's
                    // truth is written before its motion, and every consumer of this row (the
                    // gate's clearance arithmetic, the arrangement's circles and rulings) compares
                    // it against *world* planes. A row whose statement cannot be carried out to
                    // the world keeps none: the gate then refuses by its own name rather than
                    // measuring across two frames.
                    let def = model.world_cylinder_rat(face.surface).ok();
                    out.push(FaceRow::Cylinder(CylFaceInfo {
                        surf: face.surface,
                        face: Some(fh),
                        orient_sign: face.orientation.sign(),
                        // **The frame this row's description stands in**, which is the world
                        // once the statement has been carried out to it — not the provenance of
                        // the surface. The one reader is the restatement mirror below, whose
                        // question is exactly "which frames are in play here".
                        motion: motion.filter(|_| def.is_none()),
                        stretch: def.as_ref().and_then(|d| lateral_t_range(model, face, d)),
                        footprint: Footprint {
                            span: def
                                .as_ref()
                                .and_then(|d| lateral_axial_reach(model, face, d)),
                            theta: def
                                .as_ref()
                                .map_or(Theta::Whole, |d| lateral_theta_extent(model, face, d)),
                        },
                        stated: def.clone(),
                        def,
                    }));
                    continue;
                }
            };
            // **Outward is read off the face's statement, not re-derived from its loop.**
            // `orientation` relates the stored surface normal to "out of the solid" — the
            // same reading props and STEP already trust — so `n_out` is that product,
            // exact in direction by construction. A triangle's cross is not the source: on
            // rotated near-collinear corners the direction it gives back is the rounding (the
            // pad-eats-material defect). The winding is consulted — as the cross-check below,
            // not as the answer.
            let orient_sign = face.orientation.sign();
            let n_out = plane.normal() * f64::from(orient_sign);
            // **A face bounded by a circle-curve edge has area whatever its vertices do.** A disk
            // cap's outer loop is one circle edge with a single seam vertex; a half-disk's is an arc
            // and its chord with two. Neither spreads three loop points, and neither is degenerate.
            // A loop with no curved edge that spreads nothing is `DegenerateFace`: it bounds no area.
            // So is a curved loop on a plane whose points are not stated, though the area vector
            // needs none; no input reaches that refusal over the suite, the census and the sweeps.
            if !outer_loop_turns(model, face) {
                let curved =
                    face.outer
                        .half_edges
                        .iter()
                        .any(|he| match &model.edge_curve(he.edge) {
                            nacre_geom::Curve::Line(_) => false,
                            nacre_geom::Curve::Ellipse(_) | nacre_geom::Curve::PairArc(_) => true,
                        });
                let stated = matches!(
                    model.surface(face.surface),
                    nacre_topo::Surface::Plane {
                        points: nacre_topo::PlanePoints::Known(_),
                        ..
                    }
                );
                if !(curved && stated) {
                    return Err(reject(RejectReason::DegenerateFace));
                }
            }
            // **The plane's exact definition comes from the surface, not from the vertices.**
            //
            // Both are decided per surface, not per *solid* ("is this solid rotated?"): a
            // boolean's result carries no rotation provenance, so asking the solid would describe
            // every result face by its rounded triangle, and one wall would become two plane
            // classes on the next operation. The surface knows (its truth — points + motion),
            // and a result face reuses its operand's surface handle, so the answer
            // survives a chain of booleans.
            //
            // `tri_pt3` is an *oriented* plane witness, but the recorded triple belongs to the
            // *plane* — two faces sharing it can face opposite ways, and the implicit-point
            // `orient3d` reads the side `tri_pt3` spans. So every arm winds it to agree with
            // *this* face's outward, by the sign its own points turn against it.
            let wind = |mut w: [WitnessPoint; 3], turn: i8| -> [WitnessPoint; 3] {
                if turn < 0 {
                    w.swap(1, 2);
                }
                debug_assert!(
                    turns_outward_approx(&w, n_out) != Some(false),
                    "the truth's winding and the aligned cache disagree: face {fh:?} on {:?}",
                    face.surface
                );
                w
            };
            // **The plane's exact definition comes from its truth** — the witness triangle
            // (`rotated_vertex::plane_witness`, the one spelling the realization roads read too),
            // wound to this face's outward by the sign its turn runs against the plane times this
            // face's `orientation`. `rotated` is the routing signal "the witness does not state the
            // plane in the world", which makes every exact shortcut decline.
            let (tri_pt3, rotated, motion) = match model.surface(face.surface) {
                nacre_topo::Surface::Plane { points, motion, .. } => {
                    let motion = *motion;
                    let unmoved_known =
                        motion.is_none() && matches!(points, nacre_topo::PlanePoints::Known(_));
                    // An unmoved stated plane costs nothing worth timing.
                    let watch = (!unmoved_known).then(Watch::new);
                    let w = crate::rotated_vertex::plane_witness(model, face.surface)
                        .ok_or_else(|| reject(RejectReason::FrameOutOfRange))?;
                    if let Some(t) = watch {
                        t.charge(Sub::TriPt3);
                    }
                    (wind(w.points, w.turn * orient_sign), !w.world_exact, motion)
                }
                nacre_topo::Surface::Cylinder { .. } => {
                    unreachable!("a plane cache cannot carry a cylinder truth")
                }
            };
            // The loop's winding, cross-checked against the flag it stated. `validate` pins this
            // same invariant as `FaceMisoriented`; here it runs at every boolean in debug, on its
            // own reading — that separate check is why it exists. A failure is a producer bug — a
            // lying flag or a mis-wound loop — never a conditioning artifact: it reads the whole
            // loop's area vector, whose arcs carry a half-disk whose chord spans none. A face's
            // holes belong to the same invariant and `validate` owns them.
            debug_assert!(
                outer_area(model, face)
                    .normalize()
                    .is_some_and(|w| w.dot(n_out) > 0.5),
                "a face's outer winding must agree with its stated orientation: face {fh:?} on {:?}, {} outer half-edges, {} inner loops, orientation {:?}",
                face.surface,
                face.outer.half_edges.len(),
                face.inner.len(),
                face.orientation
            );
            let name = model.surface_name(face.surface).cloned();
            // **The witness must span a plane** — three collinear points lie on every plane
            // through their line, and `Judge::planes_coplanar` would read them as "on" whatever it
            // asked. A name is the proof: it is derived from exactly these points (a motion keeps
            // them non-collinear), and `plane_name_exact` is `None` only for collinear ones. The
            // other arms have theirs — a judged frame's probes are `(0,0)·(1,0)·(0,1)`, and a
            // `Through` datum over collinear vertices is refused where it is stated. What is
            // left is a nameless `Known` plane: collinear in production, or a test's raw push
            // (`push_plane_unregistered` skips the name), so only there is the question asked.
            if name.is_none()
                && let nacre_topo::Surface::Plane {
                    points: nacre_topo::PlanePoints::Known(pts),
                    ..
                } = model.surface(face.surface)
                && nacre_exact::plane_name_exact(pts[0], pts[1], pts[2]).is_none()
            {
                return Err(reject(RejectReason::DegenerateFace));
            }
            out.push(FaceRow::Plane(FaceInfo {
                base_rat: name.as_ref().and_then(|n| n.narrow()).copied(),
                world: WorldName::of(model, face.surface),
                name,
                surf: face.surface,
                face: Some(fh),
                plane,
                orient_sign,
                tri_pt3,
                rotated,
                motion,
            }));
        }
    }
    // **The mirror takes the strongest description — a restated plane rejoins its
    // solid's chain here.** The truth keeps a motion-fixed plane world-stated (the
    // invariant-plane restatement: one plane, one handle, no node), but this table is a
    // per-operation mirror, and a chain-borne description is strictly stronger when the
    // rest of the solid carries one: with every plane on one chain the shared-motion
    // roads answer exactly — a shared rotation must not turn exact questions into
    // assumed ones (`a_shared_rotation_still_assumes_nothing`). A fixed plane admits it
    // verbatim: its world points replayed through the chain still lie on the plane (the
    // chain maps the plane onto itself), and its world coefficients ARE its pre-motion
    // coefficients — bit-identical to the description the moved twin carried before the
    // restatement. Row-verbatim fixedness (`chain_preserves_plane_row`), not mere
    // set-fixedness: a sign-flipped row would poison determinant reads.
    //
    // The chain is chosen deterministically (lowest node index that qualifies) so replay
    // reproduces the table; a plane no chain fixes keeps its world description.
    let leaves = {
        let mut v: Vec<Handle<nacre_topo::MotionNode>> = out
            .iter()
            .filter_map(|r| match r {
                FaceRow::Plane(f) => f.motion,
                FaceRow::Cylinder(c) => c.motion,
            })
            .collect();
        v.sort_unstable_by_key(|h| h.index());
        v.dedup();
        v
    };
    if !leaves.is_empty() {
        for row in out.iter_mut() {
            // The restatement mirror is a plane story — a motion-fixed *cylinder*'s
            // restatement is separately deferred.
            let FaceRow::Plane(f) = row else { continue };
            if f.motion.is_some() {
                continue;
            }
            let Some(name) = f.base_rat else { continue };
            let nacre_topo::Surface::Plane {
                points: nacre_topo::PlanePoints::Known(pts),
                motion: None,
                sense,
            } = model.surface(f.surf)
            else {
                continue;
            };
            let Some(&c) = leaves
                .iter()
                .find(|&&c| model.chain_preserves_plane_row(c, &name))
            else {
                continue;
            };
            let Some(chain) = crate::rotated_vertex::motion_chain(model, c) else {
                continue;
            };
            let turned: Option<Vec<WitnessPoint>> = pts
                .iter()
                .map(|&b| crate::rotated_vertex::replay(WitnessPoint::at(b), &chain))
                .collect();
            let Some(w) = turned else { continue }; // conservative: keep the world description
            let mut w: [WitnessPoint; 3] = [w[0].clone(), w[1].clone(), w[2].clone()];
            // The same rule as the table's own witnesses, with the chain's handedness: `c` maps
            // the plane onto itself row for row, so it carries the plane's direction to itself,
            // and a reflection in it reverses the turn of the points it carries.
            let Some(parity) = crate::rotated_vertex::motion_parity(model, Some(c)) else {
                continue;
            };
            let turn = parity * sense.sign() * f.orient_sign;
            if turn < 0 {
                w.swap(1, 2);
            }
            debug_assert!(
                turns_outward_approx(&w, f.plane.normal() * f64::from(f.orient_sign))
                    != Some(false),
                "the restated winding and the aligned cache disagree on {:?}",
                f.surf
            );
            f.tri_pt3 = w;
            f.rotated = true;
            f.motion = Some(c);
        }
    }
    // **Two exact readings of one fact, each checking the other.** σ — the name against the
    // stored orientation — is read on the witness ([`nacre_judge::predicate::witness_name_sense`],
    // what `name_ints` folds by), and the truth states it outright
    // ([`Model::plane_name_sense`]): the witness's order came from the truth, so the two agree,
    // save that a restated row's witness speaks the restating chain's frame, whose reflection
    // reverses the points' turn and not the name. An identity between truths, not a reachable
    // failure — which is why it is an assertion.
    #[cfg(debug_assertions)]
    for row in &out {
        let FaceRow::Plane(f) = row else { continue };
        let Some(name) = f.name.as_ref() else {
            continue;
        };
        let Some(sigma) =
            nacre_judge::predicate::witness_name_sense(name, &f.tri_pt3, f.orient_sign)
        else {
            continue;
        };
        let restated = f.motion.filter(|_| model.surface_motion(f.surf).is_none());
        let parity = crate::rotated_vertex::motion_parity(model, restated).unwrap_or(1);
        debug_assert_eq!(
            model.plane_name_sense(f.surf).map(|s| s.sign() * parity),
            Some(sigma),
            "the witness's σ and the truth's disagree on {:?}",
            f.surf
        );
    }
    Ok(out)
}

/// **Whether a wound witness turns toward the outward, read in `f64`** — a debug cross-check that
/// the truth's winding rule and the aligned plane cache agree, never an answer. `None` where the
/// realized corners are too close to collinear for the reading to mean anything (`|cos| ≤ ½`,
/// the bar the face corners' check in `collect_planes` holds): there the rounding picks the
/// direction, and a check that fired on it would be checking the rounding.
fn turns_outward_approx(w: &[WitnessPoint; 3], n_out: Vector3) -> Option<bool> {
    let p = w.each_ref().map(|q| Vector3::from_array(q.coord_approx()));
    let cos = (p[1] - p[0]).cross(p[2] - p[0]).normalize()?.dot(n_out);
    (cos.abs() > 0.5).then_some(cos > 0.0)
}
