//! Vertices, edges, faces and shells: the pushes, their caches, and reachability.

use super::*;

impl Model {
    /// A vertex's cache — **the one road to a coordinate from a vertex**, read from the
    /// index-parallel store filled as each vertex is built. The coordinate piece is
    /// [`Model::vertex_point`] and the proven bound is [`PointCache::bound`]; read the whole when
    /// the variant itself — what the cache *knows* — is the question.
    #[inline]
    pub fn vertex_cache(&self, vh: Handle<Vertex>) -> &PointCache {
        #[cfg(debug_assertions)]
        Self::debug_guard(&self.vertices, vh);
        debug_assert_eq!(
            self.vertex_cache.len(),
            self.vertices.len(),
            "vertex cache out of step with the vertex store — push vertices through Model::push_vertex"
        );
        &self.vertex_cache[vh.index() as usize]
    }

    /// A vertex's realized coordinate — [`Model::vertex_cache`]'s coordinate piece.
    #[inline]
    pub fn vertex_point(&self, vh: Handle<Vertex>) -> Point3 {
        *self.vertex_cache(vh).value()
    }

    /// Push a vertex: its definition (the truth) plus its cache. **The road that builds a vertex,
    /// and the only one** — nothing else may add to the store.
    ///
    /// There is no `rebuild_vertex_cache` that *replaces* what is here: an operation realizes the
    /// definition *before* it pushes (`nacre_ops`'s push funnel), so what arrives is already the
    /// realization's memo ([`PointCache::Realized`]) or a named reason it is not
    /// ([`PointCache::Ceiling`], [`PointCache::Unrealized`]). A rebuild would matter only if a
    /// re-solve could disagree with what is here, and the exact-rounding realization does not: the
    /// census says so vertex by vertex, and nacre-ops'
    /// `vertex_caches_regenerate_from_their_definitions_at_the_end_of_a_log` asks every vertex of
    /// an arena again once its log has ended.
    ///
    /// **A second writer does exist, and it only ever raises**: `nacre_ops::refine_caches`
    /// lifts a `Ceiling` to `Realized` by paying for the realization this road would not. It cannot
    /// reach the other variants and cannot move a coordinate anywhere but closer to the truth, so
    /// what stays true of the cache behind this door is *append-only in accuracy*, not in bytes.
    #[doc(hidden)]
    pub fn push_vertex(&mut self, def: Vertex, cache: PointCache) -> Handle<Vertex> {
        match def {
            Vertex::ThreePlane([a, b, c]) => debug_assert!(
                a != b && b != c && a != c,
                "a three-plane definition needs three distinct planes"
            ),
            Vertex::OnSeam([a, b]) => {
                debug_assert!(a != b, "a seam vertex needs two distinct carriers")
            }
            Vertex::Pierce {
                planes: [a, b],
                cylinder,
                ..
            } => debug_assert!(
                a.index() < b.index() && cylinder != a && cylinder != b,
                "a pierce definition needs two sorted distinct planes and a distinct cylinder"
            ),
            Vertex::CylinderPair {
                plane,
                cylinders: [a, b],
                ..
            } => debug_assert!(
                a != b && plane != a && plane != b,
                "a cylinder-pair definition needs two distinct cylinders and a distinct plane"
            ),
            Vertex::PairCurve {
                cylinders: [a, b], ..
            } => debug_assert!(
                a != b,
                "a pair-curve definition needs two distinct cylinders"
            ),
        }
        let h = self.vertices.push(def);
        self.vertex_cache.push(cache);
        h
    }

    /// **Raise a [`PointCache::Ceiling`] to [`PointCache::Realized`]** — the second writer of the
    /// vertex cache, and the only thing it can do is make a coordinate more accurate.
    ///
    /// Deliberately not `set_vertex_cache`. It cannot reach the other two variants: an
    /// `Unrealized` coordinate has no realization behind it (raising it would be inventing one) and
    /// a `Realized` one is already the realization. The debug assert is the type saying so out loud
    /// — the caller that pays for the realization is `nacre_ops::refine_caches`, and its own
    /// contract is that it looks at nothing else.
    ///
    /// **Anything derived from this coordinate is now stale**, starting with the edge curves the
    /// endpoints decide ([`Model::rebuild_edge_cache`]). The paying caller is responsible for that,
    /// because it is the one that knows whether it moved anything at all.
    #[doc(hidden)]
    pub fn refine_vertex_cache(&mut self, vh: Handle<Vertex>, coord: Point3, bound: [Mag; 3]) {
        #[cfg(debug_assertions)]
        Self::debug_guard(&self.vertices, vh);
        let slot = &mut self.vertex_cache[vh.index() as usize];
        debug_assert!(
            matches!(slot, PointCache::Ceiling { .. }),
            "only a Ceiling is raised, not {slot:?}"
        );
        *slot = PointCache::Realized {
            value: coord,
            bound,
        };
    }

    /// An edge's cache — **the one road to a curve from an edge**, read from the index-parallel
    /// store filled as each edge is built: the realized curve and what is known of it. The curve
    /// piece is [`Model::edge_curve`].
    #[inline]
    pub fn edge_cache(&self, e: Handle<Edge>) -> &EdgeCache {
        #[cfg(debug_assertions)]
        Self::debug_guard(&self.edges, e);
        debug_assert_eq!(
            self.edge_cache.len(),
            self.edges.len(),
            "edge cache out of step with the edge store — push edges through Model::push_edge"
        );
        &self.edge_cache[e.index() as usize]
    }

    /// An edge's realized curve — [`Model::edge_cache`]'s curve piece.
    #[inline]
    pub fn edge_curve(&self, e: Handle<Edge>) -> Curve {
        self.edge_cache(e).to_geom()
    }

    /// Push an edge: canonicalize the carrier pair, derive its curve, fill the cache — the one
    /// write road. `piece` is named over `surfaces` as given; where the pair is stored the other way
    /// round, its name is turned with it here. Refused, by cause ([`EdgeDecline`]), when the curve
    /// does not derive; the caller says what that cause means for it. A rim is `[v, v]` and NOT degenerate — the
    /// circle arm never reads the endpoints (see [`Model::derive_edge_curve`]).
    ///
    /// `given` asks the pusher for what it can realize of the truth where this crate cannot
    /// ([`EdgeGiven`]) — asked only when this crate's own roads do not answer, so «what the truth
    /// answers here» is decided in one place; a pusher that realizes nothing answers
    /// [`EdgeGiven::NONE`].
    #[doc(hidden)]
    pub fn push_edge(
        &mut self,
        surfaces: [Handle<Surface>; 2],
        vertices: [Handle<Vertex>; 2],
        piece: EdgePiece,
        given: impl FnOnce(&Model) -> EdgeGiven,
    ) -> Result<Handle<Edge>, EdgeDecline> {
        let (surfaces, piece) = Edge::stored(surfaces, piece);
        self.keep_pair_reading(surfaces, piece);
        let mut asked = EdgeGiven::NONE;
        let cache = self.derive_edge_cache(surfaces, vertices, piece, |m| {
            asked = given(m);
            asked
        })?;
        self.keep_given(surfaces, asked);
        let h = self.edges.push(Edge {
            surfaces,
            vertices,
            piece,
        });
        self.edge_cache.push(cache);
        Ok(h)
    }

    /// Push a face — **the door that carries the face invariant**.
    ///
    /// Unlike [`Model::push_vertex`] this pairs no cache with the truth, because a face has
    /// none (`surface_cache`/`edge_cache`/`vertex_cache` exist; a face cache does not). What this
    /// door is worth is therefore the **invariant**, not cache-sync: a face whose loops do not
    /// close is a face no consumer can walk, and this says so at the moment it is built.
    ///
    /// **Measured**: every face the production road builds satisfies this, live or superseded,
    /// across the boolean / twice-cut / cylinder / tilted-frame fixtures, with no fixture exempted.
    #[doc(hidden)]
    pub fn push_face(&mut self, face: Face) -> Handle<Face> {
        debug_assert!(
            (face.surface.index() as usize) < self.surfaces.len(),
            "a face names a surface the arena does not hold"
        );
        debug_assert!(
            !face.outer.half_edges.is_empty(),
            "a face's outer loop has no half-edges"
        );
        for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
            debug_assert!(
                !lp.half_edges.is_empty(),
                "a face's inner loop has no half-edges"
            );
            let n = lp.half_edges.len();
            for i in 0..n {
                let (he, nx) = (lp.half_edges[i], lp.half_edges[(i + 1) % n]);
                debug_assert_eq!(
                    self.he_ends(he)[1],
                    self.he_start(nx),
                    "a face loop does not close at half-edge {i}"
                );
            }
        }
        self.faces.push(face)
    }

    /// Push a shell — [`Model::push_face`]'s twin, and a cache-less door for the same reason.
    ///
    /// **Measured before it shipped**: across the same fixtures no shell the production road
    /// builds is empty or names a face outside the arena, live or superseded (36 shells, 0 and 0).
    #[doc(hidden)]
    pub fn push_shell(&mut self, shell: Shell) -> Handle<Shell> {
        debug_assert!(
            !shell.faces.is_empty(),
            "a shell with no faces bounds nothing"
        );
        debug_assert!(
            shell
                .faces
                .iter()
                .all(|f| (f.index() as usize) < self.faces.len()),
            "a shell names a face the arena does not hold"
        );
        self.shells.push(shell)
    }

    /// Discard the edge-curve caches of `solids` (live solids) and derive them afresh, asking
    /// `given` for each edge what its pusher would realize ([`EdgeGiven`], asked as
    /// [`Model::push_edge`] asks it) — the «cache, not truth» warrant: nothing is lost, because
    /// nothing there was truth. The pieces the pushers gave (directions, centres, tilts) are
    /// discarded with the curves (`given_by_pair` is the same kind of cache — all of it, a pair
    /// outside `solids` is asked again by the next push that needs it), so every given piece is
    /// asked again rather than read back.
    /// **Only reachable edges are re-derived, and a superseded one keeps what it has.**
    /// The arena is append-only, so most of what is in it is dead: measured, a boolean corner has
    /// 24 dead edges of 48, a twice-cut one 60 of 108, a thrice-moved box 36 of 48. Re-deriving
    /// those costs the work twice over.
    ///
    /// **A curve today's numbers cannot build keeps the cache it has.** A caller moves the numbers
    /// between a push and this ([`Model::refine_vertex_cache`], [`Model::refine_surface_cache`]), and
    /// closer numbers can fail where the others built: a straight edge's two ends can round to one
    /// point (`EdgeDecline::Coincident`), and so can those of a stretch of two cylinders' curve
    /// (`EdgeDecline::Degenerate`). What was built before is the same truth, rounded
    /// from the caches that stood then. The other refusals are the truth's, which nothing moves, so
    /// one of those is a defect and panics.
    ///
    /// **Only `solids`' edges are re-derived** — the live set, or the part of it a caller is about to
    /// write. An edge outside keeps its curve, so a hidden edge on a surface the caller refined first
    /// (surfaces are shared: a copy restates its source's) keeps the bits it was derived with — the
    /// same truth, rounded from the cache that stood then.
    #[doc(hidden)]
    pub fn rebuild_edge_cache(
        &mut self,
        solids: &[Handle<Solid>],
        mut given: impl FnMut(&Model, Handle<Edge>) -> EdgeGiven,
    ) {
        let reach = self.reachable_from(solids);
        self.given_by_pair.clear();
        let mut asked = Vec::new();
        let stood = |e: Handle<Edge>| self.edge_cache[e.index() as usize].clone();
        let cache = self
            .edges
            .iter()
            .map(|(eh, e)| match reach.edges.contains(&eh) {
                true => {
                    let mut got = EdgeGiven::NONE;
                    let anew = self.derive_edge_cache(e.surfaces, e.vertices, e.piece, |m| {
                        got = given(m, eh);
                        got
                    });
                    asked.push((e.surfaces, got));
                    match anew {
                        Ok(cache) => cache,
                        Err(EdgeDecline::Coincident | EdgeDecline::Degenerate) => stood(eh),
                        Err(e) => panic!("a live edge's truth says no curve: {e}"),
                    }
                }
                false => stood(eh),
            })
            .collect();
        self.edge_cache = cache;
        for (surfaces, got) in asked {
            self.keep_given(surfaces, got);
        }
    }

    /// The vertices a half-edge runs between, in the order its loop walks them, `[start, end]`:
    /// its edge's `vertices` read at [`HalfEdge::end_slots`].
    ///
    /// Total: every edge has both endpoints by type, and a closed rim
    /// states that by repeating its seam vertex — `[v, v]`, so both ends are `v` either way.
    /// A standalone full circle with no seam would have no ends, but the type does not
    /// express that form: it is a wireframe/open-shell element, which the kernel does not model.
    // A traversal accessor, not an analysis — the same kind of thing as `Model::reachable`, and the
    // reason it lives here: walking a loop's corners is the first thing every consumer above does, and
    // one walk is one failure policy. The seamless full circle is a v1 non-goal; nothing guards it
    // because nothing can build it.
    #[inline]
    pub fn he_ends(&self, he: HalfEdge) -> [Handle<Vertex>; 2] {
        let v = self.edges.get(he.edge).vertices;
        he.end_slots().map(|s| v[s])
    }

    /// The vertex a half-edge starts at — the first of [`Model::he_ends`].
    #[inline]
    pub fn he_start(&self, he: HalfEdge) -> Handle<Vertex> {
        self.he_ends(he)[0]
    }

    /// **An edge's curve, derived from what the model already holds** — the edge's
    /// truth/cache split: the carriers, the piece and the endpoints decide the curve, so the
    /// stored one is a cache that can be discarded and regenerated.
    ///
    /// Dispatch by carrier type:
    /// * **Plane × Plane**: the line through the start
    ///   vertex, along the truth's direction where the truth names one — the two planes' world
    ///   names meet in the direction of their normals' exact cross product
    ///   ([`nacre_exact::meet_direction_f64`], the nearest `f64` unit vector) — turned to run
    ///   from the start vertex to the end. Where a plane has no world name the direction is the one `given` carries — the same
    ///   meet, realized by whoever can replay the plane's chain — and only where nothing gives
    ///   one, the two endpoint coordinates' difference.
    ///   An endpoint pair that coincides is [`EdgeDecline::Coincident`] (a degenerate line — the
    ///   check lives in the straight arms).
    /// * **Plane × Cylinder**: **which** curve is the truth's — how the plane stands to the axis
    ///   ([`Model::plane_cylinder_relation`], exact): along it, a ruling — a line along the cylinder
    ///   cache's axis; across it, a rim or an arc of one — the circle centred where the truth's axis
    ///   crosses the truth's plane, the nearest `f64` of that exact meet (where the cylinder has no
    ///   world statement or the cap no narrow world name, the meet the pusher realizes by replaying
    ///   the chain — `given`; the caches' `f64` meet only where nobody answers), with the
    ///   **cylinder cache's** frame
    ///   (`axis direction`, `ref_dir`, `radius`) stored bit for bit; every rim's cache comes from
    ///   here (`push_edge` fills it by this derivation), so tessellation's `θ` parameterization is
    ///   the cylinder's. The endpoints are not read: a full rim is a closed edge (`[v, v]`), which
    ///   is not a degeneracy. A plane oblique to the axis gives the same circle tilted onto it — an
    ///   ellipse at the cylinder's own θ — by the truth's tilt where the truth is stated in the
    ///   world ([`nacre_exact::rim_tilt_f64`]) or the pusher realizes it (`given`), and only where
    ///   nobody answers by the plane cache's normal ([`nacre_geom::Ellipse::tilted_into`]); numbers
    ///   that cannot say the tilt are [`EdgeDecline::Degenerate`]; a pair whose truths cannot be
    ///   placed in one frame is [`EdgeDecline::Unstated`].
    ///
    ///   **The kind is the truth's, so the «discard and regenerate» warrant holds for it
    ///   too**: a regenerated cache is the same kind of curve, and every reader that dispatches
    ///   on the cached curve's kind reads the truth's kind. The *values* are the cache's (the
    ///   centre, the frame) — a curve is a measurement.
    ///
    ///   **On a circle carrier, the vertex *order* says which arc**: two distinct
    ///   endpoints cut a circle into two pieces the endpoints alone cannot tell apart, so
    ///   `[A, B]` means the piece from A to B **counter-clockwise about the axis direction**,
    ///   and the two complementary arcs between one vertex pair are the two orders. Producers
    ///   uphold this (`boolean`'s edge welding keys arcs in CCW order); the curve stored here is
    ///   the whole circle either way. Every consumer reads it the same way: tessellation
    ///   samples from `θ(v0)` round to `θ(v1)` (`sample_curve`), and the three that add each arc's circular segment to a chord polygon take Δθ from the
    ///   same order — `validate`'s `loop_winding`, `props`' face integrals and the boolean's
    ///   `outer_area`. **A closed edge `[v, v]` is the whole turn**: `Δθ = τ`, and which way it
    ///   runs is its half-edge's `forward` — its ends, being one vertex, say neither. Every one of
    ///   those readers branches on `v0 == v1` for it (a groove's tip touching a cap's rim puts such
    ///   an edge in a loop of several).
    /// * **Cylinder × Cylinder**: axes parallel ([`Model::cylinder_pair_relation`], exact) — a ruling
    ///   both share, a line along the first cylinder cache's axis. Axes not parallel: the stretch
    ///   of the pair's curve the piece and the ends name ([`EdgePiece::Of`]), its branches read
    ///   exactly, and its numbers the two cylinder caches', the two ends' and what the statements say
    ///   stands between the two ([`nacre_geom::PairBetween`]) — evaluated from them, with no fit
    ///   ([`nacre_geom::PairArc`]). One cylinder twice (no edge separates a surface from itself), or
    ///   no piece named on such a pair, is [`EdgeDecline::TwoCylinders`]; a piece that does not run
    ///   between the ends is [`EdgeDecline::NoPiece`]; what is not read in one frame is
    ///   [`EdgeDecline::Unstated`].
    #[doc(hidden)]
    pub fn derive_edge_curve(
        &self,
        surfaces: [Handle<Surface>; 2],
        vertices: [Handle<Vertex>; 2],
        piece: EdgePiece,
        given: impl FnOnce(&Model) -> EdgeGiven,
    ) -> Result<Curve, EdgeDecline> {
        let (surfaces, piece) = Edge::stored(surfaces, piece);
        self.derive_edge_cache(surfaces, vertices, piece, given)
            .map(|c| c.to_geom())
    }

    /// [`Model::derive_edge_curve`]'s curve with what is known of it ([`EdgeCache`]): each part's
    /// bound where it is the truth's correct rounding, the weakest part's standing otherwise.
    fn derive_edge_cache(
        &self,
        surfaces: [Handle<Surface>; 2],
        vertices: [Handle<Vertex>; 2],
        piece: EdgePiece,
        given: impl FnOnce(&Model) -> EdgeGiven,
    ) -> Result<EdgeCache, EdgeDecline> {
        if let EdgeShape::Stretch(stretch) = self.edge_shape(surfaces, vertices, piece)? {
            return self.pair_arc_cache(&stretch, vertices);
        }
        // The pusher is asked at most once, and only where this crate's own roads do not answer;
        // a rim may need two of its pieces.
        let mut given = Some(given);
        let mut asked = None;
        let mut ask = |m: &Model| -> EdgeGiven {
            *asked.get_or_insert_with(|| (given.take().expect("the pusher is asked once"))(m))
        };
        // A straight edge runs through its start vertex. Its direction is the truth's where the
        // truth names one (`exact`, rounded once, turned to run from the start vertex to the end —
        // `road` its bound); otherwise it is the endpoints' own difference, and `road` says why no
        // truth gave one.
        let line =
            |exact: Option<[f64; 3]>, road: Road<[Mag; 3]>| -> Result<EdgeCache, EdgeDecline> {
                let p0 = self.vertex_point(vertices[0]);
                let p1 = self.vertex_point(vertices[1]);
                let curve = match exact {
                    None => Line::through_points(p0, p1).ok_or(EdgeDecline::Coincident)?,
                    Some(u) => {
                        let d = p1 - p0;
                        if d.norm_squared() <= 0.0 {
                            return Err(EdgeDecline::Coincident);
                        }
                        let along = Vector3::from_array(u).dot(d);
                        // `0.0 - c` turns a component exactly and keeps a zero `+0.0`.
                        let u = if along < 0.0 { u.map(|c| 0.0 - c) } else { u };
                        Line::from_point_unit_direction(p0, Vector3::from_array(u))
                    }
                };
                let known = self
                    .vertex_cache(vertices[0])
                    .road()
                    .and(road)
                    .map(|(point, direction)| LineBound { point, direction });
                Ok(EdgeCache::Line {
                    cache: Cache::known(curve, known),
                })
            };
        // A piece the derivation reads off a given road: its value where realized, its reason else.
        let split =
            |r: Road<([f64; 3], [Mag; 3])>| (r.realized().map(|(v, _)| v), r.map(|(_, b)| b));
        match (
            self.surface_cache(surfaces[0]),
            self.surface_cache(surfaces[1]),
        ) {
            (SurfaceCache::Plane { .. }, SurfaceCache::Plane { .. }) => {
                let road = self.known_piece(
                    surfaces,
                    self.world_line_direction_f64(surfaces),
                    |g| g.direction,
                    || ask(self),
                );
                let (exact, road) = split(road);
                line(exact, road)
            }
            (SurfaceCache::Plane { cache: p, .. }, SurfaceCache::Cylinder { cache: c })
            | (SurfaceCache::Cylinder { cache: c }, SurfaceCache::Plane { cache: p, .. }) => {
                let cylinder = c.road();
                let (p, c) = (p.value(), c.value());
                let (plane, cyl) = match self.surface_cache(surfaces[0]) {
                    SurfaceCache::Plane { .. } => (surfaces[0], surfaces[1]),
                    SurfaceCache::Cylinder { .. } => (surfaces[1], surfaces[0]),
                };
                let relation = self.plane_cylinder_relation(plane, cyl);
                if let Some(nacre_exact::AxisRelation::Along) = relation {
                    return line(
                        Some(c.axis().direction().as_array()),
                        cylinder.map(|b| b.axis),
                    );
                }
                let Some(across_or_oblique) = relation else {
                    return Err(EdgeDecline::Unstated);
                };
                let axis = c.axis();
                // The centre — where the axis meets the plane — is the truth's where the truth is
                // stated in the world. A cylinder its chain does not carry to the rationals (a turn
                // off the quarters, a frame along an irrational axis length) has no rational centre
                // here — its chain needs replaying,
                // which this crate cannot do — so the pusher is asked; only where nobody answers
                // does the caches' meet stand.
                let road = self.known_piece(
                    surfaces,
                    self.world_rim_centre_f64(cyl, plane).map(|c| c.as_array()),
                    |g| g.centre,
                    || ask(self),
                );
                let (exact, centre) = split(road);
                let center = match exact {
                    Some(truth) => Point3::from_array(truth),
                    None => nacre_geom::intersect::line_plane(&axis, p)
                        .ok_or(EdgeDecline::Degenerate)?,
                };
                // The frame is the cylinder cache's, bit for bit — a rim has no frame of its own,
                // so it is as correctly rounded as that cache is, never less.
                let circle =
                    Ellipse::from_unit_frame(center, axis.direction(), c.ref_dir(), c.radius())
                        .ok_or(EdgeDecline::Degenerate)?;
                match across_or_oblique {
                    nacre_exact::AxisRelation::Across => {
                        let known = centre.and(cylinder).map(|(centre, b)| EllipseBound {
                            centre,
                            axis: b.axis,
                            ref_dir: b.ref_dir,
                            radius: b.radius,
                            tilt: None,
                        });
                        Ok(EdgeCache::Ellipse {
                            cache: Cache::known(circle, known),
                        })
                    }
                    // `Oblique` (`Along` returned above): the plane tilts the circle onto itself —
                    // by the truth's tilt where the truth is stated in the world (correctly
                    // rounded) or the pusher realizes it, else by the plane cache's normal. Numbers
                    // that cannot say the tilt (one along the axis, or none at all) are a degenerate
                    // curve, not a circle.
                    _ => {
                        let road = self.known_piece(
                            surfaces,
                            self.world_rim_tilt_f64(cyl, plane),
                            |g| g.tilt,
                            || ask(self),
                        );
                        let curve = match road {
                            Road::Realized((t, _)) => circle.with_tilt(t),
                            _ => circle.tilted_into(p.normal()),
                        }
                        .ok_or(EdgeDecline::Degenerate)?
                        .with_axis_point(axis.origin());
                        let known = centre.and(cylinder).and(road.map(|(_, b)| b)).map(
                            |((centre, b), tilt)| EllipseBound {
                                centre,
                                axis: b.axis,
                                ref_dir: b.ref_dir,
                                radius: b.radius,
                                tilt: Some(tilt),
                            },
                        );
                        Ok(EdgeCache::Ellipse {
                            cache: Cache::known(curve, known),
                        })
                    }
                }
            }
            // Two cylinders with no piece named have parallel axes (`edge_shape`), and meet on
            // rulings — straight lines along the axis, like the `Along` arm above; the cache gives
            // the direction.
            (SurfaceCache::Cylinder { cache: c }, SurfaceCache::Cylinder { .. }) => line(
                Some(c.value().axis().direction().as_array()),
                c.road().map(|b| b.axis),
            ),
        }
    }

    /// **The direction two planes meet in, from their world names** — the nearest `f64` unit
    /// vector of their normals' exact cross product ([`nacre_exact::meet_direction_f64`]), unsigned
    /// (a line edge turns it toward its end vertex). `None` where a component is one no normal
    /// `f64` says, and where either is not a plane with a world name: that direction needs the
    /// plane's chain replayed, which a caller that can do it
    /// hands to [`Model::derive_edge_curve`] as [`EdgeGiven::direction`] — and the derivation asks
    /// this first ([`Model::known_piece`]), so the one spelling of «the names answer» is here.
    #[doc(hidden)]
    pub fn world_line_direction_f64(&self, surfaces: [Handle<Surface>; 2]) -> Option<[f64; 3]> {
        let a = self.world_plane_name(surfaces[0]).ok()?;
        let b = self.world_plane_name(surfaces[1]).ok()?;
        nacre_exact::meet_direction_f64(&a, &b)
    }

    /// **What is known of one piece of an edge's truth** ([`EdgeGiven`]'s, read by `pick`) — the
    /// one order every piece is asked in: the world statements' answer (`world`, the nearest `f64`s,
    /// half an ulp each — why it comes first is [`Model::world_line_direction_f64`]'s), else what a
    /// pusher realized for this carrier pair before ([`Model::given_by_pair`] — why it comes before
    /// the pusher), else what the pusher answers now (`ask`).
    fn known_piece<const N: usize>(
        &self,
        surfaces: [Handle<Surface>; 2],
        world: Option<[f64; N]>,
        pick: fn(EdgeGiven) -> Piece<N>,
        ask: impl FnOnce() -> EdgeGiven,
    ) -> Piece<N> {
        match world {
            Some(v) => Road::Realized((v, v.map(nacre_exact::half_ulp))),
            None => match pick(self.kept_given(surfaces)) {
                kept @ Road::Realized(_) => kept,
                _ => pick(ask()),
            },
        }
    }

    /// What pushers gave for this carrier pair so far ([`EdgeGiven::NONE`] where nothing).
    fn kept_given(&self, surfaces: [Handle<Surface>; 2]) -> EdgeGiven {
        self.given_by_pair
            .get(&Edge::carrier_pair(surfaces[0], surfaces[1]))
            .copied()
            .unwrap_or(EdgeGiven::NONE)
    }

    /// File what a pusher realized under its carrier pair (canonical order), piece by piece.
    fn keep_given(&mut self, surfaces: [Handle<Surface>; 2], given: EdgeGiven) {
        if given == EdgeGiven::NONE {
            return;
        }
        let kept = self
            .given_by_pair
            .entry(Edge::carrier_pair(surfaces[0], surfaces[1]))
            .or_insert(EdgeGiven::NONE);
        keep(&mut kept.direction, given.direction);
        keep(&mut kept.centre, given.centre);
        keep(&mut kept.tilt, given.tilt);
    }

    /// **A rim's centre, realized from the truth** — the cylinder's world statement meets its
    /// cap's world name ([`nacre_exact::axis_plane_meet`], the one spelling of that meet), each
    /// coordinate the nearest `f64` (`Rat::to_f64`, the rounding the cylinder cache's origin takes).
    /// `None` where either carrier has no world statement, the cap's name is `Wide`, or the
    /// arithmetic leaves `i128`.
    fn world_rim_centre_f64(&self, cyl: Handle<Surface>, plane: Handle<Surface>) -> Option<Point3> {
        let def = self.world_cylinder_rat_unchecked(cyl).ok()?;
        let name = self.world_plane_name(plane).ok()?;
        let c = nacre_exact::axis_plane_meet(name.narrow()?, &def.origin(), &def.dir())?;
        Some(Point3::from_array(c.map(|r| r.to_f64())))
    }

    /// **A tilted rim's tilt, realized from the truth** — the cylinder's world statement and its
    /// plane's world name ([`nacre_exact::rim_tilt_f64`], the nearest `f64`s). `None` where either has
    /// no world statement, the plane holds the axis direction, or a component is one no normal
    /// `f64` says.
    fn world_rim_tilt_f64(&self, cyl: Handle<Surface>, plane: Handle<Surface>) -> Option<[f64; 2]> {
        let def = self.world_cylinder_rat_unchecked(cyl).ok()?;
        nacre_exact::rim_tilt_f64(&self.world_plane_name(plane).ok()?, &def)
    }

    /// The handles reachable from the live solids — the live model.
    ///
    /// Superseded cells left in the append-only arena are excluded (nothing live
    /// references them). Every step is bounds-guarded, so this is safe even on a
    /// corrupt or partially-built model (a dangling handle simply prunes that
    /// branch; `validate`'s reference-integrity check reports it separately).
    pub fn reachable(&self) -> Reachable {
        self.reachable_from(&self.live_solids)
    }

    /// The handles reachable from `solids` — [`Model::reachable`]'s walk over the solids given.
    ///
    /// For a caller that works on part of the model: an application's model holds more live
    /// solids than it shows (copies, values a script keeps), and a walk over all of them pays for
    /// what nobody sees. Two solids share no cell, so the closure of a subset is exactly those
    /// solids' cells; surfaces are not cells and can be shared ([`Reachable`] holds none).
    pub fn reachable_from(&self, solids: &[Handle<Solid>]) -> Reachable {
        let mut r = Reachable::default();
        for &solid_h in solids {
            if !in_bounds(solid_h, &self.solids) {
                continue;
            }
            let solid = self.solids.get(solid_h);
            for &shell_h in std::iter::once(&solid.outer).chain(solid.cavities.iter()) {
                if !in_bounds(shell_h, &self.shells) || !r.shells.insert(shell_h) {
                    continue;
                }
                for &face_h in &self.shells.get(shell_h).faces {
                    if !in_bounds(face_h, &self.faces) || !r.faces.insert(face_h) {
                        continue;
                    }
                    let face = self.faces.get(face_h);
                    for lp in std::iter::once(&face.outer).chain(face.inner.iter()) {
                        for he in &lp.half_edges {
                            if !in_bounds(he.edge, &self.edges) || !r.edges.insert(he.edge) {
                                continue;
                            }
                            for v in self.edges.get(he.edge).vertices {
                                if in_bounds(v, &self.vertices) {
                                    r.vertices.insert(v);
                                }
                            }
                        }
                    }
                }
            }
        }
        r
    }
}

/// One piece of an edge's truth as a road came to it: its nearest `f64`s with their bounds.
type Piece<const N: usize> = Road<([f64; N], [Mag; N])>;

/// File a pusher's piece in its slot: only a realized piece is kept, and never over one already
/// realized — a road that stopped for this pusher may answer the next, and a realized piece is the
/// truth's rounding whoever realized it.
fn keep<T>(slot: &mut Road<T>, piece: Road<T>) {
    if !matches!(slot, Road::Realized(_)) && matches!(piece, Road::Realized(_)) {
        *slot = piece;
    }
}
