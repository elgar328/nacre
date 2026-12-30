use super::*;
/// The identity of the motion a plane was moved by — `0` for none, else the motion-history leaf's
/// index plus one — what [`PlaneWitness::chain_id`](nacre_judge::predicate::PlaneWitness::chain_id)
/// reports.
///
/// **Identity by handle, not by hash.** A 64-bit `DefaultHasher` digest of the chain would do worse
/// than slow a judgement on a collision: it would make the shared-motion shortcuts read two
/// incompatible pre-motion frames as one, answering a different question with full confidence.
/// The motion-history leaf is the canonical name of "which motion": equal handles are the same
/// chain by construction, and two structurally-equal chains under different handles are a
/// conservative miss. The three witnesses share one chain by construction — `collect_planes`
/// builds all three from the same surface truth — so there is nothing to cross-check.
pub(super) fn chain_id_of(motion: Option<Handle<nacre_topo::MotionNode>>) -> u64 {
    motion.map_or(0, |leaf| leaf.index() as u64 + 1)
}

/// One plane of the arrangement, indexed by a **dense** class id.
///
/// The face table cannot answer "which plane" without a convention: a class holds faces from both
/// operands, and two of them can face opposite ways, so there is no such thing as *the* plane's
/// outward normal. What a plane has is a **frame** — the class root's stored normal, which is the
/// way its truth faces (`Surface::Plane::sense` against its points; the `f64` cache follows it, and
/// no direction is read off that cache) — and the only
/// direction fact anyone needs from it is [`WorkingPlane::frame_sign`]. Everything else here is a
/// witness: three points known to lie on this plane, used to reconstruct it exactly.
#[derive(Clone)]
pub(crate) struct WorkingPlane {
    pub(crate) plane: Plane,
    /// The class root's exact rational coefficients — see [`FaceInfo::base_rat`].
    pub(crate) base_rat: Option<[nacre_exact::Rat; 4]>,
    /// The class root's statement **in the world** — see [`FaceInfo::world`]. The judge reads its
    /// narrow projection ([`Judge::world_rat`](crate::tolerant::Judge::world_rat)) — the one
    /// description the cylinder roads compare against a world axis — and the same turned to face
    /// the way the plane does
    /// ([`Judge::stored_world_rat`](crate::tolerant::Judge::stored_world_rat)).
    pub(crate) world: Result<WorldName, nacre_topo::WorldFail>,
    /// The class's representative surface — what `assemble_fuse_cut` records in a
    /// `Vertex::ThreePlane`.
    pub(crate) surf: Handle<Surface>,
    /// The witness as exact `WitnessPoint` definitions (the root face's), borrowed by every predicate.
    pub(crate) tri_pt3: [WitnessPoint; 3],
    /// Whether the root face's witness does not state its plane in the world — copied from it
    /// together with `tri_pt3` so the pair cannot disagree. See [`FaceInfo::rotated`].
    pub(crate) rotated: bool,
    /// `+1` when the plane's stored normal agrees with the root face's outward normal, `-1` when
    /// they oppose. This *is* the label frame: `[A_above, A_below, …]` is defined about the class
    /// root's stored normal, and this sign is what relates it to material. Precomputed here so the
    /// two `debug_assert`s that guard the convention run once, at construction.
    ///
    /// **And it is the chart's frame.** The arrangement's cell walk keeps a cell **on the
    /// left of its boundary's travel in the root face's outward frame**, `n_out = frame_sign ·
    /// n_P` — so any rule that turns a 3D fact stated against the stored normal into *which
    /// half-edge's cell* multiplies by this sign exactly once. Two rules do (the ⊥ road's
    /// cut-circle disk side in `emit_faces`, the ∥ road's `ruling_interior_is_even`), and this
    /// sentence is their one home; its population is a face lying on a **seed plane** with its
    /// outward along +axis (`Model::new` plants x = 0, y = 0, z = 0 with cache direction −axis),
    /// which a max-side face reaches by a translation or a rotation.
    pub(crate) frame_sign: i8,
    /// Which motion the root face's plane carries — see [`chain_id_of`]. Planes with one nonzero
    /// id share a pre-motion frame, which their names (`name_ints`) speak.
    pub(crate) chain_id: u64,
    /// The class root's name integers, folded to the stored orientation
    /// ([`nacre_judge::predicate::name_stored_ints`]), with their nearest `f64` spellings. `None`
    /// when the root's surface has no name.
    ///
    /// **The judge's exact answers read this and nothing else** — the name-integer road (the
    /// filters over the nearest spellings, then the integers): an unmoved plane's name for the
    /// world, a moved plane's for its pre-motion frame. The name is derived from the plane's
    /// defining points without rounding, so a predicate over it answers for the truth. The plane
    /// cache's coefficients (`plane`) and the face corners' caches are rounded images: a shortcut
    /// that read them and checked them only against each other answered for the rounded model —
    /// measured, a box whose corner lies on a wall exactly (`3·0.1 = 0.3`) was judged off it and
    /// the common refused.
    pub(crate) name_ints: Option<nacre_judge::predicate::NameInts>,
    /// **The points of two cylinders' curves on this class** ([`super::NamedPoint`]), by name; where
    /// each is, the operation's one table says ([`crate::combinatorics::pair_point_at`]).
    pub(crate) pair_points: Vec<PairPointName>,
    /// The names the class's lines give those points: one per point and per further class through it.
    pub(crate) pair_lines: Vec<PairLineName>,
}

/// **A point of two cylinders' curve on the line of two plane classes, as that line names it** — a
/// pierce of one of the two cylinders ([`crate::combinatorics::pair_point_on_line`] gives the name).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PairLineName {
    /// The line's other class.
    pub(crate) other: usize,
    /// The point.
    pub(crate) name: PairPointName,
    /// The cylinder the pierce is of.
    pub(crate) cyl: usize,
    /// Which of the line's crossings with it, along the line of the two classes in ascending order.
    pub(crate) root: nacre_exact::quad::QuadRoot,
}

/// The name of a point of two cylinders' curve — a [`crate::combinatorics::NodeKind::PairPoint`]'s
/// cylinder classes, the lower first, and rank.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PairPointName {
    pub(crate) cyls: [usize; 2],
    pub(crate) rank: usize,
}

impl WorkingPlane {
    /// **Why a reader that needs this class's narrow world statement has none** — the one place
    /// the cause is decided: a truth that states no rational world image is geometry (`Unstated`),
    /// a statement `Rat` cannot hold is width (`Width`). A `Wide` name has a world statement but no
    /// narrow projection, so it is width too. Each road says the cause in its own words
    /// ([`Self::world_absent`], `combinatorics::RulingNameFail`).
    pub(crate) fn world_absent_cause(&self) -> nacre_topo::WorldFail {
        match self.world {
            Ok(_) | Err(nacre_topo::WorldFail::Width) => nacre_topo::WorldFail::Width,
            Err(nacre_topo::WorldFail::Unstated) => nacre_topo::WorldFail::Unstated,
        }
    }

    /// [`Self::world_absent_cause`] as a refusal: width is `WitnessNotRational`, geometry
    /// `CylinderGateUndecided`.
    pub(crate) fn world_absent(&self) -> RejectReason {
        match self.world_absent_cause() {
            nacre_topo::WorldFail::Width => RejectReason::WitnessNotRational,
            nacre_topo::WorldFail::Unstated => RejectReason::CylinderGateUndecided,
        }
    }

    /// **The side of this class every point of `q` provably lies on**, strictly — `None` when a
    /// point is on the plane or not proved off it, when the points straddle it, and for an empty
    /// `q`. A signed distance to a plane is affine, so all of `q` on one side puts its whole convex
    /// hull there.
    ///
    /// **It never escalates**: it reads `nacre_judge::orient3d_filter`, which answers only where
    /// its error bound certifies the sign. A missed proof sends the caller back to the work it
    /// hoped to skip; it never changes an answer.
    ///
    /// **The side is spelled as [`crate::combinatorics::side_of`] spells it** — the side
    /// `Judge::orient3d` gives a point named by three planes, about this class's witness
    /// triangle. `orient3d_filter(t₀, t₁, t₂, v)` is `det[t₀ − v, t₁ − v, t₂ − v]`; the judge's
    /// sign for the same point is that of `(v − t₂)·((t₀ − t₂) × (t₁ − t₂))`, the same
    /// determinant with `v` carried from the last row to the first — a 4-cycle, odd — so the two
    /// are opposite and the filter's sign is turned here, the one place a side is minted.
    /// Minted with the filter's own sign, a ring that mixes pierce corners with three-plane corners
    /// (a plate with one fillet) reads the flipped side as a crossing that is not there and comes
    /// apart into several pieces.
    pub(crate) fn misses(&self, q: &[WitnessPoint]) -> Option<i8> {
        use nacre_exact::Orient;
        let t = &self.tri_pt3;
        let mut side: Option<Orient> = None;
        for v in q {
            match nacre_judge::orient3d_filter(&t[0], &t[1], &t[2], v) {
                Some(o) if o != Orient::Zero && side.is_none_or(|s| s == o) => side = Some(o),
                _ => return None,
            }
        }
        side.map(|o| -o.signum())
    }
}

/// **Which way a face's outward runs against its plane class's root's** — `+1` when they agree.
///
/// The tiers the class merge itself stands on (`Judge::planes_coplanar`): one surface is one
/// plane, so the two outwards relate by the faces' orientations alone; one world name is one plane,
/// and the two statements' senses ([`WorldName`]) relate its two facings; otherwise the two
/// witnesses' definitions answer ([`nacre_judge::normals_agree_judge`] — each witness is wound to
/// its own face's outward by the truth). The plane cache takes no part: its normal is a rounded
/// image, and a relation between two of them is a relation between two roundings.
///
/// `Err` only where the judge could not separate the two turns, with what it did establish — a
/// reader that answers for the result records it ([`face_facing_noted`]); one that can do without the
/// answer (reuse, which then arranges the class) drops it.
pub(crate) fn face_facing(
    jd: &Judge<'_, WorkingPlane>,
    faces: &[FaceRow],
    fp: usize,
    c: usize,
) -> Result<i8, nacre_judge::Decision> {
    let (face, root) = (faces[fp].plane(), &jd.planes[c]);
    if face.surf == root.surf {
        return Ok(face.orient_sign * root.frame_sign);
    }
    if let (Ok(fw), Ok(rw)) = (&face.world, &root.world)
        && fw.name == rw.name
    {
        return Ok(face.orient_sign * fw.sense.sign() * rw.sense.sign() * root.frame_sign);
    }
    let (a, b) = (&face.tri_pt3, &root.tri_pt3);
    match nacre_judge::normals_agree_judge(
        (&a[0], &a[1], &a[2]),
        (&b[0], &b[1], &b[2]),
        jd.standard,
    ) {
        nacre_judge::Decision::Sign(o) if o != nacre_exact::Orient::Zero => Ok(o.signum()),
        outcome => Err(outcome),
    }
}

/// [`face_facing`] for a reader whose answer the result rests on: an undecided facing is recorded
/// as evidence, so the operation refuses by that judgement's name (`undecided_reject`) before
/// anything built on it is used — the rule every undecided judgement follows.
pub(crate) fn face_facing_noted(
    jd: &Judge<'_, WorkingPlane>,
    faces: &[FaceRow],
    fp: usize,
    c: usize,
) -> Option<i8> {
    face_facing(jd, faces, fp, c)
        .map_err(|outcome| {
            jd.notes.push(nacre_judge::predicate::Evidence {
                site: nacre_judge::predicate::Site::FacesAgree { face: fp, class: c },
                outcome,
            })
        })
        .ok()
}
