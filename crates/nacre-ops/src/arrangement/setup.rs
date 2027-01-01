use super::*;
use crate::combinatorics::{EdgeFaces, edge_faces};
use crate::planes::WorldNum;
use nacre_exact::Num;
use nacre_judge::ProofStandard;
use nacre_topo::Surface;
/// The minimal per-op plane table two solids share: the
/// concatenated plane list (`a`'s then `b`'s), the face→index map, and each solid's
/// [`crate::combinatorics::EdgeFaces`]. Built once and shared: indices into the returned `planes`/`surf_ix`
/// are common to both solids, so a vertex of `a` and a face of `b` compose in one index space.
/// Destructure it with `..`
/// (`let PlaneSetup { planes: faces_tab, geom: planes, plane_ix, .. } = …`): fields can be added
/// without touching every call site, where a positional tuple would make each addition touch every
/// one of them.
///
/// The plane classes (`canon`) are computed here to build `geom`/`plane_ix` and then dropped — the
/// dense `plane_ix` is the only face→plane map anything downstream needs, so the sparse union-find
/// output does not escape.
pub(crate) struct PlaneSetup<N: Num = nacre_exact::Rat> {
    pub(crate) planes: Vec<FaceRow<N>>,
    pub(crate) surf_ix: HashMap<Handle<Face>, usize>,
    pub(crate) inc_a: EdgeFaces,
    pub(crate) inc_b: EdgeFaces,
    /// Where `a`'s faces end and `b`'s begin in `planes` — the boundary the concatenation creates,
    /// written down so a "whose face is this?" need not rebuild it.
    pub(crate) n_a: usize,
    /// The arrangement's planes, densely indexed — see [`dense_planes`].
    pub(crate) geom: Vec<WorkingPlane<N>>,
    /// `plane_ix[face]` is that face's class — a plane index into `geom`, or a cylinder class
    /// ([`ClassIx`]).
    pub(crate) plane_ix: Vec<ClassIx>,
    /// Whose faces each plane class carries — see [`class_owners`].
    pub(crate) class_owner: Vec<Option<SolidSide>>,
    /// The cylinder classes, in [`ClassIx::Cyl`] numbering order — empty for an all-planar
    /// boolean. Filled by the population gate, which also refuses the interactions the kernel does
    /// not build, but for two laterals that meet: those are asked on the curve their cylinders
    /// share, and recorded or refused there ([`pair_contact`]).
    pub(crate) cyls: Vec<WorkingCyl<N>>,
    /// **The tangent `(wall face, lateral face)` pairs** — the graze twin of a cut
    /// ([`crate::planes::CylRecord::Cuts`]), and the reason a tangency is not one: a cut says "this
    /// plane runs within the radius, so it cuts the lateral in two rulings", and a tangency says the
    /// opposite ("it touches along one line and cuts nothing"). Recording it as a cut would make
    /// the record's own proposition false and break the `debug_assert`s that lean on it. See
    /// [`Tangency`].
    pub(crate) tangencies: Vec<Tangency<N>>,
    /// **The points on two or more cylinders' surfaces** ([`pair_contact::state_pair_points`]), for the
    /// [`Judge`] that reads a name of one.
    pub(crate) points: Vec<nacre_judge::predicate::SharedPoint>,
    /// How this operation judges, and where its evidence goes — the two facts that belong to the
    /// operation rather than to any one plane. The caller pairs them with a table to make a
    /// [`Judge`].
    pub(crate) standard: ProofStandard,
    pub(crate) notes: Notes,
}

pub(crate) fn plane_index_setup<N: WorldNum>(
    model: &Model,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<PlaneSetup<N>, BoolError> {
    let (mut setup, cyl_surfs) = plane_index_setup_inner(model, a, b)?;
    // The cylinder door: the population gate decides **by name** what stands in the way (an
    // oblique cut, a wall touching the lateral surface, an undecidable pair), and what passes
    // goes on to be arranged.
    if !cyl_surfs.is_empty() {
        // The gate reads a vertex's proven box; a `Ceiling` one is read as the paid realization
        // holds it. After the precision budget, so a history past the judge's cap is refused
        // before anything is paid.
        let paid =
            crate::planes::PaidVertices::of(model, &[a, b], crate::realize::paid_point_cache);
        let (mut cyls, tangencies, pairs) = cylinder_gate(
            model,
            &cyl_surfs,
            &setup.planes,
            &setup.plane_ix,
            setup.n_a,
            &Judge::new(&setup.geom, setup.standard, &setup.notes),
            &paid,
        )?;
        // The operands' own edges of two cylinders first, alone: the faces are read by the names of
        // their edges, and the names of a pair's points are its record's.
        let own = own_pairs::own_of(model, &setup, &cyls)?;
        let surfaces = pair_contact::Surfaces::of(&setup, &cyls);
        let corners = pair_contact::operand_points(model, &setup, &cyls, &surfaces);
        if !own.is_empty() {
            pair_contact::record_crossings(model, &setup, &mut cyls, &[], &own)?;
            setup.points =
                pair_contact::state_pair_points(&mut cyls, &mut setup.geom, &surfaces, &corners);
            own_pairs::no_three(model, &setup, &cyls, &pairs, &own)?;
        }
        pair_contact::record_crossings(model, &setup, &mut cyls, &pairs, &own)?;
        setup.points =
            pair_contact::state_pair_points(&mut cyls, &mut setup.geom, &surfaces, &corners);
        pair_contact::state_pair_lines(&cyls, &mut setup);
        setup.cyls = cyls;
        setup.tangencies = tangencies;
    }
    Ok(setup)
}

pub(crate) fn plane_index_setup_inner<N: WorldNum>(
    model: &Model,
    a: Handle<Solid>,
    b: Handle<Solid>,
) -> Result<(PlaneSetup<N>, Vec<Handle<Surface>>), BoolError> {
    let t = Watch::new();
    let mut planes = collect_planes(model, a)?;
    let n_a = planes.len();
    planes.extend(collect_planes(model, b)?);
    t.charge(Sub::Collect);
    let t = Watch::new();
    let standard = standard_for(&planes);
    t.charge(Sub::Std);
    let notes = Notes::new();
    if standard.prec > JUDGE_PREC_CAP {
        return Err(reject(RejectReason::PrecisionBudget {
            needed: standard.prec,
            cap: JUDGE_PREC_CAP,
        }));
    }
    let mut surf_ix: HashMap<Handle<Face>, usize> = HashMap::new();
    for (i, pi) in planes.iter().enumerate() {
        // Synthetic faces are appended later, after this table is built; every entry here is real.
        surf_ix.insert(pi.face().expect("collect_planes yields real faces"), i);
    }
    let t = Watch::new();
    let inc_a = edge_faces(model, a, &surf_ix)?;
    let inc_b = edge_faces(model, b, &surf_ix)?;
    t.charge(Sub::Edges);
    // One judging context for the whole operation: the witnesses, the standard they are held to,
    // and where the evidence goes. The face table judges first (it is what *defines* the plane
    // classes), then the dense plane table inherits the same three.
    let t = Watch::new();
    let canon = plane_classes(&Judge::new(&planes, standard, &notes));
    t.charge(Sub::Classes);
    let t = Watch::new();
    let (geom, plane_ix, cyl_surfs) = dense_planes(&planes, &canon);
    restate_in_classes(&mut planes, &canon);
    // The premise a class with no world statement is read by (`Judge::stored_hp`): the
    // witness triangle turned by `frame_sign` faces the way the stored normal does. Checked on
    // every class that can be checked — the ones whose world statement says it independently.
    #[cfg(debug_assertions)]
    {
        let jd = Judge::new(&geom, standard, &notes);
        for k in 0..geom.len() {
            debug_assert!(
                jd.witness_agrees_with_world(k),
                "a class's witness triangle, turned by frame_sign, opposes its stored world normal"
            );
        }
    }
    let class_owner = class_owners(&plane_ix, n_a, geom.len());
    t.charge(Sub::Dense);
    Ok((
        PlaneSetup {
            planes,
            surf_ix,
            inc_a,
            inc_b,
            n_a,
            geom,
            plane_ix,
            class_owner,
            cyls: Vec::new(),
            points: Default::default(),
            tangencies: Vec::new(),
            standard,
            notes,
        },
        cyl_surfs,
    ))
}
