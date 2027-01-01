use super::*;
use crate::planes::WorldNum;
use nacre_exact::Exact as _;
/// **What one line says to one cell** — the line's answer, as the cell reads it.
///
/// The plane arrangement wrote a label on every section a cylinder leaves on a class it traced,
/// whether or not a face was kept there (`emit_faces`' `disk_labels`/`arc_labels`, collected outside the keep
/// filter). So a cell's chamber is not *decided* here; it is **read** off the line at either end,
/// a disk or an arc ([`Chart::read_cell`] is the one reader).
pub(crate) enum End<'a> {
    /// The circle on this line is uncut: one label for the whole disk, whatever the slab.
    Disk(&'a DiskLabel),
    /// The circle is cut, and the cell's slab lies under one of its arcs — one, because every
    /// node the rim is cut at is an event of the chart ([`Chart::events`]), so no slab runs past
    /// one.
    Arc(&'a ArcLabel),
    /// The circle is cut, and no arc covers the cell's slab: the piece of the circle no face of
    /// this class has as a rim (the three quarters a fillet's quarter leaves, the half a slot's end
    /// leaves; the split drops such a piece rather than keep a phantom edge). The lateral face is
    /// **not here**: this end decides existence, not a chamber.
    Uncovered,
    /// No label of this cylinder on this line: a cut rim with no arc kept. The chart's lines are
    /// the classes that traced this cylinder ([`chart_of`]), so a present cell reading this is
    /// the stages disagreeing.
    NoCircle,
}

/// **What several readings of one chamber say together** — the one spelling of «unanimous or
/// nothing». Between a cell's sides a [`Agreement::Split`] is two statements of one chamber that
/// contradict each other.
enum Agreement<T> {
    /// No reading at all.
    Silent,
    /// Every reading the same.
    One(T),
    /// Two readings differ.
    Split,
}

fn agreement<T: PartialEq>(readings: impl IntoIterator<Item = T>) -> Agreement<T> {
    let mut out = Agreement::Silent;
    for r in readings {
        out = match out {
            Agreement::Silent => Agreement::One(r),
            Agreement::One(p) if p == r => Agreement::One(p),
            Agreement::One(_) | Agreement::Split => return Agreement::Split,
        };
    }
    out
}

impl End<'_> {
    /// **What this end says about the cell's chamber**, or `None` when it says nothing. The read
    /// is [`read_bits`], the one spelling.
    fn chamber(&self, above: bool) -> Option<(bool, bool)> {
        match self {
            End::Disk(d) => Some(read_bits(&d.label, above)),
            End::Arc(a) => Some(read_bits(&a.label, above)),
            End::Uncovered | End::NoCircle => None,
        }
    }
}

/// One cell, read.
/// `ends` is the census's reader; production reads `inside_kept`,
/// `present`, `emit` and `unread` (the emitter) and pays for the rest only as a copy.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) struct CellRead<'a> {
    pub(crate) ends: [End<'a>; 2],
    /// Whether the boolean keeps the cell's chamber on the cylinder's inside — `(in_a, in_b)`
    /// there, agreed by every side that could speak (the two ends' rims and the two walls'
    /// rulings), under `draft::keep`. Kept, the material lies inside and a face here looks away
    /// from the axis. `None` when no side could speak, or when two sides disagreed.
    pub(crate) inside_kept: Option<bool>,
    /// Why `inside_kept` is empty, as the refusal a present cell gets: two sides contradicting
    /// each other is labels the arrangement wrote disagreeing (`LabelConflict`); no side speaking
    /// over a present cell is the stages disagreeing. `None` when there is a chamber.
    pub(crate) unread: Option<RejectReason>,
    /// Is a lateral face of either operand here at all — the existence question, answered per
    /// solid by the trace's marks on the lines at the cell's ends ([`face_spans`]).
    pub(crate) present: bool,
    /// Would the cell be a result face: present, with a chamber, and `keep` differing between the
    /// cylinder's inside and outside — the outside being the inside with each solid that has a
    /// lateral face here flipped. `None` when the chamber is unknown.
    pub(crate) emit: Option<bool>,
    /// The solids the cylinder's inside is in here, `(in_a, in_b)`; `None` as `inside_kept` is.
    pub(crate) chamber: Option<(bool, bool)>,
    /// The solids with a lateral face here.
    pub(crate) here: [bool; 2],
}

impl Chart {
    /// **How the material falls apart at a line another cylinder touches this one along** — the
    /// stretch `(crossing, piece)`, with the cells on its two sides at one height, both in the
    /// lateral's face: `[west, east]`, the one the line is `+θ` of first. `None` where it does not,
    /// and where the two cylinders cross.
    ///
    /// Two cylinders that touch part the space round the line into four regions: the one beyond each
    /// surface, away from the other, and the two wedges between them. Each cell says who fills the
    /// region beyond this surface (its chamber, or that with the solids of its side face flipped) and
    /// the wedge on its own side; the stretch says which solids have the other's sheet there
    /// ([`crate::planes::Sheets`]), and across it lies the region beyond the other. So each cell
    /// states the two regions both sides share, and two that differ are labels disagreeing
    /// (`LabelConflict`).
    pub(super) fn touch_pinch<N: WorldNum>(
        &self,
        cyls: &[WorkingCyl<N>],
        k: usize,
        (crossing, piece): (usize, usize),
        kind: BoolKind,
        [west, east]: [&CellRead<'_>; 2],
    ) -> Result<Option<Pinch>, RejectReason> {
        let x = &cyls[k].crossings[crossing];
        if !crate::planes::touch_along_a_line(&x.curve) {
            return Ok(None);
        }
        let (me, other) = (&cyls[k].def, &cyls[x.other].def);
        let wider = me.r2().order(other.r2()).is_gt();
        let (big, small) = if wider { (me, other) } else { (other, me) };
        // From inside, the narrower one's axis is in the wider one; from outside it is not.
        let axis = small.origin().map(|x| x.stated());
        let nested = cylinder_radial_side_stated(&axis, &big.origin(), &big.dir(), big.r2())
            == Orient::Negative;
        // Whether `+θ` about the one axis is `+θ` about the other at the line.
        let codirected = dot_sign(&me.dir(), &other.dir()) == Orient::Positive;
        let same = codirected == nested;
        // `(beyond this surface, the wedge, beyond the other)`, each solid by solid.
        type Regions = [(bool, bool); 3];
        let of = |cell: &CellRead<'_>, plus: bool| -> Result<Regions, RejectReason> {
            let (a, b) = cell.chamber.ok_or(RejectReason::CylinderStagesDisagree)?;
            let (inside, outside) = ([a, b], [a ^ cell.here[0], b ^ cell.here[1]]);
            // The side of this surface the other is not on.
            let (own, wedge) = if nested && wider {
                (outside, inside)
            } else {
                (inside, outside)
            };
            let sheets = x.sheets[piece].map(|s| s.there[usize::from(plus != same)]);
            let past = [wedge[0] ^ sheets[0], wedge[1] ^ sheets[1]];
            Ok([own, wedge, past].map(|r| (r[0], r[1])))
        };
        let ([own, minus, past], [own_east, plus, past_east]) = (of(west, false)?, of(east, true)?);
        if (own, past) != (own_east, past_east) {
            return Err(RejectReason::LabelConflict);
        }
        Ok(crate::assembly::pinch(kind, &[plus, own, minus, past]))
    }

    /// **Whether the lateral ends at ruling `i` on both sides** — where the material the lateral
    /// bounds does not run round the line: a sector between two neighbouring spokes of the line's
    /// star — the secant walls' chords ([`Station::chords`]), the tangent walls of a solid other
    /// than the lateral's where they end on the line ([`Station::tangent`]), and the walls whose
    /// tangent ruling folded in ([`Station::tangent_rulings`]) — **on the lateral's material
    /// side**, is not in the result. All kept, the material runs across the line and so does the
    /// lateral; one not kept, what lies on the two sides meets on the line alone. `false` for a
    /// station one chord alone runs through with no tangent wall's half there — nothing lies
    /// between the lateral's halves but that chord — and for one with a wall that
    /// draws no piece there ([`ChordSays::NoPiece`]): the line is then the lateral's own edge, and
    /// the lateral ends at it already (the walk refuses a station where it does not —
    /// `regions::regions`).
    ///
    /// **A tangent wall ending on the line** lies outside the cylinder, along `±τ`: between the
    /// lateral's half on that side, which bends to the axis, and every chord's outer half. Where
    /// the lateral keeps the outside, it splits the sector beside the lateral into the lateral's
    /// own (kept, as below) and the one between it and the outer half next to it round the ruling,
    /// which that chord's outside cell on that side states ([`lateral_ends`]). The two sides are
    /// read apart, so both can carry a half — two solids'
    /// tangent walls each ending on the line from its own side ([`Station::tangent`]). A notched
    /// block less a box whose corner stands on the notch's lateral, one side tangent there and one
    /// across it, is two bodies meeting on that line only where this sector is read; and where the
    /// box also reaches past the block over a plane through the line — a second chord, with no face
    /// there, outside the box's corner — only the chord next to the tangent half reads the box's
    /// own sector (`edge_on_a_ruling`).
    ///
    /// **A tangent ruling folded into the station** — the wall's knife where the operation parts
    /// the material along the line, or its faces' own edge — puts both of the wall's halves in the
    /// star, each sector beyond a half read off the wall's cell beside the line
    /// (`WallRuling::beside`) as well as off the chord next to it. The two disagreeing are labels the
    /// arrangement wrote disagreeing (`LabelConflict`); the wall's cells do not say which lies on
    /// `+τ`, so the pairs are compared as sets. The box less the cylinder its caps touch, where its
    /// wall through the axis holds the line, is three bodies meeting on the lines only where both
    /// halves are read (`edge_on_a_ruling`).
    ///
    /// **A tangent ruling** (`side == 0`) has no [`Station`] — no secant wall's ruling holds the
    /// line over its stretch, or it would have folded into that ruling's station — and its
    /// star is its wall's two halves, the tangent halves, and beyond each half the plane's far side
    /// as the wall's cell on that side states it (`WallRuling::beside`) — each half's own, as a
    /// secant station reads each tangent half's off the chord next to it. The room between the wall
    /// and the lateral is a cusp of no angle, so another plane through the line leaves it on the
    /// far side, between the wall's halves: a plane the gate draws no ruling of on this cylinder
    /// puts no line on the chart, and one spoke stands for every such plane between the two far
    /// sectors. It hides no void. Both far sectors are kept only where the ruling is a wall face's
    /// own edge: a knife stays only where it parts the kept material on the wall's plane
    /// (`per_class::knife_parts`), a face there ending on the line with the room's side kept, so
    /// the far side beside it is not. Around the line each operand is one sector (the front door
    /// refuses pinched profiles, and a result touching itself along a line is refused). With the
    /// room kept on both sides and a void beyond the wall between two kept sectors, the kept
    /// material is two components, and in a union, common or cut each operand's sector holds one
    /// whole or both with the wall's half-lines inside it, so no operand has a face of the wall on
    /// the line. A void beyond the wall where it has no face meets no tangent ruling: there its
    /// planes are a station's chords, which cut the lateral (`tangent_lumps.rs`'s wedge families).
    /// Measured, the two far sectors are both kept on 310 suite calls, 36 census and 20 kit calls,
    /// each of the suite's on a wall face's own edge (marked a tangent edge, with no graze). The
    /// lateral's continuing is the conjunction of the two far sectors, so which cell lies on `+τ`
    /// is not asked. Two cusps whose floors and laterals each end on the line from either side meet
    /// there alone: the floors' far side is not kept, and the lateral is cut. A lateral keeping its
    /// inside (a fillet, a boss) bounds one chamber between its halves and runs on. A wall running
    /// through the line where the operation parts the material along it — its class's knife
    /// (`rulings::tangent_knife`) — is read the same way: its two halves are the line's two spokes
    /// on that side, ending there in the result.
    ///
    /// **Each chamber between two neighbouring chords is read off both**, each chord's cell on the
    /// side facing it ([`chord_side`]): inside their inside cells, outside their outside cells,
    /// of the vertically opposite chamber between their outer halves. Two witnesses that disagree
    /// are labels the arrangement wrote disagreeing (`LabelConflict`). The material side
    /// is the one the chord next to the lateral's `+τ` half round the ruling states beside it
    /// ([`chord_beside_lateral`]): kept, the lateral bounds
    /// material inside; not, outside. That reading only has to be true where the answer is used —
    /// the walk cuts a lateral at a slit only between two cells it emits, and an emitted `+θ` cell
    /// keeps one side of the lateral and not the other. The two cells the answer is read between
    /// keep the **same** side: the walk joins emitted cells only where their material sides agree
    /// (`regions::regions` — one lateral face has one orientation), so at a station where the kept
    /// side flips the two cells are two faces whatever this answers, and the answer goes unused.
    ///
    /// Both halves carry an answer (`edge_on_a_ruling`): the inside chamber read where the
    /// material is outside cuts the lateral of a box less the wedge fused on a rim, across the
    /// pinch — the chamber between the chords is the wedge's own — and no chamber read there
    /// builds a box with a V-notch whose apex lies on the lateral, less the cylinder, as a body
    /// touching itself along the line.
    ///
    /// **What a station cannot answer**: a result face on the line from the lateral's *other*
    /// side — the walls' halves where the lateral keeps nothing (the inside chamber kept where the
    /// material is outside, the outside chamber kept where it is inside). The line is then an
    /// edge of those faces while the lateral runs on across it, which is right when they belong
    /// to another body touching along the line and wrong when the body is the lateral's own,
    /// joined elsewhere. Only the shells can tell, and cutting the lateral here breaks the first;
    /// the result's self-touch verdict asks it once the solids are known — the walls' edge inside
    /// the solid's own lateral (`assembly::self_touch`).
    ///
    /// **Another cylinder's stretch** ([`Vertical::Stretch`]) answers `false`.
    /// Where the two cross, they part the space about it into four chambers, and the lateral kept on
    /// both sides with the same side kept puts the two inside this cylinder on one side of the result:
    /// then no sheet of the other cylinder is a face there, and the lateral runs on. Where they touch,
    /// the regions round the line are read off the cells beside it ([`Self::touch_pinch`]).
    ///
    /// `Err` when a label, a side or a station could not be read: the labels are formed for every
    /// ruling piece, a tangent one's two cells too, and every secant piece is a station, so their
    /// absence is the stages disagreeing. Every ruling is read, whether or not the walk uses its
    /// answer.
    pub(crate) fn slit_at<N: WorldNum>(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        def: &nacre_exact::Cylinder<N>,
        i: usize,
        kind: BoolKind,
    ) -> Result<bool, RejectReason> {
        let stages = RejectReason::CylinderStagesDisagree;
        let keeps = |b: (bool, bool)| crate::draft::keep(kind, b.0, b.1);
        let Some(seg) = self.theta[i].wall() else {
            return Ok(false);
        };
        // A tangent ruling (see the doc). The room is the lateral's outside, so the lateral keeps
        // its inside exactly where the room is not kept — read off one cell, by the premise below.
        if seg.side == 0 {
            let (cells, axis_above) = wall_beside(jd, def, seg.wall, seg.beside)?;
            let keeps_outside = keeps(read_bits(&cells[0], axis_above));
            // Outside, the one spoke standing for every other plane through the line is the far
            // side's only chord, and the wall's two cells state its two sides (`far_beside`) — no
            // chord's own cells, so no `chord_side`. Which cell is the `+τ` half's is not stated and
            // not asked.
            let (chords, halves) = if keeps_outside {
                (1, [true, true])
            } else {
                (0, [false, false])
            };
            let far = |_: usize, ccw: bool| Ok(far_beside(cells, axis_above)[usize::from(!ccw)]);
            return lateral_ends(!keeps_outside, chords, halves, kind, far).map(|(ends, _)| ends);
        }
        let st = seg.station.as_ref().ok_or(stages)?;
        if st
            .chords
            .iter()
            .any(|c| matches!(c.says, ChordSays::NoPiece))
        {
            return Ok(false);
        }
        // Each wall's inside and outside labels and which side of it `τ` is on.
        let mut walls: Vec<(Label, Option<Label>, bool)> = Vec::with_capacity(st.chords.len());
        for c in &st.chords {
            let ChordSays::Piece { label, outer } = c.says else {
                unreachable!("a station with a wall that draws no piece returned above");
            };
            let near = crate::planes::plus_theta_is_above(jd, c.wall, c.side).ok_or(stages)?;
            walls.push((label.ok_or(stages)?, outer, near));
        }
        let (first, ccw) =
            chord_beside_lateral(walls.len(), true).expect("a station holds its own wall's chord");
        let (label, _, near) = walls[first];
        let inside = keeps(read_bits(&label, chord_side(near, false, ccw)));
        // Chord `k`'s cell on the side of the sector counter-clockwise of its half (`ccw`) or
        // clockwise of it: its inside label inside the cylinder, its outside label outside.
        let cell = |k: usize, ccw: bool| -> Result<(bool, bool), RejectReason> {
            let (label, outer, near) = walls[k];
            let label = if inside { label } else { outer.ok_or(stages)? };
            Ok(read_bits(&label, chord_side(near, !inside, ccw)))
        };
        // Outside, a tangent wall's half on the line closes the lateral's own sector on its side,
        // and a tangent ruling folded in is both halves of its wall. Inside there is nothing but
        // chords: the tangent plane lies outside the cylinder.
        let halves = match (inside, st.tangent_rulings.is_empty()) {
            (true, _) => [false, false],
            (false, true) => st.tangent,
            (false, false) => [true, true],
        };
        let (ends, beyond) = lateral_ends(inside, walls.len(), halves, kind, cell)?;
        if !inside {
            // Each sector beyond a folded wall's half is read off the wall's cell beside the line
            // as well as off the chord next to it; the wall's cells do not say which lies on `+τ`,
            // so the two pairs are compared as sets.
            for tr in &st.tangent_rulings {
                let (cells, axis_above) = wall_beside(jd, def, tr.wall, tr.beside)?;
                let mut by_wall = far_beside(cells, axis_above).map(keeps);
                let mut by_chords = beyond
                    .map(|b| b.expect("a folded tangent ruling puts both halves in the star"));
                by_wall.sort_unstable();
                by_chords.sort_unstable();
                if by_wall != by_chords {
                    return Err(RejectReason::LabelConflict);
                }
            }
        }
        Ok(ends)
    }

    /// **The arc of class `c`'s cut rim over slab `u`** — the arc from the rim's last node at or
    /// before the slab's first event to the next node round, counter-clockwise: every rim node is
    /// an event, so that is the one arc the slab lies under. A rim cut at **one** node has one arc,
    /// from that node back to itself (a polygon vertex cut the circle there and nothing else did —
    /// `combinatorics::ring_floor`), and it covers every slab. `None` when the split kept no arc
    /// there — no contribution covers the piece.
    fn arc_over<'a>(
        &self,
        c: usize,
        u: usize,
        rim: &crate::draft::CutRim,
        arcs: &'a [ArcLabel],
    ) -> Result<Option<&'a ArcLabel>, BoolError> {
        let evs = self
            .rim_events
            .get(&c)
            .ok_or_else(|| reject(RejectReason::CylinderStagesDisagree))?;
        let m = rim.nodes.len();
        if m == 0 || evs.len() != m {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
        let p = evs.iter().rposition(|&e| e <= u).unwrap_or(m - 1);
        let ends = [rim.nodes[p], rim.nodes[(p + 1) % m]];
        Ok(arcs.iter().find(|a| a.ends == ends))
    }

    /// **Read one cell off the lines around it** — what the chart's emitter reads every cell
    /// with.
    ///
    /// No sign is derived here: `band_is_above` is `planes::plus_t_is_above` at the low end and
    /// its negation at the high end, a wall's side is `plus_theta_is_above`, and the bits come out
    /// through [`read_bits`]. Each section above or below the cell is read over the branches between it
    /// and the cell; the walls' rulings check them.
    ///
    /// **A section's label is carried only through cells a lateral face is in.** The label is written
    /// about the cylinder's inside by the planes and by the trace, and past a cell no lateral face is in
    /// nothing of the other solid need have marked that section. Where neither section nor wall
    /// speaks to a cell a face is in, a point of it is asked of the solids themselves
    /// ([`Chart::ask_cell`]).
    ///
    /// **A ruling's label is read over no branch**: where a ruling meets a branch is a named point of
    /// the curve on the ruling's wall, an event of the chart, and the wall's pieces of the ruling end
    /// there (`split_rulings`).
    pub(crate) fn read_cell<'a, N: WorldNum>(
        &self,
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[WorkingCyl<N>],
        k: usize,
        kind: BoolKind,
        cell: &Cell,
        curved: &'a Curved<N>,
    ) -> Result<CellRead<'a>, BoolError> {
        let WorkingCyl { def, crossings, .. } = &cyls[k];
        let mut ends: Vec<End<'a>> = Vec::with_capacity(2);
        let mut above: [bool; 2] = [false; 2];
        let bay = self.bay(cell);
        for (e, &(c, _)) in bay.iter().enumerate() {
            // Past every section no face is: a face that ends there ends on a branch.
            let Some(c) = c else {
                ends.push(End::Uncovered);
                continue;
            };
            // The band leaves the low line toward `+t` and arrives at the high line from `−t`.
            let world = jd.planes[c]
                .world
                .as_ref()
                .ok()
                .ok_or_else(|| reject(RejectReason::WitnessNotRational))?;
            let up = crate::planes::plus_t_is_above(world, def);
            above[e] = if e == 0 { up } else { !up };
            let disk = curved.disk_labels.get(&(k, c));
            let cut = curved.split_rims.get(&(k, c));
            let end = match (disk, cut) {
                // A whole-disk label and a cut of one circle is the split and the labels disagreeing
                // about whether that circle was cut, not a chart shape.
                (Some(_), Some(_)) => return Err(reject(RejectReason::CylinderStagesDisagree)),
                (Some(d), None) => End::Disk(d),
                (None, Some(rim)) => match curved.arc_labels.get(&(k, c)) {
                    Some(arcs) => match self.arc_over(c, cell.slab, rim, arcs)? {
                        Some(arc) => End::Arc(arc),
                        None => End::Uncovered,
                    },
                    None => End::NoCircle,
                },
                (None, None) => End::NoCircle,
            };
            ends.push(end);
        }
        let ends: [End<'a>; 2] = match <[End<'a>; 2]>::try_from(ends) {
            Ok(a) => a,
            Err(_) => unreachable!("two ends are pushed, one per line"),
        };

        // ── Membership: every side that speaks must say the same. ──
        //
        // **A `Label` carries the material on both sides of its own plane**, so a
        // **ruling**'s label answers the cells beside it exactly as a section's answers the cells
        // above and below — the chart's two axes state one chamber, and the rule is one for all
        // four sides: the chamber stands when every side that speaks says the same, and two sides
        // that contradict each other leave none (the emitter then refuses a present cell by name).
        // A contradiction is an arrangement label defect, and reading one side over the other would
        // hide it. Measured over the suite, the ignored sweep and the census:
        // on present cells both axes speak on 21,006 / 27,300 / 1,026 and the horizontal alone on
        // 4,048 / 3,260 / 978; no side has contradicted another anywhere.
        //
        // The symmetry is the chamber's: existence below is the rims' marks, and a ruling's own
        // marks are an instrument's field, so a wall says nothing there.
        let vertical = |i: usize, starts_here: bool| -> Option<(bool, bool)> {
            // Another cylinder's stretch states no label, as a tangent ruling does not.
            let seg = self.theta.get(i)?.wall()?;
            // A tangent station has no chamber behind it to read: the wall's faces end
            // there, and its `label` is `None` by design — said by the side, not inferred.
            if seg.side == 0 {
                return None;
            }
            // A ruling's station answers each side from the wall that closes the chamber there —
            // the chord next to the lateral's half on that side round the ruling
            // (`chord_beside_lateral`, which `slit_at` reads its material side off too);
            // `starts_here` is the `+θ` side. Reading the chord beside the other half turns the
            // corner and inward-wedge families of `edge_on_a_ruling` red, where the rims speak too
            // and the wall read contradicts them. A closing wall with no piece there has no label
            // to read, and the station's own wall would answer for a chamber between chords — so
            // that side is silent.
            let st = seg.station.as_ref()?;
            let (k, ccw) = chord_beside_lateral(st.chords.len(), starts_here)?;
            let c = &st.chords[k];
            let (l, (wall, sd)) = match c.says {
                ChordSays::Piece { label, .. } => (label?, (c.wall, c.side)),
                ChordSays::NoPiece => return None,
            };
            // The slab leaves its first event counter-clockwise and arrives at its second, so the
            // two walls are read from opposite sides of their own rulings.
            let near = crate::planes::plus_theta_is_above(jd, wall, sd)?;
            let above = chord_side(near, false, ccw);
            Some(read_bits(&l, above))
        };
        // A cell whose two walls are **one** ruling (a circle opened at a single point) lies
        // on both sides of that wall, so the vertical line says nothing about it — the two
        // readings would contradict by construction. An event with no ruling across the gap
        // has no wall to read, and a wall that cannot be read (a tangent station, a side it cannot
        // name) is silent: it checks the chamber, it does not decide it — a present cell of a cylinder
        // no other crosses always has a horizontal answer (the census asserts `src0_present == 0`).
        let walls = match cell.walls {
            [Some(x), Some(y)] if x == y => [None, None],
            [x, y] => [
                x.and_then(|x| vertical(x, true)),
                y.and_then(|y| vertical(y, false)),
            ],
        };
        // The chamber is the cylinder's inside, and past a branch it is on the other side of the
        // other cylinder: a solid's membership turns there where that cylinder's sheet inside this
        // one is a face of it.
        let across = |(mut a, mut b): (bool, bool), crossed: &[(usize, usize)]| {
            for &(x, p) in crossed {
                let [of_a, of_b] = crossings[x].sheets[p];
                a ^= of_a.there[0];
                b ^= of_b.there[0];
            }
            (a, b)
        };
        // Whether a solid's lateral face here and at the section past `crossed` are not alike.
        let turns = |s: usize, crossed: &[(usize, usize)]| {
            (crossed.iter()).fold(false, |f, &(x, p)| {
                f ^ crossings[x].sheets[p][s].ends_here()
            })
        };
        // ── Existence: what the trace left on the lines at the cell's two ends, per solid. ──
        // A line carries each solid's lateral marks over the cell's slab — an arc's when its circle
        // is cut, the whole circle's when it is not — and `face_spans` reads them: through the
        // plane, on the side a rim bounds, or not here at all. `face_spans` refuses by name (two
        // of one solid's faces disagreeing on one line), and two ends disagreeing with each other
        // is `CylinderFaceUndecided`: a slab exists over its whole height or not at all, and
        // picking an end to believe is the guess this kernel does not make.
        //
        // An uncovered rim piece decides existence outright: no face's rim runs along this slab at
        // that line, so no face is over this cell. A cell neither end speaks for — both lines a cut
        // rim with no arc kept — has no trace to read, and a face is never read off nothing: the
        // stages disagree.
        let mut here = [false; 2];
        for (h, solid) in here.iter_mut().zip([SolidSide::A, SolidSide::B]) {
            let mut by_marks: Option<bool> = None;
            for e in 0..2 {
                let marks: &[(SolidSide, SegKind)] = match &ends[e] {
                    End::Arc(arc) => &arc.marks,
                    End::Disk(disk) => &disk.marks,
                    End::Uncovered => &[],
                    End::NoCircle => continue,
                };
                let v = !marks.is_empty() && face_spans(marks, solid, above[e])?;
                let v = v ^ turns(usize::from(solid == SolidSide::B), &bay[e].1);
                if by_marks.replace(v).is_some_and(|p| p != v) {
                    return Err(reject(RejectReason::CylinderFaceUndecided));
                }
            }
            *h = match by_marks {
                Some(v) => v,
                None => return Err(reject(RejectReason::CylinderStagesDisagree)),
            };
        }
        let present = here[0] || here[1];

        // Whether a lateral face is in every cell from this one to the section past `crossed`.
        let reached = |crossed: &[(usize, usize)]| {
            let mut at = here;
            crossed.iter().all(|&(x, p)| {
                for (h, s) in at.iter_mut().zip(crossings[x].sheets[p]) {
                    *h ^= s.ends_here();
                }
                at[0] || at[1]
            })
        };
        let (chamber, disagree) = match agreement(
            (0..2)
                .filter(|&e| reached(&bay[e].1))
                .filter_map(|e| Some(across(ends[e].chamber(above[e])?, &bay[e].1)))
                .chain(walls.into_iter().flatten()),
        ) {
            Agreement::One(b) => (Some(b), false),
            Agreement::Silent => (None, false),
            Agreement::Split => (None, true),
        };
        // Nothing on the cylinder says it: a point of the cell is asked of each solid.
        let asked = (chamber.is_none() && !disagree && present)
            .then_some(curved.solids.as_ref())
            .flatten();
        let chamber = match asked {
            Some(solids) => self.ask_cell(jd, cyls, k, cell, solids),
            None => chamber,
        };
        let unread = match (chamber, disagree) {
            (Some(_), _) => None,
            (None, true) => Some(RejectReason::LabelConflict),
            (None, false) if asked.is_some() => Some(RejectReason::WitnessNotRational),
            // No side spoke over a present cell of a cylinder whose faces end on no other: both its
            // lines carry no circle of it, against «a face that is here has a circle at both its ends».
            (None, false) => Some(RejectReason::CylinderStagesDisagree),
        };

        // A cell no face is in emits nothing, chamber or no chamber — a cell outside every span
        // has no circle at either end and no question to answer. Otherwise the cell is a result
        // face where `keep` differs across the cylinder: the outside chamber is the inside one with
        // the membership of every solid whose lateral face is here flipped — the coplanar class's
        // rule (`emit_faces`), on the cylinder.
        let emit = if !present {
            Some(false)
        } else {
            chamber.map(|(a, b)| {
                crate::draft::keep(kind, a, b) != crate::draft::keep(kind, a ^ here[0], b ^ here[1])
            })
        };
        Ok(CellRead {
            ends,
            inside_kept: chamber.map(|(a, b)| crate::draft::keep(kind, a, b)),
            unread,
            present,
            emit,
            chamber,
            here,
        })
    }
}

/// **Does a lateral face of solid `side` reach into the interval, at this end line?** — the
/// *existence* question, which no label answers.
///
/// A label states where material is. It is written about a **cell**, and it stays the same whether
/// the cylinder's own face bounds that cell or some other face does. That is enough while a
/// lateral marks a class over its whole circle; it stops being enough the moment a **holed**
/// lateral comes back in as an operand, because then two sectors of one rim can carry a literally
/// identical label and differ only in whether the face is there at all.
///
/// The trace already said which. One rule, no shapes counted:
///
/// | this face's mark on the arc | reaches into the interval |
/// |---|---|
/// | [`SegKind::Transversal`] | **yes** — the face passes through the plane here |
/// | [`SegKind::Graze`] | only when `body_above` names the interval's side |
/// | nothing | **no** — the face stops short of this arc |
///
/// `band_is_above` is the interval's side of this rim's plane in that plane's **stored** frame —
/// the very argument [`read_bits`] takes, as the caller already holds it. There is no second
/// derivation of "which way is the band" here, deliberately: a sign re-derived one call away from
/// its twin is where the two drift apart.
///
/// [`SegKind::Seated`] is skipped because it is a *planar* face's word — see [`ArcLabel::marks`],
/// where the type is what rules a lateral out, not a convention.
///
/// **The rule is not about holes.** An outer rim grazes too (`circle_on_class` says
/// `Grazes { body_above: up }` at the face's own end), and there the interval on the face's side
/// gets `true` from this same test — one sentence about every rim. A circle no split cut asks with
/// its whole marks ([`DiskLabel`]), an arc with its own.
///
/// **How often each row fires on cut ends** (the lib suite, an arc's marks read): `Transversal`
/// **23,744** · `Graze` **9,878**, of which **9,267** reach and **611** do not · nothing at all
/// **3**. The chart reads it once per end that carries marks.
pub(crate) fn face_spans(
    marks: &[(SolidSide, SegKind)],
    side: SolidSide,
    band_is_above: bool,
) -> Result<bool, BoolError> {
    let mut answer: Option<bool> = None;
    for (_, kind) in marks.iter().filter(|(s, _)| *s == side) {
        let reaches = match *kind {
            // A planar face's word — see `ArcLabel::marks`; a tangent ruling is a seated face's
            // too, and never a rim arc's mark.
            SegKind::Seated { .. } | SegKind::Tangent { .. } => continue,
            SegKind::Transversal { .. } => true,
            SegKind::Graze { body_above } => body_above == band_is_above,
        };
        // **Two of this solid's faces meeting at one arc and *disagreeing*: refused, and the
        // refusal is a placeholder.** It takes one cylinder class carrying several faces that
        // share a rim — reachable geometry (a split bore whose two bands touch), just not
        // reachable today. The answer that day is almost certainly `.any()`: if any of the
        // solid's faces reaches into the interval, a face is there. It is not written that way
        // because it cannot be measured, and an unmeasured rule is a guess. Marks that **agree**
        // decide nothing by themselves, so they are
        // taken: refusing there would be refusing a case with no guess in it.
        if answer.replace(reaches).is_some_and(|prev| prev != reaches) {
            return Err(reject(RejectReason::CylinderFaceUndecided));
        }
    }
    Ok(answer.unwrap_or(false))
}

/// **Whether the lateral ends at a ruling, from what the line's star holds on the lateral's material
/// side** — `inside` the cylinder or outside it: `chords` secant walls' halves in chord order, and
/// outside, a tangent half (`+τ`, `−τ`) where `halves` says one has an edge on the line. `cell(k,
/// ccw)` is chord `k`'s cell on the side of the sector counter-clockwise of its half (`ccw`) or
/// clockwise of it, as `(in_a, in_b)`.
///
/// The spokes come round as [`star_spokes`] puts them, and each sector is read off the two
/// spokes it lies between: between the lateral's two halves with nothing between, the side itself;
/// beside one of them the lateral's own sector, kept and not read (the premise of
/// [`Chart::slit_at`]); otherwise off every chord of the two, each from its side facing the
/// sector — two that disagree are labels written disagreeing (`LabelConflict`). The spokes of the
/// other side are left out, so that whole side is one sector, not kept. Cells are read in the
/// order's turn and the first refusal stops it; a cell no sector needs is not read.
///
/// Returns whether the lateral ends, and the sector beyond each tangent half as read (`+τ`, `−τ`).
fn lateral_ends(
    inside: bool,
    chords: usize,
    halves: [bool; 2],
    kind: BoolKind,
    mut cell: impl FnMut(usize, bool) -> Result<(bool, bool), RejectReason>,
) -> Result<(bool, [Option<bool>; 2]), RejectReason> {
    use combinatorics::RulingSlot as Slot;
    let spokes = star_spokes(inside, chords, halves)?;
    let of_lateral = |s: Slot| matches!(s, Slot::LateralPlus | Slot::LateralMinus);
    let of_chord = |s: Slot| matches!(s, Slot::Inward | Slot::Outward);
    let mut beyond = [None, None];
    let mut star = Vec::with_capacity(spokes.len());
    for i in 0..spokes.len() {
        let ((s, k, face), (t, j, _)) = (spokes[i], spokes[(i + 1) % spokes.len()]);
        let kept = match (s, t) {
            // Counter-clockwise from the lateral's `+τ` half lies the inside.
            (Slot::LateralPlus, Slot::LateralMinus) => inside,
            (Slot::LateralMinus, Slot::LateralPlus) => !inside,
            _ if of_lateral(s) || of_lateral(t) => true,
            _ => {
                let mut said = None;
                for (spoke, c, ccw) in [(s, k, true), (t, j, false)] {
                    if of_chord(spoke) {
                        let bits = cell(c, ccw)?;
                        if said.replace(bits).is_some_and(|other| other != bits) {
                            return Err(RejectReason::LabelConflict);
                        }
                    }
                }
                // Outside there is always a chord: a station's own wall, or the tangent ruling's
                // one plane standing for every other.
                let (a, b) = said.unwrap_or_else(|| unreachable!("no chord beside {s:?}, {t:?}"));
                let kept = crate::draft::keep(kind, a, b);
                match (s, t) {
                    (_, Slot::TangentPlus) => beyond[0] = Some(kept),
                    (Slot::TangentMinus, _) => beyond[1] = Some(kept),
                    _ => {}
                }
                kept
            }
        };
        star.push((face, kept));
    }
    let ends = crate::draft::LineStar::new(star).continues(LATERAL) == Some(false);
    Ok((ends, beyond))
}

/// The face the lateral's two halves are in a star of [`star_spokes`].
const LATERAL: usize = 0;

/// **The spokes of one side of the lateral round a ruling, in their order** — the lateral's two
/// halves, `chords` secant walls' halves in chord order (inner halves `inside` the cylinder, outer
/// halves outside), and a tangent half (`+τ`, `−τ`) where `halves` says one has an edge on the line,
/// put round by [`combinatorics::ruling_order`]. Each spoke as its slot, its place in chord order,
/// and the face it is a half of: [`LATERAL`], chord `k` as `k + 1`, a tangent half as
/// `chords + 1 + half`.
fn star_spokes(
    inside: bool,
    chords: usize,
    halves: [bool; 2],
) -> Result<Vec<(combinatorics::RulingSlot, usize, usize)>, RejectReason> {
    use combinatorics::RulingSlot as Slot;
    let chord = if inside { Slot::Inward } else { Slot::Outward };
    let mut spokes = vec![
        (Slot::LateralPlus, 0, LATERAL),
        (Slot::LateralMinus, 0, LATERAL),
    ];
    spokes.extend((0..chords).map(|k| (chord, k, k + 1)));
    for (half, slot) in [Slot::TangentPlus, Slot::TangentMinus]
        .into_iter()
        .enumerate()
    {
        if halves[half] {
            spokes.push((slot, 0, chords + 1 + half));
        }
    }
    combinatorics::ruling_order(&mut spokes, |a, b| Ok(a < b))?;
    Ok(spokes)
}

/// **The chord beside one of the lateral's halves inside the cylinder** — round the ruling in
/// [`combinatorics::ruling_order`], the inner half next to the lateral's `+τ` half
/// counter-clockwise (`plus`) or to its `−τ` half clockwise, among `chords` in chord order: that
/// chord's place, and whether the sector between lies counter-clockwise of it (the `ccw` of
/// [`chord_side`]). `None` without a chord.
fn chord_beside_lateral(chords: usize, plus: bool) -> Option<(usize, bool)> {
    use combinatorics::RulingSlot as Slot;
    let spokes = star_spokes(true, chords, [false, false]).ok()?;
    let n = spokes.len();
    let half = if plus {
        Slot::LateralPlus
    } else {
        Slot::LateralMinus
    };
    let at = spokes.iter().position(|s| s.0 == half)?;
    let (slot, k, _) = if plus {
        spokes[(at + 1) % n]
    } else {
        spokes[(at + n - 1) % n]
    };
    (slot == Slot::Inward).then_some((k, !plus))
}

/// **Which side of a chord's plane a sector beside its half lies on** — the `band_is_above` that
/// [`read_bits`] takes for the cell of the sector counter-clockwise of the half about the axis
/// (`ccw`) or clockwise of it, where `near` is whether the line's `+θ` side lies above the wall's
/// plane ([`crate::planes::plus_theta_is_above`]). Round an inner half the counter-clockwise
/// sector lies on the plane's far side from `τ` ([`Station::chords`]); an outer half is the
/// vertically opposite ray, so the plane's sides lie the other way round it.
fn chord_side(near: bool, outward: bool, ccw: bool) -> bool {
    near ^ outward ^ ccw
}

/// **A tangent ruling's wall beside the line** — the wall's two cells there (`WallRuling::beside`)
/// and whether the cylinder's axis lies above the wall's plane, the side the cells' near bits are
/// read on. `CylinderStagesDisagree` where either is missing.
fn wall_beside<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    def: &nacre_exact::Cylinder<N>,
    wall: usize,
    beside: Option<[Label; 2]>,
) -> Result<([Label; 2], bool), RejectReason> {
    let stages = RejectReason::CylinderStagesDisagree;
    let cells = beside.ok_or(stages)?;
    let axis_above = crate::planes::axis_above(jd, wall, def).ok_or(stages)?;
    Ok((cells, axis_above))
}

/// **The sectors beyond a tangent ruling's two halves** — both solids' bits `(in_a, in_b)` on the
/// far side of the wall's plane in each of the wall's two cells beside the line ([`wall_beside`]),
/// in the cells' order. Beside the line on each side the plane's far side holds one sector, between
/// that half and whatever leaves the line beyond it. The cells do not say which side is `+τ`.
fn far_beside(cells: [Label; 2], axis_above: bool) -> [(bool, bool); 2] {
    cells.map(|l| read_bits(&l, !axis_above))
}

/// The one spelling of "which two bits of a label are this cell's chamber": both solids' bits,
/// `(in_a, in_b)`, on the side of the plane the cell occupies. Read for a disk end, an arc end and a
/// ruling's chords alike (`Chart::read_cell`, `Chart::slit_at`), so they cannot drift.
///
/// **The chamber is read off the arrangement, not measured.** The plane arrangement already
/// makes a **disk cell** for every circle a cylinder leaves on a class, and `label_cells` writes
/// four bits on it: which solid's material lies immediately above and below that plane *inside the
/// circle*. That is the band's chamber, stated by the engine that decided it, in the order the
/// engine wrote it — a cylinder class carries the lateral faces of one operand or of both, and the
/// order of the bits does not depend on which.
///
/// A witness ray (`point_in_faces_rat`) — a rational point on the axis, cast through the
/// counterpart's faces, counting crossings — would give the same answers, but it answers a **3D
/// containment** question — the shape the *component* probe asks — when the band's question is the
/// same shape as "does this face survive": two chambers either side of a boundary. Reading the
/// label needs no coordinates, no ray direction, no abstention retry, and has no width ceiling, and
/// it is why a cylinder may stand on either side of the boolean.
pub(crate) fn read_bits(l: &Label, band_is_above: bool) -> (bool, bool) {
    // [A above, A below, B above, B below]
    let i = usize::from(!band_is_above);
    (l[i], l[2 + i])
}

#[cfg(test)]
#[path = "../../tests/read_cell.rs"]
mod tests;
