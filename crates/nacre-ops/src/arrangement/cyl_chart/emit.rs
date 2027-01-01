use super::*;
use crate::planes::WorldNum;
/// **The lateral faces of every cylinder class, emitted from the chart** — the regions road
/// ([`regions::regions`], [`regions::faces`]). Per class: the chart, its cells, each cell read off the
/// neighbouring classes ([`Chart::read_cell`]), then the walk. A class may carry the lateral faces
/// of one operand or of both — the reading is the same. What is refused here by name: a class with
/// no row (`CylinderStagesDisagree`), a θ order that cannot be formed, and a **present cell whose
/// chamber could not be read** — two speaking sides disagreed (`LabelConflict`) or no side spoke
/// (`CylinderStagesDisagree`); the walk names its own.
///
/// **With the faces come the stretches where two of them touch and both run on**
/// ([`crate::assembly::Pinch::LensAndFar`]): the result has no edge there, and whether the two are of
/// one body, which would then touch itself, is the assembly's to say
/// ([`crate::assembly::Tangencies::sides`]). Each of the two charts reads the regions round the line
/// from its own cells, so a stretch one chart names and the other does not is the two readings
/// disagreeing (`CylinderStagesDisagree`) — a check of the kernel on itself, which no input is
/// refused by.
///
/// No sign is derived here: chambers come from [`Chart::read_cell`], the keep rule is
/// `draft::keep` on them, the ruling identity is [`Chart::ruling_name`], the rim's nodes are the
/// split's (`Curved::split_rims` — the result's one cleaning pass drops a node from the cap and
/// the lateral together, `whole_result_faces`), and the winding is the cycle's arc units
/// (`regions`).
pub(crate) fn emit_lateral<N: WorldNum>(
    kind: crate::BoolKind,
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[WorkingCyl<N>],
    curved: &Curved<N>,
    rows: &[crate::bands::CylRow<N>],
) -> Result<(Vec<LocalFace>, Vec<PieceName>), BoolError> {
    let mut out: Vec<LocalFace> = Vec::new();
    // The stretches one chart has named, and those both have.
    let mut once = std::collections::BTreeSet::new();
    let mut touching = Vec::new();
    for k in 0..cyls.len() {
        let def = &cyls[k].def;
        // A class carries a row (`cyl_rows` refuses a class with none) — stated as the refusal
        // `cyl_rows` names for the wiring failure.
        if !rows.iter().any(|r| r.class == k) {
            return Err(reject(RejectReason::CylinderStagesDisagree));
        }
        // An order of the events or the lines that cannot be formed names its own cause
        // (`ThetaUndecided::reason`, `combinatorics::line_order`).
        let chart = chart_of(jd, cyls, k, curved)?;
        let cells = chart.cells();
        let reads: Vec<CellRead<'_>> = cells
            .iter()
            .map(|c| chart.read_cell(jd, cyls, k, kind, c, curved))
            .collect::<Result<_, _>>()?;
        // A present cell whose chamber could not be read, named by why (`CellRead::unread`).
        if let Some(r) = reads.iter().find(|r| r.present && r.emit.is_none()) {
            return Err(reject(
                r.unread
                    .expect("a cell with no chamber says why it has none"),
            ));
        }
        let found = regions::regions(jd, cyls, k, kind, &chart, &cells, &reads)?;
        for &(crossing, piece) in &found.lens_and_far {
            let x = &cyls[k].crossings[crossing];
            let name = x.pieces[piece].name([k, x.other]);
            if once.remove(&name) {
                touching.push(name);
            } else {
                once.insert(name);
            }
        }
        out.extend(regions::faces(
            jd,
            k,
            def,
            &chart,
            &cells,
            &reads,
            curved,
            &cyls[k].crossings,
            &found,
        )?);
    }
    if !once.is_empty() {
        return Err(reject(RejectReason::CylinderStagesDisagree));
    }
    Ok((out, touching))
}
