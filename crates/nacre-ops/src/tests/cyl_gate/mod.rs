//! Unit tests of the population gate's own functions, by topic: whether pieces stand apart
//! (`separation`), a lateral face's reach and extent (`lateral_faces`), the tangent wall's row
//! (`tangent_rows`), and the line reader the row reads its wall faces with (`line_reader`).
//! (`tests/suite/cylinder_gate.rs` drives the gate end to end through booleans.)

use super::*;
use crate::assembly::tangent_stretches;
use nacre_exact::Rat;

mod lateral_faces;
mod line_reader;
mod separation;
mod tangent_rows;

/// The class `x = 1`, the D rod's cylinder and the gate's setup for one of the bitten slabs —
/// the rod is the first operand.
fn rod_against(
    m: &Model,
    rod: Handle<Solid>,
    slab: Handle<Solid>,
) -> (
    crate::arrangement::PlaneSetup,
    usize,
    usize,
    Handle<Surface>,
    nacre_topo::CylinderRat,
) {
    let z = Rat::from_int;
    let (setup, cyl_surfs) =
        crate::arrangement::plane_index_setup_inner(m, rod, slab).expect("setup");
    let c = {
        let jd = Judge::new(&setup.geom, setup.standard, &setup.notes).stating(&setup.points);
        (0..setup.geom.len())
            .find(|&k| {
                jd.world_rat(k).is_some_and(|w: [Rat; 4]| {
                    w[0] != z(0)
                        && w[1] == z(0)
                        && w[2] == z(0)
                        && w[0].checked_add(w[3]) == Some(z(0))
                })
            })
            .expect("the class x = 1")
    };
    let (ci, surf, def) = cyl_surfs
        .iter()
        .enumerate()
        .find_map(|(i, &s)| {
            let d = m.world_cylinder_rat(s).ok()?;
            (d.dir()[0] == z(0) && d.dir()[1] == z(0)).then_some((i, s, d))
        })
        .expect("the rod's cylinder");
    (setup, c, ci, surf, def)
}
