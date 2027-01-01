//! **The number one boolean counts in.** The engine is one body over [`WorldNum`]: every plane and
//! every cylinder it holds is read in that number, in the world. What the engine calls a class
//! «with no world statement» is one this number does not state: counting in rationals, every class
//! a turn off the quarters carries; counting in stated numbers, one on a chain with no map.

use super::WorldName;
use nacre_exact::{Cylinder, Num, NumDef, Rat};
use nacre_store::Handle;
use nacre_topo::{Model, MotionNode, Solid, Surface, WorldFail};

/// A number the engine can count in: one the model states its planes and cylinders in, in the
/// world. Each reading fails with the model's own cause.
pub(crate) trait WorldNum: Num {
    fn world_plane(model: &Model, plane: Handle<Surface>) -> Result<WorldName<Self>, WorldFail>;

    fn world_cylinder(
        model: &Model,
        cylinder: Handle<Surface>,
    ) -> Result<Cylinder<Self>, WorldFail>;

    /// The point `p`, stated before `leaf`'s chain, where the chain puts it.
    fn carried(
        model: &Model,
        leaf: Handle<MotionNode>,
        p: [Self; 3],
    ) -> Result<[Self; 3], WorldFail>;

    /// The number moved outward onto the `f64` grid, towards `+∞` when `up`
    /// (`corners::grid_outward_rat`).
    fn outward(self, up: bool) -> Option<Self>;
}

/// **Does a boolean of these solids count in stated numbers?** — where a face is a cylinder's, and
/// some face's surface has no world statement whose numbers `Rat` holds and a stated one. A boolean counts in
/// one number: a rational beside a stated number is a stated number.
///
/// Solids of planes alone are decided over their points, whatever the numbers of their names.
pub(crate) fn states_past_rationals(model: &Model, solids: [Handle<Solid>; 2]) -> bool {
    has_cylinder(model, solids)
        && surfaces(model, solids)
            .any(|s| !stated_in::<Rat>(model, s) && stated_in::<NumDef>(model, s))
}

/// **Is a face of these solids a cylinder's?** — a boolean of solids of planes alone is judged over
/// their points, and no number it counts in is read.
pub(crate) fn has_cylinder(model: &Model, solids: [Handle<Solid>; 2]) -> bool {
    surfaces(model, solids).any(|s| matches!(model.surface(s), Surface::Cylinder { .. }))
}

fn surfaces(model: &Model, solids: [Handle<Solid>; 2]) -> impl Iterator<Item = Handle<Surface>> {
    let shells = solids.into_iter().flat_map(|s| {
        let solid = model.solid(s);
        std::iter::once(solid.outer).chain(solid.cavities.iter().copied())
    });
    (shells.flat_map(|h| model.shell(h).faces.iter())).map(|&f| model.face(f).surface)
}

fn stated_in<N: WorldNum>(model: &Model, s: Handle<Surface>) -> bool {
    match model.surface(s) {
        Surface::Plane { .. } => super::corners::world_narrow::<N>(model, s).is_ok(),
        Surface::Cylinder { .. } => N::world_cylinder(model, s).is_ok(),
    }
}

impl WorldNum for Rat {
    fn world_plane(model: &Model, plane: Handle<Surface>) -> Result<WorldName, WorldFail> {
        let name = model.world_plane_name(plane)?;
        let sense = model
            .world_plane_name_sense(plane)
            .expect("a plane with a world name faces some way in the world");
        Ok(WorldName { name, sense })
    }

    fn world_cylinder(
        model: &Model,
        cylinder: Handle<Surface>,
    ) -> Result<Cylinder<Rat>, WorldFail> {
        model.world_cylinder_rat(cylinder)
    }

    fn carried(
        model: &Model,
        leaf: Handle<MotionNode>,
        p: [Rat; 3],
    ) -> Result<[Rat; 3], WorldFail> {
        model.chain_point_rat(leaf, p)
    }

    fn outward(self, up: bool) -> Option<Rat> {
        super::corners::grid_outward_rat(self, up)
    }
}

impl WorldNum for NumDef {
    fn world_plane(model: &Model, plane: Handle<Surface>) -> Result<WorldName<NumDef>, WorldFail> {
        let (name, sense) = (model.stated_world_plane(plane)).ok_or(WorldFail::Unstated)?;
        let sense = sense.expect("a plane with a world name faces some way in the world");
        Ok(WorldName { name, sense })
    }

    fn world_cylinder(
        model: &Model,
        cylinder: Handle<Surface>,
    ) -> Result<Cylinder<NumDef>, WorldFail> {
        (model.stated_world_cylinder(cylinder)).ok_or(WorldFail::Unstated)
    }

    fn carried(
        model: &Model,
        leaf: Handle<MotionNode>,
        p: [NumDef; 3],
    ) -> Result<[NumDef; 3], WorldFail> {
        let map = model.chain_map(leaf).ok_or(WorldFail::Unstated)?;
        Ok(map.point(&p))
    }

    // A rational as a rational does it. The number itself where no `f64` is outside it: an end is
    // moved only to be a shorter number.
    fn outward(self, up: bool) -> Option<NumDef> {
        let out = match self.rat() {
            Some(q) => super::corners::grid_outward_rat(q, up),
            None => Rat::try_from_f64(if up {
                self.upper_f64()
            } else {
                self.lower_f64()
            }),
        };
        Some(out.map_or(self, NumDef::from))
    }
}
