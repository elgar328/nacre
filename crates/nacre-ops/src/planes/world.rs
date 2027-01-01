//! **The number one boolean counts in.** The engine is one body over [`WorldNum`]: every plane and
//! every cylinder it holds is read in that number, in the world.

use super::WorldName;
use nacre_exact::{Cylinder, Num, Rat};
use nacre_store::Handle;
use nacre_topo::{Model, MotionNode, Surface, WorldFail};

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
