//! What each motion node's chain amounts to, kept beside the node.

use super::*;
use nacre_exact::{AxisAffine, ChainFold, Cylinder, NumDef, Rigid, Rotation};
use std::sync::{Arc, OnceLock};

/// **How many runs a chain may hold and still be stated** ([`ChainNode::runs`]).
///
/// A point a chain carries is an expression as deep as the chain has runs, and as long as their
/// product: three thousand turns about mixed axes overflow the stack where the expression is read,
/// and where it is dropped. Past this a chain has no statement off the rationals, and a question
/// that needs one is refused as it is for an angle with no statement.
pub(super) const RUNS: u32 = 64;

/// What one run of a chain does: the nodes at its end that are one map to write down.
#[derive(Clone, Copy, Debug)]
enum Run {
    /// Turns about one line, as one turn.
    Turn(Rotation),
    /// Exact motions, as one map.
    Exact(AxisAffine),
    /// One frame node: itself, then the chain of its plane.
    Frame,
}

/// The run a chain ends with, and the node before it.
#[derive(Clone, Copy, Debug)]
struct Last {
    run: Run,
    before: Option<Handle<MotionNode>>,
}

/// **One motion node's whole chain, in the two ways it is read**: folded in rationals
/// ([`ChainFold`]), and stated in numbers that hold cosines and lengths ([`Rigid`]).
///
/// Filled as the node is born from its parent's, so a chain of any depth is never walked; the
/// stated map is worked out when it is first asked for.
#[derive(Clone, Debug)]
pub(crate) struct ChainNode {
    /// `None` where the chain holds a turn off the quarters, a frame with no fold of its own
    /// ([`Model::frame_fold`]), or a frame the fold's form cannot compose with what carries it
    /// ([`ChainFold::then`]), and for every child after.
    fold: Option<ChainFold>,
    /// The run this node ends. `None` where the chain has no statement: [`ChainNode::runs`] is then
    /// past every bound.
    last: Option<Last>,
    /// How many runs the chain is, a frame's plane's chain counted with it. A turn about the line
    /// of the turn before it and an exact motion after an exact one lengthen the run they follow,
    /// so a part turned a thousand times about one axis is one run.
    runs: u32,
    /// `+1`, or `−1` where the chain reflects an odd number of times.
    parity: i8,
    map: OnceLock<Option<Arc<Rigid>>>,
}

impl Model {
    /// The chain of a node stating `motion` after `parent`, folded and measured.
    pub(super) fn chain_of(&self, motion: Motion, parent: Option<Handle<MotionNode>>) -> ChainNode {
        let before = parent.map(|p| &self.chains[p.index() as usize]);
        let exact = motion.exact_affine();
        // Root first: the parent's chain is applied, then this node.
        let fold = match (exact, before) {
            (Some(o), None) => Some(ChainFold::axis(o)),
            (Some(o), Some(p)) => p.fold.as_ref().map(|f| f.then_axis(&o)),
            (None, _) => match motion {
                Motion::Frame {
                    plane,
                    placement,
                    flip,
                } => self.frame_fold(plane, placement, flip),
                _ => None,
            }
            .and_then(|own| match before {
                None => Some(own),
                Some(p) => p.fold.as_ref()?.then(&own),
            }),
        };
        let (last, runs) = self.run_of(motion, exact, parent).unzip();
        let own = match motion {
            Motion::Mirror { .. } => -1,
            Motion::Frame {
                plane, placement, ..
            } => self.chain_parity(self.frame_tail(plane, placement)),
            Motion::Translate { .. } | Motion::Rotate { .. } => 1,
        };
        ChainNode {
            fold,
            last,
            runs: runs.unwrap_or(u32::MAX),
            parity: own * self.chain_parity(parent),
            map: OnceLock::new(),
        }
    }

    /// The run a node stating `motion` after `parent` ends, and how many runs its chain is. `None`
    /// where the chain has no statement.
    fn run_of(
        &self,
        motion: Motion,
        exact: Option<AxisAffine>,
        parent: Option<Handle<MotionNode>>,
    ) -> Option<(Last, u32)> {
        let (last, runs) = match parent.map(|p| &self.chains[p.index() as usize]) {
            None => (None, 0),
            Some(c) => (Some(c.last?), c.runs),
        };
        let fresh = |run: Run, more: u32| {
            let before = parent;
            Some((Last { run, before }, runs.saturating_add(more)))
        };
        let one_line = |r: &Rotation, axis: Axis, pivot: [Rat; 3]| {
            let (i, j) = axis.plane();
            r.axis == axis && r.pivot[i] == pivot[i] && r.pivot[j] == pivot[j]
        };
        if let Motion::Rotate { axis, pivot, angle } = motion
            && let Some(Last {
                run: Run::Turn(r),
                before,
            }) = last
            && one_line(&r, axis, pivot)
            && let Some(sum) = r.angle.checked_add(angle.deg())
            && nacre_exact::turn::takes(sum)
        {
            let run = Run::Turn(Rotation { angle: sum, ..r });
            return Some((Last { run, before }, runs));
        }
        match (motion, last) {
            (
                Motion::Frame {
                    plane,
                    placement,
                    flip,
                },
                _,
            ) => {
                let tail = self.frame_tail(plane, placement);
                let tail = tail.map_or(0, |t| self.chains[t.index() as usize].runs);
                if tail == u32::MAX || self.placed_frame(plane, placement, flip).is_none() {
                    return None;
                }
                fresh(Run::Frame, tail.saturating_add(1))
            }
            (_, last) => match (exact, motion) {
                (Some(own), _) if own.keeps_offset() => match last {
                    Some(Last {
                        run: Run::Exact(a),
                        before,
                    }) if a.then(&own).keeps_offset() => {
                        let run = Run::Exact(a.then(&own));
                        Some((Last { run, before }, runs))
                    }
                    _ => fresh(Run::Exact(own), 1),
                },
                (None, Motion::Rotate { axis, pivot, angle })
                    if nacre_exact::turn::takes(angle) =>
                {
                    fresh(Run::Turn(Rotation { axis, pivot, angle }), 1)
                }
                _ => None,
            },
        }
    }

    /// `leaf`'s whole chain, folded — read through the store first, so a handle from another model
    /// dies here as it does at [`Model::motion`]. `Unstated` where the chain has no fold (a turn off
    /// the quarters, a frame with no fold of its own ([`Model::frame_fold`]), a frame the fold
    /// cannot compose with what carries it).
    pub(super) fn chain_fold(&self, leaf: Handle<MotionNode>) -> Result<&ChainFold, WorldFail> {
        let _ = self.motion(leaf);
        (self.chains[leaf.index() as usize].fold.as_ref()).ok_or(WorldFail::Unstated)
    }

    /// **A chain's handedness** — `−1` where it reflects an odd number of times, the reflections
    /// under a frame node's plane included; `+1` for the world.
    #[doc(hidden)]
    pub fn chain_parity(&self, leaf: Option<Handle<MotionNode>>) -> i8 {
        leaf.map_or(1, |h| self.chains[h.index() as usize].parity)
    }

    /// **`leaf`'s whole chain as one map in stated numbers** — `None` where it has no statement: an
    /// angle [`NumDef::cos_sin`] does not take, a frame whose name is not narrow, or a chain
    /// of too many runs to write down.
    #[doc(hidden)]
    pub fn chain_map(&self, leaf: Handle<MotionNode>) -> Option<&Arc<Rigid>> {
        let node = &self.chains[leaf.index() as usize];
        if node.runs > RUNS {
            return None;
        }
        let map = node.map.get_or_init(|| {
            let Last { run, before } = node.last?;
            let own = match run {
                Run::Turn(r) => Rigid::turn(r)?,
                Run::Exact(a) => Rigid::exact(&a)?,
                Run::Frame => {
                    let Motion::Frame {
                        plane,
                        placement,
                        flip,
                    } = self.motion(leaf).motion
                    else {
                        unreachable!("a frame's run is the frame's node")
                    };
                    let own = Rigid::frame(&self.placed_frame(plane, placement, flip)?);
                    match self.frame_tail(plane, placement) {
                        None => own,
                        Some(t) => own.then(self.chain_map(t)?),
                    }
                }
            };
            Some(Arc::new(match before {
                None => own,
                Some(b) => self.chain_map(b)?.then(&own),
            }))
        });
        map.as_ref()
    }

    /// **A plane's world statement in stated numbers** ([`nacre_exact::stated_plane`]), and which
    /// way its normal points against the plane, as [`Model::world_plane_name_sense`] says it of the
    /// rational name.
    ///
    /// The rational name where there is one ([`Model::world_plane_name`]), so a plane with both is
    /// read one way; else the plane's own name carried by [`Model::chain_map`]. `None` for a plane
    /// with no name, or on a chain with no statement.
    #[doc(hidden)]
    pub fn stated_world_plane(
        &self,
        surf: Handle<Surface>,
    ) -> Option<([NumDef; 4], Option<Orientation>)> {
        if let Ok(name) = self.world_plane_name(surf) {
            let (c, nn) = name.stated();
            return Some((
                nacre_exact::stated_plane(c, &nn).0,
                self.world_plane_name_sense(surf),
            ));
        }
        let (c, nn) = self.surface_name(surf)?.stated();
        let map = self.chain_map(self.surface_motion(surf)?)?;
        let (name, turn) = map.plane(&c, &nn);
        let sense = (self.plane_name_sense(surf)).map(|own| {
            if turn == map.det() {
                own
            } else {
                own.flipped()
            }
        });
        Some((name, sense))
    }

    /// **A cylinder's world statement in stated numbers** — [`Model::world_cylinder_rat`]'s where it
    /// has one, else its truth carried by [`Model::chain_map`]. `None` on a chain with no statement.
    #[doc(hidden)]
    pub fn stated_world_cylinder(&self, surf: Handle<Surface>) -> Option<Cylinder<NumDef>> {
        if let Ok(world) = self.world_cylinder_rat_unchecked(surf) {
            return Some(Cylinder::of_def(&nacre_exact::CylinderDef::from(world)));
        }
        let Surface::Cylinder { def, motion } = self.surface(surf) else {
            return None;
        };
        let own = Cylinder::of_def(def);
        Some(match motion {
            None => own,
            Some(leaf) => own.carried(self.chain_map(*leaf)?),
        })
    }
}

#[cfg(test)]
#[path = "../tests/chain.rs"]
mod tests;
