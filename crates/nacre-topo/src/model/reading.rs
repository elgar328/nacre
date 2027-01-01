//! The frame two statements are read together in, and the hand it is read with.

use super::*;
use nacre_exact::quad::MeetLine;
use nacre_exact::{Cylinder, CylinderDef, Num, NumDef, Rat};

/// **A frame statements are read in, right-handed** — the world, or the frame before a motion
/// chain.
///
/// The place of a point about an axis, which ranks and pieces count by, runs right-handed in the
/// world. A chain that reflects an odd number of times turns the hand of the frame before it, and
/// the same count made there runs the other way; so such a frame is read through `x ↦ −x`, and
/// what is found in it goes back through the same. What counts about an axis takes [`Seen`]
/// statements, and only this makes them, so neither a reader nor a namer of ranks can pass over it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub struct ReadFrame {
    chain: Option<Handle<MotionNode>>,
    mirrored: bool,
}

/// A cylinder, a plane or a point as a [`ReadFrame`] shows it.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct Seen<T>(pub(super) T);

impl<T> std::ops::Deref for Seen<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}

impl ReadFrame {
    /// The world: what is stated there is seen as it stands.
    pub fn world() -> ReadFrame {
        ReadFrame {
            chain: None,
            mirrored: false,
        }
    }

    /// The chain that carries the frame to the world; `None`: it is the world.
    pub fn chain(&self) -> Option<Handle<MotionNode>> {
        self.chain
    }

    pub fn cylinder<N: Num>(&self, c: &Cylinder<N>) -> Seen<Cylinder<N>> {
        Seen(if self.mirrored {
            c.mirrored_x()
        } else {
            c.clone()
        })
    }

    /// The plane with the coefficients `c`.
    pub fn plane<N: Num>(&self, [x, y, z, w]: [N; 4]) -> Seen<[N; 4]> {
        Seen([self.across(x), y, z, w])
    }

    /// The point, or the direction, `p`.
    pub fn point<N: Num>(&self, [x, y, z]: [N; 3]) -> Seen<[N; 3]> {
        Seen([self.across(x), y, z])
    }

    /// A point or a direction found in this frame, as the frame's own statements have it.
    pub fn back<N: Num>(&self, p: &[N; 3]) -> [N; 3] {
        self.point(p.clone()).0
    }

    /// [`ReadFrame::back`] of a line.
    pub fn line_back<N: Num>(&self, line: &MeetLine<N>) -> MeetLine<N> {
        line.mapped(|p| self.back(p))
    }

    fn across<N: Num>(&self, x: N) -> N {
        if self.mirrored {
            x.negated().expect("a stated coordinate has a negative")
        } else {
            x
        }
    }
}

/// Two cylinders in one frame, in the numbers they are read in.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct ReadPair<N: Num> {
    pub cylinders: [Seen<Cylinder<N>>; 2],
    pub frame: ReadFrame,
}

impl ReadPair<Rat> {
    /// The same pair in stated numbers, for a plane that is not rational in its frame.
    pub fn stated(&self) -> ReadPair<NumDef> {
        let stated =
            |c: &Seen<CylinderRat>| Seen(Cylinder::of_def(&CylinderDef::from((**c).clone())));
        ReadPair {
            cylinders: self.cylinders.each_ref().map(stated),
            frame: self.frame,
        }
    }
}

/// [`Model::pair_frame`]'s answer: rational where the two have a rational frame in common.
#[derive(Clone, Debug)]
#[doc(hidden)]
#[allow(clippy::large_enum_variant)] // the wide one, rational, is the common one
pub enum PairFrame {
    Rational(ReadPair<Rat>),
    Stated(ReadPair<NumDef>),
}

impl Model {
    /// The frame before the chain `motion` ends at, as statements under it are read.
    #[doc(hidden)]
    pub fn statement_frame(&self, motion: Option<Handle<MotionNode>>) -> ReadFrame {
        ReadFrame {
            chain: motion,
            mirrored: self.chain_parity(motion) < 0,
        }
    }

    /// **The frame a pair's two statements are read in together** — the one they are written in
    /// where the two share one motion; else the world, in rationals where both are rational there,
    /// and in stated numbers where both are stated there. `None` where neither: a statement off the
    /// rationals, a chain with no statement, or a handle that is not a cylinder.
    ///
    /// The world door reads the statements without the debug check against the caches: `validate`
    /// reads this frame, and a planted lie in a cylinder's cache must reach it.
    #[doc(hidden)]
    pub fn pair_frame(&self, cylinders: [Handle<Surface>; 2]) -> Option<PairFrame> {
        let (
            Surface::Cylinder {
                def: c0,
                motion: m0,
            },
            Surface::Cylinder {
                def: c1,
                motion: m1,
            },
        ) = (self.surface(cylinders[0]), self.surface(cylinders[1]))
        else {
            return None;
        };
        let rational = if m0 == m1 {
            c0.rat().ok().zip(c1.rat().ok())
        } else {
            let world = |h| self.world_cylinder_rat_unchecked(h).ok();
            world(cylinders[0]).zip(world(cylinders[1]))
        };
        let frame = if m0 == m1 {
            self.statement_frame(*m0)
        } else {
            ReadFrame::world()
        };
        if let Some((c0, c1)) = rational {
            return Some(PairFrame::Rational(ReadPair {
                cylinders: [&c0, &c1].map(|c| frame.cylinder(c)),
                frame,
            }));
        }
        let [c0, c1] = cylinders.map(|h| self.stated_world_cylinder(h));
        let frame = ReadFrame::world();
        Some(PairFrame::Stated(ReadPair {
            cylinders: [&c0?, &c1?].map(|c| frame.cylinder(c)),
            frame,
        }))
    }

    /// **A plane in the frame before `chain`, in stated numbers** — its world statement carried back
    /// through the chain's map; the world statement itself with no chain. For a plane
    /// [`Model::plane_in_frame`] does not read there.
    #[doc(hidden)]
    pub fn stated_plane_in_frame(
        &self,
        plane: Handle<Surface>,
        chain: Option<Handle<MotionNode>>,
    ) -> Option<[NumDef; 4]> {
        let (world, _) = self.stated_world_plane(plane)?;
        let Some(leaf) = chain else {
            return Some(world);
        };
        let back = self.chain_map(leaf)?.inverse();
        let nn = nacre_exact::stated_plane_square(&world).clone();
        Some(back.plane(&world, &nn).0)
    }
}
