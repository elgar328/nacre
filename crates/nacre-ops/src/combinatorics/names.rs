use super::*;
use crate::planes::WorldNum;
use nacre_exact::Num;
/// **A vertex's identity** — the sorted plane triple that names it.
///
/// `Eq`/`Hash` give identity dedup so an A-piece and a B-piece that meet at a seam node share one
/// result vertex/edge; `Ord` gives the deterministic node order replay needs — and it is the bare
/// [`NodeKind`]'s lexicographic order, so every "smallest name wins" rule reads unchanged.
///
/// It lives here because the arrangement and the assembler name the same vertices, and the variant
/// is spelled like [`nacre_topo::Vertex::ThreePlane`] so the arrangement, the assembler and the
/// topology store call the thing by one name.
///
/// **A newtype with a private field.** The field is `pub(super)`, so outside `combinatorics` a name
/// can be **read** ([`NodeId::kind`]) but cannot be **made** — the constructors below are the only
/// way one comes into being, and "two spellings of one vertex are one name" holds because
/// nothing can go around them. A plain `enum` guarded by an `rg` command written in a comment is
/// only as good as someone running it — and run, it found fifteen bypasses the green suite had
/// not, and eight more on its last run.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct NodeId(pub(super) NodeKind);

/// **Which kind of point a [`NodeId`] names**, and what it carries.
///
/// **Read it with `match`, never a `_` arm and never `let`-`else`**: a new variant lights up
/// an exhaustive `match` and falls silently into the others. One is not hypothetical:
/// [`nacre_topo::Vertex`] has kinds no name here states yet. Where the
/// happy path really wants `let`-`else`, the `else` carries a full `match` so the new variant still
/// stops the build (`winding`'s `coord_key`).
///
/// **The variant order is a decision, not a listing** — `Ord` runs over it and "smallest name
/// wins" reads it, exactly as [`QuadRoot`]'s doc says of its own two.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) enum NodeKind {
    ThreePlane([usize; 3]), // sorted triple (key into the seam map)
    /// Where two plane classes' meet line crosses a cylinder's lateral surface — the point a
    /// result's [`nacre_topo::Vertex::Pierce`] names (by its place about the cylinder), and the
    /// point a circle is split into arcs at.
    ///
    /// **Two index spaces in one name.** `planes` are plane-class indices and `cyl` is a
    /// **cylinder**-class index (`crate::planes::ClassIx::Cyl`'s payload); they are separate
    /// numberings and a value from one is meaningless in the other. `reuse::canonical` already
    /// carries both kinds in one key, so the precedent is the file's, not this type's.
    Pierce {
        /// The two cutting plane classes, ascending — the [`NodeKind::ThreePlane`] precedent, and
        /// the order `root` is defined against.
        planes: [usize; 2],
        /// The cylinder class whose lateral surface the meet line crosses.
        cyl: usize,
        /// Which crossing, along the meet line of `planes` in stored order.
        root: QuadRoot,
    },
    /// **A point on two or more cylinders' surfaces** — its row in the operation's table
    /// ([`nacre_judge::predicate::SharedPoint`]), which says every cylinder it is on and the plane
    /// classes with something there. It is no meet of two or three of its planes, so on the line of
    /// two classes it is read by the name that line gives it ([`pair_point_on_line`]) or by a class
    /// that cuts the line there ([`pin_for`]).
    PairPoint(usize),
}

/// Delegated so the newtype is invisible in output — `{n:?}` still reads `ThreePlane([0, 1, 2])`,
/// which is what the reject messages and the probe ledgers were written against.
impl std::fmt::Debug for NodeId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

impl NodeId {
    /// **What this name names** — read it as `NodeKind`'s doc says.
    pub(crate) fn kind(self) -> NodeKind {
        self.0
    }

    /// **Whether this name says plane `w`** — [`name_planes`] asked of one plane, without building
    /// the list (a point lies on every plane its name says).
    pub(crate) fn holds_plane<N: WorldNum>(
        self,
        jd: &Judge<'_, WorkingPlane<N>>,
        w: usize,
    ) -> bool {
        match self.0 {
            NodeKind::ThreePlane(t) => t.contains(&w),
            NodeKind::Pierce { planes, .. } => planes.contains(&w),
            NodeKind::PairPoint(p) => jd.pair_point(p).is_some_and(|p| p.planes.contains(&w)),
        }
    }

    /// The name of row `point` of the points on two or more cylinders.
    pub(crate) fn pair_point(point: usize) -> NodeId {
        NodeId(NodeKind::PairPoint(point))
    }

    /// The canonical name of the point where three plane classes meet.
    ///
    /// **Sorting is *this variant's* canonicalization, not the definition of canonical** — see
    /// [`NodeId::pierce`], whose pair carries a root that a re-sort has to restate.
    ///
    /// It does **not** check for a collapsed triple. Two names being equal is a real condition
    /// with *different answers at different callers* — `arrangement::plane_ring` declines
    /// (`CollapsedTriple`), `loops::loop_triples` falls back to naming the vertex from every plane
    /// touching it — so making the constructor fallible would copy that fork to every minting site.
    pub(crate) fn three_planes(t: Canon3) -> NodeId {
        NodeId(NodeKind::ThreePlane(t.planes()))
    }

    /// The canonical name of a `plane ∩ plane ∩ cylinder` point.
    ///
    /// **It is not a sort.** Ordering the two classes can reverse the meet line, and the root
    /// is defined against that line, so the pair and the root move **together**. That rule is
    /// [`QuadRoot::canonical`]'s and this reads it; spelling it again here is how the
    /// same point ends up with two names, one of them pointing at the other root.
    ///
    /// `first`/`second` are the two plane classes **in whatever order the caller solved them**;
    /// `root` is that solve's answer (`Double` for a tangency).
    pub(crate) fn pierce(first: usize, second: usize, cyl: usize, root: QuadRoot) -> NodeId {
        let (planes, root) = QuadRoot::canonical([first, second], root);
        NodeId(NodeKind::Pierce { planes, cyl, root })
    }
}

/// The plane classes a name says, ascending — the three of a three-plane name, a pierce point's pair,
/// those of a shared point's row.
pub(crate) fn name_planes<N: WorldNum>(jd: &Judge<'_, WorkingPlane<N>>, n: NodeId) -> Vec<usize> {
    match n.kind() {
        NodeKind::ThreePlane(t) => t.to_vec(),
        NodeKind::Pierce { planes, .. } => planes.to_vec(),
        NodeKind::PairPoint(p) => jd.pair_point(p).map_or_else(Vec::new, |p| p.planes.clone()),
    }
}

/// **The one door out of the identity and into the machinery that assumes every vertex has a
/// three-plane name** — the ray casts, the ring walks, the wall-and-handle derivations, and the
/// comparison keys. They take `[usize; 3]`, and rightly: an in-flight probe point like
/// `point_in_component`'s `{a, b, q}` is three planes without being any vertex of the arrangement,
/// so a name is the wrong type for their parameter.
///
/// **`None` is a pierce point or a point of two cylinders' curve**, and the answer for every caller
/// behind this door is the same one: it has no three-plane name and none of those paths has another to give. What differs is what
/// each does about it, and that splits in two — see [`three_plane_probes`] for the split.
///
/// Sites that *dispatch* instead of declining stay out of it deliberately — [`node_coords_rat`],
/// [`pierce_point`] and [`loop_winding`]'s lexicographic scan among them, each with its own answer
/// for the other variants. And one is **not** in the
/// ring-and-segment world at all: `reuse::canonical` builds a comparison key, and its answer is
/// that the key's vessel widens (`CanonNode`), not that the question is refused.
///
/// **What keeps this honest is the type, not a convention** ([`NodeId`]'s private field): going
/// around this door is not a thing a caller can do, only a thing it can decline to *use* — and the
/// sites that decline are those that dispatch.
///
/// **[`pierce_name`] is this door's twin.** This door answers only the three-plane half and the
/// twin only the `Pierce` half; a site that reads one half goes through its door. A site that
/// answers both halves reads [`NodeKind`] with `match` instead of asking the two doors in turn:
/// the chain leaves a branch where neither answers, which a new variant
/// would fall into unseen.
pub(crate) fn three_plane_name(n: NodeId) -> Option<[usize; 3]> {
    match n.kind() {
        NodeKind::ThreePlane(t) => Some(t),
        NodeKind::Pierce { .. } | NodeKind::PairPoint(_) => None,
    }
}

/// [`three_plane_name`]'s twin — the payload of a **pierce** name, `None` for any other.
///
/// The three questions its consumers ask are all payload reads: does this root *separate* (a
/// tangency's `Double` does not), which cylinder is the point on, where does it sort along the
/// meet line. Spelling the variant at those sites instead is what the gate above forbids — the
/// door is total over the enum, so a new variant becomes a compile error here rather than a
/// silent fall-through at each call site.
pub(crate) fn pierce_name(n: NodeId) -> Option<([usize; 2], usize, QuadRoot)> {
    match n.kind() {
        NodeKind::ThreePlane(_) | NodeKind::PairPoint(_) => None,
        NodeKind::Pierce { planes, cyl, root } => Some((planes, cyl, root)),
    }
}

/// **The root of the pair `a ∩ b` on cylinder `def` that is the point `at`**, on the caller's word
/// that `at` lies on both planes and on the cylinder — so it is one of the pair's two roots. An
/// interval proves two points apart and never one: the root proved apart from `at` is not it, and
/// the other — whose box is formed and not proved apart — is. `None` for any other reading:
/// neither proved apart, a root with no box, a pair along the axis (whose roots have none —
/// [`Judge::pierce`] needs the line proved off the axis direction). Both proved apart would put the
/// true point in neither box, which the premise denies.
pub(crate) fn root_through<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyl: usize,
    def: &nacre_exact::Cylinder<N>,
    [a, b]: [usize; 2],
    at: nacre_judge::cylinder::CylPoint<'_, N>,
) -> Option<NodeId> {
    let roots = nacre_judge::cylinder::Roots::Boxes { planes: [a, b] };
    // Per root: `None` where its box cannot be formed, else whether it is proved apart.
    let apart = [QuadRoot::Lo, QuadRoot::Hi].map(|root| {
        roots
            .point(jd, cyl, def, root)
            .map(|p| jd.points_apart(nacre_judge::cylinder::CylPoint::Pierce(&p), at))
    });
    debug_assert!(
        apart != [Some(true), Some(true)],
        "both roots of a pair apart from a point the caller puts on both planes"
    );
    match apart {
        [Some(true), Some(false)] => Some(NodeId::pierce(a, b, cyl, QuadRoot::Hi)),
        [Some(false), Some(true)] => Some(NodeId::pierce(a, b, cyl, QuadRoot::Lo)),
        _ => None,
    }
}

/// **Which way pair `q` runs along the line pair `p` also holds**, as pierce roots count it: `+1`
/// where the two pairs' directions `n₀ × n₁` (each ascending, canonical normals — the roots'
/// convention, [`QuadRoot`]) agree, `−1` where they oppose. Read against `cut`, any class whose
/// plane cuts the line: `det(p₀, p₁, cut)` and `det(q₀, q₁, cut)` are each direction against one
/// normal, so their product is the answer — in stored normals, which is what the predicate reads,
/// and each plane's canonical normal is its stored one times its sense
/// ([`Judge::canon_sense`]), so the four senses carry it over (`cut`'s cancels). Decided wherever
/// the predicate is — two parallel directions are never at right angles.
pub(crate) fn line_sense<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    p: [usize; 2],
    q: [usize; 2],
    cut: usize,
) -> i8 {
    let stored = jd.plane_pair_dir_sign(p[0], p[1], cut) * jd.plane_pair_dir_sign(q[0], q[1], cut);
    debug_assert_ne!(stored, 0, "{cut} cuts the line {p:?} and {q:?} hold");
    stored
        * jd.canon_sense(p[0])
        * jd.canon_sense(p[1])
        * jd.canon_sense(q[0])
        * jd.canon_sense(q[1])
}

/// **A pierce point restated on another pair of plane classes through it** — [`pierce_of_pair`]
/// for a pierce name, on its own cylinder. The result's naming asks it where the planes a result
/// vertex's faces lie on are not the pair its name was minted from — a line two classes share on
/// the cylinder names one point by several pairs, and the result keeps faces on only some of them.
pub(crate) fn restate_pierce<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    node: NodeId,
    a: usize,
    b: usize,
) -> Option<NodeId> {
    let (_, cyl, _) = pierce_name(node)?;
    pierce_of_pair(jd, cyls, cyl, node, a, b)
}

/// **The name the pair `a ∩ b` gives the point `at`, a point on cylinder `cyl`** — `Pierce{[a, b],
/// cyl, root}` with the root that puts it there: of `a ∩ b`'s meets with the cylinder, the one
/// lying on `at`'s other planes (a tangency's single `Double` root likewise). `at` is a pierce name
/// of `cyl`, a three-plane name of a point on it, or a point of a curve it shares with another
/// cylinder — which says no plane, so its root is the one at its stated place. `None` when the pair does not meet the cylinder
/// at that point or the arithmetic could not say.
///
/// **A pair with a class of no world statement is read on the caller's word** that the point lies
/// on both planes — the gate's record of a line two classes share (`Aliases::record_shared_ruling`)
/// or the faces through a result vertex — and its root is the one the intervals leave
/// ([`root_through`]).
///
/// **Where both of the pair's roots lie on `at`'s named other planes**, either those planes hold the
/// line `a ∩ b` — a pencil, when both planes of a pierce `at`'s own pair hold it: the name is
/// restated along the other pair's direction ([`line_sense`]) — or a plane of `at` with no world
/// statement is the one that cuts it, and the intervals read the root.
pub(crate) fn pierce_of_pair<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    cyl: usize,
    at: NodeId,
    a: usize,
    b: usize,
) -> Option<NodeId> {
    use nacre_exact::quad::{CylinderMeet, QuadVal};
    let def = &cyls.get(cyl)?.def;
    let (o, m, r2) = (def.origin(), def.dir(), def.r2());
    let own = name_planes(jd, at);
    if let Some((planes, c, _)) = pierce_name(at)
        && c == cyl
        && planes == [a.min(b), a.max(b)]
    {
        return Some(at); // the name is the pair's own
    }
    if let NodeKind::PairPoint(_) = at.kind() {
        let place = pair_point_at(jd, at)?;
        return [QuadRoot::Lo, QuadRoot::Hi, QuadRoot::Double]
            .map(|r| NodeId::pierce(a, b, cyl, r))
            .into_iter()
            .find(|&n| stated_coords(jd, cyl, def, n).is_some_and(|c| same_place(&c, place)));
    }
    // The planes that pick the root: `at`'s others with a world statement.
    let others: Vec<[N; 4]> = own
        .iter()
        .filter(|&&p| p != a && p != b)
        .filter_map(|&p| jd.world_rat(p))
        .collect();
    let by_intervals = || match at.kind() {
        NodeKind::Pierce {
            planes,
            cyl: c,
            root,
        } if c == cyl => {
            let p = jd.pierce(planes, cyl, def, root)?;
            root_through(
                jd,
                cyl,
                def,
                [a, b],
                nacre_judge::cylinder::CylPoint::Pierce(&p),
            )
        }
        NodeKind::Pierce { .. } | NodeKind::PairPoint(_) => None,
        NodeKind::ThreePlane(t) => root_through(
            jd,
            cyl,
            def,
            [a, b],
            nacre_judge::cylinder::CylPoint::Three(t),
        ),
    };
    let (Some(wa), Some(wb), false) = (jd.world_rat(a), jd.world_rat(b), others.is_empty()) else {
        return by_intervals();
    };
    let on = |line: &nacre_exact::quad::MeetLine<N>, s: &QuadVal<N>| {
        others
            .iter()
            .all(|w| nacre_exact::quad::plane_side(w, line, s) == nacre_exact::Orient::Zero)
    };
    let root = match nacre_exact::quad::plane_plane_cylinder(&wa, &wb, &o, &m, r2)? {
        CylinderMeet::Pair { line, s } => {
            let hits: Vec<QuadRoot> = [(QuadRoot::Lo, &s[0]), (QuadRoot::Hi, &s[1])]
                .into_iter()
                .filter(|(_, sv)| on(&line, sv))
                .map(|(r, _)| r)
                .collect();
            match hits[..] {
                [r] => r,
                [_, _] => {
                    // The pencil test is the proposition `names_the_line` asks.
                    let Some((planes, c, own_root)) = pierce_name(at) else {
                        return by_intervals();
                    };
                    if c != cyl || pin_on_line(jd, a, b, &planes).is_some() {
                        return by_intervals();
                    }
                    let ab = [a.min(b), a.max(b)];
                    let cut = (0..jd.planes.len())
                        .find(|&d| jd.plane_pair_dir_sign(ab[0], ab[1], d) != 0)?;
                    let sense = line_sense(jd, planes, ab, cut);
                    if sense == 0 {
                        return None;
                    }
                    return Some(NodeId::pierce(ab[0], ab[1], cyl, own_root.along(sense > 0)));
                }
                _ => return None,
            }
        }
        CylinderMeet::Tangent { line, s } if on(&line, &QuadVal::plain(s.clone())) => {
            QuadRoot::Double
        }
        _ => return None,
    };
    Some(NodeId::pierce(a, b, cyl, root))
}

/// **Every name a point on cylinder `cyl` has** — the one rule for a point on a cylinder, the
/// cylinder twin of [`canonical_triple`]: given `s`, the plane classes through the point
/// (ascending), and `at`, one name of it, the point is the three-plane name of `s`'s canonical
/// independent triple (none where `s` holds no independent three) and the pierce name of every
/// pair of `s` that meets the cylinder there ([`pierce_of_pair`]; a pair whose line lies on the
/// cylinder — a ruling — has none). The names are surfaces' names: whether a face of the cylinder
/// is there is not this question (design «점의 이름»).
///
/// **The pairs of named classes first.** Their roots are exact; a pair with a class of no world
/// statement is then asked against the point as one of those exact names states it — the tightest
/// description of `at` there is — rather than against `at` itself, which an interval alone may
/// place where `at` is a three-plane name with such a class among its planes.
pub(crate) fn names_on_cylinder<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    cyl: usize,
    at: NodeId,
    s: &[usize],
) -> Vec<NodeId> {
    let mut names = Vec::new();
    if let Some(t) = canonical_triple(jd, s) {
        names.push(NodeId::three_planes(t));
    }
    let named = |c: usize| jd.world_rat(c).is_some();
    let pairs: Vec<[usize; 2]> = (0..s.len())
        .flat_map(|i| ((i + 1)..s.len()).map(move |j| [s[i], s[j]]))
        .collect();
    let (exact, interval): (Vec<[usize; 2]>, Vec<[usize; 2]>) =
        pairs.into_iter().partition(|p| named(p[0]) && named(p[1]));
    for [a, b] in exact {
        if let Some(n) = pierce_of_pair(jd, cyls, cyl, at, a, b) {
            names.push(n);
        }
    }
    let anchor = names
        .iter()
        .copied()
        .find(|&n| pierce_name(n).is_some())
        .unwrap_or(at);
    for [a, b] in interval {
        if let Some(n) = pierce_of_pair(jd, cyls, cyl, anchor, a, b) {
            names.push(n);
        }
    }
    names
}

/// **The names of a list of *candidates*, pierce points dropped.**
///
/// **This is the licence.** Behind the door there are two shapes and only one of them may lose a
/// member:
///
/// - a **probe list** may — its consumers try each member until one decides, and an exhausted list
///   is already a named decline (`nesting::cell_inside` answers `NoClearRay`, `boolean`'s
///   `first_deciding` answers `Ok(None)` and leaves the rejection to its caller);
/// - a **ring** may not — dropping a node from a cyclic sign sequence produces a *different
///   polygon* and answers a different question, confidently. Those sites collect through
///   `Option<Vec<_>>` instead, which cannot drop a member even by accident.
///
/// Written as one named function rather than a `filter_map` at each site so the licence travels
/// with the call: typing this name at a ring walk is a visible category error.
pub(crate) fn three_plane_probes(nodes: impl IntoIterator<Item = NodeId>) -> Vec<[usize; 3]> {
    nodes.into_iter().filter_map(three_plane_name).collect()
}

/// **What pins an endpoint on its edge's line** — the third carrier, in the vocabulary that names
/// it.
///
/// A traced segment's ends are plane triples, pinned by a third plane class; the arc split puts a
/// **cylinder** crossing in the middle of a segment, and that point has no third *plane* — what
/// pins it is the quadric, and its name is the [`NodeKind::Pierce`] the edge already carries in
/// its endpoint list. So the pin says **which kind** and the name is read from beside it, rather
/// than a second copy living here.
///
/// The two arms are two *orders*, not two spellings of one: [`order_along`] reads a class
/// through `orient3d` × `dir_sign` (integer predicates), and a pierce point through the
/// `a + b√c` tower. Naming the kind is what makes the second reachable at all — a `usize` had
/// nowhere to say "not a plane".
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum EndPin {
    /// The third plane class: the point is `P ∩ wall ∩ this`.
    Class(usize),
    /// A cylinder crossing: the point is the [`NodeKind::Pierce`] this endpoint is named by.
    Cylinder,
}

/// **What carries a ring edge** — the plane whose meet with `P` the edge rides, or the circle an
/// arc rides.
///
/// The two arms are not symmetric and should not be made so. A plane carrier is an *index*: the
/// class table answers everything about it, and the direction it gives is the same at both ends. An
/// arc carrier has to carry the cylinder itself, because the direction it gives depends on **where
/// on the circle** it is asked — which is what [`dir_at`]'s `node` is for.
#[derive(Clone, Debug)]
pub(crate) enum Carrier<N: Num = nacre_exact::Rat> {
    Plane {
        /// The plane whose meet with `P` carries this edge.
        wall: usize,
        /// The travel sense along `n_P × n_wall`, when the **endpoints** cannot supply it.
        ///
        /// An arc split cuts a segment at pierce points, and `order_along` speaks three-plane
        /// classes only — so a sub-segment with a cut end has nothing to derive its sense from.
        /// The split does know it (it sorted those points along the line), so it carries it here
        /// rather than leaving a hole for [`edge_dir`] to fall into. `None` on an edge whose two
        /// named ends still answer, which is every edge no split touched.
        sense: Option<i8>,
    },
    Arc(Box<ArcCarrier<N>>),
    /// A straight edge on the **lateral surface** — see [`RulingCarrier`]. Like an arc it must
    /// carry the cylinder itself; unlike an arc its direction (`±m`) is the same at both ends.
    Ruling(Box<RulingCarrier<N>>),
}

/// **A ring edge's carrier** — the type half of "a line is unordered, a circle is ordered".
///
/// A plane-carried edge rides one wall class (`Ring.walls`) — a straight edge between two planes,
/// so a lateral's ring has none. A curved wall carries both its carriers, the cylinder and a
/// plane: an arc rides a cylinder **and** the plane of the rim it lies on, whichever face states
/// it. `plane` is that rim's plane class — on a cap the cap's own, on a result's lateral the class
/// its chart read the rim from, on an operand's lateral the cap across the edge — so the assembly
/// states an arc's carriers off the wall alone, and the second face that states one is checked
/// against the first. For it the ring additionally remembers **which way around the axis this
/// edge runs**: `ccw` restates the arrangement's own convention (an arc `arrangement::Piece`'s
/// `end` runs counter-clockwise about the axis — the even half-edge travels that way, its twin the
/// other), carried rather than re-derived. That bit is what lets `edge_for` tell the two
/// complementary arcs between one pair of pierce vertices apart.
///
/// A variant rather than a `usize::MAX` sentinel also keeps a hazard out:
/// `dissolve_straight_angles` folds equal walls (and one line's two spellings, [`SharedLines`]),
/// and two arcs of different circles — or of one circle in different directions — compare unequal,
/// where two sentinels would compare `MAX == MAX`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Wall {
    Plane(usize),
    Arc {
        cyl: usize,
        ccw: bool,
        plane: usize,
    },
    /// A ruling piece: straight on the lateral, so like a line its ends order it — but its
    /// carriers are the cylinder and `plane`, the plane class that holds the ruling, and `side`
    /// names which of that plane's two rulings it is ([`RulingCarrier::side`]). `side` is
    /// measured against `plane` and means nothing without it: one line held by a tangent plane
    /// and a plane through the axis is `0` against the first and `±1` against the second. Every
    /// producer states the plane it measured against — on a plane face the face's own class, on a
    /// result's lateral the chart station's wall, on an operand's lateral the plane across the edge. `up` restates the arrangement's
    /// convention (a ruling `arrangement::Piece`'s `end` ascends the axis; the even half-edge
    /// travels up, its twin down), carried like `Arc::ccw`.
    Ruling {
        cyl: usize,
        side: i8,
        up: bool,
        plane: usize,
    },
    /// A piece of the curve two cylinders share, from one of its named points
    /// to the next — a side face's alone, as [`crate::draft::Bound::Piece`] is, which is a closed
    /// piece. `forward` when the edge runs the way the piece does in the lower class's reading.
    Piece {
        name: crate::planes::PieceName,
        forward: bool,
    },
}

/// **A line two plane classes share on a cylinder, as one of the two reads it** — read off the
/// gate's record ([`crate::planes::SharedRuling`]), never decided again: `other` is the second
/// class, `cyl` the cylinder, `side` which of the reading class's two rulings the line is
/// ([`ruling_side_signed`] against that class — `0` for a tangent class's one ruling). Every class
/// of the pair reads it (`split_rulings`); whether the reading class also states it as a station of
/// the cylinder's chart is the record's own `stated_by`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SharedLine {
    pub(crate) other: usize,
    pub(crate) cyl: usize,
    pub(crate) side: i8,
}

/// **One record of the gate, read by `own`** — `None` when `own` is not one of its two classes,
/// when the arithmetic runs out, or when the interval cannot tell which of a class's rulings with no
/// world statement the line is. The line is the record's own ([`SharedRuling::at`]), so the
/// other class's coefficients are not read; `own`'s side of it is exact where `own` has a world
/// statement, and otherwise the interval sign ([`Judge::ruling_side_at`]).
///
/// [`SharedRuling::at`]: crate::planes::SharedRuling::at
pub(crate) fn shared_line<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    cyl: usize,
    sr: &crate::planes::SharedRuling<N>,
    own: usize,
) -> Option<SharedLine> {
    let (a, b) = sr.line;
    let other = if a == own {
        b
    } else if b == own {
        a
    } else {
        return None;
    };
    let def = &cyls.get(cyl)?.def;
    let Some(w) = jd.world_rat(own) else {
        // A class with no world statement shares the line only as a sectioned class, which
        // cuts the lateral within the radius: the line is one of its two rulings, off the plane
        // between them, so the interval sign answers.
        let side = jd.ruling_side_at(own, def, &sr.at)?;
        return Some(SharedLine { other, cyl, side });
    };
    // `ruling_side_signed`'s plane — through the axis, normal `m × n_own` — asked of the record's
    // point of the line. The normal's own sign carries the convention, so the plane is not
    // canonicalized.
    let (o, m) = (def.origin(), def.dir());
    let c = nacre_exact::cross3(&m, &[w[0].clone(), w[1].clone(), w[2].clone()])?;
    let side = nacre_exact::dot_sign(&c, &nacre_exact::vec_sub(&sr.at, &o)?).signum();
    Some(SharedLine { other, cyl, side })
}

/// **Every record of the gate, with the two classes that read it** — `(own, cylinder, record)`, in
/// cylinder then record order — the one walk [`SharedLines::of`] and [`shared_lines_of`] are made
/// of, each reading through [`shared_line`].
fn shared_line_records<N: WorldNum>(
    cyls: &[crate::planes::WorkingCyl<N>],
) -> impl Iterator<Item = (usize, usize, &crate::planes::SharedRuling<N>)> {
    cyls.iter().enumerate().flat_map(|(ci, cy)| {
        cy.shared
            .iter()
            .flat_map(move |sr| [sr.line.0, sr.line.1].map(|own| (own, ci, sr)))
    })
}

/// **The lines plane class `own` shares on the cylinders**, one per record it is a class of —
/// `None` when one of them cannot be read. The arrangement's reading (`split_rulings`): a line it
/// cannot place is a ruling it cannot fold, so the class refuses rather than reading a bend.
pub(crate) fn shared_lines_of<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    own: usize,
) -> Option<Vec<SharedLine>> {
    shared_line_records(cyls)
        .filter(|&(o, _, _)| o == own)
        .map(|(o, ci, sr)| shared_line(jd, cyls, ci, sr, o))
        .collect()
}

/// **The recorded line a segment on wall `wall` lies along, among one class's `lines`** — `None`
/// when the pair is no recorded line. The one lookup every reader of a segment's line makes (pass
/// A's cut of a line at its vertices, and the ruling split's crossings, its fold and the test of
/// whether it folds at all). A segment folds onto one cylinder's ruling, so a wall whose line
/// with the class is a ruling of **two** is refused by the name of two surfaces meeting,
/// [`RejectReason::CylinderPairContact`]. **The two side faces need not meet there**: an edge of one
/// solid can stand on a ruling both surfaces hold, past one face or both
/// (`a_point_or_a_line_the_faces_do_not_share_is_refused_by_the_pairs_name`).
pub(crate) fn line_along(
    lines: &[SharedLine],
    wall: usize,
) -> Result<Option<&SharedLine>, RejectReason> {
    let mut on = lines.iter().filter(|l| l.other == wall);
    let first = on.next();
    match on.next() {
        Some(_) => Err(RejectReason::CylinderPairContact),
        None => Ok(first),
    }
}

/// **Every plane class's shared lines** — the table «do these two walls of one face run along
/// one line?» reads ([`SharedLines::one_line`]).
///
/// **Why a line has two spellings on one face.** A segment on a line the gate recorded is
/// stated in the ruling vocabulary where it runs along the lateral (`split_rulings`' fold — the
/// chart needs the station there) and stays a plane segment past the lateral's cap, so one
/// straight edge of a prism taller than the cylinder arrives as `Wall::Ruling` below the rim and
/// `Wall::Plane` above it. Compared as values the two are a bend, and the point between them
/// stays a vertex that only the other solid's surfaces name. On a lateral face one line is two
/// rulings the same way: a chart station is spelled by the smallest wall of the pieces it folds,
/// stretch by stretch, so where a secant wall's piece ends and the tangent wall's own piece goes
/// on, the face's ring names the line by the secant below the point and by the tangent wall
/// above it.
///
/// A record a class cannot read is left out, and a pair it would have joined reads as a bend —
/// the vertex stays, never a wrong answer.
#[derive(Clone, Debug, Default)]
pub(crate) struct SharedLines {
    by_class: HashMap<usize, Vec<SharedLine>>,
    /// The points a piece of two cylinders' curve ends at whatever planes cut it.
    curve_ends: std::collections::HashSet<NodeId>,
}

/// Whether the named point `rank` of the curve of `on` is where one of its pieces ends whatever
/// planes cut it: a point the curve crosses itself at.
pub(crate) fn is_curve_end<N: WorldNum>(
    cyls: &[crate::planes::WorkingCyl<N>],
    on: [usize; 2],
    rank: usize,
) -> bool {
    use nacre_exact::cylinder_pair::{PairCurve, PieceEnds};
    cyls[on[0]].crossings.iter().any(|x| {
        x.other == on[1]
            && matches!(&x.curve, PairCurve::Curve { pieces, .. } if pieces.iter().any(|p| {
                match p.ends {
                    PieceEnds::Closed { .. } => false,
                    PieceEnds::Open { from, to } => rank == from || rank == to,
                    PieceEnds::Returns(at) => rank == at,
                }
            }))
    })
}

impl SharedLines {
    /// Built from the gate's records, every class of every record reading it.
    pub(crate) fn of<N: WorldNum>(
        jd: &Judge<'_, WorkingPlane<N>>,
        cyls: &[crate::planes::WorkingCyl<N>],
    ) -> Self {
        let mut by_class: HashMap<usize, Vec<SharedLine>> = HashMap::new();
        for (own, ci, sr) in shared_line_records(cyls) {
            if let Some(l) = shared_line(jd, cyls, ci, sr, own) {
                by_class.entry(own).or_default().push(l);
            }
        }
        let curve_ends = cyls
            .iter()
            .enumerate()
            .flat_map(|(k, c)| c.crossings.iter().map(move |x| (k, x)))
            .filter(|(k, x)| *k < x.other)
            .flat_map(|(k, x)| {
                let on = [k, x.other];
                (0..x.named.len())
                    .filter(move |&r| is_curve_end(cyls, on, r))
                    .map(move |r| NodeId::pair_point(x.points[r]))
            })
            .collect();
        Self {
            by_class,
            curve_ends,
        }
    }

    /// Whether a ring turns at `n` whatever its two walls are: two pieces of two cylinders' curve end
    /// at a point it crosses itself at.
    pub(crate) fn keeps(&self, n: NodeId) -> bool {
        self.curve_ends.contains(&n)
    }

    /// **Do walls `a` and `b` of one face on `own` run along one line?** Equal walls do. A plane
    /// wall and a ruling piece do when the plane pair is a line the gate recorded on that
    /// cylinder and the ruling is that line on `own` (same cylinder, same side): the plane wall
    /// has no direction, so the ruling's `up` is not asked. Two ruling pieces on a lateral face do
    /// when they are one line in two spellings — `(plane, side)` against each of the two classes
    /// of one record on that cylinder (a chart station's wall, and the tangent wall a piece holds
    /// alone): each class reads its own side of the record, and a plane pair meets in one line.
    /// They run one way only with the same `up`, so a ruling walked back is a cusp, not a straight
    /// run.
    pub(crate) fn one_line(&self, own: ClassIx, a: Wall, b: Wall) -> bool {
        if a == b {
            return true;
        }
        // Two stretches of one piece of two cylinders' curve, run the same way.
        if let (
            Wall::Piece {
                name: x,
                forward: fx,
            },
            Wall::Piece {
                name: y,
                forward: fy,
            },
        ) = (a, b)
        {
            return x.cyls() == y.cyls() && x.place() == y.place() && fx == fy;
        }
        let ClassIx::Plane(own) = own else {
            let (
                Wall::Ruling {
                    cyl: ka,
                    side: sa,
                    up: ua,
                    plane: pa,
                },
                Wall::Ruling {
                    cyl: kb,
                    side: sb,
                    up: ub,
                    plane: pb,
                },
            ) = (a, b)
            else {
                return false;
            };
            let reads = |p: usize, other: usize, side: i8| {
                self.by_class.get(&p).is_some_and(|ls| {
                    ls.iter()
                        .any(|l| l.other == other && l.cyl == ka && l.side == side)
                })
            };
            return ka == kb && ua == ub && reads(pa, pb, sa) && reads(pb, pa, sb);
        };
        let along = |w: usize, cyl: usize, side: i8| {
            self.by_class.get(&own).is_some_and(|ls| {
                ls.iter()
                    .any(|l| l.other == w && l.cyl == cyl && l.side == side)
            })
        };
        match (a, b) {
            (
                Wall::Plane(w),
                Wall::Ruling {
                    cyl, side, plane, ..
                },
            )
            | (
                Wall::Ruling {
                    cyl, side, plane, ..
                },
                Wall::Plane(w),
            ) => plane == own && along(w, cyl, side),
            _ => false,
        }
    }
}

#[cfg(test)]
impl SharedLines {
    /// A table holding `lines` for `own` alone — for the cleaning's tests, which build rings
    /// without a judge.
    pub(crate) fn of_class(own: usize, lines: Vec<SharedLine>) -> Self {
        Self {
            by_class: HashMap::from([(own, lines)]),
            curve_ends: Default::default(),
        }
    }
}

impl Wall {
    /// The same carrier walked the other way: a plane wall is direction-blind, the same
    /// arc walked back runs the other way about the axis, the same ruling piece descends.
    /// The *complementary* arc between the same two nodes keeps its flag instead (the `Wall`
    /// doc says what reads it).
    pub(crate) fn reversed(self) -> Self {
        match self {
            Wall::Plane(p) => Wall::Plane(p),
            Wall::Arc { cyl, ccw, plane } => Wall::Arc {
                cyl,
                ccw: !ccw,
                plane,
            },
            Wall::Ruling {
                cyl,
                side,
                up,
                plane,
            } => Wall::Ruling {
                cyl,
                side,
                up: !up,
                plane,
            },
            Wall::Piece { name, forward } => Wall::Piece {
                name,
                forward: !forward,
            },
        }
    }
}

/// The circle an arc rides, and which way around it the arc runs.
#[derive(Clone, Debug)]
pub(crate) struct ArcCarrier<N: Num = nacre_exact::Rat> {
    /// The cylinder class — the arc's **identity**, so "two arcs of one circle" is an index
    /// comparison and not a geometric one.
    pub cyl: usize,
    pub def: nacre_exact::Cylinder<N>,
    /// The plane class the arc lies on — the `Wall::Arc`'s `plane`. Where on a generator the arc
    /// stands is that plane's section — a circle across the axis, an ellipse oblique to it — read
    /// by the one height order of two sections ([`ChartPoint::order`]).
    pub plane: usize,
    /// `true` when travel is counter-clockwise about the cylinder's axis — the convention the
    /// `Wall` doc states for `ccw`.
    pub ccw: bool,
}

/// The **ruling** a straight lateral edge rides: a wall plane parallel to a cylinder's axis meets
/// the lateral surface in up to two axis-parallel lines, and `(cyl, plane, side)` names which of
/// the two this is (`side` against `plane`, as `Wall::Ruling` says).
#[derive(Clone, Debug)]
pub(crate) struct RulingCarrier<N: Num = nacre_exact::Rat> {
    /// The cylinder class — the ruling's identity, with `plane` and `side`.
    pub cyl: usize,
    pub def: nacre_exact::Cylinder<N>,
    /// Which of the two parallel rulings — what [`ruling_side_signed`] answers of any point on
    /// the ruling, whose convention is stated there — or `0`, the single ruling of a **tangent**
    /// wall: an identity key like the other two values, never a sign to multiply by (the sign
    /// consumers assert it away).
    pub side: i8,
    /// `true` when travel runs along `+m` — `Wall::Ruling`'s `up`.
    pub up: bool,
    /// The plane class `side` was measured against — `Wall::Ruling`'s, carried on.
    pub plane: usize,
}

impl<N: WorldNum> Carrier<N> {
    /// A plane carrier whose sense its endpoints still supply — every edge outside a split.
    pub(crate) fn plane(wall: usize) -> Carrier<N> {
        Carrier::Plane { wall, sense: None }
    }
}

/// One edge of a ring on plane `P`, carrying **its own geometry** rather than leaving it to be
/// recovered from the two endpoint names.
///
/// **Why this type exists.** A vertex name is a plane triple, and reading an edge's supporting
/// plane back out of its endpoints — "the class the two names share besides `P`" — works only while
/// every vertex lies on exactly three planes. It is an accident of the corpus, not an invariant:
/// let four planes meet at a point, give the point one canonical name, and the shared class is
/// **some other plane than the one the edge rides**, silently. So the walker that knows the edge —
/// the DCEL half-edge, which was told its wall — hands the geometry over instead, and only rings
/// whose provenance is *names alone* go through `ring_from_names` (test-only).
#[derive(Clone, Debug)]
pub(crate) struct RingEdge<N: Num = nacre_exact::Rat> {
    /// Identity of the vertex this edge leaves.
    pub node: NodeId,
    /// Identity of the vertex it reaches.
    ///
    /// **Two pins and two names, so the end a direction is read at can be checked.** A direction is
    /// a property of `(edge, node)` — for a straight edge the two ends give the same answer, so
    /// nothing would need to say which end it means, and a direction taken at the *wrong* node
    /// looks unspellable but is legal; with one name beside two pins, such a call cannot be caught.
    /// With both names here, [`dir_at`] can check that the node it is asked about is actually on
    /// this edge.
    ///
    /// Measured: 153,798 rings in the suite, **0** where an edge's far end is not the next
    /// edge's start — so "a ring is a chain" is asserted here rather than left a producer's
    /// promise.
    pub to: NodeId,
    /// What carries the edge — a plane's meet with `P`, or a circle ([`Carrier`]).
    pub carrier: Carrier<N>,
    /// What pins each endpoint on the carrier — a third plane, or the cylinder an arc split put
    /// there ([`EndPin`]). Not a name: see [`RingEdge`]'s note.
    pub from_h: EndPin,
    pub to_h: EndPin,
}

/// **A ring's edges from its nodes and walls**, ready for the exact predicates - built from the
/// walls the ring carries, in the engine's own vocabulary: a result face's ring
/// (`draft::Ring::edges`) and an operand lateral's cycle (`NamedRing`) alike.
///
/// A wall becomes its carrier (`Wall::Arc` an [`ArcCarrier`] with the class
/// table's def - the same clone convention every producer follows - and its `plane`, which
/// gives the arc its height on a lateral's chart; a
/// `Wall::Ruling`'s, the plane its `side` was measured against, is carried on), a pierce end
/// on a plane edge by `pin_for` (its cylinder when both planes of its pair hold the edge's
/// line) and elsewhere by its cylinder, and a three-plane end by `pin_on_line` - so a mixed
/// ring yields edges its consumers fork on (`ring_is_mixed`). Flattening walls to plane indices
/// for a plane-only derivation would refuse every mixed ring here, before any consumer could
/// abstain.
///
/// `p` is the plane class the ring lies in, which pins a **three-plane** end on its edge's
/// line; a lateral ring (on a cylinder) has none — its corners are pierce names — and passes
/// `None`, so a three-plane end there is refused by name rather than pinned by a guess.
pub(crate) fn ring_edges<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    cyls: &[crate::planes::WorkingCyl<N>],
    nodes: &[NodeId],
    walls: &[Wall],
    p: Option<usize>,
) -> Result<Vec<RingEdge<N>>, BoolError> {
    if nodes.len() != walls.len() {
        return Err(reject(RejectReason::RingNaming));
    }
    let pin = |n: NodeId, wall: &Wall| -> Result<EndPin, BoolError> {
        match n.kind() {
            // A pierce end is pinned by a plane of its pair that cuts the line, or by its
            // cylinder where both hold it; a point on a line two classes share on the cylinder
            // can arrive under the other pair's name, so on a plane edge its pin is derived —
            // `pin_for`, the one rule («a pin is a function of the name and the line»).
            NodeKind::Pierce { .. } => match (wall, p) {
                (Wall::Plane(c), Some(p)) => {
                    pin_for(jd, p, *c, n).ok_or_else(|| reject(RejectReason::RingNaming))
                }
                _ => Ok(EndPin::Cylinder),
            },
            // On its two cylinders; on a plane edge it is pinned where that line names it.
            NodeKind::PairPoint(_) => match (wall, p) {
                (Wall::Plane(c), Some(p)) => {
                    pin_for(jd, p, *c, n).ok_or_else(|| reject(RejectReason::RingNaming))
                }
                (Wall::Plane(_), None) => Err(reject(RejectReason::RingNaming)),
                _ => Ok(EndPin::Cylinder),
            },
            NodeKind::ThreePlane(t) => {
                let (Wall::Plane(c), Some(p)) = (wall, p) else {
                    // A three-plane point on a curved carrier, or on a lateral ring, has no
                    // third plane to pin it with - no producer builds the shape today, and it
                    // is refused by name rather than guessed at.
                    return Err(reject(RejectReason::RingNaming));
                };
                pin_on_line(jd, p, *c, &t)
                    .map(EndPin::Class)
                    .ok_or_else(|| reject(RejectReason::RingNaming))
            }
        }
    };
    let def_of = |cyl: usize| -> Result<nacre_exact::Cylinder<N>, BoolError> {
        Ok(cyls
            .get(cyl)
            .ok_or_else(|| reject(RejectReason::PierceVertexUnnamed))?
            .def
            .clone())
    };
    (0..nodes.len())
        // A lateral ring's pieces are its [`LateralLoop::Piece`]s, read with their crossing.
        .filter(|&i| p.is_some() || !matches!(walls[i], Wall::Piece { .. }))
        .map(|i| {
            let jn = (i + 1) % nodes.len();
            let wall = &walls[i];
            let carrier = match wall {
                Wall::Plane(c) => Carrier::plane(*c),
                Wall::Arc { cyl, ccw, plane } => Carrier::Arc(Box::new(ArcCarrier {
                    cyl: *cyl,
                    def: def_of(*cyl)?,
                    plane: *plane,
                    ccw: *ccw,
                })),
                Wall::Ruling {
                    cyl,
                    side,
                    up,
                    plane,
                } => Carrier::Ruling(Box::new(RulingCarrier {
                    cyl: *cyl,
                    def: def_of(*cyl)?,
                    side: *side,
                    up: *up,
                    plane: *plane,
                })),
                Wall::Piece { .. } => return Err(reject(RejectReason::RingNaming)),
            };
            Ok(RingEdge {
                node: nodes[i],
                to: nodes[jn],
                carrier,
                from_h: pin(nodes[i], wall)?,
                to_h: pin(nodes[jn], wall)?,
            })
        })
        .collect()
}

/// Recover a ring's edges from its vertex names — the classic derivation, in **one** place.
///
/// Sound exactly while each name lists all three of its planes and no more (see [`RingEdge`]). The
/// tracer's crossed-edge wall reads the wall the producer carries (`NamedRing`) instead, so no
/// production path derives ring geometry from names; this is for hand-built test rings, whose
/// vertices are clean three-plane points by construction. It takes bare triples, not
/// [`NodeId`]s, because it is a **fixture constructor**: its callers hold hand-written literals,
/// so this is where those become names (`NodeId::three_planes`).
#[cfg(test)]
pub(crate) fn ring_from_names<N: WorldNum>(
    p: usize,
    ring: &[[usize; 3]],
) -> Result<Vec<RingEdge<N>>, BoolError> {
    (0..ring.len())
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let shared: Vec<usize> = a.iter().copied().filter(|x| b.contains(x)).collect();
            if shared.len() != 2 || !shared.contains(&p) {
                return Err(reject(RejectReason::RingNaming));
            }
            let wall = shared[usize::from(shared[0] == p)];
            let third = |t: [usize; 3]| t.iter().copied().find(|&x| x != p && x != wall);
            let (Some(from_h), Some(to_h)) = (third(a), third(b)) else {
                return Err(reject(RejectReason::RingNaming));
            };
            Ok(RingEdge {
                node: NodeId::three_planes(Canon3::three(a)),
                to: NodeId::three_planes(Canon3::three(b)),
                carrier: Carrier::plane(wall),
                from_h: EndPin::Class(from_h),
                to_h: EndPin::Class(to_h),
            })
        })
        .collect()
}

/// **Which plane of a point's name pins it on the line `a ∩ b`.**
///
/// **Every site that pins a point on a line calls this**, directly or through [`pin_for`].
/// The risk it stands against is this codebase's dominant defect shape: the rule inlined in a
/// sibling as a **reduced** copy — no cut test, no smallest rule, a `panic` where this returns
/// `None`.
///
/// **The rule, and why each half of it.** A handle only has to be *some* plane through the node
/// that **cuts** `a ∩ b` — that is all [`order_along`] asks of it, since it reads the handle through
/// `orient3d × dir_sign`. One *parallel* to the line names no point on it and would read `0` against
/// everything, fabricating a coincidence rather than missing one; hence
/// [`Judge::plane_pair_dir_sign`] `!= 0`. Under a concurrency several qualify and **any will do**,
/// so the **smallest** is taken and replay stays stable. `None` is "this name pins nothing here",
/// which each caller turns into its own vocabulary rather than sharing one label.
///
/// `t` comes in sorted — a name's planes ([`NodeId::three_planes`] and [`NodeId::pierce`] sort
/// them) or a sorted set of them — so "smallest qualifying" is the first that qualifies.
///
/// **Which half of this rule decides an answer, measured by breaking each.** Candidates
/// number two on 61,417 of the suite's 7,996,291 calls and three on 884, so "smallest" is not
/// vacuous *as a choice* — yet taking the **largest** instead leaves the bit census **identical**.
/// That is not a limp instrument: it measures the invariant above, that any will do. What does
/// decide is the **cut test**: invert it and the census stops at row 121 of 412. So the smallest
/// rule buys replay stability, and the cut test buys correctness.
///
/// `t` is a slice because a point is not always asked by a name of its own three: the ray
/// orders a query that lies on its plane `p` without `p` in its name, and the grouping's locator
/// picks from every plane of the query. Such a name can hold the line itself — a pencil of three
/// planes through it — and only the cut test leaves that plane out.
pub(crate) fn pin_on_line<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    a: usize,
    b: usize,
    t: &[usize],
) -> Option<usize> {
    t.iter()
        .copied()
        .find(|&c| c != a && c != b && jd.plane_pair_dir_sign(a, b, c) != 0)
}

/// **A three-plane name that went through the rule** — the only thing
/// [`NodeId::three_planes`] accepts.
///
/// Two ways in, both here: [`canonical_triple`] for a *set* of planes known to pass through a
/// point (the rule picks), and [`Canon3::three`] for a *construction* that produces exactly three
/// — a line pinned by a plane, a solid's corner of three faces — where there is nothing to pick.
/// What the type cannot say is that a caller passed **every** plane it knew: three of four is the
/// defect in a new coat, and the operand-vertex audit (`operand_vertex_audit`) is what measures
/// that, corpus-wide. What it does say is that no site spells the choice again.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) struct Canon3([usize; 3]);

impl Canon3 {
    /// Exactly three plane classes through the point, **by construction** — sorted here, so the
    /// order given does not matter. Not for a set the caller cut down to three: that is
    /// [`canonical_triple`]'s question.
    pub(crate) fn three(mut t: [usize; 3]) -> Canon3 {
        t.sort_unstable();
        Canon3(t)
    }
    /// The three classes, ascending.
    pub(crate) fn planes(self) -> [usize; 3] {
        self.0
    }
}

/// **The one rule that names a point from the planes through it.**
///
/// `s` is every plane class known to pass through one point, sorted and deduplicated. The name is
/// the lexicographically first triple of `s` that is **independent** — three planes sharing a line
/// name no point — and `None` when `s` holds fewer than three classes or no three of them are
/// independent.
///
/// Three classes are asked too. A set is what a producer *knows* passes through a point, not a
/// construction of one: a pierce corner on a further class gives `{p0, p1, wc}`, and when `wc`
/// holds the line `p0 ∩ p1` those three are a pencil — no name of a point, and no plane of it pins
/// the point on a line the pencil holds. A construction that produces exactly three — a line pinned
/// by a plane — is [`Canon3::three`]'s. Four or more is a concurrency, and the choice among the
/// candidates is what has to be **one rule**: the alias table's representative (`arrangement::Aliases`) is the minimum of its
/// union-find, i.e. this very triple, so a vertex an operand names here and a point the
/// arrangement discovers fold onto the same name.
///
/// **Why one function.** The rule has many users — the arrangement's run-vertex discovery, its
/// alias representative, the result vertex's definition, a line's wall family, an edge's end
/// triples. Spelled once per user, with the operand's own vertices keeping a rule of their own (a
/// triple per face loop), a concurrency arrives under four names, one of them dependent, and the
/// judge reads the dependent one as lying on every class.
///
/// **Completeness** — why an operand's set plus the arrangement's `{wc} ∪ t` records make one
/// component: with `|F| = 4` planes through a point every record *is* `F`, so the union-find has
/// one component whose minimum is this triple. Five or more is not in that test's fixtures
/// (`concurrent_vertices_are_four_planes_and_the_trace_sees_all_of_them`) and is the recorded
/// stop condition; a class cutting a ruling four classes hold meets it in a point of five, and the
/// seed records that whole set (`Aliases::record_shared_ruling`).
pub(crate) fn canonical_triple<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    s: &[usize],
) -> Option<Canon3> {
    debug_assert!(
        s.windows(2).all(|w| w[0] < w[1]),
        "sorted, deduplicated: {s:?}"
    );
    match *s {
        [] | [_] | [_, _] => None,
        [a, b, c] => (jd.plane_pair_dir_sign(a, b, c) != 0).then(|| Canon3::three([a, b, c])),
        _ => {
            for i in 0..s.len() {
                for j in (i + 1)..s.len() {
                    for k in (j + 1)..s.len() {
                        if jd.plane_pair_dir_sign(s[i], s[j], s[k]) != 0 {
                            return Some(Canon3::three([s[i], s[j], s[k]]));
                        }
                    }
                }
            }
            None
        }
    }
}

/// **What pins a named point on the line `a ∩ b`** — the one rule, read from the name.
///
/// A three-plane name is pinned by whichever of its planes cuts the line ([`pin_on_line`]). A
/// pierce name is pinned by whichever of its pair's planes cuts the line — a ruling's end on a cap,
/// a corner the line passes through — and by its cylinder ([`EndPin::Cylinder`] — the quadric's
/// root along the line) where neither does: then both hold the line, the pair *is* the line's or
/// another pair of the classes holding it (a pencil), and the name's own pair solves the point on
/// it. A point on two or more cylinders is pinned by one of them where the line has a pierce name of
/// it ([`pair_point_on_line`]); where the line is a ruling of each, by a class of its row that cuts
/// the line. A pierce name always has a pin; `None` is a name none of whose planes cuts the line, or a
/// shared point the line has no name of: neither is a point on it.
///
/// Why it exists: a segment's endpoint travels as a (name, pin) pair, and the alias table can
/// fold the name onto a representative of another **variant** — a tangent corner's `Pierce` onto
/// the `ThreePlane` of its planes with the class through it. The pin is a fact about the
/// representative, so it is derived again from it, here, rather than carried across the fold.
pub(crate) fn pin_for<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    a: usize,
    b: usize,
    name: NodeId,
) -> Option<EndPin> {
    match name.kind() {
        NodeKind::ThreePlane(t) => pin_on_line(jd, a, b, &t).map(EndPin::Class),
        NodeKind::Pierce { planes, .. } => {
            Some(pin_on_line(jd, a, b, &planes).map_or(EndPin::Cylinder, EndPin::Class))
        }
        NodeKind::PairPoint(p) => match line_name(jd, p, a, b)?.pierce {
            Some(_) => Some(EndPin::Cylinder),
            None => pin_on_line(jd, a, b, &jd.pair_point(p)?.planes).map(EndPin::Class),
        },
    }
}

/// What the line `a ∩ b` calls row `point` of the shared points; `None` where the two classes have not
/// both something there.
fn line_name<'a, N: WorldNum>(
    jd: &Judge<'a, WorkingPlane<N>>,
    point: usize,
    a: usize,
    b: usize,
) -> Option<&'a crate::planes::PairLineName> {
    (jd.planes[a].pair_lines.iter()).find(|t| t.other == b && t.point == point)
}

/// **The pierce name the line `a ∩ b` gives the shared point `n`** — read off what class `a` states of
/// its lines ([`WorkingPlane::pair_lines`]). `None` where it has none, and for a name of another kind.
pub(crate) fn pair_point_on_line<N: WorldNum>(
    jd: &Judge<'_, WorkingPlane<N>>,
    n: NodeId,
    a: usize,
    b: usize,
) -> Option<NodeId> {
    let NodeKind::PairPoint(point) = n.kind() else {
        return None;
    };
    let (cyl, root) = line_name(jd, point, a, b)?.pierce?;
    Some(NodeId::pierce(a.min(b), a.max(b), cyl, root))
}

/// The nodes an edge on the piece `name` runs between, `forward` the way the lower reading runs it;
/// `crossings` are those of either of its two cylinders. `None` for a closed piece nothing cuts.
pub(crate) fn piece_nodes<N: WorldNum>(
    crossings: &[crate::planes::LateralCrossing<N>],
    name: crate::planes::PieceName,
    forward: bool,
) -> Option<[NodeId; 2]> {
    let [a, b] = name.ends()?;
    let [a, b] = if forward { [a, b] } else { [b, a] };
    let x = (crossings.iter()).find(|x| name.cyls().contains(&x.other))?;
    Some([a, b].map(|r| NodeId::pair_point(x.points[r])))
}
