//! **What is stated once is held once** — on one thread, a statement that is still in use somewhere
//! is one node, however many places state it.
//!
//! The faces of one body are read from one turn, and each edge, vertex and crossing states its
//! numbers from them over again. Asked of two copies, «is it the same statement?» walks both; asked
//! of one node it compares an address, and what is stated again is not held again.
//!
//! **The table keeps nothing alive.** It holds weak references, so a statement nobody uses is gone at
//! once, whatever it was made of, and its place in the table stays behind until the next sweep. A
//! strong reference would hold a statement's parts for as long as the statement is in the table, and
//! a sweep would free one layer of it.
//!
//! **Found by digest, told by statement.** Two statements can have one digest, and then the later one
//! takes the place: the earlier is stated apart the next time, which costs a walk and changes no
//! answer. An operand another thread stated is another node and the same statement, so operands are
//! compared as statements, not by address alone: what is stated over another thread's operand and was
//! stated here already costs a walk of the operand, each time.

use super::{Held, Node, NumDef};
use std::cell::RefCell;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Arc, Weak};

/// The places the table has before it is swept the first time, and the fewest it is swept at.
pub(super) const FEWEST: usize = 1 << 15;

/// A digest is a hash already.
#[derive(Default)]
struct Digest(u64);

impl Hasher for Digest {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("a digest is one word");
    }
    fn write_u64(&mut self, digest: u64) {
        // The low bits of a product hold less of its factors than the high ones.
        self.0 = digest ^ (digest >> 32);
    }
}

struct Nodes {
    at: HashMap<u64, Weak<Held>, BuildHasherDefault<Digest>>,
    /// The number of places at which the dead ones are swept out.
    full: usize,
}

thread_local! {
    static NODES: RefCell<Nodes> = RefCell::new(Nodes { at: HashMap::default(), full: FEWEST });
}

/// The node of `held`'s statement: the one this thread has, or `held`, which is from now on it.
pub(super) fn one_node(held: Held) -> NumDef {
    let mut held = Some(held);
    let mut find = |nodes: &mut Nodes| {
        let new = held.take().expect("asked once");
        let old = nodes.at.get(&new.digest).and_then(Weak::upgrade);
        if let Some(old) = old
            && old
                .node
                .same_operation(&new.node, &mut NumDef::same_statement)
        {
            return NumDef(old);
        }
        if nodes.at.len() >= nodes.full {
            nodes.at.retain(|_, node| node.strong_count() > 0);
            nodes.full = (2 * nodes.at.len()).max(FEWEST);
            // A sweep walks the room there is, not the places in it.
            nodes.at.shrink_to(nodes.full);
        }
        let new = Arc::new(new);
        nodes.at.insert(new.digest, Arc::downgrade(&new));
        NumDef(new)
    };
    match NODES.try_with(|nodes| find(&mut nodes.borrow_mut())) {
        Ok(one) => one,
        // The thread is ending and its table is gone.
        Err(_) => NumDef(Arc::new(held.expect("not asked"))),
    }
}

/// The places in this thread's table, those of dead nodes among them.
#[cfg(test)]
pub(super) fn places() -> usize {
    NODES.with_borrow(|nodes| nodes.at.len())
}

/// The room there is in this thread's table once it is emptied: a map does not count what its dead
/// leave as room.
#[cfg(test)]
pub(super) fn emptied() -> usize {
    NODES.with_borrow_mut(|nodes| {
        nodes.at.clear();
        nodes.at.capacity()
    })
}

/// Has this thread dropped its table?
#[cfg(test)]
pub(super) fn gone() -> bool {
    NODES.try_with(|_| ()).is_err()
}

impl Node {
    /// Is it the same operation, on operands that `same` says are the same? An interval beside a
    /// root is no part of the statement.
    pub(super) fn same_operation(
        &self,
        o: &Node,
        same: &mut impl FnMut(&NumDef, &NumDef) -> bool,
    ) -> bool {
        match (self, o) {
            (Node::Rat(x), Node::Rat(y)) => x == y,
            (Node::Cos(x), Node::Cos(y)) => x == y,
            (Node::Add(a0, a1), Node::Add(b0, b1))
            | (Node::Sub(a0, a1), Node::Sub(b0, b1))
            | (Node::Mul(a0, a1), Node::Mul(b0, b1))
            | (Node::Div(a0, a1), Node::Div(b0, b1)) => same(a0, b0) && same(a1, b1),
            (Node::Sqrt(a), Node::Sqrt(b)) => same(a, b),
            (
                Node::Root {
                    coeffs: ac,
                    index: ai,
                    ..
                },
                Node::Root {
                    coeffs: bc,
                    index: bi,
                    ..
                },
            ) => {
                ai == bi
                    && ac.len() == bc.len()
                    && ac.iter().zip(bc.iter()).all(|(x, y)| same(x, y))
            }
            _ => false,
        }
    }
}
