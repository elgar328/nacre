//! **Answers remembered by their questions** — a bounded table a thread, for a pure question that
//! the modelling operations ask over and over.
//!
//! One boolean asks the sign of one statement, or where one line meets one cylinder, from many
//! places that share nothing but the numbers, and the next boolean asks them again. The question
//! is a value, so any of them may read the answer another one worked out.
//!
//! The solver is handed the question and can hold nothing else (a `fn`, not a closure): an input
//! left out of the question could not reach the answer. A question may carry what its other parts
//! determine and leave that out of its equality; the type that does says what determines it.
//!
//! **Bounded, by entries.** A table is two generations of at most [`GENERATION`] entries. When the
//! young one is full it becomes the old one and the old one is dropped; an old answer that is
//! asked for moves back. What is asked for all along is kept and what is not goes.

use std::cell::RefCell;
use std::collections::HashMap;
use std::hash::Hash;
use std::thread::LocalKey;

/// The most entries one generation holds.
const GENERATION: usize = 2048;

#[cfg(test)]
thread_local! {
    /// How many questions this thread has solved, of every table.
    static SOLVED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

pub(crate) struct Memo<K, V> {
    young: HashMap<K, V>,
    old: HashMap<K, V>,
}

impl<K, V> Default for Memo<K, V> {
    fn default() -> Self {
        Memo {
            young: HashMap::new(),
            old: HashMap::new(),
        }
    }
}

impl<K: Hash + Eq, V: Clone> Memo<K, V> {
    fn get(&mut self, question: &K) -> Option<V> {
        if let Some(v) = self.young.get(question) {
            return Some(v.clone());
        }
        let (question, v) = self.old.remove_entry(question)?;
        self.insert(question, v.clone());
        Some(v)
    }

    fn insert(&mut self, question: K, v: V) {
        if self.young.len() >= GENERATION {
            self.old = std::mem::take(&mut self.young);
        }
        self.young.insert(question, v);
    }
}

/// The answer to `question`: the one `table` holds, or else `solve`'s, which it then holds.
///
/// The table is not borrowed while `solve` runs, which may ask another question. Where the thread
/// has already dropped the table, the question is solved.
pub(crate) fn recall<K: Hash + Eq, V: Clone>(
    table: &'static LocalKey<RefCell<Memo<K, V>>>,
    question: K,
    solve: fn(&K) -> V,
) -> V {
    if let Ok(Some(v)) = table.try_with(|t| t.borrow_mut().get(&question)) {
        return v;
    }
    #[cfg(test)]
    SOLVED.set(SOLVED.get() + 1);
    let v = solve(&question);
    let _ = table.try_with(|t| t.borrow_mut().insert(question, v.clone()));
    v
}

#[cfg(test)]
#[path = "tests/memo.rs"]
mod tests;
