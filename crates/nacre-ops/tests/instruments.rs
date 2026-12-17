//! Instruments that measure a population and pin what they find, and checks that read the repository
//! itself (sources, manifests) for a property no build can see. None of these reads process-global
//! state; the ones that do (`census`, `reject_census`, `wide_datum_cost`) keep their own binary, because
//! every boolean in the same process moves those counters.

// Fixtures build models through the cache write doors directly (see clippy.toml).
#![allow(clippy::disallowed_methods)]

#[path = "support/fixtures.rs"]
mod fixtures;

#[path = "instruments/comparators.rs"]
mod comparators;
#[path = "instruments/disallowed.rs"]
mod disallowed;
#[path = "instruments/doc_budget.rs"]
mod doc_budget;
#[path = "instruments/history_words.rs"]
mod history_words;
#[path = "instruments/lex.rs"]
mod lex;
#[path = "instruments/manifest.rs"]
mod manifest;
#[path = "instruments/markers.rs"]
mod markers;
#[path = "instruments/module_graph.rs"]
mod module_graph;
#[path = "instruments/plane_anchor.rs"]
mod plane_anchor;
#[path = "instruments/point_width.rs"]
mod point_width;
#[path = "instruments/reject_calls.rs"]
mod reject_calls;
#[path = "instruments/silencers.rs"]
mod silencers;
#[path = "instruments/vec_arith.rs"]
mod vec_arith;
#[path = "instruments/walk.rs"]
mod walk;
