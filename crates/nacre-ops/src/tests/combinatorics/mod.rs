//! Unit tests of the combinatorics vocabulary, by topic: how a point is named (`naming`), the class
//! chart and a polygon read in its plane (`charts`), where a named point stands — directions, arc
//! spans, intervals, boxes and heights on a generator (`points`), sorting under a comparison that
//! can fail and the order round a ruling (`order`), and a point read against a ring, a disk or a
//! face (`rings`).

use super::*;

mod charts;
mod naming;
mod order;
mod pair_corners;
mod points;
mod rings;
