//! **Component-wise arithmetic of `Rat` arrays has one home** — `nacre_exact`'s `vec_add_rat`,
//! `vec_sub_rat`, `vec_scale_rat` and `vec_neg_rat` — and product code calls it rather than
//! spelling the components out again.
//!
//! The scan reads the places where one element's value is written, and catches a value that
//! starts directly with a checked `add`, `sub` or `mul` on that same element:
//!
//! - an array literal's element `i` — `[a[0].checked_sub(b[0])?, …]` — counted when an element
//!   beside it is caught too, as one changed element among copied ones (`[n₀, n₁, n₂, d − t]`) is
//!   no component-wise operation;
//! - `Z[k] = …` inside a `for` loop that binds `k` — `for k in 0..`, or the counter of an
//!   `.enumerate()` walk; a loop that closed before the assignment is not one it is inside;
//! - `*x = …` inside a walk that binds `x` mutably — `iter_mut()` or `&mut` (`for x in` or
//!   `for (k, x) in … .enumerate()`);
//! - the body of an element closure — `from_fn(|k| …)`, `.map(|x| …)`, `|i: usize| …` — with a
//!   pattern (`|&x|`) or a return type too.
//!
//! The element is `X[i]` (the position's own index, `X` a name or field path) or the walk's or
//! closure's own `x`. The value is caught when it is `E.checked_op(…)` or `S.checked_op(E…)` — the
//! scalar on the left, as `zero.checked_sub(v[k])` and `mm.checked_mul(e[k])` are — where `E…` may
//! itself go on into one of the three (`s.checked_mul(a[k].checked_sub(b[k])?)`).
//!
//! Being textual it can be talked around: a named closure handed to `.map(neg)`, an element bound
//! to a local first, the second element of a `zip`. It reads no types: a `QuadVal` or integer
//! array spelled the same way is caught too, and its file goes on [`ALLOWED`] with the reason. It
//! is a tripwire on the ordinary way to write a copy, not a proof — so
//! [`the_scan_reads_what_it_should`] pins the rule against literal lines.

use std::collections::BTreeMap;

/// The files allowed to spell components out, with how many places and why.
const ALLOWED: &[(&str, usize, &str)] = &[(
    "nacre-exact/src/orient.rs",
    4,
    "the home: the four functions every other place calls",
)];

/// The checked operations a component-wise copy spells.
const OPS: [&str; 3] = [".checked_add(", ".checked_sub(", ".checked_mul("];

/// A file's code as one string: comments and string contents dropped ([`crate::lex::split_line`]),
/// whitespace runs to one space, and no space beside `.` or inside a bracket, or before `,` `?` —
/// so a value rustfmt broke over lines reads as it would on one.
fn code_of(text: &str) -> String {
    let mut joined = String::new();
    for line in text.lines() {
        joined.push_str(&crate::lex::split_line(line).0);
        joined.push(' ');
    }
    let chars: Vec<char> = joined.chars().collect();
    let mut out: Vec<char> = Vec::new();
    let mut k = 0;
    while k < chars.len() {
        if chars[k].is_whitespace() {
            while k < chars.len() && chars[k].is_whitespace() {
                k += 1;
            }
            let before = out.last().copied();
            let after = chars.get(k).copied();
            let drop = before.is_none_or(|c| matches!(c, '.' | '(' | '['))
                || after.is_none_or(|c| matches!(c, '.' | ')' | ']' | ',' | '?'));
            if !drop {
                out.push(' ');
            }
            continue;
        }
        out.push(chars[k]);
        k += 1;
    }
    out.into_iter().collect()
}

fn ident(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// The index of the bracket that opens the group closing at `close`.
fn opener(s: &[char], close: usize) -> Option<usize> {
    let mut depth = 0usize;
    for k in (0..=close).rev() {
        match s[k] {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => {
                depth -= 1;
                if depth == 0 {
                    return Some(k);
                }
            }
            _ => {}
        }
    }
    None
}

/// The index of the bracket that closes the group opening at `open`.
fn closer(s: &[char], open: usize) -> Option<usize> {
    let mut depth = 0usize;
    for (k, c) in s.iter().enumerate().skip(open) {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(k);
                }
            }
            _ => {}
        }
    }
    None
}

/// Where the receiver of the method call whose `.` is at `dot` starts: back over names, field and
/// path steps, bracket and call groups and `?`.
fn receiver_start(s: &[char], dot: usize) -> usize {
    let mut k = dot;
    loop {
        match k.checked_sub(1).map(|p| s[p]) {
            Some(')' | ']') => match opener(s, k - 1) {
                Some(o) => k = o,
                None => return k,
            },
            Some('?' | '.') => k -= 1,
            Some(':') if k >= 2 && s[k - 2] == ':' => k -= 2,
            Some(c) if ident(c) => {
                while k > 0 && ident(s[k - 1]) {
                    k -= 1;
                }
            }
            _ => return k,
        }
    }
}

/// The top-level comma-separated pieces of the group opening at `open`, as `(start, end)`.
fn pieces(s: &[char], open: usize) -> Vec<(usize, usize)> {
    let Some(close) = closer(s, open) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let (mut depth, mut from) = (0usize, open + 1);
    for (k, c) in s.iter().enumerate().take(close).skip(open + 1) {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                out.push((from, k));
                from = k + 1;
            }
            _ => {}
        }
    }
    out.push((from, close));
    out.retain(|(a, b)| s[*a..*b].iter().any(|c| !c.is_whitespace()));
    out
}

/// The innermost unclosed bracket before `at`.
fn enclosing(s: &[char], at: usize) -> Option<usize> {
    let mut depth = 0usize;
    for k in (0..at).rev() {
        match s[k] {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => {
                if depth == 0 {
                    return Some(k);
                }
                depth -= 1;
            }
            _ => {}
        }
    }
    None
}

/// What a value is the element of, as the spellings it may start with: `X[i]` for an index name or
/// number `i`, or the element's own name.
enum Element {
    Index(String),
    Name(String),
    Both(String, String),
}

/// A place that holds an element's value: what the element is, and for an array literal, which
/// literal (its `[`) and which element of it.
struct Place {
    element: Element,
    literal: Option<(usize, usize)>,
}

/// `t` ends with a name, returned.
fn trailing_name(t: &str) -> Option<&str> {
    let start = t.len() - t.chars().rev().take_while(|c| ident(*c)).count();
    let name = &t[start..];
    (!name.is_empty() && !name.starts_with(|c: char| c.is_ascii_digit())).then_some(name)
}

/// The headers of the `for` loops whose bodies hold char index `at`, innermost first, each from its
/// `for` up to its `{`. A loop that closed before `at` is not one of them. The header starts at the
/// last `for` of the statement before the `{` outside its bracket groups, so a label, an
/// attribute, a match arm's `=>` or a
/// closure's head in front of it is passed over (an `impl A for B` reads as `for B`, which binds
/// nothing).
fn enclosing_loops(s: &[char], at: usize) -> Vec<String> {
    let mut out = Vec::new();
    let mut k = at;
    while let Some(open) = enclosing(s, k) {
        k = open;
        if s[open] != '{' {
            continue;
        }
        // Back to where the statement before the `{` starts, over bracket groups.
        let (mut start, mut depth) = (open, 0usize);
        while start > 0 {
            match s[start - 1] {
                ')' | ']' => depth += 1,
                '(' | '[' if depth == 0 => break,
                '(' | '[' => depth -= 1,
                ';' | '{' | '}' if depth == 0 => break,
                _ => {}
            }
            start -= 1;
        }
        let statement: String = s[start..open].iter().collect();
        // The last `for` outside the statement's own bracket groups: one inside them belongs to a
        // closure or block of the header, not to the loop the `{` opens. The statement holds braces
        // only inside those groups (the walk back stops at one outside), so parentheses and
        // brackets are what is counted, as the walk back counts them.
        let (mut keyword, mut depth) = (None, 0usize);
        for (i, c) in statement.char_indices() {
            match c {
                '(' | '[' => depth += 1,
                ')' | ']' => depth = depth.saturating_sub(1),
                _ if depth == 0
                    && statement[i..].starts_with("for ")
                    && !statement[..i].chars().next_back().is_some_and(ident) =>
                {
                    keyword = Some(i);
                }
                _ => {}
            }
        }
        if let Some(i) = keyword {
            out.push(statement[i..].trim_end().to_string());
        }
    }
    out
}

/// Whether the loop `header` binds `k` to an index: `for k in 0..`, or the counter of an
/// `.enumerate()` walk.
fn binds_index(header: &str, k: &str) -> bool {
    header.starts_with(&format!("for {k} in 0.."))
        || (header.starts_with(&format!("for ({k},")) && header.contains(".enumerate()"))
}

/// What the loop `header` binds `x` to when it walks an array's elements mutably (`iter_mut()` or
/// `&mut`): the element itself, or, in a pair `(k, x)` (an `.enumerate()` walk), the element with
/// `k` read as its index — a pair is not asked whether it is one.
fn walks_element(header: &str, x: &str) -> Option<Element> {
    let (pattern, walked) = header.strip_prefix("for ")?.split_once(" in ")?;
    if !(walked.contains("iter_mut()") || walked.starts_with("&mut ")) {
        return None;
    }
    if pattern == x {
        return Some(Element::Name(x.to_string()));
    }
    let (k, rest) = pattern.strip_prefix('(')?.split_once(',')?;
    (rest.trim_start().strip_prefix(x)?.starts_with(')'))
        .then(|| Element::Both(k.trim().to_string(), x.to_string()))
}

/// What the value starting at char index `start` is the element of, if it is one of the four
/// places this scan reads.
fn element_at(s: &[char], start: usize) -> Option<Place> {
    let other = |element| Place {
        element,
        literal: None,
    };
    let mut p = start;
    while p > 0 && s[p - 1] == ' ' {
        p -= 1;
    }
    let before = p.checked_sub(1).map(|k| s[k])?;
    match before {
        // An array literal's element.
        '[' | ',' => {
            let open = enclosing(s, start)?;
            if s[open] != '[' {
                return None;
            }
            let mut q = open;
            while q > 0 && s[q - 1] == ' ' {
                q -= 1;
            }
            if q > 0 && (ident(s[q - 1]) || matches!(s[q - 1], ']' | ')' | '?')) {
                return None; // an index, not a literal
            }
            let parts = pieces(s, open);
            if parts.len() < 2 {
                return None;
            }
            let i = parts.iter().position(|(a, _)| {
                let mut a = *a;
                while s[a] == ' ' {
                    a += 1;
                }
                a == start
            })?;
            Some(Place {
                element: Element::Index(i.to_string()),
                literal: Some((open, i)),
            })
        }
        // `Z[k] = …` in `for k in 0..`, or `*x = …` in an `iter_mut()` walk.
        '=' => {
            let lhs: String = s[..p - 1].iter().collect();
            if lhs.ends_with(['=', '<', '>', '!', '+', '-', '*', '/']) {
                return None;
            }
            let lhs = lhs.trim_end();
            let loops = enclosing_loops(s, start);
            if let Some(stem) = lhs.strip_suffix(']') {
                let k = trailing_name(stem)?;
                let base = stem[..stem.len() - k.len()].strip_suffix('[')?;
                trailing_name(base)?;
                loops
                    .iter()
                    .any(|h| binds_index(h, k))
                    .then(|| other(Element::Index(k.to_string())))
            } else {
                let x = trailing_name(lhs)?;
                lhs[..lhs.len() - x.len()].strip_suffix('*')?;
                loops.iter().find_map(|h| walks_element(h, x)).map(other)
            }
        }
        // An element closure's body, with or without a block, with or without a return type.
        '|' | '{' => {
            let head_end = if before == '{' {
                let pipe = (0..p - 1).rev().find(|k| s[*k] == '|')?;
                let between: String = s[pipe + 1..p - 1].iter().collect();
                let between = between.trim();
                // A return type comes straight before the body, so it holds no brace: one that
                // does reaches back past a closure that already closed.
                let typed = between.starts_with("->") && !between.contains(['{', '}']);
                (between.is_empty() || typed).then_some(pipe)?
            } else {
                p - 1
            };
            let head_open = (0..head_end).rev().find(|k| s[*k] == '|')?;
            let head: String = s[head_open + 1..head_end].iter().collect();
            let lead: String = s[..head_open].iter().collect();
            let lead = lead.trim_end();
            let (name, typed) = match head.split_once(':') {
                Some((n, t)) => (n.trim(), t.trim() == "usize"),
                None => (head.trim(), false),
            };
            let name = name.strip_prefix('&').unwrap_or(name);
            if name.is_empty() || !name.chars().all(ident) {
                return None;
            }
            if typed || lead.ends_with("from_fn(") {
                Some(other(Element::Index(name.to_string())))
            } else if lead.ends_with(".map(") {
                Some(other(Element::Name(name.to_string())))
            } else {
                None
            }
        }
        _ => None,
    }
}

/// The length of the path `t` starts with — a name, then any `.name` (a field, not a method) and
/// `[name]` steps.
fn path_len(t: &str) -> usize {
    let name = |t: &str| t.chars().take_while(|c| ident(*c)).count();
    let mut k = name(t);
    if k == 0 {
        return 0;
    }
    loop {
        let rest = &t[k..];
        if let Some(r) = rest.strip_prefix('.') {
            let n = name(r);
            if n == 0 || r[n..].starts_with('(') {
                return k;
            }
            k += 1 + n;
        } else if let Some(r) = rest.strip_prefix('[') {
            let n = name(r);
            if n == 0 || !r[n..].starts_with(']') {
                return k;
            }
            k += n + 2;
        } else {
            return k;
        }
    }
}

/// The element `e` spelled at the start of `t`: the length of `X[i]` or of `x`/`*x`/`(*x)`.
fn element_len(t: &str, e: &Element) -> Option<usize> {
    let indexed = |i: &str| {
        let n = path_len(t);
        t[..n].ends_with(&format!("[{i}]")).then_some(n)
    };
    let named = |x: &str| {
        let lead = ["(*", "*", ""].into_iter().find(|p| t.starts_with(p))?;
        let rest = t[lead.len()..].strip_prefix(x)?;
        let close = usize::from(lead == "(*");
        if close == 1 && !rest.starts_with(')') {
            return None;
        }
        let n = lead.len() + x.len() + close;
        (!t[n..].starts_with(|c: char| ident(c) || c == '[')).then_some(n)
    };
    match e {
        Element::Index(i) => indexed(i),
        Element::Name(x) => named(x),
        Element::Both(i, x) => indexed(i).or_else(|| named(x)),
    }
}

/// Whether the receiver is the element itself, or the argument starts with it and ends there or
/// goes on into a checked operation on it.
fn on_element(receiver: &str, arg: &str, e: &Element) -> bool {
    element_len(receiver, e) == Some(receiver.len())
        || element_len(arg, e).is_some_and(|n| {
            arg[n..].starts_with([')', ',', '?', ' '])
                || OPS.iter().any(|op| arg[n..].starts_with(op))
        })
}

/// How many element values in `text` start with a checked operation on their own element.
fn copies_in(text: &str) -> usize {
    let code = code_of(text);
    let s: Vec<char> = code.chars().collect();
    let mut seen: BTreeMap<usize, Option<(usize, usize)>> = BTreeMap::new();
    for op in OPS {
        let mut from = 0;
        while let Some(at) = code[from..].find(op) {
            let byte = from + at;
            from = byte + op.len();
            let dot = code[..byte].chars().count();
            let start = receiver_start(&s, dot);
            if start == dot || seen.contains_key(&start) {
                continue;
            }
            let Some(place) = element_at(&s, start) else {
                continue;
            };
            let receiver: String = s[start..dot].iter().collect();
            if on_element(&receiver, &code[from..], &place.element) {
                seen.insert(start, place.literal);
            }
        }
    }
    // A literal's element counts beside another: one changed element among copied ones (a plane
    // `[n₀, n₁, n₂, d − t]`, a point `[x + r, y]`) is no component-wise operation.
    let literal: std::collections::BTreeSet<(usize, usize)> =
        seen.values().flatten().copied().collect();
    seen.values()
        .filter(|l| match l {
            None => true,
            Some((open, i)) => {
                literal.contains(&(*open, i + 1)) || (*i > 0 && literal.contains(&(*open, i - 1)))
            }
        })
        .count()
}

#[test]
fn component_wise_rat_arithmetic_calls_the_one_home() {
    let mut found: BTreeMap<String, usize> = BTreeMap::new();
    for (rel, path) in crate::comparators::product_sources() {
        let n = copies_in(&std::fs::read_to_string(&path).expect("read"));
        if n > 0 {
            found.insert(rel, n);
        }
    }
    let allowed: BTreeMap<String, usize> = ALLOWED
        .iter()
        .map(|(f, n, _)| (f.to_string(), *n))
        .collect();
    assert_eq!(
        found, allowed,
        "a `Rat` array's components are added, subtracted, scaled or negated one by one outside \
         the list -- call `nacre_exact::vec_add_rat`, `vec_sub_rat`, `vec_scale_rat` or \
         `vec_neg_rat`"
    );
}

/// **The rule is exercised on strings, not on the tree** — a scan that only ever sees a tree it
/// agrees with has not been shown to say anything.
#[test]
fn the_scan_reads_what_it_should() {
    let one = |t: &str| copies_in(t);
    // Array literals.
    assert_eq!(
        one("Some([a[0].checked_sub(b[0])?, a[1].checked_sub(b[1])?])"),
        2
    );
    assert_eq!(
        one("let e = [\n    g[0].checked_mul(inv)?,\n    g[1].checked_mul(inv)?,\n];"),
        2,
        "a literal rustfmt broke over lines"
    );
    assert_eq!(
        one("[zero.checked_sub(v[0])?, zero.checked_sub(v[1])?]"),
        2,
        "the scalar on the left"
    );
    assert_eq!(
        one("[ca.r0[0].checked_sub(qx)?, ca.r0[1].checked_sub(qy)?]"),
        2,
        "a field path"
    );
    assert_eq!(
        one("[self.base[0]\n    .checked_add(t)?, self.base[1]\n    .checked_add(u)?]"),
        2,
        "a value rustfmt broke before its call"
    );
    assert_eq!(
        one("canonical_plane_coeffs([n[0], n[1], n[2], coeffs[3].checked_sub(t)?])"),
        0,
        "one element changed among copied ones"
    );
    assert_eq!(
        one("let seam = [center[0].checked_add(radius)?, center[1]];"),
        0
    );
    assert_eq!(one("let x = a[0].checked_sub(b[0])?;"), 0, "no literal");
    assert_eq!(
        one("[a[0].checked_sub(b[0])?]"),
        0,
        "one element is no array of components"
    );
    assert_eq!(
        one("m[a[0].checked_sub(b[0])?, 1]"),
        0,
        "an index, not a literal"
    );
    assert_eq!(
        one("f(a[0].checked_sub(b[0])?, a[1].checked_sub(b[1])?)"),
        0,
        "a call's arguments"
    );
    assert_eq!(
        one("[a[1].checked_sub(b[1])?, a[0].checked_sub(b[0])?]"),
        0,
        "another element's"
    );
    // Loops.
    assert_eq!(
        one("for k in 0..3 {\n    p[k] = o[k].checked_add(t.checked_mul(m[k])?)?;\n}"),
        1
    );
    assert_eq!(
        one("for k in 0..3 {\n    e1[k] = mm.checked_mul(e[k])?.checked_sub(x)?;\n}"),
        1
    );
    assert_eq!(
        one(
            "for (k, out) in p.iter_mut().enumerate() {\n    *out = self.base[k].checked_add(t)?;\n}"
        ),
        1
    );
    assert_eq!(
        one("for x in neg.iter_mut() {\n    *x = zero.checked_sub(*x)?;\n}"),
        1
    );
    assert_eq!(
        one("for (i, x) in out.iter_mut().enumerate() {\n    *x = zero.checked_sub(v[i])?;\n}"),
        1
    );
    assert_eq!(
        one("m[i] = r.pivot[i].checked_add(u)?;"),
        0,
        "an assignment outside a loop over it"
    );
    assert_eq!(
        one(
            "for k in 0..3 {\n    for j in 0..2 {\n        f(j);\n    }\n    out[k] = a[k].checked_add(b[k])?;\n}"
        ),
        1,
        "a loop that closed before the assignment is not the one it is in"
    );
    assert_eq!(
        one(
            "for k in 0..3 {\n    for j in 0..2 {\n        out[k] = a[k].checked_add(b[k])?;\n    }\n}"
        ),
        1,
        "the index bound by an outer loop"
    );
    assert_eq!(
        one("for k in 0..3 {\n    if f(k) {\n        out[k] = a[k].checked_add(b[k])?;\n    }\n}"),
        1,
        "a block inside the loop"
    );
    assert_eq!(
        one("'axes: for k in 0..3 {\n    out[k] = a[k].checked_add(b[k])?;\n}"),
        1,
        "a labelled loop"
    );
    assert_eq!(
        one(
            "fn e() {\n    for k in 0..3 {\n        f(k);\n    }\n}\nfn l(k: usize) {\n    out[k] = a[k].checked_add(b[k])?;\n}"
        ),
        0,
        "a loop that closed in another function"
    );
    assert_eq!(
        one(
            "fn e() {\n    for x in xs.iter_mut() {\n        f(x);\n    }\n}\nfn l() {\n    *x = zero.checked_sub(*x)?;\n}"
        ),
        0,
        "a walk that closed in another function"
    );
    assert_eq!(
        one(
            "#[expect(clippy::needless_range_loop)]\nfor k in 0..3 {\n    out[k] = a[k].checked_add(b[k])?;\n}"
        ),
        1,
        "an attribute on the loop"
    );
    assert_eq!(
        one(
            "match f {\n    true => for k in 0..3 {\n        out[k] = a[k].checked_add(b[k])?;\n    },\n    false => {}\n}"
        ),
        1,
        "a loop that is a match arm"
    );
    assert_eq!(
        one(
            "for j in 0..2 {\n    xs.iter().for_each(|_| for k in 0..3 {\n        out[k] = a[k].checked_add(b[k])?;\n    });\n}"
        ),
        1,
        "a loop that is a closure's body"
    );
    assert_eq!(
        one("for (k, _) in a.iter().enumerate().rev() {\n    out[k] = a[k].checked_add(b[k])?;\n}"),
        1,
        "an enumerate walk with an adapter after it"
    );
    assert_eq!(
        one("for (k, _) in a.iter().enumerate() {\n    out[k] = a[k].checked_add(b[k])?;\n}"),
        1,
        "the counter of an enumerate walk"
    );
    assert_eq!(
        one("for x in &mut out {\n    *x = zero.checked_sub(*x)?;\n}"),
        1,
        "a walk over a `&mut` borrow"
    );
    assert_eq!(
        one("for x in out.iter() {\n    *x = zero.checked_sub(*x)?;\n}"),
        0,
        "a walk that does not write its elements"
    );
    assert_eq!(
        one("for k in 0..3 {\n    out[k] = s.checked_mul(a[k].checked_sub(b[k])?)?;\n}"),
        1,
        "the scalar on the left of a checked operation on the element"
    );
    assert_eq!(
        one("for k in 0..3 {\n    out[k] = zero.checked_sub(v[k].checked_div(d)?)?;\n}"),
        0,
        "a division is none of the three operations"
    );
    assert_eq!(
        one("for k in 0..3 {\n    if p[k] == q[k].checked_add(x)? {}\n}"),
        0,
        "a comparison"
    );
    // Closures.
    assert_eq!(
        one(
            "core::array::from_fn(|i| {\n    self.points[1][i]\n        .checked_sub(self.points[0][i])\n})"
        ),
        1
    );
    assert_eq!(
        one("let d = |i: usize| seam[i].checked_sub(center[i]).expect(\"x\");"),
        1
    );
    assert_eq!(one("world.map(|c| z.checked_sub(c).expect(\"narrow\"))"), 1);
    assert_eq!(one("v.map(|c| c.checked_mul(k))"), 1);
    assert_eq!(one("v.iter().map(|&c| c.checked_mul(k))"), 1, "a pattern");
    assert_eq!(
        one("v.map(|x| s.checked_mul(x.checked_sub(k)?))"),
        1,
        "the scalar on the left of a checked operation on the named element"
    );
    assert_eq!(
        one(
            "if check(|x| { for k in 0..3 { f(k); } x }) {\n    out[k] = a[k].checked_add(b[k])?;\n}"
        ),
        0,
        "a loop inside the statement's brackets is not the one the block opens"
    );
    assert_eq!(
        one(
            "for x in xs.iter_mut().filter(|y| { for j in 0..2 { f(j); } true }) {\n    *x = zero.checked_sub(*x)?;\n}"
        ),
        1,
        "the walk whose header holds a loop in a closure"
    );
    assert_eq!(
        one(
            "match x {\n    Some('{') => for k in 0..3 {\n        out[k] = a[k].checked_add(b[k])?;\n    },\n    _ => {}\n}"
        ),
        1,
        "a brace in a char literal before the loop"
    );
    assert_eq!(
        one(
            "fn a(v: [Rat; 3]) {\n    let _ = v.map(|c| -> Option<Rat> { Some(c) });\n}\nfn b(c: Rat, k: Rat) -> Option<Rat> {\n    c.checked_mul(k)\n}"
        ),
        0,
        "a closure that closed before is not the block's head"
    );
    assert_eq!(
        one("core::array::from_fn(|k| -> Option<Rat> { a[k].checked_add(b[k]) })"),
        1,
        "a closure with a return type"
    );
    assert_eq!(
        one("let u = [b[0].checked_sub(&a[0])?, b[1].checked_sub(&a[1])?];"),
        2,
        "types are not read: a `QuadVal` array spelled the same way is caught"
    );
    assert_eq!(
        one("xs.iter().filter(|c| c.checked_mul(k).is_some())"),
        0,
        "not an element closure"
    );
    // The lines that must not be read as copies.
    assert_eq!(
        one(
            "for i in 0..3 {\n    out[i] = Rat(neg_d.checked_mul(n[i])?.0.checked_div(&nn.0)?);\n}"
        ),
        0,
        "a value that is not a checked operation on its element"
    );
    assert_eq!(
        one(
            "for (i, o) in out.iter_mut().enumerate() {\n    *o = Rat(det3(with_col(i))?.0.checked_div(&d.0)?);\n}"
        ),
        0
    );
    assert_eq!(
        one(
            "let rhs = [\n    zero.checked_sub(p[0][3])?,\n    zero.checked_sub(p[1][3])?,\n    zero.checked_sub(p[2][3])?,\n];"
        ),
        0,
        "a column of a matrix, not the array's own element"
    );
    assert_eq!(
        one(
            "[\n    v[0].numer().checked_mul(l / v[0].denom())?,\n    v[1].numer().checked_mul(l / v[1].denom())?,\n]"
        ),
        0,
        "the element's numerator"
    );
    assert_eq!(
        one(
            "[\n    QuadVal::from_rat(p[0]).checked_add(&t.checked_mul_rat(d[0])?)?,\n    QuadVal::from_rat(p[1]).checked_add(&t.checked_mul_rat(d[1])?)?,\n]"
        ),
        0,
        "another kind of number"
    );
    assert_eq!(
        one(
            "for c in 0..3 {\n    x[c] = QuadVal::from_rat(foot[c].checked_sub(centre[c]).ok_or(width)?)\n        .checked_add(&v)?;\n}"
        ),
        0
    );
    assert_eq!(
        one(
            "for k in 0..3 {\n    let e = if k == a { nm } else { zero };\n    g[k] = e.checked_sub(m[a].checked_mul(n_p[k])?)?;\n}"
        ),
        0,
        "another element's index"
    );
    assert_eq!(
        one(
            "for (x, o) in out.iter_mut().zip(p) {\n    *o = match s {\n        Sign::Minus => o.checked_sub(x)?,\n    };\n}"
        ),
        0,
        "a value that is a match"
    );
    assert_eq!(
        one("// [a[0].checked_sub(b[0])?, a[1].checked_sub(b[1])?]"),
        0,
        "a comment"
    );
}
