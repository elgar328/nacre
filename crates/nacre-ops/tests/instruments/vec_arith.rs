//! **Arithmetic of number arrays has one home** — `nacre_exact`'s `scalar`: the components in
//! `vec_add`, `vec_sub`, `vec_scale` and `vec_neg`, the dot product in `dot`, the plane through a
//! point in `plane_coeffs_at`, each with its `_rat` name over `Rat` — and product code calls it
//! rather than spelling it out again.
//!
//! For the components the scan ([`copies_in`]) reads the places where one element's value is
//! written, and catches a value that starts directly with a checked `add`, `sub` or `mul`, or a
//! `negated`, on that same element:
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
//! itself go on into one of them (`s.checked_mul(a[k].checked_sub(b[k])?)`). An argument is read past
//! its `&`: a kernel over any number passes one, a `Rat` is passed by value.
//!
//! For the dot product and the plane ([`dot_copies_in`]) it catches a product of elements
//! accumulated in a loop, a sum of products unrolled, and a `dot` negated or taken from zero.
//!
//! **A sign is asked of the sign functions** — `dot_sign`, `point_side`, `turn_sign`, `parallel`
//! and their `_rat` names, `orient2d_rat` — which answer at any width; a checked `dot` or `cross3`
//! compared with zero has no answer where its value leaves `i128`. [`sign_reads_in`] catches the
//! call compared on the spot and the call bound to a name that is only ever compared; a value
//! bound by `let mut` or `if let Some(…)`, unpacked from a tuple, matched on, or carried through
//! a closure before it is compared talks it around.
//!
//! **A sign changes spelling in one place** — `Orient`'s `signum`, `from_positive`, negation and
//! `Ordering` conversions, `Rat::sign`, exact's `big_orient` (and `big_sign`, its integer) — and
//! product code calls it rather than writing `Positive => 1` again. [`spelling_changes_in`] catches
//! a match arm or an `if` chain that moves a sign from one spelling to another, and its file goes
//! on [`SPELLING_ALLOWED`] when the move is another job (a rank, a parity, an `f64`).
//!
//! Being textual it can be talked around: a named closure handed to `.map(neg)`, an element bound
//! to a local first, the second element of a `zip`; a dot accumulated by a `fold`, over a `zip` or
//! over a reversed range (`(0..3).rev()`), unrolled from the last index down, or summed from
//! products bound to names first; a dot bound to a name — or handed to a closure,
//! `.and_then(|d| zero.checked_sub(d))` — before it is taken from zero. It reads no types: a
//! `QuadVal` or integer array spelled the same way is caught too, and its file goes on [`ALLOWED`]
//! with the reason. It is a tripwire on the ordinary way to write a copy, not a proof — so
//! [`the_scan_reads_what_it_should`], [`the_dot_scan_reads_what_it_should`] and
//! [`the_spelling_scan_reads_what_it_should`] pin the rules against literal lines.

use std::collections::BTreeMap;

/// The files allowed to spell the arithmetic out, with how many places and why.
const ALLOWED: &[(&str, usize, &str)] = &[(
    "nacre-exact/src/scalar.rs",
    6,
    "the home: the four component functions, `dot` and `plane_coeffs_at`",
)];

/// The operations a component-wise copy spells.
const OPS: [&str; 4] = [
    ".checked_add(",
    ".checked_sub(",
    ".checked_mul(",
    ".negated(",
];

/// An argument past the `&` a kernel over any number passes it by.
fn past_ref(arg: &str) -> &str {
    arg.strip_prefix('&').unwrap_or(arg)
}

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
    let arg = past_ref(arg);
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

/// The indices the loops around char index `at` bind: `k` of `for k in 0..`, and the counter of an
/// `.enumerate()` walk's `(k, …)`.
fn loop_indices(s: &[char], at: usize) -> Vec<String> {
    enclosing_loops(s, at)
        .iter()
        .filter_map(|h| {
            let pattern = h.strip_prefix("for ")?.split_once(" in ")?.0;
            let k = match pattern.strip_prefix('(') {
                Some(pair) => pair.split(',').next()?.trim(),
                None => pattern.trim(),
            };
            binds_index(h, k).then(|| k.to_string())
        })
        .collect()
}

/// `t` is a whole path ending in a numeric index, `X[i]`: `X` and `i`.
fn indexed_by_number(t: &str) -> Option<(&str, usize)> {
    if path_len(t) != t.len() {
        return None;
    }
    let inner = t.strip_suffix(']')?;
    let open = inner.rfind('[')?;
    Some((&inner[..open], inner[open + 1..].parse().ok()?))
}

/// `t` past any leading `name::` steps.
fn past_path_prefix(t: &str) -> &str {
    let mut t = t;
    loop {
        let n = t.chars().take_while(|c| ident(*c)).count();
        match t[n..].strip_prefix("::") {
            Some(rest) if n > 0 => t = rest,
            _ => return t,
        }
    }
}

/// The value `arg` starts with is a product on element `X[k]`: `X[k].checked_mul(…)`, or
/// `S.checked_mul(X[k]…)` with the scalar on the left.
fn product_on_index(arg: &str, k: &str) -> bool {
    let arg = past_ref(arg);
    let e = Element::Index(k.to_string());
    if element_len(arg, &e).is_some_and(|n| arg[n..].starts_with(".checked_mul(")) {
        return true;
    }
    let n = path_len(arg);
    n > 0
        && arg[n..]
            .strip_prefix(".checked_mul(")
            .is_some_and(|rest| element_len(past_ref(rest), &e).is_some())
}

/// The term `X[i].checked_mul(Y[i])` at the start of `t`: its two bases, `i`, and its length.
fn index_product(t: &str) -> Option<([&str; 2], usize, usize)> {
    let n = path_len(t);
    let (x, i) = indexed_by_number(&t[..n])?;
    let arg = t[n..].strip_prefix(".checked_mul(")?;
    let rest = past_ref(arg);
    let m = path_len(rest);
    let (y, j) = indexed_by_number(&rest[..m])?;
    let close = t.len() - rest.len() + m;
    (i == j && rest[m..].starts_with(')')).then_some(([x, y], i, close + 1))
}

/// What follows a term when it goes on into a sum: `?.checked_add(` or
/// `.and_then(|v| v.checked_add(`, for any name `v` — the rest after it.
fn into_a_sum(t: &str) -> Option<&str> {
    if let Some(rest) = t.strip_prefix("?.checked_add(") {
        return Some(past_ref(rest));
    }
    let rest = t.strip_prefix(".and_then(|")?;
    let (v, rest) = rest.split_once('|')?;
    let rest = rest.trim_start().strip_prefix(v.trim())?;
    rest.strip_prefix(".checked_add(").map(past_ref)
}

/// The checked dot products and crosses, by the name a call spells — over any number, and over
/// `Rat`.
const DOTS: [&str; 2] = ["dot(", "dot_rat("];
const CROSSES: [&str; 2] = ["cross3(", "cross3_rat("];

/// The byte after each call's opening bracket, for the calls of `names` in `code`: not a longer
/// name's tail, a definition, a method (`a.dot(b)`) or a type's own function (`NumDef::dot(a, b)`)
/// — those are other functions.
fn calls_of(code: &str, names: &[&str]) -> Vec<usize> {
    let mut out: Vec<usize> = names
        .iter()
        .flat_map(|name| code.match_indices(name).map(|(at, n)| (at, at + n.len())))
        .filter(|(at, _)| {
            let before = &code[..*at];
            let of_a_type = before.strip_suffix("::").is_some_and(|b| {
                trailing_name(b).is_some_and(|t| t.starts_with(|c: char| c.is_ascii_uppercase()))
            });
            !before.ends_with(|c: char| ident(c) || c == '.')
                && !before.ends_with("fn ")
                && !of_a_type
        })
        .map(|(_, open)| open)
        .collect();
    out.sort_unstable();
    out
}

/// How many dot products `text` spells out instead of calling `nacre_exact`'s `dot`, and how
/// many planes through a point it spells as `0 − dot(n, p)` instead of calling its
/// `plane_coeffs_at` (each also by its `_rat` name):
///
/// - an **accumulation** — `x = x.checked_add(V)` or `checked_sub`, in a loop that binds `k`, where
///   `V` is a product on element `X[k]` ([`product_on_index`]);
/// - an **unrolled sum** — `X[i].checked_mul(Y[i])` going on into a sum ([`into_a_sum`]) whose
///   argument starts with the next index's product of the same two arrays, in either order —
///   counted once per chain, at its first term;
/// - **zero minus a dot** — `.checked_sub(` on `Rat::from_int(0)`, `N::int(0)` or a name `zero`, its
///   argument a call of `dot` or `dot_rat` (path prefixes read past); or such a call `.negated()`.
fn dot_copies_in(text: &str) -> usize {
    let code = code_of(text);
    let s: Vec<char> = code.chars().collect();
    let byte_of = |c: usize| code.char_indices().nth(c).map_or(code.len(), |(b, _)| b);
    let mut count = 0;
    // Accumulations and zero minus a dot: both read a `checked_add`/`checked_sub` call.
    for op in [".checked_add(", ".checked_sub("] {
        let mut from = 0;
        while let Some(at) = code[from..].find(op) {
            let byte = from + at;
            from = byte + op.len();
            let dot = code[..byte].chars().count();
            let start = receiver_start(&s, dot);
            let receiver: String = s[start..dot].iter().collect();
            let arg = &code[from..];
            if op == ".checked_sub("
                && (receiver == "zero" || receiver.ends_with("int(0)"))
                && DOTS
                    .iter()
                    .any(|d| past_path_prefix(past_ref(arg)).starts_with(d))
            {
                count += 1;
                continue;
            }
            if receiver.is_empty() || !receiver.chars().all(ident) {
                continue;
            }
            let lhs = code[..byte_of(start)].trim_end();
            let Some(lhs) = lhs.strip_suffix('=') else {
                continue;
            };
            if lhs.ends_with(['=', '<', '>', '!', '+', '-', '*', '/']) {
                continue;
            }
            let lhs = lhs.trim_end();
            let accumulates = trailing_name(lhs) == Some(receiver.as_str())
                && !lhs[..lhs.len() - receiver.len()].ends_with(['.', ':']);
            if accumulates
                && loop_indices(&s, start)
                    .iter()
                    .any(|k| product_on_index(arg, k))
            {
                count += 1;
            }
        }
    }
    count += calls_of(&code, &DOTS)
        .into_iter()
        .filter(|open| {
            closer(&s, code[..*open].chars().count() - 1).is_some_and(|c| {
                let rest: String = s[c + 1..].iter().collect();
                rest.strip_prefix('?')
                    .unwrap_or(&rest)
                    .starts_with(".negated(")
            })
        })
        .count();
    // Unrolled sums: a link from one index's product to the next; a chain counts at its first.
    let mut links: Vec<(usize, usize)> = Vec::new();
    let mut from = 0;
    while let Some(at) = code[from..].find(".checked_mul(") {
        let byte = from + at;
        from = byte + ".checked_mul(".len();
        let dot = code[..byte].chars().count();
        let first = byte_of(receiver_start(&s, dot));
        let Some((bases, i, len)) = index_product(&code[first..]) else {
            continue;
        };
        let Some(rest) = into_a_sum(&code[first + len..]) else {
            continue;
        };
        let next = code.len() - rest.len();
        let Some((next_bases, j, _)) = index_product(rest) else {
            continue;
        };
        let same = next_bases == bases || next_bases == [bases[1], bases[0]];
        if same && j == i + 1 {
            links.push((first, next));
        }
    }
    count
        + links
            .iter()
            .filter(|(first, _)| !links.iter().any(|(_, next)| next == first))
            .count()
}

/// `t` starts with a spelling of zero — `zero`, `Rat::from_int(0)` under any path, `[zero; 3]`,
/// or either inside `Some(…)` — and its length.
fn zero_at(t: &str) -> Option<usize> {
    if let Some(rest) = t.strip_prefix("Some(") {
        let n = zero_at(rest)?;
        return rest[n..].starts_with(')').then_some(n + "Some()".len());
    }
    let n = if t.starts_with("zero") {
        "zero".len()
    } else if t.starts_with("[zero; 3]") {
        "[zero; 3]".len()
    } else {
        // Path steps before `Rat::` — `nacre_exact::`, `crate::` — are read past one at a time.
        let mut rest = t;
        while !rest.starts_with("Rat::from_int(0)") {
            let n = rest.chars().take_while(|c| ident(*c)).count();
            rest = rest[n..].strip_prefix("::").filter(|_| n > 0)?;
        }
        t.len() - rest.len() + "Rat::from_int(0)".len()
    };
    (!t[n..].starts_with(|c: char| ident(c))).then_some(n)
}

/// The comparison operators, longest first so `<=` is not read as `<`.
const COMPARISONS: [&str; 6] = [" == ", " != ", " <= ", " >= ", " < ", " > "];

/// `t` starts with a comparison of the value just read against zero: ` == Z` (or `!=`, `<`, `>`,
/// `<=`, `>=`), `.cmp(&Z)`, `.sign()`, `.orient()`, `.is_nought()`, `.numer()` against `0` by any of
/// those, or a component walk `.iter().all/any(|x| *x == Z)` or `.iter().all/any(N::is_nought)`.
fn compared_with_zero(t: &str) -> bool {
    if [".sign()", ".orient()", ".is_nought()"]
        .iter()
        .any(|p| t.starts_with(p))
    {
        return true;
    }
    if [".iter().all(", ".iter().any("].iter().any(|walk| {
        t.strip_prefix(walk)
            .is_some_and(|f| past_path_prefix(f).starts_with("is_nought)"))
    }) {
        return true;
    }
    for op in COMPARISONS {
        if let Some(rest) = t.strip_prefix(op) {
            return zero_at(rest).is_some();
        }
    }
    if let Some(rest) = t.strip_prefix(".cmp(&") {
        return zero_at(rest).is_some_and(|n| rest[n..].starts_with(')'));
    }
    if let Some(rest) = t.strip_prefix(".numer()") {
        return COMPARISONS.iter().any(|op| {
            rest.strip_prefix(op)
                .and_then(|r| r.strip_prefix('0'))
                .is_some_and(|r| !r.starts_with(|c: char| ident(c)))
        });
    }
    for walk in [".iter().all(|", ".iter().any(|"] {
        if let Some(rest) = t.strip_prefix(walk)
            && let Some((x, body)) = rest.split_once('|')
        {
            let x = x.trim().trim_start_matches('&');
            let body = body.trim_start();
            let body = body.strip_prefix('*').unwrap_or(body);
            return body.strip_prefix(x).is_some_and(compared_with_zero);
        }
    }
    false
}

/// `pre` ends with zero compared against what follows: `Z == ` (or another of [`COMPARISONS`]),
/// `Z` one of the spellings [`zero_at`] reads.
fn zero_before(pre: &str) -> bool {
    COMPARISONS.iter().any(|op| {
        pre.strip_suffix(op).is_some_and(|z| {
            [
                "zero",
                "[zero; 3]",
                "Rat::from_int(0)",
                "Some(zero)",
                "Some(Rat::from_int(0))",
            ]
            .iter()
            .any(|w| {
                z.strip_suffix(w)
                    .is_some_and(|b| !b.ends_with(|c: char| ident(c)))
            })
        })
    })
}

/// `t` starts where the operand just read ends — a closing bracket, `;`, `,`, a block, `&&`, `||`,
/// `=>`, a line end, or the end of the text — so `zero == d` compares `d` itself, not `d * k`.
fn operand_ends(t: &str) -> bool {
    t.is_empty()
        || [")", "]", "}", ";", ",", "\n", " {", " &&", " ||", " =>"]
            .iter()
            .any(|e| t.starts_with(e))
}

/// Past the steps a checked value is carried through before it is read: `?`, `.ok_or(…)`,
/// `.ok_or_else(…)`, and the residual's `.checked_add(…)` or `.and_then(|v| v.checked_add(…))`. The rest of `s` from
/// char index `k`.
fn past_carriers(s: &[char], mut k: usize) -> usize {
    loop {
        let t: String = s[k..s.len().min(k + 48)].iter().collect();
        if t.starts_with('?') {
            k += 1;
            continue;
        }
        let step = [".ok_or(", ".ok_or_else(", ".and_then(", ".checked_add("]
            .into_iter()
            .find(|p| t.starts_with(p));
        let Some(step) = step else {
            return k;
        };
        let open = k + step.len() - 1;
        if step == ".and_then(" {
            let inner: String = s[open + 1..s.len().min(open + 64)].iter().collect();
            let summed = inner
                .strip_prefix('|')
                .and_then(|r| r.split_once('|'))
                .is_some_and(|(v, r)| {
                    r.trim_start()
                        .strip_prefix(v.trim())
                        .is_some_and(|r| r.starts_with(".checked_add("))
                });
            if !summed {
                return k;
            }
        }
        match closer(s, open) {
            Some(c) => k = c + 1,
            None => return k,
        }
    }
}

/// The closure `|d| body` (its text, without the call's brackets) does nothing but compare `d`
/// with zero.
fn closure_tests_zero(closure: &str) -> bool {
    let Some((head, body)) = closure.strip_prefix('|').and_then(|c| c.split_once('|')) else {
        return false;
    };
    let d = head.trim().trim_start_matches('&');
    let body = body.trim();
    let body = body
        .strip_prefix('{')
        .and_then(|b| b.strip_suffix('}'))
        .map_or(body, str::trim);
    !d.is_empty()
        && d.chars().all(ident)
        && !body.contains("&&")
        && !body.contains("||")
        && body.strip_prefix(d).is_some_and(compared_with_zero)
}

/// How many places in `text` compute a checked `dot` or `cross3` (or its `_rat`) only to compare it
/// with zero — a question the sign functions answer at any width. One read with nothing unwrapped,
/// `dot(…).orient()`, is not checked and not counted:
///
/// - **read on the spot** — the call, carried through `?`, `ok_or`, `ok_or_else` and the
///   residual's `.checked_add(…)` (or through `and_then`), then compared with zero
///   ([`compared_with_zero`]), or tested by `.is_some_and`/`.is_none_or` with a closure that
///   compares its argument with zero and does nothing else, or handed whole to `is_zero3(&…)`, or
///   with zero on the left ([`zero_before`]);
/// - **bound to a name** — `let d = …;` with the call carried the same way, where every later use
///   of `d` in its block is such a comparison (or `is_zero3(&d)`) and there is at least one.
fn sign_reads_in(text: &str) -> usize {
    let code = code_of(text);
    let s: Vec<char> = code.chars().collect();
    let mut count = 0;
    for names in [DOTS, CROSSES] {
        for from in calls_of(&code, &names) {
            let lead = code[..from - 1].trim_end_matches(|c: char| ident(c) || c == ':');
            let start = lead.chars().count();
            let open = code[..from].chars().count() - 1;
            let Some(close) = closer(&s, open) else {
                continue;
            };
            let end = past_carriers(&s, close + 1);
            let rest: String = s[end..].iter().collect();
            // A sign read with nothing unwrapped: no `Option` has one, so this dot always answers.
            if end == close + 1
                && [".orient()", ".is_nought()"]
                    .iter()
                    .any(|p| rest.starts_with(p))
            {
                continue;
            }
            let lead_text: String = s[..start].iter().collect();
            let on_the_spot = compared_with_zero(&rest)
                || (zero_before(&lead_text) && operand_ends(&rest))
                || (lead_text.ends_with("is_zero3(&") && rest.starts_with(')'))
                || [".is_some_and(", ".is_none_or("].iter().any(|p| {
                    rest.starts_with(p) && {
                        let open = end + p.len() - 1;
                        closer(&s, open).is_some_and(|c| {
                            closure_tests_zero(&s[open + 1..c].iter().collect::<String>())
                        })
                    }
                });
            if on_the_spot {
                count += 1;
                continue;
            }
            // Bound to a name: `let d = <call>;`.
            let Some(binding) = lead_text.trim_end().strip_suffix('=') else {
                continue;
            };
            let Some(d) = trailing_name(binding.trim_end()) else {
                continue;
            };
            if !binding.trim_end()[..binding.trim_end().len() - d.len()].ends_with("let ")
                || !rest.starts_with(';')
            {
                continue;
            }
            let block_end = enclosing(&s, start)
                .and_then(|o| closer(&s, o))
                .unwrap_or(s.len());
            let after: String = s[end..block_end].iter().collect();
            let mut uses = 0;
            let mut all = true;
            let mut k = 0;
            while let Some(at) = after[k..].find(d) {
                let b = k + at;
                k = b + d.len();
                let pre = &after[..b];
                if pre.ends_with(|c: char| ident(c) || c == '.')
                    || after[k..].starts_with(|c: char| ident(c))
                {
                    continue;
                }
                uses += 1;
                let zero_test = compared_with_zero(&after[k..])
                    || (pre.ends_with("is_zero3(&") && after[k..].starts_with(')'))
                    || (zero_before(pre) && operand_ends(&after[k..]));
                all &= zero_test;
            }
            if uses > 0 && all {
                count += 1;
            }
        }
    }
    count
}

/// The files allowed to move a sign between spellings by hand, with how many places and why.
const SPELLING_ALLOWED: &[(&str, usize, &str)] = &[
    (
        "nacre-exact/src/rat.rs",
        14,
        "the home: `Orient`'s `signum`, `from_positive`, negation and `Ordering` conversions, and \
         `Rat::sign`",
    ),
    (
        "nacre-exact/src/bigkernel.rs",
        3,
        "the home: `big_orient`, which `big_sign` reads",
    ),
    (
        "nacre-judge/src/kernel/frame3/det3.rs",
        1,
        "`chain_parity` turns a count's parity into `±1`, not a value's sign",
    ),
    (
        "nacre-ops/src/combinatorics/direction.rs",
        4,
        "a turn's three answers as priority tiers, and a tie broken by `before` — ranks, not signs",
    ),
    (
        "nacre-tess/src/polygon/monotone.rs",
        1,
        "a sort's comparator reads «comes before» as `Less` — an order, not a sign",
    ),
    (
        "nacre-predicates/src/lib.rs",
        1,
        "`sgn` of an `f64`, in the crate `nacre_exact` stands on, where `Orient` is not",
    ),
];

/// The types whose variants spell a sign.
const SIGN_TYPES: [&str; 3] = ["Orient", "Ordering", "Sign"];

/// The variants that spell a sign: `Orient`'s, `Ordering`'s and `num_bigint::Sign`'s.
const SIGN_VARIANTS: [&str; 9] = [
    "Positive", "Negative", "Zero", "Less", "Equal", "Greater", "Plus", "Minus", "NoSign",
];

/// The integer suffixes a sign literal may carry.
const INT_SUFFIXES: [&str; 12] = [
    "i8", "i16", "i32", "i64", "i128", "isize", "u8", "u16", "u32", "u64", "u128", "usize",
];

/// `t` names a sign variant: bare, or under a path whose last step is one of [`SIGN_TYPES`].
fn sign_variant(t: &str) -> bool {
    let t = t.trim();
    if !t.chars().all(|c| ident(c) || c == ':') {
        return false;
    }
    let (path, last) = match t.rsplit_once("::") {
        Some((p, l)) => (Some(p), l),
        None => (None, t),
    };
    SIGN_VARIANTS.contains(&last)
        && path.is_none_or(|p| SIGN_TYPES.contains(&p.rsplit("::").next().unwrap_or(p)))
}

/// `t` is `-1`, `0` or `1`, with an integer suffix or without.
fn sign_literal(t: &str) -> bool {
    let t = t.trim();
    let body = t.strip_prefix('-').unwrap_or(t);
    let Some(rest) = body.strip_prefix(['0', '1']) else {
        return false;
    };
    let suffix = rest.trim_start_matches('_');
    suffix.is_empty() || INT_SUFFIXES.contains(&suffix)
}

/// What `t` is once the carriers around it are taken off: `return` (with its `;`), a block holding
/// nothing but it, a reference `&`, parentheses, `Some(…)` and `Ok(…)`. A `pattern` is taken out of
/// any one-argument constructor too (`Decision::Sign(…)`); a value is taken out of a tuple's first
/// element instead, as a value's `End(0)` is an index and `(1, true)` still carries the sign.
fn peeled(t: &str, pattern: bool) -> String {
    let mut t = t.trim().to_string();
    loop {
        if let Some(r) = t.strip_prefix("return ") {
            t = r.trim().trim_end_matches(';').trim_end().to_string();
            continue;
        }
        if let Some(r) = t.strip_prefix('&') {
            t = r.trim().to_string();
            continue;
        }
        let s: Vec<char> = t.chars().collect();
        let Some(&last) = s.last() else {
            return t;
        };
        if !matches!(last, ')' | '}') {
            return t;
        }
        let Some(o) = opener(&s, s.len() - 1) else {
            return t;
        };
        let head: String = s[..o].iter().collect();
        let parts = pieces(&s, o);
        let inner = |(a, b): (usize, usize)| s[a..b].iter().collect::<String>();
        t = match last {
            '}' if o == 0 => inner((1, s.len() - 1)).trim().to_string(),
            ')' if head.is_empty() && (parts.len() == 1 || !pattern) && !parts.is_empty() => {
                inner(parts[0])
            }
            ')' if parts.len() == 1
                && (["Some", "Ok"].contains(&head.as_str())
                    || (pattern
                        && !head.is_empty()
                        && head.chars().all(|c| ident(c) || c == ':'))) =>
            {
                inner(parts[0])
            }
            _ => return t,
        };
    }
}

/// `t` cut at its first top-level ` if ` — a match arm's pattern without its guard.
fn without_guard(t: &str) -> &str {
    let mut depth = 0usize;
    for (b, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth = depth.saturating_sub(1),
            ' ' if depth == 0 && t[b..].starts_with(" if ") => return &t[..b],
            _ => {}
        }
    }
    t
}

/// `t` split at its top-level `|` — a pattern's alternatives.
fn alternatives(t: &str) -> Vec<String> {
    let (mut out, mut from, mut depth) = (Vec::new(), 0, 0usize);
    for (b, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth = depth.saturating_sub(1),
            '|' if depth == 0 => {
                out.push(t[from..b].to_string());
                from = b + 1;
            }
            _ => {}
        }
    }
    out.push(t[from..].to_string());
    out.into_iter()
        .map(|a| a.trim().to_string())
        .filter(|a| !a.is_empty())
        .collect()
}

/// The pattern of the match arm whose `=>` is at `arrow`: back to the `,` or bracket before it, or
/// to the block that closes the arm before it.
fn arm_pattern(s: &[char], arrow: usize) -> String {
    let mut k = arrow;
    while k > 0 {
        match s[k - 1] {
            ')' | ']' => match opener(s, k - 1) {
                Some(o) => k = o,
                None => break,
            },
            '}' => {
                let Some(o) = opener(s, k - 1) else {
                    break;
                };
                if s[..o].iter().collect::<String>().trim_end().ends_with("=>") {
                    break;
                }
                k = o;
            }
            ',' | ';' | '(' | '[' | '{' => break,
            _ => k -= 1,
        }
    }
    s[k..arrow].iter().collect()
}

/// The value of the match arm whose `=>` is at `arrow`: its block, or up to the `,` or bracket
/// that ends it.
fn arm_value(s: &[char], arrow: usize) -> String {
    let mut k = arrow + 2;
    while s.get(k).is_some_and(|c| c.is_whitespace()) {
        k += 1;
    }
    let from = k;
    if s.get(k) == Some(&'{') {
        return closer(s, k).map_or(String::new(), |c| s[k..=c].iter().collect());
    }
    while k < s.len() {
        match s[k] {
            '(' | '[' | '{' => match closer(s, k) {
                Some(c) => k = c + 1,
                None => break,
            },
            ',' | ')' | ']' | '}' => break,
            _ => k += 1,
        }
    }
    s[from..k].iter().collect()
}

/// The conditions and the bodies of the `if` chain whose `if` is at `at`, when it ends in a plain
/// `else`.
fn chain_parts(s: &[char], at: usize) -> Option<(Vec<String>, Vec<String>)> {
    let (mut conditions, mut bodies) = (Vec::new(), Vec::new());
    let mut k = at;
    loop {
        // `k` is at an `if`: its condition runs to the first `{` outside a bracket group.
        k += 2;
        let from = k;
        loop {
            match s.get(k)? {
                '{' => break,
                '(' | '[' => k = closer(s, k)? + 1,
                ';' | ')' | ']' | '}' => return None,
                '=' if s.get(k + 1) == Some(&'>') => return None,
                _ => k += 1,
            }
        }
        conditions.push(s[from..k].iter().collect());
        let close = closer(s, k)?;
        bodies.push(s[k + 1..close].iter().collect());
        let rest: String = s[close + 1..].iter().collect();
        let rest = rest.trim_start();
        let gap = s.len() - (close + 1) - rest.chars().count();
        let after_else = rest.strip_prefix("else ")?;
        let next = close + 1 + gap + "else ".len();
        if after_else.starts_with("if ") {
            k = next;
            continue;
        }
        if !after_else.starts_with('{') {
            return None;
        }
        let close = closer(s, next)?;
        bodies.push(s[next + 1..close].iter().collect());
        return Some((conditions, bodies));
    }
}

/// `t` is a zero: one [`zero_at`] reads, or the literal `0` (`0.0`, suffixed or not).
fn a_zero(t: &str) -> bool {
    let t = t.trim();
    zero_at(t) == Some(t.len()) || {
        let rest = t.strip_prefix('0').unwrap_or("x");
        let rest = rest
            .strip_prefix(".0")
            .unwrap_or(rest)
            .trim_start_matches('_');
        rest.is_empty() || INT_SUFFIXES.contains(&rest) || ["f32", "f64"].contains(&rest)
    }
}

/// The condition `t` compares a value with zero, on either side, by one of [`COMPARISONS`].
fn compares_with_zero(t: &str) -> bool {
    let t = t.trim();
    COMPARISONS.iter().any(|op| {
        t.split_once(op)
            .is_some_and(|(l, r)| !r.contains(op) && (a_zero(l) || a_zero(r)))
    })
}

/// The two values the condition `t` compares by one of [`COMPARISONS`], whichever side each is on.
fn compared_pair(t: &str) -> Option<[&str; 2]> {
    let (l, r) = COMPARISONS.iter().find_map(|op| t.split_once(op))?;
    let mut pair = [l.trim(), r.trim()];
    pair.sort_unstable();
    Some(pair)
}

/// How many places in `text` move a sign from one spelling to another by hand — the work of
/// `Orient`'s `signum`, `from_positive`, negation and `Ordering` conversions, `Rat::sign` and
/// `big_orient`:
///
/// - a **match arm** whose pattern is a sign variant ([`SIGN_VARIANTS`], under its type's path or
///   bare, inside a one-argument constructor such as `Some(…)`, or several joined by `|`) and whose
///   value, once [`peeled`] of `return`, a block, `Some(…)`/`Ok(…)` and a tuple's first element, is
///   a sign literal (`-1`, `0`, `1`, suffixed or not) or a sign variant; or whose pattern is sign
///   literals, or `true`/`false`, and whose value is a sign variant;
/// - an **`if` chain** ending in `else` whose bodies, peeled, are all sign variants, or are all
///   sign literals, one of them `-1`, where every condition compares a value with zero — a number's
///   sign by hand;
/// - a **three-way comparison with zero**, `x.cmp(&Z)` or `Z.cmp(x)` with `Z` a spelling
///   [`zero_at`] reads (not the integer `0`), whatever wraps it (`Orient::from`, `.into()`, a
///   `match`) — a `Rat`'s sign, which `Rat::sign` reads;
/// - a **difference of two comparisons of one pair as `i8`**, `i8::from(x > y) - i8::from(x < y)`
///   in any order — `Orient::from(x.cmp(&y)).signum()` by hand.
///
/// An arm or a chain is one place. A tuple pattern (`(Positive, Negative) => …`), a name under a
/// guard (`d if d > 0.0 => 1`), a comparison (`o == Positive`), `matches!`, a value that is a name
/// (`Negative => -up`) or a call (`Positive => of(1)`), `as i8`, and a `bool` turned into a literal
/// (`if pos { 1 } else { -1 }`, `true => 1`) are not read: a `bool` there is as often a direction
/// (`ccw`, `up`, `flip`) as a sign, and the text cannot tell which.
fn spelling_changes_in(text: &str) -> usize {
    let code = code_of(text);
    let s: Vec<char> = code.chars().collect();
    // What a prefix test at `k` reads — bounded, so a test at every character stays linear.
    let ahead = |k: usize| -> String { s[k..s.len().min(k + 120)].iter().collect() };
    let word_starts = |k: usize| k == 0 || !(ident(s[k - 1]) || matches!(s[k - 1], '.' | ':'));
    let mut count = 0;
    for k in 0..s.len().saturating_sub(1) {
        if s[k] == '.' && s[k..].starts_with(&['.', 'c', 'm', 'p', '(']) {
            let rest = ahead(k + ".cmp(".len());
            let rest = rest.strip_prefix('&').unwrap_or(&rest);
            if zero_at(rest).is_some_and(|n| rest[n..].starts_with(')')) {
                count += 1;
            }
        }
        if word_starts(k) && (ident(s[k]) || s[k] == '[') {
            let rest = ahead(k);
            if zero_at(&rest).is_some_and(|n| rest[n..].starts_with(".cmp(")) {
                count += 1;
            }
            if rest.starts_with("i8::from(")
                && let Some(c) = closer(&s, k + "i8::from".len())
                && ahead(c + 1).starts_with(" - i8::from(")
                && let Some(d) = closer(&s, c + " - i8::from(".len())
            {
                let inner = |a: usize, b: usize| s[a..b].iter().collect::<String>();
                let first = inner(k + "i8::from(".len(), c);
                let second = inner(c + " - i8::from(".len() + 1, d);
                let pair = compared_pair(&first);
                if pair.is_some() && pair == compared_pair(&second) {
                    count += 1;
                }
            }
        }
        if s[k] == '=' && s[k + 1] == '>' {
            let pattern = arm_pattern(&s, k);
            let alts: Vec<String> = alternatives(without_guard(pattern.trim()))
                .iter()
                .map(|a| peeled(a, true))
                .collect();
            if alts.is_empty() {
                continue;
            }
            let value = peeled(&arm_value(&s, k), false);
            let from_variant = alts.iter().all(|a| sign_variant(a))
                && (sign_literal(&value) || sign_variant(&value));
            let from_literal = alts.iter().all(|a| sign_literal(a)) && sign_variant(&value);
            let from_bool =
                alts.iter().all(|a| a == "true" || a == "false") && sign_variant(&value);
            if from_variant || from_literal || from_bool {
                count += 1;
            }
        }
        let starts_if = s[k..].starts_with(&['i', 'f', ' '])
            && (k == 0 || !ident(s[k - 1]))
            && !s[..k]
                .iter()
                .collect::<String>()
                .trim_end()
                .ends_with("else");
        if starts_if && let Some((conditions, bodies)) = chain_parts(&s, k) {
            let bodies: Vec<String> = bodies.iter().map(|b| peeled(b, false)).collect();
            if bodies.iter().all(|b| sign_variant(b))
                || (bodies.iter().all(|b| sign_literal(b))
                    && bodies.iter().any(|b| b.starts_with('-'))
                    && conditions.iter().all(|c| compares_with_zero(c)))
            {
                count += 1;
            }
        }
    }
    count
}

#[test]
fn rat_array_arithmetic_calls_its_one_home() {
    let mut found: BTreeMap<String, usize> = BTreeMap::new();
    for (rel, path) in crate::comparators::product_sources() {
        let text = std::fs::read_to_string(&path).expect("read");
        let n = copies_in(&text) + dot_copies_in(&text);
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
        "number array arithmetic is spelled out outside the list -- call \
         `nacre_exact`'s `vec_add`, `vec_sub`, `vec_scale` or `vec_neg` for components, `dot` for a \
         sum of products, `plane_coeffs_at` for `[n, -n.p]` (each has a `_rat` name)"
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
    // Over any number: an argument by reference, a negation by name.
    assert_eq!(
        one("[a[0].checked_sub(&b[0])?, a[1].checked_sub(&b[1])?]"),
        2
    );
    assert_eq!(
        one("[k.checked_mul(&v[0])?, k.checked_mul(&v[1])?]"),
        2,
        "the scalar on the left of a borrowed element"
    );
    assert_eq!(
        one("for (i, x) in out.iter_mut().enumerate() {\n    *x = v[i].negated()?;\n}"),
        1
    );
    assert_eq!(one("v.map(|c| c.negated())"), 1);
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

/// The dot product's rules on strings, as [`the_scan_reads_what_it_should`] is for the components'.
#[test]
fn the_dot_scan_reads_what_it_should() {
    let one = |t: &str| dot_copies_in(t);
    // Accumulations.
    assert_eq!(
        one("for k in 0..3 {\n    acc = acc.checked_add(c[k].checked_mul(p[k])?)?;\n}"),
        1
    );
    assert_eq!(
        one(
            "for (i, ni) in n.iter().enumerate() {\n    d = d.checked_sub(n[i].checked_mul(q[i])?)?;\n}"
        ),
        1,
        "subtracted, under an enumerate counter"
    );
    assert_eq!(
        one(
            "for (k, xk) in x.iter().enumerate() {\n    acc = acc.checked_add(xk.checked_mul(y[k])?)?;\n}"
        ),
        1,
        "the element on the right of the product"
    );
    assert_eq!(
        one(
            "for k in 0..3 {\n    v = v.checked_add(c[k].checked_mul(sr.at[k].checked_sub(o[k])?)?)?;\n}"
        ),
        1,
        "a difference inside the product"
    );
    assert_eq!(
        one(
            "for k in 0..3 {\n    d = d.checked_add(n[k].checked_mul(p[k])?)?;\n    let q = p[k].checked_add(t[k])?;\n    d = d.checked_sub(m[k].checked_mul(q)?)?;\n}"
        ),
        2,
        "two in one loop, one factor bound to a name"
    );
    assert_eq!(
        one("for k in 0..3 {\n    acc = acc.checked_add(c[k])?;\n}"),
        0,
        "a sum of elements"
    );
    assert_eq!(
        one("for k in 0..3 {\n    acc = acc.checked_add(&x[k].checked_mul_rat(mu[k])?)?;\n}"),
        0,
        "another kind of number"
    );
    assert_eq!(
        one("for k in 0..3 {\n    b = a.checked_add(c[k].checked_mul(p[k])?)?;\n}"),
        0,
        "no accumulation: another name is written"
    );
    assert_eq!(
        one("for k in 0..3 {\n    f(k);\n}\nacc = acc.checked_add(c[k].checked_mul(p[k])?)?;"),
        0,
        "a loop that closed before it"
    );
    // Over any number: arguments by reference.
    assert_eq!(
        one(
            "for (k, xk) in x.iter().enumerate() {\n    acc = acc.checked_add(&xk.checked_mul(&y[k])?)?;\n}"
        ),
        1
    );
    assert_eq!(
        one("a[0].checked_mul(&b[0])?.checked_add(&a[1].checked_mul(&b[1])?)"),
        1
    );
    assert_eq!(
        one("a[1].checked_mul(&b[2])?.checked_sub(&a[2].checked_mul(&b[1])?)"),
        0,
        "a cross product's crossed factors"
    );
    // Unrolled sums.
    assert_eq!(
        one("a[0].checked_mul(b[0])?.checked_add(a[1].checked_mul(b[1])?)"),
        1
    );
    assert_eq!(
        one(
            "x[0].checked_mul(y[0])?\n    .checked_add(x[1].checked_mul(y[1])?)?\n    .checked_add(x[2].checked_mul(y[2])?)"
        ),
        1,
        "three terms, counted once"
    );
    assert_eq!(
        one("a[0].checked_mul(b[0]).and_then(|x| x.checked_add(a[1].checked_mul(b[1])?))"),
        1,
        "through `and_then`"
    );
    assert_eq!(
        one("a[0].checked_mul(b[0])?.checked_add(b[1].checked_mul(a[1])?)"),
        1,
        "the factors in the other order"
    );
    assert_eq!(
        one("d[0].checked_mul(d[0])?.checked_add(d[1].checked_mul(d[1])?)"),
        1,
        "a squared length"
    );
    assert_eq!(
        one("a[1].checked_mul(b[2])?.checked_sub(a[2].checked_mul(b[1])?)"),
        0,
        "a cross product's crossed factors"
    );
    assert_eq!(
        one("a[0].checked_mul(b[1])?.checked_add(a[1].checked_mul(b[2])?)"),
        0,
        "a sum whose factors stand at different indices"
    );
    assert_eq!(
        one("a[0].checked_mul(b[0])?.checked_sub(a[1].checked_mul(b[1])?)"),
        0,
        "a difference of products"
    );
    assert_eq!(
        one("a[0].checked_mul(b[0])?.checked_add(c[1].checked_mul(d[1])?)"),
        0,
        "two terms of different arrays"
    );
    // A plane through a point.
    assert_eq!(
        one("let k = nacre_exact::Rat::from_int(0).checked_sub(nacre_exact::dot_sq(m, o)?)?;"),
        0,
        "another function"
    );
    assert_eq!(
        one("let k = nacre_exact::Rat::from_int(0).checked_sub(nacre_exact::dot_rat(m, o)?)?;"),
        1
    );
    assert_eq!(
        one("let d = Rat::from_int(0).checked_sub(crate::dot_rat(w, o)?)?;"),
        1
    );
    assert_eq!(
        one("[n[0], n[1], n[2], zero.checked_sub(dot_rat(&n, &p)?)?]"),
        1,
        "in the literal, from a zero bound to a name"
    );
    assert_eq!(one("Some([a, b, c, dot(n, p)?.negated()?])"), 1);
    assert_eq!(one("let d = N::int(0).checked_sub(&dot(n, p)?)?;"), 1);
    assert_eq!(
        one("let d = N::int(0).checked_sub(&crate::scalar::dot(n, p)?)?;"),
        1
    );
    assert_eq!(
        one("let s = u.dot(v).negated();"),
        0,
        "a method of another type"
    );
    assert_eq!(
        one("dot_rat(o1, o1)?.checked_sub(dot_rat(o2, o2)?)"),
        0,
        "a dot taken from another"
    );
    assert_eq!(
        one("c[3].checked_sub(dot_rat(&n, &t)?)"),
        0,
        "a dot taken from a constant term"
    );
    assert_eq!(
        one("// acc: a[0].checked_mul(b[0])?.checked_add(a[1].checked_mul(b[1])?)"),
        0,
        "a comment"
    );
}

#[test]
fn a_sign_is_asked_of_the_sign_functions() {
    let mut found: BTreeMap<String, usize> = BTreeMap::new();
    for (rel, path) in crate::comparators::product_sources() {
        let text = std::fs::read_to_string(&path).expect("read");
        let n = sign_reads_in(&text);
        if n > 0 {
            found.insert(rel, n);
        }
    }
    assert!(
        found.is_empty(),
        "a checked `dot` or `cross3` is compared with zero -- ask `nacre_exact`'s `dot_sign`, \
         `point_side`, `turn_sign`, `parallel` (each has a `_rat` name) or `orient2d_rat`, which \
         answer at any width: {found:?}"
    );
}

/// The sign rules on strings, as [`the_scan_reads_what_it_should`] is for the components'.
#[test]
fn the_sign_scan_reads_what_it_should() {
    let one = |t: &str| sign_reads_in(t);
    // Over any number.
    assert_eq!(one("if dot(&d, r)?.orient() == Orient::Positive {}"), 1);
    assert_eq!(one("if crate::scalar::dot(&d, r)?.is_nought() {}"), 1);
    assert_eq!(one("if cross3(u, v)?.iter().all(N::is_nought) {}"), 1);
    assert_eq!(one("if cross3(u, v)?.iter().all(Num::is_nought) {}"), 1);
    assert_eq!(
        one("fn f() { let c = cross3(u, v)?; if c.iter().all(N::is_nought) {} }"),
        1,
        "bound to a name"
    );
    assert_eq!(
        one("if NumDef::dot(&a, &b).sign() == Orient::Zero {}"),
        0,
        "a type's own dot, which is total"
    );
    assert_eq!(one("if u.dot(v).sign() < 0 {}"), 0, "a method");
    assert_eq!(
        one("if dot(&u, &v).orient() == Orient::Positive {}"),
        0,
        "a dot with no width, which is no `Option`"
    );
    assert_eq!(
        one("if my_dot(&d, r)?.is_nought() {}"),
        0,
        "a longer name's tail"
    );
    // Read on the spot.
    assert_eq!(
        one("if nacre_exact::dot_rat(&n1, &n2).ok_or_else(wide)? != zero {}"),
        1
    );
    assert_eq!(
        one("let convex = nacre_exact::dot_rat(&n1, &d2).ok_or_else(wide)? < zero;"),
        1
    );
    assert_eq!(one("if dot_rat(&d, r)? > Rat::from_int(0) {}"), 1);
    assert_eq!(
        one("dot_rat(&[c[0], c[1], c[2]], offset) == Some(Rat::from_int(0))"),
        1,
        "against `Some(0)`"
    );
    assert_eq!(
        one("nacre_exact::dot_rat(&[c[0], c[1], c[2]], &m).is_some_and(|d| d.numer() == 0)"),
        1,
        "a closure reading the numerator"
    );
    assert_eq!(
        one(
            "nacre_exact::dot_rat(&n, &p)\n    .and_then(|v| v.checked_add(c[3]))\n    .is_none_or(|v| v == nacre_exact::Rat::from_int(0))"
        ),
        1,
        "a residual through `and_then`"
    );
    assert_eq!(
        one("match dot_rat(&q3, &centre)?.checked_add(q[3])?.cmp(&zero) {}"),
        1,
        "a residual added on the spot, then `cmp`"
    );
    assert_eq!(
        one("nacre_exact::cross3_rat(&n, &t).ok_or_else(wide)? == [zero; 3]"),
        1,
        "a cross against the zero vector"
    );
    assert_eq!(one("if !is_zero3(&cross3_rat(m1, m2)?) {}"), 1);
    assert_eq!(
        one("nacre_exact::cross3_rat(&v, &d).is_some_and(|c| c.iter().all(|x| *x == zero))"),
        1,
        "a component walk in a closure"
    );
    assert_eq!(
        one(
            "let along = nacre_exact::cross3_rat(&d, &m)?\n    .iter()\n    .all(|v| *v == nacre_exact::Rat::from_int(0));"
        ),
        1,
        "a component walk on the spot"
    );
    assert_eq!(
        one("if nacre_exact::dot_rat(&a, &b)?.numer() > 0 {}"),
        1,
        "the numerator against zero"
    );
    assert_eq!(one("if zero == dot_rat(&a, &b)? {}"), 1, "zero on the left");
    assert_eq!(
        one(
            "let up = nacre_exact::Rat::from_int(0) < nacre_exact::dot_rat(&n, &m).ok_or_else(wide)?;"
        ),
        1,
        "zero on the left under a path"
    );
    // Bound to a name.
    assert_eq!(
        one("let d = dot_rat(&a, &b)?;\nif Rat::from_int(0) == d {}"),
        1,
        "zero on the left of a name"
    );
    assert_eq!(
        one("let nm = crate::dot_rat(n, m)?;\nlet tilt = match nm.cmp(&Rat::from_int(0)) {};"),
        1
    );
    assert_eq!(
        one(
            "let along = dot_rat(&run, &t).ok_or_else(wide)?;\nif along == zero {}\nlet k = if he.forward == (along > zero) { 1 } else { -1 };"
        ),
        1,
        "every use a comparison"
    );
    assert_eq!(
        one(
            "let v = dot_rat(&n_h, &q)\n    .and_then(|v| v.checked_add(h[3]))\n    .ok_or_else(width)?;\nmatch v.cmp(&zero) {}"
        ),
        1,
        "a residual bound to a name"
    );
    assert_eq!(
        one("let o = dot_rat(&a, &b)?.sign();"),
        1,
        "`Rat::sign` of the value"
    );
    assert_eq!(
        one("let d = dot_rat(&a, &b)?;\nlet o = d.sign();"),
        1,
        "`Rat::sign` of a name"
    );
    // Values that are used, and spellings that are not this question.
    assert_eq!(
        one("if zero == dot_rat(&a, &b)? * k {}"),
        0,
        "zero against a product of the value"
    );
    assert_eq!(
        one("if dot_rat(&a, &b)?.numer() > 1 {}"),
        0,
        "the numerator against one"
    );
    assert_eq!(
        one("let d = dot_rat(&a, &b)?;\nif nonzero == d {}"),
        0,
        "a name that ends in zero"
    );
    assert_eq!(
        one(
            "let dw = dot_rat(&d, &w).ok_or(width)?;\nif dw == zero {\n    return None;\n}\nlet k = Rat::new(dw.denom(), dw.numer())?;"
        ),
        0,
        "asked whether it is zero, then used"
    );
    assert_eq!(
        one(
            "let ne = nacre_exact::dot_rat(&n, e1)?;\nif ne.numer() == 0 {}\nlet t = ne.checked_mul(x)?;"
        ),
        0
    );
    assert_eq!(
        one("let l = cross3_rat(&n1, &n2)?;\nif is_zero3(&l) {}\nlet det = dot_rat(&l, &l)?;"),
        0
    );
    assert_eq!(
        one(
            "let s = nacre_exact::dot_rat(&run, &w).ok_or_else(wide)?;\nlet o = if s > zero { (p0, s) } else { (p1, zero) };"
        ),
        0
    );
    assert_eq!(
        one("(nacre_exact::dot_rat(&x, &x)? == one"),
        0,
        "against one"
    );
    assert_eq!(
        one(
            "match nacre_exact::cross3_rat(&e, m) {\n    Some(w) if nonzero(&w) => {}\n    _ => {}\n}"
        ),
        0
    );
    assert_eq!(
        one("nacre_exact::dot_rat(&n, e).is_none_or(|v| v == zero && f(v))"),
        0,
        "a closure that asks more than the sign"
    );
    assert_eq!(
        one(
            "match cross3_rat(a, b) {\n    Some(c) => c.iter().all(|v| v.numer() == 0),\n    None => f(a, b),\n}"
        ),
        0,
        "the home's own checked road"
    );
    assert_eq!(
        one(
            "let (Some(dot), Some(c)) = (dot_rat(&a, &b), x) else {\n    return;\n};\nif dot == zero {}"
        ),
        0,
        "a value unpacked from a tuple is talked around"
    );
    assert_eq!(
        one("pub fn dot_rat<const N: usize>(x: &[Rat; N], y: &[Rat; N]) -> Option<Rat> {}"),
        0
    );
    assert_eq!(one("dot_sign_rat(&a, &b) == Orient::Zero"), 0);
    assert_eq!(one("// dot_rat(&a, &b)? == zero"), 0, "a comment");
}

#[test]
fn a_sign_changes_spelling_in_one_place() {
    let mut found: BTreeMap<String, usize> = BTreeMap::new();
    for (rel, path) in crate::comparators::product_sources() {
        let text = std::fs::read_to_string(&path).expect("read");
        let n = spelling_changes_in(&text);
        if n > 0 {
            found.insert(rel, n);
        }
    }
    let allowed: BTreeMap<String, usize> = SPELLING_ALLOWED
        .iter()
        .map(|(f, n, _)| (f.to_string(), *n))
        .collect();
    assert_eq!(
        found, allowed,
        "a sign is moved between spellings by hand outside the list -- call `Orient::signum`, \
         `Orient::from_positive`, `-o`, `Orient::from(ordering)`, `Ordering::from(o)`, \
         `x.sign()` for a `Rat`, or exact's `big_sign`/`big_orient`"
    );
}

/// The spelling rules on strings, as [`the_scan_reads_what_it_should`] is for the components'.
#[test]
fn the_spelling_scan_reads_what_it_should() {
    let one = |t: &str| spelling_changes_in(t);
    // Match arms, one place each.
    assert_eq!(
        one(
            "match o {\n    Orient::Positive => 1,\n    Orient::Negative => -1,\n    Orient::Zero => 0,\n}"
        ),
        3
    );
    assert_eq!(
        one("match o { Positive => 1i8, Negative => -1_i8, Zero => 0 }"),
        3,
        "bare variants, suffixed literals"
    );
    assert_eq!(
        one(
            "match o {\n    Orient::Positive => {\n        1\n    }\n    Orient::Negative => -1,\n    _ => 0,\n}"
        ),
        2,
        "a block value; `_` is no sign"
    );
    assert_eq!(
        one("match side { Some(Orient::Positive) => return Some((1, true)), _ => None }"),
        1,
        "a wrapped pattern; `return`, `Some` and a tuple's first element peeled off the value"
    );
    assert_eq!(
        one(
            "match d { Decision::Sign(Orient::Negative) | Decision::Sign(Orient::Zero) => Ok(-1), _ => Err(e) }"
        ),
        1,
        "alternatives under a constructor"
    );
    assert_eq!(
        one(
            "match x.cmp(&y) { core::cmp::Ordering::Greater => Orient::Positive, Ordering::Less => Orient::Negative, Ordering::Equal => Orient::Zero }"
        ),
        3,
        "`Ordering` to `Orient`"
    );
    assert_eq!(
        one(
            "match o { Orient::Positive => Orient::Negative, Orient::Negative => Orient::Positive, Orient::Zero => Orient::Zero }"
        ),
        3,
        "negation"
    );
    assert_eq!(
        one("match b.sign() { Sign::Plus => 1, Sign::Minus => -1, Sign::NoSign => 0 }"),
        3,
        "a `BigInt`'s sign"
    );
    assert_eq!(
        one("match s { 1 => Orient::Positive, -1 => Orient::Negative, _ => Orient::Zero }"),
        2,
        "literals to variants"
    );
    assert_eq!(
        one("match v.sign()? { true => Some(Ordering::Greater), false => Some(Ordering::Less) }"),
        2,
        "a definite `bool` to a variant"
    );
    assert_eq!(
        one(
            "match o { Orient::Zero if toward != Toward::At => {} o => return Some(of(o.signum())) }"
        ),
        0,
        "a guarded arm with an empty block, and a binding"
    );
    assert_eq!(
        one(
            "match o { Orient::Positive => { return 1; } Orient::Negative => { return -1; } _ => {} }"
        ),
        2,
        "`return` with its `;` in a block"
    );
    // A `Rat` compared three ways with zero, one place each.
    assert_eq!(one("Orient::from(x.cmp(&Rat::from_int(0)))"), 1);
    assert_eq!(
        one("Some(-v * nacre_exact::Orient::from(w[axis].cmp(&zero)).signum())"),
        1,
        "under a path"
    );
    assert_eq!(
        one(
            "match h2.cmp(&zero) { Ordering::Less => Vec::new(), Ordering::Equal => one(), Ordering::Greater => two() }"
        ),
        1,
        "a match whose arms are not signs"
    );
    assert_eq!(one("Orient::from(zero.cmp(&x))"), 1, "zero first");
    assert_eq!(
        one("nacre_exact::Rat::from_int(0).cmp(x)"),
        1,
        "zero first, under a path"
    );
    assert_eq!(one("Orient::from(side.cmp(&0))"), 0, "an integer's sign");
    assert_eq!(
        one("Orient::from(a.cmp(&b))"),
        0,
        "a comparison of two values"
    );
    assert_eq!(one("nonzero.cmp(&x)"), 0, "a name ending in zero");
    assert_eq!(
        one("x.cmp(&zero[i])"),
        0,
        "an element of an array named zero"
    );
    // Two comparisons' difference as `i8`.
    assert_eq!(one("return Ok(i8::from(x > y) - i8::from(x < y));"), 1);
    assert_eq!(one("i8::from(x < y) - i8::from(y < x)"), 1, "another order");
    assert_eq!(one("i8::from(a) - i8::from(b)"), 0, "no comparison");
    assert_eq!(
        one("i8::from(added > 0) - i8::from(removed > 0)"),
        0,
        "two pairs compared"
    );
    // `if` chains, one place each.
    assert_eq!(
        one("if positive { Orient::Positive } else { Orient::Negative }"),
        1
    );
    assert_eq!(
        one(
            "let s = if d[k] > zero {\n    1i8\n} else if d[k] < zero {\n    -1\n} else {\n    0\n};"
        ),
        1,
        "a number's sign by hand"
    );
    assert_eq!(
        one("if x > zero { return 1; } else { return -1; }"),
        1,
        "`return` bodies"
    );
    assert_eq!(
        one("Some(-v * if w[axis] > zero { 1 } else { -1 })"),
        1,
        "two bodies, the condition against zero"
    );
    assert_eq!(
        one(
            "if s == dir { Ordering::Less } else if s == -dir { Ordering::Greater } else { Ordering::Equal }"
        ),
        1,
        "variant bodies whatever the condition"
    );
    // Not read: other jobs, and the spellings the doc names as talked around.
    assert_eq!(
        one("match o { Orient::Zero => dot_sign_rat(&a, &b) == Orient::Negative, _ => false }"),
        0,
        "a comparison as the value"
    );
    assert_eq!(
        one("match c { Equal => Some(OnPiece::End(0)), _ => None }"),
        0,
        "an index under a constructor"
    );
    assert_eq!(
        one("match ccw(w, back)? { Ordering::Less => 2u8, _ => 3 }"),
        0,
        "not a sign literal"
    );
    assert_eq!(
        one("match (a, b) { (Positive, Negative) => 1, _ => 0 }"),
        0,
        "a tuple pattern"
    );
    assert_eq!(
        one("match ccw { true => 1, false => -1 }"),
        0,
        "a direction flag"
    );
    assert_eq!(
        one("match o { Positive => of(1), _ => of(0) }"),
        0,
        "a call as the value"
    );
    assert_eq!(
        one("match o { Negative => -up, _ => up }"),
        0,
        "a name as the value"
    );
    assert_eq!(one("if ccw { 1 } else { -1 }"), 0, "a chain on a `bool`");
    assert_eq!(
        one("if d > PI { -1 } else if d <= -PI { 1 } else { 0 }"),
        0,
        "against another bound"
    );
    assert_eq!(
        one("let extra = if rem > 0 { 1 } else { 0 };"),
        0,
        "a count of one or none"
    );
    assert_eq!(
        one("if keeps { (1, [true, true]) } else { (0, [false, false]) }"),
        0
    );
    assert_eq!(one("if o == Orient::Positive { a } else { b }"), 0);
    assert_eq!(one("matches!(o, Orient::Positive)"), 0);
    assert_eq!(one("// match o { Orient::Positive => 1 }"), 0, "a comment");
}
