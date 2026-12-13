#!/usr/bin/env python3
"""What the `nacre` facade promises: what a walk from its root reaches that is not `#[doc(hidden)]`.

The facade re-exports every layer whole (`pub use nacre_exact as exact`), and a layer marks an item
`pub` so a sibling layer can call it; design's 「파사드 `nacre`」 section says which items are the
promise and which are plumbing between layers, and plumbing carries `#[doc(hidden)]` where it is
defined. The facade's own rustdoc JSON holds a `use` item where it shows a layer, not the layer's
items, so this tool builds the rustdoc JSON of every published workspace library itself
(`cargo +nightly rustdoc --output-format json`, under `target/public-api/`), twice -- as
published, and with `--document-hidden-items` -- and walks from the facade's root through its `use`
items, globs and re-exports of a sibling's items included.
The facade's `lib.rs` is the one statement of which layers it shows and what `prelude` holds.

What it reads (the checks are `public_api_checks.py`, a `unittest` module, one test per check):
    the promise      what the source makes visible: every item, member (variant, field, method,
                     associated item) and re-export, and every trait impl the source writes (a
                     `derive` or an `impl` block -- not an auto trait or a blanket impl, which
                     follow from types). One item is declared once, at its home -- the shortest
                     path under the facade module of the crate that defines it, the first in
                     order on a tie -- with its members; every other path to it is a line
                     `use <path> = <home>`, and a re-export of another crate's name is
                     `use <path> = <its path>`. A line goes to `tools/public-api/<first segment>.txt`,
                     a root name (`module exact`) to `root.txt`. Those files are the declaration,
                     so a new `pub` name or impl is red until it is hidden or written there
                     (`--update` writes them). Signatures are outside it: a field's type, an
                     impl's bounds (`Handle<T>`'s hand-written impls that ask nothing of `T`) and
                     the auto traits that follow from them change no line here.
    closure          no visible signature, field, variant or impl names a hidden item, a sibling's
                     item the facade does not show, or a type of a crate no layer re-exports (an
                     impl naming a hidden item rustdoc leaves out itself, so none is read here)
    errors           every visible door's `Err` type is in `crates/nacre/tests/facade.rs`'s
                     `every_error_type_is_a_std_error` list, which locks the `Error` bound on stable
    hidden docs      the build with hidden items warns about nothing: no other doc build renders
                     a hidden item's doc, so its broken links are seen only here
    changelog        no code span of `CHANGELOG.md`'s Unreleased names a hidden item, except after
                     `Hidden:` in the entry that withdraws it. A span that is a whole path is read
                     with every leading part: a part that starts at a facade module is that path, a
                     shorter one is every facade path it ends, and a part that can only be hidden
                     is red -- so a gone name under a hidden type is red too, and a name that is
                     also visible somewhere is not

Usage, from anywhere in the repository (a few minutes the first time, seconds after):
    python3 tools/public_api.py --check     # the five checks, verbose
    python3 tools/public_api.py --update    # write the promise files from the visible surface
                                            # (and remove the files it no longer writes)
Exit 0 when every check passed (or the files were written).
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent.parent
TARGET = ROOT / "target" / "public-api"
PROMISE_DIR = ROOT / "tools" / "public-api"
FACADE_TEST = ROOT / "crates" / "nacre" / "tests" / "facade.rs"
CHANGELOG = ROOT / "CHANGELOG.md"

FACADE = "nacre"
STD = {"std", "core", "alloc"}
# The keys a path object sits under in this format (`resolved_ids`).
PATH_KEYS = ("resolved_path", "trait")

# The JSON layout this reader is written against. Another nightly may change it; the build says so
# rather than reading a different layout as an empty surface.
FORMAT_VERSION = 57
TOOLCHAIN = "nightly"

# Visible doors whose `Err` type is not yet in the facade's error list -- the third check's starting
# debt, which the work that gives each an `Error` impl (or hides its door) empties.
ERRORS_NOT_YET_LISTED = {
    ("nacre_exact", "Carry"),
    ("nacre_exact", "LineShape"),
    ("nacre_topo", "WorldFail"),
}

# Crates whose types visible signatures name though no layer re-exports them -- the closure check's
# starting debt. Each leaves when the items naming it are hidden, or its layer re-exports it
# (design 「파사드 `nacre`」: a type in the public API is re-exported by someone).
CRATES_NOT_YET_REEXPORTED = {"num_bigint", "astro_float_num", "brep_to_step"}

# A code span that is a whole path; `f(x)` and `T<..>` spans are not read.
PATH_SPAN = re.compile(r"`([A-Za-z_][A-Za-z0-9_]*(?:::[A-Za-z_][A-Za-z0-9_]*)*)`")
# The word that starts a withdrawal list -- not the end of a name in a path (`PlantHidden::gone`).
WITHDRAWN = re.compile(r"(?<![\w:])Hidden:(?!:)")


class Crate:
    """One crate's rustdoc JSON: its items by id and the paths of what it names."""

    def __init__(self, name, data):
        if data.get("format_version") != FORMAT_VERSION:
            raise SystemExit(
                f"{name}: rustdoc JSON format {data.get('format_version')}, this tool reads {FORMAT_VERSION} "
                f"-- adapt the reader to the new layout, or run the toolchain that writes {FORMAT_VERSION}"
            )
        self.name = name
        self.index = data["index"]
        self.paths = data["paths"]
        self.external = {k: v["name"] for k, v in data["external_crates"].items()}
        self.root = str(data["root"])
        self._by_path = None

    def item(self, id_):
        return self.index.get(str(id_))

    def external_of(self, id_):
        """(crate name, path) of an id this crate names but does not define, or None."""
        p = self.paths.get(str(id_))
        if p is None or p["crate_id"] == 0:
            return None
        return self.external[str(p["crate_id"])], tuple(p["path"])

    def by_canonical_path(self, path):
        """The local item whose definition path is `path` (as another crate's `paths` spells it)."""
        if self._by_path is None:
            self._by_path = {tuple(p["path"]): k for k, p in self.paths.items() if p["crate_id"] == 0}
        return self._by_path.get(tuple(path))


def kind_of(item):
    return next(iter(item["inner"]))


def members_of(c, item):
    """(id, path below the item, kind) of every member a visible item carries: variants and their
    fields, a struct's fields, a trait's items, and the items of its inherent impls."""
    k = kind_of(item)
    inner = item["inner"][k]
    out = []
    if k == "enum":
        for v in inner["variants"]:
            vi = c.item(v)
            if vi is not None:
                out.append((str(v), (vi["name"],), "variant"))
                out += [(f, (vi["name"],) + rel, fk) for f, rel, fk in _fields(c, vi["inner"]["variant"]["kind"], "struct")]
    if k == "struct":
        out += _fields(c, inner["kind"], "plain")
    if k == "union":
        out += _fields(c, {"plain": {"fields": inner.get("fields", [])}}, "plain")
    if k == "trait":
        for m in inner["items"]:
            mi = c.item(m)
            if mi is not None:
                out.append((str(m), (mi["name"],), kind_of(mi)))
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None or impl["inner"]["impl"]["trait"] is not None:
            continue
        for m in impl["inner"]["impl"]["items"]:
            mi = c.item(m)
            if mi is not None:
                out.append((str(m), (mi["name"],), kind_of(mi)))
    return out


def _fields(c, kind, named):
    """The visible fields a struct's or a variant's `kind` lists (`named` is its key for named ones)."""
    if not isinstance(kind, dict):
        return []
    ids = kind[named]["fields"] if named in kind else kind.get("tuple") or []
    return [(str(f), (c.item(f)["name"],), "struct_field") for f in ids if f is not None and c.item(f) is not None]


def written_trait_impls(c, item):
    """The trait impls a visible item's `impls` list holds that the source writes: not an auto
    trait's (synthetic) and not a blanket impl, which follow from types."""
    inner = item["inner"][kind_of(item)]
    out = []
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None:
            continue
        body = impl["inner"]["impl"]
        if body["trait"] is None or body.get("is_synthetic") or body.get("blanket_impl") is not None:
            continue
        out.append((str(impl_id), body))
    return out


class Surface:
    """What a walk from the facade's root reaches: paths, and each reached item's identity.

    `entries` maps every facade path (`exact::Rat::as_f64`, `prelude::Rat::as_f64`) to
    `(kind, crate, id)`; `owners` maps a reached item's identity `(crate, id)` to its home path;
    `modules` maps a crate to the facade module that shows it.
    """

    def __init__(self, crates, facade=FACADE):
        self.crates = crates
        self.entries = {}
        self.reached = {}
        self.member_of = {}
        self.modules = {}
        self.reexported_crates = set()
        self.reexported_items = set()
        self.reexported_globs = set()
        self.external_uses = {}
        c = crates[facade]
        self._module(c, c.root, (), set())
        self.owners = self._homes()

    def _add(self, c, id_, path, kind):
        self.entries.setdefault("::".join(path), (kind, c.name, str(id_)))
        self.reached.setdefault((c.name, str(id_)), []).append("::".join(path))
        if kind == "module" and str(id_) == c.root and len(path) == 1:
            self.modules.setdefault(c.name, path[0])

    def _module(self, c, mod_id, prefix, seen):
        if (c.name, mod_id) in seen:
            return
        seen = seen | {(c.name, mod_id)}
        for x in c.item(mod_id)["inner"]["module"]["items"]:
            it = c.item(x)
            if it is None:
                continue
            k = kind_of(it)
            if k == "use":
                self._use(c, it["inner"]["use"], prefix, seen)
            elif k == "module":
                self._add(c, x, prefix + (it["name"],), "module")
                self._module(c, str(x), prefix + (it["name"],), seen)
            elif k != "impl":
                self._item(c, str(x), prefix + (it["name"],))

    def _use(self, c, u, prefix, seen):
        target = u["id"]
        if target is None:
            return
        local = c.item(target)
        if local is not None:
            owner, tid, titem = c, str(target), local
        else:
            ext = c.external_of(target)
            if ext is None:
                return
            crate, path = ext
            other = self.crates.get(crate)
            if other is None:
                # Another crate's name, promised along with the facade: a crate, an item or a glob.
                at = "::".join(prefix + (("*",) if u["is_glob"] else (u["name"],)))
                self.external_uses[at] = "::".join(path) + ("::*" if u["is_glob"] else "")
                if u["is_glob"]:
                    self.reexported_globs.add((crate, path))
                elif len(path) == 1:
                    self.reexported_crates.add(crate)
                else:
                    self.reexported_items.add((crate, path))
                return
            tid = other.by_canonical_path(path) if len(path) > 1 else other.root
            if tid is None or other.item(tid) is None:
                return
            owner, titem = other, other.item(tid)
        tk = kind_of(titem)
        if u["is_glob"]:
            if tk == "module":
                self._module(owner, tid, prefix, seen)
            elif tk == "enum":
                for v in titem["inner"]["enum"]["variants"]:
                    vi = owner.item(v)
                    if vi is not None:
                        self._add(owner, v, prefix + (vi["name"],), "variant")
            return
        path = prefix + (u["name"],)
        if tk == "module":
            self._add(owner, tid, path, "module")
            self._module(owner, tid, path, seen)
        else:
            self._item(owner, tid, path)

    def _item(self, c, id_, path):
        it = c.item(id_)
        self._add(c, id_, path, kind_of(it))
        self._members(c, id_, it, path)

    def _members(self, c, id_, it, path):
        for m, rel, mk in members_of(c, it):
            self.entries.setdefault("::".join(path + rel), (mk, c.name, m))
            self.member_of.setdefault((c.name, m), ((c.name, str(id_)), rel))

    def _homes(self):
        """Each reached item's home: the shortest path under the facade module of the crate that
        defines it (any path, for a crate the facade has no module for), the first in order on a
        tie; a member's home is its parent's home and its own path below it."""
        homes = {}
        for ident, paths in self.reached.items():
            if ident in self.member_of:
                continue
            module = self.modules.get(ident[0])
            own = [p for p in paths if p.split("::")[0] == module] or paths
            homes[ident] = min(own, key=lambda p: (p.count("::"), p))

        def home_of(ident):
            if ident not in homes:
                parent, rel = self.member_of[ident]
                parent_home = home_of(parent) if parent in self.member_of or parent in homes else None
                if parent_home is None:
                    paths = self.reached[ident]
                    homes[ident] = min(paths, key=lambda p: (p.count("::"), p))
                else:
                    homes[ident] = "::".join((parent_home,) + rel)
            return homes[ident]

        for ident in self.member_of:
            home_of(ident)
        return homes

    def _render(self, c, ty):
        """A type or a trait path as the declaration writes it: a facade item by its home, std's by
        its last name (std's module layout is not a promise), another crate's by its path, and the
        rest structurally."""
        if not isinstance(ty, dict):
            return "?"
        if "resolved_path" in ty or ("path" in ty and "id" in ty):
            rp = ty.get("resolved_path", ty)
            name = self._name_of(c, rp["id"]) or rp.get("path", "?")
            args = (rp.get("args") or {}).get("angle_bracketed", {}).get("args", [])
            shown = [self._render(c, a["type"]) if "type" in a else a["const"]["expr"] if "const" in a
                     else a.get("lifetime", "?") for a in args]
            return name + (f"<{', '.join(shown)}>" if shown else "")
        if "generic" in ty:
            return ty["generic"]
        if "primitive" in ty:
            return ty["primitive"]
        if "borrowed_ref" in ty:
            r = ty["borrowed_ref"]
            return "&" + ("mut " if r.get("is_mutable") else "") + self._render(c, r["type"])
        if "tuple" in ty:
            return "(" + ", ".join(self._render(c, t) for t in ty["tuple"]) + ")"
        if "slice" in ty:
            return "[" + self._render(c, ty["slice"]) + "]"
        if "array" in ty:
            return "[" + self._render(c, ty["array"]["type"]) + "; " + str(ty["array"]["len"]) + "]"
        return "?"

    def _ident(self, c, ref):
        """The identity of an item a crate names, wherever it is defined in the workspace, or None."""
        if c.item(ref) is not None:
            return c.name, str(ref)
        ext = c.external_of(ref)
        if ext is None:
            return None
        other = self.crates.get(ext[0])
        tid = other.by_canonical_path(ext[1]) if other is not None else None
        return (ext[0], tid) if tid is not None else None

    def _name_of(self, c, ref):
        ident = self._ident(c, ref)
        if ident is not None and ident in self.owners:
            return self.owners[ident]
        ext = c.external_of(ref)
        if ext is None:
            return None
        return ext[1][-1] if ext[0] in STD else "::".join(ext[1])

    def declaration(self):
        """Every declaration line, by the file it goes to."""
        out = {}

        def put(path, line):
            segs = path.split("::")
            out.setdefault(segs[0] if len(segs) > 1 else "root", []).append(line)

        homes = {i: h for i, h in self.owners.items() if i not in self.member_of}
        for ident, home in homes.items():
            c = self.crates[ident[0]]
            it = c.item(ident[1])
            put(home, f"{kind_of(it)} {home}")
            for _m, rel, mk in members_of(c, it):
                put(home, f"{mk} {'::'.join((home,) + rel)}")
        for ident, paths in self.reached.items():
            home = self.owners[ident]
            for p in paths:
                if p != home:
                    put(p, f"use {p} = {home}")
        for at, target in self.external_uses.items():
            put(at, f"use {at} = {target}")
        impls = {}
        for ident, home in sorted(homes.items(), key=lambda kv: kv[1]):
            c = self.crates[ident[0]]
            for impl_id, body in written_trait_impls(c, c.item(ident[1])):
                key = (c.name, impl_id)
                if key in impls:
                    continue
                for_ident = self._ident(c, body["for"]["resolved_path"]["id"]) if "resolved_path" in body["for"] else None
                where = self.owners.get(for_ident, home) if for_ident in homes else home
                impls[key] = (where, f"impl {self._render(c, body['trait'])} for {self._render(c, body['for'])}")
        for where, line in impls.values():
            put(where, line)
        return {f: sorted(set(lines)) for f, lines in out.items()}

    def lines(self, file):
        """The promise file's lines for one facade module (or `root`)."""
        return self.declaration().get(file, [])


def resolved_ids(node):
    """Every path a JSON fragment names, as (id, the path rustdoc printed). In this format a path
    (`{"id", "path", "args"}`) sits under one of `PATH_KEYS`: `resolved_path` for a type, `trait` for
    an impl's trait, a bound, a `dyn` trait and a qualified path's trait."""
    out = []
    if isinstance(node, dict):
        for key in PATH_KEYS:
            p = node.get(key)
            if isinstance(p, dict) and "id" in p and "path" in p:
                out.append((p["id"], p["path"]))
        for v in node.values():
            out += resolved_ids(v)
    elif isinstance(node, list):
        for v in node:
            out += resolved_ids(v)
    return out


def _fragments(c, it):
    """The JSON an item's declaration is written in, for what it names: its own `inner`; a type's
    fields and variants, and each written impl's header (trait, generics, self type) and items; a
    trait's items."""
    k = kind_of(it)
    fragments = [it["inner"]]
    inner = it["inner"][k]
    if k in ("struct", "enum", "union"):
        ids = []
        if k == "struct" and isinstance(inner.get("kind"), dict):
            kind = inner["kind"]
            ids = kind.get("plain", {}).get("fields", []) if "plain" in kind else kind.get("tuple", []) or []
        if k == "enum":
            for v in inner["variants"]:
                vi = c.item(v)
                if vi is not None:
                    fragments.append(vi["inner"])
                    vk = vi["inner"]["variant"]["kind"]
                    if isinstance(vk, dict):
                        ids += vk.get("struct", {}).get("fields", []) if "struct" in vk else [f for f in vk.get("tuple", []) if f is not None]
        if k == "union":
            ids = inner.get("fields", [])
        fragments += [c.item(f)["inner"] for f in ids if f is not None and c.item(f) is not None]
    if k == "trait":
        fragments += [c.item(m)["inner"] for m in inner.get("items", []) if c.item(m) is not None]
    for impl_id in inner.get("impls", []) if isinstance(inner, dict) else []:
        impl = c.item(impl_id)
        if impl is None:
            continue
        body = impl["inner"]["impl"]
        if body.get("is_synthetic") or body.get("blanket_impl") is not None:
            continue
        fragments.append({key: v for key, v in body.items() if key != "items"})
        for m in body["items"]:
            mi = c.item(m)
            if mi is not None:
                fragments.append(mi["inner"])
    return fragments


def closure_violations(surface):
    """(facade path of the visible item, what it names that the facade does not show)."""
    crates = surface.crates
    bad = []
    for (crate, id_), where in sorted(surface.owners.items(), key=lambda kv: kv[1]):
        c = crates[crate]
        it = c.item(id_)
        if kind_of(it) in ("module", "struct_field"):
            # A field's type is read with its struct's (or variant's), in `_fragments`.
            continue
        fragments = _fragments(c, it)
        for frag in fragments:
            for ref, printed in resolved_ids(frag):
                problem = _unshown(surface, c, ref)
                if problem:
                    bad.append((where, f"{printed} ({problem})"))
    return sorted(set(bad))


UNEXPORTED = re.compile(r"\(crate `([^`]+)` is not re-exported\)$")


def unexported_crate(problem):
    """The crate a closure violation's text names as not re-exported, or None."""
    m = UNEXPORTED.search(problem)
    return m.group(1) if m else None


def _unshown(surface, c, ref):
    if c.item(ref) is not None:
        return None if (c.name, str(ref)) in surface.owners else "not reached from the facade"
    ext = c.external_of(ref)
    if ext is None:
        return "hidden or private"
    crate, path = ext
    if crate in STD:
        return None
    other = surface.crates.get(crate)
    if other is None:
        shown = (crate in surface.reexported_crates or (crate, path) in surface.reexported_items
                 or (crate, path[:-1]) in surface.reexported_globs)
        return None if shown else f"crate `{crate}` is not re-exported"
    tid = other.by_canonical_path(path)
    if tid is None or (crate, tid) not in surface.owners:
        return f"`{'::'.join(path)}` is not shown by the facade"
    return None


def door_errors(surface):
    """The `Err` types of visible functions that return `core::result::Result`, by identity."""
    found = {}
    for (crate, id_), where in surface.owners.items():
        c = surface.crates[crate]
        it = c.item(id_)
        if kind_of(it) != "function":
            continue
        out = it["inner"]["function"]["sig"]["output"]
        rp = out.get("resolved_path") if isinstance(out, dict) else None
        if not rp:
            continue
        ext = c.external_of(rp["id"])
        if ext is None or ext[1] != ("core", "result", "Result"):
            continue
        args = (rp.get("args") or {}).get("angle_bracketed", {}).get("args", [])
        if len(args) != 2:
            continue
        err = args[1].get("type", {}).get("resolved_path")
        if not err:
            continue
        found.setdefault(identity(surface, c, err["id"]), []).append(where)
    return found


def identity(surface, c, ref):
    """(defining crate, item name) of a type id a crate names -- the key the error list compares by."""
    if c.item(ref) is not None:
        return c.name, c.item(ref)["name"]
    ext = c.external_of(ref)
    return (ext[0], ext[1][-1]) if ext else (c.name, f"#{ref}")


def error_list_paths(text):
    """The facade paths `every_error_type_is_a_std_error` checks, in `facade.rs`'s text. A commented
    out line checks nothing, so comments are taken out before the calls are read."""
    body = re.split(r"\n}(?:\n|\Z)", text.split("fn every_error_type_is_a_std_error", 1)[1], maxsplit=1)[0]
    body = re.sub(r"//[^\n]*", "", re.sub(r"/\*.*?\*/", "", body, flags=re.S))
    return re.findall(r"is_error::<nacre::([A-Za-z0-9_:]+)>", body)


def facade_error_list(surface):
    """The identities `facade.rs`'s `every_error_type_is_a_std_error` lists."""
    listed = set()
    for path in error_list_paths(FACADE_TEST.read_text(encoding="utf-8")):
        entry = surface.entries.get(path)
        if entry is None:
            listed.add(("?", path))
            continue
        _kind, crate, id_ = entry
        listed.add((crate, surface.crates[crate].item(id_)["name"]))
    return listed


def _by_suffix(paths):
    """Every proper trailing part of each path (`Model::push_vertex` of `topo::Model::push_vertex`)."""
    out = set()
    for p in paths:
        segs = p.split("::")
        out.update("::".join(segs[i:]) for i in range(1, len(segs)))
    return out


def changelog_hidden_names(shown, hidden, text):
    """The code spans of the Unreleased section that name a hidden item outside a `Hidden:` list."""
    unreleased = text.split("## [Unreleased]", 1)[1].split("\n## [", 1)[0]
    visible = set(shown.entries)
    hidden_only = set(hidden.entries) - visible
    tops = {p.split("::")[0] for p in visible}
    hidden_tail, visible_tail = _by_suffix(hidden_only), _by_suffix(visible)
    named = set()
    for line in unreleased.splitlines():
        if not line.startswith("- "):
            continue
        for span in PATH_SPAN.findall(WITHDRAWN.split(line, 1)[0]):
            segs = span.split("::")
            if segs[0] == FACADE:
                segs = segs[1:]
            for i in range(1, len(segs) + 1):
                part = "::".join(segs[:i])
                if segs[0] in tops:
                    can_only_be_hidden = part in hidden_only
                else:
                    can_only_be_hidden = part in hidden_tail and part not in visible_tail and part not in visible
                if can_only_be_hidden:
                    named.add(span)
                    break
    return sorted(named)


def build(crate, hidden, log):
    """Build one crate's rustdoc JSON; returns (data, warning count). Cargo's own lines go to `log`."""
    args = ["cargo", f"+{TOOLCHAIN}", "rustdoc", "-p", crate.replace("_", "-"), "--lib", "--target-dir", str(TARGET),
            "--", "-Z", "unstable-options", "--output-format", "json", "-A", "rustdoc::private_intra_doc_links"]
    if hidden:
        args.append("--document-hidden-items")
    proc = subprocess.run(args, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log.write(proc.stdout)
    log.flush()
    if proc.returncode != 0:
        raise SystemExit(f"rustdoc JSON for {crate} failed (exit {proc.returncode}); its output is above")
    warnings = len(re.findall(r"^warning: ", proc.stdout, re.M)) - len(re.findall(r"^warning: `[^`]+` \(lib(?: doc)?\) generated", proc.stdout, re.M))
    out = TARGET / "doc" / f"{crate}.json"
    data = json.loads(out.read_text(encoding="utf-8"))
    (TARGET / f"{crate}.{'hidden' if hidden else 'shown'}.json").write_text(json.dumps(data), encoding="utf-8")
    return data, warnings


def published_libraries():
    """The crates the facade could show: every workspace library that is published."""
    meta = subprocess.run(["cargo", "metadata", "--no-deps", "--format-version", "1"], cwd=ROOT,
                          check=True, capture_output=True, text=True).stdout
    return sorted(p["name"].replace("-", "_") for p in json.loads(meta)["packages"]
                  if p.get("publish") != [] and any("lib" in t["kind"] for t in p["targets"]))


class Build:
    """Both builds of every crate this reader needs, with the hidden build's warnings by crate."""

    def __init__(self, log=sys.stderr):
        try:
            subprocess.run(["cargo", f"+{TOOLCHAIN}", "--version"], check=True, capture_output=True)
        except (subprocess.CalledProcessError, FileNotFoundError):
            raise SystemExit(f"no `{TOOLCHAIN}` toolchain: `rustup toolchain install {TOOLCHAIN} --profile minimal`")
        names = published_libraries()
        shown, hidden, self.hidden_warnings = {}, {}, {}
        for n in names:
            shown[n] = Crate(n, build(n, False, log)[0])
        for n in names:
            data, warns = build(n, True, log)
            hidden[n] = Crate(n, data)
            self.hidden_warnings[n] = warns
        self.shown = Surface(shown)
        self.hidden = Surface(hidden)


def promise_file(module):
    return PROMISE_DIR / f"{module}.txt"


def declared_files():
    return {f.stem for f in PROMISE_DIR.glob("*.txt")}


def update(b):
    PROMISE_DIR.mkdir(parents=True, exist_ok=True)
    declaration = b.shown.declaration()
    for stale in declared_files() - set(declaration):
        promise_file(stale).unlink()
    for name, lines in declaration.items():
        promise_file(name).write_text("".join(l + "\n" for l in lines), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--update", action="store_true")
    a = ap.parse_args()
    if a.update:
        update(Build())
        print(f"wrote {PROMISE_DIR.relative_to(ROOT)}/")
        return 0
    return subprocess.run([sys.executable, "-B", "-m", "unittest", "-v", "public_api_checks"], cwd=Path(__file__).parent).returncode


if __name__ == "__main__":
    sys.exit(main())
