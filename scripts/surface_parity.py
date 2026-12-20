"""Surface parity (port plan §6.2): every public item of falak 1.1.0 has its Cyrius name, or an ADR 007 row.

    python3 -I -B scripts/surface_parity.py .             # the gate: every landed module's items
    python3 -I -B scripts/surface_parity.py . --complete  # M9: a module that has not landed fails too
    python3 -I -B scripts/surface_parity.py --list        # every item and the name it gets
    python3 -I -B scripts/surface_parity.py --self-test

The spec is read from its recorded facts, which are all that is left of it here. D5's names:

- `pub fn f`                              -> `fn falak_f(`; a module whose name carries meaning keeps it: `fn falak_propagate_f(`,
                                             `fn falak_nbody_f(`, `fn falak_cr3bp_f(`
- `impl T { pub fn m }`                   -> `fn falak_<t>_m(`
- `pub struct T` / `pub enum T`           -> `struct FalakT` / `enum FalakT`, its variants `FALAK_<T>_<VARIANT>`
- `FalakError`                            -> `FALAK_ERR_<VARIANT>` codes and `struct FalakError` (D8)
- `derive(PartialEq)`                     -> `fn falak_<t>_eq(` (D16)
- `Serialize` / `Deserialize`             -> `fn falak_<t>_to_json(` / `fn falak_<t>_from_json(`, derived or written (D7)
- `Default`                               -> `fn falak_<t>_default(`
- a type that owns a Vec or a String      -> `fn falak_<t>_init(`, `_drop(` and `_clone(` (D11)
- `pub const X`                           -> `FALAK_X`
- an `#[instrument]` span                 -> `_falak_span(SK_TRACE, "falak::kepler::f");` (D14), and on the next line the `defer` that closes it
- a tracing event                         -> the same level, target and message: `SK_DEBUG, "falak::propagate", "…"`

RENAMED gives the names these rules do not, and NOT_CARRIED the items an ADR 007 row drops; an entry that matches nothing is
an error. Milestones and landed modules are scripts/oracle/milestones.py's. (tara 2.1.0's script, for falak's surface.)
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "oracle"))

import milestones as MS  # noqa: E402
import rustsrc as R  # noqa: E402

PREFIX = {"propagate.rs": "falak_propagate_", "nbody.rs": "falak_nbody_", "cr3bp.rs": "falak_cr3bp_"}
RENAMED = {"fn logging.rs::init": "fn falak_log_init(", "fn logging.rs::init_with_level": "fn falak_log_init_with_level(",
           # the module's name is in the function's already
           "fn propagate.rs::propagate_mean_elements": "fn falak_propagate_mean_elements(",
           "type cr3bp.rs::SynodicState": "struct FalakSynodicState "}                                   # D9
NOT_CARRIED = {"type cr3bp.rs::MassRatio": "ADR 007 row 17", "type error.rs::Result": "ADR 007 row 17",
               "type propagate.rs::PerturbationFn": "ADR 007 row 5",
               "impl TryFrom<RawOrbitalElements> for OrbitalElements": "ADR 007 row 1: the checks of falak_orbital_elements_from_json"}
ERRORS = {"MathError": "MATH", "ConvergenceError": "CONVERGENCE", "EphemerisError": "EPHEMERIS"}          # D8's codes


def snake(name):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def items():
    """[(what, spec file, the Cyrius text wanted)] of the whole public surface."""
    out = []
    for f in R.FILES:
        types = {}
        for name, vis, derives, _, fields in R.structs(f):
            if vis == "pub":
                types[name] = derives
                out.append((f"struct {name}", f, f"struct Falak{name} "))
                if any(re.search(r"\b(Vec|String)\b", m[2]) for m in fields):
                    out += [(f"{name} owns memory: {op}", f, f"fn falak_{snake(name)}_{op}(") for op in ("init", "drop", "clone")]
        for name, vis, derives, _, variants in R.enums(f):
            if vis != "pub":
                continue
            types[name] = derives
            if name == "FalakError":
                out.append((f"enum {name}", f, "struct FalakError "))
                out += [(f"{name}::{v}", f, f"FALAK_ERR_{ERRORS.get(v, snake(v).upper())} ") for v, *_ in variants]
                out.append((f"{name}'s Display", f, "fn falak_error_display("))
                continue
            out.append((f"enum {name}", f, f"enum Falak{name} "))
            out += [(f"{name}::{v}", f, f"FALAK_{snake(name).upper()}_{snake(v).upper()} ") for v, *_ in variants]
        for name, derives in types.items():
            for d, suffix in (("PartialEq", "eq"), ("Serialize", "to_json"), ("Deserialize", "from_json"), ("Default", "default")):
                if d in (x.rpartition("::")[2] for x in derives):
                    out.append((f"derive {d} for {name}", f, f"fn falak_{snake(name)}_{suffix}("))
        for owner, trait, name, vis, *_ in R.fns(f):
            if trait:
                what = f"impl {trait} for {owner}"
                want = {"Default": f"fn falak_{snake(owner)}_default("}.get(trait, "no rule")
                if owner in types:
                    out.append((what, f, f"fn falak_{snake(owner)}_from_json(" if trait.endswith("Deserialize<'de>") else want))
            elif vis == "pub" and owner in types:
                out.append((f"{owner}::{name}", f, f"fn falak_{snake(owner)}_{name}("))
            elif vis == "pub" and not owner:
                out.append((f"fn {f}::{name}", f, f"fn {PREFIX.get(f, 'falak_')}{name}("))
        out += [(f"type {f}::{a[0]}", f, "no rule") for a in R.aliases(f) if a[1] == "pub"]
        out += [(f"const {f}::{c[1]}", f, f"FALAK_{c[1]} ") for c in R.consts(f) if c[0] == "" and c[2] == "pub"]
        target = "falak::" + f.removesuffix(".rs").replace("/", "::")
        out += [(f"span {f}::{fn}", f, f'_falak_span(SK_{level.upper()}, "{target}::{fn.rpartition("::")[2]}");') for fn, level, _ in R.spans(f)]
        out += [(f"event {f}::{fn}: {msg}", f, f'SK_{level.upper()}, "{target}", "{msg}"') for fn, level, msg, _ in R.events(f)]
    return [(what, f, None if what in NOT_CARRIED else RENAMED.get(what, want)) for what, f, want in out]


def check(src, landed, complete=False):
    """(problems, {milestone: [carried, all]}) against the Cyrius text `src`, for the landed modules."""
    problems, tally, taken = [], {}, {}
    every = items()
    code = re.sub(r"(?m)^\s*#.*$", "", src)                  # an example in a comment is no span
    flat = re.sub(r"\s+", " ", code)

    def has(what, want):
        if not what.startswith(("event ", "span ")):
            return re.search(r"(?m)^\s*(?:public |pub )?(?:const )?" + re.escape(want.rstrip(" (")) + r"(?=[\s(<{=;])", src)
        taken[want] = taken.get(want, 0) + 1                # two spans of one module can have one name: each needs its own
        return flat.count(want) >= taken[want]
    for what, f, want in every:
        ms = MS.FILES[f]
        t = tally.setdefault(ms, [0, 0])
        t[1] += 1
        if want is None:                                    # an ADR 007 row
            t[0] += 1
        elif want == "no rule":
            problems.append(f"UNKNOWN: {what}: no naming rule covers it")
        elif has(what, want):
            t[0] += 1
        elif landed(f):
            problems.append(f"MISSING: {what}: no `{want.strip()}` in src/")
        elif complete:
            problems.append(f"NOT LANDED ({ms}): {what}")
    # sakshi holds 16 open spans, so one that is never closed takes a place for good
    for m in re.finditer(r'_falak_span\((SK_\w+), "([^"]*)"\);(.*\n\s*)(.*)', code):
        if m[4].strip() != f"defer {{ sakshi_span_exit_at({m[1]}); }}":
            problems.append(f"NOT CLOSED: the span {m[2]} has no `defer {{ sakshi_span_exit_at({m[1]}); }}` on the next line")
    whats = {w for w, *_ in every}
    problems += [f"STALE: {k} names no item of the spec" for k in (*RENAMED, *NOT_CARRIED) if k not in whats]
    names = [w for what, _, w in every if w and not what.startswith(("event ", "span "))]
    problems += [f"CLASH: two items want `{n.strip()}`" for n in sorted({n for n in names if names.count(n) > 1})]
    return problems, tally


def self_test():
    """The gate on made-up libraries: all of it, one name short, and nothing landed."""
    close = {f"_falak_span({lv}": f"\n    defer {{ sakshi_span_exit_at({lv}); }}" for lv in ("SK_TRACE", "SK_DEBUG")}
    full = "\n".join(w + close[w.split(",")[0]] if w.startswith("_falak_span(") else f"{w} x" if not w.endswith("(") else f"{w})"
                     for _, _, w in items() if w)
    assert check(full, lambda f: True, complete=True)[0] == [], check(full, lambda f: True)[0][:5]
    cases = 1
    for drop in ("fn falak_propagate_kepler(", "FALAK_PLANET_MARS ", "fn falak_system_from_json(", "fn falak_ground_track_drop(",
                 "FALAK_MU_SUN ", "FALAK_ERR_MATH ", "fn falak_log_init(", "fn falak_orbital_elements_apoapsis(",
                 "struct FalakSynodicState ", "fn falak_maneuver_plan_default(", '_falak_span(SK_TRACE, "falak::kepler::solve_kepler_elliptic");',
                 'SK_DEBUG, "falak::propagate", "encke_rectified finished"'):
        assert drop in full, drop
        line = next(ln for ln in full.split("\n") if ln.startswith(drop))
        got = check(full.replace(line + "\n", "", 1), lambda f: True)[0]
        assert len(got) == 1 and got[0].startswith("MISSING"), (drop, got)
        cases += 1
    one = '_falak_span(SK_TRACE, "falak::orbit::new");\n    '
    for wrong in (one + "return 0;", one + "defer { sakshi_span_exit_at(SK_DEBUG); }", one + "# defer { sakshi_span_exit_at(SK_TRACE); }"):
        got = check(wrong + "\n", lambda f: False)[0]
        assert len(got) == 1 and got[0].startswith("NOT CLOSED"), (wrong, got)
        cases += 1
    quoted = "# " + one.strip()                             # a span in a comment is none: the count stays at the aliases' rows
    assert check(quoted, lambda f: False)[1]["M2"][0] == check("", lambda f: False)[1]["M2"][0]
    assert check("", lambda f: False)[0] == []
    assert len(check("", lambda f: f == "cr3bp.rs")[0]) == sum(f == "cr3bp.rs" and w is not None for _, f, w in items())
    spans = sum(w.startswith("span ") for w, *_ in items())
    assert spans == 41 and sum(w.startswith("derive PartialEq") for w, *_ in items()) == 32, spans
    assert sum(w.startswith(("fn ",)) or re.match(r"\w+::[a-z]", w) is not None for w, *_ in items()) == 154
    print(f"surface_parity --self-test: ok ({cases + 5} cases)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if argv[1:] == ["--list"]:
        for what, f, want in items():
            print(f"{MS.FILES[f]}  {what:60} {'— ' + NOT_CARRIED[what] if want is None else want.strip(' (')}")
        return 0
    if not argv[1:] or argv[1].startswith("-") or argv[2:] not in ([], ["--complete"]):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    src = "\n".join(p.read_text(encoding="utf-8") for p in sorted((Path(argv[1]) / "src").rglob("*.cyr")))
    problems, tally = check(src, lambda f: f in MS.LANDED, complete=argv[2:] == ["--complete"])
    for p in problems:
        print("  " + p)
    parts = ", ".join(f"{m} {tally[m][0]}/{tally[m][1]}" for m in sorted(tally))
    print(f"surface parity: {sum(t[0] for t in tally.values())} of {sum(t[1] for t in tally.values())} items carried ({parts}); "
          f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
