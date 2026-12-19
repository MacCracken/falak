"""serde_json's text of 1.1.0's 32 serde types, from their recorded Rust declarations (D7, ADR 010).

A value is built from Python data by Rust type text: an f64 as a float, an integer and a bool as themselves, String and a
unit enum as a str, Option as None or the value, Vec, arrays and tuples as lists, a struct as a list of its fields in order.
`text` gives the document and its tape: one letter a leaf in document order, which says how the port's codec must print it
back (f: f64, i: integer, b: bool, s: string, n: null). (tara 2.1.0's model/jsontext.py, adapted.)
"""
import re

import golden as G
import rustsrc as R


def _serde(derives):
    return any(d.split("::")[-1] == "Serialize" for d in derives)


STRUCTS = {s[0]: [(f[0], f[2], f[3]) for f in s[4]] for f in R.FILES for s in R.structs(f) if _serde(s[2])}
ENUMS = {e[0]: [v[0] for v in e[4]] for f in R.FILES for e in R.enums(f) if _serde(e[2])}
TYPES = [*STRUCTS, *ENUMS]
INTS = {"u32": (0, 2 ** 32 - 1), "usize": (0, 2 ** 64 - 1)}

_ESCAPES = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}


def string(s):
    """serde_json's string: the two-letter escapes, `\\u00xx` for other controls, everything else as it is."""
    return '"' + "".join(_ESCAPES.get(c) or (f"\\u{ord(c):04x}" if c < " " else c) for c in s) + '"'


def items(ty, v):
    """The element types of a sequence type for the value v."""
    m = re.fullmatch(r"Vec<(.+)>", ty)
    if m:
        return [m[1]] * len(v)
    m = re.fullmatch(r"\[(.+);(\d+)\]", ty)
    if m:
        return [m[1]] * int(m[2])
    m = re.fullmatch(r"\((.+)\)", ty)
    if m:
        return m[1].split(",")
    raise ValueError(f"no serde form for {ty}")


def text(ty, v, without=()):
    """(document, tape) of value `v` of Rust type `ty`; the fields named in `without` are left out of the outermost struct."""
    if ty == "f64":
        t = G.serde_text(v)
        return t, "n" if t == "null" else "f"
    if ty in INTS:
        return str(v), "i"
    if ty == "bool":
        return ("true" if v else "false"), "b"
    if ty == "String":
        return string(v), "s"
    if ty in STRUCTS:
        parts = [(name, text(t, x)) for (name, t, _), x in zip(STRUCTS[ty], v, strict=True) if name not in without]
        return "{" + ",".join(f'"{n}":{d}' for n, (d, _) in parts) + "}", "".join(t for _, (_, t) in parts)
    if ty in ENUMS:
        if v not in ENUMS[ty]:
            raise ValueError(f"{ty} has no variant {v}")
        return f'"{v}"', "s"
    m = re.fullmatch(r"Option<(.+)>", ty)
    if m:
        return ("null", "n") if v is None else text(m[1], v)
    parts = [text(t, x) for t, x in zip(items(ty, v), v, strict=True)]
    return "[" + ",".join(d for d, _ in parts) + "]", "".join(t for _, t in parts)


def sample(ty, rng, f64):
    """A value of type `ty`: floats from `f64()`, the rest from `rng`."""
    if ty == "f64":
        return f64()
    if ty in INTS:
        return rng.choice((0, 1, 7, 4294967295, rng.randrange(2 ** 32), *((2 ** 63 - 1,) if ty == "usize" else ())))
    if ty == "bool":
        return rng.random() < 0.5
    if ty == "String":
        return rng.choice(("", "Earth", "Sun", 'quote " and \\ slash', "tab\tnewline\ncontrol\x01\x1f\x7f", "فلك ★ 𝒯", "/"))
    if ty in STRUCTS:
        return [sample(t, rng, f64) for _, t, _ in STRUCTS[ty]]
    if ty in ENUMS:
        return rng.choice(ENUMS[ty])
    if ty.startswith("Option<"):
        return None if rng.random() < 0.4 else sample(ty[7:-1], rng, f64)
    if ty.startswith("Vec<"):
        return [sample(ty[4:-1], rng, f64) for _ in range(rng.choice((0, 1, 2, 5)))]
    return [sample(t, rng, f64) for t in items(ty, None)]
