"""The golden module `error`: FalakError's Display text, the checks of error.rs, and a message's placeholders (D8). Class A, bytes.

The Display forms are read from the spec's own `#[error("…")]` attributes, and the checks are the model's (model/num.py).
"""
import math
import random
import re

import golden as G
import mpfr_ref as M
import rustsrc as R
from model import num as N

TEXTS = ["", "mu must be positive, got -1", "orbit", "γ₂' = (J2/2)(R/p)² ≤ 1°", "tab\tand newline\n", "{} {i} braces", "a" * 300]
VALUES = [-1.0, 0.0, -0.0, math.nan, math.inf, -math.inf, 1e-7, 1e300, -5e-324, 1.7976931348623157e308, 0.1 + 0.2, 1e21, 6378137.0, 42.0]


def display(shapes, kind, fields):
    """Rust's `{}` of the variant: its attribute's text with each `{field}` replaced."""
    return re.sub(r"\{(\w+)\}", lambda m: fields[m[1]], shapes[kind])


def formatted(text, args):
    """The text of src/error.cyr's placeholders, each taking the next argument: f64s, ints and strs."""
    rest = iter(args)
    how = {"{}": G.rust_display, "{:.4}": lambda x: G.rust_fixed(x, 4), "{:.3e}": lambda x: G.rust_lower_exp(x, 3), "{i}": str, "{s}": str}
    return re.sub(r"\{\}|\{:\.4\}|\{:\.3e\}|\{i\}|\{s\}", lambda m: how[m[0]](next(rest)), text)


def shapes():
    """{variant: its Display form}, from the spec."""
    variants = next(e for e in R.enums("error.rs") if e[0] == "FalakError")[4]
    return {name: next(a for a in attrs if a.startswith("error("))[7:-2] for name, _, attrs in variants}


def refusal(e):
    """The tokens of an error: its variant and its Display text."""
    return [G.err(e.kind), G.s(text(e))]


def text(e):
    """An error's Display text. One raised from another holds that one's `str`, where Rust writes its Display."""
    context, value = e.message if e.kind == "NonFinite" else (e.message, 0.0)
    if isinstance(e.__cause__, N.FalakError):
        assert context.endswith(str(e.__cause__)), context
        context = context.removesuffix(str(e.__cause__)) + text(e.__cause__)
    fields = {"0": context, "message": context, "context": context, "iterations": str(e.iterations), "value": G.rust_display(value)}
    return display(shapes(), e.kind, fields)


def outcome(fn, *args):
    """What a check answers: the tokens of its Ok, or its error's."""
    try:
        got = fn(*args)
    except N.FalakError as e:
        return refusal(e)
    return [G.i(0)] if got is None else [G.f(got)]


def emit():
    m = G.Module("error")
    forms = shapes()
    assert list(forms) == ["InvalidParameter", "MathError", "ConvergenceError", "EphemerisError", "NonFinite", "Io"], forms
    for name in forms:
        for t in TEXTS:
            for n, x in {"ConvergenceError": [(k, 0.0) for k in (0, 1, 100, 2 ** 32 - 1)], "NonFinite": [(0, x) for x in VALUES]}.get(name, [(0, 0.0)]):
                fields = {"0": t, "message": t, "context": t, "iterations": str(n), "value": G.rust_display(x)}
                m.row("FalakError::to_string", "A", [G.e("FalakError", name), G.s(t), G.i(n), G.f(x)], [G.s(display(forms, name, fields))])
    rng = random.Random(4102)
    values = VALUES + [M.from_bits(rng.getrandbits(64)) for _ in range(40)] + [M.from_bits(0xFFF8000000000001), 5e-324]
    for x in values:
        for c in ("position", "kepler::orbital_period"):
            m.row("error::require_finite", "A", [G.f(x), G.s(c)], outcome(N.require_finite, x, c))
            m.row("error::ensure_finite", "A", [G.f(x), G.s(c)], outcome(N.ensure_finite, x, c))
    for _ in range(60):
        v = [rng.choice(values) if rng.random() < 0.3 else rng.uniform(-1e7, 1e7) for _ in range(3)]
        m.row("error::require_finite_vec3", "A", [G.f(x) for x in v] + [G.s("pos")], outcome(N.require_finite_vec3, v, "pos"))
        v = v[:rng.randrange(4)] + [rng.choice(values) for _ in range(rng.randrange(4))]
        m.row("error::require_all_finite", "A", [G.s("all")] + [G.f(x) for x in v], outcome(N.require_all_finite, v, "all"))
    # 1.1.0's own messages with the most and the rarest placeholders, and what is none
    for text, kinds in (("mu must be positive, got {}", "f"), ("{s}: first-order J2 theory not applicable (a={}, e={}); J2", "sff"),
                        ("day must be 1–{i} for month {i}, got {}", "iif"), ("body {i} has non-positive mass: {}", "if"),
                        ("{s}: (γ₂' = (J2/2)(R/p)² = {:.3e} > {}); J2", "sff"), ("{s}: {:.4}° in |1 − 5cos²i| < {:.4} (= {:.4}), where", "sfff"),
                        ("{}{}{}{}", "ffff"), ("{i}{s}{i}", "isi"), ("", ""), ("no placeholder", ""), ("{", ""), ("}{", ""), ("{x} {i", ""),
                        ("{:.5} {:.4", ""), ("{{}}", "f"), ("{s}", "s"), ("{i}", "i"), ("a{}b", "f")):
        for _ in range(12 if kinds else 1):
            args = [rng.choice(values) if k == "f" else rng.choice((0, 7, -7, 2 ** 63 - 1, -2 ** 63)) if k == "i" else rng.choice(("ctx::fn", "", "ü{}"))
                    for k in kinds]
            m.row("format!", "A", [G.s(text)] + [{"f": G.f, "i": G.i, "s": G.s}[k](a) for k, a in zip(kinds, args)], [G.s(formatted(text, args))])
    return m
