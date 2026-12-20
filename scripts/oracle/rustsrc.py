"""What falak 1.1.0's Rust text says, by the recorded facts (spec_facts.py): the functional spec (ADR 006).

Files are named relative to the crate's src/ ("kepler.rs", "integration/soorat.rs"). Library code excludes `#[cfg(test)] mod tests`. A float
literal is its decimal text without `_` or suffix ("6.67430e-11"), which mpfr_ref.from_decimal rounds.
"""
import math

from spec_facts import ask

FILES = ["bridge.rs", "cr3bp.rs", "ephemeris.rs", "error.rs", "frame.rs", "integration/mod.rs", "integration/soorat.rs",
         "kepler.rs", "lib.rs", "logging.rs", "maneuver.rs", "nbody.rs", "orbit.rs", "perturbation.rs", "propagate.rs",
         "transfer.rs"]
# The std::f64 constants 1.1.0 uses.
STD = {"PI": math.pi, "TAU": 2 * math.pi, "FRAC_PI_2": math.pi / 2, "SQRT_2": math.sqrt(2.0), "EPSILON": 2.0 ** -52,
       "INFINITY": math.inf}


def consts(file):
    """Every `const` of the library code, those inside fns too: (fn or "", name, visibility, type, value, literal texts
    or None). An f64 value is the correctly rounded binary64 of the expression's literals, in its operation order."""
    return ask("consts", file)


def fns(file):
    """Every library fn: (impl type, trait, name, visibility, [(parameter, type)], return type, attributes)."""
    return ask("fns", file)


def structs(file):
    """Every struct: (name, visibility, derives, non_exhaustive, [(field, visibility, type, serde attribute)])."""
    return ask("structs", file)


def enums(file):
    """Every enum: (name, visibility, derives, non_exhaustive, [(variant, payload, attributes)]) in order."""
    return ask("enums", file)


def aliases(file):
    """Every `type` item: (name, visibility, the type)."""
    return ask("aliases", file)


def impls(file):
    """Every trait impl: (trait, type)."""
    return ask("impls", file)


def float_literals(file):
    """{fn: [decimal text]} of every float literal in a library fn's body, in source order; a top-level const's are in
    consts."""
    return ask("float_literals", file)


def signed_literals(file):
    """The same, each with a minus when `-` or `-=` stands right before it: in a polynomial or a table that is the
    coefficient's sign."""
    return ask("signed_literals", file)


def fn_calls(file):
    """{fn: {callee: count}} of every library fn: the math methods it calls, and the crate's own fns by their last name
    (`new` by its type)."""
    return ask("fn_calls", file)


def powi_exponents(file):
    """[(fn, exponent)] of every `.powi(n)` in library fns."""
    return ask("powi_exponents", file)


def spans(file):
    """[(fn, level, skipped parameters)] of every #[instrument(level = "…")] attribute."""
    return ask("spans", file)


def events(file):
    """[(fn, level, message, fields)] of every tracing event: its format string, and the fields before it."""
    return ask("events", file)


def strings(file):
    """{fn: [string literal]} of every string in a library fn, escapes and line continuations resolved as rustc does."""
    return ask("strings", file)


def tests():
    """Every Rust test: (file, name), the unit tests by file, then the integration tests, in source order."""
    return ask("tests")


def test_names_used():
    """{file: {test: names}}: for every Rust test, the library's fn and type names its body mentions, sorted."""
    return ask("test_names_used")


def doc_tests():
    """Every fenced block rustdoc compiled: (file, line, fence info), the source's doc comments and the README's."""
    return ask("doc_tests")


def benches():
    """Every criterion bench name, in source order."""
    return ask("benches")


def examples():
    """The name of every example, sorted."""
    return ask("examples")


def source_sha256():
    """sha256 of every file of the spec the facts were read from."""
    return ask("source_sha256")
