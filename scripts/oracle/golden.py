"""Golden TSV, format 1: the token codec and the file writer, and Rust's text for floats: `{}`, `{:.N}` and `{:.Ne}`.

The format is the one every AGNOS port's harness reads (tara 2.1.0's scripts/oracle/golden.py, adapted). One row per call:

    fn <TAB> class <TAB> inputs <TAB> outputs <TAB> note

`inputs` and `outputs` are space-separated typed tokens (`-` when empty); `note` is for review only.

    f:<16 hex>   a binary64's bits           i:<decimal>  an integer (booleans 0 / 1)
    s:<pct>      percent-encoded bytes       v:<len>      a sequence; its elements' tokens follow
    e:<E>.<V>    an enum variant by name     E:<Variant>  an error, by its FalakError variant
    n:           None

Each row's outputs are the accurate value (ADR 008), never an implementation's printed bits. Classes: port plan §6.1.
"""
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import mpfr_ref as M  # noqa: E402

CLASSES = ("A", "B", "C", "D", "T", "V", "F")


# ── shortest round-trip digits, by exact search ─────────────────────────────────────────────────────────────────────

def shortest_digits(x, even=False):
    """(digits, k) with |x| = 0.d1d2… × 10^k: the fewest decimal digits that read back as x, the nearest such value, and
    on a tie the larger one, which is core::fmt's rule (flt2dec's shortest mode), or with `even` the one ending in an even
    digit, which is zmij's, serde_json's formatter. x is finite and non-zero. The search is exact rational arithmetic, so
    it shares nothing with a printer it checks."""
    x = abs(x)
    b = M.bits(x)
    v = Fraction(x)
    above = M.from_bits(b + 1)
    up = Fraction(above) - v if math.isfinite(above) else v - Fraction(M.from_bits(b - 1))
    down = v - Fraction(M.from_bits(b - 1))
    # flt2dec takes the narrow lower gap at every power of two, the smallest normal included (its gap is really `up`).
    if b >> 52 and not b & ((1 << 52) - 1):
        down = up / 2
    lo, hi, closed = v - down / 2, v + up / 2, b % 2 == 0
    inside = (lambda q: lo <= q <= hi) if closed else (lambda q: lo < q < hi)
    k = decimal_exponent(v)
    for n in range(1, 25):
        unit = Fraction(10) ** (k - n)
        q = v // unit
        best = [c for c in (q, q + 1) if c > 0 and inside(c * unit)]
        if best:
            c = min(best, key=lambda c: (abs(c * unit - v), c % 2 if even else -c))
            text = str(c)
            return text.rstrip("0"), k + len(text) - n
    raise AssertionError(f"no short form of {x!r}")


def decimal_exponent(v):
    """The k with 10^(k-1) <= v < 10^k, for an exact v > 0."""
    k = len(str(v.numerator)) - len(str(v.denominator)) + 1
    while Fraction(10) ** k <= v:
        k += 1
    while Fraction(10) ** (k - 1) > v:
        k -= 1
    return k


def _sign_or_word(x):
    """(sign, None), or (sign, the whole word) for NaN, which has no sign, and the infinities."""
    if x != x:
        return "", "NaN"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    return sign, "inf" if math.isinf(x) else None


def rust_display(x):
    """Rust's `{}` of an f64: positional, never an exponent; NaN, inf, -inf."""
    sign, word = _sign_or_word(x)
    if word or x == 0:
        return sign + (word or "0")
    d, k = shortest_digits(x)
    if k <= 0:
        return f"{sign}0.{'0' * -k}{d}"
    return sign + (d + "0" * (k - len(d)) if k >= len(d) else f"{d[:k]}.{d[k:]}")


def _half_even(q):
    """The integer nearest to an exact q >= 0, ties to even."""
    n, rem = divmod(q.numerator, q.denominator)
    return n + (2 * rem > q.denominator or (2 * rem == q.denominator and n % 2 == 1))


def rust_fixed(x, places):
    """Rust's `{:.N}` of an f64: the exact value rounded to N decimals, half to even; the sign of every negative value kept,
    −0 and one that rounds to zero included."""
    sign, word = _sign_or_word(x)
    if word:
        return sign + word
    text = str(_half_even(abs(Fraction(x)) * 10 ** places)).rjust(places + 1, "0")
    return sign + (f"{text[:-places]}.{text[-places:]}" if places else text)


def rust_lower_exp(x, places):
    """Rust's `{:.Ne}` of an f64: N + 1 significant digits of the exact value, half to even; the exponent bare."""
    sign, word = _sign_or_word(x)
    if word:
        return sign + word
    if x == 0:
        return f"{sign}0{'.' + '0' * places if places else ''}e0"
    v = abs(Fraction(x))
    k = decimal_exponent(v)
    text = str(_half_even(v * Fraction(10) ** (places + 1 - k)))
    if len(text) > places + 1:                       # 9.9996 went up to 10.000
        text, k = text[:-1], k + 1
    return f"{sign}{text[0]}{'.' + text[1:] if places else ''}e{k - 1}"


def serde_text(x):
    """serde_json's text of an f64: `null` unless finite; positional, always with a fraction, for decimal exponents -5 to
    15; otherwise `1.5e-7`, `1.5e+16` (zmij 1.0.23; checked against serde_json's own recorded output by tara's P3)."""
    sign, word = _sign_or_word(x)
    if word:
        return "null"
    if x == 0:
        return sign + "0.0"
    d, k = shortest_digits(x, even=True)
    if not -5 <= k - 1 <= 15:
        return f"{sign}{d[0]}{'.' + d[1:] if len(d) > 1 else ''}e{k - 1:+d}"
    if k <= 0:
        return f"{sign}0.{'0' * -k}{d}"
    return f"{sign}{d}{'0' * (k - len(d))}.0" if k >= len(d) else f"{sign}{d[:k]}.{d[k:]}"


# ── tokens and rows ─────────────────────────────────────────────────────────────────────────────────────────────────

def f(x): return f"f:{M.bits(float(x)):016x}"
def i(x): return f"i:{int(x)}"
def e(enum, variant): return f"e:{enum}.{variant}"
def err(variant): return f"E:{variant}"
def v(n): return f"v:{n}"
def s(text):
    raw = text if isinstance(text, bytes) else text.encode()
    return "s:" + "".join(chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in raw)


NONE = "n:"


def human(tok):
    kind, body = tok[0], tok[2:]
    if kind == "f":
        return repr(M.from_bits(int(body, 16)))
    return {"n": "None", "v": f"[{body}]"}.get(kind, body)


class Module:
    """The rows of one tests/golden/<name>.tsv, in emission order."""

    def __init__(self, name):
        self.name, self.rows = name, []

    def row(self, fn, cls, ins, outs, extra=""):
        if cls not in CLASSES:
            raise ValueError(f"class {cls}")
        ins, outs = list(ins), list(outs)                                              # an iterator can be read only once
        if not outs:
            raise ValueError(f"{fn}: a row without outputs")
        note = f"{fn}({', '.join(map(human, ins))}) -> {', '.join(map(human, outs))}" + (f" [{extra}]" if extra else "")
        if "\t" in note or "\n" in note:
            raise ValueError(f"{fn}: a tab or newline in the note")
        self.rows.append("\t".join((fn, cls, " ".join(ins) or "-", " ".join(outs) or "-", note)))

    def render(self):
        return "\n".join([
            f"# falak golden corpus, format 1: {self.name}",
            "# reference: binary64 with correctly rounded primitives (MPFR); functional spec: falak 1.1.0. Generated by",
            "# scripts/oracle/gen.py; never committed. Columns: fn, class, inputs, outputs, note (scripts/oracle/golden.py)",
            f"# rows: {len(self.rows)}", *self.rows]) + "\n"


def self_checks():
    nan, inf = math.nan, math.inf
    for x, want in ((1e-7, "0.0000001"), (1e300, "1" + "0" * 300), (-0.0, "-0"), (0.0, "0"), (nan, "NaN"), (inf, "inf"),
                    (-inf, "-inf"), (-1.0, "-1"), (6378137.0, "6378137"), (0.1 + 0.2, "0.30000000000000004"),
                    (5e-324, "0." + "0" * 323 + "5"), (2.0 ** 53, "9007199254740992"), (1e21, "1" + "0" * 21),
                    (1.7976931348623157e308, "17976931348623157" + "0" * 292),
                    (2.2250738585072014e-308, "0." + "0" * 307 + "22250738585072014"),
                    # 2^-44 is a power of two: …801 lies below its narrow lower gap (2^-98), …802 inside the upper.
                    (2.0 ** -44, "0.00000000000005684341886080802")):
        assert rust_display(x) == want, (x, rust_display(x))
    for x, n, want in ((2.5, 0, "2"), (3.5, 0, "4"), (0.125, 2, "0.12"), (0.375, 2, "0.38"), (-0.0, 4, "-0.0000"),
                       (-0.00001, 4, "-0.0000"), (63.43494882292201, 4, "63.4349"), (9.99996, 4, "10.0000"),
                       (1e20, 1, "100000000000000000000.0"), (0.1, 20, "0.10000000000000000555"), (nan, 4, "NaN"),
                       (-inf, 4, "-inf")):
        assert rust_fixed(x, n) == want, (x, n, rust_fixed(x, n))
    for x, n, want in ((0.0012345, 3, "1.234e-3"), (1000.0, 3, "1.000e3"), (9.9996, 3, "1.000e1"), (0.0, 3, "0.000e0"),
                       (-0.0, 3, "-0.000e0"), (-1.0625, 3, "-1.062e0"), (1.1875, 3, "1.188e0"), (5e-324, 3, "4.941e-324"),
                       (1.7976931348623157e308, 3, "1.798e308"), (2.5, 0, "2e0"), (nan, 3, "NaN"), (inf, 3, "inf")):
        assert rust_lower_exp(x, n) == want, (x, n, rust_lower_exp(x, n))
    for x, want in ((1.0, "1.0"), (1e15, "1000000000000000.0"), (1e16, "1e+16"), (1.5e-5, "0.000015"), (1.5e-6, "1.5e-6"),
                    (-0.0, "-0.0"), (inf, "null"), (5e-324, "5e-324"), (1.7976931348623157e308, "1.7976931348623157e+308")):
        assert serde_text(x) == want, (x, serde_text(x))
    for x in (0.1, 1 / 3, 5e-324, 1.5e300, 2.0 ** -1022, 2.0 ** 60, 9.5e-7):      # every form reads back
        assert float(rust_display(x)) == x and M.from_decimal(serde_text(x)) == x, x
    try:
        Module("m").row("f", "A", [], iter(()))
    except ValueError:
        return
    raise AssertionError("a row without outputs was accepted")


if __name__ == "__main__":
    self_checks()
    print("golden: self-checks pass")
