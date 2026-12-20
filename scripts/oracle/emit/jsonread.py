"""How 1.1.0 reads JSON: serde_json 1.0.157's `from_str` into the serde types, by their recorded Rust declarations (ADR 010).

Transcribed from serde_json's src/de.rs and src/read.rs and serde_derive 1.0.230's visitors, the versions rust-old/Cargo.lock
pins. Values are jsontext.py's: `text(ty, read(ty, doc)[0])` is the document 1.1.0 would write back. The one difference is
meant (ADR 007 row 15): a float is the correctly rounded value of its text, where serde_json, built without `float_roundtrip`, can be
off in the last place. (tara 2.1.0's model/jsonread.py, for falak's types.)
"""
import math
import re

import mpfr_ref as M
from model import jsontext as J
from model import nbody, orbit
from model.num import FalakError


DEFAULTS = {(ty, name): 0.0 for ty, fields in J.STRUCTS.items() for name, t, attr in fields if attr}
assert all(t == "f64" and attr == "serde(default)" for fields in J.STRUCTS.values() for _, t, attr in fields if attr)
VALIDATED = {"OrbitalElements": lambda v: orbit.new(*v), "System": lambda v: system(*v)}          # their readers check the values too
DEPTH = 128             # the open containers the port's parser allows (bayan's limit)
ESCAPES = {'"': '"', "\\": "\\", "/": "/", "b": "\b", "f": "\f", "n": "\n", "r": "\r", "t": "\t"}


def system(bodies, softening_sq):
    """The checks of System's reader."""
    nbody.validate_bodies([nbody.Body(tuple(p), tuple(v), m, mu) for p, v, m, mu in bodies])
    nbody.validate_softening_sq(softening_sq)


class Refused(Exception):
    """serde_json returns an error."""


class Reader:
    """`mapped` collects what serde_json passes over, in a member it ignores, and the port refuses (ADR 007 row 19)."""

    def __init__(self, doc):
        self.s, self.i, self.depth, self.mapped = doc, 0, 0, set()

    def peek(self):
        return self.s[self.i] if self.i < len(self.s) else ""

    def next(self):
        c = self.peek()
        self.i += 1
        return c

    def blank(self):
        """parse_whitespace: skips blanks and peeks."""
        while self.peek() and self.peek() in " \n\t\r":
            self.i += 1
        return self.peek()

    def expect(self, c):
        if self.next() != c:
            raise Refused(f"expected {c!r} at {self.i - 1}")

    def word(self, w):
        for c in w:
            self.expect(c)

    # ── scalars ─────────────────────────────────────────────────────────────────────────────────────────────────────

    def number(self):
        """(kind, value, text): parse_integer and what follows it; kind is U64, I64 or F64."""
        start = self.i
        if self.peek() == "-":
            self.i += 1
        m = re.compile(r"(?:0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?", re.ASCII).match(self.s, self.i)
        if not m or (m[0] == "0" and self.s[m.end():m.end() + 1].isascii() and self.s[m.end():m.end() + 1].isdigit()):
            raise Refused(f"invalid number at {start}")
        self.i = m.end()
        if self.peek() in (".", "e", "E") and not m[2]:
            raise Refused(f"invalid number at {start}")
        t = self.s[start:self.i]
        if not m[1] and not m[2]:
            n = int(t)
            if t[0] != "-" and n < 2 ** 64:
                return "U64", n, t
            if t[0] == "-" and -2 ** 63 <= n < 0:
                return "I64", n, t
        return "F64", None, t

    def f64(self):
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, t = self.number()
        x = M.from_decimal(t)
        if math.isinf(x):
            raise Refused("number out of range")
        return x

    def integer(self, ty):
        lo, hi = J.INTS[ty]
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, _ = self.number()
        if kind == "F64" or not lo <= n <= hi:
            raise Refused(f"not a {ty}")
        if n >= 2 ** 63:
            self.mapped.add("a count past an i64")
        return n

    def bool(self):
        c = self.blank()
        if c not in ("t", "f"):
            raise Refused("not a bool")
        self.word("true" if c == "t" else "false")
        return c == "t"

    def hex4(self):
        h = self.s[self.i:self.i + 4]
        if not re.fullmatch(r"[0-9a-fA-F]{4}", h, re.ASCII):
            raise Refused("invalid escape")
        self.i += 4
        return int(h, 16)

    def string(self, read=True):
        """parse_str, or with `read` off ignore_str, which takes any four hex digits."""
        self.expect('"')
        out = []
        while True:
            c = self.next()
            if c == '"':
                return "".join(out)
            if c == "" or c < " ":
                raise Refused("end of text or a control character in a string")
            if c != "\\":
                out.append(c)
                continue
            c = self.next()
            if c != "u":
                if c not in ESCAPES:
                    raise Refused("invalid escape")
                out.append(ESCAPES[c])
                continue
            n = self.hex4()
            if 0xD800 <= n <= 0xDBFF and self.s[self.i:self.i + 2] == "\\u":
                back = self.i
                self.i += 2
                low = self.hex4()
                if 0xDC00 <= low <= 0xDFFF:
                    out.append(chr(0x10000 + (n - 0xD800 << 10) + low - 0xDC00))
                    continue
                self.i = back
            if 0xD800 <= n <= 0xDFFF:
                if read:
                    raise Refused("lone surrogate")
                self.mapped.add("a lone surrogate escape")
                continue
            out.append(chr(n))

    def ignore(self):
        """ignore_value: any JSON value, its strings unread and its nesting unlimited."""
        c = self.blank()
        if c == '"':
            self.string(read=False)
        elif c in ("n", "t", "f"):
            self.word({"n": "null", "t": "true", "f": "false"}[c])
        elif c and c in "-0123456789":
            self.number()
        elif c in ("[", "{"):
            self.open(c)
            first = True
            while self.more("]" if c == "[" else "}", first):
                first = False
                if c == "{":
                    if self.blank() != '"':
                        raise Refused("a key must be a string")
                    self.string(read=False)
                    self.colon()
                self.ignore()
            self.depth -= 1
        else:
            raise Refused("expected a value")

    # ── containers ──────────────────────────────────────────────────────────────────────────────────────────────────

    def open(self, c):
        self.expect(c)
        self.depth += 1
        if self.depth > DEPTH:
            self.mapped.add(f"nesting past {DEPTH} levels")

    def colon(self):
        self.blank()
        self.expect(":")

    def more(self, close, first):
        """Whether another element or key follows; consumes the comma, or the closing bracket."""
        c = self.blank()
        if c == close:
            self.i += 1
            return False
        if not first:
            self.expect(",")
            if self.blank() == close:
                raise Refused("trailing comma")
        return True

    def seq(self, ty, count=None):
        if self.blank() != "[":
            raise Refused("not an array")
        self.open("[")
        out = []
        while self.more("]", not out):
            if len(out) == count:
                raise Refused("too many elements")
            out.append(self.read(ty))
        self.depth -= 1
        if count is not None and len(out) != count:
            raise Refused("too few elements")
        return out

    def struct(self, ty):
        """serde_derive's visitor: an object by name, or an array by position."""
        fields = J.STRUCTS[ty]
        c = self.blank()
        if c not in ("{", "["):
            raise Refused("neither an object nor an array")
        self.open(c)
        got, first = {}, True
        while self.more("}" if c == "{" else "]", first):
            first = False
            if c == "[":
                if len(got) == len(fields):
                    raise Refused("too many elements")
                name, t, _ = fields[len(got)]
                got[name] = self.read(t)
                continue
            if self.blank() != '"':
                raise Refused("a key must be a string")
            name = self.string()
            if name in got:
                raise Refused(f"duplicate field {name}")
            self.colon()
            t = {f[0]: f[1] for f in fields}.get(name)
            if t is None:
                self.ignore()
            else:
                got[name] = self.read(t)
        self.depth -= 1
        for name, t, _ in fields:
            if name in got:
                continue
            if (ty, name) in DEFAULTS:                          # in an object, and in an array that stops short of it
                got[name] = DEFAULTS[ty, name]
            elif c == "{" and t.startswith("Option<"):
                got[name] = None
            else:
                raise Refused(f"missing field {name}")
        return [got[name] for name, _, _ in fields]

    def enum(self, ty):
        c = self.blank()
        if c == '"':
            name = self.string()
        elif c == "{":
            self.open("{")
            if self.blank() != '"':
                raise Refused("a key must be a string")
            name = self.string()
            self.colon()
            self.blank()
            self.word("null")
            self.blank()
            self.expect("}")
            self.depth -= 1
        else:
            raise Refused("not an enum")
        if name not in J.ENUMS[ty]:
            raise Refused("unknown variant")
        return name

    def pair(self, types):
        """A tuple, which is an array of exactly its length."""
        if self.blank() != "[":
            raise Refused("not an array")
        self.open("[")
        out = []
        while self.more("]", not out):
            if len(out) == len(types):
                raise Refused("too many elements")
            out.append(self.read(types[len(out)]))
        self.depth -= 1
        if len(out) != len(types):
            raise Refused("too few elements")
        return out

    def read(self, ty):
        if ty in ("f64", "bool"):
            return getattr(self, ty)()
        if ty in J.INTS:
            return self.integer(ty)
        if ty == "String":
            if self.blank() != '"':
                raise Refused("not a string")
            return self.string()
        if ty in J.STRUCTS:
            v = self.struct(ty)
            if ty in VALIDATED:
                try:
                    VALIDATED[ty](v)
                except FalakError as e:
                    raise Refused(str(e)) from None
            return v
        if ty in J.ENUMS:
            return self.enum(ty)
        if ty.startswith("Option<"):
            if self.blank() == "n":
                self.word("null")
                return None
            return self.read(ty[7:-1])
        if ty.startswith("Vec<"):
            return self.seq(ty[4:-1])
        if ty.startswith("("):
            return self.pair(ty[1:-1].split(","))
        m = re.fullmatch(r"\[(.+);(\d+)\]", ty)
        if not m:
            raise ValueError(f"no reader for {ty} yet")
        return self.seq(m[1], int(m[2]))


def read(ty, doc):
    """(value, what the port refuses in it): the bytes `doc` as a Rust `ty`. Raises Refused as serde_json returns an error."""
    try:
        r = Reader(doc.decode())
    except UnicodeDecodeError:
        raise Refused("not UTF-8: no &str") from None
    v = r.read(ty)
    if r.blank():
        raise Refused("trailing characters")
    return v, r.mapped


def self_checks():
    for ty, doc, want in (("f64", b" -0 ", "-0.0"), ("f64", b"1E5", "100000.0"), ("u32", b"4294967295", "4294967295"), ("bool", b" true", "true"),
                          ("Planet", b'{"Mars":null}', '"Mars"'), ("String", rb'"\ud83d\ude00\/"', '"\U0001F600/"'),
                          ("[f64;3]", b"[1,2,3]", "[1.0,2.0,3.0]"), ("Option<f64>", b"null", "null"), ("Option<f64>", b"1", "1.0"),
                          ("Vec<(usize,f64)>", b"[[0,1],[7,2.5]]", "[[0,1.0],[7,2.5]]"),
                          ("ImpulsiveBurn", b"[[1,2,3],4]", '{"delta_v":[1.0,2.0,3.0],"magnitude":4.0}'),
                          ("Body", b'{"mass":1,"velocity":[1,2,3],"position":[4,5,6]}',
                           '{"position":[4.0,5.0,6.0],"velocity":[1.0,2.0,3.0],"mass":1.0,"mu":null}'),
                          ("CombinedManeuver", b"[1,2,3,4,5,6]", '{"delta_v":1.0,"separate_delta_v":2.0,"savings":3.0,"v_initial":4.0,"v_final":5.0,'
                           '"delta_v1":6.0,"delta_v2":0.0,"inclination_change_1":0.0,"inclination_change_2":0.0}')):
        v, _ = read(ty, doc)
        assert J.text(ty, v)[0] == want, (ty, doc, v)
    for ty, doc in (("f64", b"01"), ("f64", b"1."), ("f64", b"1e400"), ("f64", b"null"), ("u32", b"-0"), ("u32", b"1.0"), ("u32", b"4294967296"),
                    ("usize", b"18446744073709551616"), ("bool", b"1"), ("String", b'"\\ud800"'), ("String", b'"a\tb"'), ("Planet", b'{"Mars":1}'),
                    ("Planet", b'"mars"'), ("Body", b"[[1,2,3],[1,2,3],1]"), ("Geodetic", b"{}"), ("Geodetic", b"[1,2]"), ("Geodetic", b"[1,2,3,4]"),
                    ("[f64;3]", b"[1,2]"), ("[f64;3]", b"[1,2,3,]"), ("Vec<(usize,f64)>", b"[[0]]"), ("Vec<(usize,f64)>", b"[[0,1,2]]"),
                    ("CombinedManeuver", b"[1,2,3,4]"), ("f64", b"1 2"), ("f64", b"")):
        try:
            got = read(ty, doc)
        except Refused:
            continue
        raise AssertionError((ty, doc, got))
