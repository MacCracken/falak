"""The golden module `json`: the text serde_json writes, and what it reads (D7, ADR 010). Class A, bytes and bits.

A document's row gives the value as the text 1.1.0 would write back, or `E:Deserialize`. Where serde_json reads something the port
refuses, the row holds the refusal and its note says so (ADR 007 row 19). The types here are the parts of src/json.cyr: every kind of
field 1.1.0's types have, and a few whole types, whose codecs tests/parity_json.cyr writes out until their modules land. Each later
type joins with its module. (tara 2.1.0's emit/json.py, for falak's types.)
"""
import random

import golden as G
import mpfr_ref as M
from emit import jsonread as JR
from model import jsontext as J
from truth import cases as T

TYPES = ["OrbitalElements", "Geodetic", "StateVector", "PlanetaryPosition", "LunarPosition", "RiseTransitSet", "EclipseInfo", "EclipseState", "AtmosphereParams", "LagrangePoints", "ImpulsiveBurn", "ScheduledBurn", "ManeuverPlan", "LowThrustTransfer", "HohmannTransfer", "BiEllipticTransfer", "PlaneChange", "CombinedManeuver", "LambertSolution", "Body", "AdaptiveOptions", "LambertMultiRev", "Planet", "Integrator", "OpeningCriterion", "MeanElements", "System", "OrbitPath", "CelestialBody", "PlanetaryPositions", "TransferTrajectory", "GroundTrack"]
def system(rng):
    """A system that is valid: one to four bodies."""
    place = lambda: [rng.choice((0.0, -0.0, rng.uniform(-1e11, 1e11), 5e-324)) for _ in range(3)]
    mu = lambda: rng.choice((None, M.pow(10.0, rng.uniform(5, 20))))
    return [[[place(), place(), M.pow(10.0, rng.uniform(-3, 31)), mu()] for _ in range(rng.randrange(1, 5))], rng.choice((0.0, -0.0, 1e6, 4.0))]


SAMPLED = {"OrbitalElements": lambda rng: list(T.any_conic(rng)), "System": system}          # a type whose reader refuses most values drawn at random
KINDS = ["[f64;3]", "Option<f64>", "bool", "Vec<f64>", "Vec<[f64;3]>", "Vec<[f64;2]>", "Vec<u32>"]
F64_EDGES = [0.0, -0.0, 1.0, -1.0, 0.1, 6378137.0, 1e15, 1e16, 1.5e16, 123456789012345680.0, 1e-5, 1e-6, 9.999e-6, 5e-324, -5e-324,
             2.2250738585072014e-308, 1.7976931348623157e308, float("nan"), float("inf"), float("-inf"), 2.0 ** 53, 0.1 + 0.2]
TEXTS = ["", "Earth", 'quote " and \\ slash /', "\b\t\n\f\r", "\x00\x01\x1f\x7f", "فلك ★ 𝒯", "a" * 300, "\\u0041", "e\u0301"]
NUMBERS = """0 -0 0.0 -0.0 1 -1 10 1.0 1.5 0.1 -2.5e3 1e5 1E5 1e+5 1E-05 1e00005 0e5 0.000e-400 1e-400 -1e-400 5e-324 2e-324 3e-324
1.7976931348623157e308 1.7976931348623158e308 1.7976931348623159e308 1e308 1e309 -1e309 1e400 1e2147483647 1e2147483648
1e-2147483649 1e99999999999 0e99999999999 9007199254740993 9007199254740992.99999999999999999999 9223372036854775807
9223372036854775808 -9223372036854775808 -9223372036854775809 18446744073709551615 18446744073709551616 18446744073709550593
123456789012345678901234567890 0.30000000000000004 0.1000000000000000055511151231257827021181583404541015625
2.2250738585072011e-308 2.2250738585072014e-308 4.9406564584124654e-324 2.4703282292062328e-324 2.4703282292062327e-324
8.5 8.50 00 01 -01 1. .5 1.e5 1e 1e+ 1.5e- + +1 - -- -a 0x10 1_000 1,5 1f 1.5.5 1e5.5 NaN Infinity -Infinity inf nan null
true false "1" [1] {} {"a":1} 1a 1} 1] 1, 1:2""".split()
BLANKS = [b"", b" ", b" 1 ", b"\t1\n", b"\r\n1\r\n", b"\x0b1", b"\x0c1", b"1\x00", b"\xef\xbb\xbf1", b"\xc2\xa01", b"1 2", b"- 1", b"1 .5",
          b"1\xff", b"nul", b"nulll", b"/**/1", b"1//"]
BYTES = """0 1 9 10 99 100 255 4294967295 4294967296 -1 -0 0.0 1.0 1e2 2.55e2 007 00 "5" null true [5] 65536 9223372036854775807
18446744073709551615 18446744073709551616 -9223372036854775809 4294967296""".split()
STRINGS = [rb'""', rb'"abc"', rb' "a" ', rb'"\"\\\/\b\f\n\r\t"', rb'"\u0041\u00e9\u20AC\uFfFf"', rb'"\ud83d\ude00"', rb'"\uD83D\uDE00x"',
           rb'"\u0000"', rb'"\ud800"', rb'"\ud800x"', rb'"\ud800\n"', rb'"\ud800\u0041"', rb'"\ud800\ud800"', rb'"\udc00"', rb'"\udc00\ud800"',
           rb'"\u12"', rb'"\u123g"', rb'"\U0041"', rb'"\x41"', rb'"\a"', rb'"\0"', b'"\\', b'"', b'"abc', rb'"\"', b'"a\tb"', b'"a\nb"',
           b'"a\x00b"', b'"a\x1fb"', b'"a\x7fb"', '"فلك ★ 𝒯"'.encode(), b'"\xff"', b'"\xc3"', b'"\xc0\x80"', b'"\xed\xa0\x80"',
           b'"\xf4\x90\x80\x80"', b'"\xf0\x9f\x98"', b"'abc'", b"abc", b"null", b"1", b'["a"]', b'{"a":"b"}', b'"a" "b"', b'"a",']
COUNTS = "0 4294967295 9223372036854775807 9223372036854775808 18446744073709551615 18446744073709551616 -1 1.0".split()
EXTRA = ['"x":1', '"x":1,"x":2', '"x":{"mass":3}', '"x":{"a":1,"a":2}', '"x":[1,[2,{"b":null}],"c",true,false]', '"x":1e400', '"x":-1e999999999999',
         '"x":"\\ud800"', '"x":["\\udc00\\ud800"]', '"x":{"\\ud800":1}', '"\\ud800":1', '"x":"\\u00"', '"x":"a\tb"', '"x":01', '"x":[1,]', '"x":',
         '"x"', 'x:1', '"":0', '"Mass":9', '"mass ":9', '"mas\\u0073":9', '"mass\\u0000":9', '"x":tru', '"x":nan', f'"x":{"[" * 126}{"]" * 126}', f'"x":{"[" * 127}{"]" * 127}',
         f'"x":{"[" * 128}{"]" * 128}', f'"x":{"[" * 300}1{"]" * 300}', f'"x":{"[" * 128}{"]" * 127}']


def body_docs():
    """Documents of every form serde_derive's visitor tells apart, on a Body: vectors, a number and an Option at the end."""
    parts = ['"position":[1.5,2.5,-3.5]', '"velocity":[0.0,7500.0,1e-3]', '"mass":5.972e24', '"mu":398600441800000.0']
    doc = lambda p: ("{" + ",".join(p) + "}").encode()
    arr = lambda r: ("[" + ",".join(r) + "]").encode()
    row = [p.split(":", 1)[1] for p in parts]
    out = [doc(parts), doc(parts[::-1]), (" { " + " , ".join(p.replace(":", " : ", 1) for p in parts) + " } ").encode(), arr(row)]
    out += [doc(parts[:k] + parts[k + 1:]) for k in range(4)] + [arr(row[:n]) for n in range(4)] + [arr(row[:3] + ["null"]), arr(row + ["null"])]
    out += [x for e in EXTRA for x in (doc(parts + [e]), doc([e] + parts))] + [doc(parts + [p]) for p in parts] + [doc(parts + ['"mu":null'])]
    out += [arr(row)[:-1] + b",]", arr(row)[:-1], doc(parts)[:-1], doc(parts)[:-1] + b",}", doc(parts) + b"1", b"{}", b"[]", b"null", b"1", b'"G"',
            b"", b"{", b"[", b"{,}", doc([p.replace(":", "=", 1) for p in parts]), doc(parts).replace(b",", b";", 1),
            doc(parts).replace(b'"mass"', b"mass"), b"[" + doc(parts) + b"]"]
    return out


def type_docs(ty, rng):
    """Documents of a type: values written, then for a struct each field missing, `null`, twice and of a wrong kind, and the array form."""
    if ty in J.ENUMS:
        names = J.ENUMS[ty]
        docs = [f'"{v}"' for v in names] + [f'{{"{v}":null}}' for v in names]
        docs += [f'"{names[0].lower()}"', f'"{names[-1]}x"', '""', "0", "null", f'["{names[0]}"]', f'{{"{names[0]}":0}}', "{}", ' { "Mars" : null } ',
                 f'{{"{names[0]}":null,"{names[1]}":null}}', f'{{"{names[0]}":null,"{names[0]}":null}}', '{"Pluto":null}', '"Mars\\u0000"', '"Mars\\u0000Jupiter"',
                 '{"Mars\\u0000":null}']
        return [d.encode() for d in docs], mutations([d.encode() for d in docs[:len(names)]], rng, 30)
    number = lambda: M.from_bits(rng.getrandbits(64)) if rng.random() < 0.2 else M.pow(10.0, rng.uniform(-12, 12))
    docs, rows = [], []
    for _ in range(8):
        value = SAMPLED[ty](rng) if ty in SAMPLED else J.sample(ty, rng, number)
        rows.append([J.text(t, x)[0] for (_, t, _), x in zip(J.STRUCTS[ty], value)])
        docs.append(J.text(ty, value)[0])
    parts = [f'"{n}":{x}' for (n, _, _), x in zip(J.STRUCTS[ty], rows[0])]
    obj, arr = lambda p: "{" + ",".join(p) + "}", lambda p: "[" + ",".join(p) + "]"
    docs += [obj(parts[::-1]), obj(parts + ['"unknown":[1,{"a":null}]']), arr(rows[1] + ["0"])] + [arr(rows[1][:n]) for n in range(len(parts) + 1)]
    for k, (n, t, _) in enumerate(J.STRUCTS[ty]):
        swap = lambda x: obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:])
        docs += [obj(parts[:k] + parts[k + 1:]), obj(parts + [parts[k]]), *map(swap, ("null", "true", "0", "-1", "1.5", '"1"', "{}", "[]"))]
        if t[0] == "[":
            docs += map(swap, ("[1]", "[1,2]", "[1,2,3]", "[1,2,3,4]", "[1,2,null]", '[1,"2",3]', "[1,2,3,]", "[[1],2,3]", "[1,2,1e999]"))
        if t == "Vec<(usize,f64)>":
            docs += map(swap, ("[[1,2.5,3]]", "[[1]]", "[[1.5,2]]", "[[-1,2]]", "[[0,null]]", '[["0",1]]', "[[0,1],[2]]", "[[0,1],[9223372036854775807,2]]", "[[9223372036854775808,2]]", "[[18446744073709551616,2]]", '[{"0":1,"1":2}]'))
        if t.startswith("Vec<"):
            docs += map(swap, ("[[]]", "[{}]", "[null]", "[1]", x[:-1] + ",null]" if (x := rows[0][k]) != "[]" else "[[[]]]"))
    docs = [d.encode() for d in docs]
    return docs, mutations(docs[:8], rng, 60)


def system_docs():
    """Systems whose values the reader refuses, or lets through, one at a time."""
    body = '{"position":[7e6,0,0],"velocity":[0,7546.0,0],"mass":%s,"mu":%s}'
    whole = lambda mass="1.0", mu="null", eps="0.0", more="": f'{{"bodies":[{body % ("5.972e24", "3.986004418e14")},{body % (mass, mu)}{more}],"softening_sq":{eps}}}'
    docs = [whole(), whole(mass="-1.0"), whole(mass="0"), whole(mass="-0.0"), whole(mass="5e-324"), whole(mu="0.0"), whole(mu="-4e14"), whole(mu="4e14"), whole(eps="-1.0"), whole(eps="4.0"),
            whole(eps="-0.0"), whole(mass="-1.0", eps="-1.0"), whole(more=",null"), whole(more=",[[1,2,3],[4,5,6],7]"), whole(more=",[[1,2,3],[4,5,6],7,null]"), '{"bodies":[],"softening_sq":0.0}',
            '{"bodies":null,"softening_sq":0.0}', '{"bodies":{},"softening_sq":0.0}', whole(mass="1e400"), whole(mu='"4e14"')]
    return [d.encode() for d in docs]


def mutations(docs, rng, n):
    """`n` documents, each one of `docs` with one to three bytes changed, dropped, doubled or inserted."""
    out = []
    for _ in range(n):
        d = bytearray(rng.choice(docs))
        for _ in range(rng.choice((1, 1, 1, 2, 3))):
            at = rng.randrange(len(d))
            what = rng.randrange(4)
            if what == 0:
                d[at] = rng.choice(b'{}[]:,"\\ntrue0123456789.eE+-_aM \t\x1f\xc3')
            elif what == 1 and len(d) > 1:
                del d[at]
            elif what == 2:
                d.insert(at, d[at])
            else:
                d.insert(at, rng.choice(b'{}[]:,"\\0123456789.eE+- \n'))
        out.append(bytes(d))
    return out


def random_number(rng):
    """A number's text: any digits, point and exponent, with the short forms of doubles among them."""
    if rng.random() < 0.3:
        x = M.from_bits(rng.getrandbits(64))
        return G.serde_text(x)
    t = rng.choice(("", "-")) + str(rng.getrandbits(rng.choice((4, 20, 53, 54, 63, 64, 65, 120))))
    if rng.random() < 0.6:
        t += "." + "".join(rng.choice("0123456789") for _ in range(rng.choice((1, 3, 17, 40))))
    if rng.random() < 0.5:
        t += rng.choice("eE") + rng.choice(("", "+", "-")) + str(rng.choice((0, 1, 5, 22, 23, 290, 308, 320)))
    return t


def read_row(m, ty, doc):
    """One document of type `ty`, as the port answers it."""
    fn = f"serde_json::from_str<{ty}>"
    try:
        v, mapped = JR.read(ty, doc)
    except JR.Refused:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")])
        return
    if mapped:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")], "1.x reads it: " + ", ".join(sorted(mapped)))
        return
    m.row(fn, "A", [G.s(doc)], [G.f(v) if ty == "f64" else G.i(v) if ty in J.INTS else G.s(v if ty == "String" else J.text(ty, v)[0])])


def emit():
    JR.self_checks()
    m = G.Module("json")
    rng = random.Random(4104)
    for x in F64_EDGES + [M.from_bits(rng.getrandbits(64)) for _ in range(300)]:
        m.row("serde_json::to_string<f64>", "A", [G.f(x)], [G.s(G.serde_text(x))])
    for t in TEXTS + [chr(c) for c in range(129)]:
        m.row("serde_json::to_string<String>", "A", [G.s(t)], [G.s(J.string(t))])
    for doc in [t.encode() for t in NUMBERS] + BLANKS + [random_number(rng).encode() for _ in range(600)]:
        read_row(m, "f64", doc)
    for ty in ("u32", "usize"):
        for doc in [t.encode() for t in BYTES + COUNTS]:
            read_row(m, ty, doc)
    for doc in STRINGS:
        read_row(m, "String", doc)
    number = lambda: M.from_bits(rng.getrandbits(64)) if rng.random() < 0.2 else M.pow(10.0, rng.uniform(-12, 12))
    for ty in KINDS:
        docs = [J.text(ty, J.sample(ty, rng, number))[0].encode() for _ in range(12)]
        docs += [b"null", b"true", b"false", b"[]", b"[1]", b"[1,2]", b"[1,2,3]", b"[1,2,3,4]", b"[1,null,3]", b"[[1,2],[3,4]]", b"[[1,2,3],[4,5,6]]", b"[[1,2,3],[4,5]]",
                 b"[[1,2,3],4]", b"[[]]", b"{}", b"0", b'"1"', b"[1.5]", b"[-1]", b"[4294967295,4294967296]", b"[1,]", b"[1 2]", b" [ 1 , 2 , 3 ] ", b"[[1,2,3],[4,5,1e999]]"]
        for doc in docs + mutations(docs[:12], rng, 40):
            read_row(m, ty, doc)
    docs = body_docs()
    for doc in docs + mutations(docs[:4], rng, 400):
        read_row(m, "Body", doc)
    for doc in system_docs():
        read_row(m, "System", doc)
    for ty in TYPES:
        for doc in sum(type_docs(ty, random.Random(ty)), []):
            read_row(m, ty, doc)
    return m
