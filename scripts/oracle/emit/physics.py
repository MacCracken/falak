"""The golden modules of the numeric functions, one a Rust file, and the dispatcher that replays them (tests/parity_fns.cyr).

A function is one line of `FNS`: its Rust name, the port's, what it takes and gives, its class (port plan §6.1) and its model. `ins`
has a letter an argument: f an f64, i an integer; and for a record passed by pointer, E the six elements, S a state vector, V a vector and G a place. `outs` has a
letter a cell of the result, f or i, after how it is given: nothing for a returned number, `=` for a returned pair or triple, `>` for an
out-pointer, and `!` for an out-pointer of a function that can fail, which returns a code; a refusal's row holds the error's variant and
its Display text.

The arguments are the truth gate's own samples (truth/cases.py), so the formula that a row holds the port to has been held to the
exact value on arguments like it; and `EDGES`, the branch points of port plan §6.1 on both sides, with what no formula makes.
"""
import itertools
import math
import random
from typing import Callable, NamedTuple

import golden as G
from emit import error
from model import frame, kepler, orbit
from model.num import FalakError
from truth import cases as T


class Fn(NamedTuple):
    rust: str
    port: str
    ins: str
    outs: str
    cls: str
    model: Callable


def el(fn):
    return lambda e: fn(e)


FNS = [
    Fn("orbit::OrbitalElements::new", "falak_orbital_elements_new", "ffffff", "!ffffff", "C", orbit.new),
    Fn("orbit::OrbitalElements::periapsis", "falak_orbital_elements_periapsis", "E", "f", "B", orbit.periapsis),
    Fn("orbit::OrbitalElements::apoapsis", "falak_orbital_elements_apoapsis", "E", "f", "B", orbit.apoapsis),
    Fn("orbit::OrbitalElements::semi_latus_rectum", "falak_orbital_elements_semi_latus_rectum", "E", "f", "B", orbit.semi_latus_rectum),
    Fn("orbit::OrbitalElements::is_elliptical", "falak_orbital_elements_is_elliptical", "E", "i", "A", orbit.is_elliptical),
    Fn("orbit::OrbitalElements::is_circular", "falak_orbital_elements_is_circular", "E", "i", "A", orbit.is_circular),
    Fn("orbit::OrbitalElements::is_parabolic", "falak_orbital_elements_is_parabolic", "E", "i", "A", orbit.is_parabolic),
    Fn("orbit::OrbitalElements::is_hyperbolic", "falak_orbital_elements_is_hyperbolic", "E", "i", "A", orbit.is_hyperbolic),
    Fn("kepler::orbital_period", "falak_orbital_period", "ff", "!f", "B", kepler.orbital_period),
    Fn("kepler::mean_motion", "falak_mean_motion", "ff", "!f", "B", kepler.mean_motion),
    Fn("kepler::vis_viva", "falak_vis_viva", "fff", "!f", "B", kepler.vis_viva),
    Fn("kepler::solve_kepler_elliptic", "falak_solve_kepler_elliptic", "ff", "!f", "D", kepler.solve_kepler_elliptic),
    Fn("kepler::solve_kepler_hyperbolic", "falak_solve_kepler_hyperbolic", "ff", "!f", "D", kepler.solve_kepler_hyperbolic),
    Fn("kepler::x_minus_sin", "_falak_x_minus_sin", "f", "f", "C", kepler.x_minus_sin),
    Fn("kepler::sinh_minus_x", "_falak_sinh_minus_x", "f", "f", "C", kepler.sinh_minus_x),
    Fn("kepler::eccentric_to_true_anomaly", "falak_eccentric_to_true_anomaly", "ff", "f", "C", kepler.eccentric_to_true_anomaly),
    Fn("kepler::true_to_eccentric_anomaly", "falak_true_to_eccentric_anomaly", "ff", "f", "C", kepler.true_to_eccentric_anomaly),
    Fn("kepler::eccentric_to_mean_anomaly", "falak_eccentric_to_mean_anomaly", "ff", "f", "C", kepler.eccentric_to_mean_anomaly),
    Fn("kepler::mean_to_true_anomaly", "falak_mean_to_true_anomaly", "ff", "!f", "D", kepler.mean_to_true_anomaly),
    Fn("kepler::true_to_mean_anomaly", "falak_true_to_mean_anomaly", "ff", "f", "C", kepler.true_to_mean_anomaly),
    Fn("kepler::hyperbolic_to_true_anomaly", "falak_hyperbolic_to_true_anomaly", "ff", "f", "C", kepler.hyperbolic_to_true_anomaly),
    Fn("kepler::true_to_hyperbolic_anomaly", "falak_true_to_hyperbolic_anomaly", "ff", "f", "C", kepler.true_to_hyperbolic_anomaly),
    Fn("kepler::radius_at_true_anomaly", "falak_radius_at_true_anomaly", "fff", "f", "C", kepler.radius_at_true_anomaly),
    Fn("kepler::elements_to_state", "falak_elements_to_state", "Ef", "!ffffff", "C", kepler.elements_to_state),
    Fn("kepler::state_to_elements", "falak_state_to_elements", "Sf", "!ffffff", "C", kepler.state_to_elements),
    Fn("frame::perifocal_to_eci", "falak_perifocal_to_eci", "Vfff", ">fff", "C", frame.perifocal_to_eci),
    Fn("frame::eci_to_perifocal", "falak_eci_to_perifocal", "Vfff", ">fff", "C", frame.eci_to_perifocal),
    Fn("frame::eci_to_ecef", "falak_eci_to_ecef", "Vf", ">fff", "C", frame.eci_to_ecef),
    Fn("frame::ecef_to_eci", "falak_ecef_to_eci", "Vf", ">fff", "C", frame.ecef_to_eci),
    Fn("frame::inertial_to_rotating", "falak_inertial_to_rotating", "Vf", ">fff", "C", frame.inertial_to_rotating),
    Fn("frame::rotating_to_inertial", "falak_rotating_to_inertial", "Vf", ">fff", "C", frame.rotating_to_inertial),
    Fn("frame::ecef_to_geodetic", "falak_ecef_to_geodetic", "V", "!fff", "D", frame.ecef_to_geodetic),
    Fn("frame::geodetic_to_ecef", "falak_geodetic_to_ecef", "G", ">fff", "C", frame.geodetic_to_ecef),
    Fn("frame::precession_angles", "falak_precession_angles", "f", "=fff", "B", frame.precession_angles),
    Fn("frame::precess_j2000_to_date", "falak_precess_j2000_to_date", "Vf", ">fff", "C", frame.precess_j2000_to_date),
    Fn("frame::precess_date_to_j2000", "falak_precess_date_to_j2000", "Vf", ">fff", "C", frame.precess_date_to_j2000),
    Fn("frame::nutation", "falak_nutation", "f", "=ff", "C", frame.nutation),
    Fn("frame::nutation_iau1980", "falak_nutation_iau1980", "f", "=ff", "C", frame.nutation_iau1980),
    Fn("frame::mean_obliquity", "falak_mean_obliquity", "f", "f", "B", frame.mean_obliquity),
    Fn("frame::true_obliquity", "falak_true_obliquity", "f", "f", "C", frame.true_obliquity),
    Fn("frame::equation_of_equinoxes", "falak_equation_of_equinoxes", "f", "f", "C", frame.equation_of_equinoxes),
]
RECORDS = {"E": (6, orbit.OrbitalElements), "S": (6, lambda *c: T.SV(c)), "V": (3, lambda *c: c), "G": (3, frame.Geodetic)}          # a record argument: its cells, and the model's type


# ── arguments ───────────────────────────────────────────────────────────────────────────────────────────────────────

NAN, INF, PI, TAU = math.nan, math.inf, math.pi, 2 * math.pi


def about(x):
    """x and the doubles on either side."""
    return [math.nextafter(x, -INF), x, math.nextafter(x, INF)]


WILD = [NAN, INF, -INF, 5e-324, 1.7976931348623157e308, -1.7976931348623157e308]
ECC = [0.0, -0.0, -0.1, 0.5, *about(1e-10), *about(1.0 - 1e-10), *about(1.0), *about(1.0 + 1e-10), 2.0, 1e10, NAN, INF]
ANGLE = [0.0, -0.0, 5e-324, 1e-300, -1e-60, 1e-40, 1e-27, -1e-15, 1e-9, *about(PI / 2), *about(PI), *about(-PI), *about(TAU), -1e-20, -1.0, 2 * TAU, 3 * PI, -5 * PI, 1e6, 1e15, 1e300, NAN, INF, -INF]
CONIC = [(7e6, 0.1), (7e6, 0.0), (-2e7, 1.5), (14e6, 1.0), (-7e6, 0.1), (2e7, 1.5), (-14e6, 1.0), (0.0, 0.5), (0.0, 1.0), (0.0, 1.5), (7e6, -0.1),
         (1.4e17, 1.0 - 5e-11), (-1.4e17, 1.0 + 5e-11), *((7e6, e) for e in about(1e-10)), (7e6, math.nextafter(1.0, 0.0)), (-7e6, math.nextafter(1.0, 2.0))]


def elements_edges():
    out = [(a, e, 0.5, 1.0, 0.5, 0.8) for a, e in CONIC]
    out += [(7e6, 0.1, i, 1.0, 0.5, 0.8) for i in (0.0, -0.0, 5e-324, -5e-324, -0.1, PI / 2, *about(PI), 4.0)]
    for e in (1.0, math.nextafter(1.0, 2.0), 1.5, 2.0, 100.0):                  # the asymptotes, on both sides
        for nu in (*about(math.acos(-1.0 / e)), *about(-math.acos(-1.0 / e)), PI, -PI, TAU, 3.0):
            out.append((7e6 if e == 1.0 else -7e6, e, 0.5, 1.0, 0.5, nu))
    for k in range(6):                                                           # each element a NaN or an infinity, the first named
        for x in (NAN, INF, -INF):
            out.append(tuple(x if j == k else v for j, v in enumerate((7e6, 0.1, 0.5, 1.0, 0.5, 0.8))))
    return out + [(7e6, NAN, 0.5, INF, 0.5, -INF)]


EDGES = {
    "orbit::OrbitalElements::new": elements_edges(),
    "kepler::orbital_period": [*itertools.product([7e6, 0.0, -0.0, -1.0, *WILD, 1e-200, 1e150], [3.986004418e14, 0.0, -1.0, *WILD])],
    "kepler::vis_viva": [*itertools.product([7e6, 2e7, *about(1.4e7), 0.0, -1.0, NAN, INF, 5e-324], [7e6, -7e6, 0.0, -0.0, NAN, INF, 5e-324], [3.986004418e14, 0.0, NAN])],
    # then four where the solver's step tolerance decides, which one sample in 15,000 shows
    "kepler::solve_kepler_elliptic": [*itertools.product(ANGLE, ECC), (0.033250356995358894, 0.9999996712018726), (0.03455567432493611, 0.9997216381067122),
                                      (3.14159265358694, 1.0131503688779555e-11), (3.141592653626529, 3.7030098612987316e-11)],
    "kepler::solve_kepler_hyperbolic": [*itertools.product([*ANGLE, -1e6, 709.0, 1e17, 1.7976931348623157e308], ECC)],
    "kepler::x_minus_sin": [(x,) for x in (*about(0.5), *about(-0.5), 0.0, -0.0, 5e-324, 1e-110, 1e-100, PI, 1e300, NAN, INF, -INF)],
    "kepler::eccentric_to_true_anomaly": [*itertools.product(ANGLE, ECC)],
    "kepler::radius_at_true_anomaly": [*itertools.product([7e6, -7e6, 0.0, INF], ECC, [0.0, *about(PI), 1.0, 2.0, NAN, INF])],
}
MU = 3.986004418e14


def state_edges():
    """States on both sides of every threshold of state_to_elements, at every orientation that has a convention, and what it refuses."""
    out = []
    for e in (0.0, 0.9e-10, 1.1e-10, 0.1, 1.0 - 1.1e-10, 1.0 - 0.9e-10, 1.0, 1.0 + 0.9e-10, 1.0 + 1.1e-10, 1.5):
        for i in (0.0, 0.9e-12, 1.1e-12, 0.5, PI / 2, PI - 1.1e-12, PI - 0.9e-12, PI):
            for raan, argp, nu in ((0.0, 0.0, 0.0), (1.0, 4.0, 2.0), (4.0, 1.0, -0.7)):
                a = 7e6 if e == 1.0 else 7e6 / (1.0 - e)
                s = kepler.elements_to_state(orbit.OrbitalElements(a, e, i, raan, argp, nu), MU)
                out.append((*s.position, *s.velocity, MU))
    good = (7e6, 1e5, -2e5, 10.0, 7500.0, 300.0)
    out += [tuple(x if j == k else v for j, v in enumerate((*good, MU))) for k in range(7) for x in (NAN, INF, -INF)]
    out += [(*good, 0.0), (*good, -1.0), (0.0, 0.0, 0.0, 1.0, 2.0, 3.0, MU), (1e-31, 0.0, 0.0, 0.0, 1.0, 0.0, MU), (2e-30, 0.0, 0.0, 0.0, 1.0, 0.0, MU)]
    out += [(7e6, 0.0, 0.0, 1000.0, 0.0, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 0.0, 0.0, MU), (7e6, 0.0, 0.0, 1000.0, 1e-11, 0.0, MU), (7e6, 0.0, 0.0, 1000.0, 2e-11, 0.0, MU)]
    out += [(1e200, 0.0, 0.0, 0.0, 1e200, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 1e150, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 1e160, 1e160, 1e-300), (1e-20, 0.0, 0.0, 0.0, 1e-20, 0.0, 1e300)]
    # sizes at which the energy underflows: the a it gives is an infinity, or of the other kind of orbit than e says
    out += [(x, 0.0, 0.0, 0.0, vy, 0.0, mu) for x, vy, mu in (
        (3.87556565058738e+95, 3.439390467863417e-163, 1.525198077456249e-229), (2.8416541715551046e+94, 6.124401305713543e-163, 4.791582976142641e-231),
        (1.1260869022147235e+100, 4.944286922251503e-162, 1.3816733386648215e-223), (1.766535501656474e+116, 2.5009898700644097e-162, 5.408399605231998e-208))]
    # escape speed to the last bit, where the energy's sign and e's disagree (1.0.1's regression)
    return out + [(-27200434.69954179, 30393822.385673143, 0.0, -3788.3544363823057, -2278.910278183557, 0.0, MU)]


ASYMPTOTE = ((10.52906270510444, 1.6659149090819014), (9.301195759169275, 1.6785175946762985), (1.0265089428867356, 2.913837136730227))     # 1 + e cos ν is 0
EDGES["kepler::elements_to_state"] = [(*v, MU) for v in elements_edges()] + [(-7e6, e, 0.5, 1.0, 0.5, nu, MU) for e, nu in ASYMPTOTE] + [(7e6, 0.1, 0.5, 1.0, 0.5, 0.8, mu) for mu in (0.0, -1.0, NAN, INF, 5e-324)]
EDGES["kepler::state_to_elements"] = state_edges()
EDGES["kepler::mean_motion"] = EDGES["kepler::orbital_period"]
EDGES["kepler::mean_to_true_anomaly"] = EDGES["kepler::solve_kepler_elliptic"][::3]
EDGES["kepler::sinh_minus_x"] = EDGES["kepler::x_minus_sin"] + [(x,) for x in (*about(710.4758600739439), 5.0)]
for _n in ("true_to_eccentric", "eccentric_to_mean", "true_to_mean", "hyperbolic_to_true", "true_to_hyperbolic"):
    EDGES[f"kepler::{_n}_anomaly"] = EDGES["kepler::eccentric_to_true_anomaly"][::2]
VECTORS = [(7e6, 0.0, 0.0), (0.0, 7e6, 0.0), (0.0, 0.0, 7e6), (-7e6, 3e6, 1e6), (0.0, 0.0, 0.0), (-0.0, 0.0, -0.0), (1e300, -1e300, 1.0), (5e-324, 1.0, -5e-324),
           (NAN, 1.0, 2.0), (1.0, INF, 2.0)]
DATES = [2451545.0, *about(2451545.0), 0.0, 2400000.5 + 53736.0, 2446895.5, 2415020.0, 2488070.0, 2451545.0 + 36525.0, 1e7, -1e6, 1e15, 1e300, NAN, INF, -INF]
POLE = 6356752.314245179
EDGES |= {
    **{f"frame::{n}": [(*v, a, i, w) for v in VECTORS for a, i, w in ((0.0, 0.0, 0.0), (0.0, PI / 2, 0.0), (1.2, 0.8, 0.5), (-0.0, PI, TAU), (NAN, 0.8, 0.5), (1.2, INF, 0.5))]
       for n in ("perifocal_to_eci", "eci_to_perifocal")},
    **{f"frame::{n}": [(*v, a) for v in VECTORS for a in (0.0, -0.0, PI / 2, PI, TAU, 1.5, 1e6, NAN, INF)]
       for n in ("eci_to_ecef", "ecef_to_eci", "inertial_to_rotating", "rotating_to_inertial")},
    **{f"frame::{n}": [(d,) for d in DATES] for n in ("precession_angles", "nutation", "nutation_iau1980", "mean_obliquity", "true_obliquity", "equation_of_equinoxes")},
    **{f"frame::{n}": [(*v, d) for v in VECTORS for d in (2451545.0, 2462088.69, 1e7, NAN)] for n in ("precess_j2000_to_date", "precess_date_to_j2000")},
    "frame::ecef_to_geodetic": [*VECTORS, (6378137.0, 0.0, 0.0), (-6378137.0, 0.0, 0.0), (-6378137.0, -0.0, 0.0), (0.0, 0.0, POLE), (0.0, 0.0, -POLE), (1e-31, 0.0, 1e-31),
                                (1e-31, 0.0, 1.1e-30), *((x, 0.0, 0.0) for x in about(1e-30)), *((0.0, 0.0, z) for z in about(-1e-30)), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 1.0, 1.0),
                                (42000.0, 0.0, 1e-3), (42000.0, 0.0, 100.0), (100.0, 0.0, 42000.0), (1e200, 1.0, 1.0), (1.0, 2.0, NAN), (1.0, 2.0, -INF),
                                *((10.0 ** k, 0.0, s * POLE) for k in range(-12, 5) for s in (1.0, -1.0)), *((6378137.0, 0.0, 10.0 ** k) for k in range(-12, 5, 2))],
    "frame::geodetic_to_ecef": [(la, lo, h) for la in (0.0, -0.0, PI / 2, -PI / 2, 0.7, NAN) for lo in (0.0, PI, -1.3, INF) for h in (0.0, 35786e3, -7e6, INF)],
}
SAMPLES = {c.name: c.sample for c in T.CASES}


def sample(fn, rng):
    """One set of flat arguments as the truth gate draws them."""
    if fn.rust == "orbit::OrbitalElements::new":
        return T.any_conic(rng)
    if fn.ins == "E":
        return T.any_conic(rng)
    return SAMPLES[fn.rust.replace("::", ".")](rng)


# ── rows ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def call(fn, flat):
    """The model's answer to flat arguments, as a list of cells."""
    args, k = [], 0
    for kind in fn.ins:
        width, make = RECORDS.get(kind, (1, None))
        args.append(make(*flat[k:k + width]) if make else flat[k])
        k += width
    assert k == len(flat), (fn.rust, flat)
    return spread(fn.model(*args))


def spread(x):
    return [c for y in x for c in spread(y)] if isinstance(x, (tuple, list)) else [x]


def token(kind, x):
    return G.i(x) if kind == "i" else G.f(x)


def module(name):
    """The golden module of one Rust file."""
    m = G.Module(name)
    for fn in (f for f in FNS if f.rust.split("::")[0] == name):
        rng = random.Random(fn.rust)
        kinds = "".join("f" * RECORDS[k][0] if k in RECORDS else k for k in fn.ins)
        outs = fn.outs.lstrip("!>=")
        edges = EDGES.get(fn.rust) or [a for a in EDGES["orbit::OrbitalElements::new"] if not any(map(math.isnan, a))][:18]
        for flat in [*edges, *(sample(fn, rng) for _ in range(150))]:
            ins = [token(k, x) for k, x in zip(kinds, flat, strict=True)]
            try:
                got = call(fn, flat)
            except FalakError as e:
                if fn.outs[0] != "!":
                    raise
                m.row(fn.rust, fn.cls, ins, error.refusal(e))
                continue
            m.row(fn.rust, fn.cls, ins, [token(k, x) for k, x in zip(outs, got, strict=True)])
    return m


MODULES = [lambda name=name: module(name) for name in dict.fromkeys(f.rust.split("::")[0] for f in FNS)]


# ── tests/parity_fns.cyr ────────────────────────────────────────────────────────────────────────────────────────────

def parity_fns(mark):
    most = 0                                                                         # the cells that an f64 argument comes from
    for f in FNS:
        k = 0
        for kind in f.ins:
            k += RECORDS.get(kind, (1,))[0]
            most = max(most, k) if kind == "f" else most
    cells = max(len(f.outs.lstrip("!>=")) for f in FNS)
    lines = [mark, "#", "# The replay's calls of the numeric functions (scripts/oracle/emit/physics.py), for tests/parity.tcyr.", "",
             "# Calls the function that the `n` bytes at `p` name on the row's inputs and records what it gives: 1, or 0 for no such",
             "# function. One that can fail starts with 7.0 in each cell of its output, which a refusal has to leave.",
             "fn _par_fn(p, n, err: *FalakError, text: *FalakBuf): i64 {", f"    var out: f64[{cells}];", "    var in_at = &_par_in_val;", "    var k = 0;",
             f"    while (k < {cells}) {{", "        out[k] = 7.0;", "        k = k + 1;", "    }",
             *(f"    var x{k}: f64 = load64(in_at + {8 * k});" for k in range(most))]
    for f in FNS:
        args, k = [], 0
        for kind in f.ins:
            args.append(f"in_at + {8 * k}" if kind in RECORDS else f"x{k}" if kind == "f" else f"load64(in_at + {8 * k})")
            k += RECORDS.get(kind, (1,))[0]
        lines.append(f'    if (_par_eq(p, n, "{f.rust}") == 1) {{')
        if f.outs[0] == "!":
            lines += [f"        var code = {f.port}(&out, {', '.join(args)}, err);", f'        return 1 + _par_got_code(code, &out, "{f.outs[1:]}", err, text);']
        elif f.outs[0] == ">":
            lines += [f"        {f.port}(&out, {', '.join(args)});", f'        return 1 + _par_got_code(FALAK_ERR_NONE, &out, "{f.outs[1:]}", err, text);']
        elif f.outs[0] == "=":
            names = [f"y{j}" for j in range(len(f.outs) - 1)]
            lines += [f"        var {', '.join(names)} = {f.port}({', '.join(args)});", "        return 1 + " + " + ".join(f"_par_got_f({y})" for y in names) + ";"]
        else:
            lines.append(f"        return 1 + {'_par_got(105, ' if f.outs == 'i' else '_par_got_f('}{f.port}({', '.join(args)}));")
        lines.append("    }")
    return "\n".join(lines + ["    return 0;", "}"]) + "\n"
