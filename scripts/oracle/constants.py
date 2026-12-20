"""Probe P3: every constant, table and polynomial of falak 1.1.0 against its published source (port plan §5).

    python3 -I -B scripts/oracle/constants.py --check .     # the audit: nothing differs but the listed changes
    python3 -I -B scripts/oracle/constants.py --list        # the same as Markdown tables, for port-parity.md
    python3 -I -B scripts/oracle/constants.py --self-test   # one digit changed in any audited number is reported

1.1.0's numbers come from spec_facts.txt and the sources' from published.txt, so this needs neither rust-old/ nor the
network. Each constant has one source and one exact value, an expression in what the source prints. The port's constant
is that value rounded once to binary64 (`value(name)`), which gen.py writes from M1 on. Where 1.1.0's bits differ, the
row says why and names 1.1.0's text. A difference without a reason fails, and so does a reason without a difference.

Every other float literal of the library is accounted for too: a guard (a threshold, a tolerance, a starting value, where
no source exists and 1.1.0's number is ported) or a formula's coefficient, which the truth gate derives again in P4.
"""
import functools
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpfr_ref as M  # noqa: E402
import published as P  # noqa: E402
import rustsrc as R  # noqa: E402


# ── exact mathematics ───────────────────────────────────────────────────────────────────────────────────────────────

def _atan_inverse(n):
    x = term = Q(1, n)
    total, k = Q(0), 0
    while term > Q(1, 10 ** 75):
        total += (-1) ** k * term / (2 * k + 1)
        term, k = term * x * x, k + 1
    return total


PI = 4 * (4 * _atan_inverse(5) - _atan_inverse(239))          # Machin; the error is below 1e-74


def root(n):
    """√n to 60 decimals."""
    lo = Q(int((n * 10 ** 120) ** 0.5))
    for _ in range(12):
        lo = (lo + n * 10 ** 120 / lo) / 2
        lo = Q(round(lo))
    return lo / 10 ** 60


# ── the constants ───────────────────────────────────────────────────────────────────────────────────────────────────

class Const(NamedTuple):
    file: str
    name: str            # `fn.NAME` for a const inside a fn
    exact: Q             # the value the port rounds
    how: str             # the expression, in the source's terms
    source: str
    was: str = ""        # 1.1.0's text, when the port's value differs
    why: str = ""
    port: str = ""       # and the port's value, as reviewed: a slip in the source's record or in `exact` then shows


@functools.cache
def constants():
    nist, sun, earth, jpl = P.codata(), P.iau2015_b3(), P.iers(), P.de440()
    grav, (a, inv_f) = P.egm2008(), P.erfa_wgs84()
    g, c, k, h = (Q(nist[n]) for n in ("Newtonian constant of gravitation", "speed of light in vacuum", "Boltzmann constant",
                                       "Planck constant"))
    au, f, day = Q(P.iau2012_b2()), 1 / Q(inv_f), Q(earth["D_S"])
    ident = "by definition"
    return [
        Const("kepler.rs", "G", g, "G", "CODATA 2022"),
        Const("maneuver.rs", "G0", Q(nist["standard acceleration of gravity"]), "g_n", "CODATA 2022, exact"),
        Const("ephemeris.rs", "J2000_JD", Q(2451545), "2000-01-01 12:00 TT", ident),
        Const("ephemeris.rs", "UNIX_EPOCH_JD", Q(4881175, 2), "1970-01-01 00:00", ident),
        Const("ephemeris.rs", "MJD_OFFSET", Q(4800001, 2), "JD − MJD", ident),
        Const("ephemeris.rs", "SECONDS_PER_DAY", Q(86400), "the Julian day", ident),
        Const("ephemeris.rs", "DAYS_PER_JULIAN_CENTURY", Q(36525), "the Julian century", ident),
        Const("ephemeris.rs", "SIDEREAL_PER_SOLAR", Q(earth["k"]), "k", "Aoki et al. 1982, as the IERS gives it"),
        Const("ephemeris.rs", "SECONDS_PER_SIDEREAL_DAY", day, "D_S = 86400/k", "Aoki et al. 1982, as the IERS gives it",
              "86164.0905", "cut after four decimals",
              "86164.09053083288"),
        Const("ephemeris.rs", "EARTH_ROTATION_RATE", 2 * PI / day, "2π / D_S", "Aoki et al. 1982, as the IERS gives it",
              "TAU / 86164.0905", "follows the sidereal day",
              "7.292115855306587e-05"),
        Const("ephemeris.rs", "STANDARD_REFRACTION", -Q(P.usno_refraction()) / 60 * PI / 180, "−34′",
              "USNO; 1.1.0 documents −0°34′", "-0.0098901995", "not −34′: wrong in the eighth digit",
              "-0.009890199094634533"),
        Const("frame.rs", "WGS84_A", Q(a), "a", "WGS-84 (NIMA TR8350.2), as ERFA gives it"),
        Const("frame.rs", "WGS84_F", f, "1 / 298.257223563", "WGS-84, as ERFA gives it",
              "1.0 / 298.257223563", "two roundings where one is right",
              "0.003352810664747481"),
        Const("frame.rs", "WGS84_E2", f * (2 - f), "f (2 − f)", "WGS-84, as ERFA gives it",
              "2.0 * WGS84_F - WGS84_F * WGS84_F", "five roundings where one is right",
              "0.006694379990141317"),
        Const("perturbation.rs", "R_EARTH", Q(a), "a", "WGS-84, as ERFA gives it"),
        Const("perturbation.rs", "J2_EARTH", -root(5) * Q(grav["C20"]), "−√5 C̄₂₀", "EGM2008, WGS-84's gravity model",
              "1.08263e-3", "six digits; no source named",
              "0.0010826261738522225"),
        Const("perturbation.rs", "J3_EARTH", -root(7) * Q(grav["C30"]), "−√7 C̄₃₀", "EGM2008, WGS-84's gravity model",
              "-2.5326e-6", "EGM96's −2.53266e-6, cut. DE440 has −2.53241e-6, as EGM2008",
              "-2.5324105185677225e-06"),
        Const("perturbation.rs", "AU_METRES", au, "au", "IAU 2012 Resolution B2, exact"),
        Const("perturbation.rs", "MU_SUN", Q(jpl["GMS"]) * au ** 3 / 86400 ** 2, "GMS au³/d²", "JPL DE440",
              "1.32712440018e20", "an older ephemeris's value",
              "1.3271244004127946e+20"),
        Const("perturbation.rs", "SOLAR_PRESSURE_1AU", Q(sun["S"]) / c, "1361 W/m² / c", "IAU 2015 Resolution B3; CODATA",
              "4.56e-6", "that is 1367 W/m²; the nominal irradiance is 1361",
              "4.53980733564685e-06"),
        Const("bridge.rs", "luminosity_to_habitable_zone_au.L_SUN", Q(sun["L"]), "L☉", "IAU 2015 Resolution B3"),
        Const("bridge.rs", "stellar_luminosity.STEFAN_BOLTZMANN", 2 * PI ** 5 * k ** 4 / (15 * h ** 3 * c ** 2),
              "2π⁵k⁴ / 15h³c²", "CODATA 2022, exact", "5.670374e-8", "cut after seven digits",
              "5.6703744191844294e-08"),
        Const("bridge.rs", "temperature_to_mass_kg.M_SUN", Q(sun["GM"]) / g, "GM☉ / G", "IAU 2015 Resolution B3; CODATA",
              "1.989e30", "four digits; no source named",
              "1.9884098706980507e+30"),
        Const("bridge.rs", "temperature_to_mass_kg.T_SUN", Q(sun["T"]), "T☉", "IAU 2015 Resolution B3",
              "5778.0", "not the nominal 5772 K; no source named",
              "5772.0"),
        Const("bridge.rs", "obliquity_forcing.EARTH_TILT", Q("23.44"), "23.44°", "1.1.0's documentation states it; ε₀ is 23.4393°"),
        Const("transfer.rs", "LAMBERT_Z_MAX", 4 * PI ** 2, "4π²", "mathematics"),
    ]


# The consts with no published source: thresholds, tolerances, caps. 1.1.0's values are ported.
GUARDS = {
    "kepler.rs": "MAX_ITERATIONS PARABOLIC_TOLERANCE",
    "nbody.rs": "BH_MAX_DEPTH ADAPTIVE_MAX_HALVINGS ADAPTIVE_MIN_STEP ADAPTIVE_SAFETY EVOLVE_MAX_STEPS",
    "propagate.rs": "MAX_STEPS STEP_SNAP CRITICAL_BAND_FACTOR MAX_GAMMA2P",
    "transfer.rs": "SPLIT_GRID_CELLS SPLIT_MAX_ITER LAMBERT_MAX_ITER LAMBERT_TOL LAMBERT_TOL_LOOSE LAMBERT_COLLINEAR_TOL "
                   "LAMBERT_MAX_EXPANSIONS LAMBERT_MULTI_REV_TOL_LOOSE LAMBERT_MIN_Z_TOL"}


# ── tables and polynomials ──────────────────────────────────────────────────────────────────────────────────────────

class Table(NamedTuple):
    where: str
    got: list            # 1.1.0's numbers, in order
    want: list           # the source's, exact
    source: str
    changes: dict = {}   # index → (1.1.0's number, why)
    added: list = []     # the source's numbers 1.1.0 leaves out
    why_added: str = ""


@functools.cache
def stumpff(name):
    """The coefficients of C(z), S(z) and their derivatives: exact."""
    odd = 3 if "3" in name else 2
    c = [Q(1, factorial(2 * k + odd)) for k in range(10)]
    return [-k * c[k] for k in range(1, 10)] if name.startswith("D") else c


def nearest(source, digits):
    """The source's number rounded to as many decimals as 1.1.0 writes: what a simplified model's coefficient should be."""
    q = Q(source)
    scale = 10 ** digits
    return Q(round(q * scale), scale)


def tables():
    eph, frm = R.signed_literals("ephemeris.rs"), R.signed_literals("frame.rs")
    facts = {(f, n): [Q(x) for x in texts] for f in ("frame.rs", "transfer.rs") for _, n, *_, texts in R.consts(f) if texts}
    p06, obl, gmst, moon = P.erfa_p06e(), P.erfa_obl06(), P.erfa_gmst82(), P.meeus_moon_go()
    rows = [[Q(x) for x in r] for r in P.erfa_nut80_terms()]
    out = [Table("frame.rs IAU1980_NUTATION_TERMS", facts["frame.rs", "IAU1980_NUTATION_TERMS"],
                 [x for r in rows for x in r], "IAU 1980, ERFA nut80"),
           Table("frame.rs nutation.TERMS", facts["frame.rs", "TERMS"],
                 [x for r in sorted(rows, key=lambda r: -abs(r[5]))[:9] for x in r], "the nine largest in Δψ of ERFA nut80"),
           Table("frame.rs iau1980_fundamental_arguments", [Q(x) for x in frm["iau1980_fundamental_arguments"][3:]],
                 [Q(x) for r in P.erfa_nut80_arguments() for x in r], "IAU 1980, ERFA nut80"),
           Table("frame.rs precession_angles", [Q(x) for x in frm["precession_angles"][2:19]],
                 [Q(x) for x in p06["zeta"] + p06["theta"][1:] + p06["z"]], "IAU 2006 (P03), ERFA p06e and USNO Circular 179"),
           Table("frame.rs mean_obliquity", [Q(x) for x in frm["mean_obliquity"][2:6]], [Q(x) for x in obl[:4]],
                 "IAU 2006 (P03), ERFA obl06 and USNO Circular 179", {}, [Q(x) for x in obl[4:]],
                 "1.1.0 stops at t³; the standard has t⁴ and t⁵"),
           Table("ephemeris.rs gmst", [Q(x) for x in eph["gmst"][2:]], [Q(x) for x in gmst] + [Q(P.iers()["k"])],
                 "IAU 1982, ERFA gmst82; Aoki et al. 1982")]
    jpl = P.jpl_table1()
    six = [jpl[n] for n in ("Mercury", "Venus", "EM Bary", "Mars", "Jupiter", "Saturn")]
    out.append(Table("ephemeris.rs planetary_position", [Q(x) for x in eph["planetary_position"][:72]],
                     [Q(x) for planet in six for pair in planet for x in pair], "Standish & Williams, JPL, Table 1"))
    lunar = [x for x in eph["lunar_position"] if x != "2.0"]
    args = [x for k in ("L", "Mp", "M", "D", "F") for x in moon["args"][k]]
    lon = [(0, 0, 1, 0), (2, 0, -1, 0), (2, 0, 0, 0), (0, 0, 2, 0), (0, 1, 0, 0), (0, 0, 0, 2)]
    lat = [(0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 1, -1)]
    want = [Q(x) for x in args] + [nearest(Q(moon["lr"][t][0]) / 10 ** 6, 3) for t in lon]
    want += [nearest(Q(moon["b"][t]) / 10 ** 6, 3) for t in lat] + [Q(moon["r0"])]
    want += [nearest(Q(moon["lr"][t][1]) / 1000, 2) for t in lon[:3]]
    out.append(Table("ephemeris.rs lunar_position", [Q(x) for x in lunar], want, "Meeus, 2nd ed., ch. 47, two transcriptions", {
        1: ("481267.8813436", "not the book's 481267.88123421"),
        14: ("-0.186", "the book has −0.185116")},
        [Q(moon["lr"][t][1]) / 1000 for t in ((0, 0, 2, 0), (2, 0, -2, 0))],
        "the distance misses its documented ~1000 km without the book's next two terms (P8)"))
    for name in ("C2_SERIES", "C3_SERIES", "DC2_SERIES", "DC3_SERIES"):
        out.append(Table(f"transfer.rs {name}", facts["transfer.rs", name],
                         [Q(M.round_exact(x)) for x in stumpff(name)], "mathematics, each rounded once"))
    return out


def sources_agree():
    """The same number from two sources: what one transcription got wrong the other would show."""
    problems = []

    def same(what, a, b):
        if a != b:
            problems.append(f"two sources differ: {what}: {a} and {b}")
    usno, p06, go, era = P.circular179(), P.erfa_p06e(), P.meeus_moon_go(), P.erfa_moon98()
    for k in ("zeta", "z", "theta"):
        same(f"P03 {k}", list(map(Q, usno[k])), list(map(Q, p06[k])))
    same("P03 epsilon", list(map(Q, usno["epsilon"])), list(map(Q, P.erfa_obl06())))
    py = P.meeus_moon_py()
    for k in ("L", "D", "M", "Mp", "F"):
        same(f"Meeus 47 argument {k}", list(map(Q, go["args"][k])), list(map(Q, py[k])))
        if k != "L":                          # ERFA takes L′ from Simon et al. (1994): it leaves the light time out
            same(f"Meeus 47 argument {k} in ERFA", list(map(Q, go["args"][k])), list(map(Q, era["args"][k])))
    same("the rate of L′", go["args"]["L"][1], era["args"]["L"][1])
    same("the Moon's mean distance (km)", Q(go["r0"]), Q(era["r0"]) / 1000)
    same("Meeus 47 longitude and distance", go["lr"], era["lr"])
    same("Meeus 47 latitude", go["b"], era["b"])
    # Table 22.A is nut80 without the terms of |Δψ| < 0.0003″, and with each Δε coefficient below 0.0003″ written as 0.
    short = [(*r[:7], r[7] if abs(r[7]) >= 3 else 0, r[8]) for r in (tuple(map(Q, x)) for x in P.erfa_nut80_terms()) if abs(r[5]) >= 3]
    same("Table 22.A and the 1980 series it shortens", sorted(tuple(map(Q, r)) for r in P.meeus_nutation()), sorted(short))
    same("the sidereal day", M.round_exact(Q(86400) / Q(P.iers()["k"])), M.round_exact(Q(P.iers()["D_S"])))
    c = P.codata()
    mine = next(x.exact for x in constants() if x.name.endswith("STEFAN_BOLTZMANN"))
    printed = c["Stefan-Boltzmann constant"].replace("...", "")
    same("σ from k, h and c", Q(printed), Q(int(mine * 10 ** 17), 10 ** 17))
    j2, j3 = (next(x.exact for x in constants() if x.name == f"J{n}_EARTH") for n in (2, 3))
    de = P.de440()
    same("J3 in DE440, to the six digits it has", M.round_exact(nearest(j3 * 10 ** 6, 5) / 10 ** 6), M.round_exact(Q(de["J3E"])))
    if abs(Q(de["J2E"]) / j2 - 1) > Q(1, 10 ** 6):
        problems.append("two sources differ: J2 in DE440, by more than a part in a million")
    same("the au in DE440", M.round_exact(Q(P.de440()["AU"]) * 1000), M.round_exact(Q(P.iau2012_b2())))
    same("the rate of GMST and k, to 15 decimals", nearest(1 + Q(P.erfa_gmst82()[1]) / (36525 * 86400), 15), Q(P.iers()["k"]))
    return problems


# ── every other literal ─────────────────────────────────────────────────────────────────────────────────────────────

TRIVIAL = {Q(x) for x in ("0", "0.5", "1", "2", "3", "4")}
AUDITED = {"planetary_position", "lunar_position", "gmst", "precession_angles", "nutation", "iau1980_fundamental_arguments",
           "mean_obliquity"}                                              # in tables(); their units are below
# (file, fn) → its literals with no source: thresholds and starting values; and its formula's coefficients.
REST = {
    ("bridge.rs", "orbital_to_gravity_force"): ("1e-20", ""),
    ("bridge.rs", "orbital_to_gravity_force_vector"): ("1e-20", ""),
    ("bridge.rs", "eccentricity_to_climate_variation"): ("0.99", ""),
    ("bridge.rs", "temperature_to_mass_kg"): ("", "1.6"),                 # the documented relation M ∝ T^1.6
    ("cr3bp.rs", "find_collinear_l1"): ("1e-14 1e-30", ""),
    ("cr3bp.rs", "find_collinear_l2"): ("1e-14 1e-30", ""),
    ("cr3bp.rs", "find_collinear_l3"): ("1e-14 1e-30 5.0 12.0", ""),      # the start −1 − 5μ/12
    ("cr3bp.rs", "collinear_force"): ("1e-15", ""),
    ("cr3bp.rs", "collinear_force_derivative"): ("1e-15", ""),
    ("ephemeris.rs", "calendar_to_jd"): ("", "12.0 15.0 100.0 365.25 4716.0 30.6001 1524.5"),      # Meeus ch. 7: P8 runs
    ("ephemeris.rs", "jd_to_calendar"): ("", "2299161.0 1867216.25 36524.25 1524.0 122.1 365.25 30.6001 14.0 13.0 4716.0 "
                                             "4715.0"),                   # every day of 14,712 years against integers
    ("ephemeris.rs", "lunar_to_cartesian_metres"): ("", "1000.0"),
    ("ephemeris.rs", "rise_transit_set"): ("1e-15", ""),
    ("ephemeris.rs", "eclipse_cylindrical"): ("1e-10", ""),
    ("ephemeris.rs", "eclipse_conical"): ("1e-10", ""),
    ("frame.rs", "ecef_to_geodetic"): ("1e-10 1e-12 1e-30", ""),
    ("frame.rs", "nutation_iau1980"): ("", "180.0 1e-4 2451545.0 3600.0 36525.0"),
    ("integration/soorat.rs", "circular_departure_dv"): ("1e-12", ""),
    ("integration/soorat.rs", "TransferTrajectory::from_lambert"): ("10.0", ""),
    ("integration/soorat.rs", "GroundTrack::from_elements"): ("", "1000.0"),
    ("kepler.rs", "solve_kepler_elliptic"): ("0.85", "8.0"),              # Danby's start
    ("kepler.rs", "solve_kepler_hyperbolic"): ("1.8 1e-300", ""),
    ("kepler.rs", "odd_series_tail"): ("", "5.0 6.0 18.0"),
    ("kepler.rs", "state_to_elements"): ("1e-10 1e-12 1e-14 1e-30", ""),
    ("maneuver.rs", "oberth_factor"): ("1e-30", ""),
    ("maneuver.rs", "low_thrust_spiral"): ("", "8.0"),
    ("nbody.rs", "step_rk4"): ("", "6.0"),
    ("nbody.rs", "step_adaptive_with"): ("0.1 0.2", ""),
    ("nbody.rs", "extrapolate_state"): ("", "15.0"),
    ("orbit.rs", "OrbitalElements::is_circular"): ("1e-10", ""),
    ("perturbation.rs", "j2_acceleration"): ("1e-30", "1.5 5.0"),
    ("perturbation.rs", "j2_secular_rates"): ("", "1.5 2.5"),
    ("perturbation.rs", "j3_acceleration"): ("1e-30", "0.6 2.5 6.0 7.0"),
    ("perturbation.rs", "drag_acceleration"): ("1e-30", ""),
    ("perturbation.rs", "srp_acceleration"): ("1e-10", ""),
    ("perturbation.rs", "third_body_acceleration"): ("1e-10", ""),
    ("propagate.rs", "rk4_step"): ("1e-30", "6.0"),
    ("propagate.rs", "encke_rk4_step"): ("", "6.0"),
    ("propagate.rs", "KeplerArc::new"): ("1e-14", ""),
    ("propagate.rs", "brouwer_lyddane_map"): ("", "0.125 0.25 5.0 6.0 11.0 15.0 40.0 80.0 200.0 400.0"),
    ("propagate.rs", "propagate_mean_elements"): ("", "1.5 2.5"),
    ("propagate.rs", "check_critical_inclination"): ("", "5.0"),
    ("transfer.rs", "lambert_geometry"): ("1e-10", ""),
    ("transfer.rs", "stumpff_terms"): ("", "0.25"),
    ("transfer.rs", "LambertGeometry::z_lower_bound"): ("16.0", ""),
    ("transfer.rs", "lambert_scaled_tof"): ("", "0.25 1.5"),
    ("transfer.rs", "lambert_scaled_tof_d2"): ("", "0.125 0.25 0.75 1.5 5.0 8.0"),
}
UNITS = {"ephemeris.rs": set(), "frame.rs": {Q(x) for x in ("180", "3600", "36525", "2451545", "1e-4")}}


def unaccounted():
    """(problems, how many literals): the literals of library fns that no table, const or REST row accounts for."""
    problems, count, used = [], 0, set()
    for file in R.FILES:
        inner = {}                                                        # the consts inside a fn: audited by name
        for owner, _, _, _, _, texts in R.consts(file):
            if owner:
                inner.setdefault(owner, set()).update(abs(Q(x)) for x in texts or ())
        for fn, texts in R.float_literals(file).items():
            count += len(texts)
            if fn in AUDITED and file in UNITS:
                continue                                                  # tables() compares each, or it is a unit
            guards, formula = REST.get((file, fn), ("", ""))
            known = {Q(x) for x in (guards + " " + formula).split()}
            used.add((file, fn))
            seen = {Q(x) for x in texts} - TRIVIAL - inner.get(fn, set())
            problems += [f"{file} {fn}: the literal {float(x)!r} has no source, guard or formula" for x in sorted(seen - known)]
            problems += [f"{file} {fn}: {float(x)!r} is listed and not there" for x in sorted(known - seen)]
    problems += [f"{f} {fn}: listed, and 1.1.0 has no such fn" for f, fn in REST.keys() - used]
    return problems, count


def audited_extras():
    """The literals of the audited fns that their tables do not cover: units and structure, in order."""
    eph, frm = R.signed_literals("ephemeris.rs"), R.signed_literals("frame.rs")
    want = {"gmst": (eph["gmst"][:2], "0.5 -0.5"), "planetary_position": (eph["planetary_position"][72:], "1.0 -1.0 1.0"),
            "lunar_position": ([x for x in eph["lunar_position"] if x == "2.0"], " ".join(["2.0"] * 6)),
            "precession_angles": (frm["precession_angles"][:2] + frm["precession_angles"][19:], "-2451545.0 36525.0 180.0 3600.0"),
            "mean_obliquity": (frm["mean_obliquity"][:2] + frm["mean_obliquity"][6:], "-2451545.0 36525.0 180.0 3600.0"),
            "iau1980_fundamental_arguments": (frm["iau1980_fundamental_arguments"][:3], "180.0 3600.0 1.0"),
            "nutation": (frm["nutation"][:4] + frm["nutation"][85:], "-2451545.0 36525.0 180.0 3600.0 0.0 0.0 1e-4")}
    return [f"{fn}: {got}, not {w}" for fn, (got, w) in want.items() if got != w.split()]


# ── the audit ───────────────────────────────────────────────────────────────────────────────────────────────────────

def spec_values():
    """{(file, name or fn.name): (value, literal texts)} of every const of the library."""
    return {(f, f"{owner}.{name}" if owner else name): (value, texts)
            for f in R.FILES for owner, name, _, _, value, texts in R.consts(f)}


def value(name):
    """The port's constant: the exact value rounded once."""
    return M.round_exact(next(c.exact for c in constants() if c.name.split(".")[-1] == name))


@functools.cache
def port_numbers(where):
    """The port's numbers of one table or polynomial (`Table.where` without its file): the source's, then those 1.1.0 left out."""
    t = next(t for t in tables() if t.where.split(" ", 1)[1] == where)
    return tuple(M.round_exact(Q(x)) for x in t.want + t.added)


def audit():
    """(problems, rows): a row is (where, 1.1.0's number, the port's, relative change, why, source, how)."""
    problems, rows, spec = [], [], spec_values()
    table_names = {"frame.rs": {"IAU1980_NUTATION_TERMS", "nutation.TERMS"},
                   "transfer.rs": {"C2_SERIES", "C3_SERIES", "DC2_SERIES", "DC3_SERIES"}}
    left = {k for k, (v, _) in spec.items() if not isinstance(v, str)}
    left -= {(f, n) for f, names in GUARDS.items() for n in names.split()} | {(f, n) for f, ns in table_names.items() for n in ns}
    for c in constants():
        key = (c.file, c.name)
        if key not in spec:
            problems.append(f"{c.file} {c.name}: 1.1.0 has no such const")
            continue
        left.discard(key)
        got, texts = spec[key]
        want = M.round_exact(c.exact)
        differs = M.bits(got) != M.bits(want)
        names = {"TAU": R.STD["TAU"], **{n: v for (f, n), (v, _) in spec.items() if f == c.file}}
        was = got if not c.was else M.from_decimal(c.was) if texts else eval(c.was, {"__builtins__": {}}, names)
        if c.was and repr(want) != c.port:
            problems.append(f"{c.file} {c.name}: the source gives {want!r}, and the reviewed value is {c.port}")
        if differs != bool(c.was) or M.bits(was) != M.bits(got) or differs and texts and texts != [c.was]:
            problems.append(f"{c.file} {c.name}: 1.1.0 has {texts or got!r}, the source gives {want!r}; listed as "
                            f"{'changed from ' + c.was if c.was else 'unchanged'}")
        rows.append((f"{c.file} {c.name}", got, want, float((Q(want) - Q(got)) / Q(got)), c.why, c.source, c.how))
    problems += [f"{f} {n}: a const with no source and no guard" for f, n in sorted(left)]
    for t in tables():
        if len(t.got) != len(t.want):
            problems.append(f"{t.where}: {len(t.got)} numbers, the source has {len(t.want)}")
            continue
        for k, (a, b) in enumerate(zip(t.got, t.want)):
            same = a == b if not t.where.startswith("transfer.rs") else M.bits(float(a)) == M.bits(float(b))
            was = t.changes.get(k)
            if same != (was is None) or was and Q(was[0]) != a:
                problems.append(f"{t.where}[{k}]: 1.1.0 has {float(a)!r}, the source {float(b)!r}")
        rows += [(f"{t.where}[{k}]", float(t.got[k]), float(t.want[k]), float((t.want[k] - t.got[k]) / t.got[k]), why, t.source, "")
                 for k, (_, why) in t.changes.items()]
    more, count = unaccounted()
    return problems + more + audited_extras() + sources_agree(), rows, count


def _bump(x):
    """A decimal text with its last digit one higher; past 15 significant digits, the fifteenth."""
    mantissa = x.split("e")[0]
    places = [i for i, ch in enumerate(mantissa) if ch.isdigit()]
    places = places[next((n for n, i in enumerate(places) if mantissa[i] != "0"), 0):]
    k = places[min(len(places), 15) - 1]
    return x[:k] + str((int(x[k]) + 1) % 10) + x[k + 1:]


def _tampered(job):
    """Whether the audit reports one changed number: a literal of a fn, a const's literal, or a number of the sources."""
    kind, a, b, k = job
    real = {"signed": R.signed_literals, "consts": R.consts, "source": P.recorded}
    try:
        if kind == "signed":
            base = real[kind](a)
            new = {**base, b: base[b][:k] + [_bump(base[b][k])] + base[b][k + 1:]}
            R.signed_literals = lambda f: new if f == a else real["signed"](f)
        elif kind == "consts":
            rows = real[kind](a)
            owner, name, vis, ty, val, texts = rows[b]
            if texts:                                   # 17 digits: the last one alone need not change the double
                new = repr(M.from_bits(M.bits(M.from_decimal(texts[k])) + 1)) if a == "transfer.rs" else _bump(texts[k])
                texts = texts[:k] + [new] + texts[k + 1:]
                val = val if isinstance(val, list) else M.from_decimal(texts[0])
            else:
                val = M.from_bits(M.bits(val) + 1)
            rows[b] = (owner, name, vis, ty, val, texts)
            R.consts = lambda f: rows if f == a else real["consts"](f)
        else:
            constants.cache_clear()
            line = real[kind]()[a]
            m = list(re.finditer(r"'(-?\d[\d.e+-]*)'", line))[k]
            new = {**real[kind](), a: line[:m.start(1)] + _bump(m[1]) + line[m.end(1):]}
            P.recorded = lambda: new
        return job, bool(audit()[0])
    finally:
        R.signed_literals, R.consts, P.recorded = real["signed"], real["consts"], real["source"]
        if kind == "source":
            constants.cache_clear()


def self_test():
    """Each audited number of 1.1.0, and each number of a source that the audit reads, gets its last digit changed."""
    jobs = [("signed", f, fn, k) for f, fns in (("ephemeris.rs", ("gmst", "planetary_position", "lunar_position")), (
        "frame.rs", ("precession_angles", "mean_obliquity", "iau1980_fundamental_arguments", "nutation")))
            for fn in fns for k in range(len(R.signed_literals(f)[fn])) if fn != "nutation" or not 4 <= k < 85]
    for f in R.FILES:
        for n, (_, name, _, _, val, texts) in enumerate(R.consts(f)):
            if not isinstance(val, str) and name not in GUARDS.get(f, "").split():
                jobs += [("consts", f, n, k) for k in range(len(texts or [0]))]
    unread = {"erfa_moon98": (0,),                                     # ERFA's L′ is Simon et al.'s: compared with nothing
              "iau2015_b3": (0,), "iers": (2,), "de440": (2, 3, 4), "egm2008": (2,), "egm96": range(9), "jpl_errors": range(99),
              "jpl_table1": range(72, 96),                                # for P8, for the remarks, or of planets 1.1.0 has not
              "kopparapu2014": range(20)}                                 # the stellar bridge's: gen.py --committed holds its table to them
    for name in P.recorded():
        found = re.findall(r"'(-?\d[\d.e+-]*)'", P.recorded()[name])
        jobs += [("source", name, "", k) for k in range(len(found)) if k not in unread.get(name, ())]
    with ProcessPoolExecutor(8) as pool:
        missed = [job for job, seen in pool.map(_tampered, jobs, chunksize=16) if not seen]
    for m in missed[:60]:
        print(f"  not reported: {m}")
    print(f"constants --self-test: {len(jobs)} numbers changed one at a time, {len(missed)} not reported")
    return 1 if missed else 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if argv[1:] != ["--list"] and (len(argv) != 3 or argv[1] != "--check"):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    problems, rows, count = audit()
    for p in problems:
        print("  " + p)
    changed = [r for r in rows if r[4]]
    if argv[1] == "--list":
        print("| 1.1.0 | has | port | change | source |\n|---|---:|---:|---:|---|")
        for where, got, want, rel, why, source, how in changed:
            print(f"| `{where}` | {got!r} | {want!r} | {rel:+.1e} | {why}. {how + ', ' if how else ''}{source} |")
        print("\n| Added | numbers | source |\n|---|---|---|")
        for t in tables():
            if t.added:
                print(f"| `{t.where}` | {', '.join(repr(float(x)) for x in t.added)} | {t.why_added}. {t.source} |")
        print("\n| Unchanged | value | source |\n|---|---:|---|")
        for where, got, _, _, why, source, how in rows:
            if not why:
                print(f"| `{where}` | {got!r} | {how}, {source} |")
    numbers = sum(len(t.got) for t in tables())
    added = sum(len(t.added) for t in tables())
    print(f"constants: {len(constants())} constants and {numbers} numbers in {len(tables())} tables and polynomials against their "
          f"sources, {count} literals accounted for: {len(changed)} changed, {added} added, {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
