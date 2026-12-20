"""P6 (port plan §5 step 5): what falak will cost in Cyrius: a floor for each of 1.1.0's 42 benches, before any module exists.

    python3 -I -B scripts/probes/p6_cost.py            # count, time the primitives, predict (run it alone on the host)
    python3 -I -B scripts/probes/p6_cost.py --counts   # the counts alone

The model counts every transcendental a bench's call makes, in the port's form of each function. Each primitive is then timed
in Cyrius, through src/mathx.cyr, on x86_64 ELF over 1,024 arguments of the size falak passes: the least of 7 processes on one pinned core, each the
least of 51 rounds that alternate the primitives, less the loop's own floor. The prediction is counts × cost: arithmetic,
calls and branches come on top, so a twin cannot beat it without fewer calls. The run prints the host's load before and
after, and says so when the host was not quiet. (tara 2.1.0's scripts/probes/p5_cost.py, adapted.)
"""
import array
import math
import os
import random
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))

import mpfr_ref as M  # noqa: E402
from model import bridge, ephemeris, frame, kepler, maneuver, nbody, num, orbit, perturbation, propagate, transfer  # noqa: E402

WORK = ROOT / "build" / "p6"
QUIET = 1.5                                 # the 1-minute load average above which the timings are an order and not figures
MU, J2, RE = 3.986004418e14, perturbation.J2_EARTH, perturbation.R_EARTH
# primitive → (the Cyrius call, how its arguments are drawn)
ANGLE, UNIT = (lambda r: r.uniform(-7.0, 7.0)), (lambda r: r.uniform(-1.0, 1.0))
PRIMS = {
    "sin": ("_falak_sin(x)", ANGLE), "cos": ("_falak_cos(x)", ANGLE), "sin_cos": ("", ANGLE),
    "tan": ("_falak_tan(x)", lambda r: r.uniform(-1.6, 1.6)),
    "asin": ("_falak_asin(x)", UNIT), "acos": ("_falak_acos(x)", UNIT), "atan": ("_falak_atan(x)", lambda r: r.uniform(-5.0, 5.0)),
    "atan2": ("_falak_atan2(x, y)", UNIT), "hypot": ("_falak_hypot(x, y)", UNIT),
    "sinh": ("_falak_sinh(x)", lambda r: r.uniform(0.0, 4.0)), "cosh": ("_falak_cosh(x)", lambda r: r.uniform(0.0, 4.0)),
    "asinh": ("_falak_asinh(x)", lambda r: r.uniform(0.0, 4.0)), "exp_m1": ("_falak_expm1(x)", lambda r: r.uniform(-3.0, 0.0)),
    "ln": ("_falak_ln(x)", lambda r: r.uniform(1.0, 200.0)), "cbrt": ("_falak_cbrt(x)", lambda r: r.uniform(0.0, 1.0)),
    "powf": ("_falak_powf(x, 0.2)", lambda r: r.uniform(0.1, 1e6)), "powi": ("_falak_powi(x, 3)", lambda r: r.uniform(0.1, 10.0)), "sqrt": ("f64_sqrt(x)", lambda r: r.uniform(0.0, 1e9))}


def cluster(n=200):
    """benches.rs's 200 bodies: its LCG, its masses and its softening."""
    seed, out = 0x2545F4914F6CDD1D, []

    def nxt():
        nonlocal seed
        seed = (seed * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return float(seed >> 11) / float(1 << 53) * 2.0e11 - 1.0e11
    for _ in range(n):
        out.append(nbody.Body((nxt(), nxt(), nxt()), (0.0, 0.0, 0.0), 1e24))
    return nbody.System(out, 1e6)


def benches():
    """[(criterion name, the call)] with benches/benchmarks.rs's inputs."""
    el = orbit.new(7e6, 0.1, 0.5, 1.0, 0.5, 0.8)
    st = kepler.elements_to_state(el, MU)
    el2 = orbit.new(7e6, 0.01, 0.5, 1.0, 0.5, 0.0)
    st2 = kepler.elements_to_state(el2, MU)
    leo = orbit.new(7000e3, 0.01, 0.9, 1.0, 0.5, 0.0)
    osc, osc2 = orbit.new(8000e3, 0.1, 0.87, 0.5, 0.52, 1.0), orbit.new(8000e3, 0.1, 0.785, 0.5, 0.52, 1.0)
    mean = propagate.osculating_to_mean_brouwer(osc2, MU, J2, RE)

    def j2(p, _v, _t):
        return perturbation.j2_acceleration(p, MU, J2, RE)

    def two():
        v = math.sqrt(3.986e14 / 7e6)
        return nbody.System([nbody.Body((0.0,) * 3, (0.0,) * 3, 5.972e24), nbody.Body((7e6, 0.0, 0.0), (0.0, v, 0.0), 1.0)], 0.0)

    def sun_earth():
        return nbody.System([nbody.Body((0.0,) * 3, (0.0,) * 3, 1.989e30), nbody.Body((1.496e11, 0.0, 0.0), (0.0, 29780.0, 0.0), 5.972e24)], 0.0)
    geo, leo_r, hundred = 42164.0e3, 6.671e6, num.to_radians(100.0)
    return [
        ("OrbitalElements::new", lambda: orbit.new(7000.0e3, 0.01, 0.9, 1.0, 0.5, 0.0)),
        ("solve_kepler_elliptic(e=0.5)", lambda: kepler.solve_kepler_elliptic(1.5, 0.5)),
        ("solve_kepler_elliptic(e=0.99)", lambda: kepler.solve_kepler_elliptic(0.1, 0.99)),
        ("solve_kepler_hyperbolic(e=1.5)", lambda: kepler.solve_kepler_hyperbolic(2.0, 1.5)),
        ("mean_to_true_anomaly(e=0.3)", lambda: kepler.mean_to_true_anomaly(1.0, 0.3)),
        ("elements_to_state", lambda: kepler.elements_to_state(el, MU)), ("state_to_elements", lambda: kepler.state_to_elements(st, MU)),
        ("hohmann(LEO→GEO)", lambda: transfer.hohmann(leo_r, geo, MU)), ("bi_elliptic", lambda: transfer.bi_elliptic(leo_r, geo, geo * 3.0, MU)),
        ("plane_change", lambda: transfer.plane_change(7700.0, num.to_radians(0.5))),
        ("lambert(90°)", lambda: transfer.lambert((7e6, 0.0, 0.0), (0.0, 7e6, 0.0), kepler.orbital_period(7e6, MU) / 4.0, MU, True)),
        ("perifocal_to_eci", lambda: frame.perifocal_to_eci((7e6, 3e6, 0.0), 1.2, 0.8, 0.5)),
        ("ecef_to_geodetic", lambda: frame.ecef_to_geodetic((4000000.0, 3000000.0, 4500000.0))),
        ("calendar_to_jd", lambda: ephemeris.calendar_to_jd(2024, 7, 15.75)), ("gmst", lambda: ephemeris.gmst(2451545.0)),
        ("propagate::kepler(1_period)", lambda: propagate.kepler(el2, MU, kepler.orbital_period(7e6, MU))),
        ("propagate::cowell(100s;dt=10)", lambda: propagate.cowell(st2, MU, 100.0, 10.0, None)),
        ("j2_acceleration", lambda: perturbation.j2_acceleration((RE + 400e3, 0.0, 0.0), 3.986e14, J2, RE)),
        ("propellant_mass_fraction", lambda: maneuver.propellant_mass_fraction(3000.0, 300.0)),
        ("escape_delta_v", lambda: maneuver.escape_delta_v(6.671e6, 3.986e14, 3000.0)),
        ("nbody_leapfrog_step(2)", lambda: nbody.step_leapfrog(two(), 10.0)), ("nbody_rk4_step(2)", lambda: nbody.step_rk4(two(), 10.0)),
        ("stellar_mass_to_mu", lambda: bridge.stellar_mass_to_mu(1.989e30)),
        ("orbital_to_gravity_force", lambda: bridge.orbital_to_gravity_force((6.371e6, 0.0, 0.0), 5.972e24, 1.0)),
        ("solve_kepler_elliptic(e=0.999;M=0.03)", lambda: kepler.solve_kepler_elliptic(0.03175760763832013, 0.999)),
        ("solve_kepler_hyperbolic(e=2;M=100)", lambda: kepler.solve_kepler_hyperbolic(100.0, 2.0)),
        ("lambert(300d;heliocentric)", lambda: transfer.lambert((1.0e11, 0.0, 0.0), (0.0, 1.5e11, 0.0), 300.0 * 86400.0, perturbation.MU_SUN, True)),
        ("precess_j2000_to_date", lambda: frame.precess_j2000_to_date((0.5, 0.6, 0.62), 2462088.69)),
        ("nutation", lambda: frame.nutation(2446895.5)),
        ("rise_transit_set", lambda: ephemeris.rise_transit_set(2460389.5, 2.83, 0.35, 0.899, 0.0, ephemeris.STANDARD_REFRACTION)),
        ("osculating_to_mean", lambda: propagate.osculating_to_mean(osc, MU, J2, RE)),
        ("propagate::encke(600s;dt=10;J2)", lambda: propagate.encke(leo, MU, 600.0, 10.0, j2)),
        ("barnes_hut(200;theta=0.5)", lambda: nbody.compute_accelerations_barnes_hut(cluster(), 0.5)),
        ("nutation_iau1980(106_terms)", lambda: frame.nutation_iau1980(2446895.5)),
        ("osculating_to_mean_brouwer", lambda: propagate.osculating_to_mean_brouwer(osc2, MU, J2, RE)),
        ("mean_to_osculating", lambda: propagate.mean_to_osculating(mean, MU, J2, RE)),
        ("propagate::encke_rectified(1d;dt=60;J2;1e-3)", lambda: propagate.encke_rectified(leo, MU, 86400.0, 60.0, j2, 1e-3)),
        ("lambert_multi_rev(N=1;100deg)", lambda: transfer.lambert_multi_rev(
            (7000e3, 0.0, 0.0), (9000e3 * math.cos(hundred), 9000e3 * math.sin(hundred), 0.0), 12837.94, MU, True, 1)),
        ("combined_maneuver_optimal(LEO->GEO;28.5deg)", lambda: transfer.combined_maneuver_optimal(6671e3, 42164e3, num.to_radians(28.5), MU)),
        ("planetary_position(Mars)", lambda: ephemeris.planetary_position("Mars", 2460000.5)),
        ("nbody_step_adaptive_with(2;extrapolated)", lambda: nbody.step_adaptive_with(sun_earth(), 3600.0, 1e-3, 1e-12, True)),
        ("barnes_hut_with(200;theta=0.5;Barnes)", lambda: nbody.compute_accelerations_barnes_hut(cluster(), 0.5, True))]


def rust_record():
    """{bench: 1.1.0's ns, or None where the compiler folded the call away}, from the benchmarks document."""
    out = {}
    for line in (ROOT / "docs" / "benchmarks-rust-v-cyrius.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.split("|")]
        if len(c) > 3 and c[1].startswith("`"):
            out[c[1].strip("`")] = None if c[2] == "folded" else float(c[2].replace(",", ""))
    return out


def counts():
    """[(bench, {primitive: calls})]. A sin and a cos of one angle are one sin_cos; √ is the model's sqrt."""
    out, calls = [], []
    table = benches()                                            # made with the plain backend
    num.use("count")
    plain = {n: num._impl[n] for n in ("sin", "cos")}
    for n, fn in plain.items():
        num._impl[n] = lambda x, n=n, fn=fn: (calls.append((n, x)), fn(x))[1]
    real_sqrt, roots = num.sqrt, [0]

    def sqrt(x):
        roots[0] += 1
        return real_sqrt(x)
    for mod in (kepler, orbit, transfer, frame, ephemeris, propagate, perturbation, maneuver, nbody, bridge):
        if hasattr(mod, "sqrt"):
            mod.sqrt = sqrt
    for name, call in table:
        num.COUNTS.clear()
        calls.clear()
        roots[0] = 0
        call()
        got = {k: v for k, v in num.COUNTS.items() if k not in ("sin", "cos")}
        sins, coss = {}, {}
        for n, x in calls:
            (sins if n == "sin" else coss)[x] = (sins if n == "sin" else coss).get(x, 0) + 1
        both = sum(min(c, coss.get(x, 0)) for x, c in sins.items())
        got |= {"sin_cos": both, "sin": sum(sins.values()) - both, "cos": sum(coss.values()) - both, "sqrt": roots[0]}
        out.append((name, {k: v for k, v in got.items() if v}))
    num.use("cr")
    return out


DRIVER = """# GENERATED by scripts/probes/p6_cost.py; the script rewrites it on every run.
# job.bin: for each form, 1,024 pairs of f64 (x, y). Prints each form's least round in picoseconds a call.
include "lib/chrono.cyr"
include "src/constants.cyr"
include "src/crmath_data.cyr"
include "src/crmath_ext.cyr"
include "src/mathx.cyr"

const N = 1024;
const REPS = 4;
const ROUNDS = 51;
const FORMS = @FORMS@;

# One round of one form: (nanoseconds, the results' xor, so no call is dropped).
fn round_of(form, p): (i64, i64) {
    var seen = 0;
    var rep = 0;
    var r: f64 = 0.0;
    var t0 = clock_now_ns();
    while (rep < REPS) {
        var i = 0;
        while (i < N) {
            var x: f64 = load64(p + i * 16);
            var y: f64 = load64(p + i * 16 + 8);
            if (form == 0) { r = floor_fn(x, y); }
@CASES@
            seen = seen ^ load64(&r);
            i = i + 1;
        }
        rep = rep + 1;
    }
    var t1 = clock_now_ns();
    return (t1 - t0, seen);
}

# The loop's own cost: a call that returns its argument.
fn floor_fn(x: f64, y: f64): f64 { return x; }

fn main(): i64 {
    alloc_init();
    var size = 0;
    var job = file_read_whole("job.bin", &size);
    if (job <= 0 || size != FORMS * N * 16) { return 2; }
    var best: i64[FORMS];
    var form = 0;
    var round = 0;
    var mix = 0;
    while (round < ROUNDS) {
        form = 0;
        while (form < FORMS) {
            var ns, seen = round_of(form, job + form * N * 16);
            if (round == 0 || ns < best[form]) { best[form] = ns; }
            mix = mix ^ seen;
            form = form + 1;
        }
        round = round + 1;
    }
    form = 0;
    while (form < FORMS) {
        print_num(best[form] * 1000 / (N * REPS));
        println("");
        form = form + 1;
    }
    if (mix == 1) { println("mix"); }
    return 0;
}

var p6_status = main();
sys_exit_group(p6_status);
"""


def timed():
    """{primitive: ns a call}, less the floor; the spread of the processes' minima; the floor."""
    WORK.mkdir(parents=True, exist_ok=True)
    rng, rows, cases = random.Random(606), [[(1.0, 1.0)] * 1024], []
    for k, (call, draw) in enumerate(PRIMS.values(), 1):
        body = "var s, c = _falak_sin_cos(x); r = s + c;" if not call else f"r = {call};"
        cases.append(f"            if (form == {k}) {{ {body} }}")
        rows.append([(draw(rng), draw(rng)) for _ in range(1024)])
    driver = DRIVER.replace("@FORMS@", str(len(rows))).replace("@CASES@", "\n".join(cases))
    (WORK / "p6.cyr").write_text(driver, encoding="utf-8")
    (WORK / "job.bin").write_bytes(array.array("Q", (M.bits(v) for form in rows for a in form for v in a)).tobytes())
    b = subprocess.run(["cyrius", "build", "build/p6/p6.cyr", "build/p6/p6"], cwd=ROOT, capture_output=True, text=True)
    if b.returncode or "warning" in (b.stdout + b.stderr).lower():
        raise SystemExit(b.stdout + b.stderr + "p6_cost: the driver did not build cleanly")
    runs = []
    for _ in range(7):
        r = subprocess.run(["taskset", "-c", "10", str(WORK / "p6")], cwd=WORK, capture_output=True, text=True, check=True)
        runs.append([int(x) / 1000 for x in r.stdout.split()])
    low, high = [min(c) for c in zip(*runs)], [max(c) for c in zip(*runs)]
    names = list(PRIMS)
    return ({p: max(low[k + 1] - low[0], 0.0) for k, p in enumerate(names)}, {p: high[k + 1] / low[k + 1] - 1 for k, p in enumerate(names)}, low[0])


def main(argv):
    table, rust = counts(), rust_record()
    if {n for n, _ in table} != set(rust):
        raise SystemExit(f"p6_cost: the benches are not the record's: {({n for n, _ in table} ^ set(rust))}")
    if argv[1:] == ["--counts"]:
        for name, n in table:
            print(f"  {name:46} " + "  ".join(f"{p} {c}" for p, c in sorted(n.items())))
        return 0
    before = os.getloadavg()[0]
    cost, wobble, floor = timed()
    after = os.getloadavg()[0]
    print(f"load average before and after: {before:.1f}, {after:.1f}"
          + ("" if max(before, after) <= QUIET else f"  (the host was not quiet, above {QUIET}: the figures below are an order)"))
    print(f"ns a call, less the {floor:.1f} ns floor (spread of 7 processes' minima):")
    print("  " + ", ".join(f"{p} {cost[p]:.0f} ({wobble[p]:.0%})" for p in PRIMS))
    print("\n| Bench | Rust 1.1.0, ns | Calls | floor in Cyrius, ns | floor / Rust |\n|---|---:|---|---:|---:|")
    for name, n in table:
        t = sum(c * cost[p] for p, c in n.items())
        calls = ", ".join(f"{c:,} {p}" for p, c in sorted(n.items(), key=lambda x: -x[1] * cost[x[0]])) or "none"
        r = rust[name]
        print(f"| `{name}` | {'folded' if r is None else f'{r:,.1f}'} | {calls} | {t:,.0f} | {'—' if r is None else f'{t / r:.1f}×'} |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
