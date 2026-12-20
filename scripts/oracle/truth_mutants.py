"""Does the truth gate see a wrong coefficient? Each float literal of the model, one at a time, is made wrong by a part in a million.

    python3 -I -B scripts/oracle/truth_mutants.py . [--only kepler] [--rows 24]    # ten minutes on 12 cores; records what it ran on
    python3 -I -B scripts/oracle/truth_mutants.py --check                          # the gate: the record is of the files as they are

A mutant is caught when some row of the cases that use its module goes past K, or a state or a date comes out different. One
that is not is printed: a guard, a tolerance or a starting value changes nothing by that much and has to survive; a coefficient
that survives is a hole in the cases. EXPECTED names the functions where a survivor is of the first kind, with the reason;
anywhere else it fails the run. The published coefficients are not literals here: constants.py holds and tests those. The
precision check is here too: the truths at 384 bits are those at 256.
"""
import argparse
import ast
import hashlib
import importlib
import multiprocessing
import os
import random
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import truth_check as TC  # noqa: E402
from truth import cases as C  # noqa: E402
from truth import real as T  # noqa: E402

MODULES = ("orbit", "kepler", "maneuver", "cr3bp", "perturbation", "bridge", "frame", "ephemeris", "transfer", "propagate", "nbody", "soorat", "stellar", "physics")
# The other modules whose cases run a module's code.
USED_BY = {"kepler": ("propagate", "ephemeris", "transfer"), "frame": (), "perturbation": ("propagate",)}
RECORD = HERE / "mutants.txt"
ZERO = 1e-50          # a difference that is zero is one to the working precision only; no f64 in falak is this small and means it
GUARD, START = "a guard or a class boundary", "a solver's start, tolerance or derivative: it changes the way, not the answer"
WHOLE = "dates are whole-number arithmetic in f64: a part in a million moves no floor, or less than a Julian date resolves"
LATER = "Barnes-Hut and the adaptive step are approximations with no exact value: their bits are gated with their module (M6)"
PATHS = "a whole trajectory: its step is a case, and p4_paths.py measures the rest"
EXPECTED = {
    **{("orbit", f): GUARD for f in ("new", "is_elliptical", "is_circular", "is_hyperbolic", "apoapsis")},
    **{("kepler", f): START for f in ("kepler_signed", "solve_kepler_hyperbolic")},
    **{("kepler", f): GUARD for f in ("x_minus_sin", "sinh_minus_x", "odd_series_tail", "state_to_elements")},
    **{("maneuver", f): GUARD for f in ("max_delta_v", "oberth_factor", "edelbaum_delta_v")},
    ("cr3bp", "lagrange_points"): GUARD, **{("cr3bp", f"find_collinear_l{k}"): START for k in (1, 2, 3)},
    **{("cr3bp", f): GUARD for f in ("collinear_force", "collinear_force_derivative")},
    **{("perturbation", f): GUARD for f in ("j2_acceleration", "j2_secular_rates", "j3_acceleration", "drag_acceleration",
                                            "srp_acceleration", "third_body_acceleration")},
    **{("bridge", f): GUARD for f in ("orbital_to_gravity_force", "orbital_to_gravity_force_vector")},
    ("frame", "ecef_to_geodetic"): START,
    ("kepler", "conic_denominator"): "its second form is for the last places beside an asymptote, where tests/state.tcyr is",
    **{("ephemeris", f): WHOLE for f in ("calendar_to_jd", "jd_to_calendar", "gmst")},
    **{("ephemeris", f): GUARD for f in ("planetary_position", "rise_transit_set", "eclipse_cylindrical", "eclipse_conical", "overlap_fraction")},
    ("transfer", "phasing"): GUARD, ("transfer", "lambert_geometry"): GUARD, ("transfer", "stumpff_terms"): START, ("transfer", "c2_minus_c3"): GUARD,
    **{("transfer", f): START for f in ("HohmannSpeeds.refine_split", "lambert", "LambertGeometry.z_lower_bound", "lambert_scaled_tof",
                                        "lambert_solve_z", "lambert_newton", "lambert_min_turn", "lambert_turn_branch", "lambert_multi_rev")},
    **{("propagate", f): GUARD for f in ("plan_fixed_steps", "validate_kepler", "rk4_step.accel", "validate_mean_fields", "KeplerArc.__init__",
                                         "brouwer_lyddane_map", "osculating_to_mean", "check_critical_inclination", "check_brouwer_output",
                                         "osculating_to_mean_brouwer")},
    ("propagate", "KeplerArc.state_at"): START, ("propagate", "encke"): PATHS, ("propagate", "encke_rectified"): PATHS,
    ("nbody", "Body.kinetic_energy"): "System.kinetic_energy has its own",
    **{("nbody", f): LATER for f in ("OctreeNode.child_centre", "OctreeNode.insert_into_child", "OctreeNode.add_acceleration",
                                     "OctreeNode.set_barnes_radius", "compute_accelerations_barnes_hut", "step_adaptive_with")},
    **{("stellar", f): GUARD for f in ("Sky.time_between", "equilibrium_temperature", "habitable_zone", "require_orbit", "transit")},
    ("physics", "free_step"): GUARD,                                    # impetus's cap on the speed
    **{("stellar", f): START for f in ("Sky.contact", "Sky.nearest", "Sky.slope", "root")},
    ("soorat", "require_elliptical"): GUARD, ("soorat", "circular_departure_dv"): GUARD, ("soorat", "transfer_trajectory"): PATHS,
    ("soorat", "ground_track"): PATHS}


def literals(module):
    """[(line, column, end column, text, the function it is in)] of the float literals that are not zero."""
    src = (HERE / "model" / f"{module}.py").read_text(encoding="utf-8")
    lines, out = src.encode().split(b"\n"), []

    def walk(node, owner):
        for n in ast.iter_child_nodes(node):
            name = f"{owner}.{n.name}".lstrip(".") if isinstance(n, (ast.FunctionDef, ast.ClassDef)) else owner
            if isinstance(n, ast.Constant) and type(n.value) is float and n.value != 0.0 and owner:
                out.append((n.lineno, n.col_offset, n.end_col_offset, lines[n.lineno - 1][n.col_offset:n.end_col_offset].decode(), owner))
            walk(n, name)
    walk(ast.parse(src), "")
    return out


def mutant(job):
    """(job, the largest figure seen, the case). The module's functions are replaced by the mutant's, and put back after."""
    module, (line, a, b, text, _), _ = job
    mod = importlib.import_module(f"model.{module}")
    good = (HERE / "model" / f"{module}.py").read_text(encoding="utf-8").encode()
    lines = good.split(b"\n")
    lines[line - 1] = lines[line - 1][:a] + f"({text} * 1.000001)".encode() + lines[line - 1][b:]
    try:
        exec(compile(b"\n".join(lines), module, "exec"), mod.__dict__)
        importlib.reload(C)
        return job, *largest(module, job[2])
    finally:
        exec(compile(good, module, "exec"), mod.__dict__)


def largest(module, rows):
    """(the largest figure, its case) over the cases that run the module; it stops at the first past K."""
    worst = (0.0, "")
    for case in C.CASES:
        if case.name.split(".")[0] not in (module, *USED_BY.get(module, ())):
            continue
        rng = random.Random(zlib.crc32(case.name.encode()) + 7)
        for _ in range(max(6, rows // max(1, case.cost // 4))):
            try:
                args = tuple(case.sample(rng))
            except TC.FalakError:                                        # a sampler that runs the module itself: it never fails unchanged
                return float("inf"), case.name
            try:
                f = TC.figure(case, args, case.model)
            except ArithmeticError:
                continue
            if isinstance(f, str):
                if f.startswith(("state", "presence", "NaN")):
                    return float("inf"), case.name
            elif f[0] > worst[0]:
                worst = (f[0], case.name)
        if worst[0] > TC.K:
            break
    return worst


def precision(job):
    """The largest relative difference of one case's truths at 256 and at 384 bits."""
    name, rows = job
    case, rng, worst = TC.CASES[name], random.Random(384), 0.0
    for _ in range(max(3, rows // case.cost)):
        args = tuple(case.sample(rng))
        try:
            ctx = [case.prepare(*args)] if case.prepare and not case.exact_prepare else []
        except TC.FalakError:
            continue
        with T.wide_range():
            if case.exact_prepare:
                ctx = [case.prepare(*args)]
            low = TC.as_list(case.truth(*args, *ctx))
            with T.at(384):
                high = TC.as_list(case.truth(*args, *ctx))
                for x, y in zip(low, high):
                    if isinstance(y, T.Real) and not y.is_nan() and max(abs(x), abs(y)) > ZERO:
                        worst = max(worst, float(abs(x - y) / abs(y)))
    return name, worst


def inputs():
    """One sha256 over every file the result depends on. The spec's numbers come from spec_facts.txt, which is frozen."""
    files = [*sorted((HERE / "model").glob("*.py")), *sorted((HERE / "truth").glob("*.py")),
             *(HERE / n for n in ("truth_check.py", "truth_mutants.py", "constants.py", "published.txt"))]
    return hashlib.sha256("".join(f"{f.relative_to(HERE)} {hashlib.sha256(f.read_bytes()).hexdigest()}\n" for f in files).encode()).hexdigest()


def check_record():
    """The gate: the recorded run passed, and it was of these very files."""
    digest, _, said = RECORD.read_text(encoding="utf-8").strip().partition(" ") if RECORD.exists() else ("", "", "no record")
    same = digest == inputs()
    print(f"truth_mutants --check: the record is {'of these files' if same else 'NOT of these files; run truth_mutants.py . again'}: {said}")
    return 0 if same else 1


def main(argv):
    if argv[1:2] == ["--check"]:
        return check_record()
    p = argparse.ArgumentParser(prog="truth_mutants.py")
    p.add_argument("root")
    p.add_argument("--only", default="")
    p.add_argument("--rows", type=int, default=24)
    p.add_argument("--workers", type=int, default=max(2, (os.cpu_count() or 4) // 2))
    a = p.parse_args(argv[1:])
    before = inputs()                                    # what this run is of, should a file change under it
    fork = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(a.workers, mp_context=fork) as pool:
        got = list(pool.map(precision, [(n, 12) for n in TC.CASES if a.only in n]))
    name, worst = max(got, key=lambda r: r[1])
    print(f"truth_mutants: {len(got)} cases' truths at 384 bits differ from 256 bits by at most {worst:.1e} of the value ({name})")
    jobs = [(m, x, a.rows) for m in MODULES if a.only in m for x in literals(m)]
    caught, left, used = 0, [], set()
    with ProcessPoolExecutor(a.workers, mp_context=fork) as pool:
        for (module, (line, _, _, text, owner), _), figure, _ in pool.map(mutant, jobs):
            if figure > TC.K:
                caught += 1
                continue
            why = EXPECTED.get((module, owner)) or EXPECTED.get((module, owner, text))
            used |= {(module, owner), (module, owner, text)} & EXPECTED.keys()
            if not why:
                left.append(f"model/{module}.py:{line} {owner}: {text} (figure {figure:.2g})")
    left = ["not caught: " + x for x in left]
    left += [f"expected to survive, and caught: {k}" for k in sorted(EXPECTED.keys() - used) if a.only in k[0]]
    for x in left:
        print("  " + x)
    said = f"{len(jobs)} literals made wrong by 1e-6: {caught} caught, {len(jobs) - caught} not, {len(left)} of them unexplained"
    print(f"truth_mutants: {said}")
    bad = bool(left) or worst > 1e-30
    if not a.only and not bad:
        RECORD.write_text(f"{before} {said}\n", encoding="utf-8")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
