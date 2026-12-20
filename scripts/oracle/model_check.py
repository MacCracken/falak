"""The model against the Rust text it transcribes, function by function (ADR 008).

    python3 -I -B scripts/oracle/model_check.py      # exit 1 on a difference with no reason

For every library fn of the modelled files, the Python twin must spell the same float literals (as binary64 values, with
their counts) and make the same number of calls to each math method and to each fn of these files. A dropped term, a changed
digit, a wrong exponent or a call to the neighbouring function shows here; a swapped operand does not, and is what the truth
gate and the ported tests are for. Where the truth gate changed a formula, model/v110.py holds 1.1.0's own and is the twin.
ALLOWED names the fns whose two texts must differ, each with its reason, and how. (tara 2.1.0's model_check.py, adapted.)
"""
import ast
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402

FILES = {f"{n}.rs": f"{n}.py" for n in ("orbit", "kepler", "maneuver", "cr3bp", "perturbation", "bridge", "frame", "ephemeris",
                                        "transfer", "propagate", "nbody")}
FILES["integration/soorat.rs"] = "soorat.py"
MATH = {"abs_": "abs", "max_": "max", "min_": "min", **{n: n for n in (
    "sin", "cos", "sin_cos", "tan", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh", "asinh", "atanh", "exp", "ln", "cbrt",
    "hypot", "powf", "powi", "sqrt", "floor", "ceil", "rem_euclid", "copysign", "signum", "to_radians", "to_degrees", "clamp")}}

# Calls the model does not spell: a NaN test is `x != x`, a constructor is a tuple, a collection's length is Python's, and the
# finite tests over a whole state are all(...). Zeros are not compared either: a zero vector is one name here.
SILENT = {"is_nan", "is_empty", "len", "element_array", "gravitational_parameter", "OrbitalElements::new", "LambertGeometry::new",
          "HohmannSpeeds::new", "OctreeNode::new", "KeplerArc::new", "is_finite"}
# The fns whose numbers constants.py compares with their sources: the model reads them from there.
TABLES = {"precession_angles", "nutation", "iau1980_fundamental_arguments", "mean_obliquity", "gmst", "planetary_position", "lunar_position"}
# Rust's name → the model's, where they differ: free functions for methods, and v110's for propagate::kepler.
RENAMED = {
    **{f"OrbitalElements::{n}": n for n in ("new", "periapsis", "apoapsis", "semi_latus_rectum", "is_elliptical", "is_circular",
                                            "is_parabolic", "is_hyperbolic")},
    "ImpulsiveBurn::new": "burn_magnitude", "HohmannSpeeds::new": "HohmannSpeeds::__init__", "LambertGeometry::new": "LambertGeometry::__init__",
    "KeplerArc::new": "KeplerArc::__init__", "encke_rectified_counted": "encke_rectified", "System::new": "System::__init__",
    "OctreeNode::new": "OctreeNode::__init__", "compute_accelerations_into": "compute_accelerations",
    "compute_accelerations_barnes_hut_with": "compute_accelerations_barnes_hut", "AdaptiveOptions::is_valid": "options_valid",
    "TransferTrajectory::from_lambert": "transfer_trajectory", "GroundTrack::from_elements": "ground_track",
    "OrbitPath::from_elements_eci": "orbit_path", "MeanElements::new": "mean_elements_new"}
# The fns whose formula the truth gate changed: their twin is in v110.py.
V110 = {("kepler.rs", n) for n in ("solve_kepler_elliptic", "solve_kepler_hyperbolic", "eccentric_to_mean_anomaly", "mean_to_true_anomaly", "true_to_mean_anomaly",
                                   "radius_at_true_anomaly", "semi_latus_rectum_from", "elements_to_state", "state_to_elements")}
V110 |= {("propagate.rs", n) for n in ("kepler", "kepler_to_state", "KeplerArc::new", "KeplerArc::state_at")}
V110 |= {("perturbation.rs", "third_body_acceleration"), ("frame.rs", "ecef_to_geodetic"), ("frame.rs", "true_obliquity"),
         ("frame.rs", "equation_of_equinoxes"), ("ephemeris.rs", "eclipse_conical"), ("ephemeris.rs", "overlap_fraction")}
V110 |= {("maneuver.rs", n) for n in ("propellant_mass_fraction", "max_delta_v", "low_thrust_spiral", "edelbaum_delta_v")}
V110 |= {("transfer.rs", n) for n in (
    "hohmann", "bi_elliptic", "phasing", "combined_maneuver", "combined_maneuver_optimal", "HohmannSpeeds::new",
    "HohmannSpeeds::separate_delta_v", "HohmannSpeeds::burn1", "HohmannSpeeds::burn2", "HohmannSpeeds::split_slope",
    "HohmannSpeeds::split_is_convex", "HohmannSpeeds::optimal_split", "HohmannSpeeds::refine_split", "rotation_delta_v",
    "rotation_delta_v_derivs", "lambert_scaled_tof", "lambert_solve_z", "lambert_newton", "lambert_solve_velocities", "multi_rev_interval",
    "lambert_scaled_tof_d2", "lambert_min_z", "lambert_solve_branch", "lambert_semi_major_axis", "lambert_multi_rev",
    "lambert_min_time_of_flight")}
# (file, Rust fn) → why it has no Python twin of its own.
NO_TWIN = {("orbit.rs", "<OrbitalElements as TryFrom<RawOrbitalElements>>::try_from"): "JSON's validation calls orbit.new (P5)",
           ("kepler.rs", "StateVector::new"): "a tuple", ("perturbation.rs", "AtmosphereParams::new"): "a tuple",
           ("propagate.rs", "element_array"): "elements are a tuple", ("nbody.rs", "Body::new"): "a tuple",
           ("nbody.rs", "Body::with_mu"): "a tuple", ("nbody.rs", "System::len"): "Python's", ("nbody.rs", "System::is_empty"): "Python's",
           ("nbody.rs", "<System as <'de>serde::Deserialize<'de>>::deserialize"): "JSON's validation (P5)",
           ("nbody.rs", "restore_state"): "the saved lists are put back", ("nbody.rs", "body_state_is_finite"): "_finite, over the system",
           ("nbody.rs", "step_adaptive"): "step_adaptive_with's defaults", ("nbody.rs", "AdaptiveOptions::new"): "arguments",
           ("nbody.rs", "AdaptiveOptions::with_extrapolation"): "an argument", ("nbody.rs", "extrapolate_state"): "in step_adaptive_with",
           ("integration/soorat.rs", "OrbitPath::from_elements"): "orbit_path with eci false",
           **{("maneuver.rs", f"ImpulsiveBurn::{n}"): "burn_magnitude of one component" for n in ("prograde", "retrograde", "normal", "radial")},
           **{("maneuver.rs", n): "a list" for n in ("ManeuverPlan::new", "ManeuverPlan::add_burn", "ManeuverPlan::remove_burn",
                                                      "ManeuverPlan::total_time", "ManeuverPlan::len", "ManeuverPlan::is_empty",
                                                      "<ManeuverPlan as Default>::default")},
           ("maneuver.rs", "ManeuverPlan::total_delta_v"): "total_delta_v"}
# (file, Rust fn) → ({literal or call: Rust's count less Python's}, why).
ALLOWED = {
    ('orbit.rs', 'OrbitalElements::semi_latus_rectum'): ({'1.0': -1},
        "(1 − e)(1 + e), as kepler.semi_latus_rectum_from, which must give the same bits"),
    ('bridge.rs', 'luminosity_to_habitable_zone_au'): ({'3.828e+26': 1},
        "the constant is constants.py's"),
    ('bridge.rs', 'stellar_luminosity'): ({'5.670374e-08': 1},
        "the constant is constants.py's"),
    ('bridge.rs', 'temperature_to_mass_kg'): ({'1.989e+30': 1, '5778.0': 1},
        "the constants are constants.py's"),
    ('bridge.rs', 'obliquity_forcing'): ({'23.44': 1},
        "the constant is constants.py's"),
    ('ephemeris.rs', 'lunar_position'): ({'cos()': -2},
        "the two distance terms of A12"),
    ('transfer.rs', 'combined_maneuver'): ({'abs()': 2, 'burn1()': -1, 'burn2()': -1, 'rotation_delta_v()': 2},
        "burn1 and burn2, which Rust writes out"),
    ('transfer.rs', 'HohmannSpeeds::separate_delta_v'): ({'abs()': 2},
        "coplanar1 and coplanar2 hold the two differences"),
    ('transfer.rs', 'lambert'): ({'1.0': -2},
        "the second half of the turn is solved from its end"),
    ('transfer.rs', 'LambertGeometry::new'): ({'0.5': -1, 'sqrt()': -1},
        "sin(θ/2), for the velocities"),
    ('integration/soorat.rs', 'TransferTrajectory::from_lambert'): ({'require_finite_vec3()': -2},
        "1.1.0 looks at neither the far end nor the velocity there, and gives a Δv of NaN for one that is (API row 24)"),
    ('integration/soorat.rs', 'GroundTrack::from_elements'): ({'elements_to_state()': 1, 'kepler()': 1, 'kepler_to_state()': -1},
        "1.1.0 writes kepler_to_state's two steps out here; the port calls it, and so has A17's repair"),
    ('propagate.rs', 'kepler_to_state'): ({'kepler()': 1},
        "it calls propagate_kepler, kepler's name in v110"),
    ('propagate.rs', 'rk4_step'): ({'add3()': -1},
        "the perturbation is added by add3"),
    ('propagate.rs', 'encke_rectified'): ({'0.5': -1, '1.0': -1, 'add3()': -4, 'dot3()': -2, 'encke_rectified_counted()': 1, 'encke_rk4_step()': -1, 'finite_state()': -2, 'kepler_to_state()': -1, 'plan_fixed_steps()': -1, 'require_all_finite()': -1, 'require_finite()': -1, 'sqrt()': -2, 'state_at()': -1, 'step_bounds()': -1, 'validate_mu()': -1},
        "one function where Rust has a wrapper and its counted body, which is compared"),
    ('propagate.rs', 'brouwer_lyddane_map'): ({'wrap_two_pi()': 1, 'wrap_pi()': -2},
        "M is wrapped by the callers, so that mean_to_osculating can solve with the unwrapped one; and Ω and ω are taken to (−π, π] before their sum (A30)"),
    ('propagate.rs', 'anomalies_from_mean'): ({'solve_kepler_elliptic()': 1, 'wrap_pi()': 1},
        "the solver that keeps M's sign, as in A16; the E it gives needs no wrap (A30)"),
    ('propagate.rs', 'osculating_to_mean'): ({'wrap_two_pi()': -1},
        "the same"),
    ('propagate.rs', 'osculating_to_mean_brouwer'): ({'wrap_two_pi()': -1},
        "the same"),
    ('nbody.rs', 'System::kinetic_energy'): ({'0.5': -1, 'kinetic_energy()': 1},
        "Body::kinetic_energy written out"),
    ('nbody.rs', 'compute_accelerations'): ({'compute_accelerations_into()': 1, 'sqrt()': -1},
        "one function with compute_accelerations_into, which is compared"),
    ('nbody.rs', 'compute_accelerations_barnes_hut'): ({'0.5': -2, '1.0': -1, 'abs()': -1, 'add_acceleration()': -1, 'compute_accelerations_barnes_hut_with()': 1, 'insert()': -1, 'max()': -4, 'min()': -1, 'set_barnes_radius()': -1},
        "one function with _with, which is compared"),
    ('nbody.rs', 'compute_accelerations_barnes_hut_with'): ({'0.5': 2, 'add_acceleration()': 1},
        "half of the extent and the two const-generic calls are one each"),
    ('nbody.rs', 'step_leapfrog'): ({'compute_accelerations_into()': 2},
        "compute_accelerations"),
    ('nbody.rs', 'step_rk4'): ({'0.5': 2, '1.0': -1, '2.0': 2, 'compute_accelerations_into()': 4},
        "the stages and the two combinations are loops"),
    ('nbody.rs', 'step_adaptive_with'): ({'15.0': -2, 'body_state_is_finite()': 2, 'extrapolate_state()': 1, 'is_valid()': 1, 'restore_state()': 2},
        "its private helpers written out"),
}


def python_fns(path):
    """{qualified name: (literals' bits counted, calls counted)} of a module's functions, nested ones in their parent."""
    out = {}

    def visit(node, owner):
        for n in node.body:
            if isinstance(n, ast.ClassDef):
                visit(n, n.name + "::")
            elif isinstance(n, ast.FunctionDef):
                lits, calls = Counter(), Counter()
                for x in ast.walk(n):
                    if isinstance(x, ast.Constant) and type(x.value) is float:
                        lits[M.bits(x.value)] += 1
                    if isinstance(x, ast.Call):
                        f = x.func
                        name = f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else ""
                        if name == "new" and isinstance(f.value, ast.Name):
                            name = f.value.id + "::new"
                        calls[MATH.get(name) or name] += 1
                out[owner + n.name] = (lits, calls)
    visit(ast.parse(path.read_text(encoding="utf-8")), "")
    return out


def compare(want_l, want_c, got_l, got_c, known):
    diff = {f"{M.from_bits(b)!r}": want_l[b] - got_l[b] for b in want_l.keys() | got_l.keys() if b and want_l[b] != got_l[b]}
    diff |= {f"{k}()": want_c[k] - got_c[k] for k in want_c.keys() | got_c.keys() if k in known and want_c[k] != got_c[k]}
    return dict(sorted(diff.items()))


def main():
    known = ({n for f in FILES for c in R.fn_calls(f).values() for n in c} | set(MATH.values())) - SILENT
    old = python_fns(HERE / "model" / "v110.py") if (HERE / "model" / "v110.py").exists() else {}
    fns = same = 0
    problems, used = [], set()
    for file, name in FILES.items():
        py = {**python_fns(HERE / "model" / name), **{k: old["propagate_kepler" if (file, k) == ("propagate.rs", "kepler") else RENAMED.get(k, k)] for f, k in V110 if f == file}}
        lits, calls = R.float_literals(file), R.fn_calls(file)
        for rust in calls:
            twin = rust if (file, rust) in V110 else RENAMED.get(rust, rust)
            if twin not in py:
                if (file, rust) in NO_TWIN:
                    used.add((file, rust))
                else:
                    problems.append(f"{file}: {rust} has no twin in model/{name}")
                continue
            fns += 1
            diff = compare(Counter(M.bits(M.from_decimal(x)) for x in lits.get(rust, [])), Counter(calls[rust]), *py[twin], known)
            if rust in TABLES:
                diff = {k: v for k, v in diff.items() if k.endswith("()")}
            want, why = ALLOWED.get((file, rust), ({}, ""))
            if (file, rust) in ALLOWED:
                used.add((file, rust))
            if diff == want:
                same += not diff
            else:
                problems.append(f"{file} {rust}: Rust less Python {diff}" + (f", allowed {want}: {why}" if want else ""))
    problems += [f"{k}: listed as an exception, and not one" for k in (*ALLOWED, *NO_TWIN) if k not in used]
    for p in problems:
        print("  " + p)
    print(f"model_check: {fns} functions, {same} with the spec's literals and calls, {len(ALLOWED)} differ as listed, "
          f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
