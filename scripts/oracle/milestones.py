"""Which milestone carries each item of the spec (port plan §7), and which modules have landed.

`LANDED` is the one list a module's part edits: surface_parity.py then requires the module's whole surface, and
rust_test_ledger.py its tests and benches. (tara 2.1.0's script, for falak's modules.)
"""

# Module files whose part has landed, and "M9" for the integration tests, the doc tests and the examples.
LANDED = ["error.rs", "logging.rs", "lib.rs", "integration/mod.rs", "orbit.rs", "kepler.rs", "frame.rs", "ephemeris.rs", "perturbation.rs",
          "cr3bp.rs", "maneuver.rs", "transfer.rs", "nbody.rs", "propagate.rs", "bridge.rs", "integration/soorat.rs", "M9"]

ORDER = ["M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9"]
FILES = {
    "error.rs": "M1", "logging.rs": "M1", "lib.rs": "M1", "integration/mod.rs": "M1", "orbit.rs": "M2", "kepler.rs": "M2",
    "ephemeris.rs": "M3", "frame.rs": "M3", "bridge.rs": "M4", "cr3bp.rs": "M4", "maneuver.rs": "M4", "perturbation.rs": "M4",
    "transfer.rs": "M5", "nbody.rs": "M6", "propagate.rs": "M7", "integration/soorat.rs": "M8"}

# Tests that call a later module than their own, read from the spec's test code and the helpers it calls.
LATER = {
    ("src/maneuver.rs", "low_thrust_spiral_vs_hohmann"): "transfer.rs",
    **{("src/transfer.rs", t): "propagate.rs" for t in (
        "lambert_recovers_known_orbit", "lambert_multi_rev_der_example", "lambert_multi_rev_reaches_target",
        "lambert_multi_rev_at_and_below_min_tof", "lambert_multi_rev_many_revolutions")}}

# Benches whose name is not `<fn>(…)`, `<module>::<fn>(…)` or `<Type>::<fn>` of the spec.
BENCHES = {"nbody_leapfrog_step(2)": "nbody.rs", "nbody_rk4_step(2)": "nbody.rs", "barnes_hut(200;theta=0.5)": "nbody.rs",
           "barnes_hut_with(200;theta=0.5;Barnes)": "nbody.rs", "nbody_step_adaptive_with(2;extrapolated)": "nbody.rs"}


def of_test(file, test):
    """(milestone, due) of a Rust test: its module's, or the later one it calls; an integration or doc test is M9's."""
    if not file.startswith("src/") or test.startswith("doc "):
        return "M9", "M9" in LANDED
    own = file.removeprefix("src/")
    needs = LATER.get((file, test), own)
    return FILES[needs], own in LANDED and needs in LANDED


def of_bench(name, fns):
    """(milestone, due) of a criterion bench, `fns` being {fn name, also as `Type::fn`: its file}."""
    base = name.split("(")[0]
    head, _, last = base.rpartition("::")
    file = BENCHES.get(name) or (f"{head}.rs" if f"{head}.rs" in FILES else fns.get(base, fns.get(last)))
    return FILES[file], file in LANDED
