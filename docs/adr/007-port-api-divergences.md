# 007 — The divergence register from Rust 1.1.0

**Status**: Accepted (rows are appended as the port finds them, never renumbered)
**Date**: 2026-12-18

## Context

The port carries every 1.1.0 function and feature ([ADR 006](006-cyrius-port-rust-spec-accuracy-reference.md)), but Cyrius
is not Rust, and accuracy rather than 1.1.0 decides values. Consumers moving from 1.x need one list of what differs.

## Decision

Every observable difference from 1.1.0 has a row here. An item of 1.1.0's public surface with neither a Cyrius counterpart
nor a row fails the surface gate. The [migration guide](../guides/migration-2.0.md) is written from this register.

### The API

| # | Rust 1.1.0 | Cyrius 2.0.0 | Compared by |
|---|---|---|---|
| 1 | methods, `new`, `Default` | `falak_<type>_<method>(p, …)`, `falak_<type>_new(out, …)`, `falak_<type>_default(out)` | per function |
| 2 | `Result<T, FalakError>`, `FalakError` | the function returns a `FALAK_ERR_*` code, `FALAK_ERR_NONE` on success, fills its result through an out-pointer, and takes an `err: *FalakError`, which may be 0, for the message | code and text, class A |
| 3 | `From<std::io::Error> for FalakError` | not carried: falak does no I/O. The `IO` code stays, so 1.x's variant order holds | — |
| 4 | `[f64; 3]`, `[f64; 6]`, and tuples of more than three values | inline records passed by pointer, results through an out-pointer (D9) | element-wise |
| 5 | `&PerturbationFn`, `Option<&PerturbationFn>` | `cb(ctx, call)`; a null `cb` is `None`, and for Encke's method, which takes no `None` in 1.1.0, no perturbation ([ADR 011](011-perturbation-callbacks.md)) | class T |
| 6 | `Option<T>` results and fields | a presence flag plus the value | class A |
| 7 | `Vec` and `String` fields | owned arrays and byte strings with `_init`, `_drop` and `_clone`; an allocation failure returns `FALAK_ERR_OUT_OF_MEMORY` where Rust aborts | element-wise |
| 8 | `step_leapfrog`, `step_rk4` and `compute_accelerations*` cannot fail | they allocate, so they return a code (D11) | class T |
| 9 | `#[non_exhaustive]` enums | integer `FALAK_*` members, append-only, with the `_ =>` arm. A number that is no member is refused | class A |
| 10 | counts and revolutions as `usize`, `u32` or `u64` | a negative one, or one past the Rust type's range, is `FALAK_ERR_INVALID_PARAMETER` | tests |
| 11 | glibc's functions, and `powi` by repeated multiplication | correctly rounded ([ADR 009](009-correct-rounding-and-rust-float-semantics.md)) | class F, listed |
| 12 | the `physics` feature | a reserved name, not in 2.0's `cyrius.cyml` (D6); since 2.1.0 the bridge to impetus ([ADR 014](014-physics-bridge.md)) | — |
| 13 | `Debug` text on every type | not carried: JSON is the text form (D16) | — |
| 14 | the `logging` feature and tracing's line format | `-D FALAK_LOGGING`, and sakshi's line format (D14) | each span's and event's level and name |
| 15 | a float read from JSON can be off in the last place, because serde_json was built without `float_roundtrip` (measured by tara, its ADR 002 row 15) | correctly rounded, so every value written reads back to the bit | class A |
| 16 | `propagate::f`, `nbody::f`, `cr3bp::f`, and every other `module::f` | `falak_propagate_f`, `falak_nbody_f`, `falak_cr3bp_f`: these modules' names say what their functions work on. The others drop theirs: `falak_hohmann`, `falak_gmst` (D5) | the surface gate, which lists every name |
| 17 | the aliases `MassRatio` (an `f64`) and `Result` | not carried: an `f64`, and row 2 | — |
| 18 | building an error's message aborts the process when memory runs out | the code stands and the message is empty | `tests/foundation.tcyr` |
| 19 | in a JSON member the type does not have, serde_json passes over a lone surrogate escape and nesting of any depth | such a document is refused when a string in it holds a lone surrogate escape, or past 128 open containers (bayan's limits) | golden rows, class A |
| 20 | a `usize` read from JSON (`TransferTrajectory.burns`' indices) goes up to 2⁶⁴ − 1 | up to 2⁶³ − 1; a larger one is refused as out of range (row 10). No array is that long | golden rows, class A |
| 21 | `FALAK_LOG` and `init_with_level`'s default are tracing-subscriber filters: levels by module, library, span and field | one level for the whole process, as sakshi has. An item is a level or `falak=<level>`. A `FALAK_LOG` that names anything else is refused with a warning, and the default holds; in a default such an item is passed over, and with none left the level is `error`. On Windows an empty variable reads as unset, where 1.1.0 is off | golden rows, class A |
| 22 | `logging::init` and `init_with_level` return nothing | `falak_log_init` and `falak_log_init_with_level` return the level in force, 0 (off) to 5 (trace). As in 1.1.0, the first call decides | `tests/logging.tcyr` |
| 23 | a span carries its function's arguments as fields, and tracing prints it only around an event | a span carries its name, `falak::kepler::orbital_period`, and sakshi writes a line where it opens and one with its time where it closes | each span's level and name, and that it closes, by `surface_parity.py` |
| 24 | a function that returns a `Result` can return `Ok` with a NaN or an infinity in it, when finite arguments are past what an f64 can follow: `hohmann` between radii of 10¹⁷⁰ m, `planetary_position` in 206,700 years | since 2.0.1, `FALAK_ERR_MATH`, "<function>: result is inf". A success is finite numbers, whatever the function | golden rows, and `sweep.py`'s hostile ones |
| 25 | `OrbitPath::from_elements` draws a path from elements that `OrbitalElements::new` refuses, and `TransferTrajectory::from_lambert` looks at neither `r2` nor the velocity there | since 2.0.1 both are checked as everywhere else | golden rows, `tests/soorat.tcyr` |

### Accuracy

Values the port repairs (D4). The candidates are the R rows of the [port plan](../development/falak-port-plan.md) §3.3. **A
row is added here when probe P3 or P4 confirms its candidate**, with 1.1.0's value or formula, the accurate one and the
measured difference. Each constant is the exact value of the expression named, rounded once to binary64
(`scripts/oracle/constants.py`, which holds the sources and fails if a value moves).

**A1–A12 are P3's and P8's, accepted by the maintainer on 2026-12-19.**

| # | Where | 1.1.0 | 2.0.0 | Source | What it moves |
|---|---|---|---|---|---|
| A1 | `SECONDS_PER_SIDEREAL_DAY`, and `EARTH_ROTATION_RATE` with it | 86164.0905 s; 7.292115857915991e-5 rad/s | 86164.09053083288 s; 7.292115855306587e-5 rad/s | Aoki et al. 1982, as the IERS lists it | 14 mm a day at the equator. `gmst` already had the right ratio, so the two disagreed |
| A2 | `STANDARD_REFRACTION` | −0.0098901995 | −34′ = −0.009890199094634533 | USNO; 1.1.0's own documentation | 4e-10 rad |
| A3 | `WGS84_F`, `WGS84_E2` | computed in binary64, each 1 ulp low | the exact values rounded once: 0.003352810664747481, 0.006694379990141317 | WGS-84 | the last bit: under 1 nm |
| A4 | `J2_EARTH` | 1.08263e-3 | 1.0826261738522225e-3 | EGM2008, WGS-84's gravity model | 3.5e-6 relative: up to 3 m a day at 7000 km |
| A5 | `J3_EARTH` | −2.5326e-6, EGM96's value cut short | −2.5324105185677225e-6 | EGM2008; JPL's DE440 agrees | 7.5e-5 relative |
| A6 | `MU_SUN` | 1.32712440018e20 | 1.3271244004127946e20 m³/s² | JPL DE440 | 1.8e-10 relative: 82 m a year along the Earth's orbit |
| A7 | `SOLAR_PRESSURE_1AU` | 4.56e-6, which is 1367 W/m² | 1361 W/m² / c = 4.53980733564685e-6 N/m² | IAU 2015 Resolution B3 | **0.44 %** of every `srp_acceleration` |
| A8 | σ in `stellar_luminosity` | 5.670374e-8 | 2π⁵k⁴/(15h³c²) = 5.6703744191844294e-8 | CODATA 2022, exact | 7.4e-8 relative |
| A9 | M☉ and T☉ in `temperature_to_mass_kg` | 1.989e30 kg, 5778 K | GM☉/G = 1.9884098706980507e30 kg, 5772 K | IAU 2015 Resolution B3, CODATA | 0.14 % of the mass. tara 2.1.0 has the same two |
| A10 | `mean_obliquity`, and through it `true_obliquity` and `equation_of_equinoxes` | IAU 2006 without its t⁴ and t⁵ | all six terms | ERFA `obl06`, USNO Circular 179 eq. 5.12 | 0.0005″ at 5 centuries, 0.01″ at 10 |
| A11 | `lunar_position`: the rate of L′, and the Sun's-anomaly term | 481267.8813436 °/cy; 0.186 | 481267.88123421 °/cy; 0.185 | Meeus ch. 47, which 1.1.0 cites, as ERFA and S. Keys transcribe it | 0.4″ a century; 3.6″ |
| A12 | `lunar_position`, distance | three terms: up to 1592 km off, where its documentation says ~1000 km | two more terms of the same table, −569.925 cos 2M′ and +246.158 cos(2D − 2M′): at most 945 km | Meeus ch. 47; measured against JPL DE441 | up to 816 km |

**A13–A26 are P4's, accepted by the maintainer on 2026-12-19.** Each keeps the
function's signature, guards, messages and conventions, and changes the formula inside. "Off by" is 1.1.0's error where it is
worst, in the sweep or in the setup named; "port" is the same for the new form.

| # | Where | 1.1.0 | 2.0.0 | Off by | Port |
|---|---|---|---|---|---|
| A13 | `state_to_elements`: i, Ω, ω, ν | an arccosine of a normalised product | `atan2` of the sine and cosine parts | 2.1e-8 rad near 0 and π: 0.9 m at GEO | 1 ulp of π |
| A14 | `ecef_to_geodetic` | altitude `p/cos φ − N`; latitude stops at 1e-12 rad | `p cos φ + z sin φ − a√(1 − e² sin²φ)`; stops at 1e-15 | 4.5 m beside a pole; 6e-15 rad | 1 nm; 1 ulp |
| A15 | `radius_at_true_anomaly`, `elements_to_state`, the semi-latus rectum | `1 − e²` over `1 + e cos ν` | `(1 − e)(1 + e)` over `(1 − e) + 2e cos²(ν/2)` | 46 m in 1.5e10 m, near the apoapsis as e → 1 | 1 ulp |
| A16 | `eccentric_to_mean_anomaly`, `true_to_mean_anomaly`, `mean_to_true_anomaly`, `propagate::kepler` | `E − e sin E`; a small negative M is taken to 2π − \|M\| | `(1 − e)E + e(E − sin E)`; an M in [−π, π] is solved as it is | 3e-11 rad after `propagate::kepler` near a periapsis, 5·10⁴ times what the inputs leave open. The first three pass by themselves; it needs them | 1 ulp |
| A17 | `propagate::kepler_to_state`, and `GroundTrack::from_elements`, which writes the same out (accepted with M8) | elements at the new ν, then their state | the state from the eccentric anomaly | 0.05 mm at 4e8 m, e = 0.999; 63 m in 1.1e10 m, e → 1 | 1 ulp |
| A18 | `encke_rectified`'s reference arc | the difference of two eccentric anomalies | the same, and one Newton step on Kepler's equation for the difference | a short step's velocity loses up to 5 digits | 1 ulp |
| A19 | `third_body_acceleration` | `μ(d/d³ − s/s³)` | Battin's `−μ/d³(r + f(q)s)`, which Encke's method here uses already; its 1 + q = (d/s)² is held at 0 or more, since beside the third body it can round below | **the Sun on a low orbit: 3e-12 of it, at worst 2e-11** | 1e-15 |
| A20 | `propellant_mass_fraction`, `max_delta_v` | `1 − exp(−x)`, `ln(1/(1 − f))` | `−expm1(−x)`, `−log1p(−f)` | 1e-10 of it for 1 mm/s, 1e-7 for 0.01 mm/s | 1 ulp |
| A21 | `edelbaum_delta_v` | the law of cosines | `√((v₁ − v₂)² + 4v₁v₂ sin²(θ/2))`, the difference from the radii | the whole value for equal radii and a nanoradian | 1 ulp |
| A22 | `hohmann`, `bi_elliptic`, `phasing`, `combined_maneuver`, `combined_maneuver_optimal` | differences of nearly equal speeds; `savings` as a difference of two totals; and for radii far apart `2/r − 1/a`, beside the far one | each difference in closed form, and the far speed from the radii's ratio; `savings` likewise, and the best split chosen by it | `phasing` by 2e-6 of it for a tiny angle; `savings` by the last digit of the totals, which can be all of it. `hohmann` by 4e-9 of it for a 1 m change: **the only one that passes the gate as it was** (12.7 of 16), changed because the plan's R6 names it | 1 ulp |
| A23 | `true_obliquity`, `equation_of_equinoxes` | the 9-term nutation, with no accuracy stated | the 106-term series. `nutation` itself stays as documented | 0.03″ and 0.08″ in this sweep | 1 ulp |
| A24 | `eclipse_conical` | an arccosine for the separation; the overlap from differences | `atan2`; the two segments from Heron's formula and `x − sin x` | 2e-12 of the disc | 2e-14 |
| A25 | `lambert` | Newton stops at 1e-12 of the time of flight; v₁ = (r₂ − f r₁)/g | one step more; the velocities along and across each radius, where the small cos(θ/2) divides out; the second half of a turn solved from its end | 1.2e-8 m/s at 179.99°; 1e-11 of v for fast transfers | 2e-11 m/s |
| A26 | **`lambert_multi_rev`, `lambert_min_time_of_flight`: another unknown** | solves for z ≈ (2πN)² | solves for the angle within the last turn | **misses r₂ by 12 mm at N = 1000 and 1.2 m at 10⁴ (medians over many orbits; the 1 mm and 0.1 m it documents hold for the orbit named there); refuses about half the requests at 10⁵ and, as documented, all from 10⁶** | 0.03 mm and 0.3 mm; solves for every N that a `u32` holds |

A26 also changes one message: a stalled solve names h, the angle, where 1.1.0 names z.

**A27 and A28 were found while M2 was ported, and accepted by the maintainer on 2026-12-19.** The golden rows' branch points
include the smallest f64s, which P4 had not sampled; the truth gate draws them now. Both are termination tests (D13). No orbit has
anomalies this small.

| # | Where | 1.1.0 | 2.0.0 | Off by | Port |
|---|---|---|---|---|---|
| A27 | `solve_kepler_elliptic`, and through it `mean_to_true_anomaly` | for 0 < \|M\| below about 1e-56 it runs out of steps and returns `ConvergenceError`, where its documentation says it converges for every e, "including e → 1 with M → 0" | where E³'s term is below the rounding, E is M/(1 − e) | refuses 109 of 1,500 samples of every size | 5 of 16 |
| A28 | `solve_kepler_hyperbolic` | stops when a step is below 4ε max(\|H\|, 1), which for a small H is no test of H | below 4ε \|H\|; and H is 0 at M = 0 | every digit: 9e-38 for 1.6e-245. Past the gate's bound from \|M\| of about 1e-26 down | 3 of 16 |

**A29 was found while M4 was ported, and accepted by the maintainer on 2026-12-19.** It is the loss that A21 and A22 repair in the functions beside it, and
the plan's list had missed this one. 1.1.0's form passes the truth gate, as `hohmann`'s does (A22), because half a last place in a
radius moves the result by as much. It is changed under D4, as a formula that loses digits its inputs determine.

| # | What | 1.1.0 | 2.0.0 | 1.1.0 is off by | 2.0.0 is off by |
|---|---|---|---|---|---|
| A29 | `low_thrust_spiral`: `delta_v`, and through it `transfer_time` and `revolutions` | `\|v₁ − v₂\|` and `v₁⁴ − v₂⁴`, differences of nearly equal speeds | the difference from the radii, v²(Δr/r)/(v₁ + v₂) with the inner orbit's v, as in A21; the fourth powers in their factors | 8e-9 of it for radii 1 to 100 m apart, 7e-7 for less than a metre | 4e-16, and 8e-16 for the turns |

**A30 was found while M7 was ported, and accepted by the maintainer on 2026-12-19.** It is the loss that A16 repairs in `propagate::kepler`, in the maps of the mean
elements. The truth gate did not show it because it drew no ellipse longer than e = 0.75 and no angle outside [0, 2π); it draws both now.

| # | Function | 1.1.0 | The port | 1.1.0's error | The port's |
|---|---|---|---|---|---|
| A30 | `mean_to_osculating`, and for angles of another turn `osculating_to_mean` and `osculating_to_mean_brouwer` | a small negative M is taken to (−π, π] by way of 2π, and ω is what is left of a sum of Ω, ω and M as they are given | an angle that is in (−π, π] already stays as it is, and Ω and ω are taken there before the sum | the true anomaly by 6e-12 rad just before the periapsis at e = 0.998, 10⁴ times what the inputs leave open; ω by up to 2e-14 for angles of up to 50 rad | 14 of 16 at worst over some 7,500 rows, and mostly under 4 |

**A31 to A34 were found by the audit after 2.0.0, and accepted by the maintainer on 2026-12-20**, with rows 24 and 25 above. 1.1.0 and 2.0.0 have all four; 2.0.1 repairs them.

| # | Function | 1.1.0 and 2.0.0 | 2.0.1 | Their error | Its error |
|---|---|---|---|---|---|
| A31 | `solve_kepler_hyperbolic`, for e from about 9·10³⁰⁷ | the slope is infinite, so the step is 0, and the starting guess passes for the root | a `ConvergenceError`, as past the same size of M | all of it: 0.59 for 1.1·10⁻³⁰⁸ | none |
| A32 | `ecef_to_geodetic`, within some 800 km of the Earth's centre | ten rounds that close in by a fixed part each, and then whatever they have | where ten do not do, the latitude by halving | the place is 5 m off at 60 km of the centre, and at 30 km 619 m, or 872 m in 1.1.0 | 10 nm |
| A33 | `eclipse_conical`, for a body that is behind the Sun | its disc is in the Sun's, so it hides that part: a penumbra of 0.26 % for Jupiter from beyond the Sun | nothing behind the Sun hides it, as in `eclipse_cylindrical` | the state | none |
| A34 | `lambert`, the short way, at some 3·10⁴ times the circular speed and more: an ordinary flyby of a small body | refused as not converged, because the unknown z cannot tell the time of flight there | solved: the velocities hardly depend on z, and take what does from the time | refuses 82 of 169 at 1·10⁵ to 3·10⁵ times, and all from 3·10⁶ | 3.1 of K = 16 |

`planetary_position` is not here: it is JPL's Table 1 to the digit. What changes is its documentation, which calls JPL's
nominal errors the accuracy. They hold as rms errors, not as limits ([P8](../development/port-parity.md)).

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
