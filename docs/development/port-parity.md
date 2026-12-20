# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 5](falak-port-plan.md). The worst truth rows
and class F reports join as modules land.

## P1 — the language forms, and what D9's and D10's shapes cost (2026-12-18, cyrius 6.7.21)

**Forms** (`scripts/probes/p1_lang.cyr`): 40 checks on raw bits, 0 failed, with the same output on x86_64 ELF, aarch64
(qemu) and PE (wine). They cover records inside records, their sizes, copies and out-pointers; a six-value out-record and a
mixed integer and float return; recursion 80 levels deep over an arena; Rust's `rem_euclid`, `copysign`, `min`, `max`,
`clamp` and `total_cmp` rules and its saturating casts on the stdlib's helpers; positional literals; an enum with a `_ =>`
arm; and the callback of ADR 011 in every form: none, a plain function, a function with a context it writes to, a closure
that captures an f64, an address and an integer, and a closure that outlived the function that made it.

**One fact that shapes the modules: the address of a field is not taken.** `&s.position` is refused, and the compiler names
the form it wants, `&s + offsetof(P1State, position)`. Passed through a fn declared `: *FalakVec3` that returns its argument,
it is silent. So a function that takes a vector by pointer is called on a record's inner vector that way.

**Costs** (`scripts/probes/p1_layout.cyr`, `run.sh --timing`), the least of seven processes on one pinned core, each the
least of 101 alternating rounds. Taken on 2026-12-19 at cyrius 6.7.23 on a quiet host (load average 0.7). At 6.7.22 each form of the
pair loop and the stage took 9 to 12 ns more, in the same order, and so did the first figures, of a busy host.

| Shape | Form | ns an operation | Spread of the minima |
|---|---|---:|---:|
| a pair of the N-body loop | typed records, `b.position.x` | 19.6 | 5.3 % |
| | raw loads and f64 locals | 31.2 | 4.6 % |
| | records, with a vector helper called twice | 25.9 | 4.3 % |
| the tree walk's opening test | one criterion compiled in | 3.8 | 5.1 % |
| | the criterion as a run-time flag | 4.3 | 4.8 % |
| | the loop alone | 1.7 | 5.6 % |
| one stage of Cowell's method | the perturbation written in | 14.0 | 3.9 % |
| | through the callback | 25.2 | 3.9 % |

Every form of a shape gave the same bits.

**Decisions.** D9: typed records everywhere, the pair loop included; raw loads buy nothing. D11 and §1.2 row 12: one tree
walk with the criterion as an integer argument, where Rust compiles two. D10's record stands: it costs 11 ns a call, most of a stage's
own arithmetic here, and nothing else gives all three kinds of callback on Windows.

**At cyrius 6.7.22, 6.7.23 and 6.7.24** (2026-12-19) the forms pass again on the three targets; the gate runs them.

## P2 — the correctly rounded functions (2026-12-18, ganita 1.5.0 in cyrius 6.7.21, MPFR 4.2.2)

`scripts/oracle/cr_verify.py`, the full run: **7,249,229 arguments on each of the three targets, 0 mismatches**, and the same
bits on every target. With the accurate paths forced and the fast paths read alone, 7,783,313 results a target. **The full run at
cyrius 6.7.22 and ganita 1.5.1 (2026-12-19) gives the same**: 0 mismatches, and the same counts below.

| Whose | Function | Arguments a target | Fast path declined |
|---|---|---:|---:|
| falak | `sinh` | 1,033,657 | 458 |
| falak | `cosh` | 1,034,335 | 590 |
| falak | `asinh` | 1,033,657 | 28 |
| falak | `atanh` | 1,032,435 | 243 |
| ganita | `cbrt` | 145,020 | — |
| ganita | `sin` | 200,622 | — |
| ganita | `cos` | 200,622 | — |
| ganita | `sincos` | 200,622 | — |
| ganita | `tan` | 200,622 | — |
| ganita | `asin` | 201,223 | — |
| ganita | `acos` | 201,223 | — |
| ganita | `atan` | 200,021 | — |
| ganita | `tanh` | 200,021 | — |
| ganita | `exp` | 181,056 | — |
| ganita | `expm1` | 181,126 | — |
| ganita | `ln` | 201,022 | — |
| ganita | `log1p` | 200,622 | — |
| ganita | `atan2` | 200,441 | — |
| ganita | `hypot` | 200,441 | — |
| ganita | `pow` | 200,441 | — |

- **falak's own four** (`src/crmath_ext.cyr`) are run over their whole domains: every binade, the ends of every branch,
  short arguments, and **arguments made to land beside a rounding boundary**. The first run lacked those, and in a million
  arguments asinh's fast path never once declined, so nothing had tested its hand-over. Near 0 the functions are x ± x³/d and
  1 + x²/2, so an x that makes the second term a half-integer of ulps can be computed, and there every fast path has to
  decline. It does, and the accurate path gives MPFR's value. The accurate path was also forced on 100,000 arguments and
  every special, edge and made one.
- **The accurate paths' own error is measured before they round**, against MPFR at 400 bits: `sinh` 2^-149, `cosh` 2^-154, `asinh` 2^-146, `atanh` 2^-148, on 31,000 to 53,000 arguments each. A rounded
  result cannot show it, and a fault planted there had passed every other check. The file claims 2^-144, and the verifier
  fails above that. The hardest case expected for 2^64 arguments needs about 2^-117.
- **ganita's functions** are run on what falak passes: angles over one turn, mean anomalies up to 10⁶ rad, mean longitudes of
  up to 10⁸ degrees, the doubles next to multiples of π/2, dot products beside ±1, and the two powers 1.1.0 has. ganita's
  own runs cover each function's whole domain on x86_64 and aarch64; this one adds PE.
- `ganita_f64_cbrt` is not in the `_cr` tier, but its source calls it correctly rounded, and it is.
- The self-test (`--tamper`) reports the planted error and exits 1.
- **Planted faults**: 17 in `crmath_ext.cyr` and `numtext.cyr`. The first run, of 15, missed two, and two more were caught
  by the wide run alone. There are suite rows or a measurement for each now, and all 17 are caught: 14 by the suites, and
  the three inside the accurate paths by the verifier.

**Through `src/mathx.cyr` (M1, 2026-12-19).** The verifier now calls each function by the wrapper that falak's formulas will call, and has
`powi` too: 201,244 arguments of x³ and x⁴, beside 1, short, and at every size. The full run: **7,450,473 arguments on each of the three
targets, 0 mismatches**, and the fast paths decline as often as before.

## P3 — the constants audit (2026-12-19)

`scripts/oracle/constants.py` holds one source and one exact value for each of 1.1.0's 26 constants that have one, and
compares 1,219 numbers in 12 tables and polynomials with theirs, in order and with their signs. **14 numbers change and 4
are added; every other one is its source's.** They are rows A1–A12 of [ADR 007](../adr/007-port-api-divergences.md), which
the maintainer accepted on 2026-12-19. All 1,012 float literals of the library are accounted for: a source, a guard (a threshold or a starting value,
ported as it is) or a formula's coefficient, which P4 derives again.

**What is right as it stands**

- all 106 terms of the IAU 1980 nutation, its 9-term subset and its 25 argument coefficients (ERFA `nut80`; Meeus's Table
  22.A agrees, by the rule with which it shortens the series);
- the P03 precession, 17 coefficients (ERFA `p06e`; USNO Circular 179 eq. 5.11);
- JPL's Table 1, 72 numbers; the GMST polynomial; the 38 Stumpff coefficients, each the double nearest the exact one;
- G, g₀, the au, WGS-84's a, L☉ and the date constants.

**The Brouwer–Lyddane map** (`scripts/probes/p3_brouwer.py`) is checked against the book's first author: Basilisk's
`clMeanOscMapImpl`, its C cut from the pinned file and compiled as it is. Over 40,000 element sets in both directions the two
differ by at most 3e-10 of the J2 correction. At a J2 a hundred times smaller that is 3e-8, so it is rounding: a wrong
coefficient would stay the same fraction.

**Judgements in the list**

- **J2 and J3 come from EGM2008**, the model WGS-84 uses, as published: tide-free, for a radius of 6378136.3 m. With falak's
  `R_EARTH` that is off by 2.2e-7 of J2. The IERS's zero-tide J2 is 1.0826359e-3, 9e-6 more; a model that adds no permanent
  tide could argue for it. 1.1.0's J3 could only be EGM96's, and JPL's DE440 has EGM2008's.
- **σ is the exact value** from k, h and c. tara has CODATA's ten printed digits, 3e-11 less.
- **`EARTH_TILT` stays 23.44°**: `obliquity_forcing` documents it as that.
- **`gmst`'s sidereal rate** lacks the 1982 definition's term in T: 5.1 µs a century at the day's end. It is R17, for P4.

**What was not opened.** Meeus's book and Schaub's are read through others' transcriptions, two at least for every number of
Meeus's. The paper that defines P03 refuses automated downloads, and the IERS Conventions' hosts did not answer; ERFA and USNO
Circular 179 stand for both. WGS-84's a and f are as ERFA and the Circular give them.

**The audit's own test** (`--self-test`) changes one digit of one number at a time, 3,356 in all, in 1.1.0's record and in the
sources': each is reported. Its first run missed 57. The real gap among them was that nothing held the *new* value of a changed
constant, so each is now written twice, as an expression and as a number. Every source was fetched twice with the same result
before its sha256 was pinned, and a file with one bit changed is refused.

## P4 — the truth over every function (2026-12-19)

`scripts/oracle/truth_check.py`: the binary64 model of every numeric function of 1.1.0 (`model/`) against its exact value at 256
bits (`truth/`), written from definitions and published sources. A figure is the error over one ulp plus the input spread, by the
rules of [ADR 008](../adr/008-two-gates-truth-and-bits.md).

**104 cases, 255,442 rows, none past K = 16.** The worst figure of a case is at most 1 in 43 of them, 2 in 30, 4 in 16 and 8 in 14.
One goes higher: `mean_to_osculating` reaches 14.1 for M, where an input anomaly lies beside 0 or π and 99 % of its rows stay under 2.9.
No case's median is above 0.76.

| Module | Cases | Rows | Largest median | Worst figure |
|---|---:|---:|---:|---|
| `orbit` | 1 | 3,000 | 0.08 | 1.15, `distances` |
| `kepler` | 17 | 48,000 | 0.52 | 5.07, `sinh_minus_x` |
| `propagate` | 10 | 15,970 | 0.63 | 14.1, `mean_to_osculating` |
| `perturbation` | 7 | 21,000 | 0.42 | 2.25, `third_body_acceleration` |
| `cr3bp` | 6 | 14,244 | 0.65 | 2.82, `equations_of_motion` |
| `maneuver` | 7 | 21,000 | 0.54 | 4.35, `escape_delta_v` |
| `bridge` | 13 | 39,000 | 0.39 | 2.23, `eccentricity_to_climate_variation` |
| `frame` | 16 | 36,468 | 0.41 | 3.01, `ecef_to_geodetic` |
| `ephemeris` | 11 | 31,500 | 0.34 | 4.47, `gmst` |
| `transfer` | 11 | 19,788 | 0.76 | 5.6, `lambert_scaled_tof` |
| `nbody` | 4 | 2,472 | 0.43 | 1.52, `compute_accelerations` |
| `soorat` | 1 | 3,000 | 0.40 | 4.22, `circular_departure_dv` |

**1.1.0's own formulas**, on the same arguments, where the port's differ:

| Function | Row | 1.1.0: median | 99 % | worst | the port: worst |
|---|---|---:|---:|---:|---:|
| `orbit.distances` | A15 | 0.17 | 0.6 | 0.8 | 1.1 |
| `kepler.solve_kepler_elliptic` | same bits | 0.18 | 1.7 | 4.4 | 4.4 |
| `kepler.eccentric_to_mean_anomaly` | A16 | 0.02 | 0.74 | 1 | 2.3 |
| `kepler.mean_to_true_anomaly` | A16 | 0.14 | 1 | 5.3 | 4.9 |
| `kepler.true_to_mean_anomaly` | A16 | 0 | 0.42 | 0.65 | 0.97 |
| `kepler.radius_at_true_anomaly` | A15 | 0.18 | 4,744 | 1.4·10⁷ | 1.7 |
| `kepler.elements_to_state` | A15 | 0.17 | 109 | 5.8·10⁶ | 1.1 |
| `kepler.state_to_elements` | A13 | 7 | 3.8·10⁷ | 4.8·10⁷ | 1.9 |
| `propagate.kepler` | A16 | 0.23 | 60 | 50,700 | 4.2 |
| `propagate.kepler_to_state` | A17 | 0.4 | 1.3·10⁵ | 3.8·10⁶ | 2.8 |
| `propagate.KeplerArc.state_at` | A18 | 0.57 | 219 | 76,500 | 2.1 |
| `perturbation.third_body_acceleration` | A19 | 292 | 1.3·10⁵ | 6.1·10⁵ | 2.2 |
| `maneuver.propellant_mass_fraction` | A20 | 83 | 1.8·10⁶ | 9.0·10⁶ | 0.96 |
| `maneuver.max_delta_v` | A20 | 0.29 | 7.8·10⁷ | 4.0·10⁸ | 1.1 |
| `maneuver.low_thrust_spiral` | A29 | 0.4 | 2 | 3.8 | 2.1 |
| `maneuver.edelbaum_delta_v` | A21 | 0.69 | 1.3·10¹⁴ | 3.9·10¹⁵ | 1.8 |
| `frame.ecef_to_geodetic` | A14 | 3.7 | 3.2·10⁹ | 9.4·10⁹ | 3 |
| `frame.true_obliquity` | A23 | 7.8·10⁷ | 2.7·10⁸ | 3.4·10⁸ | 0.25 |
| `frame.equation_of_equinoxes` | A23 | 1.4·10⁸ | 6.2·10⁸ | 7.5·10⁸ | 0.18 |
| `ephemeris.eclipse_conical` | A24 | 0 | 122 | 665 | 1.6 |
| `transfer.hohmann` | A22 | 1.5 | 6.5 | 9.5 | 4 |
| `transfer.bi_elliptic` | A22 | 2.6 | 52 | 113 | 2.3 |
| `transfer.phasing` | A22 | 14 | 2.8·10⁹ | 8.7·10⁹ | 2.7 |
| `transfer.combined_maneuver` | A22 | 3 | 1.5·10¹⁹ | 1.2·10³⁴ | 3.9 |
| `transfer.combined_maneuver_optimal` | A22 | 2.6 | 2.6·10¹⁷ | 2.3·10²⁰ | 2.1 |
| `transfer.lambert` | A25 | 3.1 | 1,682 | 3,610 | 5.6 |
| `transfer.lambert_multi_rev` | A26 | 9.6 | 21,824 | 1.7·10⁵ | 3.9 |
| `transfer.lambert_min_time_of_flight` | A26 | 0.78 | 27,554 | 6.9·10⁵ | 3 |

Three pieces pass by themselves and change because a function that fails is built on them: put back alone, `1 − e²` takes
`radius_at_true_anomaly` to 10⁷, `E − e sin E` takes `propagate::kepler` to 938, and M folded into [0, 2π) takes it to 10⁵.
`solve_kepler_elliptic` gives the same bits as before. **`hohmann` passes as it was** (12.7 over 12,000 rows): it changes because
the plan's R6 names it.

**What it decided.** R1 to R6, R9, R10 and R13 hold, R17 is dropped, and seven more were found (R18 to R24, port plan §3.3).
The new forms are rows A13 to A26 of [ADR 007](../adr/007-port-api-divergences.md), **accepted by the maintainer on 2026-12-19**.
One of them changes a method: the multi-revolution Lambert solver gets another unknown (A26).

**In practice**, for orbits people fly, measured beside the sweep:

| | 1.1.0 | the port |
|---|---|---|
| the Sun's pull on a 7000 km orbit, relative error, median and worst of 300 | 3e-12, 2e-11 | 2.5e-16, 1e-15 |
| `lambert`, v₁ at 179.99° | 5e-9, 1e-8 m/s | 2e-12, 2e-11 m/s |
| `lambert_multi_rev` misses r₂ by, at N = 1 | 0.16, 91 µm | 0.04, 0.35 µm |
| at N = 1000 | 12, 77 mm | 0.03, 0.19 mm |
| at N = 10⁴ | 1.2, 24 m | 0.3, 2.6 mm |
| at N = 10⁵ | 230, 1000 m; 26 of 60 requests refused | 3.6, 18 mm |
| at N = 10⁶ (documented: an error) | all refused | 3.3, 25 cm |
| at N = 10⁷ | all refused | 0.3, 1.6 m |

The Lambert rows are 60 requests each between 7000 and 9000 km at any angle, median and worst, with v₁ propagated exactly. What the
port still misses by is the last bit of v₁ over the whole flight. **1.1.0's documented misses hold on the orbit they name** (7000 to
8000 km, 135°, 1 % over the least time: 0.86 mm at N = 1000, 0.099 m at 10⁴; the port 0.03 and 0.3 mm). Half again over the least
time, the same orbit misses by 21 mm and 3 m.

**The model is the spec's** (`scripts/oracle/model_check.py`): 213 functions, 190 with exactly 1.1.0's float literals and calls, and
23 that differ as listed, each with its count and its reason. `model/v110.py` keeps 1.1.0's form of what the gate changed.

**The trajectories** (`scripts/probes/p4_paths.py`), against an integration in C's `__float128` that returns to its start to the
last bit and meets the exact two-body solution: **every figure 1.1.0 documents comes out again**, and `encke_rectified`'s
rectification counts exactly (28, 165, 746, 2159). That is the model's other check: nothing of it was fitted to these.

| Claim | Documented | Measured |
|---|---|---|
| three days of a 400 km orbit with J2 and drag, 60 s steps: `cowell`, `encke` | 19.0, 30.3 km | 19.0, 30.3 km |
| `encke_rectified` at 10⁻², 10⁻³, 10⁻⁴, 10⁻⁵ | 160, 51, 7.4, 2.8 m | 160, 51, 7.39, 2.80 m |
| `osculating_to_mean`, what is left of a, e and i over three orbits | 10.5 m, 7e-7, 3.4e-7 | 10.5 m, 7.1e-7, 3.39e-7 |
| the same for a Molniya orbit, a | 280 m | 277 m |
| `osculating_to_mean_brouwer` over 104 days, e and i | 7.9e-7, 4.2e-7 | 7.89e-7, 4.23e-7 |
| averaged over 11 orbits: e, i, Ω, ω | 1.0e-7, 3.1e-8, 8.7e-8, 1.1e-6 | 6.5e-8, 1.1e-8, 8.1e-9, 7.7e-7 |
| a low orbit for a day by the mean elements | within 0.5 km | 0.41 km |

**The gate's own test** (`scripts/oracle/truth_mutants.py`). 575 float literals of the model, each made wrong by a part in a million: **397 are
caught, and the other 178 cannot be**: guards, tolerances, starting values, whole-number date arithmetic, and the trajectories and
approximations that are measured or gated elsewhere. Each function is named in the script with its reason. The first run found holes in the cases, not in the formulas: the integrators' single steps, the collinear points'
forces and `jd_to_calendar` had no truth, and RK4's stage times were never looked at, since no case had a force that depends on
time. They have one now. Barnes–Hut and the adaptive step have no exact value, so their bits are gated with their module (M6).

Two limits of the sweep: a step turns the orbit by at most 10 radians at its periapsis, since from 100 on RK4's own stages grow
without bound (a minute in low orbit is 0.07); and Lambert goes to 10⁷ revolutions.

**Two more conflicts (M2, 2026-12-19).** P4 drew mean anomalies down to 1e-12 for the elliptic solver and 1e-9 for the hyperbolic one, and compared the
first as an angle, whose ulp is never finer than π's. Drawn from 1e-300 up, 1.1.0's elliptic solver refuses 109 of 1,500 and its hyperbolic one is
wrong in every digit at the smallest. They are rows A27 and A28 of [ADR 007](../adr/007-port-api-divergences.md); the new forms reach 5.3 and 3.4 of K = 16.

## P5 — 1.x's JSON (2026-12-19, bayan in cyrius 6.7.21, and again in 6.7.22, 6.7.23 and 6.7.24)

`scripts/probes/p5_json.py`: **1,934 documents of all 32 serde types and 40,020 numbers on each of the three targets, 0 bytes
differ.** Each document is written by the model from 1.1.0's recorded declarations, parsed by bayan, and written back with the
printers the codecs will use. They cover `null` for an `Option`, the pairs of `TransferTrajectory.burns`, unit enums, strings with every
escape, and 1.0.x's `CombinedManeuver` without its four later fields. The model's float text equals serde_json's on 15,046 recorded
values. D7 stands. The codecs' refusals and validation come with each type.

## P6 — what it will cost (2026-12-19, at cyrius 6.7.23, on a quiet host)

`scripts/probes/p6_cost.py` counts the transcendentals in each of the 42 benches, in the port's form, and times each primitive in
Cyrius through `src/mathx.cyr`. The load average was 0.7 before and after, and the seven processes' minima spread by 1 to 3 %. At 6.7.22 a sine
took 83 ns, and each of the others 10 to 56 % more than here.

| Primitive | ns | Primitive | ns | Primitive | ns |
|---|---:|---|---:|---|---:|
| `sin` | 64 | `acos` | 87 | `asinh` | 86 |
| `cos` | 62 | `atan` | 70 | `exp_m1` | 27 |
| `sin_cos` | 81 | `atan2` | 74 | `ln` | 37 |
| `tan` | 119 | `hypot` | 104 | `cbrt` | 76 |
| `asin` | 102 | `sinh` | 89 | `powf` | 89 |
| `powi(x, 3)` | 10 | `cosh` | 84 | `sqrt` | nothing above the loop |

- **The 26 benches that call transcendentals cannot come in under 3.4 to 10.2 times Rust's time**, from `lambert_multi_rev(N=1;100deg)` to
  `combined_maneuver_optimal(LEO->GEO;28.5deg)`. That is the price of correct rounding (D12), known when it was chosen; speed is
  measured and not gated.
- **The first twins bear it out**: Kepler's solvers have floors of 5.1 to 7.1 times Rust's time and come in at 6.8 to 9.7
  ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- For the other 11 measured benches the primitives set next to no floor: roots, arithmetic and calls decide, which only the twins will show.
- The five rows Rust folded away have nothing to compare with.

## P7 — Rust's text of an f64 (2026-12-18, bayan in cyrius 6.7.21, and again in 6.7.22, 6.7.23 and 6.7.24)

`scripts/probes/p7_text.py`: **23,875 values in 11 forms on each target, 0 differ** from `golden.py`'s exact arithmetic.
`{}` is bayan's `bayan_f64_to_display`. `{:.N}` and `{:.Ne}` were falak's own until cyrius 6.7.23,
and are `lib/float_text.cyr`'s since, with the same result; they are held at N = 4 and 3, which 1.1.0 prints, and at 0, 1, 9 and 17. The values are the specials, every power of two and of ten, exact ties, the spec's
literals and 20,000 random ones.

## P8 — the simplified models and the documented accuracies (2026-12-19)

`scripts/probes/p8_models.py`, against JPL's DE441 through Horizons and against ERFA 2.0.1, whose own test suite passes on
this build. Against the same DE441 positions ERFA's `plan94` shows the largest errors its own documentation lists for
1800–2100 (Mars 26″, Jupiter 78″, Saturn 87″), so the comparison is sound.

**The planets**, every 7 days of 1800–2050: longitude ″, latitude ″, distance in 1000 km.

| | worst | rms | JPL's nominal |
|---|---|---|---|
| Mercury | 31.9, 3.8, 2.1 | 7.6, 0.7, 0.6 | 15, 1, 1 |
| Venus | 28.8, 1.7, 6.5 | 11.4, 0.5, 2.5 | 20, 1, 4 |
| Earth–Moon barycentre | 26.1, 7.9, 7.8 | 8.7, 2.9, 2.9 | 20, 8, 6 |
| Mars | 101.0, 3.1, 38.4 | 30.5, 0.7, 14.2 | 40, 2, 25 |
| Jupiter | 516.4, 10.5, 641.2 | 208.6, 3.4, 322.5 | 400, 10, 600 |
| Saturn | 739.2, 30.1, 2811.8 | 357.9, 11.8, 1167.2 | 600, 25, 1500 |

JPL's figures hold as rms errors. As limits they do not: the worst is up to 3.8 times as large. The elements are JPL's to the
digit, so the model ports as it is (D4), and **its documentation will give both columns**.

**The Moon**, every day of 1950–2050, and every 10 hours of 1800–2200 against `moon98` with the same result within 0.005° and
12 km: worst 0.35° in longitude and in latitude, within the documented 1° and 0.5°. **The distance misses its documented
~1000 km**: 1592 km at worst, 516 km rms, past 1000 km on 4.6 % of days. Meeus's next two terms bring it to 945 km and 271 km
rms, at two cosines a call (A12).

| Claim | Measured |
|---|---|
| `nutation`: within 0.2″ and 0.1″ of the full series, 1950–2050 | 0.101″ and 0.038″ |
| `calendar_to_jd`, `jd_to_calendar` | every day from −4712 to 9999 right both ways, 5,373,485 of them; ERFA agrees on the Gregorian ones |
| `rise_transit_set`: one refinement brings the Sun "to within a few seconds" | at most 1.6 s, for latitudes up to 60°. The exception is an event that crosses 0h UT as it is refined, 24 of 9,600: it comes back as the other day's. The documentation will say so |
| the barycentre is ≈ 4700 km from the Earth's centre | 4678 km on average, 4331 to 4942 |
| unprecessed, a point is 0.35° (39 km) off in 2025 | 0.349° as the year begins, 0.363° as it ends |
| longitudes of date run 1.397° a century ahead | 1.3972° |

**The port's functions of time and frames against ERFA's** (M3's close): the model, which the port equals bit for bit, at 4,000 times of
1800–2200 and as many places, from the surface to 1e9 m and as near a pole as a nanoradian. The largest difference:

| falak | ERFA | Differs by | Why |
|---|---|---|---|
| `gmst` | `gmst82` | 10 µs | 1.1.0's rate within the day is constant, and IAU 1982's grows by 5 µs a century |
| `mean_obliquity` | `obl06` | 1.1e-11″ | rounding |
| `precess_j2000_to_date` | `pmat06`, its frame bias taken out | 1.1e-6″ | two published sets of angles for the one precession |
| `nutation_iau1980` | `nut80` | 2.2e-14″ | rounding |
| `equation_of_equinoxes` | `eqeq94` | 0.0027″ | the two terms that the IAU added in 1994; with them, 2.9e-6″ |
| `geodetic_to_ecef` | `gd2gc` | 3.1e-16 of the distance | rounding |
| `ecef_to_geodetic`, altitude | `gc2gd` | 5.1e-16 of the distance | rounding |
| `ecef_to_geodetic`, latitude | `gc2gd` | 5.3e-6″ | ERFA's: the port gives the latitude put in back to 6.9e-11″ |

The probe fails when one grows past ten times this or so.

The trajectory claims (mean elements, Encke, Lambert at many revolutions) are in P4.
