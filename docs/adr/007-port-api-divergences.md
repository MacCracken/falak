# 007 — The divergence register from Rust 1.1.0

**Status**: Accepted (rows are appended as the port finds them, never renumbered)
**Date**: 2026-12-18

## Context

The port carries every 1.1.0 function and feature ([ADR 006](006-cyrius-port-rust-spec-accuracy-reference.md)), but Cyrius
is not Rust, and accuracy rather than 1.1.0 decides values. Consumers moving from 1.x need one list of what differs.

## Decision

Every observable difference from 1.1.0 has a row here. An item of 1.1.0's public surface with neither a Cyrius counterpart
nor a row fails the surface gate. `docs/guides/migration-2.0.md` (M9) is written from this register.

### The API

| # | Rust 1.1.0 | Cyrius 2.0.0 | Compared by |
|---|---|---|---|
| 1 | methods, `new`, `Default` | `falak_<type>_<method>(p, …)`, `falak_<type>_new(out, …)`, `falak_<type>_default(out)` | per function |
| 2 | `Result<T, FalakError>`, `FalakError` | the function returns a `FALAK_ERR_*` code, `FALAK_ERR_NONE` on success, fills its result through an out-pointer, and takes an `err: *FalakError`, which may be 0, for the message | code and text, class A |
| 3 | `From<std::io::Error> for FalakError` | not carried: falak does no I/O. The `IO` code stays, so 1.x's variant order holds | — |
| 4 | `[f64; 3]`, `[f64; 6]`, and tuples of more than three values | inline records passed by pointer, results through an out-pointer (D9) | element-wise |
| 5 | `&PerturbationFn`, `Option<&PerturbationFn>` | `cb(ctx, call)`; a null `cb` is `None` ([ADR 011](011-perturbation-callbacks.md)) | class T |
| 6 | `Option<T>` results and fields | a presence flag plus the value | class A |
| 7 | `Vec` and `String` fields | owned arrays and byte strings with `_init`, `_drop` and `_clone`; an allocation failure returns `FALAK_ERR_OUT_OF_MEMORY` where Rust aborts | element-wise |
| 8 | `step_leapfrog`, `step_rk4` and `compute_accelerations*` cannot fail | they allocate, so they return a code (D11) | class T |
| 9 | `#[non_exhaustive]` enums | integer `FALAK_*` members, append-only, with the `_ =>` arm. A number that is no member is refused | class A |
| 10 | counts and revolutions as `usize`, `u32` or `u64` | a negative one, or one past the Rust type's range, is `FALAK_ERR_INVALID_PARAMETER` | tests |
| 11 | glibc's functions, and `powi` by repeated multiplication | correctly rounded ([ADR 009](009-correct-rounding-and-rust-float-semantics.md)) | class F, listed |
| 12 | the `physics` feature | a reserved name, not in 2.0's `cyrius.cyml` (D6) | — |
| 13 | `Debug` text on every type | not carried: JSON is the text form (D16) | — |
| 14 | the `logging` feature and tracing's line format | `-D FALAK_LOGGING`, and sakshi's line format (D14) | each span's and event's level and name |
| 15 | a float read from JSON can be off in the last place, because serde_json was built without `float_roundtrip` (measured by tara, its ADR 002 row 15) | correctly rounded, so every value written reads back to the bit | class A |

### Accuracy

Values the port repairs (D4). The candidates are the R rows of the [port plan](../development/falak-port-plan.md) §3.3. **A
row is added here when probe P3 or P4 confirms its candidate**, with 1.1.0's value or formula, the accurate one and the
measured difference. Each constant is the exact value of the expression named, rounded once to binary64
(`scripts/oracle/constants.py`, which holds the sources and fails if a value moves).

**A1–A12 are P3's and P8's (2026-12-19), proposed: they wait for the maintainer's word, and no module uses them yet.**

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

`planetary_position` is not here: it is JPL's Table 1 to the digit. What changes is its documentation, which calls JPL's
nominal errors the accuracy. They hold as rms errors, not as limits ([P8](../development/port-parity.md)).

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
