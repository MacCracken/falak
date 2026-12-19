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

Values the port repairs (D4). The candidates are R1–R14 in the [port plan](../development/falak-port-plan.md) §3.3. **A
row is added here when probe P3 or P4 confirms its candidate**, with 1.1.0's value or formula, the accurate one and the
measured difference. None is confirmed yet.

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
