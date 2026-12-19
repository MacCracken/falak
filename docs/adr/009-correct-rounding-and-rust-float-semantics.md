# 009 — Correct rounding, and Rust's float semantics

**Status**: Accepted (D12). P2 verifies the functions over falak's arguments before M1; its result is appended here.
**Date**: 2026-12-18

## Context

1.1.0 calls glibc's transcendentals, some of which misround a small fraction of arguments, and compiler-builtins' `powi`,
which rounds at every multiply. Cyrius's builtin `exp`, `ln`, `sin` and `cos` are within 1 ulp but not correctly rounded,
and their bits differ between x86_64 and aarch64. falak's integrators feed each step into the next, so a one-ulp difference
grows.

## Decision

- **Every transcendental is correctly rounded in binary64**, through thin private wrappers (`_falak_sin`, `_falak_atan2`, …)
  so a later swap is one file:
  - ganita's `_cr` tier for `sin`, `cos`, `sincos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `tanh`, `exp`, `expm1`, `ln`,
    `log1p`, `hypot` and `pow`;
  - `ganita_f64_cbrt`, which is correctly rounded for every f64;
  - **falak's own `sinh`, `cosh`, `asinh` and `atanh`** in `src/crmath_ext.cyr`. ganita's plain ones miss on 8 to 26 % of
    arguments. They are filed with ganita (port plan §10, L1), and falak drops its copies when ganita has them.
- `sqrt` is the hardware's, already correctly rounded.
- **`powi(x, n)` is xⁿ, rounded once**: `x * x` at n = 2, and tara 2.0.1's integer form above it.
- **Rust's float rules hold**: `min` and `max` ignore a NaN on either side, `clamp` passes a NaN through, `rem_euclid` can
  return the divisor itself for a tiny negative argument, and `as` casts to integers saturate. The stdlib's 6.7.21 helpers do
  the same, behind typed wrappers.
- **Operation order is the spec's**, except where ADR 008's truth gate changes a formula.

## Consequences

- **Positive** — the same bits on the three targets; classes B, C and D are gated at 0 ulp.
- **Negative** — falak owns four correctly rounded functions until ganita has them. Trigonometry costs several times
  glibc's; P6 measures it.
- **Neutral** — values differ from 1.1.0's in the last place on some rows. Class F lists them (ADR 007 row 11).

## Alternatives considered

- **ganita's plain hyperbolics.** Rejected: not correctly rounded, and `cosh` and `asinh` differ between targets.
- **Wait for ganita's G-6.** Rejected: it would block M1, and upstream requests never block the port.
