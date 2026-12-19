# 008 — Two gates: the truth and the bits

**Status**: Accepted (D3, D4). P4 fixes K and is recorded here.
**Date**: 2026-12-18

## Context

tara's oracle evaluates the spec's formula, in the spec's order, with correctly rounded primitives. tara's formulas are
fits, so the formula is the truth. falak's are exact mathematics: geometry, two-body motion, root finding. There a formula
can be the weak part. Measured on 2026-12-18 (port plan §3.3), 1.1.0's altitude is off by up to 3.7 m within a millimetre or
two of the pole, and its inclination by up to 1.5e-8 rad for a nearly equatorial orbit. A gate on the formula's bits alone would pass
both.

## Decision

Every numeric function passes two gates.

1. **Truth**, on the model. The exact mathematics that the function's documentation states, on the same binary64 inputs, in
   256-bit MPFR, with roots solved to 200 bits. It is written from definitions and cited sources, never from Rust's
   formula. The model's error must be at most

   `K · (1 ulp of the exact result + the input spread)`

   where the input spread is how far the exact result moves when an input moves by half an ulp. An ill-conditioned
   question is then not blamed on the formula, and an unstable formula is not excused by it.
2. **Bits**, on the port. The model is the binary64 formula the port uses, every `+ − × ÷ √` IEEE-rounded and every
   transcendental correctly rounded. The port equals it at 0 ulp on x86_64 ELF, x86_64 PE and aarch64.

- **P4 fixes K once**, from the measured distribution over the whole library. It is never raised for one function.
- **A row outside the bound is a conflict, and accuracy wins**: the model's formula changes, then the port's, and
  [ADR 007](007-port-api-divergences.md) gets a row. Otherwise the formula is 1.1.0's, in 1.1.0's operation order.
- **Trajectories** (Cowell, Encke, N-body) pass the bits gate at every step. Their method is the functionality, so their
  distance from the truth is measured and not gated.
- **ERFA 2.0.1** and C `__float128` integrations are third references: measured, never gated, never a golden value's source.

Who wins, in order: a published definition or constant that 1.1.0 cites; the exact mathematics; then Rust 1.1.0, for
everything else.

## Consequences

- **Positive** — the port is right as well as reproducible, and the claim is checked rather than argued.
- **Negative** — every function is written three times: truth, model, port. The worst rows have to be published whether
  they pass or not, or a loose K could hide a weak formula.

## Alternatives considered

- **The bits gate alone**, as tara. Rejected for the measurements above.
- **A fixed ulp bound.** Rejected: subtracting nearly equal inputs loses digits that no formula can recover.
