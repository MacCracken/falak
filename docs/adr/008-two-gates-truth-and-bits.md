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

- **P4 fixed K = 16** (2026-12-19), once, from the measured distribution over the whole library (below). It is never raised for
  one function.
- **A row outside the bound is a conflict, and accuracy wins**: the model's formula changes, then the port's, and
  [ADR 007](007-port-api-divergences.md) gets a row. Otherwise the formula is 1.1.0's, in 1.1.0's operation order.
- **Trajectories** (Cowell, Encke, N-body) pass the bits gate at every step. Their method is the functionality, so their
  distance from the truth is measured and not gated.
- **ERFA 2.0.1** and C `__float128` integrations are third references: measured, never gated, never a golden value's source.

Who wins, in order: a published definition or constant that 1.1.0 cites; the exact mathematics; then Rust 1.1.0, for
everything else.

## How a row is measured (P4, 2026-12-19)

The first sweep measured each output by itself, and some of what it flagged was the yardstick. These rules were set before
any formula was changed and before K was fixed (`scripts/oracle/truth_check.py`):

- **The spread** is the sum over the inputs of what half an ulp of each moves.
- **A vector is measured as a vector**, the length of its error against an ulp of its length: which way the axes point is a
  convention, and a small component carries no promise of its own.
- **An angle is a point of the circle.** Its error is taken modulo a turn, and its ulp is never finer than π's, 4.4e-16 rad:
  just above 0 and just below 2π are one direction.
- **A quantity the published algorithm itself names** and a binary64 formula has to keep in one number, such as the Moon's mean
  anomaly at the date, moves by half an ulp like an input.
- **An input that names a class does not move**: e = 1 is a parabola, and its neighbours are not.

**K = 16** is the power of two above the worst figure, 14.1. Of 104 cases over 255,442 rows, 103 stay under 5.7 and no median is above
0.76, so a formula that loses two digits beyond its inputs does not pass. 1.1.0's own forms, where they fail, reach 100 to 10³⁴
([port-parity.md](../development/port-parity.md), P4).

**A formula that passes stays 1.1.0's**, unless a function that fails is built on it. Each such piece was put back alone, and the
function failed again. `hohmann` is the one exception, by the plan's R6.

**The gate is tested too** (`scripts/oracle/truth_mutants.py`): each of the model's 575 float literals is made wrong by a part in a million, 397 are
caught, and the 178 that are not have their reason beside their function's name: a guard, a tolerance, a starting value, date
arithmetic, or a trajectory measured elsewhere. The truths at 384 bits are those at 256 bits to 1e-43 of
their value.

## Consequences

- **Positive** — the port is right as well as reproducible, and the claim is checked rather than argued.
- **Negative** — every function is written three times: truth, model, port. The worst rows have to be published whether
  they pass or not, or a loose K could hide a weak formula.

## Alternatives considered

- **The bits gate alone**, as tara. Rejected for the measurements above.
- **A fixed ulp bound.** Rejected: subtracting nearly equal inputs loses digits that no formula can recover.
