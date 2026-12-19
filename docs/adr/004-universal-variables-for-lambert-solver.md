# ADR-004: Universal Variables for Lambert Solver

**Status**: Accepted
**Date**: 2026-03-31

## Context

Lambert's problem (find the orbit connecting two position vectors in a given time of flight) can be solved via several methods: Battin's method, Izzo's algorithm, or universal variables with Stumpff functions. The choice affects code complexity, robustness across conic types, and performance.

## Decision

Use Stumpff functions with Newton iteration, following Bate/Mueller/White Chapter 5:

- **Stumpff C(z) and S(z)** provide a single formulation that handles elliptic (z > 0), parabolic (z = 0), and hyperbolic (z < 0) orbits without branching
- **Newton-Raphson iteration** converges to the universal variable for the given time of flight
- **Derivatives** are computed via finite differences rather than analytical expressions

## Consequences

- A single code path handles all conic sections — no separate elliptic/hyperbolic solvers to maintain
- Performance is 97 ns per solve, sufficient for real-time trajectory planning
- Finite-difference derivatives are simpler to implement and verify than analytical Stumpff derivatives, at the cost of one extra function evaluation per iteration
- The solver is well-documented in standard references (BMW Ch. 5, Vallado Ch. 5), making it auditable
- Multi-revolution solutions require additional logic on top of the base universal-variable solver

## Update (1.0.1)

The 1.0.0 solver (unbounded Newton with a finite-difference derivative) failed or silently converged on the wrong branch for ordinary inputs: time of flight longer than the circular period at the mean radius (initial guess exactly 4π²), short-way hyperbolic transfers (the y < 0 recovery mirrored z and cycled), long-way elliptic transfers (Newton jumped past 4π² onto the one-revolution branch), near-180° geometry (transfer angle from `acos`) and near-parabolic transfers (cancellation in the closed-form Stumpff functions).

The formulation is unchanged — universal variables with Stumpff functions — but the solver is now:

- **Single-revolution only, by construction**: z is bracketed in (z_min, 4π²), where z_min is the root of y(z) for the short way (closed form) or found by expansion for the long way.
- **Safeguarded Newton**: analytic dF/dz, with a bisection fallback whenever a step leaves the bracket or stalls; converged at |ΔT| ≤ 1e-12·T.
- **Well conditioned**: transfer angle from |r₁×r₂| and r₁·r₂, A = ±√(2r₁r₂)·cos(Δν/2), y(z) in a half-angle form, and series Stumpff functions for |z| < 1.

Consequences: a typical solve costs ~95 ns (80 ns before, when it converged); validated against Curtis Ex. 5.2 and Vallado Ex. 7-5 and by propagating each solution to r₂. Multi-revolution solutions still need separate logic.
