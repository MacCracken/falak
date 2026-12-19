# 011 — The shape of a perturbation callback

**Status**: Accepted (D10). P1 runs the three forms on the three targets; its result is appended here.
**Date**: 2026-12-18

## Context

`cowell`, `encke` and `encke_rectified` take the consumer's perturbation as `dyn Fn([f64; 3], [f64; 3], f64) -> [f64; 3]`.
Consumers pass closures that capture: a drag model's parameters, the Sun's position. In Cyrius 6.7.21:

- a callee held in a variable returns one word, so the acceleration needs an out-pointer;
- a capturing closure takes at most five parameters on Linux and macOS, and **at most three on Windows**;
- a closure's parameters are untyped words, so an f64 parameter has to be rebound before it is used.

## Decision

A callback takes two words, `cb(ctx, call)`:

- `ctx` is the pointer the caller passed beside `cb`. falak only hands it on.
- `call` is a `*FalakPerturbCall { position: FalakVec3; velocity: FalakVec3; time: f64; acceleration: FalakVec3; }`. falak
  fills the first three; the callee writes `acceleration`.

falak zeroes `acceleration` before each call. The returned word is ignored, as Rust's callback cannot fail; an acceleration
that is not finite ends in `FALAK_ERR_MATH`, as in 1.1.0. A null `cb` is Rust's `None` where 1.1.0 takes an `Option`.

## Consequences

- **Positive** — a plain function, a function with a context, and a capturing closure all work on the three targets. The
  fields are typed. A field can be added later without breaking a callee.
- **Negative** — the record is written and read through memory at each of RK4's four stages. P1 and P6 time it.

## Alternatives considered

- **`cb(position, velocity, time, out)`.** Rejected: four parameters, so a capturing closure would not compile for Windows.
- **`cb(call)`, with the context in the record.** Rejected: the record is falak's and changes at every call, while the context is the
  caller's and does not; keeping them apart keeps each one's owner clear.
