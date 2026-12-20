# 006 — Port to Cyrius as 2.0.0: Rust 1.1.0 is the functional spec, accuracy is the reference

**Status**: Accepted
**Date**: 2026-12-18 (the maintainer accepted the port plan's decisions D1–D20: "Accept all")

## Context

AGNOS libraries are moving from Rust to Cyrius. falak 1.1.0, on crates.io since 2026-12-14, is the last Rust release. It
depends on no other AGNOS library, so nothing has to port before it.

The maintainer's goal: "The goal is the leave rust, so oracles should be in another language and we are going for Accuracy
as oracle, rust's features and functionality with any conflicts being won by Accuracy."

## Decision

falak 2.0.0 is a Cyrius library, and **everything ports**. The plan of record is
[`falak-port-plan.md`](../development/falak-port-plan.md).

- **Rust 1.1.0 is the functional spec.** It moves to `rust-old/` as tagged and is read as text only: never compiled, run,
  linked or edited. The maintainer deletes it after 2.0.
- **Accuracy is the reference**, by two gates ([ADR 008](008-two-gates-truth-and-bits.md)). A golden value is never what
  Rust printed.
- **Where the two disagree, accuracy wins.** The port repairs it, and [ADR 007](007-port-api-divergences.md) records it.
- **No Rust in the tooling, from day one.** Oracles, generators, ledgers and probes are Python (standard library plus MPFR
  through ctypes) and C.
- **Functional parity is gated without running Rust**: surface parity (every public item has a counterpart or an ADR 007
  row) and the test ledger (403 of 403 at M9).
- **Bridges and consumers wait** for the port, then its audit and the repairs (port plan §12). 1.1.0's own `bridge` module
  is part of the functionality and ports with the rest.

The decisions, in short. The full text, and what was not chosen, are in plan §0.2.

| # | Decision |
|---|---|
| D1 | 2.0.0, f64 only, one tier |
| D2 | The golden corpus is generated, never committed; its sha256 digests are |
| D3 | Two gates on every numeric function (truth, bits), and ERFA and C `__float128` integrations, measured |
| D4 | Accuracy repairs formulas, constants, solvers that stop early, and functions that miss their own documented accuracy. Models documented as simplified port as they are |
| D5 | `falak_*`, `Falak*`, `_falak_*`, `FALAK_*` |
| D6 | One bundle, `dist/falak.cyr`, soorat included; logging by `-D FALAK_LOGGING`; `physics` stays reserved |
| D7 | Hand-written JSON codecs, byte-compatible with 1.x ([ADR 010](010-json-byte-compatible-with-1x.md)) |
| D8 | `FALAK_ERR_*` codes with a `FalakError` record; Display text byte for byte |
| D9 | Vectors are inline records, results through out-pointers; no hisab dependency |
| D10 | A perturbation callback takes two parameters ([ADR 011](011-perturbation-callbacks.md)) |
| D11 | Owned record arrays with fallible growth; the octree is a node arena; what allocates returns a code |
| D12 | ganita's correctly rounded tier, and four functions of falak's own ([ADR 009](009-correct-rounding-and-rust-float-semantics.md)) |
| D13 | Iterative solvers are transcribed exactly; a termination test changes only if the truth gate shows it stops early |
| D14 | sakshi; the 41 spans and one event of 1.1.0; `FALAK_LOG` keeps its name |
| D15 | The spec's facts are recorded at M0, so `rust-old/` can be deleted without breaking a script. It was, in 2.1.0, by the maintainer's word (2026-12-20) |
| D16 | `_eq`, struct copies and `_clone`; `Debug` is not carried |
| D17 | None of the 1.2 and 1.3 roadmap folds into 2.0.0 |
| D18 | Dependency order, with `orbit` and `kepler` first |
| D19 | crates.io keeps `falak = "1"`; the zugot recipe moves to 1.1.0 now and to the bundle at 2.0.0 |
| D20 | The pin is 6.7.21, then 6.7.22, 6.7.23 and 6.7.24, all since 2026-12-19. It follows cyrius's releases through the port, and 2.0.0 ships on the current one; ADRs live in `docs/adr/` and continue at 006; no start gate |

## Consequences

- **Positive**
  - The project verifies itself with Cyrius, Python, MPFR and C. No Rust toolchain is pinned.
  - Values are the accurate ones, with the same bits on every target.
- **Negative**
  - Some results differ from 1.1.0's by more than the last digit, and some published constants change. Each is a row in
    ADR 007 and in the migration guide.
  - Correctly rounded trigonometry costs several times glibc's. Measured, not gated.
- **Neutral**
  - jyotish 1.1.0 and kiran 1.0.0 stay on crates.io 1.x.

## Alternatives considered

- **A Rust oracle.** Rejected: it defines correct as what Rust printed, and the port exists to leave Rust.
- **Replace the simplified models in the port.** Rejected (D4): it needs new API and new data, and parity with 1.1.0 could
  no longer prove the port.
