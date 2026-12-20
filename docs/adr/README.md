# Architecture Decision Records

Decisions about falak: what we chose, the context, and the consequences we accept.

- **Filename**: `NNN-kebab-case-title.md`, zero-padded to three digits. Never renumber.
- **One decision per ADR.** A later decision gets a new ADR, and the old one's status becomes `Superseded by NNN`.
- Accepted records are amended, never rewritten. Start from [`template.md`](template.md).

| ADR | Title | Status |
|---|---|---|
| [001](001-eci-universal-coordinate-convention.md) | ECI as the universal coordinate convention | Accepted |
| [002](002-feature-gated-optional-dependencies.md) | Feature-gated optional dependencies | Accepted; amended by 006 for 2.0 |
| [003](003-dependency-free-bridges.md) | Dependency-free bridges | Accepted |
| [004](004-universal-variables-for-lambert-solver.md) | Universal variables for the Lambert solver | Accepted |
| [005](005-brouwer-mean-elements-over-kozai.md) | Brouwer mean elements over Kozai | Accepted |
| [006](006-cyrius-port-rust-spec-accuracy-reference.md) | Port to Cyrius as 2.0.0: Rust 1.1.0 is the functional spec, accuracy is the reference | Accepted |
| [007](007-port-api-divergences.md) | The divergence register from Rust 1.1.0 | Accepted (rows appended as the port finds them) |
| [008](008-two-gates-truth-and-bits.md) | Two gates: the truth and the bits | Accepted (P4 fixes K) |
| [009](009-correct-rounding-and-rust-float-semantics.md) | Correct rounding, and Rust's float semantics | Accepted |
| [010](010-json-byte-compatible-with-1x.md) | JSON byte-compatible with 1.x | Accepted (P5 pending) |
| [011](011-perturbation-callbacks.md) | The shape of a perturbation callback | Accepted |
| [012](012-how-bridges-are-built.md) | How the bridges are built | Accepted |
| [013](013-stellar-bridge.md) | The stellar bridge: orbits about a real star | Accepted |
| [014](014-physics-bridge.md) | The physics bridge: a rigid-body world in orbit | Accepted |

001–005 were written for the Rust crate and moved here from `docs/architecture/adr/` on 2026-12-18. The plan of record is
the [port plan](../development/falak-port-plan.md). Why a decision was made lives here; what is non-obvious about the code
lives in [`../architecture/`](../architecture/); how to do something lives in [`../guides/`](../guides/).
