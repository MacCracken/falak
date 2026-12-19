# ADR-002: Feature-Gated Optional Dependencies

**Status**: Accepted
**Date**: 2026-03-25

## Context

Consumers may not need physics integration or logging overhead. A space sim that only converts orbital elements should not pay compile-time or binary-size costs for a full integration backend or structured logging infrastructure.

## Decision

Optional dependencies are placed behind Cargo feature gates:

- **`impetus`**: physics integration backend — gated behind the `physics` feature
- **`tracing-subscriber`**: structured logging output — gated behind the `logging` feature
- **Core functionality** (Keplerian conversion, Lambert solver, propagation, perturbations) is always available with zero optional deps

The default feature set is empty. Consumers opt in to exactly what they need.

## Consequences

- Minimal consumers get a smaller, faster compile with no transitive dependency bloat
- CI must test all feature combinations (`--no-default-features`, `--all-features`, and individual gates) to prevent feature-gated code from silently breaking
- Adding a new optional dependency requires a new feature gate and a CI matrix entry
- Consumers (kiran, joshua, impetus) declare only the features they actually use in their `Cargo.toml`

## Update (1.0.1)

The optional `impetus` dependency was removed because no code imported it (cargo 1.100 reports it as unused). The `physics` feature remains as a reserved no-op so existing feature lists still build; impetus coupling goes through the always-on primitive-value bridges (ADR-003).

## Update (the Cyrius port, 2.0.0)

[ADR 006](006-cyrius-port-rust-spec-accuracy-reference.md), decision D6, says what the features become. `soorat-compat` is part of the one bundle, since it adds no dependency and dead code is dropped. `logging` is the build flag `-D FALAK_LOGGING`. `physics` stays a reserved name until the port, its audit and the repairs are done, because a Cyrius feature has to select a dependency.
