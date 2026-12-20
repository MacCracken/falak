# Falak (فلک) — Orbital Mechanics & Celestial Dynamics

> **Falak** (Arabic/Persian: فلک — sky, celestial sphere) — orbital mechanics and celestial dynamics for the AGNOS science stack

Keplerian orbits, transfer maneuvers, perturbation models, N-body simulation, ephemeris computation, reference frames, spacecraft maneuver planning, orbit propagation, and the circular restricted three-body problem. Self-contained: plain `f64` math with no linear-algebra dependency.

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

## Status

**Falak is being ported from Rust to Cyrius.** So far its bundle holds the orbital elements, Kepler's equation, state vectors, the reference frames, dates, the planets, the Moon and eclipses, perturbations, the restricted three-body problem, maneuvers, transfers with Lambert's problem, N-body systems with their integrators and the Barnes–Hut tree, propagation by Kepler's, Cowell's and Encke's methods and by mean elements, the structs that soorat draws from, and the bridge conversions, and what they stand on: every module of 1.1.0. The examples, the migration guide and the release are to come. It ships as 2.0.0. Progress is in [`state.md`](docs/development/state.md), and the [port plan](docs/development/falak-port-plan.md) says what comes when.

Until then, use the Rust crate. 1.1.0 is the final Rust release; it stays on crates.io and receives no new features. Its examples are in [its README](rust-old/README.md).

```toml
[dependencies]
falak = { version = "1", features = ["logging"] }
```

The modules and features below are 1.1.0's, which is the port's functional spec. Where 1.1.0 is not accurate, 2.0.0 is: [ADR 007](docs/adr/007-port-api-divergences.md) lists every difference.

## Modules

| Module | Description |
|--------|-------------|
| `orbit` | Classical orbital elements, state vectors, periapsis/apoapsis, Keplerian parameters |
| `kepler` | Kepler's equation solver, anomaly conversions (mean, eccentric, true), period, velocity, state vectors |
| `transfer` | Hohmann, bi-elliptic, plane change, phasing, combined (incl. optimal Δi split), Lambert (single and multi-revolution) |
| `perturbation` | J2/J3 oblateness, atmospheric drag (with co-rotating atmosphere helper), solar radiation pressure, third-body effects |
| `nbody` | N-body simulation: direct and Barnes-Hut gravity (geometric or Barnes opening criterion), leapfrog, RK4 and adaptive RK4 (mixed tolerance, optional 5th-order extrapolation) |
| `ephemeris` | Julian dates, sidereal time, planetary (JPL Keplerian elements) and lunar positions, eclipses, rise/set |
| `frame` | Reference frames (ECI, ECEF, perifocal, rotating, geodetic), IAU 2006 precession, IAU 1980 nutation (9-term and full 106-term) |
| `maneuver` | Delta-v budgets, impulsive burns, rocket equation, escape/capture maneuvers |
| `propagate` | Kepler, Cowell and Encke (optionally rectified) propagation; Brouwer–Lyddane mean elements and analytic J2 propagation |
| `cr3bp` | Circular Restricted Three-Body Problem: Lagrange points, Jacobi constant, zero-velocity curves |
| `bridge` | Cross-crate conversions — primitive-value bridges to other AGNOS science crates |
| `integration::soorat` | Downstream consumer API for soorat rendering integration |
| `error` | Unified error types (`FalakError`) for all orbital computations |
| `logging` | Structured logging via `FALAK_LOG` env var (feature-gated) |

## Feature Flags

| Feature | Default | Description |
|---------|---------|-------------|
| `default` | — | No optional features enabled |
| `soorat-compat` | no | Compatibility layer for soorat rendering integration |
| `logging` | no | Structured tracing via `FALAK_LOG` env var |
| `physics` | no | Reserved for a future impetus integration; enables nothing today (the `bridge` module is always available) |

In 2.0.0, `soorat-compat` is part of the one bundle, `logging` becomes the build flag `-D FALAK_LOGGING`, and `physics` stays reserved.

## Building the port

```sh
cyrius deps                              # vendors the pinned stdlib into lib/
cyrius build src/main.cyr build/falak    # compile
cyrius test                              # run the suites
```

## Validated Results

1.1.0 was validated against known astrodynamics results. The port keeps these checks and adds its own reference ([ADR 008](docs/adr/008-two-gates-truth-and-bits.md)):

| Test | Expected | Verified |
|------|----------|----------|
| ISS orbital period (400 km) | ~92.6 min | 92.6 min |
| Hohmann LEO to GEO total delta-v | ~3854 m/s | 3854 m/s |
| GEO orbital period | ~23.93 hr | 23.93 hr |
| J2 RAAN drift (sun-synchronous) | ~0.9856 deg/day | confirmed |
| Lagrange point L1 (Earth-Moon) | ~0.8369 (normalized) | confirmed |
| Jacobi constant conservation | invariant under CR3BP | confirmed |
| Kepler's equation (Newton-Raphson) | converges for all e < 1 | confirmed |
| Vis-viva equation | v = sqrt(mu(2/r - 1/a)) | confirmed |
| Hohmann transfer orbit (energy) | minimum two-impulse transfer | confirmed |
| N-body energy conservation | leapfrog symplectic | confirmed |

## Relationship to AGNOS Science Stack

```text
                   ┌── kiran (game engine)
falak (orbits) ────┼── joshua (simulation)
                   └── soorat (rendering)

tara / impetus / badal ──(primitive f64 values via falak::bridge)──► falak
```

## Dependencies

2.0.0 depends on the Cyrius stdlib only, at the toolchain version pinned in `cyrius.cyml`.

## Consumers

- **kiran** — game engine (orbital mechanics for space simulations)
- **joshua** — simulation manager (celestial body dynamics)
- **impetus** — physics engine (integration bridge)

## Documentation

- [Architecture Overview](docs/architecture/overview.md) — module map, data flow, dependency stack
- [Development Roadmap](docs/development/roadmap.md) — milestones and planned work
- [Port plan](docs/development/falak-port-plan.md) and [state](docs/development/state.md) — the move to Cyrius
- [Decision records](docs/adr/README.md)

## License

GPL-3.0-only. See [LICENSE](LICENSE).
