# Falak (فلک) — Orbital Mechanics & Celestial Dynamics

> **Falak** (Arabic/Persian: فلک — sky, celestial sphere) — orbital mechanics and celestial dynamics for the AGNOS science stack

Keplerian orbits, transfer maneuvers, perturbation models, N-body simulation, ephemeris computation, reference frames, spacecraft maneuver planning, orbit propagation, and the circular restricted three-body problem. Self-contained: plain `f64` / `[f64; 3]` math with no linear-algebra dependency.

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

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

```toml
[dependencies]
falak = { version = "1", features = ["logging"] }
```

## Quick Start

### LEO Orbit — Period Calculation

```rust
use falak::kepler;
use falak::orbit::OrbitalElements;

const MU_EARTH: f64 = 3.986_004_418e14; // m³/s²

// ISS-like orbit: 400 km altitude, nearly circular, 51.6° inclination
let iss = OrbitalElements::new(
    6_778_000.0,            // semi-major axis (m)
    0.0001,                 // eccentricity (nearly circular)
    51.6_f64.to_radians(),  // inclination (rad)
    1.2,                    // RAAN (rad)
    0.5,                    // argument of periapsis (rad)
    0.0,                    // true anomaly (rad)
)?;

let period = kepler::orbital_period(iss.semi_major_axis, MU_EARTH)?;
let period_min = period / 60.0;
assert!((period_min - 92.6).abs() < 0.5); // ~92.6 min
# Ok::<(), falak::FalakError>(())
```

### Hohmann Transfer — LEO to GEO

```rust
use falak::transfer::hohmann;

let r_leo = 6_778_000.0;   // 400 km altitude (m)
let r_geo = 42_164_000.0;  // GEO radius (m)
let mu = 3.986_004_418e14; // Earth gravitational parameter (m³/s²)

let transfer = hohmann(r_leo, r_geo, mu)?;
assert!((transfer.total_delta_v - 3854.0).abs() < 10.0); // ~3854 m/s
# Ok::<(), falak::FalakError>(())
```

### Lambert Problem — Interplanetary Transfer

```rust
use falak::perturbation::MU_SUN;
use falak::transfer::lambert;

let r1 = [1.0e11, 0.0, 0.0];  // departure position (m)
let r2 = [0.0, 1.5e11, 0.0];  // arrival position (m)
let tof = 200.0 * 86_400.0;   // time of flight (s)

// `true`: prograde motion (angular momentum along +z), not "short way"
let solution = lambert(r1, r2, tof, MU_SUN, true)?;
let [vx, vy, vz] = solution.v1;
let v1 = (vx * vx + vy * vy + vz * vz).sqrt();
assert!(v1 > 0.0); // departure speed (m/s)
# Ok::<(), falak::FalakError>(())
```

### N-Body Simulation

```rust
use falak::nbody::{self, Body, System};

let bodies = vec![
    Body::new([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 1.989e30),          // Sun
    Body::new([1.496e11, 0.0, 0.0], [0.0, 29_780.0, 0.0], 5.972e24), // Earth
    Body::new([2.279e11, 0.0, 0.0], [0.0, 24_077.0, 0.0], 6.417e23), // Mars
];

let mut system = System::new(bodies, 0.0)?; // no softening
nbody::step_leapfrog(&mut system, 3600.0);  // advance 1 hour
# Ok::<(), falak::FalakError>(())
```

## Validated Results

All implementations validated against known astrodynamics results:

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

## Dependency Stack

```text
falak
  ├── serde (derive)
  ├── thiserror
  ├── tracing
  └── tracing-subscriber (optional: `logging` feature)
```

## Consumers

- **kiran** — game engine (orbital mechanics for space simulations)
- **joshua** — simulation manager (celestial body dynamics)
- **impetus** — physics engine (integration bridge)

## Documentation

- [Architecture Overview](docs/architecture/overview.md) — module map, data flow, dependency stack
- [Development Roadmap](docs/development/roadmap.md) — milestones and planned work

## License

GPL-3.0-only. See [LICENSE](LICENSE).
