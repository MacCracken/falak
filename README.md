# Falak (فلک) — Orbital Mechanics & Celestial Dynamics

> **Falak** (Arabic/Persian: فلک — sky, celestial sphere) — orbital mechanics and celestial dynamics for the AGNOS science stack

Keplerian orbits, transfer maneuvers, perturbation models, N-body simulation, ephemeris computation, reference frames, spacecraft maneuver planning, orbit propagation, and the circular restricted three-body problem. Self-contained: plain `f64` math with no linear-algebra dependency.

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

## Status

**2.0.0 is the port of the Rust crate 1.1.0 to Cyrius.** It has every public item, test, benchmark and example of 1.1.0. Where 1.1.0 was not accurate, 2.0.0 is: [ADR 007](docs/adr/007-port-api-divergences.md) lists every difference, with both values. Every transcendental function is correctly rounded, so results are the same to the bit on x86_64, aarch64 and Windows.

1.1.0 is the final Rust release. It stays on crates.io and receives no new features.

## Use it

```toml
[deps.falak]
git = "https://github.com/MacCracken/falak.git"
tag = "2.1.1"
modules = ["dist/falak.cyr"]
```

- [Getting started](docs/guides/getting-started.md), and seven runnable [examples](docs/examples/)
- [Migrating from 1.x](docs/guides/migration-2.0.md), with what each part of the Rust crate became

Lengths are in metres, times in seconds, angles in radians and μ in m³/s². A function that can fail returns a code, `FALAK_ERR_NONE` (0) when it did not, and puts its result at its first argument.

### The period of a low orbit

```cyrius
const MU_EARTH = 398600441800000.0;           # m³/s²

# The station's orbit: 400 km up, all but round, tilted by 51.6°.
var iss: FalakOrbitalElements;
var tilt: f64 = 51.6 * 0.017453292519943295;
if (falak_orbital_elements_new(&iss, 6778000.0, 0.0001, tilt, 1.2, 0.5, 0.0, 0) != FALAK_ERR_NONE) { return 1; }

var period: f64 = 0.0;
if (falak_orbital_period(&period, iss.semi_major_axis, MU_EARTH, 0) != FALAK_ERR_NONE) { return 1; }
fmt_float(period / 60.0, 1);                  # 92.6
println(" min");
```

### Hohmann's transfer to the geostationary orbit

```cyrius
var t: FalakHohmannTransfer;
if (falak_hohmann(&t, 6778000.0, 42164000.0, 398600441800000.0, 0) != FALAK_ERR_NONE) { return 1; }
fmt_float(t.total_delta_v, 1);                # 3854.0
println(" m/s");
```

### Lambert's problem between two planets

```cyrius
var r1: FalakVec3;                            # from here (m)
var r2: FalakVec3;                            # ... to there
r1.x = 100000000000.0;
r1.y = 0.0;
r1.z = 0.0;
r2.x = 0.0;
r2.y = 150000000000.0;
r2.z = 0.0;
var days: f64 = 200.0;
var s: FalakLambertSolution;
# 1: the motion is prograde, its angular momentum along +z; not "the short way".
if (falak_lambert(&s, &r1, &r2, days * 86400.0, FALAK_MU_SUN, 1, 0) != FALAK_ERR_NONE) { return 1; }
fmt_float(f64_sqrt(s.v1.x * s.v1.x + s.v1.y * s.v1.y + s.v1.z * s.v1.z) / 1000.0, 2);
println(" km/s at departure");
```

### Bodies that pull at each other

```cyrius
var at: FalakVec3;
var v: FalakVec3;
var bodies: FalakBody[2];
memset(&at, 0, sizeof(FalakVec3));
memset(&v, 0, sizeof(FalakVec3));
falak_body_new(&bodies, &at, &v, 1989000000000000000000000000000.0);                       # the Sun
at.x = 149600000000.0;
v.y = 29780.0;
falak_body_new(&bodies + sizeof(FalakBody), &at, &v, 5972000000000000000000000.0);         # the Earth

# The system owns a copy of them.
var system: FalakSystem;
if (falak_system_new(&system, &bodies, 2, 0.0, 0) != FALAK_ERR_NONE) { return 1; }
var code = falak_nbody_step_leapfrog(&system, 3600.0);                   # an hour on
falak_system_drop(&system);
if (code != FALAK_ERR_NONE) { return 1; }
```

## Modules

| Module | Description |
|--------|-------------|
| `orbit` | Classical orbital elements, periapsis/apoapsis, Keplerian parameters |
| `kepler` | Kepler's equation solver, anomaly conversions (mean, eccentric, true), period, velocity, state vectors |
| `transfer`, `lambert` | Hohmann, bi-elliptic, plane change, phasing, combined (incl. optimal Δi split), Lambert (single and multi-revolution) |
| `perturbation` | J2/J3 oblateness, atmospheric drag (with co-rotating atmosphere helper), solar radiation pressure, third-body effects |
| `nbody`, `barnes_hut` | N-body simulation: direct and Barnes-Hut gravity (geometric or Barnes opening criterion), leapfrog, RK4 and adaptive RK4 (mixed tolerance, optional 5th-order extrapolation) |
| `ephemeris` | Julian dates, sidereal time, planetary (JPL Keplerian elements) and lunar positions, eclipses, rise/set |
| `frame` | Reference frames (ECI, ECEF, perifocal, rotating, geodetic), IAU 2006 precession, IAU 1980 nutation (9-term and full 106-term) |
| `maneuver` | Delta-v budgets, impulsive burns, rocket equation, escape/capture maneuvers |
| `propagate`, `mean_elements` | Kepler, Cowell and Encke (optionally rectified) propagation; Brouwer–Lyddane mean elements and analytic J2 propagation |
| `cr3bp` | Circular Restricted Three-Body Problem: Lagrange points, Jacobi constant, zero-velocity curves |
| `bridge` | Cross-crate conversions — primitive-value bridges to other AGNOS science crates |
| `soorat` | Orbit paths, ground tracks and transfers as soorat draws them |
| `error` | The error codes and `FalakError`, the message of one |
| `logging` | Spans by way of the stdlib's sakshi, at the level `FALAK_LOG` asks for |

Other libraries of the stack are joined to falak by [bridges](docs/guides/bridges.md), each a bundle of its own:

| Bridge | Description |
|--------|-------------|
| `stellar`, to [tara](https://github.com/MacCracken/tara) | A planet about a real star: its light, its transits, how it moves the star, and whether the ageing star reaches it |
| `physics`, to [impetus](https://github.com/MacCracken/impetus) | A world of rigid bodies that falls round the planet, where craft meet, dock and tumble |

The rest is in one bundle, and a program built with `dce = true` carries only what it calls. The spans are compiled in with `-D FALAK_LOGGING`.

## Development

```sh
cyrius deps                                     # resolve dependencies (vendors lib/)
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus the tests replay
cyrius test                                     # run the suites
bash scripts/gates.sh                           # every gate, on three targets: what CI runs
```

## Validated Results

1.1.0 was validated against known astrodynamics results. 2.0.0 keeps these checks and adds a reference of its own, exact values at 256 bits ([ADR 008](docs/adr/008-two-gates-truth-and-bits.md)):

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

tara / impetus / badal ──(plain f64 values, by the bridge functions)──► falak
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
