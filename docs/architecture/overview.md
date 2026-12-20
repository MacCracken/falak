# Architecture Overview

> Falak — Orbital mechanics and celestial dynamics for AGNOS

Falak is a Cyrius library since 2.0.0. This page gives its modules, then the map of the Rust 1.1.0 crate they were ported from.

## Module map

The core is one bundle, `dist/falak.cyr`. The order is the dependency order in `cyrius.cyml` `[lib]`, and no `src/` file includes another.

| Module | Ported in | Content |
|---|---|---|
| `constants` | M1 | generated from the spec record: each constant from its cited source, and 1.1.0's thresholds and caps |
| `crmath_data`, `crmath_ext`, `mathx` | M1 | falak's own `sinh`, `cosh`, `asinh` and `atanh` with their generated tables; the correctly rounded transcendentals and Rust's float rules ([ADR 009](../adr/009-correct-rounding-and-rust-float-semantics.md)) |
| `vec3` | M1 | the vector and synodic-state records |
| `numtext` | M1 | Rust's `{}` text of an f64. `{:.N}` and `{:.Ne}` are the stdlib's `float_text` |
| `owned` | M1 | `FalakBuf`, an owned growable array, and `FalakRegion`, scratch memory given back at once |
| `error` | M1 | `FALAK_ERR_*` and `FalakError`, with 1.1.0's text |
| `logging` | M1 | `FALAK_LOG`, the spans and the event, under `-D FALAK_LOGGING` |
| `json` | M1 | the parts of every type's JSON codec ([ADR 010](../adr/010-json-byte-compatible-with-1x.md)) |
| `orbit`, `kepler` | M2 | elements, Kepler's equation, anomalies, state vectors |
| `nutation_data`, `frame`, `ephemeris_data`, `ephemeris` | M3 | the generated 106-term series; frames, precession and nutation; the generated coefficients of sidereal time, planets and Moon; time, planets, Moon, eclipses, rise and set |
| `perturbation`, `cr3bp`, `maneuver`, `bridge` | M4 | one per Rust module |
| `transfer`, `lambert` | M5 | the Hohmann family and the optimal Δi split; Lambert, single and multi-revolution |
| `nbody`, `barnes_hut` | M6 | direct summation and the integrators; the octree as a node arena |
| `propagate`, `mean_elements` | M7 | Kepler, Cowell and Encke with the consumer's callback ([ADR 011](../adr/011-perturbation-callbacks.md)); the Brouwer–Lyddane maps |
| `soorat` | M8 | visualization structs |

A bridge is a bundle of its own, which needs the core and a sibling library ([ADR 012](../adr/012-how-bridges-are-built.md), [guide](../guides/bridges.md)):

| Bundle | Modules | Stands on | Content |
|---|---|---|---|
| `dist/falak-stellar.cyr` | `stellar_data`, `stellar` | tara 2.1.1 | the generated limits of the habitable zone; a planet about a real star ([ADR 013](../adr/013-stellar-bridge.md)) |
| `dist/falak-physics.cyr` | `physics` | impetus 2.0.0, 3D | a world of rigid bodies about an anchor in free fall ([ADR 014](../adr/014-physics-bridge.md)) |

## The crate it was ported from: Rust 1.1.0

Its source is at the tag `1.1.0`, and what follows is its map. The names are Rust's; [the migration guide](../guides/migration-2.0.md) gives the Cyrius ones.

### System diagram

```
                    ┌─────────────────────────────────────────┐
                    │              falak                        │
                    │    orbital mechanics & celestial dynamics │
                    ├─────────────────────────────────────────┤
                    │                                         │
                    │  ┌───────────┐   ┌──────────────┐      │
                    │  │  orbit    │   │  ephemeris    │      │
                    │  │  elements │   │  Julian date  │      │
                    │  │  kepler   │   │  planets/moon │      │
                    │  │  transfer │   │  eclipse      │      │
                    │  └─────┬─────┘   └──────┬───────┘      │
                    │        │                │               │
                    │  ┌─────┴─────┐   ┌──────┴───────┐      │
                    │  │maneuver   │   │  frame       │      │
                    │  │burns, dv  │   │  ECI/ECEF    │      │
                    │  │low-thrust │   │  geodetic    │      │
                    │  │Edelbaum   │   │  precession  │      │
                    │  └─────┬─────┘   └──────┬───────┘      │
                    │        │                │               │
                    │  ┌─────┴────────────────┴───────┐      │
                    │  │     perturbation + propagate   │      │
                    │  │  J2/J3, drag, SRP, third-body │      │
                    │  │  Kepler/Cowell/Encke/Brouwer  │      │
                    │  └──────────────┬────────────────┘      │
                    │                 │                        │
                    │  ┌──────────────┴────────────────┐      │
                    │  │  nbody          cr3bp          │      │
                    │  │  N-body sim     Lagrange pts   │      │
                    │  │  Barnes-Hut     Jacobi const   │      │
                    │  └──────────────────────────────┘       │
                    │                                         │
                    └─────────────────┬───────────────────────┘
                                      │
              ┌───────────────────────┼───────────────────────┐
              │                       │                       │
       ┌──────┴──────┐      ┌────────┴────────┐    ┌────────┴───────┐
       │   kiran     │      │    joshua       │    │    soorat      │
       │ (game       │      │ (celestial     │    │ (visual world) │
       │  engine)    │      │  simulation)   │    │                │
       └─────────────┘      └─────────────────┘    └────────────────┘
```

### Module structure

### `error` (always available)

Error types and input validation for all fallible operations.

| File | Key Types | Purpose |
|------|-----------|---------|
| `error.rs` | `FalakError`, `Result<T>` | Six error variants with `Cow<'static, str>` messages |
| | `require_finite()`, `ensure_finite()` | Input/output NaN/Inf guards at API boundaries |

### `orbit` (always available)

Classical Keplerian orbital elements.

| File | Key Types | Purpose |
|------|-----------|---------|
| `orbit.rs` | `OrbitalElements` | Six classical elements (a, e, i, RAAN, omega, nu) with validation |

### `kepler` (always available)

Kepler's equation solver, anomaly conversions, state vector transforms.

| File | Key Types | Purpose |
|------|-----------|---------|
| `kepler.rs` | `StateVector` | Position + velocity state `[x, y, z]` pairs |
| | `solve_kepler_elliptic()` | Newton-Raphson Kepler solver for e < 1 |
| | `solve_kepler_hyperbolic()` | Kepler solver for e > 1 |
| | `elements_to_state()`, `state_to_elements()` | Orbital elements <-> state vector conversion |
| | Anomaly conversions | Mean, eccentric, true, hyperbolic anomaly transforms |

### `transfer` (always available)

Orbital transfer maneuvers -- Hohmann, bi-elliptic, plane change, Lambert.

| File | Key Types | Purpose |
|------|-----------|---------|
| `transfer.rs` | `HohmannTransfer` | Two-impulse minimum-energy coplanar transfer |
| | `BiEllipticTransfer` | Three-impulse transfer via intermediate apoapsis |
| | `PlaneChange` | Simple inclination change maneuver |
| | `LambertSolution` | Two-point boundary value problem solver |
| | `lambert_multi_rev()`, `lambert_min_time_of_flight()` | N-revolution Lambert (both branches) and its minimum time of flight |
| | `CombinedManeuver` | Hohmann with plane change merged into the burns (per-burn Δv/Δi) |
| | `combined_maneuver_optimal()` | Optimal split of Δi between the two burns |

### `perturbation` (always available)

Perturbation accelerations for orbit propagation.

| File | Key Types | Purpose |
|------|-----------|---------|
| `perturbation.rs` | `j2_acceleration()`, `j3_acceleration()` | Oblateness perturbation (zonal harmonics) |
| | `drag_acceleration()` | Atmospheric drag with `AtmosphereParams` (atmosphere-relative velocity) |
| | `atmosphere_relative_velocity()` | v − ω × r for a co-rotating atmosphere |
| | `srp_acceleration()` | Solar radiation pressure at arbitrary AU |
| | `third_body_acceleration()` | Third-body gravitational perturbation |
| | `j2_secular_rates()` | Secular RAAN/omega drift rates |

### `nbody` (always available)

N-body gravitational simulation with multiple integrators.

| File | Key Types | Purpose |
|------|-----------|---------|
| `nbody.rs` | `Body` | Gravitating body with position, velocity, mass, optional mu |
| | `System` | Collection of bodies with softening parameter |
| | `Integrator` | Enum: `Leapfrog`, `Rk4` |
| | `step_leapfrog()`, `step_rk4()` | Symplectic and explicit integrators |
| | `step_adaptive()` | Adaptive-step RK4 with error control |
| | `step_adaptive_with()`, `AdaptiveOptions` | Mixed abs/rel tolerance, optional 5th-order local extrapolation |
| | `compute_accelerations_barnes_hut()` | O(N log N) tree-based gravity |
| | `compute_accelerations_barnes_hut_with()`, `OpeningCriterion` | Geometric or Barnes (1994) cell-opening criterion |

### `ephemeris` (always available)

Julian dates, sidereal time, planetary/lunar positions, eclipse detection.

| File | Key Types | Purpose |
|------|-----------|---------|
| `ephemeris.rs` | `PlanetaryPosition`, `Planet` | Simplified planetary ephemeris (ecliptic lon/lat/distance) |
| | `LunarPosition` | Lunar position model |
| | `RiseTransitSet` | Observer-centric rise/transit/set times |
| | `EclipseInfo`, `EclipseState` | Cylindrical and conical eclipse shadow models |
| | `calendar_to_jd()`, `gmst()` | Julian date conversions, Greenwich sidereal time |

### `frame` (always available)

Reference frame transformations.

| File | Key Types | Purpose |
|------|-----------|---------|
| `frame.rs` | `Geodetic` | Latitude, longitude, altitude (WGS84) |
| | `perifocal_to_eci()`, `eci_to_perifocal()` | Perifocal <-> ECI rotation |
| | `eci_to_ecef()`, `ecef_to_eci()` | Inertial <-> rotating Earth |
| | `ecef_to_geodetic()`, `geodetic_to_ecef()` | Cartesian <-> WGS84 geodetic |
| | `inertial_to_rotating()`, `rotating_to_inertial()` | Generic rotating frame transform |
| | `precession_angles()`, `nutation()` | IAU 2006 precession, 9-term IAU 1980 nutation |
| | `nutation_iau1980()` | Full 106-term IAU 1980 nutation |

### `maneuver` (always available)

Spacecraft maneuver planning -- burns, rocket equation, low-thrust.

| File | Key Types | Purpose |
|------|-----------|---------|
| `maneuver.rs` | `ImpulsiveBurn` | Delta-v vector in local orbital frame [prograde, normal, radial] |
| | `ManeuverPlan`, `ScheduledBurn` | Ordered sequence of timed burns |
| | `propellant_mass_fraction()`, `max_delta_v()` | Tsiolkovsky rocket equation |
| | `escape_delta_v()`, `capture_delta_v()` | Hyperbolic excess velocity burns |
| | `LowThrustTransfer` | Continuous low-thrust spiral transfer |
| | `edelbaum_delta_v()` | Edelbaum combined plane-change/orbit-raise |

### `propagate` (always available)

Orbit propagation -- analytic two-body, numerical Cowell/Encke, Brouwer mean elements.

| File | Key Types | Purpose |
|------|-----------|---------|
| `propagate.rs` | `kepler()` | Analytic two-body propagation via mean anomaly |
| | `cowell()` | Numerical propagation with arbitrary perturbation forces |
| | `encke()` | Encke's method -- propagate deviation from reference orbit |
| | `encke_rectified()` | Encke with re-osculation when the deviation grows |
| | `two_body()` | Multi-step two-body numerical propagation |
| | `MeanElements` | Brouwer mean orbital elements |
| | `osculating_to_mean()`, `propagate_mean_elements()` | Brouwer–Lyddane short-period removal (J2), secular J2 propagation |
| | `osculating_to_mean_brouwer()`, `mean_to_osculating()` | Full Brouwer–Lyddane map (short + long period) for analytic J2 propagation |
| | `PerturbationFn` | Trait alias for perturbation acceleration callbacks |

### `cr3bp` (always available)

Circular Restricted Three-Body Problem.

| File | Key Types | Purpose |
|------|-----------|---------|
| `cr3bp.rs` | `LagrangePoints` | All five libration points (L1-L5) via Newton's method |
| | `MassRatio`, `SynodicState` | Type aliases for CR3BP normalized coordinates |
| | `jacobi_constant()` | Energy-like integral of motion |
| | `equations_of_motion()` | State derivative in the synodic frame |
| | `pseudo_potential()`, `zero_velocity_value()` | Effective potential and zero-velocity curves |

### `bridge` (always available)

Cross-crate primitive-value bridges for other AGNOS science crates.

| File | Key Types | Purpose |
|------|-----------|---------|
| `bridge.rs` | `stellar_mass_to_mu()` | Tara bridge: stellar mass -> gravitational parameter |
| | `luminosity_to_habitable_zone_au()` | Tara bridge: luminosity -> habitable zone distance |
| | `orbital_to_gravity_force()` | Impetus bridge: position -> gravitational force |
| | `escape_energy_deficit()` | Impetus bridge: bound/escaping orbit check |
| | `solar_distance_to_insolation()` | Badal bridge: distance -> insolation |
| | `eccentricity_to_climate_variation()` | Badal bridge: orbital -> climate forcing |

### `integration::soorat` (feature: `soorat-compat`)

Visualization data structures for soorat rendering.

| File | Key Types | Purpose |
|------|-----------|---------|
| `integration/soorat.rs` | `OrbitPath` | Trajectory points with velocity color mapping |
| | `GroundTrack` | Sub-satellite ground track (lat/lon) |
| | `TransferTrajectory` | Transfer orbit visualization with departure/arrival |
| | `PlanetaryPositions`, `CelestialBody` | Solar system snapshot for scene rendering |

### `logging` (feature: `logging`)

Structured tracing subscriber setup.

| File | Key Types | Purpose |
|------|-----------|---------|
| `logging.rs` | `init()`, `init_with_level()` | tracing-subscriber with `FALAK_LOG` env var filter |

## Data Flow

```
OrbitalElements (orbit)
    │
    ├──► kepler ──► StateVector, anomaly conversions, period, velocity
    │                    │
    │                    ├──► transfer ──► HohmannTransfer, LambertSolution
    │                    │                    │
    │                    │                    ▼
    │                    │               maneuver ──► ImpulsiveBurn, ManeuverPlan
    │                    │                    │
    │                    │                    ▼
    │                    │               propagate ──► kepler/cowell/encke propagation
    │                    │                    │
    │                    │                    ▼
    │                    │            perturbation ──► J2/J3, drag, SRP accelerations
    │                    │
    │                    └──► nbody ──► System evolution (leapfrog/RK4/Barnes-Hut)
    │
    └──► cr3bp ──► LagrangePoints, Jacobi constant

ephemeris ──► Julian dates, GMST, planetary/lunar positions, eclipse
    │
    ▼
frame ──► ECI/ECEF/perifocal/geodetic coordinate transforms

bridge ──► tara/impetus/badal primitive-value conversions (always available)

integration::soorat ──► OrbitPath, GroundTrack, TransferTrajectory (soorat-compat)
```

**Bridge pattern**: All bridge functions are dependency-free -- they take f64 primitives, not external crate types. The game engine orchestrates, calling science crates and bridge functions separately.

## Error Handling

Every public fallible function returns `Result<T, FalakError>`. Validation:

1. **Input**: `require_finite()` / `require_all_finite()` / `require_finite_vec3()` -- reject NaN/Inf at API boundaries before any computation (`NonFinite`). Wired into the fallible entry points in 1.0.1; before that the helpers existed but were unused and NaN passed `x <= 0.0`-style checks.
2. **Domain**: physics boundary checks (negative eccentricity, non-positive semi-major axis, invalid mass ratio, open-orbit true anomaly beyond the asymptotes, ...) return `InvalidParameter`; iterative solvers return `ConvergenceError`.
3. **Output**: `ensure_finite()` is available for guarding computed results.

Infallible functions (plain `f64` / `[f64; 3]` returns) do not validate; non-finite inputs propagate as NaN.

`FalakError` variants:
- `InvalidParameter` -- out-of-range inputs
- `MathError` -- division by zero, domain errors
- `ConvergenceError` -- iterative solver failure (with iteration count)
- `EphemerisError` -- ephemeris lookup failure
- `NonFinite` -- NaN/Inf detected (with context and value)
- `Io` -- I/O errors (wraps `std::io::Error`)

All messages use `Cow<'static, str>` -- zero allocation on static messages, heap only when formatting dynamic values.

## Observability

1.1.0 traces through the `tracing` crate: 41 `#[instrument]` spans on its public functions, 33 at `trace` (single computations) and 8 at `debug` (propagation and Lambert), and one `debug!` event, the number of rectifications `encke_rectified` made. It logs no `warn!` or `error!` event: a failure is the returned error. `FALAK_LOG` sets the filter when the `logging` feature is on.

## Constants

Distributed across modules, SI units throughout. Key sources:

| Module | Constants | Source |
|--------|-----------|--------|
| `kepler` | `G` (6.674e-11 m^3 kg^-1 s^-2) | CODATA 2018 |
| `perturbation` | `J2_EARTH`, `J3_EARTH`, `R_EARTH`, `MU_SUN`, `AU_METRES` | WGS84, IAU |
| `ephemeris` | `J2000_JD`, `UNIX_EPOCH_JD`, `SECONDS_PER_DAY`, `EARTH_ROTATION_RATE` | IAU/IERS 2010 |
| `frame` | `WGS84_A`, `WGS84_F`, `WGS84_E2` | WGS84 ellipsoid |

All angular values in radians, distances in metres, times in seconds.

## Feature Flags

| Feature | Default | Depends On | Description |
|---------|---------|------------|-------------|
| `soorat-compat` | no | -- | Soorat visualization types (OrbitPath, GroundTrack, etc.) |
| `logging` | no | `dep:tracing-subscriber` | Structured tracing subscriber with `FALAK_LOG` env filter |
| `physics` | no | -- | Reserved for a future impetus integration; enables nothing today |

## Consumers

- **kiran** -- game engine: orbital mechanics for space simulations, mission planning UI
- **joshua** -- simulation: celestial body dynamics, multi-body evolution, mission analysis
- **soorat** -- visual engine: consumes `integration::soorat` types for orbit/ground-track rendering
- **impetus** -- physics engine: gravity force/energy values via the always-on `bridge` functions
