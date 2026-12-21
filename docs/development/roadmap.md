# Falak Roadmap

> **The port to Cyrius is complete** (M0 to M9, 2026-12-18 to 2026-12-19). 1.1.0 is the final Rust release; it stays on crates.io and receives no new features. How each part was done and checked is in [`falak-port-plan.md`](falak-port-plan.md) and [`state.md`](state.md). Each item below lands with its own ADR, golden rows and benchmark numbers.

## Scope

Falak owns the **mechanics of orbits**: how bodies move under gravity, how spacecraft transfer between orbits, how perturbations alter trajectories, and how to compute ephemerides. It provides the math; consumers decide what to do with it (simulate missions, render planets, plan maneuvers).

Falak does NOT own:
- **Physics engine** → impetus (rigid bodies, forces, collisions)
- **Math primitives** → hisab (vectors, geometry, calculus)
- **Rendering** → soorat/kiran (visual display of orbits)
- **Game logic** → joshua/kiran (mission scenarios, NPCs)

## 2.0.0 — the Cyrius port

Everything 1.1.0 does, accurate by two gates ([ADR 008](../adr/008-two-gates-truth-and-bits.md)), f64 only.

| Milestone | Content |
|---|---|
| M0 | Scaffold, the oracle (truth, model, ERFA, quad integrations), probes P1–P8 |
| M1 | Foundation: math, records, constants, errors, logging, JSON, owned memory |
| M2 | Orbital elements and Kepler |
| M3 | Time and frames |
| M4 | Forces and closed forms: perturbations, CR3BP, maneuvers, 1.1.0's bridges |
| M5 | Transfers and Lambert |
| M6 | N-body |
| M7 | Propagation and mean elements |
| M8 | soorat structs |
| M9 | Release |

Three items of the old 1.2.0 list are part of the port itself: the IAU SOFA cross-validation (ERFA, probe P8 and M3), adversarial inputs (the range-edge sweep and the fuzzers of every milestone, in place of `proptest`), and a benchmark for every module.

## After the port

The order is the maintainer's (2026-12-18): the audit and its repairs first, then bridges and consumers.

- **2.0.1** — the post-release audit and its repairs: done, 2026-12-20
- **2.1.0** — done, 2026-12-20: two bridges, each a bundle of its own ([ADR 012](../adr/012-how-bridges-are-built.md)): `stellar`, to tara ([ADR 013](../adr/013-stellar-bridge.md)), and `physics`, to impetus ([ADR 014](../adr/014-physics-bridge.md)). `rust-old/` goes with it
- **2.1.1** — done, 2026-12-21: a heap overflow, in a buffer used for a text and then for accelerations
- **Later, when their libraries are ported to Cyrius**:
  - [ ] badal (Rust 1.1.1): drag by a real atmosphere's density, and how long a low orbit lasts
- **Consumer corrections** — jyotish's `orbital` feature when jyotish ports, soorat, and kiran and joshua once they have a Cyrius repository

## 2.2 — Time and precision

- [ ] Two-part Julian dates: one f64 resolves 40 µs, which is 19 mm of Earth rotation at the equator

### Time Systems & Precision
- [ ] Full time scale conversions: UTC ↔ TAI ↔ TT ↔ TDB (leap second table)
- [ ] UT1−UTC corrections (delta-UT1 from IERS data)
- [ ] IERS Earth Orientation Parameters (polar motion xp, yp)
- [ ] GAST (Greenwich Apparent Sidereal Time) from GMST + equation of equinoxes

### High-Fidelity Perturbations
- [ ] Higher-order zonal harmonics (J4–J6, configurable degree/order)
- [ ] Solid Earth tides (IERS 2010 conventions)
- [ ] Albedo + Earth infrared radiation pressure
- [ ] Relativistic corrections (Schwarzschild + Lense-Thirring)

### Propagation
- [ ] Event detection framework (apoapsis, periapsis, eclipse entry/exit, altitude crossing)
- [ ] Bulirsch-Stoer integrator (high-order variable-step)

### Analytic Propagation
- [ ] Second-order (J2²) secular rates for `propagate_mean_elements` (first-order Brouwer propagation drifts 0.5 to 5 km a day in LEO)

## 2.3 — Interoperability and orbit determination

- [ ] NRLMSISE-00 atmosphere model (solar flux F10.7, geomagnetic Kp)

### TLE & SGP4
- [ ] TLE parser (Two-Line Element set, standard + 3-line formats)
- [ ] SGP4/SDP4 propagator (Vallado's improved implementation)
- [ ] TLE ↔ osculating element conversion
- [ ] Catalog matching utilities

### Interoperability
- [ ] CCSDS OEM (Orbit Ephemeris Message) read/write
- [ ] CCSDS OPM (Orbit Parameter Message) read/write
- [ ] SP3 format read (GNSS precise ephemeris)

### Orbit Determination — Foundation
- [ ] Measurement models: range, range-rate (Doppler), angles (az/el)
- [ ] Batch least-squares orbit determination
- [ ] State transition matrix (STM) propagation
- [ ] Covariance propagation (linear)

## 2.4 and later — Mission design and operations

### Interplanetary Trajectory Design
- [ ] Patched conics (sphere of influence transitions)
- [ ] Gravity assist (flyby) planning with B-plane targeting
- [ ] Powered flyby modelling
- [ ] Pork-chop plots (launch window analysis)
- [ ] Interplanetary Lambert arcs (heliocentric)

### Orbit Determination — Advanced
- [ ] Extended Kalman Filter (EKF)
- [ ] Unscented Kalman Filter (UKF)
- [ ] Consider parameters (drag coefficient, SRP coefficient estimation)
- [ ] Process noise tuning utilities

### Conjunction & Collision Avoidance
- [ ] Conjunction screening (miss distance, time of closest approach)
- [ ] Probability of collision (Alfano / Chan methods)
- [ ] Conjunction Data Message (CDM) support
- [ ] Maneuver planning for collision avoidance

### Constellation Design
- [ ] Walker delta/star pattern generation
- [ ] Ground coverage analysis (revisit time, coverage percentage)
- [ ] Station visibility windows (access intervals with mask angles)
- [ ] Link budget estimation (free-space path loss, SNR)

### Ground Operations
- [ ] Antenna pointing (azimuth/elevation from geodetic station)
- [ ] Doppler prediction (range-rate to frequency shift)
- [ ] Pass scheduling (multi-station, priority-based)

### Advanced Dynamics
- [ ] Finite burn modelling (continuous thrust with mass depletion)
- [ ] Manifold computation (stable/unstable manifolds at Lagrange points)
- [ ] Halo orbit families (differential correction)
- [ ] Lyapunov orbit computation

### Ephemeris — Full Precision
- [ ] JPL DE440+ reader (binary SPK kernel support)
- [ ] Full VSOP87 planetary theory
- [ ] High-precision lunar ephemeris (ELP 2000-82 or DE-based)

### Validation
- [ ] Vallado appendix test cases (regression suite, ≥50 cases)
- [ ] GMAT cross-validation suite (propagation, OD, maneuvers)
- [ ] 500+ validated test cases
- [ ] Performance benchmarks vs. C/Fortran reference implementations
- [ ] Formal verification of critical numerical paths

## Completed

### v0.1.0 (2026-03-25)
- Core orbital elements, error types, module scaffolding

### v1.0.0 (2026-03-31)
- Kepler's equation solver (elliptic + hyperbolic), all anomaly conversions
- Hohmann, bi-elliptic, plane change, phasing, combined maneuver transfers
- Lambert problem solver (universal variables + Stumpff functions)
- J2/J3 oblateness, atmospheric drag, SRP, third-body perturbations
- N-body simulation (direct O(N²), Barnes-Hut O(N log N))
- Leapfrog, RK4, adaptive RK4 (step-doubling) integrators
- Restricted three-body problem (Lagrange points, Jacobi constant, CR3BP EOM)
- Ephemeris: Julian dates, GMST, simplified planetary/lunar positions
- Eclipse prediction (cylindrical + conical shadow models)
- Rise/set/transit times (Meeus algorithm)
- Reference frame transforms (ECI, ECEF, perifocal, rotating, geodetic)
- IAU 2006 precession, IAU 1980 nutation (9 terms), equation of equinoxes
- Impulsive burns, rocket equation, escape/capture, Oberth effect
- Low-thrust spiral transfers, Edelbaum approximation
- Analytic (Kepler), Cowell, Encke propagation methods
- General perturbation theory (Brouwer mean elements, secular J2 rates)
- Soorat integration (orbit paths, ground tracks, transfer trajectories)
- Cross-crate bridges (tara, impetus, badal)
- Input validation helpers (require_finite, ensure_finite)
- 5 runnable examples, 5 ADRs, comprehensive architecture docs
- 257 tests (249 unit + 5 integration + 3 doc-tests)

### v1.0.1 (2026-12-14) — P(-1) audit
- MSRV 1.100, dependencies at latest releases, unused hisab/impetus dependencies removed, CI actions updated
- Four-way module audit; every finding reproduced and fixed with a regression test against an independent value
- Major repairs: precession direction, nutation table, rise/set sidereal rate, Kepler solvers for e → 1 and large hyperbolic M, parabolic and equatorial element conversion, robust single-revolution Lambert, physical combined maneuver, Encke f(q) term, Brouwer–Lyddane mean elements, secular Ṁ, Barnes-Hut recursion/self-force, adaptive-step and `evolve` safety, climatic precession period, soorat transfer Δv
- NaN/∞ rejected (`NonFinite`) at every fallible entry point; `StateVector::new` and `MeanElements::new` constructors for downstream crates
- README examples compiled as doctests
- 349 tests (337 unit + 5 integration + 7 doc-tests, all features)

### v1.1.0 (2026-12-14) — 1.0.1 audit follow-ups
- Multi-revolution Lambert (`lambert_multi_rev`, `lambert_min_time_of_flight`), validated against Der (2011)
- `CombinedManeuver` per-burn Δv / Δi fields and `combined_maneuver_optimal` (optimal Δi split)
- Full Brouwer–Lyddane J2 map with long-period terms (`osculating_to_mean_brouwer`, `mean_to_osculating`) for analytic J2 propagation
- Encke with rectification (`encke_rectified`)
- Adaptive step options: mixed abs/rel tolerance and 5th-order local extrapolation (`step_adaptive_with`)
- Barnes (1994) opening criterion option (`compute_accelerations_barnes_hut_with`)
- `atmosphere_relative_velocity` helper for drag
- Planetary positions from JPL Table 1 with inclination and latitude; full 106-term IAU 1980 nutation (`nutation_iau1980`)
- 403 tests (389 unit + 5 integration + 9 doc-tests, all features)
