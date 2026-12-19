# Benchmarks

> Last run: 2026-12-14T10:26:59Z | Commit: `71a7a77-dirty` | Branch: `main` | Samples: 100

| Benchmark | Time | ns |
|-----------|-----:|---:|
| `OrbitalElements::new` | 5.7 ns | 5.7001 |
| `solve_kepler_elliptic(e=0.5)` | 87.2 ns | 87.227 |
| `solve_kepler_elliptic(e=0.99)` | 115.4 ns | 115.36 |
| `solve_kepler_hyperbolic(e=1.5)` | 122.1 ns | 122.09 |
| `mean_to_true_anomaly(e=0.3)` | 106.2 ns | 106.25 |
| `elements_to_state` | 48.2 ns | 48.205 |
| `state_to_elements` | 53.5 ns | 53.538 |
| `hohmann(LEO→GEO)` | 10.9 ns | 10.897 |
| `bi_elliptic` | 16.2 ns | 16.178 |
| `plane_change` | 9.0 ns | 9.0391 |
| `lambert(90°)` | 96.8 ns | 96.836 |
| `perifocal_to_eci` | 0.4 ns | 0.36425 |
| `ecef_to_geodetic` | 159.0 ns | 159.02 |
| `calendar_to_jd` | 8.6 ns | 8.5879 |
| `gmst` | 0.2 ns | 0.23155 |
| `propagate::kepler(1_period)` | 56.2 ns | 56.176 |
| `propagate::cowell(100s;dt=10)` | 436.4 ns | 436.37 |
| `j2_acceleration` | 0.7 ns | 0.69498 |
| `propellant_mass_fraction` | 7.4 ns | 7.3715 |
| `escape_delta_v` | 8.0 ns | 7.9624 |
| `nbody_leapfrog_step(2)` | 53.1 ns | 53.109 |
| `nbody_rk4_step(2)` | 148.8 ns | 148.76 |
| `stellar_mass_to_mu` | 0.2 ns | 0.23163 |
| `orbital_to_gravity_force` | 0.2 ns | 0.23086 |
| `solve_kepler_elliptic(e=0.999;M=0.03)` | 147.0 ns | 147.04 |
| `solve_kepler_hyperbolic(e=2;M=100)` | 106.2 ns | 106.19 |
| `lambert(300d;heliocentric)` | 399.7 ns | 399.74 |
| `precess_j2000_to_date` | 30.8 ns | 30.81 |
| `nutation` | 146.8 ns | 146.8 |
| `rise_transit_set` | 61.7 ns | 61.714 |
| `osculating_to_mean` | 197.7 ns | 197.74 |
| `propagate::encke(600s;dt=10;J2)` | 26.0 µs | 26045 |
| `barnes_hut(200;theta=0.5)` | 186.7 µs | 186700 |
| `nutation_iau1980(106_terms)` | 1.5 µs | 1456.9 |
| `osculating_to_mean_brouwer` | 226.0 ns | 226.01 |
| `mean_to_osculating` | 413.0 ns | 413.04 |
| `propagate::encke_rectified(1d;dt=60;J2;1e-3)` | 403.0 µs | 402990 |
| `lambert_multi_rev(N=1;100deg)` | 1.1 µs | 1122.6 |
| `combined_maneuver_optimal(LEO->GEO;28.5deg)` | 383.3 ns | 383.33 |
| `planetary_position(Mars)` | 157.1 ns | 157.13 |
| `nbody_step_adaptive_with(2;extrapolated)` | 548.5 ns | 548.46 |
| `barnes_hut_with(200;theta=0.5;Barnes)` | 209.9 µs | 209910 |
