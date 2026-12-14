# Benchmarks

> Last run: 2026-12-14T09:11:27Z | Commit: `225dd38-dirty` | Branch: `main` | Samples: 100

| Benchmark | Time | ns |
|-----------|-----:|---:|
| `OrbitalElements::new` | 5.9 ns | 5.9433 |
| `solve_kepler_elliptic(e=0.5)` | 86.0 ns | 86.049 |
| `solve_kepler_elliptic(e=0.99)` | 115.0 ns | 115.03 |
| `solve_kepler_hyperbolic(e=1.5)` | 121.7 ns | 121.67 |
| `mean_to_true_anomaly(e=0.3)` | 108.4 ns | 108.44 |
| `elements_to_state` | 48.8 ns | 48.803 |
| `state_to_elements` | 53.5 ns | 53.479 |
| `hohmann(LEO→GEO)` | 10.9 ns | 10.867 |
| `bi_elliptic` | 16.2 ns | 16.163 |
| `plane_change` | 8.9 ns | 8.8864 |
| `lambert(90°)` | 95.1 ns | 95.064 |
| `perifocal_to_eci` | 0.4 ns | 0.36531 |
| `ecef_to_geodetic` | 159.9 ns | 159.87 |
| `calendar_to_jd` | 8.8 ns | 8.8073 |
| `gmst` | 0.2 ns | 0.23142 |
| `propagate::kepler(1_period)` | 56.4 ns | 56.388 |
| `propagate::cowell(100s;dt=10)` | 436.6 ns | 436.62 |
| `j2_acceleration` | 0.7 ns | 0.69562 |
| `propellant_mass_fraction` | 7.6 ns | 7.5585 |
| `escape_delta_v` | 7.9 ns | 7.9467 |
| `nbody_leapfrog_step(2)` | 51.4 ns | 51.391 |
| `nbody_rk4_step(2)` | 149.1 ns | 149.07 |
| `stellar_mass_to_mu` | 0.2 ns | 0.23143 |
| `orbital_to_gravity_force` | 0.2 ns | 0.23156 |
| `solve_kepler_elliptic(e=0.999;M=0.03)` | 149.5 ns | 149.5 |
| `solve_kepler_hyperbolic(e=2;M=100)` | 106.5 ns | 106.51 |
| `lambert(300d;heliocentric)` | 421.8 ns | 421.81 |
| `precess_j2000_to_date` | 30.9 ns | 30.914 |
| `nutation` | 148.2 ns | 148.21 |
| `rise_transit_set` | 62.2 ns | 62.201 |
| `osculating_to_mean` | 218.5 ns | 218.5 |
| `propagate::encke(600s;dt=10;J2)` | 26.0 µs | 25951 |
| `barnes_hut(200;theta=0.5)` | 186.8 µs | 186830 |
