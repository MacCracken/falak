# Benchmarks: Rust 1.1.0 against the Cyrius port

The Rust column is falak 1.1.0's own record: 42 criterion benches, recorded 2026-12-14T10:26:59Z at commit `71a7a77-dirty` and copied as text
from 1.1.0's `bench-history.csv`. No Rust is built or run for this file (ADR 006). Each Cyrius twin lands with its module (port
plan §9). Speed is measured, never gated; a claim of a speedup carries its numbers here and in the CHANGELOG.

**Five Rust rows are not measurements.** A result under 1 ns is a call the compiler folded away, so those rows are marked
"folded" and a twin has nothing to be compared with.

**Method for the twins**: the least of five runs on one pinned core, less a floor (the same loop with no call). A run counts only if
other processes used under 3 % of the host while it ran. All 42 were taken on 2026-12-19 at cyrius 6.7.23; their minima
spread by 1 to 9 % from run to run. 6.7.23 keeps the values of a float expression in registers, which took 21 to 38 % off most of those also taken at
6.7.22 and 6 to 44 % off the rest. Most of the cost is the correctly rounded sines ([P6](development/port-parity.md)), the price of the same bits on every target.
The pin has moved to 6.7.24 since, whose compiler is 6.7.23's but for its version, so the times stand.

**After the audit** (2026-12-20) 2.0.0 and the repaired tree were timed in turn, six times each on one pinned core. Eight rows below are the new ones. A check that
every validated call makes is cheaper, which took 43 % off `OrbitalElements::new`, 16 % off `propagate::kepler`, 13 % off `state_to_elements` and 7 % off `propagate::cowell`.
A success now has to be finite numbers, which costs `hohmann` 19 ns, `bi_elliptic` 27 ns and `plane_change` 8 ns. The other rows moved by less than the runs differ.

Figures are ns per call.

| Bench | Rust 1.1.0 | Cyrius |
|---|---:|---:|
| `OrbitalElements::new` | 5.7 | 34 (5.9×) |
| `solve_kepler_elliptic(e=0.5)` | 87.2 | 590 (6.8×) |
| `solve_kepler_elliptic(e=0.99)` | 115 | 819 (7.1×) |
| `solve_kepler_hyperbolic(e=1.5)` | 122 | 1,149 (9.4×) |
| `mean_to_true_anomaly(e=0.3)` | 106 | 806 (7.6×) |
| `elements_to_state` | 48.2 | 497 (10.3×) |
| `state_to_elements` | 53.5 | 453 (8.5×) |
| `hohmann(LEO→GEO)` | 10.9 | 69 (6.4×) |
| `bi_elliptic` | 16.2 | 103 (6.3×) |
| `plane_change` | 9.0 | 106 (11.7×) |
| `lambert(90°)` | 96.8 | 1,309 (13.5×) |
| `perifocal_to_eci` | folded | 275 |
| `ecef_to_geodetic` | 159 | 1,148 (7.2×) |
| `calendar_to_jd` | 8.6 | 18 (2.0×) |
| `gmst` | folded | 18 |
| `propagate::kepler(1_period)` | 56.2 | 247 (4.4×) |
| `propagate::cowell(100s;dt=10)` | 436 | 1,746 (4.0×) |
| `j2_acceleration` | folded | 16 |
| `propellant_mass_fraction` | 7.4 | 75 (10.2×) |
| `escape_delta_v` | 8.0 | 40 (5.0×) |
| `nbody_leapfrog_step(2)` | 53.1 | 240 (4.5×) |
| `nbody_rk4_step(2)` | 149 | 558 (3.7×) |
| `stellar_mass_to_mu` | folded | 2 |
| `orbital_to_gravity_force` | folded | 6 |
| `solve_kepler_elliptic(e=0.999;M=0.03)` | 147 | 1,081 (7.4×) |
| `solve_kepler_hyperbolic(e=2;M=100)` | 106 | 1,032 (9.7×) |
| `lambert(300d;heliocentric)` | 400 | 3,024 (7.6×) |
| `precess_j2000_to_date` | 30.8 | 306 (9.9×) |
| `nutation` | 147 | 991 (6.7×) |
| `rise_transit_set` | 61.7 | 468 (7.6×) |
| `osculating_to_mean` | 198 | 1,629 (8.2×) |
| `propagate::encke(600s;dt=10;J2)` | 26,045 | 148,367 (5.7×) |
| `barnes_hut(200;theta=0.5)` | 186,700 | 469,567 (2.5×) |
| `nutation_iau1980(106_terms)` | 1,457 | 10,125 (6.9×) |
| `osculating_to_mean_brouwer` | 226 | 1,813 (8.0×) |
| `mean_to_osculating` | 413 | 3,158 (7.6×) |
| `propagate::encke_rectified(1d;dt=60;J2;1e-3)` | 402,990 | 3,069,000 (7.6×) |
| `lambert_multi_rev(N=1;100deg)` | 1,123 | 5,597 (5.0×) |
| `combined_maneuver_optimal(LEO->GEO;28.5deg)` | 383 | 4,713 (12.3×) |
| `planetary_position(Mars)` | 157 | 1,170 (7.5×) |
| `nbody_step_adaptive_with(2;extrapolated)` | 548 | 2,375 (4.3×) |
| `barnes_hut_with(200;theta=0.5;Barnes)` | 209,910 | 522,061 (2.5×) |

## The bridges

They are not of 1.1.0, so they have no Rust column. Taken on 2026-12-20 at cyrius 6.7.24 as the twins were: the least of five runs on one pinned core, less a floor of 2 or 3 ns. The five differ by 3 % at most.

| Bench | Cyrius |
|---|---:|
| a star's habitable zone | 87 ns |
| a planet's sunlight | 59 ns |
| the star's speed | 280 ns |
| a transit, at 0.05 au with e = 0.2 | 12.5 µs |
| the ageing star, for the Sun and the Earth | 155 ms, nearly all of it tara's |
| the tide at a place of the world, with the bulge | 257 ns |
| the gradient's torque | 247 ns |
| the orbit's directions | 157 ns |
| a step of a world of ten bodies, none touching | 44.6 µs, of which impetus's own step is 12.4 |
