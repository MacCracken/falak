use criterion::{Criterion, criterion_group, criterion_main};

fn orbit_creation(c: &mut Criterion) {
    c.bench_function("OrbitalElements::new", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::orbit::OrbitalElements::new(
                7000.0e3, 0.01, 0.9, 1.0, 0.5, 0.0,
            ));
        });
    });
}

fn kepler_elliptic(c: &mut Criterion) {
    c.bench_function("solve_kepler_elliptic(e=0.5)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::solve_kepler_elliptic(1.5, 0.5));
        });
    });

    c.bench_function("solve_kepler_elliptic(e=0.99)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::solve_kepler_elliptic(0.1, 0.99));
        });
    });
}

fn kepler_hyperbolic(c: &mut Criterion) {
    c.bench_function("solve_kepler_hyperbolic(e=1.5)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::solve_kepler_hyperbolic(2.0, 1.5));
        });
    });
}

fn anomaly_conversions(c: &mut Criterion) {
    c.bench_function("mean_to_true_anomaly(e=0.3)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::mean_to_true_anomaly(1.0, 0.3));
        });
    });
}

fn state_vector_roundtrip(c: &mut Criterion) {
    let elements = falak::orbit::OrbitalElements::new(7e6, 0.1, 0.5, 1.0, 0.5, 0.8).unwrap();
    let mu = 3.986_004_418e14;

    c.bench_function("elements_to_state", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::elements_to_state(&elements, mu));
        });
    });

    let state = falak::kepler::elements_to_state(&elements, mu).unwrap();
    c.bench_function("state_to_elements", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::state_to_elements(&state, mu));
        });
    });
}

fn transfer_functions(c: &mut Criterion) {
    let mu = 3.986_004_418e14;
    let r_leo = 6.671e6;
    let r_geo = 42_164.0e3;

    c.bench_function("hohmann(LEO→GEO)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::transfer::hohmann(r_leo, r_geo, mu));
        });
    });

    c.bench_function("bi_elliptic", |b| {
        b.iter(|| {
            let _ =
                std::hint::black_box(falak::transfer::bi_elliptic(r_leo, r_geo, r_geo * 3.0, mu));
        });
    });

    c.bench_function("plane_change", |b| {
        b.iter(|| {
            let _ =
                std::hint::black_box(falak::transfer::plane_change(7700.0, 0.5_f64.to_radians()));
        });
    });

    c.bench_function("lambert(90°)", |b| {
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 7e6, 0.0];
        let period = falak::kepler::orbital_period(7e6, mu).unwrap();
        let tof = period / 4.0;
        b.iter(|| {
            let _ = std::hint::black_box(falak::transfer::lambert(r1, r2, tof, mu, true));
        });
    });
}

fn frame_transforms(c: &mut Criterion) {
    c.bench_function("perifocal_to_eci", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::frame::perifocal_to_eci(
                [7e6, 3e6, 0.0],
                1.2,
                0.8,
                0.5,
            ));
        });
    });

    c.bench_function("ecef_to_geodetic", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::frame::ecef_to_geodetic([
                4_000_000.0,
                3_000_000.0,
                4_500_000.0,
            ]));
        });
    });
}

fn ephemeris_functions(c: &mut Criterion) {
    c.bench_function("calendar_to_jd", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::ephemeris::calendar_to_jd(2024, 7, 15.75));
        });
    });

    c.bench_function("gmst", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::ephemeris::gmst(2_451_545.0));
        });
    });
}

fn propagation_functions(c: &mut Criterion) {
    let mu = 3.986_004_418e14;
    let elem = falak::orbit::OrbitalElements::new(7e6, 0.01, 0.5, 1.0, 0.5, 0.0).unwrap();

    c.bench_function("propagate::kepler(1_period)", |b| {
        let period = falak::kepler::orbital_period(7e6, mu).unwrap();
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::kepler(&elem, mu, period));
        });
    });

    c.bench_function("propagate::cowell(100s;dt=10)", |b| {
        let state = falak::kepler::elements_to_state(&elem, mu).unwrap();
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::cowell(&state, mu, 100.0, 10.0, None));
        });
    });
}

fn perturbation_functions(c: &mut Criterion) {
    let pos = [falak::perturbation::R_EARTH + 400e3, 0.0, 0.0];

    c.bench_function("j2_acceleration", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::perturbation::j2_acceleration(
                pos,
                3.986e14,
                falak::perturbation::J2_EARTH,
                falak::perturbation::R_EARTH,
            ));
        });
    });
}

fn maneuver_functions(c: &mut Criterion) {
    c.bench_function("propellant_mass_fraction", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::maneuver::propellant_mass_fraction(3000.0, 300.0));
        });
    });

    c.bench_function("escape_delta_v", |b| {
        b.iter(|| {
            let _ =
                std::hint::black_box(falak::maneuver::escape_delta_v(6.671e6, 3.986e14, 3000.0));
        });
    });
}

fn nbody_functions(c: &mut Criterion) {
    let r: f64 = 7e6;
    let mu: f64 = 3.986e14;
    let v = (mu / r).sqrt();
    let mut sys = falak::nbody::System::new(
        vec![
            falak::nbody::Body::new([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 5.972e24),
            falak::nbody::Body::new([r, 0.0, 0.0], [0.0, v, 0.0], 1.0),
        ],
        0.0,
    )
    .unwrap();

    c.bench_function("nbody_leapfrog_step(2)", |b| {
        b.iter(|| {
            falak::nbody::step_leapfrog(&mut sys, 10.0);
        });
    });

    c.bench_function("nbody_rk4_step(2)", |b| {
        b.iter(|| {
            falak::nbody::step_rk4(&mut sys, 10.0);
        });
    });
}

fn bridge_functions(c: &mut Criterion) {
    c.bench_function("stellar_mass_to_mu", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::bridge::stellar_mass_to_mu(1.989e30));
        });
    });

    c.bench_function("orbital_to_gravity_force", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::bridge::orbital_to_gravity_force(
                [6.371e6, 0.0, 0.0],
                5.972e24,
                1.0,
            ));
        });
    });
}

/// Paths reworked in 1.0.1: high-eccentricity / large-M Kepler solves,
/// Lambert beyond the mean-radius period, precession, nutation, rise/set,
/// Brouwer–Lyddane mean elements, Encke and Barnes-Hut.
fn hardened_paths(c: &mut Criterion) {
    const MU: f64 = 3.986_004_418e14;

    c.bench_function("solve_kepler_elliptic(e=0.999;M=0.03)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::solve_kepler_elliptic(
                std::hint::black_box(0.031_757_607_638_320_13),
                0.999,
            ));
        });
    });

    c.bench_function("solve_kepler_hyperbolic(e=2;M=100)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::kepler::solve_kepler_hyperbolic(
                std::hint::black_box(100.0),
                2.0,
            ));
        });
    });

    c.bench_function("lambert(300d;heliocentric)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::transfer::lambert(
                [1.0e11, 0.0, 0.0],
                [0.0, 1.5e11, 0.0],
                std::hint::black_box(300.0 * 86_400.0),
                falak::perturbation::MU_SUN,
                true,
            ));
        });
    });

    c.bench_function("precess_j2000_to_date", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::frame::precess_j2000_to_date(
                [0.5, 0.6, 0.62],
                std::hint::black_box(2_462_088.69),
            ));
        });
    });

    c.bench_function("nutation", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::frame::nutation(std::hint::black_box(2_446_895.5)));
        });
    });

    c.bench_function("rise_transit_set", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::ephemeris::rise_transit_set(
                std::hint::black_box(2_460_389.5),
                2.83,
                0.35,
                0.899,
                0.0,
                falak::ephemeris::STANDARD_REFRACTION,
            ));
        });
    });

    let osc = falak::orbit::OrbitalElements::new(8_000e3, 0.1, 0.87, 0.5, 0.52, 1.0).unwrap();
    c.bench_function("osculating_to_mean", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::osculating_to_mean(
                std::hint::black_box(&osc),
                MU,
                falak::perturbation::J2_EARTH,
                falak::perturbation::R_EARTH,
            ));
        });
    });

    let leo = falak::orbit::OrbitalElements::new(7_000e3, 0.01, 0.9, 1.0, 0.5, 0.0).unwrap();
    let j2 = |p: [f64; 3], _v: [f64; 3], _t: f64| {
        falak::perturbation::j2_acceleration(
            p,
            MU,
            falak::perturbation::J2_EARTH,
            falak::perturbation::R_EARTH,
        )
    };
    c.bench_function("propagate::encke(600s;dt=10;J2)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::encke(
                std::hint::black_box(&leo),
                MU,
                600.0,
                10.0,
                &j2,
            ));
        });
    });

    // 200-body uniform cluster (deterministic LCG positions)
    let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0e11 - 1.0e11
    };
    let bodies: Vec<falak::nbody::Body> = (0..200)
        .map(|_| falak::nbody::Body::new([next(), next(), next()], [0.0; 3], 1e24))
        .collect();
    let sys = falak::nbody::System::new(bodies, 1e6).unwrap();
    c.bench_function("barnes_hut(200;theta=0.5)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::nbody::compute_accelerations_barnes_hut(
                std::hint::black_box(&sys),
                0.5,
            ));
        });
    });
}

/// APIs added in 1.1.0.
fn new_in_1_1(c: &mut Criterion) {
    c.bench_function("nutation_iau1980(106_terms)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::frame::nutation_iau1980(std::hint::black_box(
                2_446_895.5,
            )));
        });
    });

    const MU: f64 = 3.986_004_418e14;
    let osc = falak::orbit::OrbitalElements::new(8_000e3, 0.1, 0.785, 0.5, 0.52, 1.0).unwrap();
    c.bench_function("osculating_to_mean_brouwer", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::osculating_to_mean_brouwer(
                std::hint::black_box(&osc),
                MU,
                falak::perturbation::J2_EARTH,
                falak::perturbation::R_EARTH,
            ));
        });
    });
    let mean = falak::propagate::osculating_to_mean_brouwer(
        &osc,
        MU,
        falak::perturbation::J2_EARTH,
        falak::perturbation::R_EARTH,
    )
    .unwrap();
    c.bench_function("mean_to_osculating", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::mean_to_osculating(
                std::hint::black_box(&mean),
                MU,
                falak::perturbation::J2_EARTH,
                falak::perturbation::R_EARTH,
            ));
        });
    });

    let leo = falak::orbit::OrbitalElements::new(7_000e3, 0.01, 0.9, 1.0, 0.5, 0.0).unwrap();
    let j2 = |p: [f64; 3], _v: [f64; 3], _t: f64| {
        falak::perturbation::j2_acceleration(
            p,
            MU,
            falak::perturbation::J2_EARTH,
            falak::perturbation::R_EARTH,
        )
    };
    c.bench_function("propagate::encke_rectified(1d;dt=60;J2;1e-3)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::propagate::encke_rectified(
                std::hint::black_box(&leo),
                MU,
                86_400.0,
                60.0,
                &j2,
                1e-3,
            ));
        });
    });

    c.bench_function("lambert_multi_rev(N=1;100deg)", |b| {
        let r2 = [
            9_000e3 * 100_f64.to_radians().cos(),
            9_000e3 * 100_f64.to_radians().sin(),
            0.0,
        ];
        b.iter(|| {
            let _ = std::hint::black_box(falak::transfer::lambert_multi_rev(
                [7_000e3, 0.0, 0.0],
                r2,
                std::hint::black_box(12_837.94),
                MU,
                true,
                1,
            ));
        });
    });

    c.bench_function("combined_maneuver_optimal(LEO->GEO;28.5deg)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::transfer::combined_maneuver_optimal(
                std::hint::black_box(6_671e3),
                42_164e3,
                28.5_f64.to_radians(),
                MU,
            ));
        });
    });

    c.bench_function("planetary_position(Mars)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::ephemeris::planetary_position(
                falak::ephemeris::Planet::Mars,
                std::hint::black_box(2_460_000.5),
            ));
        });
    });

    let sun_earth = || {
        falak::nbody::System::new(
            vec![
                falak::nbody::Body::new([0.0; 3], [0.0; 3], 1.989e30),
                falak::nbody::Body::new([1.496e11, 0.0, 0.0], [0.0, 29_780.0, 0.0], 5.972e24),
            ],
            0.0,
        )
        .unwrap()
    };
    let opts = falak::nbody::AdaptiveOptions::new(1e-3, 1e-12).with_extrapolation(true);
    let mut sys = sun_earth();
    c.bench_function("nbody_step_adaptive_with(2;extrapolated)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::nbody::step_adaptive_with(
                &mut sys,
                std::hint::black_box(3600.0),
                &opts,
            ));
        });
    });

    // Same 200-body cluster as `barnes_hut(200;theta=0.5)`
    let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0e11 - 1.0e11
    };
    let bodies: Vec<falak::nbody::Body> = (0..200)
        .map(|_| falak::nbody::Body::new([next(), next(), next()], [0.0; 3], 1e24))
        .collect();
    let cluster = falak::nbody::System::new(bodies, 1e6).unwrap();
    c.bench_function("barnes_hut_with(200;theta=0.5;Barnes)", |b| {
        b.iter(|| {
            let _ = std::hint::black_box(falak::nbody::compute_accelerations_barnes_hut_with(
                std::hint::black_box(&cluster),
                0.5,
                falak::nbody::OpeningCriterion::Barnes,
            ));
        });
    });
}

criterion_group!(
    benches,
    orbit_creation,
    kepler_elliptic,
    kepler_hyperbolic,
    anomaly_conversions,
    state_vector_roundtrip,
    transfer_functions,
    frame_transforms,
    ephemeris_functions,
    propagation_functions,
    perturbation_functions,
    maneuver_functions,
    nbody_functions,
    bridge_functions,
    hardened_paths,
    new_in_1_1,
);
criterion_main!(benches);
