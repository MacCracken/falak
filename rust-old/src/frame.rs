//! Reference frames — ECI, ECEF, perifocal, rotating frames, coordinate transforms.
//!
//! Provides transformations between common orbital mechanics reference frames.
//! All positions are in metres, angles in radians.

use tracing::instrument;

use crate::error::{FalakError, Result};

// ── Perifocal ↔ ECI ───────────────────────────────────────────────────────

/// Transform a position from perifocal (PQW) frame to ECI frame.
///
/// Uses the standard rotation matrix R = R₃(-Ω) R₁(-i) R₃(-ω).
///
/// # Arguments
///
/// * `pqw` — Position in perifocal frame `[P, Q, W]`
/// * `raan` — Right ascension of ascending node Ω (radians)
/// * `inclination` — Orbital inclination i (radians)
/// * `arg_periapsis` — Argument of periapsis ω (radians)
#[must_use]
#[inline]
pub fn perifocal_to_eci(
    pqw: [f64; 3],
    raan: f64,
    inclination: f64,
    arg_periapsis: f64,
) -> [f64; 3] {
    let (cos_o, sin_o) = (raan.cos(), raan.sin());
    let (cos_w, sin_w) = (arg_periapsis.cos(), arg_periapsis.sin());
    let (cos_i, sin_i) = (inclination.cos(), inclination.sin());

    let r11 = cos_o * cos_w - sin_o * sin_w * cos_i;
    let r12 = -(cos_o * sin_w + sin_o * cos_w * cos_i);
    let r13 = sin_o * sin_i;
    let r21 = sin_o * cos_w + cos_o * sin_w * cos_i;
    let r22 = -(sin_o * sin_w - cos_o * cos_w * cos_i);
    let r23 = -cos_o * sin_i;
    let r31 = sin_w * sin_i;
    let r32 = cos_w * sin_i;
    let r33 = cos_i;

    [
        r11 * pqw[0] + r12 * pqw[1] + r13 * pqw[2],
        r21 * pqw[0] + r22 * pqw[1] + r23 * pqw[2],
        r31 * pqw[0] + r32 * pqw[1] + r33 * pqw[2],
    ]
}

/// Transform a position from ECI to perifocal (PQW) frame.
///
/// Inverse of [`perifocal_to_eci`] — uses the transpose of the rotation matrix.
#[must_use]
#[inline]
pub fn eci_to_perifocal(
    eci: [f64; 3],
    raan: f64,
    inclination: f64,
    arg_periapsis: f64,
) -> [f64; 3] {
    let (cos_o, sin_o) = (raan.cos(), raan.sin());
    let (cos_w, sin_w) = (arg_periapsis.cos(), arg_periapsis.sin());
    let (cos_i, sin_i) = (inclination.cos(), inclination.sin());

    // Transpose of the perifocal→ECI matrix (Rᵀ = R⁻¹ for rotation)
    // Forward: [r11 r12 r13; r21 r22 r23; r31 r32 r33]
    // Transpose row 1 = forward col 1, etc.
    let t11 = cos_o * cos_w - sin_o * sin_w * cos_i;
    let t12 = sin_o * cos_w + cos_o * sin_w * cos_i;
    let t13 = sin_w * sin_i;
    let t21 = -(cos_o * sin_w + sin_o * cos_w * cos_i);
    let t22 = -(sin_o * sin_w - cos_o * cos_w * cos_i);
    let t23 = cos_w * sin_i;
    let t31 = sin_o * sin_i;
    let t32 = -cos_o * sin_i;
    let t33 = cos_i;

    [
        t11 * eci[0] + t12 * eci[1] + t13 * eci[2],
        t21 * eci[0] + t22 * eci[1] + t23 * eci[2],
        t31 * eci[0] + t32 * eci[1] + t33 * eci[2],
    ]
}

// ── ECI ↔ ECEF ────────────────────────────────────────────────────────────

/// Transform a position from ECI to ECEF (Earth-Centered Earth-Fixed).
///
/// Applies a rotation about the Z-axis by the Greenwich Mean Sidereal Time (GMST).
/// This is exact only when "ECI" is the mean equator and equinox **of date**
/// (and ignores polar motion and the equation of the equinoxes). For a J2000
/// (GCRF-like) vector apply [`precess_j2000_to_date`] first; skipping it
/// misplaces the point by about 0.35° (≈ 39 km at the surface) in 2025.
///
/// # Arguments
///
/// * `eci` — Position in ECI frame `[x, y, z]` (metres)
/// * `gmst` — Greenwich Mean Sidereal Time (radians)
#[must_use]
#[inline]
pub fn eci_to_ecef(eci: [f64; 3], gmst: f64) -> [f64; 3] {
    let (cos_g, sin_g) = (gmst.cos(), gmst.sin());
    [
        cos_g * eci[0] + sin_g * eci[1],
        -sin_g * eci[0] + cos_g * eci[1],
        eci[2],
    ]
}

/// Transform a position from ECEF to ECI.
///
/// Inverse of [`eci_to_ecef`] — rotates by −GMST about Z.
#[must_use]
#[inline]
pub fn ecef_to_eci(ecef: [f64; 3], gmst: f64) -> [f64; 3] {
    let (cos_g, sin_g) = (gmst.cos(), gmst.sin());
    [
        cos_g * ecef[0] - sin_g * ecef[1],
        sin_g * ecef[0] + cos_g * ecef[1],
        ecef[2],
    ]
}

// ── ECEF ↔ Geodetic ──────────────────────────────────────────────────────

/// WGS-84 semi-major axis (equatorial radius, metres).
pub const WGS84_A: f64 = 6_378_137.0;

/// WGS-84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// WGS-84 eccentricity squared.
pub const WGS84_E2: f64 = 2.0 * WGS84_F - WGS84_F * WGS84_F;

/// Geodetic coordinates (latitude, longitude, altitude).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct Geodetic {
    /// Latitude (radians, −π/2 to π/2).
    pub latitude: f64,
    /// Longitude (radians, −π to π).
    pub longitude: f64,
    /// Altitude above the WGS-84 ellipsoid (metres).
    pub altitude: f64,
}

/// Convert ECEF coordinates to geodetic (lat, lon, alt) using Bowring's method.
///
/// Uses iterative Bowring's method for WGS-84 ellipsoid.
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if position is at the origin, or
/// [`FalakError::NonFinite`] if a component is NaN or infinite.
#[must_use = "returns the computed geodetic coordinates"]
#[instrument(level = "trace")]
pub fn ecef_to_geodetic(ecef: [f64; 3]) -> Result<Geodetic> {
    crate::error::require_finite_vec3(ecef, "ecef_to_geodetic")?;
    let [x, y, z] = ecef;
    let p = (x * x + y * y).sqrt();

    if p < 1e-30 && z.abs() < 1e-30 {
        return Err(FalakError::InvalidParameter(
            "ECEF position is at the origin".into(),
        ));
    }

    let longitude = y.atan2(x);

    // Bowring's iterative method
    let b = WGS84_A * (1.0 - WGS84_F);
    let e2 = WGS84_E2;
    let ep2 = (WGS84_A * WGS84_A - b * b) / (b * b);

    // Initial estimate
    let theta = z.atan2(p * (1.0 - WGS84_F));
    let mut lat = (z + ep2 * b * theta.sin().powi(3)).atan2(p - e2 * WGS84_A * theta.cos().powi(3));

    // Iterate (typically converges in 2-3 iterations)
    for _ in 0..10 {
        let sin_lat = lat.sin();
        let n = WGS84_A / (1.0 - e2 * sin_lat * sin_lat).sqrt();
        let lat_new = (z + e2 * n * sin_lat).atan2(p);
        if (lat_new - lat).abs() < 1e-12 {
            lat = lat_new;
            break;
        }
        lat = lat_new;
    }

    let sin_lat = lat.sin();
    let n = WGS84_A / (1.0 - e2 * sin_lat * sin_lat).sqrt();
    let altitude = if lat.cos().abs() > 1e-10 {
        p / lat.cos() - n
    } else {
        z.abs() / sin_lat.abs() - n * (1.0 - e2)
    };

    Ok(Geodetic {
        latitude: lat,
        longitude,
        altitude,
    })
}

/// Convert geodetic coordinates to ECEF.
#[must_use]
#[inline]
pub fn geodetic_to_ecef(geodetic: &Geodetic) -> [f64; 3] {
    let sin_lat = geodetic.latitude.sin();
    let cos_lat = geodetic.latitude.cos();
    let sin_lon = geodetic.longitude.sin();
    let cos_lon = geodetic.longitude.cos();

    let n = WGS84_A / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();

    [
        (n + geodetic.altitude) * cos_lat * cos_lon,
        (n + geodetic.altitude) * cos_lat * sin_lon,
        (n * (1.0 - WGS84_E2) + geodetic.altitude) * sin_lat,
    ]
}

// ── Rotating (synodic) frame ──────────────────────────────────────────────

/// Transform from inertial to rotating (synodic) frame.
///
/// The rotating frame co-rotates with a reference body at angular rate ω.
/// Used for CR3BP (Circular Restricted Three-Body Problem) analysis.
///
/// # Arguments
///
/// * `inertial` — Position in inertial frame `[x, y, z]`
/// * `angle` — Rotation angle ωt (radians)
#[must_use]
#[inline]
pub fn inertial_to_rotating(inertial: [f64; 3], angle: f64) -> [f64; 3] {
    let (cos_a, sin_a) = (angle.cos(), angle.sin());
    [
        cos_a * inertial[0] + sin_a * inertial[1],
        -sin_a * inertial[0] + cos_a * inertial[1],
        inertial[2],
    ]
}

/// Transform from rotating (synodic) frame to inertial frame.
#[must_use]
#[inline]
pub fn rotating_to_inertial(rotating: [f64; 3], angle: f64) -> [f64; 3] {
    let (cos_a, sin_a) = (angle.cos(), angle.sin());
    [
        cos_a * rotating[0] - sin_a * rotating[1],
        sin_a * rotating[0] + cos_a * rotating[1],
        rotating[2],
    ]
}

// ── Precession ──────────────────────────────────────────────────────────

/// Compute IAU 2006 precession angles (ζ_A, θ_A, z_A) at a given Julian date.
///
/// These three angles define the precession rotation from the mean equator
/// and equinox of J2000.0 to the mean equator and equinox of date.
///
/// Returns `(zeta, theta, z)` in radians.
///
/// # Arguments
///
/// * `jd` — Julian date (TT)
///
/// # Reference
///
/// Capitaine, Wallace & Chapront (2003) P03 model, adopted by IAU 2006;
/// IERS Conventions (2010) eq. 5.40.
#[must_use]
pub fn precession_angles(jd: f64) -> (f64, f64, f64) {
    let t = (jd - 2_451_545.0) / 36525.0; // Julian centuries from J2000

    // P03 precession angles in arcseconds (Horner form)
    let zeta_as = 2.650_545
        + (2_306.083_227
            + (0.298_849_9 + (0.018_018_28 + (-0.000_005_971 + -0.000_000_317_3 * t) * t) * t) * t)
            * t;
    let theta_as = (2_004.191_903
        + (-0.429_493_4 + (-0.041_822_64 + (-0.000_007_089 + -0.000_000_127_4 * t) * t) * t) * t)
        * t;
    let z_as = -2.650_545
        + (2_306.077_181
            + (1.092_734_8 + (0.018_268_37 + (-0.000_028_596 + -0.000_000_290_4 * t) * t) * t) * t)
            * t;

    let as_to_rad = std::f64::consts::PI / (180.0 * 3600.0);
    (zeta_as * as_to_rad, theta_as * as_to_rad, z_as * as_to_rad)
}

/// Apply the precession rotation to transform a position from J2000.0
/// mean equator/equinox to the mean equator/equinox of date.
///
/// P = R₃(−z_A) · R₂(θ_A) · R₃(−ζ_A), with Rᵢ the IERS frame-rotation
/// matrices (IERS Conventions 2010, eq. 5.39).
///
/// # Arguments
///
/// * `position` — Vector in the J2000.0 mean equatorial frame (any length unit)
/// * `jd` — Julian date (TT) of the target equinox
#[must_use]
pub fn precess_j2000_to_date(position: [f64; 3], jd: f64) -> [f64; 3] {
    let (zeta, theta, z) = precession_angles(jd);

    // `rotate_z`/`rotate_y` rotate the vector (active), so the frame rotation
    // Rᵢ(α) is `rotate_*(v, −α)`.
    // R₃(−ζ)
    let p1 = rotate_z(position, zeta);
    // R₂(θ)
    let p2 = rotate_y(p1, -theta);
    // R₃(−z)
    rotate_z(p2, z)
}

/// Inverse: precess from mean equator/equinox of date back to J2000.0.
///
/// Pᵀ = R₃(ζ_A) · R₂(−θ_A) · R₃(z_A).
///
/// # Arguments
///
/// * `position` — Vector in the mean equatorial frame of date (any length unit)
/// * `jd` — Julian date (TT) of that equinox
#[must_use]
pub fn precess_date_to_j2000(position: [f64; 3], jd: f64) -> [f64; 3] {
    let (zeta, theta, z) = precession_angles(jd);

    // R₃(z)
    let p1 = rotate_z(position, -z);
    // R₂(−θ)
    let p2 = rotate_y(p1, theta);
    // R₃(ζ)
    rotate_z(p2, -zeta)
}

// ── Nutation ────────────────────────────────────────────────────────────

/// Compute nutation in longitude (Δψ) and nutation in obliquity (Δε) using
/// the 9 largest terms of the IAU 1980 nutation series.
///
/// Returns `(delta_psi, delta_epsilon)` in radians.
///
/// Accuracy: better than 0.2″ in Δψ and 0.1″ in Δε against the full 106-term
/// series over 1950–2050 (sufficient for most orbital mechanics applications).
///
/// # Arguments
///
/// * `jd` — Julian date (TT)
///
/// # Reference
///
/// Seidelmann (1982) / Wahr (1981) IAU 1980 theory, as tabulated in Meeus,
/// *Astronomical Algorithms* (2nd ed.), Table 22.A and SOFA/ERFA `nut80`.
#[must_use]
pub fn nutation(jd: f64) -> (f64, f64) {
    let t = (jd - 2_451_545.0) / 36525.0;
    let as_to_rad = std::f64::consts::PI / (180.0 * 3600.0);

    let [l, lp, f, d, omega] = iau1980_fundamental_arguments(t);

    // The 9 largest IAU 1980 terms, in units of 0.0001″:
    // [l, l', F, D, Ω, Δψ sin coeff, Δψ T-rate, Δε cos coeff, Δε T-rate]
    type NutationTerm = (f64, f64, f64, f64, f64, f64, f64, f64, f64);
    #[rustfmt::skip]
    const TERMS: [NutationTerm; 9] = [
        (0.0, 0.0, 0.0,  0.0, 1.0, -171_996.0, -174.2, 92_025.0,  8.9), // Ω
        (0.0, 0.0, 2.0, -2.0, 2.0,  -13_187.0,   -1.6,  5_736.0, -3.1), // 2F−2D+2Ω
        (0.0, 0.0, 2.0,  0.0, 2.0,   -2_274.0,   -0.2,    977.0, -0.5), // 2F+2Ω
        (0.0, 0.0, 0.0,  0.0, 2.0,    2_062.0,    0.2,   -895.0,  0.5), // 2Ω
        (0.0, 1.0, 0.0,  0.0, 0.0,    1_426.0,   -3.4,     54.0, -0.1), // l′
        (1.0, 0.0, 0.0,  0.0, 0.0,      712.0,    0.1,     -7.0,  0.0), // l
        (0.0, 1.0, 2.0, -2.0, 2.0,     -517.0,    1.2,    224.0, -0.6), // l′+2F−2D+2Ω
        (0.0, 0.0, 2.0,  0.0, 1.0,     -386.0,   -0.4,    200.0,  0.0), // 2F+Ω
        (1.0, 0.0, 2.0,  0.0, 2.0,     -301.0,    0.0,    129.0, -0.1), // l+2F+2Ω
    ];

    let mut dpsi = 0.0; // nutation in longitude (0.0001″)
    let mut deps = 0.0; // nutation in obliquity (0.0001″)

    for &(lm, lpm, fm, dm, om, sp, spt, ce, cet) in &TERMS {
        let arg = lm * l + lpm * lp + fm * f + dm * d + om * omega;
        dpsi += (sp + spt * t) * arg.sin();
        deps += (ce + cet * t) * arg.cos();
    }

    let unit = 1e-4 * as_to_rad;
    (dpsi * unit, deps * unit)
}

/// Fundamental (Delaunay) arguments of the IAU 1980 nutation theory,
/// `[l, l′, F, D, Ω]` in radians, at `t` Julian centuries (TT) from J2000.
/// Each is a cubic in arcseconds plus whole revolutions per century
/// (SOFA/ERFA `nut80`).
#[must_use]
fn iau1980_fundamental_arguments(t: f64) -> [f64; 5] {
    use std::f64::consts::TAU;
    let as_to_rad = std::f64::consts::PI / (180.0 * 3600.0);
    let fundamental = |c0: f64, c1: f64, c2: f64, c3: f64, revs: f64| -> f64 {
        (c0 + (c1 + (c2 + c3 * t) * t) * t) * as_to_rad + (revs * t).rem_euclid(1.0) * TAU
    };
    [
        // Mean anomaly of the Moon
        fundamental(485_866.733, 715_922.633, 31.310, 0.064, 1325.0),
        // Mean anomaly of the Sun
        fundamental(1_287_099.804, 1_292_581.224, -0.577, -0.012, 99.0),
        // Mean argument of latitude of the Moon
        fundamental(335_778.877, 295_263.137, -13.257, 0.011, 1342.0),
        // Mean elongation of the Moon from the Sun
        fundamental(1_072_261.307, 1_105_601.328, -6.891, 0.019, 1236.0),
        // Longitude of the ascending node of the Moon's mean orbit
        fundamental(450_160.280, -482_890.539, 7.455, 0.008, -5.0),
    ]
}

/// Nutation in longitude (Δψ) and obliquity (Δε) from the full 106-term
/// IAU 1980 nutation series.
///
/// Returns `(delta_psi, delta_epsilon)` in radians. This is the complete
/// IAU 1980 theory (Seidelmann 1982; Wahr 1981), matching SOFA/ERFA
/// `nut80`; use it when the ~0.2″ truncation error of [`nutation`] matters.
/// It costs about 106 sine/cosine pairs per call, versus 9 for [`nutation`].
/// Small terms are summed first to limit rounding.
///
/// # Arguments
///
/// * `jd` — Julian date (TT)
///
/// # Reference
///
/// Seidelmann (1982), *Celestial Mechanics* 27, 79; coefficient table as in
/// SOFA/ERFA `nut80.c`.
#[must_use]
pub fn nutation_iau1980(jd: f64) -> (f64, f64) {
    let t = (jd - 2_451_545.0) / 36525.0;
    let [l, lp, f, d, omega] = iau1980_fundamental_arguments(t);

    let mut dpsi = 0.0; // 0.0001″
    let mut deps = 0.0; // 0.0001″
    for &(lm, lpm, fm, dm, om, sp, spt, ce, cet) in IAU1980_NUTATION_TERMS.iter().rev() {
        let arg = lm * l + lpm * lp + fm * f + dm * d + om * omega;
        dpsi += (sp + spt * t) * arg.sin();
        deps += (ce + cet * t) * arg.cos();
    }

    let unit = 1e-4 * std::f64::consts::PI / (180.0 * 3600.0);
    (dpsi * unit, deps * unit)
}

/// One IAU 1980 nutation term: multipliers of `[l, l′, F, D, Ω]`, then the
/// Δψ sine coefficient and its rate per century, then the Δε cosine
/// coefficient and its rate (all in 0.0001″).
type Iau1980Term = (f64, f64, f64, f64, f64, f64, f64, f64, f64);

/// The 106 terms of the IAU 1980 nutation series, in SOFA/ERFA `nut80` order.
#[rustfmt::skip]
const IAU1980_NUTATION_TERMS: [Iau1980Term; 106] = [
        ( 0.0,  0.0,  0.0,  0.0,  1.0, -171996.0, -174.2, 92025.0, 8.9),
        ( 0.0,  0.0,  0.0,  0.0,  2.0, 2062.0, 0.2, -895.0, 0.5),
        (-2.0,  0.0,  2.0,  0.0,  1.0, 46.0, 0.0, -24.0, 0.0),
        ( 2.0,  0.0, -2.0,  0.0,  0.0, 11.0, 0.0, 0.0, 0.0),
        (-2.0,  0.0,  2.0,  0.0,  2.0, -3.0, 0.0, 1.0, 0.0),
        ( 1.0, -1.0,  0.0, -1.0,  0.0, -3.0, 0.0, 0.0, 0.0),
        ( 0.0, -2.0,  2.0, -2.0,  1.0, -2.0, 0.0, 1.0, 0.0),
        ( 2.0,  0.0, -2.0,  0.0,  1.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  2.0, -2.0,  2.0, -13187.0, -1.6, 5736.0, -3.1),
        ( 0.0,  1.0,  0.0,  0.0,  0.0, 1426.0, -3.4, 54.0, -0.1),
        ( 0.0,  1.0,  2.0, -2.0,  2.0, -517.0, 1.2, 224.0, -0.6),
        ( 0.0, -1.0,  2.0, -2.0,  2.0, 217.0, -0.5, -95.0, 0.3),
        ( 0.0,  0.0,  2.0, -2.0,  1.0, 129.0, 0.1, -70.0, 0.0),
        ( 2.0,  0.0,  0.0, -2.0,  0.0, 48.0, 0.0, 1.0, 0.0),
        ( 0.0,  0.0,  2.0, -2.0,  0.0, -22.0, 0.0, 0.0, 0.0),
        ( 0.0,  2.0,  0.0,  0.0,  0.0, 17.0, -0.1, 0.0, 0.0),
        ( 0.0,  1.0,  0.0,  0.0,  1.0, -15.0, 0.0, 9.0, 0.0),
        ( 0.0,  2.0,  2.0, -2.0,  2.0, -16.0, 0.1, 7.0, 0.0),
        ( 0.0, -1.0,  0.0,  0.0,  1.0, -12.0, 0.0, 6.0, 0.0),
        (-2.0,  0.0,  0.0,  2.0,  1.0, -6.0, 0.0, 3.0, 0.0),
        ( 0.0, -1.0,  2.0, -2.0,  1.0, -5.0, 0.0, 3.0, 0.0),
        ( 2.0,  0.0,  0.0, -2.0,  1.0, 4.0, 0.0, -2.0, 0.0),
        ( 0.0,  1.0,  2.0, -2.0,  1.0, 4.0, 0.0, -2.0, 0.0),
        ( 1.0,  0.0,  0.0, -1.0,  0.0, -4.0, 0.0, 0.0, 0.0),
        ( 2.0,  1.0,  0.0, -2.0,  0.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0, -2.0,  2.0,  1.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0, -2.0,  2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  0.0,  0.0,  2.0, 1.0, 0.0, 0.0, 0.0),
        (-1.0,  0.0,  0.0,  1.0,  1.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  2.0, -2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  2.0,  0.0,  2.0, -2274.0, -0.2, 977.0, -0.5),
        ( 1.0,  0.0,  0.0,  0.0,  0.0, 712.0, 0.1, -7.0, 0.0),
        ( 0.0,  0.0,  2.0,  0.0,  1.0, -386.0, -0.4, 200.0, 0.0),
        ( 1.0,  0.0,  2.0,  0.0,  2.0, -301.0, 0.0, 129.0, -0.1),
        ( 1.0,  0.0,  0.0, -2.0,  0.0, -158.0, 0.0, -1.0, 0.0),
        (-1.0,  0.0,  2.0,  0.0,  2.0, 123.0, 0.0, -53.0, 0.0),
        ( 0.0,  0.0,  0.0,  2.0,  0.0, 63.0, 0.0, -2.0, 0.0),
        ( 1.0,  0.0,  0.0,  0.0,  1.0, 63.0, 0.1, -33.0, 0.0),
        (-1.0,  0.0,  0.0,  0.0,  1.0, -58.0, -0.1, 32.0, 0.0),
        (-1.0,  0.0,  2.0,  2.0,  2.0, -59.0, 0.0, 26.0, 0.0),
        ( 1.0,  0.0,  2.0,  0.0,  1.0, -51.0, 0.0, 27.0, 0.0),
        ( 0.0,  0.0,  2.0,  2.0,  2.0, -38.0, 0.0, 16.0, 0.0),
        ( 2.0,  0.0,  0.0,  0.0,  0.0, 29.0, 0.0, -1.0, 0.0),
        ( 1.0,  0.0,  2.0, -2.0,  2.0, 29.0, 0.0, -12.0, 0.0),
        ( 2.0,  0.0,  2.0,  0.0,  2.0, -31.0, 0.0, 13.0, 0.0),
        ( 0.0,  0.0,  2.0,  0.0,  0.0, 26.0, 0.0, -1.0, 0.0),
        (-1.0,  0.0,  2.0,  0.0,  1.0, 21.0, 0.0, -10.0, 0.0),
        (-1.0,  0.0,  0.0,  2.0,  1.0, 16.0, 0.0, -8.0, 0.0),
        ( 1.0,  0.0,  0.0, -2.0,  1.0, -13.0, 0.0, 7.0, 0.0),
        (-1.0,  0.0,  2.0,  2.0,  1.0, -10.0, 0.0, 5.0, 0.0),
        ( 1.0,  1.0,  0.0, -2.0,  0.0, -7.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  2.0,  0.0,  2.0, 7.0, 0.0, -3.0, 0.0),
        ( 0.0, -1.0,  2.0,  0.0,  2.0, -7.0, 0.0, 3.0, 0.0),
        ( 1.0,  0.0,  2.0,  2.0,  2.0, -8.0, 0.0, 3.0, 0.0),
        ( 1.0,  0.0,  0.0,  2.0,  0.0, 6.0, 0.0, 0.0, 0.0),
        ( 2.0,  0.0,  2.0, -2.0,  2.0, 6.0, 0.0, -3.0, 0.0),
        ( 0.0,  0.0,  0.0,  2.0,  1.0, -6.0, 0.0, 3.0, 0.0),
        ( 0.0,  0.0,  2.0,  2.0,  1.0, -7.0, 0.0, 3.0, 0.0),
        ( 1.0,  0.0,  2.0, -2.0,  1.0, 6.0, 0.0, -3.0, 0.0),
        ( 0.0,  0.0,  0.0, -2.0,  1.0, -5.0, 0.0, 3.0, 0.0),
        ( 1.0, -1.0,  0.0,  0.0,  0.0, 5.0, 0.0, 0.0, 0.0),
        ( 2.0,  0.0,  2.0,  0.0,  1.0, -5.0, 0.0, 3.0, 0.0),
        ( 0.0,  1.0,  0.0, -2.0,  0.0, -4.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0, -2.0,  0.0,  0.0, 4.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  0.0,  1.0,  0.0, -4.0, 0.0, 0.0, 0.0),
        ( 1.0,  1.0,  0.0,  0.0,  0.0, -3.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0,  2.0,  0.0,  0.0, 3.0, 0.0, 0.0, 0.0),
        ( 1.0, -1.0,  2.0,  0.0,  2.0, -3.0, 0.0, 1.0, 0.0),
        (-1.0, -1.0,  2.0,  2.0,  2.0, -3.0, 0.0, 1.0, 0.0),
        (-2.0,  0.0,  0.0,  0.0,  1.0, -2.0, 0.0, 1.0, 0.0),
        ( 3.0,  0.0,  2.0,  0.0,  2.0, -3.0, 0.0, 1.0, 0.0),
        ( 0.0, -1.0,  2.0,  2.0,  2.0, -3.0, 0.0, 1.0, 0.0),
        ( 1.0,  1.0,  2.0,  0.0,  2.0, 2.0, 0.0, -1.0, 0.0),
        (-1.0,  0.0,  2.0, -2.0,  1.0, -2.0, 0.0, 1.0, 0.0),
        ( 2.0,  0.0,  0.0,  0.0,  1.0, 2.0, 0.0, -1.0, 0.0),
        ( 1.0,  0.0,  0.0,  0.0,  2.0, -2.0, 0.0, 1.0, 0.0),
        ( 3.0,  0.0,  0.0,  0.0,  0.0, 2.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  2.0,  1.0,  2.0, 2.0, 0.0, -1.0, 0.0),
        (-1.0,  0.0,  0.0,  0.0,  2.0, 1.0, 0.0, -1.0, 0.0),
        ( 1.0,  0.0,  0.0, -4.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        (-2.0,  0.0,  2.0,  2.0,  2.0, 1.0, 0.0, -1.0, 0.0),
        (-1.0,  0.0,  2.0,  4.0,  2.0, -2.0, 0.0, 1.0, 0.0),
        ( 2.0,  0.0,  0.0, -4.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 1.0,  1.0,  2.0, -2.0,  2.0, 1.0, 0.0, -1.0, 0.0),
        ( 1.0,  0.0,  2.0,  2.0,  1.0, -1.0, 0.0, 1.0, 0.0),
        (-2.0,  0.0,  2.0,  4.0,  2.0, -1.0, 0.0, 1.0, 0.0),
        (-1.0,  0.0,  4.0,  0.0,  2.0, 1.0, 0.0, 0.0, 0.0),
        ( 1.0, -1.0,  0.0, -2.0,  0.0, 1.0, 0.0, 0.0, 0.0),
        ( 2.0,  0.0,  2.0, -2.0,  1.0, 1.0, 0.0, -1.0, 0.0),
        ( 2.0,  0.0,  2.0,  2.0,  2.0, -1.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0,  0.0,  2.0,  1.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  4.0, -2.0,  2.0, 1.0, 0.0, 0.0, 0.0),
        ( 3.0,  0.0,  2.0, -2.0,  2.0, 1.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0,  2.0, -2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  2.0,  0.0,  1.0, 1.0, 0.0, 0.0, 0.0),
        (-1.0, -1.0,  0.0,  2.0,  1.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0, -2.0,  0.0,  1.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  2.0, -1.0,  2.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  0.0,  2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0, -2.0, -2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0, -1.0,  2.0,  0.0,  1.0, -1.0, 0.0, 0.0, 0.0),
        ( 1.0,  1.0,  0.0, -2.0,  1.0, -1.0, 0.0, 0.0, 0.0),
        ( 1.0,  0.0, -2.0,  2.0,  0.0, -1.0, 0.0, 0.0, 0.0),
        ( 2.0,  0.0,  0.0,  2.0,  0.0, 1.0, 0.0, 0.0, 0.0),
        ( 0.0,  0.0,  2.0,  4.0,  2.0, -1.0, 0.0, 0.0, 0.0),
        ( 0.0,  1.0,  0.0,  1.0,  0.0, 1.0, 0.0, 0.0, 0.0),
];

/// Mean obliquity of the ecliptic (radians) at a given Julian date.
///
/// IAU 2006 formula (Hilton et al. 2006).
#[must_use]
pub fn mean_obliquity(jd: f64) -> f64 {
    let t = (jd - 2_451_545.0) / 36525.0;
    let t2 = t * t;
    let t3 = t2 * t;

    // In arcseconds
    let eps_as = 84_381.406 - 46.836_769 * t - 0.000_183_1 * t2 + 0.002_003_4 * t3;
    eps_as * std::f64::consts::PI / (180.0 * 3600.0)
}

/// True obliquity of the ecliptic = mean obliquity + Δε.
#[must_use]
#[inline]
pub fn true_obliquity(jd: f64) -> f64 {
    let (_, deps) = nutation(jd);
    mean_obliquity(jd) + deps
}

/// Equation of the equinoxes: Δψ · cos(ε).
///
/// This is the difference between apparent and mean sidereal time (radians).
#[must_use]
#[inline]
pub fn equation_of_equinoxes(jd: f64) -> f64 {
    let (dpsi, _) = nutation(jd);
    dpsi * mean_obliquity(jd).cos()
}

// ── Rotation helpers ────────────────────────────────────────────────────

/// Rotate a 3D vector counter-clockwise about the Z-axis by angle α (active
/// rotation; equals the IERS frame rotation R₃(−α)).
#[must_use]
#[inline]
fn rotate_z(v: [f64; 3], alpha: f64) -> [f64; 3] {
    let (s, c) = alpha.sin_cos();
    [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
}

/// Rotate a 3D vector counter-clockwise about the Y-axis by angle α (active
/// rotation; equals the IERS frame rotation R₂(−α)).
#[must_use]
#[inline]
fn rotate_y(v: [f64; 3], alpha: f64) -> [f64; 3] {
    let (s, c) = alpha.sin_cos();
    [c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, TAU};

    // ── Perifocal ↔ ECI ──────────────────────────────────────────────

    #[test]
    fn perifocal_eci_identity() {
        // Zero angles → perifocal = ECI
        let pqw = [7e6, 0.0, 0.0];
        let eci = perifocal_to_eci(pqw, 0.0, 0.0, 0.0);
        assert!((eci[0] - 7e6).abs() < 1e-6);
        assert!(eci[1].abs() < 1e-6);
        assert!(eci[2].abs() < 1e-6);
    }

    #[test]
    fn perifocal_eci_roundtrip() {
        let pqw = [7e6, 3e6, 0.0];
        let raan = 1.2;
        let inc = 0.8;
        let aop = 0.5;
        let eci = perifocal_to_eci(pqw, raan, inc, aop);
        let pqw2 = eci_to_perifocal(eci, raan, inc, aop);
        assert!(
            (pqw[0] - pqw2[0]).abs() < 1e-4,
            "P: {} vs {}",
            pqw[0],
            pqw2[0]
        );
        assert!(
            (pqw[1] - pqw2[1]).abs() < 1e-4,
            "Q: {} vs {}",
            pqw[1],
            pqw2[1]
        );
    }

    #[test]
    fn perifocal_eci_roundtrip_nonzero_w() {
        // Round-trip with nonzero W component (out-of-plane position)
        let pqw = [5e6, 3e6, 1e6]; // nonzero W
        let raan = 1.2;
        let inc = 0.8;
        let aop = 0.5;
        let eci = perifocal_to_eci(pqw, raan, inc, aop);
        let pqw2 = eci_to_perifocal(eci, raan, inc, aop);
        for k in 0..3 {
            assert!(
                (pqw[k] - pqw2[k]).abs() < 1e-4,
                "pqw[{k}]: {:.1} vs {:.1}",
                pqw[k],
                pqw2[k]
            );
        }
    }

    #[test]
    fn perifocal_eci_preserves_magnitude() {
        // Rotation should preserve vector magnitude
        let pqw: [f64; 3] = [5e6, 3e6, 2e6];
        let mag_before = (pqw[0] * pqw[0] + pqw[1] * pqw[1] + pqw[2] * pqw[2]).sqrt();
        let eci = perifocal_to_eci(pqw, 2.1, 1.3, 0.7);
        let mag_after = (eci[0] * eci[0] + eci[1] * eci[1] + eci[2] * eci[2]).sqrt();
        assert!(
            (mag_before - mag_after).abs() < 1e-4,
            "magnitude not preserved: {mag_before} vs {mag_after}"
        );
    }

    #[test]
    fn perifocal_eci_polar() {
        // i = π/2, Ω = 0, ω = 0 → perifocal x maps to ECI x, y maps to ECI z
        let pqw = [7e6, 0.0, 0.0];
        let eci = perifocal_to_eci(pqw, 0.0, FRAC_PI_2, 0.0);
        assert!((eci[0] - 7e6).abs() < 1e-4);
        assert!(eci[1].abs() < 1e-4);
        assert!(eci[2].abs() < 1e-4);

        let pqw2 = [0.0, 7e6, 0.0];
        let eci2 = perifocal_to_eci(pqw2, 0.0, FRAC_PI_2, 0.0);
        assert!(eci2[0].abs() < 1e-4);
        assert!(eci2[1].abs() < 1e-4);
        assert!((eci2[2] - 7e6).abs() < 1e-4, "polar Q→Z: {}", eci2[2]);
    }

    #[test]
    fn eci_to_perifocal_out_of_plane() {
        // For a polar orbit (i=π/2, Ω=0, ω=0), an ECI z-component should
        // map to the Q axis (perifocal y), not be dropped.
        let eci = [0.0, 0.0, 7e6]; // pure z in ECI
        let pqw = eci_to_perifocal(eci, 0.0, FRAC_PI_2, 0.0);
        // For i=π/2: W = cos(i)*z = 0, Q = cos(ω)*sin(i)*z = z
        // Actually the mapping is: the perifocal Q-axis maps to ECI z for polar orbit
        // So ECI z should map back to PQW Q
        assert!(
            (pqw[1] - 7e6).abs() < 1e-4,
            "out-of-plane should map to Q: {:?}",
            pqw
        );
    }

    // ── ECI ↔ ECEF ───────────────────────────────────────────────────

    #[test]
    fn eci_ecef_zero_gmst() {
        let eci = [7e6, 0.0, 0.0];
        let ecef = eci_to_ecef(eci, 0.0);
        assert!((ecef[0] - 7e6).abs() < 1e-6);
        assert!(ecef[1].abs() < 1e-6);
    }

    #[test]
    fn eci_ecef_roundtrip() {
        let eci = [7e6, 3e6, 1e6];
        let gmst = 1.5;
        let ecef = eci_to_ecef(eci, gmst);
        let eci2 = ecef_to_eci(ecef, gmst);
        for j in 0..3 {
            assert!(
                (eci[j] - eci2[j]).abs() < 1e-4,
                "axis {j}: {} vs {}",
                eci[j],
                eci2[j]
            );
        }
    }

    #[test]
    fn eci_ecef_quarter_turn() {
        // GMST = π/2 → ECI x-axis maps to ECEF y-axis
        let eci = [7e6, 0.0, 0.0];
        let ecef = eci_to_ecef(eci, FRAC_PI_2);
        assert!(ecef[0].abs() < 1e-4);
        assert!((ecef[1] - (-7e6)).abs() < 1e-4);
    }

    // ── ECEF ↔ Geodetic ──────────────────────────────────────────────

    #[test]
    fn geodetic_roundtrip_equator() {
        let geo = Geodetic {
            latitude: 0.0,
            longitude: 0.0,
            altitude: 0.0,
        };
        let ecef = geodetic_to_ecef(&geo);
        assert!((ecef[0] - WGS84_A).abs() < 1.0, "equator x: {}", ecef[0]);
        assert!(ecef[1].abs() < 1e-6);
        assert!(ecef[2].abs() < 1e-6);

        let geo2 = ecef_to_geodetic(ecef).unwrap();
        assert!((geo2.latitude - geo.latitude).abs() < 1e-10);
        assert!((geo2.longitude - geo.longitude).abs() < 1e-10);
        assert!(geo2.altitude.abs() < 1.0, "alt: {}", geo2.altitude);
    }

    #[test]
    fn geodetic_roundtrip_pole() {
        let geo = Geodetic {
            latitude: FRAC_PI_2,
            longitude: 0.0,
            altitude: 0.0,
        };
        let ecef = geodetic_to_ecef(&geo);
        let geo2 = ecef_to_geodetic(ecef).unwrap();
        assert!(
            (geo2.latitude - FRAC_PI_2).abs() < 1e-10,
            "pole lat: {}",
            geo2.latitude
        );
        assert!(geo2.altitude.abs() < 1.0, "pole alt: {}", geo2.altitude);
    }

    #[test]
    fn geodetic_roundtrip_arbitrary() {
        let geo = Geodetic {
            latitude: 0.7, // ~40° N
            longitude: -1.3,
            altitude: 35786.0e3, // GEO altitude
        };
        let ecef = geodetic_to_ecef(&geo);
        let geo2 = ecef_to_geodetic(ecef).unwrap();
        assert!(
            (geo2.latitude - geo.latitude).abs() < 1e-8,
            "lat: {} vs {}",
            geo.latitude,
            geo2.latitude
        );
        assert!(
            (geo2.longitude - geo.longitude).abs() < 1e-8,
            "lon: {} vs {}",
            geo.longitude,
            geo2.longitude
        );
        assert!(
            (geo2.altitude - geo.altitude).abs() < 1.0,
            "alt: {} vs {}",
            geo.altitude,
            geo2.altitude
        );
    }

    #[test]
    fn geodetic_origin_error() {
        assert!(ecef_to_geodetic([0.0, 0.0, 0.0]).is_err());
    }

    // ── Rotating frame ───────────────────────────────────────────────

    #[test]
    fn rotating_roundtrip() {
        let inertial = [5.0, 3.0, 1.0];
        let angle = 1.2;
        let rot = inertial_to_rotating(inertial, angle);
        let back = rotating_to_inertial(rot, angle);
        for j in 0..3 {
            assert!(
                (inertial[j] - back[j]).abs() < 1e-12,
                "axis {j}: {} vs {}",
                inertial[j],
                back[j]
            );
        }
    }

    #[test]
    fn rotating_full_revolution() {
        let pos = [7e6, 0.0, 0.0];
        let rot = inertial_to_rotating(pos, TAU);
        assert!((rot[0] - 7e6).abs() < 1e-4);
        assert!(rot[1].abs() < 1e-4);
    }

    #[test]
    fn rotating_quarter_turn() {
        let pos = [1.0, 0.0, 0.0];
        let rot = inertial_to_rotating(pos, FRAC_PI_2);
        assert!(rot[0].abs() < 1e-15);
        assert!((rot[1] - (-1.0)).abs() < 1e-15);
    }

    // ── Precession ──────────────────────────────────────────────────────

    const J2000: f64 = 2_451_545.0;

    #[test]
    fn precession_at_j2000_is_zero() {
        let (zeta, theta, z) = precession_angles(J2000);
        // At J2000, T=0, so angles should be near zero (small constant terms)
        assert!(zeta.abs() < 1e-4, "zeta at J2000: {zeta}");
        assert!(theta.abs() < 1e-6, "theta at J2000: {theta}");
        assert!(z.abs() < 1e-4, "z at J2000: {z}");
    }

    #[test]
    fn precession_grows_with_time() {
        let (_, theta1, _) = precession_angles(J2000 + 365.25 * 50.0); // 50 years
        let (_, theta2, _) = precession_angles(J2000 + 365.25 * 100.0); // 100 years
        assert!(
            theta2.abs() > theta1.abs(),
            "precession should grow with time"
        );
    }

    #[test]
    fn precession_roundtrip() {
        let pos = [1e7, 2e6, 3e6];
        let jd = J2000 + 365.25 * 50.0; // 50 years from J2000
        let precessed = precess_j2000_to_date(pos, jd);
        let back = precess_date_to_j2000(precessed, jd);
        for i in 0..3 {
            assert!(
                (back[i] - pos[i]).abs() < 1e-2,
                "roundtrip [{i}]: {} vs {}",
                back[i],
                pos[i]
            );
        }
    }

    #[test]
    fn precession_magnitude_50_years() {
        // In 50 years, θ ≈ 50 × 20.04"/yr ≈ 1002" ≈ 0.278°
        // Total precession (ζ+z) ≈ 50 × 46.1"/yr ≈ 0.64°
        let (zeta, theta, z) = precession_angles(J2000 + 365.25 * 50.0);
        let theta_deg = theta.to_degrees().abs();
        assert!(
            theta_deg > 0.2 && theta_deg < 0.4,
            "50-year θ = {theta_deg}°, expected ~0.28°"
        );
        // ζ and z should each be ~0.32°
        let zeta_deg = zeta.to_degrees().abs();
        let z_deg = z.to_degrees().abs();
        assert!(zeta_deg > 0.2 && zeta_deg < 0.5, "50-year ζ = {zeta_deg}°");
        assert!(z_deg > 0.2 && z_deg < 0.5, "50-year z = {z_deg}°");
    }

    /// Regression: 1.0.0 applied the inverse rotation (date → J2000) in
    /// `precess_j2000_to_date`. Meeus, *Astronomical Algorithms* Example 21.b:
    /// θ Persei at J2000.0 (after proper motion) precessed to JD 2462088.69.
    #[test]
    fn precession_meeus_21b_direction() {
        let ra0 = (2.0 + 44.0 / 60.0 + 12.975 / 3600.0) * 15.0_f64;
        let dec0 = 49.0 + 13.0 / 60.0 + 39.90 / 3600.0_f64;
        let (ra0, dec0) = (ra0.to_radians(), dec0.to_radians());
        let v = [dec0.cos() * ra0.cos(), dec0.cos() * ra0.sin(), dec0.sin()];
        let jd = 2_462_088.69;
        let p = precess_j2000_to_date(v, jd);
        let ra = p[1].atan2(p[0]).to_degrees();
        let dec = p[2].asin().to_degrees();

        // Meeus: α = 2h46m11.331s, δ = +49°20′54.54″ (Lieske 1977 angles;
        // P03 differs by < 0.1″ here).
        let ra_expected = (2.0 + 46.0 / 60.0 + 11.331 / 3600.0) * 15.0;
        let dec_expected = 49.0 + 20.0 / 60.0 + 54.54 / 3600.0_f64;
        let ra_err_as = (ra - ra_expected) * 3600.0 * dec_expected.to_radians().cos();
        let dec_err_as = (dec - dec_expected) * 3600.0;
        assert!(ra_err_as.abs() < 0.3, "RA error {ra_err_as}″");
        assert!(dec_err_as.abs() < 0.3, "Dec error {dec_err_as}″");

        // The inverse must undo it.
        let back = precess_date_to_j2000(p, jd);
        for i in 0..3 {
            assert!((back[i] - v[i]).abs() < 1e-14);
        }
    }

    // ── Nutation ────────────────────────────────────────────────────────

    /// Regression: 1.0.0 paired three nutation arguments with other terms'
    /// amplitudes. Meeus Example 22.a (JD 2446895.5): Δψ = −3.788″,
    /// Δε = +9.443″.
    #[test]
    fn nutation_meeus_22a() {
        let (dpsi, deps) = nutation(2_446_895.5);
        let dpsi_as = dpsi.to_degrees() * 3600.0;
        let deps_as = deps.to_degrees() * 3600.0;
        assert!((dpsi_as - -3.788).abs() < 0.05, "Δψ = {dpsi_as}″");
        assert!((deps_as - 9.443).abs() < 0.05, "Δε = {deps_as}″");
    }

    /// 1.1.0: the full 106-term series against the SOFA/ERFA unit test
    /// `t_nut80` (eraNut80 at JD 2400000.5 + 53736.0, tolerance 1e-13 rad).
    #[test]
    fn nutation_iau1980_matches_erfa() {
        let (dpsi, deps) = nutation_iau1980(2_400_000.5 + 53_736.0);
        assert!(
            (dpsi - -0.964_365_835_322_656_4e-5).abs() < 1e-13,
            "Δψ = {dpsi:e}"
        );
        assert!(
            (deps - 0.406_005_100_687_971_3e-4).abs() < 1e-13,
            "Δε = {deps:e}"
        );
    }

    /// Meeus Example 22.a with the full series: Δψ = −3.788″, Δε = +9.443″.
    #[test]
    fn nutation_iau1980_meeus_22a() {
        let (dpsi, deps) = nutation_iau1980(2_446_895.5);
        let dpsi_as = dpsi.to_degrees() * 3600.0;
        let deps_as = deps.to_degrees() * 3600.0;
        assert!((dpsi_as - -3.788).abs() < 0.002, "Δψ = {dpsi_as}″");
        assert!((deps_as - 9.443).abs() < 0.002, "Δε = {deps_as}″");
    }

    /// The 9-term `nutation` stays within its documented 0.2″ (Δψ) and 0.1″
    /// (Δε) of the full series over 1950–2050.
    #[test]
    fn nutation_truncation_error_within_documented_bound() {
        let to_as = |x: f64| x.to_degrees() * 3600.0;
        let (mut max_psi, mut max_eps) = (0.0_f64, 0.0_f64);
        let mut jd = J2000 - 50.0 * 365.25;
        while jd < J2000 + 50.0 * 365.25 {
            let (p9, e9) = nutation(jd);
            let (pf, ef) = nutation_iau1980(jd);
            max_psi = max_psi.max(to_as(p9 - pf).abs());
            max_eps = max_eps.max(to_as(e9 - ef).abs());
            jd += 3.7;
        }
        assert!(
            max_psi < 0.2 && max_eps < 0.1,
            "max error Δψ {max_psi}″, Δε {max_eps}″"
        );
    }

    #[test]
    fn nutation_magnitude() {
        // Nutation in longitude is typically ±17" max, ±9" in obliquity
        let (dpsi, deps) = nutation(J2000);
        let dpsi_as = dpsi.to_degrees() * 3600.0;
        let deps_as = deps.to_degrees() * 3600.0;
        assert!(
            dpsi_as.abs() < 20.0,
            "nutation in longitude = {dpsi_as:.1}\", expected < 20\""
        );
        assert!(
            deps_as.abs() < 12.0,
            "nutation in obliquity = {deps_as:.1}\", expected < 12\""
        );
    }

    #[test]
    fn nutation_varies() {
        // Nutation should differ at different times (18.6 year period)
        let (dpsi1, _) = nutation(J2000);
        let (dpsi2, _) = nutation(J2000 + 365.25 * 9.3); // ~half nutation period
        assert!(
            (dpsi1 - dpsi2).abs() > 1e-6,
            "nutation should vary over time"
        );
    }

    #[test]
    fn mean_obliquity_j2000() {
        // Mean obliquity at J2000 ≈ 23.439°
        let eps = mean_obliquity(J2000);
        let deg = eps.to_degrees();
        assert!(
            (deg - 23.439).abs() < 0.01,
            "mean obliquity = {deg}°, expected ~23.439°"
        );
    }

    #[test]
    fn true_obliquity_differs_from_mean() {
        let eps_mean = mean_obliquity(J2000);
        let eps_true = true_obliquity(J2000);
        // Difference should be the nutation in obliquity (< 10")
        let diff_as = (eps_true - eps_mean).to_degrees() * 3600.0;
        assert!(
            diff_as.abs() < 12.0,
            "true-mean obliquity diff = {diff_as:.1}\", expected < 12\""
        );
    }

    #[test]
    fn equation_of_equinoxes_magnitude() {
        let eqeq = equation_of_equinoxes(J2000);
        let sec = eqeq.to_degrees() * 3600.0;
        // EqEq ≈ Δψ cos(ε) ≈ ±17" × cos(23.4°) ≈ ±15.6"
        assert!(
            sec.abs() < 20.0,
            "equation of equinoxes = {sec:.1}\", expected < 20\""
        );
    }

    #[test]
    fn geodetic_rejects_non_finite() {
        assert!(matches!(
            ecef_to_geodetic([f64::NAN, 0.0, 0.0]),
            Err(FalakError::NonFinite { .. })
        ));
    }
}
