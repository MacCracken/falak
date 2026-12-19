//! Kepler's laws — period, velocity, anomaly conversions (mean, eccentric, true).
//!
//! Covers elliptical (e < 1), parabolic (e = 1), and hyperbolic (e > 1) orbits.
//! Angles are in radians, distances in metres, times in seconds and μ in
//! m³/s² unless stated otherwise (any consistent unit system works).

use std::f64::consts::{PI, TAU};

use tracing::instrument;

use crate::error::{FalakError, Result, require_finite, require_finite_vec3};

/// Gravitational constant G (m³ kg⁻¹ s⁻²).
pub const G: f64 = 6.674_30e-11;

/// Maximum iterations for the Kepler's equation solvers.
const MAX_ITERATIONS: u32 = 100;

/// Eccentricities within this distance of 1 are treated as parabolic when
/// recovering elements from a state vector.
const PARABOLIC_TOLERANCE: f64 = 1e-10;

/// Reject NaN/±∞ (as [`FalakError::NonFinite`]) and non-positive values (as
/// [`FalakError::InvalidParameter`]).
#[inline]
fn require_positive(value: f64, what: &'static str) -> Result<()> {
    require_finite(value, what)?;
    if value > 0.0 {
        Ok(())
    } else {
        Err(FalakError::InvalidParameter(
            format!("{what} must be positive, got {value}").into(),
        ))
    }
}

// ── Orbital period and mean motion ────────────────────────────────────────

/// Orbital period for an elliptical orbit (seconds).
///
/// T = 2π √(a³ / μ), with `semi_major_axis` a (m) and `mu` μ (m³/s²).
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if `semi_major_axis` or `mu` is
/// not positive, or [`FalakError::NonFinite`] if either is NaN or infinite.
#[must_use = "returns the computed period"]
#[inline]
pub fn orbital_period(semi_major_axis: f64, mu: f64) -> Result<f64> {
    require_positive(semi_major_axis, "semi-major axis")?;
    require_positive(mu, "gravitational parameter")?;
    let a = semi_major_axis;
    Ok(std::f64::consts::TAU * (a * a * a / mu).sqrt())
}

/// Mean motion for an elliptical orbit (rad/s).
///
/// n = √(μ / a³), with `semi_major_axis` a (m) and `mu` μ (m³/s²).
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if `semi_major_axis` or `mu` is
/// not positive, or [`FalakError::NonFinite`] if either is NaN or infinite.
#[must_use = "returns the computed mean motion"]
#[inline]
pub fn mean_motion(semi_major_axis: f64, mu: f64) -> Result<f64> {
    require_positive(semi_major_axis, "semi-major axis")?;
    require_positive(mu, "gravitational parameter")?;
    let a = semi_major_axis;
    Ok((mu / (a * a * a)).sqrt())
}

// ── Vis-viva ──────────────────────────────────────────────────────────────

/// Orbital velocity at a given radius via the vis-viva equation (m/s).
///
/// v = √(μ (2/r − 1/a)), with `radius` r (m), `semi_major_axis` a (m) and
/// `mu` μ (m³/s²).
///
/// For hyperbolic orbits, `semi_major_axis` should be negative (convention).
/// A parabola (a = ∞) cannot be expressed here; its speed is v = √(2μ/r).
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if `radius` or `mu` is not
/// positive, `semi_major_axis` is zero, or the radius is unreachable on the
/// orbit (r > 2a for an ellipse, giving a negative v²).
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite.
#[must_use = "returns the computed velocity"]
#[inline]
pub fn vis_viva(radius: f64, semi_major_axis: f64, mu: f64) -> Result<f64> {
    require_positive(radius, "radius")?;
    require_positive(mu, "gravitational parameter")?;
    require_finite(semi_major_axis, "vis_viva: semi_major_axis")?;
    if semi_major_axis == 0.0 {
        return Err(FalakError::InvalidParameter(
            "semi-major axis must be non-zero".into(),
        ));
    }
    let v_sq = mu * (2.0 / radius - 1.0 / semi_major_axis);
    if v_sq < 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("radius {radius} is beyond the orbit's reach (r > 2a, a = {semi_major_axis})")
                .into(),
        ));
    }
    Ok(v_sq.sqrt())
}

// ── Kepler's equation (elliptical) ────────────────────────────────────────

/// Solve Kepler's equation for elliptical orbits: M = E − e sin(E).
///
/// The equation is odd and 2π-periodic, so it is solved for M reduced to
/// [0, π], where the root is bracketed by M ≤ E ≤ min(M + e, π). Newton
/// iterations start from Danby's (1987) starter E₀ = M + 0.85e and fall back
/// to bisection whenever a step leaves the bracket, so the solver converges
/// for every e in [0, 1), including e → 1 with M → 0.
///
/// # Arguments
///
/// * `mean_anomaly` — Mean anomaly M (radians, any finite value).
/// * `eccentricity` — Eccentricity e, must be in [0, 1).
///
/// # Returns
///
/// Eccentric anomaly E (radians) in [0, 2π) for M reduced modulo 2π (whole
/// revolutions in M are not carried over).
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if eccentricity is out of range,
/// [`FalakError::NonFinite`] if `mean_anomaly` is NaN or infinite, or
/// [`FalakError::ConvergenceError`] if the solver fails to converge.
#[must_use = "returns the computed eccentric anomaly"]
#[instrument(level = "trace")]
pub fn solve_kepler_elliptic(mean_anomaly: f64, eccentricity: f64) -> Result<f64> {
    require_finite(mean_anomaly, "solve_kepler_elliptic: mean_anomaly")?;
    if !(0.0..1.0).contains(&eccentricity) {
        return Err(FalakError::InvalidParameter(
            format!("eccentricity must be in [0, 1) for elliptical, got {eccentricity}").into(),
        ));
    }

    let e = eccentricity;
    // Normalise M to [0, 2π), then fold onto [0, π].
    let m_full = mean_anomaly.rem_euclid(TAU);
    let (m, reflect) = if m_full > PI {
        (TAU - m_full, true)
    } else {
        (m_full, false)
    };
    let unfold = |ecc_anom: f64| if reflect { TAU - ecc_anom } else { ecc_anom };
    if m == 0.0 {
        return Ok(0.0);
    }

    // f(E) = E − e sin E − M is increasing, f(M) ≤ 0 and f(min(M + e, π)) ≥ 0.
    // It is evaluated as (1 − e)E + e(E − sin E) − M, which avoids the
    // cancellation of E against e sin E for e → 1 and small E.
    let mut lo = m;
    let mut hi = (m + e).min(PI);
    // Danby (1987) starter (sin M ≥ 0 on [0, π]), kept inside the bracket.
    let mut ecc_anom = (m + 0.85 * e).min(hi);
    let one_minus_e = 1.0 - e;
    let rel_tol = 8.0 * f64::EPSILON;

    for _ in 0..MAX_ITERATIONS {
        if hi - lo <= rel_tol * hi {
            return Ok(unfold(0.5 * (lo + hi)));
        }
        let linear = one_minus_e * ecc_anom;
        let cubic = e * x_minus_sin(ecc_anom);
        let f = linear + cubic - m;
        // Stop once f is at the rounding level of its terms.
        if f.abs() <= 4.0 * f64::EPSILON * (linear + cubic + m) {
            return Ok(unfold(ecc_anom));
        }
        if f > 0.0 {
            hi = ecc_anom;
        } else {
            lo = ecc_anom;
        }
        // f'(E) = 1 − e cos E = (1 − e) + 2e sin²(E/2)
        let half_sin = (0.5 * ecc_anom).sin();
        let newton = ecc_anom - f / (one_minus_e + 2.0 * e * half_sin * half_sin);
        // Bisect when Newton leaves the bracket (or is NaN).
        let next = if newton >= lo && newton <= hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        let step = (next - ecc_anom).abs();
        ecc_anom = next;
        if step <= rel_tol * ecc_anom {
            return Ok(unfold(ecc_anom));
        }
    }

    Err(FalakError::ConvergenceError {
        message: format!("Kepler elliptic did not converge for M={mean_anomaly}, e={eccentricity}")
            .into(),
        iterations: MAX_ITERATIONS,
    })
}

/// Solve Kepler's equation for hyperbolic orbits: M = e sinh(H) − H.
///
/// Newton-Raphson from the starter H₀ = sign(M)·ln(2|M|/e + 1.8). The
/// residual is evaluated as (e − 1)H + e(sinh H − H) − M, which stays well
/// conditioned for e → 1, and is tested against the rounding error of its own
/// terms, with the step size as a backstop.
///
/// # Arguments
///
/// * `mean_anomaly` — Hyperbolic mean anomaly M (radians, any finite value).
/// * `eccentricity` — Eccentricity e, must be > 1.
///
/// # Returns
///
/// Hyperbolic anomaly H (radians).
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if eccentricity is not > 1,
/// [`FalakError::NonFinite`] if an input is NaN or infinite, or
/// [`FalakError::ConvergenceError`] if the solver fails to converge.
#[must_use = "returns the computed hyperbolic anomaly"]
#[instrument(level = "trace")]
pub fn solve_kepler_hyperbolic(mean_anomaly: f64, eccentricity: f64) -> Result<f64> {
    require_finite(mean_anomaly, "solve_kepler_hyperbolic: mean_anomaly")?;
    require_finite(eccentricity, "solve_kepler_hyperbolic: eccentricity")?;
    if eccentricity <= 1.0 {
        return Err(FalakError::InvalidParameter(
            format!("eccentricity must be > 1 for hyperbolic, got {eccentricity}").into(),
        ));
    }

    let e = eccentricity;
    // The equation is odd in (M, H): solve for |M| and restore the sign.
    let m = mean_anomaly.abs();
    let sign = if mean_anomaly < 0.0 { -1.0 } else { 1.0 };

    let mut h = (2.0 * m / e + 1.8).ln();
    let e_minus_one = e - 1.0;

    for i in 0..MAX_ITERATIONS {
        let linear = e_minus_one * h;
        let cubic = e * sinh_minus_x(h);
        let f = linear + cubic - m;
        if f.abs() <= 4.0 * f64::EPSILON * (linear.abs() + cubic.abs() + m) {
            return Ok(sign * h);
        }
        // f'(H) = e cosh H − 1 = (e − 1) + 2e sinh²(H/2)
        let half_sinh = (0.5 * h).sinh();
        let f_prime = e_minus_one + 2.0 * e * half_sinh * half_sinh;
        if f_prime.abs() < 1e-300 {
            return Err(FalakError::ConvergenceError {
                message: "Kepler hyperbolic: near-zero derivative".into(),
                iterations: i,
            });
        }
        let step = f / f_prime;
        h -= step;
        if step.abs() <= 4.0 * f64::EPSILON * h.abs().max(1.0) {
            return Ok(sign * h);
        }
    }

    Err(FalakError::ConvergenceError {
        message: format!(
            "Kepler hyperbolic did not converge for M={mean_anomaly}, e={eccentricity}"
        )
        .into(),
        iterations: MAX_ITERATIONS,
    })
}

/// x − sin x without cancellation for small |x| (series below 0.5).
#[must_use]
#[inline]
fn x_minus_sin(x: f64) -> f64 {
    if x.abs() < 0.5 {
        odd_series_tail(x, -1.0)
    } else {
        x - x.sin()
    }
}

/// sinh x − x without cancellation for small |x| (series below 0.5).
#[must_use]
#[inline]
fn sinh_minus_x(x: f64) -> f64 {
    if x.abs() < 0.5 {
        odd_series_tail(x, 1.0)
    } else {
        x.sinh() - x
    }
}

/// Σ_{k≥1} sign^(k+1) x^(2k+1)/(2k+1)!, i.e. x³/3! ± x⁵/5! + …, summed to
/// x¹⁷/17! (relative truncation error < 1e-17 for |x| < 0.5).
#[must_use]
#[inline]
fn odd_series_tail(x: f64, sign: f64) -> f64 {
    let x2 = x * x;
    let mut term = x * x2 / 6.0;
    let mut sum = term;
    let mut k = 5.0;
    while k < 18.0 {
        term *= sign * x2 / ((k - 1.0) * k);
        sum += term;
        k += 2.0;
    }
    sum
}

// ── Anomaly conversions ───────────────────────────────────────────────────

/// Convert eccentric anomaly E to true anomaly ν (elliptical orbits).
///
/// tan(ν/2) = √((1+e)/(1−e)) × tan(E/2). Angles in radians; the result is in
/// (−π, π].
#[must_use]
#[inline]
pub fn eccentric_to_true_anomaly(eccentric_anomaly: f64, eccentricity: f64) -> f64 {
    let e = eccentricity;
    let half_e = eccentric_anomaly / 2.0;
    let factor = ((1.0 + e) / (1.0 - e)).sqrt();
    2.0 * (factor * half_e.tan()).atan()
}

/// Convert true anomaly ν to eccentric anomaly E (elliptical orbits).
///
/// tan(E/2) = √((1−e)/(1+e)) × tan(ν/2). Angles in radians; the result is in
/// (−π, π].
#[must_use]
#[inline]
pub fn true_to_eccentric_anomaly(true_anomaly: f64, eccentricity: f64) -> f64 {
    let e = eccentricity;
    let half_v = true_anomaly / 2.0;
    let factor = ((1.0 - e) / (1.0 + e)).sqrt();
    2.0 * (factor * half_v.tan()).atan()
}

/// Convert eccentric anomaly E to mean anomaly M (elliptical orbits).
///
/// M = E − e sin(E), angles in radians.
#[must_use]
#[inline]
pub fn eccentric_to_mean_anomaly(eccentric_anomaly: f64, eccentricity: f64) -> f64 {
    eccentric_anomaly - eccentricity * eccentric_anomaly.sin()
}

/// Convert mean anomaly M to true anomaly ν (elliptical orbits).
///
/// Solves Kepler's equation, then converts E → ν. Angles in radians; the
/// result is in (−π, π].
///
/// # Errors
///
/// Returns errors from [`solve_kepler_elliptic`].
#[must_use = "returns the computed true anomaly"]
pub fn mean_to_true_anomaly(mean_anomaly: f64, eccentricity: f64) -> Result<f64> {
    let e_anom = solve_kepler_elliptic(mean_anomaly, eccentricity)?;
    Ok(eccentric_to_true_anomaly(e_anom, eccentricity))
}

/// Convert true anomaly ν to mean anomaly M (elliptical orbits).
///
/// ν → E → M. Angles in radians; the result is in (−π, π].
#[must_use]
#[inline]
pub fn true_to_mean_anomaly(true_anomaly: f64, eccentricity: f64) -> f64 {
    let e_anom = true_to_eccentric_anomaly(true_anomaly, eccentricity);
    eccentric_to_mean_anomaly(e_anom, eccentricity)
}

/// Convert hyperbolic anomaly H to true anomaly ν.
///
/// tan(ν/2) = √((e+1)/(e−1)) × tanh(H/2). Angles in radians; the result lies
/// strictly between the asymptotes, |ν| < arccos(−1/e).
#[must_use]
#[inline]
pub fn hyperbolic_to_true_anomaly(hyperbolic_anomaly: f64, eccentricity: f64) -> f64 {
    let e = eccentricity;
    let factor = ((e + 1.0) / (e - 1.0)).sqrt();
    2.0 * (factor * (hyperbolic_anomaly / 2.0).tanh()).atan()
}

/// Convert true anomaly ν to hyperbolic anomaly H.
///
/// tanh(H/2) = √((e−1)/(e+1)) × tan(ν/2). Angles in radians. Only defined
/// between the asymptotes, |ν| < arccos(−1/e) (i.e. 1 + e cos ν > 0);
/// returns NaN outside that range.
#[must_use]
#[inline]
pub fn true_to_hyperbolic_anomaly(true_anomaly: f64, eccentricity: f64) -> f64 {
    let e = eccentricity;
    let factor = ((e - 1.0) / (e + 1.0)).sqrt();
    2.0 * (factor * (true_anomaly / 2.0).tan()).atanh()
}

// ── Orbital radius ────────────────────────────────────────────────────────

/// Orbital radius at a given true anomaly.
///
/// r = p / (1 + e cos(ν)) with p = a(1 − e²). Following the
/// [`OrbitalElements`](crate::orbit::OrbitalElements) convention, for a
/// parabola (e exactly 1) `semi_major_axis` is taken to be the semi-latus
/// rectum p. The radius has the unit of `semi_major_axis` (m); `true_anomaly`
/// is in radians. For a hyperbola, ν beyond the asymptotes (1 + e cos ν ≤ 0)
/// gives a negative or infinite value.
#[must_use]
#[inline]
pub fn radius_at_true_anomaly(semi_major_axis: f64, eccentricity: f64, true_anomaly: f64) -> f64 {
    let p = semi_latus_rectum_from(semi_major_axis, eccentricity);
    p / (1.0 + eccentricity * true_anomaly.cos())
}

/// Semi-latus rectum p = a(1 − e²), or `a` itself for a parabola (e = 1),
/// where the `OrbitalElements` convention stores p in `semi_major_axis`.
#[must_use]
#[inline]
pub(crate) fn semi_latus_rectum_from(semi_major_axis: f64, eccentricity: f64) -> f64 {
    if eccentricity == 1.0 {
        semi_major_axis
    } else {
        semi_major_axis * (1.0 - eccentricity * eccentricity)
    }
}

// ── State vector <--> orbital elements ────────────────────────────────────

/// Cartesian state vector (position and velocity) in an inertial reference frame.
///
/// Coordinates are ECI-like (Earth-Centred Inertial): X points to the vernal
/// equinox, Z points to the celestial north pole, Y completes the right-handed
/// triad. For non-Earth central bodies the same convention applies with the
/// body's spin axis replacing the celestial pole.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct StateVector {
    /// Position `[x, y, z]` in the inertial frame (metres).
    pub position: [f64; 3],
    /// Velocity `[vx, vy, vz]` in the inertial frame (m/s).
    pub velocity: [f64; 3],
}

impl StateVector {
    /// Create a state vector from position (m) and velocity (m/s) in the
    /// inertial frame.
    ///
    /// `StateVector` is `#[non_exhaustive]`, so code outside falak must use
    /// this constructor rather than a struct literal.
    #[must_use]
    #[inline]
    pub const fn new(position: [f64; 3], velocity: [f64; 3]) -> Self {
        Self { position, velocity }
    }
}

/// Convert orbital elements to a Cartesian state vector.
///
/// Produces position (m) and velocity (m/s) in the inertial frame (ECI-like)
/// from classical Keplerian elements and the gravitational parameter μ
/// (m³/s²). Elliptical, parabolic (semi-latus rectum stored in
/// `semi_major_axis`) and hyperbolic orbits are supported.
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if `mu` is not positive, the
/// semi-latus rectum is not positive, or the true anomaly lies beyond the
/// asymptotes of an open orbit (1 + e cos ν ≤ 0).
/// Returns [`FalakError::NonFinite`] if `mu` or any element is NaN or infinite.
#[must_use = "returns the computed state vector"]
#[instrument(level = "trace", skip(elements))]
pub fn elements_to_state(elements: &crate::orbit::OrbitalElements, mu: f64) -> Result<StateVector> {
    require_positive(mu, "gravitational parameter")?;

    let a = elements.semi_major_axis;
    let e = elements.eccentricity;
    let i = elements.inclination;
    let omega_big = elements.raan;
    let omega = elements.argument_of_periapsis;
    let nu = elements.true_anomaly;
    crate::error::require_all_finite(&[a, e, i, omega_big, omega, nu], "elements_to_state")?;

    // Semi-latus rectum (stored directly for a parabola)
    let p = semi_latus_rectum_from(a, e);
    if p <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("semi-latus rectum must be positive, got {p} (a={a}, e={e})").into(),
        ));
    }
    let denom = 1.0 + e * nu.cos();
    if denom <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("true anomaly {nu} is beyond the asymptotes for e={e}").into(),
        ));
    }
    let r = p / denom;

    // Position in perifocal frame
    let r_pf = [r * nu.cos(), r * nu.sin(), 0.0];

    // Velocity in perifocal frame
    let sqrt_mu_p = (mu / p).sqrt();
    let v_pf = [-sqrt_mu_p * nu.sin(), sqrt_mu_p * (e + nu.cos()), 0.0];

    // Rotation matrix: perifocal → inertial
    let cos_o = omega_big.cos();
    let sin_o = omega_big.sin();
    let cos_w = omega.cos();
    let sin_w = omega.sin();
    let cos_i = i.cos();
    let sin_i = i.sin();

    // Row 1 of rotation matrix
    let r11 = cos_o * cos_w - sin_o * sin_w * cos_i;
    let r12 = -(cos_o * sin_w + sin_o * cos_w * cos_i);
    // Row 2
    let r21 = sin_o * cos_w + cos_o * sin_w * cos_i;
    let r22 = -(sin_o * sin_w - cos_o * cos_w * cos_i);
    // Row 3
    let r31 = sin_w * sin_i;
    let r32 = cos_w * sin_i;

    let position = [
        r11 * r_pf[0] + r12 * r_pf[1],
        r21 * r_pf[0] + r22 * r_pf[1],
        r31 * r_pf[0] + r32 * r_pf[1],
    ];

    let velocity = [
        r11 * v_pf[0] + r12 * v_pf[1],
        r21 * v_pf[0] + r22 * v_pf[1],
        r31 * v_pf[0] + r32 * v_pf[1],
    ];

    Ok(StateVector { position, velocity })
}

/// Convert a Cartesian state vector to classical orbital elements.
///
/// `state` holds position (m) and velocity (m/s) in the inertial frame and
/// `mu` is μ (m³/s²). Singular cases follow Vallado's RV2COE conventions:
///
/// - Equatorial orbits (i = 0 or π): Ω = 0 and ω is the longitude of
///   periapsis (measured in the direction of motion).
/// - Circular inclined orbits: ω = 0 and ν is the argument of latitude.
/// - Circular equatorial orbits: Ω = ω = 0 and ν is the true longitude.
/// - |e − 1| < 1e-10: treated as parabolic, e = 1 exactly and the semi-latus
///   rectum p = h²/μ is stored in `semi_major_axis`.
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if `mu` is not positive, the
/// position is zero, or the angular momentum is zero (rectilinear motion,
/// for which the elements are undefined).
/// Returns [`FalakError::NonFinite`] if `mu` or any component is NaN or
/// infinite.
#[must_use = "returns the computed orbital elements"]
#[instrument(level = "trace", skip(state))]
pub fn state_to_elements(state: &StateVector, mu: f64) -> Result<crate::orbit::OrbitalElements> {
    require_positive(mu, "gravitational parameter")?;
    require_finite_vec3(state.position, "state_to_elements: position")?;
    require_finite_vec3(state.velocity, "state_to_elements: velocity")?;

    let r = &state.position;
    let v = &state.velocity;

    let r_mag = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    if r_mag < 1e-30 {
        return Err(FalakError::InvalidParameter(
            "position vector has zero magnitude".into(),
        ));
    }
    let v_mag = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();

    // Angular momentum: h = r × v
    let h = [
        r[1] * v[2] - r[2] * v[1],
        r[2] * v[0] - r[0] * v[2],
        r[0] * v[1] - r[1] * v[0],
    ];
    let h_mag = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
    if h_mag <= 1e-14 * r_mag * v_mag {
        return Err(FalakError::InvalidParameter(
            "angular momentum is zero (rectilinear motion): orbital elements are undefined".into(),
        ));
    }

    // Node vector: n = k × h (k = [0,0,1])
    let n = [-h[1], h[0], 0.0];
    let n_mag = (n[0] * n[0] + n[1] * n[1]).sqrt();
    // |n|/|h| = sin i: equatorial (i ≈ 0 or π) when the node is undefined.
    let equatorial = n_mag <= 1e-12 * h_mag;
    let retrograde = h[2] < 0.0;

    // Eccentricity vector: e_vec = (v × h)/μ − r̂
    let v_cross_h = [
        v[1] * h[2] - v[2] * h[1],
        v[2] * h[0] - v[0] * h[2],
        v[0] * h[1] - v[1] * h[0],
    ];
    let e_vec = [
        v_cross_h[0] / mu - r[0] / r_mag,
        v_cross_h[1] / mu - r[1] / r_mag,
        v_cross_h[2] / mu - r[2] / r_mag,
    ];
    let ecc = (e_vec[0] * e_vec[0] + e_vec[1] * e_vec[1] + e_vec[2] * e_vec[2]).sqrt();
    let circular = ecc <= 1e-10;

    // Semi-latus rectum p = h²/μ
    let p = h_mag * h_mag / mu;
    let (eccentricity, semi_major_axis) = if (ecc - 1.0).abs() < PARABOLIC_TOLERANCE {
        // Parabolic within round-off: store p, by the OrbitalElements convention.
        (1.0, p)
    } else {
        // a = −μ / (2ε), ε = v²/2 − μ/r. Near e = 1 the energy and e can
        // disagree in sign in the last bits; a = p / (1 − e²) keeps them
        // consistent.
        let energy = 0.5 * v_mag * v_mag - mu / r_mag;
        let a = -mu / (2.0 * energy);
        let consistent = a.is_finite() && ((ecc < 1.0) == (a > 0.0));
        (ecc, if consistent { a } else { p / (1.0 - ecc * ecc) })
    };

    // Inclination
    let inclination = (h[2] / h_mag).clamp(-1.0, 1.0).acos();

    // Angle in [0, 2π) from a cosine and the sign of a sine-like quantity.
    let angle = |cos_val: f64, positive: bool| {
        let val = cos_val.clamp(-1.0, 1.0).acos();
        if positive { val } else { TAU - val }
    };

    // RAAN (undefined for equatorial orbits → 0)
    let raan = if equatorial {
        0.0
    } else {
        angle(n[0] / n_mag, n[1] >= 0.0)
    };

    // Argument of periapsis
    let argument_of_periapsis = if circular {
        0.0
    } else if equatorial {
        // Longitude of periapsis, measured in the direction of motion.
        let lon_peri = e_vec[1].atan2(e_vec[0]).rem_euclid(TAU);
        if retrograde {
            (TAU - lon_peri).rem_euclid(TAU)
        } else {
            lon_peri
        }
    } else {
        let dot_n_e = n[0] * e_vec[0] + n[1] * e_vec[1] + n[2] * e_vec[2];
        angle(dot_n_e / (n_mag * ecc), e_vec[2] >= 0.0)
    };

    // True anomaly
    let true_anomaly = if !circular {
        let dot_e_r = e_vec[0] * r[0] + e_vec[1] * r[1] + e_vec[2] * r[2];
        let r_dot_v = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
        angle(dot_e_r / (ecc * r_mag), r_dot_v >= 0.0)
    } else if !equatorial {
        // Circular inclined — argument of latitude
        let dot_n_r = n[0] * r[0] + n[1] * r[1] + n[2] * r[2];
        angle(dot_n_r / (n_mag * r_mag), r[2] >= 0.0)
    } else {
        // Circular equatorial — true longitude, in the direction of motion
        let lon = r[1].atan2(r[0]).rem_euclid(TAU);
        if retrograde {
            (TAU - lon).rem_euclid(TAU)
        } else {
            lon
        }
    };

    crate::orbit::OrbitalElements::new(
        semi_major_axis,
        eccentricity,
        inclination,
        raan,
        argument_of_periapsis,
        true_anomaly,
    )
    .map_err(|err| {
        FalakError::InvalidParameter(
            format!(
                "state vector produced invalid elements (a={semi_major_axis}, e={eccentricity}): {err}"
            )
            .into(),
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    const MU_EARTH: f64 = 3.986_004_418e14; // m³/s²

    // ── Period and mean motion ────────────────────────────────────────

    #[test]
    fn period_leo() {
        // ISS-like: a ≈ 6.771e6 m → T ≈ 5545s
        let t = orbital_period(6.771e6, MU_EARTH).unwrap();
        assert!((t - 5545.0).abs() < 5.0, "LEO period: {t}");
    }

    #[test]
    fn period_geo() {
        // GEO: a ≈ 42164 km → T ≈ 86164s (sidereal day)
        let t = orbital_period(42_164.0e3, MU_EARTH).unwrap();
        assert!((t - 86164.0).abs() < 10.0, "GEO period: {t}");
    }

    #[test]
    fn period_invalid() {
        assert!(orbital_period(-1.0, MU_EARTH).is_err());
        assert!(orbital_period(7e6, -1.0).is_err());
    }

    #[test]
    fn mean_motion_consistency() {
        let a = 7e6;
        let t = orbital_period(a, MU_EARTH).unwrap();
        let n = mean_motion(a, MU_EARTH).unwrap();
        assert!((n - TAU / t).abs() < 1e-12);
    }

    // ── Vis-viva ─────────────────────────────────────────────────────

    #[test]
    fn vis_viva_circular() {
        let r = 7e6;
        let v = vis_viva(r, r, MU_EARTH).unwrap();
        let expected = (MU_EARTH / r).sqrt();
        assert!(
            (v - expected).abs() < 0.01,
            "circular speed: {v} vs {expected}"
        );
    }

    #[test]
    fn vis_viva_invalid() {
        assert!(vis_viva(-1.0, 7e6, MU_EARTH).is_err());
        assert!(vis_viva(7e6, 7e6, -1.0).is_err());
    }

    // ── Kepler's equation (elliptic) ─────────────────────────────────

    #[test]
    fn kepler_circular() {
        // e = 0 → E = M
        let e_anom = solve_kepler_elliptic(1.0, 0.0).unwrap();
        assert!((e_anom - 1.0).abs() < 1e-15);
    }

    #[test]
    fn kepler_moderate_ecc() {
        let m = 1.5;
        let e = 0.5;
        let ea = solve_kepler_elliptic(m, e).unwrap();
        // Verify: M = E - e sin(E)
        let m_check = ea - e * ea.sin();
        assert!((m_check - m).abs() < 1e-12, "residual: {}", m_check - m);
    }

    #[test]
    fn kepler_high_ecc() {
        let m = 0.1;
        let e = 0.99;
        let ea = solve_kepler_elliptic(m, e).unwrap();
        let m_check = ea - e * ea.sin();
        assert!((m_check - m).abs() < 1e-12);
    }

    #[test]
    fn kepler_negative_m() {
        // Should handle negative mean anomaly
        let ea = solve_kepler_elliptic(-1.0, 0.3).unwrap();
        let m_check = ea - 0.3 * ea.sin();
        // rem_euclid normalises to [0, 2π)
        let m_norm = (-1.0_f64).rem_euclid(TAU);
        assert!((m_check - m_norm).abs() < 1e-12);
    }

    #[test]
    fn kepler_invalid_ecc() {
        assert!(solve_kepler_elliptic(1.0, -0.1).is_err());
        assert!(solve_kepler_elliptic(1.0, 1.0).is_err());
    }

    // ── Kepler's equation (hyperbolic) ───────────────────────────────

    #[test]
    fn kepler_hyperbolic_basic() {
        let m = 2.0;
        let e = 1.5;
        let h = solve_kepler_hyperbolic(m, e).unwrap();
        let m_check = e * h.sinh() - h;
        assert!((m_check - m).abs() < 1e-12, "residual: {}", m_check - m);
    }

    #[test]
    fn kepler_hyperbolic_negative() {
        let m = -3.0;
        let e = 2.0;
        let h = solve_kepler_hyperbolic(m, e).unwrap();
        let m_check = e * h.sinh() - h;
        assert!((m_check - m).abs() < 1e-12);
    }

    #[test]
    fn kepler_hyperbolic_invalid() {
        assert!(solve_kepler_hyperbolic(1.0, 0.5).is_err());
        assert!(solve_kepler_hyperbolic(1.0, 1.0).is_err());
    }

    // ── Anomaly conversions ──────────────────────────────────────────

    #[test]
    fn eccentric_true_roundtrip() {
        let e = 0.3;
        for deg in (0..360).step_by(15) {
            let nu = deg as f64 * PI / 180.0;
            let ea = true_to_eccentric_anomaly(nu, e);
            let nu2 = eccentric_to_true_anomaly(ea, e);
            // Normalise to [0, 2π) for comparison
            let diff = (nu - nu2).rem_euclid(TAU);
            let diff = diff.min(TAU - diff);
            assert!(diff < 1e-12, "roundtrip failed at {deg}°: diff={diff}");
        }
    }

    #[test]
    fn mean_true_roundtrip() {
        let e = 0.4;
        for deg in (0..360).step_by(30) {
            let nu = deg as f64 * PI / 180.0;
            let m = true_to_mean_anomaly(nu, e);
            let nu2 = mean_to_true_anomaly(m, e).unwrap();
            let diff = (nu - nu2).rem_euclid(TAU);
            let diff = diff.min(TAU - diff);
            assert!(diff < 1e-10, "roundtrip failed at {deg}°: diff={diff}");
        }
    }

    #[test]
    fn eccentric_to_mean_identity_circular() {
        // e = 0 → M = E
        let m = eccentric_to_mean_anomaly(2.0, 0.0);
        assert!((m - 2.0).abs() < 1e-15);
    }

    #[test]
    fn hyperbolic_true_roundtrip() {
        let e = 2.0;
        for &nu in &[0.1, 0.5, 1.0, -0.5] {
            let h = true_to_hyperbolic_anomaly(nu, e);
            let nu2 = hyperbolic_to_true_anomaly(h, e);
            assert!((nu - nu2).abs() < 1e-12, "roundtrip failed for ν={nu}");
        }
    }

    // ── Radius ───────────────────────────────────────────────────────

    #[test]
    fn radius_periapsis() {
        let r = radius_at_true_anomaly(10000.0, 0.5, 0.0);
        assert!((r - 5000.0).abs() < 1e-10);
    }

    #[test]
    fn radius_apoapsis() {
        let r = radius_at_true_anomaly(10000.0, 0.5, PI);
        assert!((r - 15000.0).abs() < 1e-10, "apoapsis: {r}");
    }

    // ── State vector conversions ─────────────────────────────────────

    #[test]
    fn elements_state_roundtrip() {
        let original = crate::orbit::OrbitalElements::new(7e6, 0.1, 0.5, 1.0, 0.5, 0.8).unwrap();

        let state = elements_to_state(&original, MU_EARTH).unwrap();
        let recovered = state_to_elements(&state, MU_EARTH).unwrap();

        assert!(
            (original.semi_major_axis - recovered.semi_major_axis).abs() < 1.0,
            "a: {} vs {}",
            original.semi_major_axis,
            recovered.semi_major_axis
        );
        assert!(
            (original.eccentricity - recovered.eccentricity).abs() < 1e-10,
            "e: {} vs {}",
            original.eccentricity,
            recovered.eccentricity
        );
        assert!(
            (original.inclination - recovered.inclination).abs() < 1e-10,
            "i: {} vs {}",
            original.inclination,
            recovered.inclination
        );
        assert!(
            (original.raan - recovered.raan).abs() < 1e-10,
            "Ω: {} vs {}",
            original.raan,
            recovered.raan
        );
        assert!(
            (original.argument_of_periapsis - recovered.argument_of_periapsis).abs() < 1e-10,
            "ω: {} vs {}",
            original.argument_of_periapsis,
            recovered.argument_of_periapsis
        );
        let diff = (original.true_anomaly - recovered.true_anomaly).rem_euclid(TAU);
        let diff = diff.min(TAU - diff);
        assert!(
            diff < 1e-10,
            "ν: {} vs {}",
            original.true_anomaly,
            recovered.true_anomaly
        );
    }

    #[test]
    fn elements_state_circular_equatorial() {
        let elements = crate::orbit::OrbitalElements::new(7e6, 0.0, 0.0, 0.0, 0.0, 0.0).unwrap();

        let state = elements_to_state(&elements, MU_EARTH).unwrap();
        // Position should be along +x
        assert!((state.position[0] - 7e6).abs() < 1.0);
        assert!(state.position[1].abs() < 1e-6);
        assert!(state.position[2].abs() < 1e-6);
        // Velocity should be along +y
        let v_circ = (MU_EARTH / 7e6).sqrt();
        assert!(state.velocity[0].abs() < 1e-6);
        assert!((state.velocity[1] - v_circ).abs() < 0.01);
    }

    #[test]
    fn elements_state_polar() {
        let elements =
            crate::orbit::OrbitalElements::new(7e6, 0.0, FRAC_PI_2, 0.0, 0.0, 0.0).unwrap();

        let state = elements_to_state(&elements, MU_EARTH).unwrap();
        // Polar orbit at ν=0 → position along +x, velocity has z component
        assert!((state.position[0] - 7e6).abs() < 1.0);
        assert!(
            state.velocity[2].abs() > 1000.0,
            "polar orbit should have z-velocity"
        );
    }

    #[test]
    fn state_to_elements_invalid() {
        let state = StateVector {
            position: [7e6, 0.0, 0.0],
            velocity: [0.0, 7500.0, 0.0],
        };
        assert!(state_to_elements(&state, -1.0).is_err());
    }

    // ── 1.0.1 regression tests ───────────────────────────────────────

    /// Regression: the old starter E₀ = M + e sin M + ½e² sin 2M sent Newton
    /// to E ≈ 1e7 for e ≥ 0.998 and small M. Reference by 200-step bisection.
    #[test]
    fn kepler_elliptic_high_eccentricity_small_m() {
        let e_anom = solve_kepler_elliptic(0.031_757_607_638_320_13, 0.999).unwrap();
        assert!(
            (e_anom - 0.575_300_278_180_901_8).abs() < 1e-14,
            "E = {e_anom}"
        );
    }

    /// Every (M, e) must converge and satisfy Kepler's equation.
    #[test]
    fn kepler_elliptic_residual_sweep() {
        for &e in &[0.0, 0.3, 0.9, 0.99, 0.998, 0.999, 0.9999, 1.0 - 1e-9] {
            for k in -400..=400 {
                let m = f64::from(k) * 0.025 + 1e-3;
                let ecc_anom = solve_kepler_elliptic(m, e).unwrap();
                assert!(
                    (0.0..TAU).contains(&ecc_anom),
                    "E={ecc_anom} for M={m}, e={e}"
                );
                let resid = ecc_anom - e * ecc_anom.sin() - m.rem_euclid(TAU);
                assert!(resid.abs() < 1e-14, "M={m}, e={e}: residual {resid}");
            }
        }
        assert_eq!(solve_kepler_elliptic(0.0, 0.999).unwrap(), 0.0);
        assert!((solve_kepler_elliptic(PI, 0.999).unwrap() - PI).abs() < 1e-15);
    }

    /// Regression: an absolute 1e-15 residual test could never pass once
    /// rounding of e·sinh H ≈ |M| exceeded it (|M| ≳ 2).
    #[test]
    fn kepler_hyperbolic_large_mean_anomaly() {
        let h = solve_kepler_hyperbolic(100.0, 2.0).unwrap();
        assert!((h - 4.650_719_622_246_866).abs() < 1e-13, "H = {h}");
        for &e in &[1.0001, 1.5, 2.0, 10.0, 100.0] {
            for &m in &[
                -1e6, -500.0, -5.0, -0.1, 0.0, 1e-6, 0.5, 5.0, 77.0, 1e4, 1e8,
            ] {
                let h = solve_kepler_hyperbolic(m, e).unwrap();
                let resid = e * h.sinh() - h - m;
                assert!(
                    resid.abs() <= 1e-13 * m.abs().max(1.0),
                    "M={m}, e={e}: residual {resid}"
                );
            }
        }
    }

    #[test]
    fn kepler_solvers_reject_non_finite() {
        assert!(matches!(
            solve_kepler_elliptic(f64::NAN, 0.5),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(solve_kepler_elliptic(1.0, f64::NAN).is_err());
        assert!(solve_kepler_hyperbolic(f64::INFINITY, 1.5).is_err());
        assert!(solve_kepler_hyperbolic(1.0, f64::NAN).is_err());
    }

    fn assert_same_position(a: &StateVector, b: &StateVector) {
        let scale = a.position.iter().map(|x| x.abs()).fold(0.0, f64::max);
        for i in 0..3 {
            assert!(
                (a.position[i] - b.position[i]).abs() < 1e-12 * scale,
                "position[{i}]: {} vs {}",
                a.position[i],
                b.position[i]
            );
            assert!(
                (a.velocity[i] - b.velocity[i]).abs() < 1e-9,
                "velocity[{i}]: {} vs {}",
                a.velocity[i],
                b.velocity[i]
            );
        }
    }

    /// Regression: equatorial orbits lost the longitude of periapsis, and
    /// retrograde circular equatorial orbits had the wrong sense.
    #[test]
    fn state_elements_roundtrip_equatorial() {
        let cases = [
            (7e6, 0.1, 0.0, 1.0, 0.5),  // prograde elliptical
            (7e6, 0.1, PI, 1.0, 0.5),   // retrograde elliptical
            (7e6, 0.0, 0.0, 0.0, 2.0),  // prograde circular
            (7e6, 0.0, PI, 0.0, 2.0),   // retrograde circular
            (-2e7, 1.5, 0.0, 4.0, 0.7), // prograde hyperbolic
        ];
        for (a, e, i, w, nu) in cases {
            let el = crate::orbit::OrbitalElements::new(a, e, i, 0.0, w, nu).unwrap();
            let s1 = elements_to_state(&el, MU_EARTH).unwrap();
            let el2 = state_to_elements(&s1, MU_EARTH).unwrap();
            let s2 = elements_to_state(&el2, MU_EARTH).unwrap();
            assert_same_position(&s1, &s2);
        }

        // Retrograde circular orbit built directly in the xy-plane.
        let r = 7e6_f64;
        let v = (MU_EARTH / r).sqrt();
        let state = StateVector::new(
            [r * 0.5_f64.cos(), r * 0.5_f64.sin(), 0.0],
            [v * 0.5_f64.sin(), -v * 0.5_f64.cos(), 0.0],
        );
        let el = state_to_elements(&state, MU_EARTH).unwrap();
        assert!((el.inclination - PI).abs() < 1e-12);
        assert_same_position(&state, &elements_to_state(&el, MU_EARTH).unwrap());
    }

    /// Regression: p = a(1 − e²) = 0 for e = 1 gave a zero position and NaN
    /// velocity although `semi_major_axis` stores p for parabolas.
    #[test]
    fn parabolic_elements_use_semi_latus_rectum() {
        let p = 14_000e3;
        let el = crate::orbit::OrbitalElements::new(p, 1.0, 0.3, 0.0, 0.0, 0.0).unwrap();
        assert!((el.semi_latus_rectum() - p).abs() < 1e-6);
        assert!((radius_at_true_anomaly(p, 1.0, 0.0) - p / 2.0).abs() < 1e-6);

        let state = elements_to_state(&el, MU_EARTH).unwrap();
        let r = state.position.iter().map(|x| x * x).sum::<f64>().sqrt();
        let v = state.velocity.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((r - 7e6).abs() < 1e-6, "periapsis r = {r}");
        let v_escape = (2.0 * MU_EARTH / r).sqrt(); // 10 671.73 m/s
        assert!((v - v_escape).abs() < 1e-9, "v = {v}, escape {v_escape}");

        // Away from periapsis the speed is still the escape speed.
        let el = crate::orbit::OrbitalElements::new(p, 1.0, 0.3, 0.2, 0.1, 0.7).unwrap();
        let state = elements_to_state(&el, MU_EARTH).unwrap();
        let r = state.position.iter().map(|x| x * x).sum::<f64>().sqrt();
        let v = state.velocity.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((r - p / (1.0 + 0.7_f64.cos())).abs() < 1e-6);
        assert!((v - (2.0 * MU_EARTH / r).sqrt()).abs() < 1e-9);

        let back = state_to_elements(&state, MU_EARTH).unwrap();
        assert_eq!(back.eccentricity, 1.0);
        assert!((back.semi_major_axis - p).abs() < 1e-6 * p);
    }

    /// Regression: states at escape speed (±1 ulp) returned Err because the
    /// signs of the energy and e − 1 disagreed, or a ≈ 5e22 with e = 1.
    #[test]
    fn state_to_elements_near_parabolic() {
        let state = StateVector::new(
            [-27_200_434.699_541_79, 30_393_822.385_673_143, 0.0],
            [-3_788.354_436_382_305_7, -2_278.910_278_183_557, 0.0],
        );
        let el = state_to_elements(&state, MU_EARTH).unwrap();
        let r = state.position;
        let v = state.velocity;
        let h = r[0] * v[1] - r[1] * v[0];
        let p = h * h / MU_EARTH;
        assert!(el.is_parabolic());
        assert!((el.periapsis() - p / 2.0).abs() < 1e-6 * p);
        assert!((el.semi_latus_rectum() - p).abs() < 1e-6 * p);
    }

    #[test]
    fn state_to_elements_rejects_rectilinear_and_non_finite() {
        let radial = StateVector::new([7e6, 0.0, 0.0], [1000.0, 0.0, 0.0]);
        assert!(matches!(
            state_to_elements(&radial, MU_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        let bad = StateVector::new([7e6, f64::NAN, 0.0], [0.0, 7500.0, 0.0]);
        assert!(matches!(
            state_to_elements(&bad, MU_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        let ok = StateVector::new([7e6, 0.0, 0.0], [0.0, 7500.0, 0.0]);
        assert!(state_to_elements(&ok, f64::NAN).is_err());
    }

    /// Regression: NaN/∞ inputs and unreachable radii returned Ok(NaN).
    #[test]
    fn period_motion_vis_viva_reject_bad_input() {
        assert!(orbital_period(f64::NAN, MU_EARTH).is_err());
        assert!(mean_motion(7e6, f64::INFINITY).is_err());
        assert!(vis_viva(3e7, 1e7, MU_EARTH).is_err()); // r > 2a
        assert!(vis_viva(7e6, 0.0, MU_EARTH).is_err());
        assert!(vis_viva(7e6, f64::NAN, MU_EARTH).is_err());
        // Hyperbolic (a < 0) still works.
        assert!(vis_viva(7e6, -2e7, MU_EARTH).is_ok());
    }

    #[test]
    fn elements_to_state_rejects_beyond_asymptote() {
        let mut el = crate::orbit::OrbitalElements::new(-2e7, 2.0, 0.1, 0.0, 0.0, 0.5).unwrap();
        el.true_anomaly = 2.5; // ν∞ = arccos(−1/2) ≈ 2.094
        assert!(elements_to_state(&el, MU_EARTH).is_err());
    }
}
