//! Orbit propagation — two-body (Kepler), perturbed (Cowell's and Encke's
//! methods), and J2 mean elements (first-order Brouwer–Lyddane theory).
//!
//! Propagates a spacecraft state forward (or backward) in time using either
//! analytic two-body mechanics or numerical integration with perturbation
//! forces. All quantities are SI unless stated otherwise: metres, seconds,
//! m/s, m³/s², radians.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use tracing::instrument;

use crate::error::{FalakError, Result, require_all_finite, require_finite};
use crate::kepler::StateVector;

// ── Small private helpers ─────────────────────────────────────────────────

/// Normalise an angle (radians) to `[0, 2π)`.
///
/// `rem_euclid` alone can return exactly `2π` for tiny negative inputs
/// (the result rounds up), so that case is folded back to 0.
#[inline]
fn wrap_two_pi(angle: f64) -> f64 {
    let r = angle.rem_euclid(TAU);
    if r >= TAU { 0.0 } else { r }
}

/// Normalise an angle (radians) to `(−π, π]`.
#[inline]
fn wrap_pi(angle: f64) -> f64 {
    let r = wrap_two_pi(angle);
    if r > PI { r - TAU } else { r }
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `a + s·b`
#[inline]
fn axpy3(a: [f64; 3], s: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

/// The six classical elements as an array (for finiteness checks).
#[inline]
fn element_array(elements: &crate::orbit::OrbitalElements) -> [f64; 6] {
    [
        elements.semi_major_axis,
        elements.eccentricity,
        elements.inclination,
        elements.raan,
        elements.argument_of_periapsis,
        elements.true_anomaly,
    ]
}

/// Validate a gravitational parameter: finite and positive.
fn validate_mu(mu: f64, context: &'static str) -> Result<()> {
    require_finite(mu, context)?;
    if mu <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{context}: mu must be positive, got {mu}").into(),
        ));
    }
    Ok(())
}

/// Largest supported number of fixed integration steps (2⁵³). Beyond this,
/// step indices are no longer exactly representable as `f64` epoch offsets.
const MAX_STEPS: f64 = 9_007_199_254_740_992.0;

/// Fraction of a step below which a trailing remainder is absorbed into the
/// final step instead of producing an extra sliver step (guards against
/// rounding noise such as `1000.0 / 0.1`).
const STEP_SNAP: f64 = 1e-6;

/// Validate `(total_time, dt)` and plan a fixed-step integration.
///
/// Returns `(n_steps, h)` where `h = dt · sign(total_time)`. Step `k` spans
/// `[k·h, (k+1)·h]`, except that the final step always ends exactly at
/// `total_time` (so it may be shorter than `dt`, or longer by at most
/// `STEP_SNAP · dt`). `n_steps` is 0 only when `total_time == 0`.
fn plan_fixed_steps(total_time: f64, dt: f64, context: &'static str) -> Result<(u64, f64)> {
    require_finite(dt, context)?;
    if dt <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{context}: time step must be positive, got {dt}").into(),
        ));
    }
    require_finite(total_time, context)?;
    if total_time == 0.0 {
        return Ok((0, dt));
    }
    let ratio = total_time.abs() / dt;
    if ratio.is_nan() || ratio > MAX_STEPS {
        return Err(FalakError::InvalidParameter(
            format!(
                "{context}: |total_time| / dt = {ratio} exceeds the supported 2^53 integration steps"
            )
            .into(),
        ));
    }
    // A whole number in [1, 2^53], so the conversion to u64 is exact.
    let n_steps = (ratio - STEP_SNAP).ceil().max(1.0) as u64;
    Ok((n_steps, dt.copysign(total_time)))
}

/// Start and end epochs of step `k` of a plan from [`plan_fixed_steps`].
#[inline]
fn step_bounds(k: u64, n_steps: u64, h: f64, total_time: f64) -> (f64, f64) {
    // k ≤ 2^53, so `k as f64` is exact.
    let t0 = k as f64 * h;
    let t1 = if k + 1 == n_steps {
        total_time
    } else {
        (k + 1) as f64 * h
    };
    (t0, t1)
}

/// Return a state vector if every component is finite, otherwise a math error.
fn finite_state(
    position: [f64; 3],
    velocity: [f64; 3],
    context: &'static str,
) -> Result<StateVector> {
    if position
        .iter()
        .chain(velocity.iter())
        .all(|c| c.is_finite())
    {
        Ok(StateVector { position, velocity })
    } else {
        Err(FalakError::MathError(
            format!("{context}: integration produced a non-finite state").into(),
        ))
    }
}

// ── Two-body (Kepler) propagation ─────────────────────────────────────────

/// Propagate an orbit analytically using two-body mechanics (Kepler problem).
///
/// Advances the orbital elements by a time `dt` using mean anomaly propagation:
/// M(t) = M₀ + n × dt, then converts back to true anomaly.
///
/// This is exact for unperturbed orbits — no numerical error accumulates.
///
/// # Arguments
///
/// * `elements` — Initial orbital elements (elliptical only, 0 ≤ e < 1;
///   semi-major axis in metres, angles in radians).
/// * `mu` — Gravitational parameter (m³/s²).
/// * `dt` — Time to propagate (seconds, can be negative for backward propagation).
///
/// # Returns
///
/// The propagated elements. Only the true anomaly changes; it is returned
/// normalised to `[0, 2π)` radians. The other elements are passed through.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if `mu`, `dt` or any element is NaN or infinite.
/// * [`FalakError::InvalidParameter`] if the orbit is not elliptical
///   (e < 0 or e ≥ 1), or `mu` / the semi-major axis is not positive.
/// * Any error from the Kepler-equation solver.
#[must_use = "returns the propagated orbital elements"]
#[instrument(level = "trace", skip(elements))]
pub fn kepler(
    elements: &crate::orbit::OrbitalElements,
    mu: f64,
    dt: f64,
) -> Result<crate::orbit::OrbitalElements> {
    require_all_finite(&element_array(elements), "propagate::kepler: elements")?;
    require_finite(mu, "propagate::kepler: mu")?;
    require_finite(dt, "propagate::kepler: dt")?;
    if !(0.0..1.0).contains(&elements.eccentricity) {
        return Err(FalakError::InvalidParameter(
            format!(
                "two-body propagation requires elliptical orbit (0 <= e < 1), got e={}",
                elements.eccentricity
            )
            .into(),
        ));
    }

    let n = crate::kepler::mean_motion(elements.semi_major_axis, mu)?;

    // Current true anomaly → mean anomaly
    let m0 = crate::kepler::true_to_mean_anomaly(elements.true_anomaly, elements.eccentricity);

    // Advance mean anomaly
    let m_new = wrap_two_pi(m0 + n * dt);

    // Mean anomaly → true anomaly, reported in [0, 2π)
    let nu_new = wrap_two_pi(crate::kepler::mean_to_true_anomaly(
        m_new,
        elements.eccentricity,
    )?);

    crate::orbit::OrbitalElements::new(
        elements.semi_major_axis,
        elements.eccentricity,
        elements.inclination,
        elements.raan,
        elements.argument_of_periapsis,
        nu_new,
    )
}

/// Propagate an orbit analytically and return the state vector at time `dt`.
///
/// Convenience wrapper: propagates elements with [`kepler`], then converts to
/// a state vector (position in metres, velocity in m/s, inertial frame).
///
/// # Arguments
///
/// * `elements` — Initial orbital elements (elliptical only).
/// * `mu` — Gravitational parameter (m³/s²).
/// * `dt` — Time to propagate (seconds, may be negative).
///
/// # Errors
///
/// Same as [`kepler`]: [`FalakError::NonFinite`] for NaN/infinite inputs,
/// [`FalakError::InvalidParameter`] for non-elliptical orbits or non-positive
/// `mu`, and any Kepler-solver error.
#[must_use = "returns the propagated state vector"]
#[instrument(level = "trace", skip(elements))]
pub fn kepler_to_state(
    elements: &crate::orbit::OrbitalElements,
    mu: f64,
    dt: f64,
) -> Result<StateVector> {
    let new_elements = kepler(elements, mu, dt)?;
    crate::kepler::elements_to_state(&new_elements, mu)
}

// ── Cowell's method (perturbed propagation) ───────────────────────────────

/// Perturbation acceleration function signature.
///
/// # Parameters
///
/// * `position` — Satellite position `[x, y, z]` in ECI (metres)
/// * `velocity` — Satellite velocity `[vx, vy, vz]` in ECI (m/s)
/// * `time` — Elapsed time since propagation start (seconds; negative when
///   propagating backward)
///
/// # Returns
///
/// Perturbation acceleration `[ax, ay, az]` in m/s². This is added to the
/// two-body gravitational acceleration during numerical integration.
pub type PerturbationFn = dyn Fn([f64; 3], [f64; 3], f64) -> [f64; 3];

/// Propagate a state vector with perturbations using Cowell's method (RK4).
///
/// Directly integrates the equations of motion:
/// - dx/dt = v
/// - dv/dt = −μr/|r|³ + a_perturb(r, v, t)
///
/// Uses fixed RK4 steps of `dt`; the final step is shortened so that the
/// integration ends exactly at `total_time`.
///
/// # Arguments
///
/// * `state` — Initial state vector (position in m, velocity in m/s).
/// * `mu` — Central body gravitational parameter (m³/s²).
/// * `total_time` — Total propagation time (seconds). Negative values
///   propagate backward in time; zero returns the initial state.
/// * `dt` — Integration step size (seconds, positive; the step direction
///   follows the sign of `total_time`).
/// * `perturbation` — Optional perturbation acceleration function (m/s²).
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if `mu`, `total_time`, `dt` or any state
///   component is NaN or infinite.
/// * [`FalakError::InvalidParameter`] if `mu` or `dt` is not positive, or if
///   `|total_time| / dt` exceeds 2⁵³ steps.
/// * [`FalakError::MathError`] if the integration produces a non-finite state
///   (e.g. a perturbation returned NaN).
#[must_use = "returns the propagated state vector"]
#[instrument(level = "debug", skip(state, perturbation))]
pub fn cowell(
    state: &StateVector,
    mu: f64,
    total_time: f64,
    dt: f64,
    perturbation: Option<&PerturbationFn>,
) -> Result<StateVector> {
    validate_mu(mu, "propagate::cowell")?;
    require_all_finite(&state.position, "propagate::cowell: state.position")?;
    require_all_finite(&state.velocity, "propagate::cowell: state.velocity")?;
    let (n_steps, h) = plan_fixed_steps(total_time, dt, "propagate::cowell")?;

    let mut pos = state.position;
    let mut vel = state.velocity;

    for k in 0..n_steps {
        let (t0, t1) = step_bounds(k, n_steps, h, total_time);
        rk4_step(&mut pos, &mut vel, mu, t0, t1 - t0, perturbation);
    }

    finite_state(pos, vel, "propagate::cowell")
}

/// Single RK4 step for the two-body + perturbation ODE.
fn rk4_step(
    pos: &mut [f64; 3],
    vel: &mut [f64; 3],
    mu: f64,
    t: f64,
    dt: f64,
    perturbation: Option<&PerturbationFn>,
) {
    let accel = |p: [f64; 3], v: [f64; 3], time: f64| -> [f64; 3] {
        let r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        let r = r2.sqrt();
        let r3 = r2 * r;
        let mu_r3 = if r3 > 1e-30 { mu / r3 } else { 0.0 };

        let mut a = [-mu_r3 * p[0], -mu_r3 * p[1], -mu_r3 * p[2]];

        if let Some(perturb) = perturbation {
            let ap = perturb(p, v, time);
            a[0] += ap[0];
            a[1] += ap[1];
            a[2] += ap[2];
        }
        a
    };

    // k1
    let k1v = accel(*pos, *vel, t);
    let k1x = *vel;

    // k2
    let p2 = axpy3(*pos, 0.5 * dt, k1x);
    let v2 = axpy3(*vel, 0.5 * dt, k1v);
    let k2v = accel(p2, v2, t + 0.5 * dt);
    let k2x = v2;

    // k3
    let p3 = axpy3(*pos, 0.5 * dt, k2x);
    let v3 = axpy3(*vel, 0.5 * dt, k2v);
    let k3v = accel(p3, v3, t + 0.5 * dt);
    let k3x = v3;

    // k4
    let p4 = axpy3(*pos, dt, k3x);
    let v4 = axpy3(*vel, dt, k3v);
    let k4v = accel(p4, v4, t + dt);
    let k4x = v4;

    // Combine
    let dt6 = dt / 6.0;
    for i in 0..3 {
        pos[i] += dt6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]);
        vel[i] += dt6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]);
    }
}

/// Propagate a state vector with two-body gravity only (no perturbations).
///
/// Numerically integrates the two-body problem with [`cowell`] (RK4). For
/// exact results without accumulated error, prefer [`kepler`] with analytic
/// propagation.
///
/// # Arguments
///
/// * `state` — Initial state (m, m/s).
/// * `mu` — Gravitational parameter (m³/s²).
/// * `total_time` — Propagation time (seconds, may be negative).
/// * `dt` — Positive integration step (seconds).
///
/// # Errors
///
/// Same as [`cowell`].
#[must_use = "returns the propagated state vector"]
#[instrument(level = "debug", skip(state))]
pub fn two_body(state: &StateVector, mu: f64, total_time: f64, dt: f64) -> Result<StateVector> {
    cowell(state, mu, total_time, dt, None)
}

// ── Encke's method ────────────────────────────────────────────────────────

/// Encke deviation acceleration δr̈ (m/s²), Battin's formulation.
///
/// With reference (osculating two-body) position ρ, deviation δr and actual
/// position r = ρ + δr:
///
/// δr̈ = a_p(r, v, t) − (μ/ρ³)·[δr + f(q)·r],
///
/// where q = δr·(δr − 2r)/r² (so that ρ²/r² = 1 + q) and
/// f(q) = (1+q)^{3/2} − 1 = q(3 + 3q + q²)/(1 + (1+q)^{3/2}), which avoids the
/// cancellation in the equivalent −μr/r³ + μρ/ρ³ (Battin, *An Introduction to
/// the Mathematics and Methods of Astrodynamics*, §9.3).
fn encke_deviation_accel(
    reference: &StateVector,
    dr: [f64; 3],
    dv: [f64; 3],
    mu: f64,
    t: f64,
    perturbation: &PerturbationFn,
) -> [f64; 3] {
    let rho = reference.position;
    let r = add3(rho, dr);
    let v = add3(reference.velocity, dv);

    let r_sq = dot3(r, r);
    let q = dot3(dr, axpy3(dr, -2.0, r)) / r_sq;
    let fq = q * (3.0 + 3.0 * q + q * q) / (1.0 + (1.0 + q).sqrt().powi(3));

    let rho_sq = dot3(rho, rho);
    let mu_rho3 = mu / (rho_sq * rho_sq.sqrt());

    let ap = perturbation(r, v, t);
    std::array::from_fn(|k| ap[k] - mu_rho3 * (dr[k] + fq * r[k]))
}

/// Propagate using Encke's method: integrate the deviation from a reference
/// two-body orbit.
///
/// More accurate than Cowell for nearly-Keplerian orbits because the integrator
/// handles only the small perturbation deviation, not the full gravity field.
/// The reference orbit is the osculating two-body orbit at the start epoch,
/// propagated analytically with [`kepler_to_state`]; the deviation obeys
/// Battin's form of Encke's equation, δr̈ = a_p − (μ/ρ³)[δr + f(q)·r], and is
/// integrated with fixed RK4 steps (no rectification). The final step is
/// shortened so that the integration ends exactly at `total_time`.
///
/// # Arguments
///
/// * `elements` — Initial orbital elements (elliptical only; metres, radians).
/// * `mu` — Central body gravitational parameter (m³/s²).
/// * `total_time` — Propagation time (seconds). Negative values propagate
///   backward in time; zero returns the initial state.
/// * `dt` — Integration step size (seconds, positive; the step direction
///   follows the sign of `total_time`).
/// * `perturbation` — Perturbation acceleration function (m/s²).
///
/// # Returns
///
/// The state vector (position in m, velocity in m/s) at `total_time`.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if `mu`, `total_time`, `dt` or any element is
///   NaN or infinite.
/// * [`FalakError::InvalidParameter`] if the elements are not elliptical,
///   `mu` or `dt` is not positive, or `|total_time| / dt` exceeds 2⁵³ steps.
/// * Any error from propagating the reference orbit (e.g. a Kepler-solver
///   failure) — the reference state is never silently substituted.
/// * [`FalakError::MathError`] if the integration produces a non-finite state.
#[must_use = "returns the propagated state vector"]
#[instrument(level = "debug", skip(elements, perturbation))]
pub fn encke(
    elements: &crate::orbit::OrbitalElements,
    mu: f64,
    total_time: f64,
    dt: f64,
    perturbation: &PerturbationFn,
) -> Result<StateVector> {
    validate_mu(mu, "propagate::encke")?;
    let (n_steps, h) = plan_fixed_steps(total_time, dt, "propagate::encke")?;
    require_all_finite(&element_array(elements), "propagate::encke: elements")?;
    if !(0.0..1.0).contains(&elements.eccentricity) {
        return Err(FalakError::InvalidParameter(
            "Encke's method requires elliptical reference orbit".into(),
        ));
    }

    // Deviation from reference: δr, δv
    let mut dr = [0.0; 3];
    let mut dv = [0.0; 3];

    // Reference state at the start of the current step (also validates the
    // elements).
    let mut ref_start = kepler_to_state(elements, mu, 0.0)?;

    for k in 0..n_steps {
        let (t0, t1) = step_bounds(k, n_steps, h, total_time);
        let step = t1 - t0;
        let half = 0.5 * step;
        let t_mid = t0 + half;

        let ref_mid = kepler_to_state(elements, mu, t_mid)?;
        let ref_end = kepler_to_state(elements, mu, t1)?;

        let k1x = dv;
        let k1v = encke_deviation_accel(&ref_start, dr, dv, mu, t0, perturbation);

        let dr2 = axpy3(dr, half, k1x);
        let dv2 = axpy3(dv, half, k1v);
        let k2x = dv2;
        let k2v = encke_deviation_accel(&ref_mid, dr2, dv2, mu, t_mid, perturbation);

        let dr3 = axpy3(dr, half, k2x);
        let dv3 = axpy3(dv, half, k2v);
        let k3x = dv3;
        let k3v = encke_deviation_accel(&ref_mid, dr3, dv3, mu, t_mid, perturbation);

        let dr4 = axpy3(dr, step, k3x);
        let dv4 = axpy3(dv, step, k3v);
        let k4x = dv4;
        let k4v = encke_deviation_accel(&ref_end, dr4, dv4, mu, t1, perturbation);

        let dt6 = step / 6.0;
        for i in 0..3 {
            dr[i] += dt6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]);
            dv[i] += dt6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]);
        }

        ref_start = ref_end;
    }

    // `ref_start` is now the reference state at `total_time`.
    finite_state(
        add3(ref_start.position, dr),
        add3(ref_start.velocity, dv),
        "propagate::encke",
    )
}

// ── Mean elements (Brouwer J2 theory) ────────────────────────────────────

/// Mean orbital elements with the J2 short-period variations removed.
///
/// Produced by [`osculating_to_mean`] (first-order Brouwer–Lyddane
/// short-period transformation) and advanced by [`propagate_mean_elements`].
/// These elements are averaged over the orbital period only: they still
/// contain the secular J2 drift and the (slow, O(J2·e)) long-period J2
/// terms, but not the once- and twice-per-revolution oscillations.
///
/// For near-circular orbits the argument of periapsis and mean anomaly are
/// individually ill-defined; their sum (the mean argument of latitude) is
/// well-defined. For near-equatorial orbits the same holds for the RAAN.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct MeanElements {
    /// Mean semi-major axis (m).
    pub semi_major_axis: f64,
    /// Mean eccentricity (dimensionless, 0 ≤ e < 1).
    pub eccentricity: f64,
    /// Mean inclination (radians, 0..π).
    pub inclination: f64,
    /// Mean RAAN (radians).
    pub raan: f64,
    /// Mean argument of periapsis (radians).
    pub argument_of_periapsis: f64,
    /// Mean anomaly (radians).
    pub mean_anomaly: f64,
}

/// Shared validation for mean-element sets.
fn validate_mean_fields(
    semi_major_axis: f64,
    eccentricity: f64,
    inclination: f64,
    raan: f64,
    argument_of_periapsis: f64,
    mean_anomaly: f64,
    context: &'static str,
) -> Result<()> {
    require_all_finite(
        &[
            semi_major_axis,
            eccentricity,
            inclination,
            raan,
            argument_of_periapsis,
            mean_anomaly,
        ],
        context,
    )?;
    if semi_major_axis <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{context}: semi-major axis must be positive, got {semi_major_axis}").into(),
        ));
    }
    if !(0.0..1.0).contains(&eccentricity) {
        return Err(FalakError::InvalidParameter(
            format!("{context}: eccentricity must be in [0, 1), got {eccentricity}").into(),
        ));
    }
    if !(0.0..=PI).contains(&inclination) {
        return Err(FalakError::InvalidParameter(
            format!("{context}: inclination must be in [0, pi], got {inclination}").into(),
        ));
    }
    Ok(())
}

impl MeanElements {
    /// Create a validated set of mean orbital elements.
    ///
    /// Needed by downstream crates to call [`propagate_mean_elements`] with
    /// their own mean elements (the struct is `#[non_exhaustive]`). Angles are
    /// stored as given (not normalised).
    ///
    /// # Arguments
    ///
    /// * `semi_major_axis` — Mean semi-major axis (m), positive.
    /// * `eccentricity` — Mean eccentricity, in `[0, 1)`.
    /// * `inclination` — Mean inclination (radians), in `[0, π]`.
    /// * `raan` — Mean right ascension of the ascending node (radians).
    /// * `argument_of_periapsis` — Mean argument of periapsis (radians).
    /// * `mean_anomaly` — Mean mean anomaly (radians).
    ///
    /// # Errors
    ///
    /// * [`FalakError::NonFinite`] if any value is NaN or infinite.
    /// * [`FalakError::InvalidParameter`] if `semi_major_axis ≤ 0`,
    ///   `eccentricity` is outside `[0, 1)`, or `inclination` is outside `[0, π]`.
    #[must_use = "returns the validated mean elements"]
    #[instrument(level = "trace")]
    pub fn new(
        semi_major_axis: f64,
        eccentricity: f64,
        inclination: f64,
        raan: f64,
        argument_of_periapsis: f64,
        mean_anomaly: f64,
    ) -> Result<Self> {
        validate_mean_fields(
            semi_major_axis,
            eccentricity,
            inclination,
            raan,
            argument_of_periapsis,
            mean_anomaly,
            "MeanElements::new",
        )?;
        Ok(Self {
            semi_major_axis,
            eccentricity,
            inclination,
            raan,
            argument_of_periapsis,
            mean_anomaly,
        })
    }
}

/// Element set `[a, e, i, Ω, ω, M]` (metres, –, radians …).
type ElementArray = [f64; 6];

/// First-order Brouwer–Lyddane J2 **short-period** map between mean and
/// osculating elements.
///
/// Schaub & Junkins, *Analytical Mechanics of Space Systems*, Appendix F
/// (eqs. F.1–F.22, after Brouwer 1959 with Lyddane's 1963 non-singular
/// recombination), keeping only the short-period terms (the long-period
/// sin 2ω / cos 2ω terms of F.8, F.10–F.13 are omitted) and applying the
/// known correction to F.11: the mean-longitude correction includes
/// −e/(η(1+η))·(e δM)_short-period (also applied by AVS Lab's Basilisk; it
/// removes an O(e·J2) short-period residual in ω + M — verified against
/// numerically integrated J2 motion in the tests).
///
/// `sign = +1.0` maps mean → osculating; `sign = −1.0` maps osculating → mean
/// (the map evaluated at the input elements with γ₂ → −γ₂). Inputs: `a` and
/// `r_body` in the same length unit, angles in radians, `true_anomaly` is
/// the input element set's true anomaly. Output angles are normalised to
/// `[0, 2π)` and the inclination to `[0, π]`; the output carries the mean
/// anomaly (not the true anomaly).
#[allow(clippy::too_many_arguments, clippy::many_single_char_names)]
fn brouwer_lyddane_short_period(
    a: f64,
    e: f64,
    i: f64,
    raan: f64,
    argp: f64,
    true_anomaly: f64,
    j2: f64,
    r_body: f64,
    sign: f64,
) -> ElementArray {
    // Reflection across the x–z plane (i → π − i, Ω → −Ω, ω and ν unchanged)
    // is a symmetry of the J2 problem. Working with i ≤ π/2 keeps the
    // sin(i/2) recovery below well conditioned for retrograde orbits.
    let retrograde = i > FRAC_PI_2;
    let (i, raan) = if retrograde {
        (PI - i, -raan)
    } else {
        (i, raan)
    };

    // Put ν, E and M on the same branch so that ν − M is the small
    // equation of the centre.
    let f = wrap_pi(true_anomaly);
    let (sf_half, cf_half) = (0.5 * f).sin_cos();
    let ecc_anom = 2.0 * ((1.0 - e).sqrt() * sf_half).atan2((1.0 + e).sqrt() * cf_half);
    let m = ecc_anom - e * ecc_anom.sin();

    let eta2 = 1.0 - e * e;
    let eta = eta2.sqrt();
    let eta3 = eta2 * eta;
    let eta6 = eta3 * eta3;

    let gamma2 = sign * 0.5 * j2 * (r_body / a) * (r_body / a); // F.1/F.2
    let gamma2p = gamma2 / (eta2 * eta2); // F.3

    let (sf, cf) = f.sin_cos();
    let a_r = (1.0 + e * cf) / eta2; // a/r, F.6
    let a_r3 = a_r * a_r * a_r;
    let are2 = a_r * a_r * eta2; // (a/r)² η²

    let (sin_i, cos_i) = i.sin_cos();
    let c2 = cos_i * cos_i;
    let s2 = sin_i * sin_i;

    let two_w = 2.0 * argp;
    let (s_w1, c_w1) = (two_w + f).sin_cos(); // 2ω + ν
    let (s_w2, c_w2) = (two_w + 2.0 * f).sin_cos(); // 2ω + 2ν
    let (s_w3, c_w3) = (two_w + 3.0 * f).sin_cos(); // 2ω + 3ν

    // Semi-major axis (F.7)
    let a_new = a + a * gamma2 * ((3.0 * c2 - 1.0) * (a_r3 - 1.0 / eta3) + 3.0 * s2 * a_r3 * c_w2);

    // Eccentricity (F.9, short-period part). The cubic in cos ν equals
    // ((1 + e cos ν)³ − 1)/e, written so that it stays regular at e = 0.
    let cubic = 3.0 * cf + 3.0 * e * cf * cf + e * e * cf * cf * cf;
    let de = 0.5
        * eta2
        * (gamma2 / eta6
            * ((3.0 * c2 - 1.0) * (e * eta + e / (1.0 + eta) + cubic)
                + 3.0 * s2 * (e + cubic) * c_w2)
            - gamma2p * s2 * (3.0 * c_w1 + c_w3));

    // Inclination (F.10, short-period part)
    let di = 0.5 * gamma2p * cos_i * sin_i * (3.0 * c_w2 + 3.0 * e * c_w1 + e * c_w3);

    // ν − M + e sin ν and the common trigonometric group of F.11/F.13
    let centre = f - m + e * sf;
    let trig = 3.0 * s_w2 + 3.0 * e * s_w1 + e * s_w3;

    // RAAN (F.13, short-period part)
    let draan = -0.5 * gamma2p * cos_i * (6.0 * centre - trig);

    // e·δM (F.12, short-period part)
    let e_dm = -0.25
        * gamma2p
        * eta3
        * (2.0 * (3.0 * c2 - 1.0) * (are2 + a_r + 1.0) * sf
            + 3.0 * s2 * ((-are2 - a_r + 1.0) * s_w1 + (are2 + a_r + 1.0 / 3.0) * s_w3));

    // Mean longitude M + ω + Ω (F.11, short-period part, corrected)
    let lambda = m
        + argp
        + raan
        + 0.25 * gamma2p * (-6.0 * (1.0 - 5.0 * c2) * centre + (3.0 - 5.0 * c2) * trig)
        + draan
        - e / (eta * (1.0 + eta)) * e_dm;

    // Lyddane recombination for (e, M) (F.14–F.17)
    let (sm, cm) = m.sin_cos();
    let e_plus = e + de;
    let d1 = e_plus * sm + e_dm * cm;
    let d2 = e_plus * cm - e_dm * sm;
    let m_new = d1.atan2(d2);
    let e_new = d1.hypot(d2);

    // … and for (i, Ω) (F.18–F.21)
    let (sh, ch) = (0.5 * i).sin_cos();
    let (so, co) = raan.sin_cos();
    let s_half = sh + 0.5 * ch * di;
    let d3 = s_half * so + sh * draan * co;
    let d4 = s_half * co - sh * draan * so;
    let raan_new = d3.atan2(d4);
    let i_new = 2.0 * d3.hypot(d4).min(1.0).asin();

    // F.22
    let argp_new = lambda - m_new - raan_new;

    let (i_out, raan_out) = if retrograde {
        (PI - i_new, -raan_new)
    } else {
        (i_new, raan_new)
    };

    [
        a_new,
        e_new,
        i_out,
        wrap_two_pi(raan_out),
        wrap_two_pi(argp_new),
        wrap_two_pi(m_new),
    ]
}

/// Convert osculating orbital elements to mean elements by removing the
/// first-order J2 short-period variations (Brouwer–Lyddane).
///
/// Implements the short-period part of Brouwer's (1959) first-order J2 theory
/// in Lyddane's (1963) form, as tabulated in Schaub & Junkins, *Analytical
/// Mechanics of Space Systems*, Appendix F, with the known correction to
/// eq. F.11 (the mean-longitude correction gains a −e/(η(1+η))·(e δM)
/// short-period term; without it ω + M keeps an O(e·J2) short-period
/// residual). Following that reference, the osculating → mean direction
/// evaluates the mean → osculating map at the osculating elements with
/// γ₂ = (J2/2)(R/a)² replaced by −γ₂.
///
/// **Terms included:** every first-order (O(J2)) short-period term in a, e, i,
/// Ω, ω and M. **Not included:** the long-period terms (proportional to
/// sin 2ω / cos 2ω, singular at the critical inclination 63.4°) and all
/// second-order terms. The result is therefore averaged over the orbital
/// period only — it retains secular drift and the slow long-period J2
/// variations — which is the input [`propagate_mean_elements`] expects.
///
/// **Accuracy:** residual short-period content is O(J2²). Against an RK4
/// integration of the J2 problem over three orbits, the peak-to-peak spread of
/// the returned elements is, for a = 8000 km, e = 0.1, i = 50°:
/// a ≈ 10.5 m (osculating 12.3 km), e ≈ 7×10⁻⁷ (1.2×10⁻³), i ≈ 3.4×10⁻⁷ rad
/// (5.7×10⁻⁴ rad); for a Molniya orbit (26 560 km, e = 0.7, i = 63.4°)
/// a ≈ 280 m (osculating 104 km). The first-order theory degrades as
/// γ₂/(1−e²)² grows, i.e. for e → 1 or periapsis near the body.
///
/// **Singular geometries:** Lyddane's recombination keeps the result finite
/// for e = 0 and i = 0 (the mean eccentricity is ≥ 0 by construction).
/// For near-circular orbits the mean ω and M are individually ill-defined
/// (only ω + M is meaningful); for near-equatorial orbits likewise Ω.
/// Retrograde orbits are handled through the i → π − i, Ω → −Ω symmetry.
///
/// # Arguments
///
/// * `osc` — Osculating orbital elements (elliptical; metres, radians)
/// * `mu` — Gravitational parameter (m³/s²); validated, but the first-order
///   short-period map does not depend on it
/// * `j2` — J2 zonal harmonic coefficient (dimensionless)
/// * `r_body` — Central body equatorial radius (m)
///
/// # Returns
///
/// Mean elements with semi-major axis in metres and angles in radians; Ω, ω
/// and M normalised to `[0, 2π)`, inclination in `[0, π]`.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if any element, `mu`, `j2` or `r_body` is NaN
///   or infinite.
/// * [`FalakError::InvalidParameter`] if the orbit is not elliptical
///   (e outside `[0, 1)`), the semi-major axis, `mu` or `r_body` is not
///   positive, or the inclination is outside `[0, π]`.
/// * [`FalakError::MathError`] if the first-order theory breaks down (mean
///   semi-major axis ≤ 0 or mean eccentricity ≥ 1, e.g. for e → 1).
#[must_use = "returns the mean elements"]
#[instrument(level = "trace", skip(osc))]
pub fn osculating_to_mean(
    osc: &crate::orbit::OrbitalElements,
    mu: f64,
    j2: f64,
    r_body: f64,
) -> Result<MeanElements> {
    const CTX: &str = "propagate::osculating_to_mean";
    require_all_finite(&element_array(osc), CTX)?;
    require_all_finite(&[mu, j2, r_body], CTX)?;
    if !(0.0..1.0).contains(&osc.eccentricity) {
        return Err(FalakError::InvalidParameter(
            "osculating-to-mean conversion requires elliptical orbit".into(),
        ));
    }
    if mu <= 0.0 || r_body <= 0.0 || osc.semi_major_axis <= 0.0 {
        return Err(FalakError::InvalidParameter(
            "mu, r_body and the semi-major axis must be positive".into(),
        ));
    }
    if !(0.0..=PI).contains(&osc.inclination) {
        return Err(FalakError::InvalidParameter(
            format!("inclination must be in [0, pi], got {}", osc.inclination).into(),
        ));
    }

    let [a, e, i, raan, argp, m] = brouwer_lyddane_short_period(
        osc.semi_major_axis,
        osc.eccentricity,
        osc.inclination,
        osc.raan,
        osc.argument_of_periapsis,
        osc.true_anomaly,
        j2,
        r_body,
        -1.0,
    );

    if !(a.is_finite() && a > 0.0 && e.is_finite() && e < 1.0)
        || ![i, raan, argp, m].iter().all(|x| x.is_finite())
    {
        return Err(FalakError::MathError(
            format!(
                "{CTX}: first-order J2 theory not applicable (mean a={a}, e={e}); \
                 J2 correction is too large for this orbit"
            )
            .into(),
        ));
    }

    Ok(MeanElements {
        semi_major_axis: a,
        eccentricity: e,
        inclination: i,
        raan,
        argument_of_periapsis: argp,
        mean_anomaly: m,
    })
}

/// Propagate mean elements forward in time using first-order secular J2 rates.
///
/// This is much faster than numerical integration and accurate for
/// long-term prediction (days to months) when only J2 effects matter.
/// With n = √(μ/a³), p = a(1 − e²), η = √(1 − e²) (Vallado, eqs. 9-41;
/// Brouwer 1959):
///
/// - dΩ/dt = −(3/2) n J2 (R/p)² cos i
/// - dω/dt = (3/2) n J2 (R/p)² (2 − (5/2) sin² i)
/// - dM/dt = n [1 + (3/2) J2 (R/p)² η (1 − (3/2) sin² i)]
///
/// a, e and i are constant at this order; long-period terms are not modelled.
///
/// # Arguments
///
/// * `mean` — Mean orbital elements (e.g. from [`osculating_to_mean`]; metres, radians)
/// * `mu` — Gravitational parameter (m³/s²)
/// * `j2` — J2 coefficient (dimensionless)
/// * `r_body` — Body equatorial radius (m)
/// * `dt` — Time to propagate (seconds, may be negative)
///
/// # Returns
///
/// Propagated mean elements; Ω, ω and M normalised to `[0, 2π)` radians.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if any element, `mu`, `j2`, `r_body` or `dt` is
///   NaN or infinite.
/// * [`FalakError::InvalidParameter`] if the semi-major axis, `mu` or `r_body`
///   is not positive, the eccentricity is outside `[0, 1)`, or the
///   inclination is outside `[0, π]`.
#[must_use = "returns the propagated mean elements"]
#[instrument(level = "trace", skip(mean))]
pub fn propagate_mean_elements(
    mean: &MeanElements,
    mu: f64,
    j2: f64,
    r_body: f64,
    dt: f64,
) -> Result<MeanElements> {
    const CTX: &str = "propagate::propagate_mean_elements";
    validate_mean_fields(
        mean.semi_major_axis,
        mean.eccentricity,
        mean.inclination,
        mean.raan,
        mean.argument_of_periapsis,
        mean.mean_anomaly,
        CTX,
    )?;
    require_all_finite(&[mu, j2, r_body, dt], CTX)?;
    if mu <= 0.0 || r_body <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{CTX}: mu and r_body must be positive").into(),
        ));
    }

    let a = mean.semi_major_axis;
    let e = mean.eccentricity;
    let i = mean.inclination;

    let n = (mu / (a * a * a)).sqrt(); // mean motion (rad/s)
    let eta2 = 1.0 - e * e;
    let eta = eta2.sqrt();
    let p = a * eta2;
    let ratio = r_body / p;
    let k = 1.5 * n * j2 * ratio * ratio; // (3/2) n J2 (R/p)²
    let (sin_i, cos_i) = i.sin_cos();
    let sin2_i = sin_i * sin_i;

    // Secular rates (Brouwer first-order), rad/s
    let d_raan = -k * cos_i;
    let d_omega = k * (2.0 - 2.5 * sin2_i);
    let d_m = n + k * eta * (1.0 - 1.5 * sin2_i);

    Ok(MeanElements {
        semi_major_axis: a, // a is constant under J2 secular
        eccentricity: e,    // e is constant under J2 secular (first order)
        inclination: i,     // i is constant under J2 secular (first order)
        raan: wrap_two_pi(mean.raan + d_raan * dt),
        argument_of_periapsis: wrap_two_pi(mean.argument_of_periapsis + d_omega * dt),
        mean_anomaly: wrap_two_pi(mean.mean_anomaly + d_m * dt),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU_EARTH: f64 = 3.986_004_418e14;

    fn leo_elements() -> crate::orbit::OrbitalElements {
        crate::orbit::OrbitalElements::new(7e6, 0.01, 0.5, 1.0, 0.5, 0.0).unwrap()
    }

    fn leo_state() -> StateVector {
        crate::kepler::elements_to_state(&leo_elements(), MU_EARTH).unwrap()
    }

    // ── Kepler propagation ───────────────────────────────────────────

    #[test]
    fn kepler_full_period() {
        let elem = leo_elements();
        let period = crate::kepler::orbital_period(elem.semi_major_axis, MU_EARTH).unwrap();
        let prop = kepler(&elem, MU_EARTH, period).unwrap();

        // After one full period, true anomaly should return to start
        let diff = (prop.true_anomaly - elem.true_anomaly).rem_euclid(TAU);
        let diff = diff.min(TAU - diff);
        assert!(diff < 1e-8, "true anomaly drift: {diff}");

        // All other elements should be unchanged
        assert!((prop.semi_major_axis - elem.semi_major_axis).abs() < 1e-6);
        assert!((prop.eccentricity - elem.eccentricity).abs() < 1e-12);
    }

    #[test]
    fn kepler_half_period() {
        let elem = crate::orbit::OrbitalElements::new(7e6, 0.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        let period = crate::kepler::orbital_period(7e6, MU_EARTH).unwrap();
        let prop = kepler(&elem, MU_EARTH, period / 2.0).unwrap();

        // Circular orbit: half period → ν ≈ π
        assert!(
            (prop.true_anomaly - std::f64::consts::PI).abs() < 1e-6,
            "half period ν: {}",
            prop.true_anomaly
        );
    }

    #[test]
    fn kepler_backward() {
        let elem = leo_elements();
        let period = crate::kepler::orbital_period(elem.semi_major_axis, MU_EARTH).unwrap();

        // Forward then backward should return to start
        let fwd = kepler(&elem, MU_EARTH, period * 0.3).unwrap();
        let back = kepler(&fwd, MU_EARTH, -period * 0.3).unwrap();

        let diff = (back.true_anomaly - elem.true_anomaly).rem_euclid(TAU);
        let diff = diff.min(TAU - diff);
        assert!(diff < 1e-8, "forward+backward drift: {diff}");
    }

    #[test]
    fn kepler_to_state_roundtrip() {
        let elem = leo_elements();
        let state = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
        let state2 = kepler_to_state(&elem, MU_EARTH, 0.0).unwrap();

        for i in 0..3 {
            assert!(
                (state.position[i] - state2.position[i]).abs() < 1e-4,
                "position[{i}]: {} vs {}",
                state.position[i],
                state2.position[i]
            );
        }
    }

    #[test]
    fn kepler_hyperbolic_rejected() {
        let hyp = crate::orbit::OrbitalElements::new(-1e7, 1.5, 0.0, 0.0, 0.0, 0.5).unwrap();
        assert!(kepler(&hyp, MU_EARTH, 100.0).is_err());
    }

    // ── Cowell propagation ───────────────────────────────────────────

    #[test]
    fn cowell_two_body_orbit() {
        let state = leo_state();
        let period = crate::kepler::orbital_period(7e6, MU_EARTH).unwrap();

        let result = cowell(&state, MU_EARTH, period, 10.0, None).unwrap();

        // Should return near start position
        let dr = [
            result.position[0] - state.position[0],
            result.position[1] - state.position[1],
            result.position[2] - state.position[2],
        ];
        let dr_mag = (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]).sqrt();
        let frac = dr_mag / 7e6;
        assert!(frac < 0.001, "Cowell orbit closure: {frac:.6}");
    }

    #[test]
    fn cowell_with_j2() {
        let state = leo_state();

        // Propagate with J2 perturbation
        let j2_perturb = |pos: [f64; 3], _vel: [f64; 3], _t: f64| -> [f64; 3] {
            crate::perturbation::j2_acceleration(
                pos,
                MU_EARTH,
                crate::perturbation::J2_EARTH,
                crate::perturbation::R_EARTH,
            )
        };

        let result = cowell(&state, MU_EARTH, 1000.0, 10.0, Some(&j2_perturb)).unwrap();

        // Orbit should still be roughly the same radius (J2 doesn't change energy much)
        let r =
            (result.position[0].powi(2) + result.position[1].powi(2) + result.position[2].powi(2))
                .sqrt();
        assert!(
            (r - 7e6).abs() / 7e6 < 0.01,
            "J2 perturbed orbit radius: {r}"
        );
    }

    #[test]
    fn cowell_matches_kepler_unperturbed() {
        let elem = leo_elements();
        let state = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
        let dt_prop = 500.0;

        // Analytic Kepler propagation
        let kepler_state = kepler_to_state(&elem, MU_EARTH, dt_prop).unwrap();

        // Numerical Cowell propagation (no perturbations)
        let cowell_state = cowell(&state, MU_EARTH, dt_prop, 1.0, None).unwrap();

        // Should agree closely
        for i in 0..3 {
            let diff = (kepler_state.position[i] - cowell_state.position[i]).abs();
            assert!(
                diff < 100.0, // within 100m over 500s
                "position[{i}] diff: {diff}"
            );
        }
    }

    #[test]
    fn two_body_convenience() {
        let state = leo_state();
        let result = two_body(&state, MU_EARTH, 100.0, 10.0).unwrap();
        let r =
            (result.position[0].powi(2) + result.position[1].powi(2) + result.position[2].powi(2))
                .sqrt();
        // e=0.01 → radius varies by ±1% from SMA, so allow 2%
        assert!((r - 7e6).abs() / 7e6 < 0.02, "orbit radius: {r}");
    }

    #[test]
    fn cowell_invalid() {
        let state = leo_state();
        assert!(cowell(&state, -1.0, 100.0, 10.0, None).is_err());
        assert!(cowell(&state, MU_EARTH, 100.0, -1.0, None).is_err());
    }

    // ── Encke propagation ────────────────────────────────────────────

    #[test]
    fn encke_matches_cowell_j2() {
        let elem = leo_elements();
        let state = leo_state();
        let dt_prop = 500.0;

        let j2_perturb = |pos: [f64; 3], _vel: [f64; 3], _t: f64| -> [f64; 3] {
            crate::perturbation::j2_acceleration(
                pos,
                MU_EARTH,
                crate::perturbation::J2_EARTH,
                crate::perturbation::R_EARTH,
            )
        };

        let cowell_result = cowell(&state, MU_EARTH, dt_prop, 1.0, Some(&j2_perturb)).unwrap();
        let encke_result = encke(&elem, MU_EARTH, dt_prop, 1.0, &j2_perturb).unwrap();

        // Should agree within ~1 km over 500s with J2
        for i in 0..3 {
            let diff = (cowell_result.position[i] - encke_result.position[i]).abs();
            assert!(diff < 1000.0, "position[{i}] diff: {diff} m");
        }
    }

    #[test]
    fn encke_high_eccentricity() {
        // Molniya-like orbit: high eccentricity (e=0.74), verify Encke stays stable
        let elem = crate::orbit::OrbitalElements::new(26_560e3, 0.74, 1.1, 0.0, 4.7, 0.0).unwrap();
        let state = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();

        let j2_perturb = |pos: [f64; 3], _vel: [f64; 3], _t: f64| -> [f64; 3] {
            crate::perturbation::j2_acceleration(
                pos,
                MU_EARTH,
                crate::perturbation::J2_EARTH,
                crate::perturbation::R_EARTH,
            )
        };

        let dt_prop = 1000.0;

        let cowell_result = cowell(&state, MU_EARTH, dt_prop, 1.0, Some(&j2_perturb)).unwrap();
        let encke_result = encke(&elem, MU_EARTH, dt_prop, 1.0, &j2_perturb).unwrap();

        // Both should produce finite, physically reasonable results
        for i in 0..3 {
            assert!(
                cowell_result.position[i].is_finite(),
                "Cowell pos[{i}] is not finite"
            );
            assert!(
                encke_result.position[i].is_finite(),
                "Encke pos[{i}] is not finite"
            );
        }

        // Encke and Cowell should agree within ~5 km for high-e orbit over 1000s
        for i in 0..3 {
            let diff = (cowell_result.position[i] - encke_result.position[i]).abs();
            assert!(
                diff < 5000.0,
                "high-e position[{i}] Cowell vs Encke diff: {diff:.1} m"
            );
        }
    }

    #[test]
    fn encke_very_high_eccentricity() {
        // e=0.95 — near-parabolic, stress test for deviation tracking
        let elem = crate::orbit::OrbitalElements::new(40_000e3, 0.95, 0.5, 0.0, 0.0, 0.0).unwrap();

        let j2_perturb = |pos: [f64; 3], _vel: [f64; 3], _t: f64| -> [f64; 3] {
            crate::perturbation::j2_acceleration(
                pos,
                MU_EARTH,
                crate::perturbation::J2_EARTH,
                crate::perturbation::R_EARTH,
            )
        };

        // Short propagation to avoid periapsis passage instability
        let dt_prop = 500.0;
        let encke_result = encke(&elem, MU_EARTH, dt_prop, 1.0, &j2_perturb).unwrap();

        // Result should be finite and at a reasonable distance
        let r = (encke_result.position[0].powi(2)
            + encke_result.position[1].powi(2)
            + encke_result.position[2].powi(2))
        .sqrt();
        assert!(r.is_finite(), "result radius is not finite");
        assert!(
            r > 1e6 && r < 1e9,
            "high-e orbit radius should be reasonable, got {r:.0} m"
        );
    }

    #[test]
    fn encke_invalid() {
        let elem = leo_elements();
        let no_perturb = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [0.0; 3] };
        assert!(encke(&elem, -1.0, 100.0, 10.0, &no_perturb).is_err());
        assert!(encke(&elem, MU_EARTH, 100.0, -1.0, &no_perturb).is_err());
    }

    // ── Mean elements ───────────────────────────────────────────────────

    #[test]
    fn osculating_to_mean_preserves_scale() {
        let elem = leo_elements();
        let mean = osculating_to_mean(
            &elem,
            MU_EARTH,
            crate::perturbation::J2_EARTH,
            crate::perturbation::R_EARTH,
        )
        .unwrap();

        // Mean and osculating should differ by small J2 corrections
        let da = (mean.semi_major_axis - elem.semi_major_axis).abs();
        assert!(
            da < 5000.0, // < 5 km difference for LEO (J2 short-period is ~1-2 km)
            "mean-osc SMA difference = {da:.1} m"
        );

        let de = (mean.eccentricity - elem.eccentricity).abs();
        assert!(de < 0.01, "mean-osc ecc difference = {de:.6}");

        let di = (mean.inclination - elem.inclination).abs();
        assert!(di < 0.001, "mean-osc inc difference = {di:.6} rad");
    }

    #[test]
    fn mean_elements_secular_raan_drift() {
        let elem =
            crate::orbit::OrbitalElements::new(7e6, 0.001, 51.6_f64.to_radians(), 0.0, 0.0, 0.0)
                .unwrap();
        let mean = osculating_to_mean(
            &elem,
            MU_EARTH,
            crate::perturbation::J2_EARTH,
            crate::perturbation::R_EARTH,
        )
        .unwrap();

        // Propagate mean elements for 1 day
        let mean_1d = propagate_mean_elements(
            &mean,
            MU_EARTH,
            crate::perturbation::J2_EARTH,
            crate::perturbation::R_EARTH,
            86400.0,
        )
        .unwrap();

        // RAAN should drift (ISS-like orbit drifts ~5°/day westward)
        let mut raan_drift = mean_1d.raan - mean.raan;
        if raan_drift > std::f64::consts::PI {
            raan_drift -= TAU;
        }
        if raan_drift < -std::f64::consts::PI {
            raan_drift += TAU;
        }
        let raan_drift_deg = raan_drift.to_degrees();
        assert!(
            raan_drift_deg < -3.0 && raan_drift_deg > -7.0,
            "RAAN drift = {raan_drift_deg:.2}°/day, expected ~-5°"
        );

        // SMA, ecc, inc should be unchanged (secular J2)
        assert!(
            (mean_1d.semi_major_axis - mean.semi_major_axis).abs() < 1e-6,
            "SMA should be constant under secular J2"
        );
    }

    #[test]
    fn mean_elements_invalid() {
        let hyp = crate::orbit::OrbitalElements::new(-1e7, 1.5, 0.0, 0.0, 0.0, 0.5).unwrap();
        assert!(
            osculating_to_mean(
                &hyp,
                MU_EARTH,
                crate::perturbation::J2_EARTH,
                crate::perturbation::R_EARTH,
            )
            .is_err()
        );
    }

    // ── Shared helpers for the regression tests below ───────────────────

    use crate::perturbation::{J2_EARTH, R_EARTH};

    fn j2_only(pos: [f64; 3], _vel: [f64; 3], _t: f64) -> [f64; 3] {
        crate::perturbation::j2_acceleration(pos, MU_EARTH, J2_EARTH, R_EARTH)
    }

    fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    }

    fn spread(vals: &[f64]) -> f64 {
        let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
        max - min
    }

    /// Peak-to-peak of an angle series after unwrapping and removing the
    /// least-squares linear (secular) trend.
    fn detrended_spread(ts: &[f64], angles: &[f64]) -> f64 {
        let mut un = Vec::with_capacity(angles.len());
        for &x in angles {
            let next = match un.last() {
                None => x,
                Some(&prev) => prev + wrap_pi(x - prev),
            };
            un.push(next);
        }
        let n = ts.len() as f64;
        let mt = ts.iter().sum::<f64>() / n;
        let mv = un.iter().sum::<f64>() / n;
        let sxy: f64 = ts.iter().zip(&un).map(|(t, v)| (t - mt) * (v - mv)).sum();
        let sxx: f64 = ts.iter().map(|t| (t - mt).powi(2)).sum();
        let slope = sxy / sxx;
        let res: Vec<f64> = ts
            .iter()
            .zip(&un)
            .map(|(t, v)| v - mv - slope * (t - mt))
            .collect();
        spread(&res)
    }

    /// Integrate the J2 problem (Cowell RK4) and sample osculating and mean
    /// elements `[a, e, i, Ω, ω, M]` at evenly spaced epochs.
    #[allow(clippy::type_complexity)]
    fn sample_j2_orbit(
        elem: &crate::orbit::OrbitalElements,
        orbits: usize,
        samples_per_orbit: usize,
        substeps: f64,
    ) -> (Vec<f64>, Vec<[f64; 6]>, Vec<[f64; 6]>) {
        let period = crate::kepler::orbital_period(elem.semi_major_axis, MU_EARTH).unwrap();
        let h = period / samples_per_orbit as f64;
        let mut state = crate::kepler::elements_to_state(elem, MU_EARTH).unwrap();
        let (mut ts, mut osc, mut mean) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..=orbits * samples_per_orbit {
            if k > 0 {
                state = cowell(&state, MU_EARTH, h, h / substeps, Some(&j2_only)).unwrap();
            }
            let o = crate::kepler::state_to_elements(&state, MU_EARTH).unwrap();
            let m = osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            ts.push(k as f64 * h);
            osc.push([
                o.semi_major_axis,
                o.eccentricity,
                o.inclination,
                o.raan,
                o.argument_of_periapsis,
                crate::kepler::true_to_mean_anomaly(o.true_anomaly, o.eccentricity),
            ]);
            mean.push([
                m.semi_major_axis,
                m.eccentricity,
                m.inclination,
                m.raan,
                m.argument_of_periapsis,
                m.mean_anomaly,
            ]);
        }
        (ts, osc, mean)
    }

    /// Peak-to-peak spreads `[a, e, i, Ω (detrended), ω+M (detrended)]`.
    fn element_spreads(ts: &[f64], rows: &[[f64; 6]]) -> [f64; 5] {
        let col = |j: usize| rows.iter().map(|r| r[j]).collect::<Vec<_>>();
        let arg_lat: Vec<f64> = rows.iter().map(|r| r[4] + r[5]).collect();
        [
            spread(&col(0)),
            spread(&col(1)),
            spread(&col(2)),
            detrended_spread(ts, &col(3)),
            detrended_spread(ts, &arg_lat),
        ]
    }

    // ── Encke regression tests ──────────────────────────────────────────

    /// Battin's Encke term must use the actual position r = ρ + δr in
    /// f(q)·r. Compare one evaluation against the exact (cancellation-prone
    /// but fine at this size) difference −μr/r³ + μρ/ρ³.
    #[test]
    fn encke_deviation_accel_matches_exact_difference() {
        let no_perturb = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [0.0; 3] };
        let rho = [7.0e6, 0.0, 0.0];
        let reference = StateVector {
            position: rho,
            velocity: [0.0, 7.5e3, 0.0],
        };
        for dr in [
            [1e3, 0.0, 0.0],
            [10e3, 5e3, 0.0],
            [100e3, 50e3, 20e3],
            [0.0, 100e3, 0.0],
            [-30e3, 2e3, -70e3],
        ] {
            let got = encke_deviation_accel(&reference, dr, [0.0; 3], MU_EARTH, 0.0, &no_perturb);
            let r = add3(rho, dr);
            let rn3 = dot3(r, r).powf(1.5);
            let rho3 = dot3(rho, rho).powf(1.5);
            let exact: [f64; 3] =
                std::array::from_fn(|k| -MU_EARTH * r[k] / rn3 + MU_EARTH * rho[k] / rho3);
            let scale = dot3(exact, exact).sqrt();
            for k in 0..3 {
                assert!(
                    (got[k] - exact[k]).abs() <= 1e-10 * scale,
                    "dr={dr:?} component {k}: {} vs exact {}",
                    got[k],
                    exact[k]
                );
            }
        }
        // Reviewer's case: the old code (f(q)·ρ) gave [0.22336, −0.05811, −0.02324].
        let got = encke_deviation_accel(
            &reference,
            [100e3, 50e3, 20e3],
            [0.0; 3],
            MU_EARTH,
            0.0,
            &no_perturb,
        );
        let expected = [0.228_215_131_854, -0.055_679_491_285, -0.022_271_796_513];
        for k in 0..3 {
            assert!(
                (got[k] - expected[k]).abs() < 1e-9,
                "component {k}: {} vs {}",
                got[k],
                expected[k]
            );
        }
    }

    /// End-to-end: Encke (dt = 10 s) must track Cowell (dt = 2 s) with J2 over
    /// 6 h. With f(q)·ρ instead of f(q)·r the error was ≈ 90 km.
    #[test]
    fn encke_matches_cowell_j2_six_hours() {
        let elem = leo_elements();
        let state = leo_state();
        let t = 6.0 * 3600.0;
        let cow = cowell(&state, MU_EARTH, t, 2.0, Some(&j2_only)).unwrap();
        let enc = encke(&elem, MU_EARTH, t, 10.0, &j2_only).unwrap();
        let err = dist(cow.position, enc.position);
        assert!(err < 0.5, "Encke vs Cowell after 6 h: {err:.3} m");
        let verr = dist(cow.velocity, enc.velocity);
        assert!(verr < 1e-3, "velocity diff {verr:.3e} m/s");
    }

    /// Negative total_time propagates backward with the perturbation applied
    /// (it used to drop the perturbation and return the Kepler state).
    #[test]
    fn encke_backward_matches_cowell() {
        let elem = leo_elements();
        let state = leo_state();
        let t = -3600.0;
        let cow = cowell(&state, MU_EARTH, t, 1.0, Some(&j2_only)).unwrap();
        let enc = encke(&elem, MU_EARTH, t, 10.0, &j2_only).unwrap();
        let kep = kepler_to_state(&elem, MU_EARTH, t).unwrap();
        let err = dist(cow.position, enc.position);
        assert!(err < 0.1, "backward Encke vs Cowell: {err:.4} m");
        let j2_effect = dist(kep.position, enc.position);
        assert!(
            j2_effect > 1000.0,
            "J2 must act during backward propagation (deviation {j2_effect:.1} m)"
        );
    }

    #[test]
    fn encke_rejects_non_finite_inputs() {
        let elem = leo_elements();
        let f = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [0.0; 3] };
        for (t, dt) in [
            (f64::NAN, 10.0),
            (f64::INFINITY, 10.0),
            (100.0, f64::NAN),
            (100.0, f64::INFINITY),
        ] {
            assert!(
                matches!(
                    encke(&elem, MU_EARTH, t, dt, &f),
                    Err(FalakError::NonFinite { .. })
                ),
                "t={t}, dt={dt}"
            );
        }
        assert!(matches!(
            encke(&elem, f64::NAN, 100.0, 10.0, &f),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            encke(&elem, MU_EARTH, 100.0, 0.0, &f),
            Err(FalakError::InvalidParameter(_))
        ));
        let mut bad = leo_elements();
        bad.raan = f64::NAN;
        assert!(matches!(
            encke(&bad, MU_EARTH, 100.0, 10.0, &f),
            Err(FalakError::NonFinite { .. })
        ));
        // Zero time returns the initial state.
        let s0 = encke(&elem, MU_EARTH, 0.0, 10.0, &f).unwrap();
        assert!(dist(s0.position, leo_state().position) < 1e-6);
    }

    // ── Cowell / fixed-step loop regression tests ───────────────────────

    /// The loop runs a precomputed integer number of steps: 1000 s at 0.1 s is
    /// exactly 10 000 RK4 steps (4 force evaluations each). Accumulating
    /// `t += dt` used to add a sliver 10 001st step.
    #[test]
    fn cowell_step_count_exact() {
        // `PerturbationFn` is `dyn Fn + 'static`, so share the counter via Rc.
        let calls = std::rc::Rc::new(std::cell::Cell::new(0_u64));
        let counter = std::rc::Rc::clone(&calls);
        let counting = move |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] {
            counter.set(counter.get() + 1);
            [0.0; 3]
        };
        let _ = cowell(&leo_state(), MU_EARTH, 1000.0, 0.1, Some(&counting)).unwrap();
        assert_eq!(calls.get(), 40_000);

        calls.set(0);
        let _ = cowell(&leo_state(), MU_EARTH, 105.0, 10.0, Some(&counting)).unwrap();
        assert_eq!(calls.get(), 4 * 11, "10 full steps + 1 shortened step");
    }

    /// A non-multiple total time ends exactly at `total_time` (short final step)
    /// and agrees with the analytic Kepler solution.
    #[test]
    fn cowell_short_final_step_matches_kepler() {
        let elem = leo_elements();
        let state = leo_state();
        let t = 1234.5;
        let num = cowell(&state, MU_EARTH, t, 1.0, None).unwrap();
        let ana = kepler_to_state(&elem, MU_EARTH, t).unwrap();
        let err = dist(num.position, ana.position);
        assert!(err < 0.01, "Cowell vs Kepler at t={t}: {err:.2e} m");

        // Chaining 1234 s + 0.5 s takes exactly the same steps.
        let first = cowell(&state, MU_EARTH, 1234.0, 1.0, None).unwrap();
        let chained = cowell(&first, MU_EARTH, 0.5, 1.0, None).unwrap();
        assert_eq!(chained, num);
    }

    /// Negative total_time propagates backward (it used to return the initial
    /// state unchanged as Ok).
    #[test]
    fn cowell_backward_matches_kepler() {
        let elem = leo_elements();
        let state = leo_state();
        let t = -1500.0;
        let num = cowell(&state, MU_EARTH, t, 1.0, None).unwrap();
        let ana = kepler_to_state(&elem, MU_EARTH, t).unwrap();
        let err = dist(num.position, ana.position);
        assert!(err < 0.01, "backward Cowell vs Kepler: {err:.2e} m");
        assert!(dist(num.position, state.position) > 1e6, "state must move");
    }

    #[test]
    fn cowell_rejects_non_finite_and_unbounded_time() {
        let state = leo_state();
        let non_finite = [
            (f64::NAN, 10.0),
            (f64::INFINITY, 10.0),
            (f64::NEG_INFINITY, 10.0),
            (100.0, f64::NAN),
            (100.0, f64::INFINITY),
        ];
        for (t, dt) in non_finite {
            assert!(
                matches!(
                    cowell(&state, MU_EARTH, t, dt, None),
                    Err(FalakError::NonFinite { .. })
                ),
                "t={t}, dt={dt}"
            );
        }
        // More than 2^53 steps can never complete — rejected up front.
        assert!(matches!(
            cowell(&state, MU_EARTH, 1e20, 1.0, None),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            cowell(&state, MU_EARTH, 1.0, 1e-300, None),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            cowell(&state, MU_EARTH, 100.0, 0.0, None),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            cowell(&state, f64::NAN, 100.0, 10.0, None),
            Err(FalakError::NonFinite { .. })
        ));
        let mut bad = state.clone();
        bad.velocity[1] = f64::NAN;
        assert!(matches!(
            cowell(&bad, MU_EARTH, 100.0, 10.0, None),
            Err(FalakError::NonFinite { .. })
        ));
        // A perturbation that returns NaN is reported, not returned as a state.
        let nan_force = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [f64::NAN; 3] };
        assert!(matches!(
            cowell(&state, MU_EARTH, 10.0, 1.0, Some(&nan_force)),
            Err(FalakError::MathError(_))
        ));
        // Zero time is a no-op.
        assert_eq!(cowell(&state, MU_EARTH, 0.0, 10.0, None).unwrap(), state);
    }

    // ── Kepler regression tests ─────────────────────────────────────────

    /// Returned true anomaly is in [0, 2π) (orbit.rs convention); it used to be
    /// in (−π, π].
    #[test]
    fn kepler_true_anomaly_in_zero_two_pi() {
        let circ = crate::orbit::OrbitalElements::new(7e6, 0.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        let period = crate::kepler::orbital_period(7e6, MU_EARTH).unwrap();
        let prop = kepler(&circ, MU_EARTH, 0.75 * period).unwrap();
        assert!(
            (prop.true_anomaly - 1.5 * PI).abs() < 1e-9,
            "3/4 period on a circular orbit: ν = {} (expected 3π/2)",
            prop.true_anomaly
        );

        let elem = crate::orbit::OrbitalElements::new(9e6, 0.3, 0.4, 0.0, 0.0, 0.2).unwrap();
        for dt in [-5000.0, -100.0, 0.0, 100.0, 4000.0, 6000.0, 1e6] {
            let nu = kepler(&elem, MU_EARTH, dt).unwrap().true_anomaly;
            assert!((0.0..TAU).contains(&nu), "dt={dt}: ν = {nu}");
        }
    }

    #[test]
    fn kepler_rejects_non_finite() {
        let elem = leo_elements();
        assert!(matches!(
            kepler(&elem, f64::NAN, 10.0),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            kepler(&elem, MU_EARTH, f64::INFINITY),
            Err(FalakError::NonFinite { .. })
        ));
        let mut bad = leo_elements();
        bad.true_anomaly = f64::NAN;
        assert!(matches!(
            kepler(&bad, MU_EARTH, 10.0),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            kepler_to_state(&bad, MU_EARTH, 10.0),
            Err(FalakError::NonFinite { .. })
        ));
        let mut neg_e = leo_elements();
        neg_e.eccentricity = -0.1;
        assert!(matches!(
            kepler(&neg_e, MU_EARTH, 10.0),
            Err(FalakError::InvalidParameter(_))
        ));
    }

    // ── Mean-element regression tests ───────────────────────────────────

    #[test]
    fn mean_elements_new_validates() {
        let m = MeanElements::new(7e6, 0.01, 0.9, -1.0, 7.0, 0.5).unwrap();
        assert_eq!(m.semi_major_axis, 7e6);
        assert_eq!(m.raan, -1.0, "angles stored as given");
        assert!(matches!(
            MeanElements::new(f64::NAN, 0.01, 0.9, 0.0, 0.0, 0.0),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            MeanElements::new(7e6, 0.01, 0.9, 0.0, f64::INFINITY, 0.0),
            Err(FalakError::NonFinite { .. })
        ));
        for (a, e, i) in [
            (0.0, 0.01, 0.9),
            (-7e6, 0.01, 0.9),
            (7e6, -0.01, 0.9),
            (7e6, 1.0, 0.9),
            (7e6, 0.01, -0.1),
            (7e6, 0.01, 3.2),
        ] {
            assert!(
                matches!(
                    MeanElements::new(a, e, i, 0.0, 0.0, 0.0),
                    Err(FalakError::InvalidParameter(_))
                ),
                "a={a}, e={e}, i={i}"
            );
        }
    }

    /// Core regression for the Brouwer–Lyddane transform: integrate the true
    /// J2 motion and check that the mean elements are (nearly) constant apart
    /// from secular drift. The old transform *increased* the i spread
    /// (5.66e-4 → 1.17e-3) and left 258 m in a.
    #[test]
    fn osculating_to_mean_removes_j2_short_period() {
        let elem = crate::orbit::OrbitalElements::new(
            8000e3,
            0.1,
            50_f64.to_radians(),
            0.3,
            30_f64.to_radians(),
            0.0,
        )
        .unwrap();
        let (ts, osc, mean) = sample_j2_orbit(&elem, 3, 300, 10.0);
        let so = element_spreads(&ts, &osc);
        let sm = element_spreads(&ts, &mean);
        let names = ["a [m]", "e", "i [rad]", "RAAN [rad]", "ω+M [rad]"];
        for k in 0..5 {
            assert!(
                sm[k] * 100.0 < so[k],
                "{}: mean spread {:.3e} vs osculating {:.3e}",
                names[k],
                sm[k],
                so[k]
            );
        }
        // Absolute O(J2²) bounds (measured: 10.5 m, 7.1e-7, 3.4e-7, 8.4e-7, 9.5e-7)
        assert!(sm[0] < 20.0, "a spread {:.2} m", sm[0]);
        assert!(sm[1] < 2e-6, "e spread {:.2e}", sm[1]);
        assert!(sm[2] < 1e-6, "i spread {:.2e}", sm[2]);
        assert!(sm[3] < 2e-6, "RAAN spread {:.2e}", sm[3]);
        assert!(sm[4] < 3e-6, "ω+M spread {:.2e}", sm[4]);
        // Individual ω and M are well-defined at e = 0.1.
        let col = |j: usize| mean.iter().map(|r| r[j]).collect::<Vec<_>>();
        assert!(detrended_spread(&ts, &col(4)) < 3e-5);
        assert!(detrended_spread(&ts, &col(5)) < 3e-5);
    }

    /// Same check for a Molniya orbit (high e, critical inclination — the
    /// omitted long-period terms are singular there) and a retrograde LEO.
    #[test]
    fn osculating_to_mean_molniya_and_retrograde() {
        let molniya = crate::orbit::OrbitalElements::new(
            26_560e3,
            0.7,
            63.4_f64.to_radians(),
            0.3,
            270_f64.to_radians(),
            0.0,
        )
        .unwrap();
        let (ts, osc, mean) = sample_j2_orbit(&molniya, 2, 400, 10.0);
        let so = element_spreads(&ts, &osc);
        let sm = element_spreads(&ts, &mean);
        for k in 0..5 {
            assert!(
                sm[k] * 100.0 < so[k],
                "Molniya element {k}: mean {:.3e} vs osc {:.3e}",
                sm[k],
                so[k]
            );
        }
        assert!(
            sm[0] < 600.0,
            "Molniya a spread {:.1} m (osc {:.0})",
            sm[0],
            so[0]
        );

        let retro = crate::orbit::OrbitalElements::new(
            7200e3,
            0.02,
            120_f64.to_radians(),
            0.3,
            40_f64.to_radians(),
            0.0,
        )
        .unwrap();
        let (ts, osc, mean) = sample_j2_orbit(&retro, 3, 300, 10.0);
        let so = element_spreads(&ts, &osc);
        let sm = element_spreads(&ts, &mean);
        for k in 0..5 {
            assert!(
                sm[k] * 100.0 < so[k],
                "retrograde element {k}: mean {:.3e} vs osc {:.3e}",
                sm[k],
                so[k]
            );
        }
    }

    /// e = 0 used to return NaN mean e/ω/M as Ok, and e = 1e-9 a negative
    /// mean eccentricity. Results must be finite, in range, and continuous.
    #[test]
    fn osculating_to_mean_near_circular_is_finite_and_continuous() {
        let i = 51.6_f64.to_radians();
        let mk = |e: f64| {
            let o = crate::orbit::OrbitalElements::new(7e6, e, i, 0.3, 0.0, 1.0).unwrap();
            osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap()
        };
        let m0 = mk(0.0);
        let m1 = mk(1e-9);
        for m in [&m0, &m1] {
            assert!(m.semi_major_axis.is_finite() && m.semi_major_axis > 0.0);
            assert!(
                (0.0..1.0).contains(&m.eccentricity),
                "e = {}",
                m.eccentricity
            );
            assert!((0.0..=PI).contains(&m.inclination));
            for ang in [m.raan, m.argument_of_periapsis, m.mean_anomaly] {
                assert!((0.0..TAU).contains(&ang), "angle {ang}");
            }
        }
        assert!((m0.semi_major_axis - m1.semi_major_axis).abs() < 1e-3);
        assert!((m0.eccentricity - m1.eccentricity).abs() < 1e-8);
        // Differences are O(e·J2) ≈ 1e-12 here.
        assert!((m0.inclination - m1.inclination).abs() < 1e-10);
        assert!(wrap_pi(m0.raan - m1.raan).abs() < 1e-10);
        let u0 = m0.argument_of_periapsis + m0.mean_anomaly;
        let u1 = m1.argument_of_periapsis + m1.mean_anomaly;
        assert!(wrap_pi(u0 - u1).abs() < 1e-7, "mean argument of latitude");

        // Equatorial and polar/retrograde-equatorial edge cases stay finite.
        for (e, inc) in [
            (0.0, 0.0),
            (0.0, PI),
            (0.01, 0.0),
            (0.01, PI),
            (0.0, FRAC_PI_2),
        ] {
            let o = crate::orbit::OrbitalElements::new(7e6, e, inc, 0.3, 0.2, 1.0).unwrap();
            let m = osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            assert!(
                (0.0..=PI).contains(&m.inclination)
                    && (m.inclination - inc).abs() < 1e-2
                    && (0.0..1.0).contains(&m.eccentricity)
                    && m.semi_major_axis.is_finite(),
                "e={e} i={inc}: {m:?}"
            );
        }
    }

    /// With J2 = 0 the transform is the identity (M taken from ν).
    #[test]
    fn osculating_to_mean_without_j2_is_identity() {
        let o = crate::orbit::OrbitalElements::new(8e6, 0.2, 0.7, 1.1, 2.2, 3.0).unwrap();
        let m = osculating_to_mean(&o, MU_EARTH, 0.0, R_EARTH).unwrap();
        let m_expected = crate::kepler::true_to_mean_anomaly(3.0, 0.2);
        assert!((m.semi_major_axis - 8e6).abs() < 1e-6);
        assert!((m.eccentricity - 0.2).abs() < 1e-15);
        assert!((m.inclination - 0.7).abs() < 1e-14);
        assert!(wrap_pi(m.raan - 1.1).abs() < 1e-14);
        assert!(wrap_pi(m.argument_of_periapsis - 2.2).abs() < 1e-13);
        assert!(wrap_pi(m.mean_anomaly - m_expected).abs() < 1e-13);
    }

    /// mean → osculating (γ₂) after osculating → mean (−γ₂) closes to O(J2²).
    #[test]
    fn brouwer_lyddane_round_trip_is_second_order() {
        let (a, e, i, raan, argp, nu) = (8000e3, 0.1, 0.9, 0.3, 0.5, 2.0);
        let m = brouwer_lyddane_short_period(a, e, i, raan, argp, nu, J2_EARTH, R_EARTH, -1.0);
        let nu_mean = crate::kepler::mean_to_true_anomaly(m[5], m[1]).unwrap();
        let o = brouwer_lyddane_short_period(
            m[0], m[1], m[2], m[3], m[4], nu_mean, J2_EARTH, R_EARTH, 1.0,
        );
        // First-order corrections here are ~1 km / 1e-3; residuals O(J2²).
        assert!((o[0] - a).abs() < 20.0, "a round trip {}", o[0] - a);
        assert!((o[1] - e).abs() < 2e-6, "e round trip {}", o[1] - e);
        assert!((o[2] - i).abs() < 2e-6, "i round trip {}", o[2] - i);
        assert!(wrap_pi(o[3] - raan).abs() < 2e-6);
        let m_osc = crate::kepler::true_to_mean_anomaly(nu, e);
        assert!(wrap_pi(o[4] + o[5] - argp - m_osc).abs() < 2e-6);
    }

    #[test]
    fn osculating_to_mean_rejects_invalid_inputs() {
        let o = leo_elements();
        assert!(matches!(
            osculating_to_mean(&o, MU_EARTH, f64::NAN, R_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            osculating_to_mean(&o, f64::INFINITY, J2_EARTH, R_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        let mut bad = leo_elements();
        bad.argument_of_periapsis = f64::NAN;
        assert!(matches!(
            osculating_to_mean(&bad, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            osculating_to_mean(&o, MU_EARTH, J2_EARTH, 0.0),
            Err(FalakError::InvalidParameter(_))
        ));
        // Theory breakdown (γ₂/η⁴ huge) is reported instead of returning e ≥ 1.
        let extreme = crate::orbit::OrbitalElements::new(7e6, 0.999_9, 0.5, 0.0, 0.0, 0.0).unwrap();
        assert!(matches!(
            osculating_to_mean(&extreme, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::MathError(_))
        ));
    }

    /// Ṁ must multiply by η: (Ṁ/n − 1) = (3/2) J2 (R/p)² η (1 − (3/2) sin² i).
    /// For a = 20 000 km, e = 0.6, i = 10° this is 3.0798e-4 (the old code,
    /// dividing by η, gave 4.812e-4; the integrated J2 motion gives ≈ 3.1e-4).
    #[test]
    fn propagate_mean_elements_mean_motion_known_value() {
        let mean = MeanElements::new(20_000e3, 0.6, 10_f64.to_radians(), 0.0, 0.0, 0.0).unwrap();
        let dt = 1000.0;
        let out = propagate_mean_elements(&mean, MU_EARTH, J2_EARTH, R_EARTH, dt).unwrap();
        let n = crate::kepler::mean_motion(20_000e3, MU_EARTH).unwrap();
        let ratio = out.mean_anomaly / dt / n - 1.0;
        assert!(
            (ratio - 3.079_835_868e-4).abs() < 1e-10,
            "Ṁ/n − 1 = {ratio:.6e}, expected 3.0798e-4"
        );
    }

    /// Mean elements propagated with the secular rates must match the mean
    /// elements of the numerically integrated J2 orbit after 10 revolutions.
    /// The old Ṁ (÷η) was off by 1.1e-2 rad here.
    #[test]
    fn propagate_mean_elements_matches_integrated_j2() {
        let elem = crate::orbit::OrbitalElements::new(
            20_000e3,
            0.6,
            10_f64.to_radians(),
            0.3,
            30_f64.to_radians(),
            0.0,
        )
        .unwrap();
        let period = crate::kepler::orbital_period(20_000e3, MU_EARTH).unwrap();
        let t = 10.0 * period;
        let s0 = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
        let s1 = cowell(&s0, MU_EARTH, t, period / 2000.0, Some(&j2_only)).unwrap();
        let m0 = osculating_to_mean(&elem, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
        let o1 = crate::kepler::state_to_elements(&s1, MU_EARTH).unwrap();
        let m1 = osculating_to_mean(&o1, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
        let pred = propagate_mean_elements(&m0, MU_EARTH, J2_EARTH, R_EARTH, t).unwrap();

        let dm = wrap_pi(pred.mean_anomaly - m1.mean_anomaly);
        let dw = wrap_pi(pred.argument_of_periapsis - m1.argument_of_periapsis);
        let draan = wrap_pi(pred.raan - m1.raan);
        assert!(dm.abs() < 1.5e-3, "mean anomaly error {dm:.3e} rad");
        assert!(dw.abs() < 3e-4, "argument of periapsis error {dw:.3e} rad");
        assert!(draan.abs() < 3e-4, "RAAN error {draan:.3e} rad");
        // The secular drifts themselves are much larger than these errors.
        assert!(wrap_pi(pred.raan - m0.raan).abs() > 1e-2);
    }

    #[test]
    fn propagate_mean_elements_validates_and_normalises() {
        let mean = MeanElements::new(7e6, 0.01, 0.9, -0.5, -0.25, -3.0).unwrap();
        let out = propagate_mean_elements(&mean, MU_EARTH, J2_EARTH, R_EARTH, -10.0).unwrap();
        for ang in [out.raan, out.argument_of_periapsis, out.mean_anomaly] {
            assert!((0.0..TAU).contains(&ang), "angle {ang} not in [0, 2π)");
        }
        let mut bad = mean.clone();
        bad.eccentricity = 1.0;
        assert!(matches!(
            propagate_mean_elements(&bad, MU_EARTH, J2_EARTH, R_EARTH, 10.0),
            Err(FalakError::InvalidParameter(_))
        ));
        bad.eccentricity = f64::NAN;
        assert!(matches!(
            propagate_mean_elements(&bad, MU_EARTH, J2_EARTH, R_EARTH, 10.0),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            propagate_mean_elements(&mean, MU_EARTH, J2_EARTH, R_EARTH, f64::NAN),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            propagate_mean_elements(&mean, -1.0, J2_EARTH, R_EARTH, 10.0),
            Err(FalakError::InvalidParameter(_))
        ));
    }
}
