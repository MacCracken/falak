//! Orbit propagation — two-body (Kepler), perturbed (Cowell's and Encke's
//! methods, the latter optionally with rectification), and J2 mean elements
//! (first-order Brouwer–Lyddane theory, short-period or short- plus
//! long-period, with the inverse map for analytic J2 propagation).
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
/// integrated with fixed RK4 steps (no rectification — see
/// [`encke_rectified`] for long arcs, where the deviation stops being small).
/// The final step is shortened so that the integration ends exactly at
/// `total_time`.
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
        let t_mid = t0 + 0.5 * (t1 - t0);

        let ref_mid = kepler_to_state(elements, mu, t_mid)?;
        let ref_end = kepler_to_state(elements, mu, t1)?;

        encke_rk4_step(
            [&ref_start, &ref_mid, &ref_end],
            [t0, t_mid, t1],
            &mut dr,
            &mut dv,
            mu,
            perturbation,
        );

        ref_start = ref_end;
    }

    // `ref_start` is now the reference state at `total_time`.
    finite_state(
        add3(ref_start.position, dr),
        add3(ref_start.velocity, dv),
        "propagate::encke",
    )
}

/// One classical RK4 step of Encke's deviation equation over `[t0, t1]`.
///
/// `refs` are the reference states at `times = [t0, t_mid, t1]`, with
/// t_mid = t0 + (t1 − t0)/2. Updates the deviation `(dr, dv)` in place.
fn encke_rk4_step(
    refs: [&StateVector; 3],
    times: [f64; 3],
    dr: &mut [f64; 3],
    dv: &mut [f64; 3],
    mu: f64,
    perturbation: &PerturbationFn,
) {
    let [ref_start, ref_mid, ref_end] = refs;
    let [t0, t_mid, t1] = times;
    let step = t1 - t0;
    let half = 0.5 * step;

    let k1x = *dv;
    let k1v = encke_deviation_accel(ref_start, *dr, *dv, mu, t0, perturbation);

    let dr2 = axpy3(*dr, half, k1x);
    let dv2 = axpy3(*dv, half, k1v);
    let k2x = dv2;
    let k2v = encke_deviation_accel(ref_mid, dr2, dv2, mu, t_mid, perturbation);

    let dr3 = axpy3(*dr, half, k2x);
    let dv3 = axpy3(*dv, half, k2v);
    let k3x = dv3;
    let k3v = encke_deviation_accel(ref_mid, dr3, dv3, mu, t_mid, perturbation);

    let dr4 = axpy3(*dr, step, k3x);
    let dv4 = axpy3(*dv, step, k3v);
    let k4x = dv4;
    let k4v = encke_deviation_accel(ref_end, dr4, dv4, mu, t1, perturbation);

    let dt6 = step / 6.0;
    for i in 0..3 {
        dr[i] += dt6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]);
        dv[i] += dt6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]);
    }
}

/// Elliptic two-body arc through a state at an epoch, propagated with the
/// Lagrange f and g coefficients in eccentric-anomaly form (Battin, *An
/// Introduction to the Mathematics and Methods of Astrodynamics*, ch. 4).
///
/// Used as the re-osculated reference of [`encke_rectified`]: building it
/// from the state directly (instead of via classical elements) is exact at
/// the epoch and well conditioned for circular and equatorial orbits.
#[derive(Debug, Clone)]
struct KeplerArc {
    r0: [f64; 3],
    v0: [f64; 3],
    epoch: f64,
    r0_mag: f64,
    /// Semi-major axis a (m).
    a: f64,
    /// √(μa) (m²/s).
    sqrt_mu_a: f64,
    /// Mean motion n = √(μ/a³) (rad/s).
    n: f64,
    /// Eccentricity and e·cos E₀, e·sin E₀ at the epoch.
    e: f64,
    ecos0: f64,
    esin0: f64,
    /// Eccentric and mean anomaly at the epoch (radians).
    ecc0: f64,
    m0: f64,
}

impl KeplerArc {
    /// Osculating arc of `state` at `epoch`. Errors with
    /// [`FalakError::MathError`] if the state is non-finite or its two-body
    /// orbit is not elliptical (e ≥ 1).
    fn new(state: &StateVector, epoch: f64, mu: f64, context: &'static str) -> Result<Self> {
        let (r0, v0) = (state.position, state.velocity);
        let r0_mag = dot3(r0, r0).sqrt();
        // 1/a from the vis-viva energy.
        let alpha = 2.0 / r0_mag - dot3(v0, v0) / mu;
        let a = 1.0 / alpha;
        let sqrt_mu_a = (mu * a).sqrt();
        // e cos E₀ = 1 − r₀/a, e sin E₀ = r₀·v₀/√(μa).
        let ecos0 = 1.0 - r0_mag * alpha;
        let esin0 = dot3(r0, v0) / sqrt_mu_a;
        let e = ecos0.hypot(esin0);
        // Rectilinear motion (zero angular momentum) has e = 1 exactly but
        // can round to just below it; same threshold as `state_to_elements`.
        let h = [
            r0[1] * v0[2] - r0[2] * v0[1],
            r0[2] * v0[0] - r0[0] * v0[2],
            r0[0] * v0[1] - r0[1] * v0[0],
        ];
        let rectilinear = dot3(h, h).sqrt() <= 1e-14 * r0_mag * dot3(v0, v0).sqrt();
        if !(alpha > 0.0 && a.is_finite() && sqrt_mu_a.is_finite() && e < 1.0) || rectilinear {
            return Err(FalakError::MathError(
                format!(
                    "{context}: the re-osculated two-body orbit is not elliptical \
                     (1/a = {alpha} 1/m, e = {e}); Encke's method needs an elliptic \
                     reference, use cowell instead"
                )
                .into(),
            ));
        }
        let ecc0 = esin0.atan2(ecos0);
        Ok(Self {
            r0,
            v0,
            epoch,
            r0_mag,
            a,
            sqrt_mu_a,
            n: sqrt_mu_a / (a * a),
            e,
            ecos0,
            esin0,
            ecc0,
            m0: ecc0 - esin0,
        })
    }

    /// Two-body state at epoch `t` (same time origin as `epoch`).
    fn state_at(&self, t: f64) -> Result<StateVector> {
        let ecc1 =
            crate::kepler::solve_kepler_elliptic(self.m0 + self.n * (t - self.epoch), self.e)?;
        // ΔE = E₁ − E₀ (only its sine and cosine are needed, so whole turns
        // drop out); 1 − cos ΔE = 2 sin²(ΔE/2) avoids cancellation.
        let d_ecc = ecc1 - self.ecc0;
        let (s, c) = d_ecc.sin_cos();
        let sh = (0.5 * d_ecc).sin();
        let one_minus_c = 2.0 * sh * sh;
        let a = self.a;
        let r = a * (1.0 - self.ecos0 * c + self.esin0 * s);
        let f = 1.0 - a / self.r0_mag * one_minus_c;
        // g = Δt − (ΔE − sin ΔE)/n, rewritten with Kepler's equation in
        // difference form so that it needs no whole-turn bookkeeping.
        let g = ((1.0 - self.ecos0) * s + self.esin0 * one_minus_c) / self.n;
        let f_dot = -self.sqrt_mu_a * s / (r * self.r0_mag);
        let g_dot = 1.0 - a / r * one_minus_c;
        Ok(StateVector {
            position: std::array::from_fn(|k| f * self.r0[k] + g * self.v0[k]),
            velocity: std::array::from_fn(|k| f_dot * self.r0[k] + g_dot * self.v0[k]),
        })
    }
}

/// Propagate using Encke's method with rectification: integrate the
/// deviation from a two-body reference orbit that is re-osculated whenever
/// the deviation grows too large.
///
/// Identical to [`encke`] (same Battin deviation equation, fixed RK4 steps of
/// `dt`, backward propagation for negative `total_time`, final step ending
/// exactly at `total_time`), except that after every step but the last the
/// relative deviation |δr|/|ρ| (deviation over reference radius at the end
/// of the step) is compared with `max_deviation`. When it is larger the
/// method **rectifies**: the new reference orbit is the osculating two-body
/// orbit of the current actual state ρ + δr, ρ̇ + δv at the current epoch,
/// and δr = δv = 0. Re-osculated references are propagated with the
/// Lagrange f and g functions from that state (no conversion to classical
/// elements, so near-circular and near-equatorial orbits lose no precision).
///
/// Plain Encke loses its advantage once the deviation is no longer small
/// (for a LEO under J2 the reference drifts by hundreds of km per day, mostly
/// through nodal regression); rectification keeps the integrated quantity
/// small on arbitrarily long arcs. If `max_deviation` is never exceeded the
/// result is bit-for-bit that of [`encke`].
///
/// **Choosing `max_deviation`:** a rectification is cheap (one state-to-arc
/// setup, and the f-and-g reference is about twice as fast to evaluate as
/// the [`kepler_to_state`] one), so smaller thresholds cost little and the
/// error keeps falling as they shrink. For a 400 km LEO with J2 and drag
/// over three days at `dt` = 60 s, against a 2 s Cowell integration: plain
/// [`encke`] is off by 30 km (Cowell at 60 s: 19 km), `max_deviation` =
/// 10⁻² by 160 m (28 rectifications), 10⁻³ by 51 m (165, about every
/// 26 minutes), 10⁻⁴ by 7.4 m (746) and 10⁻⁵ by 2.8 m (2159, every other
/// step). 10⁻⁴–10⁻³ is a good default.
///
/// **Non-elliptic re-osculation:** the reference must be elliptical, as for
/// [`encke`]. If the perturbation drives the actual orbit to escape
/// (osculating e ≥ 1) at a rectification, the function returns
/// [`FalakError::MathError`]; use [`cowell`] for such trajectories.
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
/// * `max_deviation` — Rectification threshold on |δr|/|ρ| (dimensionless,
///   finite and positive).
///
/// # Returns
///
/// The state vector (position in m, velocity in m/s) at `total_time`.
///
/// # Examples
///
/// ```
/// use falak::perturbation::{J2_EARTH, R_EARTH, j2_acceleration};
///
/// let mu = 3.986_004_418e14; // m³/s²
/// let leo = falak::orbit::OrbitalElements::new(6778e3, 0.001, 0.9, 0.3, 0.5, 1.0)?;
/// let j2 = move |r: [f64; 3], _v: [f64; 3], _t: f64| j2_acceleration(r, mu, J2_EARTH, R_EARTH);
/// // Three days at 60 s steps, re-osculating whenever |δr|/|ρ| > 10⁻³.
/// let state = falak::propagate::encke_rectified(&leo, mu, 3.0 * 86_400.0, 60.0, &j2, 1e-3)?;
/// assert!(state.position.iter().all(|x| x.is_finite()));
/// # Ok::<(), falak::FalakError>(())
/// ```
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if `mu`, `total_time`, `dt`, `max_deviation`
///   or any element is NaN or infinite.
/// * [`FalakError::InvalidParameter`] if the elements are not elliptical,
///   `mu`, `dt` or `max_deviation` is not positive, or `|total_time| / dt`
///   exceeds 2⁵³ steps.
/// * [`FalakError::MathError`] if the integration produces a non-finite
///   state, or a rectification finds a non-elliptical osculating orbit.
/// * Any error from propagating the reference orbit (e.g. a Kepler-solver
///   failure).
#[must_use = "returns the propagated state vector"]
#[instrument(level = "debug", skip(elements, perturbation))]
pub fn encke_rectified(
    elements: &crate::orbit::OrbitalElements,
    mu: f64,
    total_time: f64,
    dt: f64,
    perturbation: &PerturbationFn,
    max_deviation: f64,
) -> Result<StateVector> {
    let (state, rectifications) =
        encke_rectified_counted(elements, mu, total_time, dt, perturbation, max_deviation)?;
    tracing::debug!(rectifications, "encke_rectified finished");
    Ok(state)
}

/// [`encke_rectified`], also returning the number of rectifications.
fn encke_rectified_counted(
    elements: &crate::orbit::OrbitalElements,
    mu: f64,
    total_time: f64,
    dt: f64,
    perturbation: &PerturbationFn,
    max_deviation: f64,
) -> Result<(StateVector, u64)> {
    const CTX: &str = "propagate::encke_rectified";
    validate_mu(mu, CTX)?;
    let (n_steps, h) = plan_fixed_steps(total_time, dt, CTX)?;
    require_all_finite(
        &element_array(elements),
        "propagate::encke_rectified: elements",
    )?;
    require_finite(max_deviation, "propagate::encke_rectified: max_deviation")?;
    if max_deviation <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{CTX}: max_deviation must be positive, got {max_deviation}").into(),
        ));
    }
    if !(0.0..1.0).contains(&elements.eccentricity) {
        return Err(FalakError::InvalidParameter(
            "Encke's method requires elliptical reference orbit".into(),
        ));
    }

    let mut dr = [0.0; 3];
    let mut dv = [0.0; 3];
    // `None`: the initial osculating orbit, propagated exactly as `encke`
    // does; `Some`: the latest re-osculated arc.
    let mut arc: Option<KeplerArc> = None;
    let reference_at = |arc: &Option<KeplerArc>, t: f64| match arc {
        None => kepler_to_state(elements, mu, t),
        Some(arc) => arc.state_at(t),
    };
    let mut ref_start = reference_at(&arc, 0.0)?;
    let mut rectifications = 0_u64;

    for k in 0..n_steps {
        let (t0, t1) = step_bounds(k, n_steps, h, total_time);
        let t_mid = t0 + 0.5 * (t1 - t0);

        let ref_mid = reference_at(&arc, t_mid)?;
        let ref_end = reference_at(&arc, t1)?;

        encke_rk4_step(
            [&ref_start, &ref_mid, &ref_end],
            [t0, t_mid, t1],
            &mut dr,
            &mut dv,
            mu,
            perturbation,
        );

        ref_start = ref_end;

        // Rectify (not after the final step: it would not change the result).
        if k + 1 < n_steps
            && dot3(dr, dr).sqrt()
                > max_deviation * dot3(ref_start.position, ref_start.position).sqrt()
        {
            let actual = finite_state(
                add3(ref_start.position, dr),
                add3(ref_start.velocity, dv),
                CTX,
            )?;
            arc = Some(KeplerArc::new(&actual, t1, mu, CTX)?);
            ref_start = actual;
            dr = [0.0; 3];
            dv = [0.0; 3];
            rectifications += 1;
        }
    }

    let state = finite_state(
        add3(ref_start.position, dr),
        add3(ref_start.velocity, dv),
        CTX,
    )?;
    Ok((state, rectifications))
}

// ── Mean elements (Brouwer J2 theory) ────────────────────────────────────

/// Mean orbital elements with the J2 periodic variations removed.
///
/// Produced by [`osculating_to_mean`] (first-order Brouwer–Lyddane
/// short-period transformation) or [`osculating_to_mean_brouwer`]
/// (short- and long-period), advanced by [`propagate_mean_elements`], and
/// turned back into osculating elements by [`mean_to_osculating`].
/// Elements from [`osculating_to_mean`] are averaged over the orbital period
/// only: they still contain the secular J2 drift and the (slow, O(J2·e))
/// long-period J2 terms, but not the once- and twice-per-revolution
/// oscillations. Elements from [`osculating_to_mean_brouwer`] are Brouwer's
/// mean elements, which also exclude the long-period terms (only the secular
/// drift remains); [`mean_to_osculating`] expects that kind.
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

/// True and mean anomaly `(ν, M)` on the same branch, both in `(−π, π]`,
/// from the true anomaly (radians), so that ν − M is the small equation of
/// the centre.
#[inline]
fn anomalies_from_true(true_anomaly: f64, e: f64) -> (f64, f64) {
    let f = wrap_pi(true_anomaly);
    let (sf_half, cf_half) = (0.5 * f).sin_cos();
    let ecc_anom = 2.0 * ((1.0 - e).sqrt() * sf_half).atan2((1.0 + e).sqrt() * cf_half);
    let m = ecc_anom - e * ecc_anom.sin();
    (f, m)
}

/// True and mean anomaly `(ν, M)` on the same branch, both in `(−π, π]`,
/// from the mean anomaly (radians; solves Kepler's equation).
fn anomalies_from_mean(mean_anomaly: f64, e: f64) -> Result<(f64, f64)> {
    let m = wrap_pi(mean_anomaly);
    let ecc_anom = wrap_pi(crate::kepler::solve_kepler_elliptic(m, e)?);
    let (se_half, ce_half) = (0.5 * ecc_anom).sin_cos();
    let f = 2.0 * ((1.0 + e).sqrt() * se_half).atan2((1.0 - e).sqrt() * ce_half);
    Ok((f, m))
}

/// First-order Brouwer–Lyddane J2 **short-period** map between mean and
/// osculating elements (the map used by [`osculating_to_mean`]).
///
/// Equivalent to [`brouwer_lyddane_map`] with `long_period = false`, taking
/// the true anomaly of the input element set.
#[allow(clippy::too_many_arguments)]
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
    let (f, m) = anomalies_from_true(true_anomaly, e);
    brouwer_lyddane_map(a, e, i, raan, argp, f, m, j2, r_body, sign, false)
}

/// First-order Brouwer–Lyddane J2 map between mean and osculating elements.
///
/// Schaub & Junkins, *Analytical Mechanics of Space Systems*, Appendix F
/// (eqs. F.1–F.22, after Brouwer 1959 with Lyddane's 1963 non-singular
/// recombination), applying the known correction to F.11: the
/// mean-longitude correction includes −e/(η(1+η))·(e δM)_short-period (also
/// applied by AVS Lab's Basilisk; it removes an O(e·J2) short-period
/// residual in ω + M — verified against numerically integrated J2 motion in
/// the tests). Only the short-period part of e δM enters that correction:
/// the long-period δM and δω carry no 1/e terms.
///
/// With `long_period = false` only the short-period terms are applied (the
/// long-period sin 2ω / cos 2ω terms of F.8 and F.10–F.13 are omitted);
/// with `long_period = true` both are. The long-period terms contain
/// 1/(1 − 5cos²i) and 1/(1 − 5cos²i)²: callers must keep the inclination
/// out of the critical band (see [`check_critical_inclination`]). They are
/// skipped when γ₂ = 0 (all of them vanish), so J2 = 0 is always the
/// identity.
///
/// `sign = +1.0` maps mean → osculating; `sign = −1.0` maps osculating → mean
/// (the map evaluated at the input elements with γ₂ → −γ₂). Inputs: `a` and
/// `r_body` in the same length unit, angles in radians; `f` and `m` are the
/// input element set's true and mean anomaly on the same branch (see
/// [`anomalies_from_true`] / [`anomalies_from_mean`]). Output angles are
/// normalised to `[0, 2π)` and the inclination to `[0, π]`; the output
/// carries the mean anomaly (not the true anomaly).
#[allow(clippy::too_many_arguments, clippy::many_single_char_names)]
fn brouwer_lyddane_map(
    a: f64,
    e: f64,
    i: f64,
    raan: f64,
    argp: f64,
    f: f64,
    m: f64,
    j2: f64,
    r_body: f64,
    sign: f64,
    long_period: bool,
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
    let mut lambda = m
        + argp
        + raan
        + 0.25 * gamma2p * (-6.0 * (1.0 - 5.0 * c2) * centre + (3.0 - 5.0 * c2) * trig)
        + draan
        - e / (eta * (1.0 + eta)) * e_dm;

    // Long-period terms (the sin 2ω / cos 2ω parts of F.8 and F.10–F.13).
    // Each is O(γ₂'·e) or O(γ₂'·e²) in the quantities that enter the
    // Lyddane recombination below, so they vanish smoothly as e → 0; the
    // individually O(γ₂') δl and δg parts cancel in the mean longitude.
    let (mut de, mut di, mut e_dm, mut draan) = (de, di, e_dm, draan);
    if long_period && gamma2 != 0.0 {
        let crit = 1.0 - 5.0 * c2; // vanishes at the critical inclination
        let ratio = (1.0 - 15.0 * c2) / crit;
        // 1 − 11cos²i − 40cos⁴i/(1 − 5cos²i) = sin²i (1 − 15cos²i)/(1 − 5cos²i)
        let k_lp = s2 * ratio;
        let (s_2w, c_2w) = two_w.sin_cos();
        let g8 = 0.125 * gamma2p;
        let e2 = e * e;

        // F.8; F.10 with −e δe₁/(η² tan i) factored to stay regular at i = 0
        de += g8 * e * eta2 * k_lp * c_2w;
        di -= g8 * e2 * sin_i * cos_i * ratio * c_2w;
        // F.12
        e_dm += g8 * e * eta3 * k_lp * s_2w;
        // F.13
        let draan_lp =
            -g8 * e2 * cos_i * (11.0 + 80.0 * c2 / crit + 200.0 * c2 * c2 / (crit * crit)) * s_2w;
        draan += draan_lp;
        // F.11: δl + δg + δh (long-period)
        let dl = g8 * eta3 * k_lp * s_2w;
        let dg = -0.5
            * g8
            * (2.0 + e2
                - 11.0 * (2.0 + 3.0 * e2) * c2
                - 40.0 * (2.0 + 5.0 * e2) * c2 * c2 / crit
                - 400.0 * e2 * c2 * c2 * c2 / (crit * crit))
            * s_2w;
        lambda += dl + dg + draan_lp;
    }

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
/// These are the secular rates of Brouwer's theory, so the mean elements of
/// [`osculating_to_mean_brouwer`] (which exclude the long-period terms) are
/// the consistent input; [`mean_to_osculating`] then restores the
/// short- and long-period terms for a complete analytic J2 propagator.
///
/// # Arguments
///
/// * `mean` — Mean orbital elements (e.g. from [`osculating_to_mean_brouwer`]
///   or [`osculating_to_mean`]; metres, radians)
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

/// Width factor of the critical-inclination exclusion band of the Brouwer
/// long-period map: a conversion is rejected when
/// (1 − 5cos²i)² < `CRITICAL_BAND_FACTOR` · |γ₂'|, γ₂' = (J2/2)(R/a)²/(1 − e²)².
const CRITICAL_BAND_FACTOR: f64 = 100.0;

/// Largest γ₂' = (J2/2)(R/p)² accepted by the Brouwer long-period
/// conversions. Any orbit whose periapsis is above the body's surface has
/// γ₂' ≤ |J2|/2 (≈ 5.4×10⁻⁴ for the Earth); beyond 10⁻² the first-order
/// theory, and the critical band below, are meaningless (e.g. e → 1).
const MAX_GAMMA2P: f64 = 1e-2;

/// Reject orbits outside the domain of the first-order Brouwer long-period
/// map: [`FalakError::MathError`] if γ₂' > [`MAX_GAMMA2P`] (theory
/// breakdown), [`FalakError::InvalidParameter`] inside the
/// critical-inclination band, where the long-period terms (∝ 1/(1 − 5cos²i)
/// and 1/(1 − 5cos²i)²) are no longer small. See
/// [`osculating_to_mean_brouwer`] for the choice of band.
fn check_critical_inclination(
    a: f64,
    e: f64,
    i: f64,
    j2: f64,
    r_body: f64,
    context: &'static str,
) -> Result<()> {
    let eta2 = 1.0 - e * e;
    let ratio = r_body / a;
    let gamma2p = 0.5 * j2.abs() * ratio * ratio / (eta2 * eta2);
    if gamma2p > MAX_GAMMA2P {
        return Err(FalakError::MathError(
            format!(
                "{context}: first-order J2 theory not applicable (γ₂' = (J2/2)(R/p)² = \
                 {gamma2p:.3e} > {MAX_GAMMA2P}); J2 correction is too large for this orbit"
            )
            .into(),
        ));
    }
    let cos_i = i.cos();
    let crit = 1.0 - 5.0 * cos_i * cos_i;
    if crit * crit < CRITICAL_BAND_FACTOR * gamma2p {
        let half_width = (CRITICAL_BAND_FACTOR * gamma2p).sqrt();
        return Err(FalakError::InvalidParameter(
            format!(
                "{context}: inclination {:.4}° is inside the critical-inclination band \
                 |1 − 5cos²i| < {half_width:.4} (|1 − 5cos²i| = {:.4}), where the Brouwer \
                 long-period J2 terms are singular; use osculating_to_mean \
                 (short-period terms only) instead",
                i.to_degrees(),
                crit.abs()
            )
            .into(),
        ));
    }
    Ok(())
}

/// Shared input validation of the Brouwer conversions: finite `mu`, `j2`,
/// `r_body`; positive `mu` and `r_body`.
fn validate_brouwer_constants(mu: f64, j2: f64, r_body: f64, context: &'static str) -> Result<()> {
    require_all_finite(&[mu, j2, r_body], context)?;
    if mu <= 0.0 || r_body <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{context}: mu and r_body must be positive (mu={mu}, r_body={r_body})").into(),
        ));
    }
    Ok(())
}

/// Check the output of a first-order Brouwer map: a > 0, 0 ≤ e < 1 and
/// every element finite; otherwise the first-order theory has broken down.
fn check_brouwer_output(out: &ElementArray, context: &'static str) -> Result<()> {
    let [a, e, ..] = *out;
    if !(a.is_finite() && a > 0.0 && e.is_finite() && e < 1.0) || !out.iter().all(|x| x.is_finite())
    {
        return Err(FalakError::MathError(
            format!(
                "{context}: first-order J2 theory not applicable (a={a}, e={e}); \
                 J2 correction is too large for this orbit"
            )
            .into(),
        ));
    }
    Ok(())
}

/// Convert osculating orbital elements to Brouwer mean elements by removing
/// the first-order J2 short-period **and long-period** variations
/// (Brouwer–Lyddane).
///
/// Same theory as [`osculating_to_mean`] (Schaub & Junkins, *Analytical
/// Mechanics of Space Systems*, Appendix F, with the F.11 correction; the
/// map evaluated at the osculating elements with γ₂ → −γ₂), but also
/// removing the long-period terms in sin 2ω / cos 2ω (F.8, F.10–F.13), whose
/// period is that of the apsidal rotation (weeks to months in LEO). The
/// result is Brouwer's mean element set: under J2 its a, e and i are
/// constant and Ω, ω and M advance linearly, at the rates
/// [`propagate_mean_elements`] uses. Together with [`mean_to_osculating`]
/// this gives a complete first-order analytic J2 propagator:
///
/// osculating → `osculating_to_mean_brouwer` → [`propagate_mean_elements`]
/// → [`mean_to_osculating`] → [`crate::kepler::elements_to_state`].
///
/// **Accuracy:** neglected terms are O(J2²). Validated against an RK4
/// integration of the J2 problem over a full apsidal-rotation period
/// (a = 8000 km, e = 0.1, i = 45°, 104 days). Averaged over ≈ 11 orbits (to
/// remove the O(J2²) short-period residual both maps share), the returned
/// elements vary peak-to-peak by 1.0×10⁻⁷ in e and 3.1×10⁻⁸, 8.7×10⁻⁸ and
/// 1.1×10⁻⁶ rad in i, Ω and ω (angles detrended), against 1.9×10⁻⁵,
/// 1.9×10⁻⁶, 4.4×10⁻⁶ and 2.1×10⁻⁴ for the short-period-only
/// [`osculating_to_mean`] — its long-period oscillation, whose amplitude
/// matches the first-order terms to 2 %. Sample by sample the spreads are
/// 7.9×10⁻⁷ in e (1.95×10⁻⁵) and 4.2×10⁻⁷ rad in i (2.3×10⁻⁶ rad).
/// Analytic propagation of a 7000 km, e = 0.01, i = 51.6° LEO through this
/// map stays within 0.5 km of the integrated J2 motion over one day, where
/// two-body propagation is off by 490 km.
///
/// **Small eccentricity:** the long-period corrections to e, e·M, i and Ω
/// are O(e) or O(e²) and enter Lyddane's (e, M) recombination, so there is
/// no 1/e anywhere; e = 0 gives finite output. As for
/// [`osculating_to_mean`], for near-circular orbits only ω + M is
/// meaningful, and for near-equatorial orbits only Ω + ω + M.
///
/// **Critical inclination:** the long-period terms carry 1/(1 − 5cos²i) and
/// 1/(1 − 5cos²i)², singular at i = 63.43° and 116.57°; near there the
/// relevant small parameter is γ₂'/(1 − 5cos²i)², with
/// γ₂' = (J2/2)(R/p)² and p = a(1 − e²). This function returns
/// [`FalakError::InvalidParameter`] inside the band
///
/// (1 − 5cos²i)² < 100·|γ₂'|, i.e. |1 − 5cos²i| < 10·√|γ₂'|,
///
/// which keeps that parameter below 1 %. The width was set against the
/// integrated J2 motion (a = 8000 km, e = 0.1, band edge at 60.84°): far
/// from the critical inclination the Brouwer elements vary only at the
/// O(J2²) level; that residual is 1.4× its far-field value at 60°, 2.3× at
/// 61° (just inside), 8× at 62°; at 62.5° the map is no better than
/// [`osculating_to_mean`] and at 63° five times worse. The band does not
/// narrow for small e: evaluated at osculating elements, the long-period
/// terms inject e-vector noise ≈ e_osc·γ₂'/|1 − 5cos²i|, and e_osc never
/// drops below the O(J2) short-period amplitude (e = 0.001: 1.8× the
/// far-field residual at 61°, 4× at 63°). For the Earth the band is
/// 60.51°–66.61° for a 7000 km circular orbit, 61.90°–65.04° for a Molniya
/// orbit (26 560 km, e = 0.7), 62.64°–64.24° at GPS and 62.93°–63.94° at GEO
/// altitude (mirrored about 90° for retrograde orbits). Inside it, use
/// [`osculating_to_mean`] (short-period terms only, no singularity). Mean
/// and osculating inclinations differ by up to ≈ 0.01°, so an orbit that
/// close to an edge may convert in one direction and be rejected in the
/// other.
///
/// # Arguments
///
/// * `osc` — Osculating orbital elements (elliptical; metres, radians)
/// * `mu` — Gravitational parameter (m³/s²); validated, but the first-order
///   map does not depend on it
/// * `j2` — J2 zonal harmonic coefficient (dimensionless)
/// * `r_body` — Central body equatorial radius (m)
///
/// # Returns
///
/// Brouwer mean elements with semi-major axis in metres and angles in
/// radians; Ω, ω and M normalised to `[0, 2π)`, inclination in `[0, π]`.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if any element, `mu`, `j2` or `r_body` is NaN
///   or infinite.
/// * [`FalakError::InvalidParameter`] if the orbit is not elliptical
///   (e outside `[0, 1)`), the semi-major axis, `mu` or `r_body` is not
///   positive, the inclination is outside `[0, π]`, or the inclination is
///   inside the critical-inclination band described above.
/// * [`FalakError::MathError`] if the first-order theory breaks down:
///   γ₂' = (J2/2)(R/p)² > 10⁻² (p = a(1 − e²); impossible for a periapsis
///   above the surface of an Earth-like body, but reached e.g. for e → 1),
///   or a mean semi-major axis ≤ 0 or mean eccentricity ≥ 1.
///
/// # Examples
///
/// Analytic J2 propagation of a LEO over one day:
///
/// ```
/// use falak::orbit::OrbitalElements;
/// use falak::perturbation::{J2_EARTH, R_EARTH};
/// use falak::propagate::{mean_to_osculating, osculating_to_mean_brouwer, propagate_mean_elements};
///
/// let mu = 3.986_004_418e14; // m³/s²
/// let i = 51.6_f64.to_radians();
/// let osc = OrbitalElements::new(7000e3, 0.01, i, 0.3, 0.5, 0.5)?;
/// let mean = osculating_to_mean_brouwer(&osc, mu, J2_EARTH, R_EARTH)?;
/// let mean_1d = propagate_mean_elements(&mean, mu, J2_EARTH, R_EARTH, 86_400.0)?;
/// let osc_1d = mean_to_osculating(&mean_1d, mu, J2_EARTH, R_EARTH)?;
/// let state = falak::kepler::elements_to_state(&osc_1d, mu)?;
/// assert!(state.position.iter().all(|x| x.is_finite()));
///
/// // Near the critical inclination the long-period terms are singular.
/// let critical = OrbitalElements::new(7000e3, 0.01, 63.4_f64.to_radians(), 0.3, 0.5, 0.5)?;
/// assert!(osculating_to_mean_brouwer(&critical, mu, J2_EARTH, R_EARTH).is_err());
/// # Ok::<(), falak::FalakError>(())
/// ```
#[must_use = "returns the Brouwer mean elements"]
#[instrument(level = "trace", skip(osc))]
pub fn osculating_to_mean_brouwer(
    osc: &crate::orbit::OrbitalElements,
    mu: f64,
    j2: f64,
    r_body: f64,
) -> Result<MeanElements> {
    const CTX: &str = "propagate::osculating_to_mean_brouwer";
    require_all_finite(&element_array(osc), CTX)?;
    validate_brouwer_constants(mu, j2, r_body, CTX)?;
    let (a, e, i) = (osc.semi_major_axis, osc.eccentricity, osc.inclination);
    if !(0.0..1.0).contains(&e) {
        return Err(FalakError::InvalidParameter(
            format!("{CTX}: eccentricity must be in [0, 1), got {e}").into(),
        ));
    }
    if a <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{CTX}: semi-major axis must be positive, got {a}").into(),
        ));
    }
    if !(0.0..=PI).contains(&i) {
        return Err(FalakError::InvalidParameter(
            format!("{CTX}: inclination must be in [0, pi], got {i}").into(),
        ));
    }
    check_critical_inclination(a, e, i, j2, r_body, CTX)?;

    let (f, m) = anomalies_from_true(osc.true_anomaly, e);
    let out = brouwer_lyddane_map(
        a,
        e,
        i,
        osc.raan,
        osc.argument_of_periapsis,
        f,
        m,
        j2,
        r_body,
        -1.0,
        true,
    );
    check_brouwer_output(&out, CTX)?;
    let [a, e, i, raan, argp, m] = out;
    Ok(MeanElements {
        semi_major_axis: a,
        eccentricity: e,
        inclination: i,
        raan,
        argument_of_periapsis: argp,
        mean_anomaly: m,
    })
}

/// Convert Brouwer mean elements to osculating elements by adding the
/// first-order J2 short-period and long-period variations
/// (Brouwer–Lyddane).
///
/// The forward map of the theory used by [`osculating_to_mean_brouwer`]
/// (Schaub & Junkins, *Analytical Mechanics of Space Systems*, Appendix F,
/// eqs. F.1–F.22 with the F.11 correction, γ₂ = +(J2/2)(R/a)²), evaluated
/// at the mean elements. The two maps are inverse to first order:
/// `mean_to_osculating(osculating_to_mean_brouwer(x))` reproduces `x` up to
/// O(J2²) — in the tests 1–45 m in position (≤ 2 % of the first-order
/// correction), ≤ 70 m in a and ≤ 3×10⁻⁶ in e and i for LEO to GEO orbits;
/// that residual comes from the short-period part, the long-period terms
/// add < 1 m to it. Use it to turn mean elements advanced by
/// [`propagate_mean_elements`] back into an osculating orbit (analytic J2
/// propagation; see the example of [`osculating_to_mean_brouwer`]).
///
/// Small eccentricities and the critical inclination are handled as in
/// [`osculating_to_mean_brouwer`]: e = 0 gives finite output, and mean
/// inclinations in the band (1 − 5cos²i)² < 100·|γ₂'| (γ₂' from the mean
/// a and e) are rejected.
///
/// # Arguments
///
/// * `mean` — Brouwer mean elements (e.g. from [`osculating_to_mean_brouwer`]
///   and [`propagate_mean_elements`]; metres, radians)
/// * `mu` — Gravitational parameter (m³/s²); validated, but the first-order
///   map does not depend on it
/// * `j2` — J2 zonal harmonic coefficient (dimensionless)
/// * `r_body` — Central body equatorial radius (m)
///
/// # Returns
///
/// Osculating elements (semi-major axis in metres, angles in radians); Ω, ω
/// and the true anomaly normalised to `[0, 2π)`, inclination in `[0, π]`.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] if any mean element, `mu`, `j2` or `r_body` is
///   NaN or infinite.
/// * [`FalakError::InvalidParameter`] if the mean semi-major axis, `mu` or
///   `r_body` is not positive, the mean eccentricity is outside `[0, 1)`, the
///   mean inclination is outside `[0, π]` or inside the critical-inclination
///   band.
/// * [`FalakError::MathError`] if the first-order theory breaks down:
///   γ₂' = (J2/2)(R/p)² > 10⁻² (from the mean a and e), or an osculating
///   semi-major axis ≤ 0 or eccentricity ≥ 1.
/// * Any error from the Kepler-equation solver.
#[must_use = "returns the osculating orbital elements"]
#[instrument(level = "trace", skip(mean))]
pub fn mean_to_osculating(
    mean: &MeanElements,
    mu: f64,
    j2: f64,
    r_body: f64,
) -> Result<crate::orbit::OrbitalElements> {
    const CTX: &str = "propagate::mean_to_osculating";
    validate_mean_fields(
        mean.semi_major_axis,
        mean.eccentricity,
        mean.inclination,
        mean.raan,
        mean.argument_of_periapsis,
        mean.mean_anomaly,
        CTX,
    )?;
    validate_brouwer_constants(mu, j2, r_body, CTX)?;
    let (a, e, i) = (mean.semi_major_axis, mean.eccentricity, mean.inclination);
    check_critical_inclination(a, e, i, j2, r_body, CTX)?;

    let (f, m) = anomalies_from_mean(mean.mean_anomaly, e)?;
    let out = brouwer_lyddane_map(
        a,
        e,
        i,
        mean.raan,
        mean.argument_of_periapsis,
        f,
        m,
        j2,
        r_body,
        1.0,
        true,
    );
    check_brouwer_output(&out, CTX)?;
    let [a, e, i, raan, argp, m] = out;
    let nu = wrap_two_pi(crate::kepler::mean_to_true_anomaly(m, e)?);
    crate::orbit::OrbitalElements::new(a, e, i, raan, argp, nu)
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
    // ── 1.1: the 1.0.x functions are unchanged by the refactor ──────────

    /// Assert that `got` matches golden values (stored as f64 bit patterns,
    /// recorded on x86_64 Linux) to `rel` relative accuracy, with a floor
    /// of `rel` × 1 for elements near zero (angles are O(1) radians).
    ///
    /// Not bit-exact on purpose: these paths call `sin`/`cos`/`atan2`, whose
    /// last bit differs between libm builds and even between CPUs with the
    /// same glibc (glibc picks code paths per CPU) — a GitHub runner returned
    /// a mean eccentricity one ulp away from the recorded value. Any real
    /// change to the formulas moves results by far more than `rel`.
    fn assert_matches_golden(got: [f64; 6], golden: [u64; 6], rel: f64, context: &str) {
        for (k, (g, bits)) in got.iter().zip(golden).enumerate() {
            let want = f64::from_bits(bits);
            let tol = rel * want.abs().max(1.0);
            assert!(
                (g - want).abs() <= tol,
                "{context}: element {k} = {g:e}, recorded {want:e} (diff {:e} > {tol:e})",
                g - want
            );
        }
    }

    /// `osculating_to_mean` must return what it returned in 1.0.1: the
    /// short-period map was refactored to share code with the long-period
    /// one. Values recorded before the refactor; compared to 1e-12 relative
    /// so libm last-bit differences between platforms are tolerated.
    #[test]
    fn osculating_to_mean_matches_1_0() {
        let cases: [([f64; 6], [u64; 6]); 5] = [
            (
                [
                    8000e3,
                    0.1,
                    50_f64.to_radians(),
                    0.3,
                    30_f64.to_radians(),
                    1.0,
                ],
                [
                    0x415e_8a0f_fa1e_5a0c,
                    0x3fb9_abb0_dc5d_9f4e,
                    0x3feb_ef1f_e3b0_0655,
                    0x3fd3_350d_e13d_0631,
                    0x3fe0_dcb7_6c4c_f74c,
                    0x3fea_b81e_d36b_5ca3,
                ],
            ),
            (
                [7e6, 0.0, 51.6_f64.to_radians(), 0.3, 0.0, 1.0],
                [
                    0x415a_b64b_0811_9587,
                    0x3f34_478b_8104_7277,
                    0x3fec_d2c0_6f30_a4f0,
                    0x3fd3_2cf6_777b_ab65,
                    0x3fab_7b83_8e88_fc68,
                    0x3fee_4597_5d21_c683,
                ],
            ),
            (
                [
                    26_560e3,
                    0.7,
                    63.4_f64.to_radians(),
                    0.3,
                    270_f64.to_radians(),
                    4.0,
                ],
                [
                    0x4179_542a_6319_43de,
                    0x3fe6_66a7_0c32_917d,
                    0x3ff1_b443_559e_8630,
                    0x3fd3_2e4a_d896_73a4,
                    0x4012_d97b_78cf_4c7c,
                    0x4015_fb53_b3f5_a0fd,
                ],
            ),
            (
                [
                    7200e3,
                    0.02,
                    120_f64.to_radians(),
                    5.9,
                    40_f64.to_radians(),
                    2.5,
                ],
                [
                    0x415b_70d8_8f24_84b8,
                    0x3f94_ffd9_320b_3dd3,
                    0x4000_c1df_1e26_4457,
                    0x4017_999c_1dd4_c85c,
                    0x3fe5_cfa6_3601_8010,
                    0x4003_f01a_b700_792a,
                ],
            ),
            (
                [7e6, 0.001, 0.0, 0.0, 0.2, 6.0],
                [
                    0x415a_b3eb_7661_cf4c,
                    0x3f3f_6f45_0d3f_4ae9,
                    0x0000_0000_0000_0000,
                    0x0000_0000_0000_0000,
                    0x4003_7f13_6c88_ecb5,
                    0x400e_1bab_a507_d8ec,
                ],
            ),
        ];
        for (x, bits) in cases {
            let o = crate::orbit::OrbitalElements::new(x[0], x[1], x[2], x[3], x[4], x[5]).unwrap();
            let m = osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            let got = [
                m.semi_major_axis,
                m.eccentricity,
                m.inclination,
                m.raan,
                m.argument_of_periapsis,
                m.mean_anomaly,
            ];
            assert_matches_golden(got, bits, 1e-12, &format!("osculating_to_mean {x:?}"));
        }
    }

    /// `encke` must return what it returned in 1.0.1 (its RK4 step now lives
    /// in a helper shared with `encke_rectified`). Values recorded before the
    /// refactor; compared to 1e-11 relative (70 µm in position over these
    /// arcs) so libm differences accumulated over thousands of Kepler solves
    /// are tolerated.
    #[test]
    fn encke_matches_1_0() {
        let cases: [(f64, f64, [u64; 6]); 3] = [
            (
                6.0 * 3600.0,
                10.0,
                [
                    0x4156_c5c3_b6af_cd45,
                    0xc13a_a50b_5d97_3f1f,
                    0xc148_a0ca_5998_ab07,
                    0x40a3_c5c9_382a_c86c,
                    0x40bb_708a_da7b_09fb,
                    0x408f_ed6a_c18b_59b9,
                ],
            ),
            (
                -3600.0,
                10.0,
                [
                    0xc152_b765_887b_2c90,
                    0xc153_03af_7ea1_cd5f,
                    0x4128_5f1c_49db_a96b,
                    0x40b1_3bc9_2e9a_4484,
                    0xc0b3_6595_1dd1_125c,
                    0xc0ab_4595_2601_7feb,
                ],
            ),
            (
                1234.5,
                7.0,
                [
                    0xc156_e02f_ef86_513f,
                    0x4137_c6af_5e1f_a069,
                    0x4148_7f85_838d_4a04,
                    0xc0a3_1a10_1d74_a778,
                    0xc0bb_b680_4bb8_2af5,
                    0xc08e_96ca_b2d0_6bc4,
                ],
            ),
        ];
        for (t, dt, bits) in cases {
            let s = encke(&leo_elements(), MU_EARTH, t, dt, &j2_only).unwrap();
            let [px, py, pz] = s.position;
            let [vx, vy, vz] = s.velocity;
            assert_matches_golden(
                [px, py, pz, vx, vy, vz],
                bits,
                1e-11,
                &format!("encke t={t}"),
            );
        }
    }

    // ── 1.1: Brouwer long-period terms ──────────────────────────────────

    fn mean_row(m: &MeanElements) -> [f64; 6] {
        [
            m.semi_major_axis,
            m.eccentricity,
            m.inclination,
            m.raan,
            m.argument_of_periapsis,
            m.mean_anomaly,
        ]
    }

    /// Period of the apsidal rotation 2π/|ω̇| (s) at first order.
    fn apsidal_period(a: f64, e: f64, i: f64) -> f64 {
        let m0 = MeanElements::new(a, e, i, 0.0, 0.0, 0.0).unwrap();
        let m1 = propagate_mean_elements(&m0, MU_EARTH, J2_EARTH, R_EARTH, 1000.0).unwrap();
        TAU / (wrap_pi(m1.argument_of_periapsis) / 1000.0).abs()
    }

    /// Integrate the J2 problem (Cowell RK4, step ≈ `step` s) over `span`
    /// seconds and sample the short-period-only and the Brouwer mean elements
    /// `[a, e, i, Ω, ω, M]` every 0.737 orbits (so that the samples fall at
    /// all orbital phases).
    #[allow(clippy::type_complexity)]
    fn sample_long_arc(
        elem: &crate::orbit::OrbitalElements,
        span: f64,
        step: f64,
    ) -> (Vec<f64>, Vec<[f64; 6]>, Vec<[f64; 6]>) {
        let period = crate::kepler::orbital_period(elem.semi_major_axis, MU_EARTH).unwrap();
        let h = 0.737 * period;
        let substeps = (h / step).round();
        let mut state = crate::kepler::elements_to_state(elem, MU_EARTH).unwrap();
        let (mut ts, mut sp, mut br) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..=(span / h).ceil() as usize {
            if k > 0 {
                state = cowell(&state, MU_EARTH, h, h / substeps, Some(&j2_only)).unwrap();
            }
            let o = crate::kepler::state_to_elements(&state, MU_EARTH).unwrap();
            ts.push(k as f64 * h);
            sp.push(mean_row(
                &osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap(),
            ));
            br.push(mean_row(
                &osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap(),
            ));
        }
        (ts, sp, br)
    }

    /// Peak-to-peak spreads `[a, e, i, Ω, ω, M, ω+M]` of sampled elements,
    /// after averaging over blocks of `window` consecutive samples (1 = raw;
    /// 15 samples ≈ 11 orbits removes the residual short-period content).
    /// Angles are unwrapped and their least-squares secular trend removed.
    fn arc_spreads(ts: &[f64], rows: &[[f64; 6]], window: usize) -> [f64; 7] {
        let block = |v: &[f64]| -> Vec<f64> {
            v.chunks_exact(window)
                .map(|c| c.iter().sum::<f64>() / window as f64)
                .collect()
        };
        let tb = block(ts);
        std::array::from_fn(|j| {
            let col: Vec<f64> = if j == 6 {
                rows.iter().map(|r| r[4] + r[5]).collect()
            } else {
                rows.iter().map(|r| r[j]).collect()
            };
            if j < 3 {
                spread(&block(&col))
            } else {
                let mut un: Vec<f64> = Vec::with_capacity(col.len());
                for &x in &col {
                    let next = un.last().map_or(x, |&p| p + wrap_pi(x - p));
                    un.push(next);
                }
                detrended_spread(&tb, &block(&un))
            }
        })
    }

    /// Core validation of the long-period terms (truth: RK4 integration of
    /// the J2 problem over a full apsidal-rotation period, 104 days for
    /// a = 8000 km, e = 0.1, i = 45°). The short-period-only mean elements
    /// still oscillate with the apsidal rotation (sin 2ω / cos 2ω); the
    /// Brouwer mean elements must not. Measured (raw / orbit-averaged):
    /// e 1.95e-5 → 7.9e-7 / 1.86e-5 → 1.0e-7; i 2.31e-6 → 4.2e-7 /
    /// 1.87e-6 → 3.1e-8; Ω 5.2e-6 → 1.2e-6 / 4.5e-6 → 8.7e-8;
    /// ω 2.2e-4 → 9.7e-6 / 2.1e-4 → 1.1e-6; M 2.1e-4 → 8.2e-6 /
    /// 2.1e-4 → 1.2e-6 (rad; Ω, ω, M detrended).
    #[test]
    fn osculating_to_mean_brouwer_removes_long_period_j2() {
        let (a, e, i) = (8000e3, 0.1, 45_f64.to_radians());
        let elem =
            crate::orbit::OrbitalElements::new(a, e, i, 0.3, 30_f64.to_radians(), 0.0).unwrap();
        let t_aps = apsidal_period(a, e, i);
        assert!((t_aps / 86400.0 - 104.3).abs() < 0.5, "T_aps {t_aps}");
        let (ts, sp, br) = sample_long_arc(&elem, 1.02 * t_aps, 5.0);
        let (sp_raw, br_raw) = (arc_spreads(&ts, &sp, 1), arc_spreads(&ts, &br, 1));
        let (sp_avg, br_avg) = (arc_spreads(&ts, &sp, 15), arc_spreads(&ts, &br, 15));
        let names = ["a", "e", "i", "Ω", "ω", "M", "ω+M"];

        // The short-period-only elements carry the long-period oscillation
        // with the first-order amplitudes (peak-to-peak 2|δe_lp|, 2|δi_lp|):
        // an independent check of the F.8 / F.10 coefficients.
        let gamma2p = 0.5 * J2_EARTH * (R_EARTH / a).powi(2) / (1.0 - e * e).powi(2);
        let (s, c) = i.sin_cos();
        let ratio = (1.0 - 15.0 * c * c) / (1.0 - 5.0 * c * c);
        let de_pp = 2.0 * gamma2p / 8.0 * e * (1.0 - e * e) * s * s * ratio.abs();
        let di_pp = 2.0 * gamma2p / 8.0 * e * e * s * c * ratio.abs();
        assert!(
            (sp_avg[1] / de_pp - 1.0).abs() < 0.05,
            "e: {} vs {de_pp}",
            sp_avg[1]
        );
        assert!(
            (sp_avg[2] / di_pp - 1.0).abs() < 0.05,
            "i: {} vs {di_pp}",
            sp_avg[2]
        );

        // Raw: e, ω, M at least 10× flatter, i and Ω at least 3×.
        for (k, factor) in [(1, 10.0), (2, 3.0), (3, 3.0), (4, 10.0), (5, 10.0)] {
            assert!(
                br_raw[k] * factor < sp_raw[k],
                "raw {}: Brouwer {:.3e} vs short-period-only {:.3e}",
                names[k],
                br_raw[k],
                sp_raw[k]
            );
        }
        // Orbit-averaged (short-period residual removed): ≥ 40× flatter.
        for k in 1..6 {
            assert!(
                br_avg[k] * 40.0 < sp_avg[k],
                "averaged {}: Brouwer {:.3e} vs short-period-only {:.3e}",
                names[k],
                br_avg[k],
                sp_avg[k]
            );
        }
        // Absolute O(J2²) bounds on the Brouwer elements.
        assert!(br_raw[1] < 1.5e-6 && br_raw[2] < 8e-7, "{br_raw:?}");
        assert!(
            br_avg[1] < 3e-7 && br_avg[2] < 1e-7 && br_avg[3] < 3e-7,
            "{br_avg:?}"
        );
        // a has no long-period term; ω + M only an O(e²) one.
        assert!((br_raw[0] - sp_raw[0]).abs() < 1e-6 * sp_raw[0]);
    }

    /// Retrograde mirror (i → π − i) of the case above, over 40 days
    /// (orbit-averaged e: 1.77e-5 → 9.0e-8, Ω: 2.5e-6 → 7.9e-8 rad).
    #[test]
    fn osculating_to_mean_brouwer_retrograde_long_period() {
        let (a, e, i) = (8000e3, 0.1, 135_f64.to_radians());
        let elem =
            crate::orbit::OrbitalElements::new(a, e, i, 0.3, 30_f64.to_radians(), 0.0).unwrap();
        let (ts, sp, br) = sample_long_arc(&elem, 40.0 * 86400.0, 5.0);
        let (sp_avg, br_avg) = (arc_spreads(&ts, &sp, 15), arc_spreads(&ts, &br, 15));
        for k in 1..6 {
            assert!(
                br_avg[k] * 20.0 < sp_avg[k],
                "element {k}: {br_avg:?} vs {sp_avg:?}"
            );
        }
    }
    /// Transcription check of the full map (short + long period, both
    /// directions) against an independent line-by-line Python port of AVS
    /// Lab Basilisk's `clMeanOscMap` (orbitalMotion.c, same Schaub & Junkins
    /// App. F equations with the F.11 erratum). Columns: a, e, i, Ω, ω, M.
    #[test]
    fn brouwer_map_matches_basilisk_port() {
        let d = f64::to_radians;
        let cases: [([f64; 6], f64, [f64; 6]); 10] = [
            (
                [8000e3, 0.1, d(45.0), 0.3, d(30.0), 1.0],
                -1.0,
                [
                    8004697.050014163,
                    0.1001335201331212,
                    0.7856782714807665,
                    0.3001262525915403,
                    0.5250923060135875,
                    0.8367789109536716,
                ],
            ),
            (
                [8000e3, 0.1, d(45.0), 0.3, d(30.0), 1.0],
                1.0,
                [
                    7995302.949985837,
                    0.0998667695137086,
                    0.7851180847759569,
                    0.29987366200693083,
                    0.5221007907529667,
                    0.8401827146817151,
                ],
            ),
            (
                [7000e3, 0.001, d(51.6), 2.0, 0.5, 4.0],
                -1.0,
                [
                    7005271.851883311,
                    0.0006565350956851694,
                    0.9008887163541951,
                    1.9998259308140651,
                    6.273105998627317,
                    4.511446406840361,
                ],
            ),
            (
                [7000e3, 0.001, d(51.6), 2.0, 0.5, 4.0],
                1.0,
                [
                    6994728.148116689,
                    0.0014625326118733282,
                    0.9002911225970466,
                    2.0001741768097965,
                    0.7210570929294082,
                    3.780604395535112,
                ],
            ),
            (
                [26_560e3, 0.7, d(50.0), 0.3, d(270.0), 3.0],
                -1.0,
                [
                    26560807.660946745,
                    0.70002220264177,
                    0.8726518189619755,
                    0.3001109082411949,
                    4.712298100601536,
                    2.5773249428237324,
                ],
            ),
            (
                [26_560e3, 0.7, d(50.0), 0.3, d(270.0), 3.0],
                1.0,
                [
                    26559192.339053255,
                    0.6999777974528772,
                    0.8726774445420785,
                    0.2998890948062019,
                    4.712479856382812,
                    2.577348198815065,
                ],
            ),
            (
                [7200e3, 0.02, d(140.0), 5.9, d(40.0), 2.5],
                -1.0,
                [
                    7196515.771737762,
                    0.02072999138433732,
                    2.4437665511910067,
                    5.900014628051727,
                    0.6729201105096525,
                    2.5009304721479366,
                ],
            ),
            (
                [7200e3, 0.02, d(140.0), 5.9, d(40.0), 2.5],
                1.0,
                [
                    7203484.228262238,
                    0.0192836223519919,
                    2.4431553372408685,
                    5.899985384225538,
                    0.7252308423397178,
                    2.448723793829828,
                ],
            ),
            (
                [9000e3, 0.3, d(5.0), 1.0, 2.0, 0.2],
                -1.0,
                [
                    8991711.597231047,
                    0.2985982556387452,
                    0.08728566358249858,
                    1.0007875076027637,
                    1.9982413285792409,
                    0.10383966252683377,
                ],
            ),
            (
                [9000e3, 0.3, d(5.0), 1.0, 2.0, 0.2],
                1.0,
                [
                    9008288.402768953,
                    0.3014019303051628,
                    0.0872473158030203,
                    0.9992121464839872,
                    2.001751659646257,
                    0.10226508143878055,
                ],
            ),
        ];
        for (x, sign, want) in cases {
            let (f, m) = anomalies_from_true(x[5], x[1]);
            let got = brouwer_lyddane_map(
                x[0], x[1], x[2], x[3], x[4], f, m, J2_EARTH, R_EARTH, sign, true,
            );
            assert!(
                (got[0] - want[0]).abs() < 1e-7,
                "{x:?} a: {} vs {}",
                got[0],
                want[0]
            );
            for k in 1..3 {
                assert!((got[k] - want[k]).abs() < 1e-13, "{x:?} [{k}]: {got:?}");
            }
            for k in 3..6 {
                assert!(
                    wrap_pi(got[k] - want[k]).abs() < 1e-12,
                    "{x:?} [{k}]: {got:?}"
                );
            }
            if sign < 0.0 {
                let o =
                    crate::orbit::OrbitalElements::new(x[0], x[1], x[2], x[3], x[4], x[5]).unwrap();
                let m = osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
                assert_eq!(mean_row(&m), got);
            }
        }
    }

    /// mean_to_osculating ∘ osculating_to_mean_brouwer = identity + O(J2²).
    /// The residual must be tiny compared with the first-order correction
    /// itself (the distance between the osculating and the mean orbit).
    /// Measured |Δr|: 4.2 m (8000 km, e = 0.1), 4.4 m (7000 km, e = 0.001),
    /// 17 m (circular, 98°), 0.9 m (26 560 km, e = 0.7), 13 m (retrograde
    /// 140°), 28 m (9000 km, e = 0.3, 5°), 0.03 m (GEO), 45 m (500 km
    /// altitude, 75°; 1.7 % of the 2.6 km correction); |Δa| ≤ 69 m.
    #[test]
    fn mean_to_osculating_inverts_osculating_to_mean_brouwer() {
        let d = f64::to_radians;
        let cases = [
            [8000e3, 0.1, d(45.0), 0.3, d(30.0), 2.0],
            [7000e3, 0.001, d(51.6), 2.0, 0.5, 4.0],
            [7000e3, 0.0, d(98.0), 1.0, 0.0, 1.0],
            [26_560e3, 0.7, d(50.0), 0.3, d(270.0), 3.0],
            [7200e3, 0.02, d(140.0), 5.9, d(40.0), 2.5],
            [9000e3, 0.3, d(5.0), 1.0, 2.0, 0.2],
            [42_164e3, 2e-4, d(0.05), 1.0, 2.0, 3.0],
            [6878e3, 0.05, d(75.0), 4.0, 5.0, 6.0],
        ];
        for x in cases {
            let o = crate::orbit::OrbitalElements::new(x[0], x[1], x[2], x[3], x[4], x[5]).unwrap();
            let mean = osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            let back = mean_to_osculating(&mean, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            let r0 = crate::kepler::elements_to_state(&o, MU_EARTH).unwrap();
            let r1 = crate::kepler::elements_to_state(&back, MU_EARTH).unwrap();
            // The mean orbit read as an osculating one (size of the correction).
            let nu_mean =
                crate::kepler::mean_to_true_anomaly(mean.mean_anomaly, mean.eccentricity).unwrap();
            let as_osc = crate::orbit::OrbitalElements::new(
                mean.semi_major_axis,
                mean.eccentricity,
                mean.inclination,
                mean.raan,
                mean.argument_of_periapsis,
                nu_mean,
            )
            .unwrap();
            let rm = crate::kepler::elements_to_state(&as_osc, MU_EARTH).unwrap();
            let err = dist(r0.position, r1.position);
            let corr = dist(r0.position, rm.position);
            let verr = dist(r0.velocity, r1.velocity);
            let da = back.semi_major_axis - o.semi_major_axis;
            let de = back.eccentricity - o.eccentricity;
            let di = back.inclination - o.inclination;
            assert!(
                err < 0.02 * corr && err < 50.0,
                "position round trip {err} m"
            );
            assert!(verr < 0.03, "velocity round trip {verr} m/s");
            assert!(da.abs() < 100.0 && de.abs() < 3e-6 && di.abs() < 3e-6);
            // The residual is that of the short-period map's γ₂ → −γ₂
            // inversion; the long-period terms add < 1 m to it.
            let (f, m) = anomalies_from_true(x[5], x[1]);
            let sp = brouwer_lyddane_map(
                x[0], x[1], x[2], x[3], x[4], f, m, J2_EARTH, R_EARTH, -1.0, false,
            );
            let (f, m) = anomalies_from_mean(sp[5], sp[1]).unwrap();
            let o = brouwer_lyddane_map(
                sp[0], sp[1], sp[2], sp[3], sp[4], f, m, J2_EARTH, R_EARTH, 1.0, false,
            );
            let nu = crate::kepler::mean_to_true_anomaly(o[5], o[1]).unwrap();
            let sp_back =
                crate::orbit::OrbitalElements::new(o[0], o[1], o[2], o[3], o[4], nu).unwrap();
            let r_sp = crate::kepler::elements_to_state(&sp_back, MU_EARTH).unwrap();
            let err_sp = dist(r0.position, r_sp.position);
            assert!(
                (err - err_sp).abs() < 1.0,
                "full {err} m vs short-period only {err_sp} m"
            );
        }
    }

    /// Complete analytic J2 propagation (osc → Brouwer mean → secular rates
    /// → osc → state) against Cowell RK4 with J2 (dt = 5 s) over one day for
    /// a LEO, compared with plain two-body propagation of the initial
    /// osculating elements. Measured: 5 m at t = 0 (round trip), 113 m /
    /// 250 m / 293 m / 494 m after 6 / 12 / 18 / 24 h, against 100 km /
    /// 230 km / 193 km / 492 km for two-body.
    #[test]
    fn analytic_j2_propagation_matches_integration() {
        let elem = crate::orbit::OrbitalElements::new(
            7000e3,
            0.01,
            51.6_f64.to_radians(),
            0.3,
            30_f64.to_radians(),
            0.5,
        )
        .unwrap();
        let mean0 = osculating_to_mean_brouwer(&elem, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
        let mut truth = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
        let (mut max_an, mut max_kep, mut end) = (0.0_f64, 0.0_f64, (0.0, 0.0));
        for hour in 0..=24 {
            let t = f64::from(hour) * 3600.0;
            if hour > 0 {
                truth = cowell(&truth, MU_EARTH, 3600.0, 5.0, Some(&j2_only)).unwrap();
            }
            let mean_t = propagate_mean_elements(&mean0, MU_EARTH, J2_EARTH, R_EARTH, t).unwrap();
            let osc_t = mean_to_osculating(&mean_t, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            let analytic = crate::kepler::elements_to_state(&osc_t, MU_EARTH).unwrap();
            let kep = kepler_to_state(&elem, MU_EARTH, t).unwrap();
            let (e_an, e_kep) = (
                dist(analytic.position, truth.position),
                dist(kep.position, truth.position),
            );
            max_an = max_an.max(e_an);
            max_kep = max_kep.max(e_kep);
            end = (e_an, e_kep);
        }
        assert!(
            end.0 < 1000.0 && max_an < 1000.0,
            "analytic J2 error {max_an} m"
        );
        assert!(end.1 > 100_000.0, "two-body error {} m", end.1);
        assert!(max_an * 100.0 < max_kep);
    }
    /// Edges of the critical-inclination band for (a, e): the inclinations
    /// where (1 − 5cos²i)² = 100·γ₂', prograde `[lower, upper]` (radians).
    fn critical_band_edges(a: f64, e: f64) -> [f64; 2] {
        let gamma2p = 0.5 * J2_EARTH * (R_EARTH / a).powi(2) / (1.0 - e * e).powi(2);
        let w = (CRITICAL_BAND_FACTOR * gamma2p).sqrt();
        [
            ((1.0 + w) / 5.0).sqrt().acos(),
            ((1.0 - w) / 5.0).sqrt().acos(),
        ]
    }

    /// Inside the band both conversions return InvalidParameter; just
    /// outside they return finite elements whose long-period corrections are
    /// still small. Also pins the documented band widths for the Earth.
    #[test]
    fn brouwer_rejects_critical_inclination_band() {
        let i_crit = (1.0 / 5.0_f64.sqrt()).acos();
        for (a, e, lo_deg, hi_deg) in [
            (7000e3, 0.0, 60.51, 66.61),
            (8000e3, 0.1, 60.84, 66.23),
            (26_560e3, 0.7, 61.90, 65.04),
            (26_560e3, 0.0, 62.64, 64.24),
            (42_164e3, 0.0, 62.93, 63.94),
        ] {
            let [lo, hi] = critical_band_edges(a, e);
            assert!(
                (lo.to_degrees() - lo_deg).abs() < 0.01 && (hi.to_degrees() - hi_deg).abs() < 0.01,
                "a={a} e={e}: band {}°–{}°",
                lo.to_degrees(),
                hi.to_degrees()
            );
        }

        let (a, e) = (7000e3, 0.01);
        let [lo, hi] = critical_band_edges(a, e);
        let eps = 0.01_f64.to_radians();
        let inside = [
            i_crit,
            lo + eps,
            hi - eps,
            PI - i_crit,
            PI - lo - eps,
            PI - hi + eps,
        ];
        // Mean and osculating i differ by up to ≈ 0.01°, so near the edge
        // the round trip can cross it: test 0.1° outside.
        let out = 0.1_f64.to_radians();
        let outside = [lo - out, hi + out, PI - lo + out, PI - hi - out];
        for i in inside {
            let o = crate::orbit::OrbitalElements::new(a, e, i, 0.3, 1.0, 2.0).unwrap();
            assert!(
                matches!(
                    osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH),
                    Err(FalakError::InvalidParameter(_))
                ),
                "osc → mean at i = {}°",
                i.to_degrees()
            );
            let m = MeanElements::new(a, e, i, 0.3, 1.0, 2.0).unwrap();
            assert!(
                matches!(
                    mean_to_osculating(&m, MU_EARTH, J2_EARTH, R_EARTH),
                    Err(FalakError::InvalidParameter(_))
                ),
                "mean → osc at i = {}°",
                i.to_degrees()
            );
            // The short-period-only map has no such restriction.
            assert!(osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).is_ok());
        }
        for i in outside {
            for argp in [0.4, 1.2, 2.0, 2.8] {
                let o = crate::orbit::OrbitalElements::new(a, e, i, 0.3, argp, 2.0).unwrap();
                let mean = osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
                let sp = osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
                // The long-period part (Brouwer − short-period-only) stays small.
                assert!(mean_row(&mean).iter().all(|x| x.is_finite()));
                assert!(
                    (mean.eccentricity - sp.eccentricity).abs() < 1e-5,
                    "{mean:?}"
                );
                assert!((mean.inclination - sp.inclination).abs() < 1e-6, "{mean:?}");
                assert!(wrap_pi(mean.raan - sp.raan).abs() < 1e-6, "{mean:?}");
                let du = wrap_pi(
                    mean.argument_of_periapsis + mean.mean_anomaly
                        - sp.argument_of_periapsis
                        - sp.mean_anomaly,
                );
                assert!(du.abs() < 1e-6, "ω + M: {du}");
                let back = mean_to_osculating(&mean, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
                let r0 = crate::kepler::elements_to_state(&o, MU_EARTH).unwrap();
                let r1 = crate::kepler::elements_to_state(&back, MU_EARTH).unwrap();
                assert!(dist(r0.position, r1.position) < 30.0);
            }
        }
        // Without J2 there are no long-period terms and no band.
        let o = crate::orbit::OrbitalElements::new(a, e, i_crit, 0.3, 1.0, 2.0).unwrap();
        let m = osculating_to_mean_brouwer(&o, MU_EARTH, 0.0, R_EARTH).unwrap();
        assert!((m.inclination - i_crit).abs() < 1e-15 && (m.eccentricity - e).abs() < 1e-15);
        let back = mean_to_osculating(&m, MU_EARTH, 0.0, R_EARTH).unwrap();
        assert!((back.true_anomaly - 2.0).abs() < 1e-12, "{back:?}");
    }

    /// e = 0 (and tiny e) must give finite, in-range, continuous output in
    /// both directions; the long-period terms are O(e) so at e = 0 the
    /// Brouwer map coincides with the short-period-only one. Equatorial and
    /// retrograde-equatorial orbits stay finite too.
    #[test]
    fn brouwer_conversions_near_circular_and_equatorial() {
        let i = 51.6_f64.to_radians();
        let mk = |e: f64| {
            let o = crate::orbit::OrbitalElements::new(7e6, e, i, 0.3, 0.0, 1.0).unwrap();
            (
                osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap(),
                osculating_to_mean(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap(),
            )
        };
        let ((b0, s0), (b1, _)) = (mk(0.0), mk(1e-9));
        for m in [&b0, &b1] {
            assert!(m.semi_major_axis.is_finite() && (0.0..1.0).contains(&m.eccentricity));
            assert!((0.0..=PI).contains(&m.inclination));
            for ang in [m.raan, m.argument_of_periapsis, m.mean_anomaly] {
                assert!((0.0..TAU).contains(&ang), "angle {ang}");
            }
        }
        for k in 0..6 {
            assert!(
                wrap_pi(mean_row(&b0)[k] - mean_row(&s0)[k]).abs() < 1e-12,
                "e = 0: Brouwer {b0:?} vs short-period {s0:?}"
            );
        }
        assert!((b0.eccentricity - b1.eccentricity).abs() < 1e-8);
        let u = |m: &MeanElements| m.argument_of_periapsis + m.mean_anomaly;
        assert!(wrap_pi(u(&b0) - u(&b1)).abs() < 1e-7);

        // Mean → osculating from a circular mean orbit.
        let circ = MeanElements::new(7e6, 0.0, i, 0.3, 0.0, 1.0).unwrap();
        let o = mean_to_osculating(&circ, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
        assert!(o.eccentricity > 0.0 && o.eccentricity < 2e-3, "{o:?}");
        assert!((0.0..TAU).contains(&o.true_anomaly));
        let s = crate::kepler::elements_to_state(&o, MU_EARTH).unwrap();
        assert!(s.position.iter().chain(&s.velocity).all(|x| x.is_finite()));

        for (e, inc) in [
            (0.0, 0.0),
            (0.0, PI),
            (0.01, 0.0),
            (0.01, PI),
            (0.0, FRAC_PI_2),
        ] {
            let o = crate::orbit::OrbitalElements::new(7e6, e, inc, 0.3, 0.2, 1.0).unwrap();
            let m = osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            assert!(
                (0.0..=PI).contains(&m.inclination)
                    && (m.inclination - inc).abs() < 1e-2
                    && (0.0..1.0).contains(&m.eccentricity),
                "e={e} i={inc}: {m:?}"
            );
            let back = mean_to_osculating(&m, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
            let r0 = crate::kepler::elements_to_state(&o, MU_EARTH).unwrap();
            let r1 = crate::kepler::elements_to_state(&back, MU_EARTH).unwrap();
            let err = dist(r0.position, r1.position);
            assert!(err < 50.0, "e={e} i={inc}: round trip {err} m");
        }
    }

    /// J2 = 0 is the identity in both directions (M ↔ ν converted exactly).
    #[test]
    fn brouwer_conversions_without_j2_are_identity() {
        let o = crate::orbit::OrbitalElements::new(8e6, 0.2, 0.7, 1.1, 2.2, 3.0).unwrap();
        let m = osculating_to_mean_brouwer(&o, MU_EARTH, 0.0, R_EARTH).unwrap();
        let m_expected = crate::kepler::true_to_mean_anomaly(3.0, 0.2);
        assert!((m.semi_major_axis - 8e6).abs() < 1e-6);
        assert!((m.eccentricity - 0.2).abs() < 1e-15);
        assert!((m.inclination - 0.7).abs() < 1e-14);
        assert!(wrap_pi(m.raan - 1.1).abs() < 1e-14);
        assert!(wrap_pi(m.argument_of_periapsis - 2.2).abs() < 1e-13);
        assert!(wrap_pi(m.mean_anomaly - m_expected).abs() < 1e-13);
        let back = mean_to_osculating(&m, MU_EARTH, 0.0, R_EARTH).unwrap();
        assert!((back.semi_major_axis - 8e6).abs() < 1e-6);
        assert!((back.eccentricity - 0.2).abs() < 1e-15);
        assert!(wrap_pi(back.argument_of_periapsis - 2.2).abs() < 1e-13);
        assert!(wrap_pi(back.true_anomaly - 3.0).abs() < 1e-12);
    }

    #[test]
    fn brouwer_conversions_reject_invalid_inputs() {
        let o = leo_elements();
        let m = osculating_to_mean_brouwer(&o, MU_EARTH, J2_EARTH, R_EARTH).unwrap();
        for (mu, j2, r) in [
            (f64::NAN, J2_EARTH, R_EARTH),
            (MU_EARTH, f64::INFINITY, R_EARTH),
            (MU_EARTH, J2_EARTH, f64::NEG_INFINITY),
        ] {
            assert!(matches!(
                osculating_to_mean_brouwer(&o, mu, j2, r),
                Err(FalakError::NonFinite { .. })
            ));
            assert!(matches!(
                mean_to_osculating(&m, mu, j2, r),
                Err(FalakError::NonFinite { .. })
            ));
        }
        for (mu, r) in [(0.0, R_EARTH), (-1.0, R_EARTH), (MU_EARTH, 0.0)] {
            assert!(matches!(
                osculating_to_mean_brouwer(&o, mu, J2_EARTH, r),
                Err(FalakError::InvalidParameter(_))
            ));
            assert!(matches!(
                mean_to_osculating(&m, mu, J2_EARTH, r),
                Err(FalakError::InvalidParameter(_))
            ));
        }
        let mut bad = leo_elements();
        bad.true_anomaly = f64::NAN;
        assert!(matches!(
            osculating_to_mean_brouwer(&bad, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        let hyp = crate::orbit::OrbitalElements::new(-1e7, 1.5, 0.0, 0.0, 0.0, 0.5).unwrap();
        assert!(matches!(
            osculating_to_mean_brouwer(&hyp, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        let mut bad_m = m.clone();
        bad_m.mean_anomaly = f64::INFINITY;
        assert!(matches!(
            mean_to_osculating(&bad_m, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
        bad_m = m.clone();
        bad_m.eccentricity = 1.0;
        assert!(matches!(
            mean_to_osculating(&bad_m, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        bad_m = m.clone();
        bad_m.inclination = -0.1;
        assert!(matches!(
            mean_to_osculating(&bad_m, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        // Theory breakdown is reported, not returned as e ≥ 1.
        let extreme = crate::orbit::OrbitalElements::new(7e6, 0.999_9, 0.5, 0.0, 0.0, 0.0).unwrap();
        assert!(matches!(
            osculating_to_mean_brouwer(&extreme, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::MathError(_))
        ));
        let extreme_m = MeanElements::new(7e6, 0.999_9, 0.5, 0.0, 0.0, 0.0).unwrap();
        assert!(matches!(
            mean_to_osculating(&extreme_m, MU_EARTH, J2_EARTH, R_EARTH),
            Err(FalakError::MathError(_))
        ));
    }
    // ── 1.1: Encke with rectification ───────────────────────────────────

    /// J2 plus a simple exponential-atmosphere drag (ρ = 3×10⁻¹² kg/m³ at
    /// 400 km, H = 60 km, Cd = 2.2, A/m = 0.02 m²/kg, inertial velocity).
    fn j2_and_drag(pos: [f64; 3], vel: [f64; 3], t: f64) -> [f64; 3] {
        let r = dot3(pos, pos).sqrt();
        let rho = 3e-12 * (-(r - R_EARTH - 400e3) / 60e3).exp();
        let k = -0.5 * rho * 2.2 * 0.02 * dot3(vel, vel).sqrt();
        let j2 = j2_only(pos, vel, t);
        std::array::from_fn(|i| j2[i] + k * vel[i])
    }

    /// The f-and-g reference used after a rectification must reproduce the
    /// analytic Kepler propagation (independent implementation through
    /// classical elements), forward, backward and over many revolutions.
    #[test]
    fn kepler_arc_matches_kepler_to_state() {
        let d = f64::to_radians;
        let orbits = [
            [7e6, 0.01, 0.5, 1.0, 0.5, 0.3],
            [7e6, 0.0, 0.0, 0.0, 0.0, 2.0],
            [26_560e3, 0.74, 1.1, 0.0, 4.7, 3.0],
            [40_000e3, 0.95, 0.5, 0.2, 0.1, 0.0],
            [7200e3, 0.02, d(140.0), 5.9, d(40.0), 2.5],
        ];
        for x in orbits {
            let elem =
                crate::orbit::OrbitalElements::new(x[0], x[1], x[2], x[3], x[4], x[5]).unwrap();
            let s0 = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
            let epoch = 1234.5;
            let arc = KeplerArc::new(&s0, epoch, MU_EARTH, "test").unwrap();
            for dt in [0.0, 10.0, -10.0, 1000.0, -3000.0, 2.5e5, -2.5e5] {
                let got = arc.state_at(epoch + dt).unwrap();
                let want = kepler_to_state(&elem, MU_EARTH, dt).unwrap();
                let r = dot3(want.position, want.position).sqrt();
                let v = dot3(want.velocity, want.velocity).sqrt();
                let (ep, ev) = (
                    dist(got.position, want.position),
                    dist(got.velocity, want.velocity),
                );
                assert!(ep < 1e-9 * r.max(x[0]), "{x:?} dt={dt}: |Δr| {ep} m");
                assert!(ev < 1e-9 * v.max(1e3), "{x:?} dt={dt}: |Δv| {ev} m/s");
            }
        }
        // Escape and rectilinear states are not elliptic references.
        let hyper = StateVector::new([7e6, 0.0, 0.0], [0.0, 12e3, 0.0]);
        assert!(matches!(
            KeplerArc::new(&hyper, 0.0, MU_EARTH, "test"),
            Err(FalakError::MathError(_))
        ));
        let radial = StateVector::new([7e6, 0.0, 0.0], [1e3, 0.0, 0.0]);
        assert!(matches!(
            KeplerArc::new(&radial, 0.0, MU_EARTH, "test"),
            Err(FalakError::MathError(_))
        ));
    }

    /// With a threshold that is never reached, `encke_rectified` is `encke`,
    /// bit for bit (same steps, same reference, same arithmetic).
    #[test]
    fn encke_rectified_without_rectification_is_bit_identical() {
        let elem = leo_elements();
        for (t, dt) in [
            (6.0 * 3600.0, 10.0),
            (-3600.0, 10.0),
            (1234.5, 7.0),
            (0.0, 10.0),
        ] {
            let plain = encke(&elem, MU_EARTH, t, dt, &j2_only).unwrap();
            let (rect, n) = encke_rectified_counted(&elem, MU_EARTH, t, dt, &j2_only, 1e3).unwrap();
            assert_eq!(n, 0);
            assert_eq!(rect, plain, "t={t}, dt={dt}");
            let public = encke_rectified(&elem, MU_EARTH, t, dt, &j2_only, 1e3).unwrap();
            assert_eq!(public, plain);
        }
    }

    /// Long arc at a coarse step: a 400 km LEO with J2 and drag over three
    /// days at dt = 60 s against Cowell RK4 at dt = 2 s (which agrees with
    /// dt = 1 s to 2 mm). Measured: two-body 2122 km off, Cowell (60 s)
    /// 19.0 km, plain Encke 30.3 km (its deviation grows to ~2000 km);
    /// rectified 1e-2: 160 m (28 rectifications), 1e-3: 51 m (165),
    /// 1e-4: 7.4 m (746).
    #[test]
    fn encke_rectified_long_arc_beats_plain_encke() {
        let elem = crate::orbit::OrbitalElements::new(
            R_EARTH + 400e3,
            0.0005,
            51.6_f64.to_radians(),
            0.3,
            0.5,
            1.0,
        )
        .unwrap();
        let s0 = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();
        let t = 3.0 * 86400.0;
        let dt = 60.0;
        let truth = cowell(&s0, MU_EARTH, t, 2.0, Some(&j2_and_drag)).unwrap();
        let err = |s: &StateVector| dist(s.position, truth.position);
        let e_kep = err(&kepler_to_state(&elem, MU_EARTH, t).unwrap());
        let e_cow = err(&cowell(&s0, MU_EARTH, t, dt, Some(&j2_and_drag)).unwrap());
        let e_enc = err(&encke(&elem, MU_EARTH, t, dt, &j2_and_drag).unwrap());
        assert!(
            e_kep > 1e6 && e_cow > 10_000.0,
            "two-body {e_kep} m, Cowell {e_cow} m"
        );
        let mut prev = e_enc;
        for (max_dev, bound) in [(1e-2, 400.0), (1e-3, 100.0), (1e-4, 15.0)] {
            let (s, n) =
                encke_rectified_counted(&elem, MU_EARTH, t, dt, &j2_and_drag, max_dev).unwrap();
            let e = err(&s);
            assert!(e < bound && e < prev, "max_deviation {max_dev}: {e} m");
            assert!(n > 0);
            prev = e;
        }
        assert!(e_enc > 10_000.0, "plain Encke {e_enc} m");
        let (s, _) = encke_rectified_counted(&elem, MU_EARTH, t, dt, &j2_and_drag, 1e-3).unwrap();
        assert!(err(&s) * 100.0 < e_enc && err(&s) * 100.0 < e_cow);
        assert_eq!(
            s,
            encke_rectified(&elem, MU_EARTH, t, dt, &j2_and_drag, 1e-3).unwrap()
        );
    }

    /// Backward propagation rectifies too and matches backward Cowell
    /// (one day at dt = 60 s: plain Encke 1770 m, rectified 5.4 m with 72
    /// rectifications).
    #[test]
    fn encke_rectified_backward_matches_cowell() {
        let elem = leo_elements();
        let t = -86400.0;
        let truth = cowell(&leo_state(), MU_EARTH, t, 2.0, Some(&j2_only)).unwrap();
        let plain = encke(&elem, MU_EARTH, t, 60.0, &j2_only).unwrap();
        let (rect, n) = encke_rectified_counted(&elem, MU_EARTH, t, 60.0, &j2_only, 1e-3).unwrap();
        let (e_plain, e_rect) = (
            dist(plain.position, truth.position),
            dist(rect.position, truth.position),
        );
        assert!(n > 10);
        assert!(
            e_rect < 10.0 && e_rect * 100.0 < e_plain,
            "{e_rect} vs {e_plain}"
        );
    }

    /// A perturbation that makes the orbit escape: rectification finds a
    /// non-elliptical osculating orbit and reports it (Cowell handles it).
    #[test]
    fn encke_rectified_reports_escape() {
        let thrust = |_p: [f64; 3], v: [f64; 3], _t: f64| -> [f64; 3] {
            let s = 2.0 / dot3(v, v).sqrt();
            v.map(|c| s * c)
        };
        let elem = leo_elements();
        let t = 7200.0;
        let cow = cowell(&leo_state(), MU_EARTH, t, 1.0, Some(&thrust)).unwrap();
        let escaped = crate::kepler::state_to_elements(&cow, MU_EARTH).unwrap();
        assert!(escaped.eccentricity > 1.0, "{escaped:?}");
        assert!(matches!(
            encke_rectified(&elem, MU_EARTH, t, 10.0, &thrust, 1e-3),
            Err(FalakError::MathError(_))
        ));
    }

    #[test]
    fn encke_rectified_rejects_invalid_inputs() {
        let elem = leo_elements();
        let f = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [0.0; 3] };
        for md in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                encke_rectified(&elem, MU_EARTH, 100.0, 10.0, &f, md),
                Err(FalakError::NonFinite { .. })
            ));
        }
        for md in [0.0, -1e-3] {
            assert!(matches!(
                encke_rectified(&elem, MU_EARTH, 100.0, 10.0, &f, md),
                Err(FalakError::InvalidParameter(_))
            ));
        }
        for (t, dt) in [(f64::NAN, 10.0), (100.0, f64::INFINITY)] {
            assert!(matches!(
                encke_rectified(&elem, MU_EARTH, t, dt, &f, 1e-3),
                Err(FalakError::NonFinite { .. })
            ));
        }
        assert!(matches!(
            encke_rectified(&elem, MU_EARTH, 100.0, 0.0, &f, 1e-3),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            encke_rectified(&elem, -1.0, 100.0, 10.0, &f, 1e-3),
            Err(FalakError::InvalidParameter(_))
        ));
        let mut bad = leo_elements();
        bad.inclination = f64::NAN;
        assert!(matches!(
            encke_rectified(&bad, MU_EARTH, 100.0, 10.0, &f, 1e-3),
            Err(FalakError::NonFinite { .. })
        ));
        let hyp = crate::orbit::OrbitalElements::new(-1e7, 1.5, 0.0, 0.0, 0.0, 0.5).unwrap();
        assert!(matches!(
            encke_rectified(&hyp, MU_EARTH, 100.0, 10.0, &f, 1e-3),
            Err(FalakError::InvalidParameter(_))
        ));
        // A NaN perturbation is reported, not rectified into a state.
        let nan_force = |_p: [f64; 3], _v: [f64; 3], _t: f64| -> [f64; 3] { [f64::NAN; 3] };
        assert!(matches!(
            encke_rectified(&elem, MU_EARTH, 100.0, 10.0, &nan_force, 1e-6),
            Err(FalakError::MathError(_))
        ));
        let s0 = encke_rectified(&elem, MU_EARTH, 0.0, 10.0, &f, 1e-3).unwrap();
        assert_eq!(s0, encke(&elem, MU_EARTH, 0.0, 10.0, &f).unwrap());
    }
}
