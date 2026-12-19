//! Orbital transfer maneuvers — Hohmann, bi-elliptic, plane change, phasing,
//! combined plane/altitude change (with an optional optimal split of the plane
//! change between the burns), and Lambert (single- and multi-revolution).
//!
//! All functions take gravitational parameter μ (m³/s²), orbit radii (m) and
//! angles (radians), returning delta-v values in m/s and times in seconds.
//!
//! Every public function rejects NaN/±∞ inputs with
//! [`FalakError::NonFinite`] and out-of-domain values with
//! [`FalakError::InvalidParameter`].

use std::f64::consts::{PI, SQRT_2, TAU};

use tracing::instrument;

use crate::error::{FalakError, Result, require_all_finite, require_finite};

/// Result of a Hohmann transfer between two circular orbits.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct HohmannTransfer {
    /// Delta-v for the first burn (departure, m/s).
    pub delta_v1: f64,
    /// Delta-v for the second burn (arrival, m/s).
    pub delta_v2: f64,
    /// Total delta-v (m/s).
    pub total_delta_v: f64,
    /// Time of flight (seconds).
    pub time_of_flight: f64,
    /// Semi-major axis of the transfer ellipse (m).
    pub transfer_sma: f64,
}

/// Result of a bi-elliptic transfer.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct BiEllipticTransfer {
    /// Delta-v for the first burn (m/s).
    pub delta_v1: f64,
    /// Delta-v at the intermediate radius (m/s).
    pub delta_v2: f64,
    /// Delta-v for the final circularisation (m/s).
    pub delta_v3: f64,
    /// Total delta-v (m/s).
    pub total_delta_v: f64,
    /// Total time of flight (seconds).
    pub time_of_flight: f64,
    /// Intermediate apoapsis radius (m).
    pub intermediate_radius: f64,
}

/// Result of a simple plane change maneuver.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct PlaneChange {
    /// Delta-v required (m/s).
    pub delta_v: f64,
    /// Inclination change (radians).
    pub delta_inclination: f64,
}

// ── Hohmann transfer ──────────────────────────────────────────────────────

/// Compute a Hohmann transfer between two coplanar circular orbits.
///
/// The Hohmann transfer is the minimum-energy two-impulse transfer between
/// coplanar circular orbits. No bi-elliptic transfer is cheaper while the
/// radius ratio max(r₁, r₂)/min(r₁, r₂) is below 11.94 (see [`bi_elliptic`]).
///
/// # Arguments
///
/// * `r1` — Initial circular orbit radius (m), finite and > 0
/// * `r2` — Final circular orbit radius (m), finite and > 0
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if a radius or μ is not positive.
#[must_use = "returns the computed transfer"]
#[instrument(level = "trace")]
pub fn hohmann(r1: f64, r2: f64, mu: f64) -> Result<HohmannTransfer> {
    validate_positive("hohmann: r1", r1)?;
    validate_positive("hohmann: r2", r2)?;
    validate_positive("hohmann: mu", mu)?;

    let transfer_sma = (r1 + r2) / 2.0;

    // Vis-viva at departure (on transfer orbit at r1)
    let v_circ1 = (mu / r1).sqrt();
    let v_transfer_dep = (mu * (2.0 / r1 - 1.0 / transfer_sma)).sqrt();
    let delta_v1 = (v_transfer_dep - v_circ1).abs();

    // Vis-viva at arrival (on transfer orbit at r2)
    let v_circ2 = (mu / r2).sqrt();
    let v_transfer_arr = (mu * (2.0 / r2 - 1.0 / transfer_sma)).sqrt();
    let delta_v2 = (v_circ2 - v_transfer_arr).abs();

    let total_delta_v = delta_v1 + delta_v2;

    // Time of flight = half the period of the transfer ellipse
    let time_of_flight = PI * (transfer_sma * transfer_sma * transfer_sma / mu).sqrt();

    Ok(HohmannTransfer {
        delta_v1,
        delta_v2,
        total_delta_v,
        time_of_flight,
        transfer_sma,
    })
}

// ── Bi-elliptic transfer ──────────────────────────────────────────────────

/// Compute a bi-elliptic transfer between two circular orbits.
///
/// The transfer uses three burns: out to the intermediate apoapsis
/// `r_intermediate` (r_b) on a first ellipse, onto a second ellipse with
/// periapsis at the target radius, and a final circularisation.
///
/// Whether it beats [`hohmann`] depends on the radius ratio
/// R = max(r₁, r₂)/min(r₁, r₂) *and* on r_b:
///
/// * R < 11.94 — Hohmann is cheaper for every r_b.
/// * 11.94 < R < 15.58 — bi-elliptic is cheaper only if r_b is large enough
///   (the break-even r_b grows without bound as R → 11.94).
/// * R > 15.58 — bi-elliptic is cheaper for every r_b > max(r₁, r₂).
///
/// The bi-elliptic transfer always takes longer than the Hohmann transfer.
///
/// # Arguments
///
/// * `r1` — Initial circular orbit radius (m), finite and > 0
/// * `r2` — Final circular orbit radius (m), finite and > 0
/// * `r_intermediate` — Intermediate apoapsis radius r_b (m), > max(r1, r2)
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if radii or μ are not positive, or if
/// `r_intermediate` is not larger than both `r1` and `r2`.
#[must_use = "returns the computed transfer"]
#[instrument(level = "trace")]
pub fn bi_elliptic(r1: f64, r2: f64, r_intermediate: f64, mu: f64) -> Result<BiEllipticTransfer> {
    validate_positive("bi_elliptic: r1", r1)?;
    validate_positive("bi_elliptic: r2", r2)?;
    validate_positive("bi_elliptic: r_intermediate", r_intermediate)?;
    validate_positive("bi_elliptic: mu", mu)?;

    let r_max = r1.max(r2);
    if r_intermediate <= r_max {
        return Err(FalakError::InvalidParameter(
            format!(
                "intermediate radius ({r_intermediate}) must be greater than max(r1, r2) = {r_max}"
            )
            .into(),
        ));
    }

    // First transfer ellipse: r1 → r_intermediate
    let a1 = (r1 + r_intermediate) / 2.0;
    let v_circ1 = (mu / r1).sqrt();
    let v_dep = (mu * (2.0 / r1 - 1.0 / a1)).sqrt();
    let delta_v1 = (v_dep - v_circ1).abs();

    // At r_intermediate: transition between the two transfer ellipses
    let a2 = (r2 + r_intermediate) / 2.0;
    let v_arr1 = (mu * (2.0 / r_intermediate - 1.0 / a1)).sqrt();
    let v_dep2 = (mu * (2.0 / r_intermediate - 1.0 / a2)).sqrt();
    let delta_v2 = (v_dep2 - v_arr1).abs();

    // At r2: circularise
    let v_arr2 = (mu * (2.0 / r2 - 1.0 / a2)).sqrt();
    let v_circ2 = (mu / r2).sqrt();
    let delta_v3 = (v_circ2 - v_arr2).abs();

    let total_delta_v = delta_v1 + delta_v2 + delta_v3;

    // Time = half-period of each transfer ellipse
    let tof1 = PI * (a1 * a1 * a1 / mu).sqrt();
    let tof2 = PI * (a2 * a2 * a2 / mu).sqrt();
    let time_of_flight = tof1 + tof2;

    Ok(BiEllipticTransfer {
        delta_v1,
        delta_v2,
        delta_v3,
        total_delta_v,
        time_of_flight,
        intermediate_radius: r_intermediate,
    })
}

// ── Plane change ──────────────────────────────────────────────────────────

/// Compute delta-v for a simple plane change at a given orbital velocity.
///
/// Δv = 2v sin(Δi / 2)
///
/// The speed is unchanged; only the direction of the velocity rotates by Δi.
/// Most efficient when performed at the lowest velocity point (apoapsis
/// for elliptical orbits, or at higher radii).
///
/// # Arguments
///
/// * `velocity` — Orbital speed v at the burn point (m/s), finite and > 0
/// * `delta_inclination` — Inclination change Δi (radians), in [0, π]
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if an input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if `velocity` is not positive or
/// `delta_inclination` is outside [0, π].
#[must_use = "returns the computed plane change"]
#[instrument(level = "trace")]
pub fn plane_change(velocity: f64, delta_inclination: f64) -> Result<PlaneChange> {
    validate_positive("plane_change: velocity", velocity)?;
    validate_inclination_change("plane_change: delta_inclination", delta_inclination)?;

    let delta_v = 2.0 * velocity * (delta_inclination / 2.0).sin();

    Ok(PlaneChange {
        delta_v,
        delta_inclination,
    })
}

// ── Phasing orbit ─────────────────────────────────────────────────────────

/// Compute delta-v for a phasing maneuver to adjust orbital phase.
///
/// A chaser and a target share a circular orbit of radius `radius`. The
/// chaser burns tangentially onto a phasing ellipse whose period is chosen so
/// that after `n_orbits` revolutions it meets the target back at the burn
/// point, then burns back onto the circular orbit:
///
/// T_phase = T_circ · (n − φ / 2π) / n
///
/// Returns `(delta_v, phasing_period)`: the delta-v of the entry burn (m/s;
/// the exit burn has the same magnitude, so the total cost is 2·Δv) and the
/// period of the phasing orbit (s; the maneuver lasts n·T_phase).
///
/// # Arguments
///
/// * `radius` — Radius of the common circular orbit (m), finite and > 0
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
/// * `phase_angle` — Phase advance φ the chaser must gain (radians): positive
///   when the target is ahead of the chaser (smaller, faster phasing orbit),
///   negative when it is behind (larger, slower phasing orbit). Valid range:
///   φ < 2π·n·(1 − 2^(−3/2)) ≈ n × 232.7°, the limit at which the phasing
///   orbit degenerates (its other apsis, at 2a − r, reaches the centre of
///   attraction). There is no lower limit.
/// * `n_orbits` — Number of phasing-orbit revolutions n (≥ 1)
///
/// The other apsis of the phasing orbit lies at 2a − `radius`; the caller is
/// responsible for checking that it clears the central body's surface.
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if an input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if `radius` or μ are not positive,
/// `n_orbits` is 0, or `phase_angle` is outside the valid range above.
#[must_use = "returns (delta_v, phasing_period)"]
#[instrument(level = "trace")]
pub fn phasing(radius: f64, mu: f64, phase_angle: f64, n_orbits: u32) -> Result<(f64, f64)> {
    validate_positive("phasing: radius", radius)?;
    validate_positive("phasing: mu", mu)?;
    require_finite(phase_angle, "phasing: phase_angle")?;
    if n_orbits == 0 {
        return Err(FalakError::InvalidParameter(
            "n_orbits must be at least 1".into(),
        ));
    }

    let t_orig = crate::kepler::orbital_period(radius, mu)?;
    // Phasing orbit period: complete n orbits while target advances by phase_angle
    let n = f64::from(n_orbits);
    let fraction = phase_angle / TAU;
    let t_phase = t_orig * (n - fraction) / n;
    if t_phase.is_nan() || t_phase <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!(
                "phase_angle {phase_angle} rad with n_orbits = {n_orbits} gives a non-positive \
                 phasing period; require phase_angle < 2π·n·(1 − 2^(−3/2))"
            )
            .into(),
        ));
    }

    // Phasing orbit SMA from desired period
    // T = 2π√(a³/μ) → a = (μ(T/2π)²)^(1/3)
    let a_phase = (mu * (t_phase / TAU).powi(2)).cbrt();

    // The burn point is one apsis; the other lies at 2a − r and must be above
    // the centre of attraction for the phasing orbit to be a real ellipse.
    let other_apsis = 2.0 * a_phase - radius;
    if other_apsis.is_nan() || other_apsis <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!(
                "phase_angle {phase_angle} rad with n_orbits = {n_orbits} needs a phasing orbit \
                 with semi-major axis {a_phase} m ≤ radius/2 (no real ellipse); require \
                 phase_angle < 2π·n·(1 − 2^(−3/2))"
            )
            .into(),
        ));
    }

    // Delta-v: difference between circular and phasing orbit velocity at radius
    let v_circ = (mu / radius).sqrt();
    let v_phase = (mu * (2.0 / radius - 1.0 / a_phase)).sqrt();
    let delta_v = (v_phase - v_circ).abs();

    Ok((delta_v, t_phase))
}

// ── Combined plane change + altitude maneuver ───────────────────────────

/// Result of a combined plane change and altitude change maneuver.
///
/// See [`combined_maneuver`] and [`combined_maneuver_optimal`] for the model
/// behind each field. The burns are numbered in the order they are performed:
/// burn 1 at `r1` (departure), burn 2 at `r2` (arrival), whichever radius is
/// larger.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct CombinedManeuver {
    /// Total delta-v of the combined maneuver (m/s), `delta_v1 + delta_v2`: a
    /// Hohmann transfer whose burns also perform the plane change Δi — all of
    /// it in the burn at the larger radius for [`combined_maneuver`], split
    /// optimally between the two burns for [`combined_maneuver_optimal`].
    pub delta_v: f64,
    /// Delta-v of the uncombined baseline (m/s): the coplanar Hohmann total
    /// plus a separate plane change 2·v_apo·sin(Δi/2) at the transfer orbit's
    /// apoapsis, its slowest point (v_apo = transfer-orbit speed there).
    pub separate_delta_v: f64,
    /// Delta-v saved by combining, `separate_delta_v − delta_v` (m/s, ≥ 0).
    pub savings: f64,
    /// Circular orbit speed at `r1`, √(μ/r1) (m/s).
    pub v_initial: f64,
    /// Circular orbit speed at `r2`, √(μ/r2) (m/s).
    pub v_final: f64,
    /// Delta-v of burn 1, at `r1` (m/s): from the initial circular orbit onto
    /// the transfer ellipse, rotating the orbit plane by
    /// [`inclination_change_1`](Self::inclination_change_1).
    ///
    /// Added in 1.1.0; JSON written by 1.0.x lacks the four per-burn fields
    /// and deserializes with them set to 0.
    #[serde(default)]
    pub delta_v1: f64,
    /// Delta-v of burn 2, at `r2` (m/s): from the transfer ellipse onto the
    /// final circular orbit, rotating the orbit plane by
    /// [`inclination_change_2`](Self::inclination_change_2).
    #[serde(default)]
    pub delta_v2: f64,
    /// Plane change performed by burn 1, at `r1` (radians, ≥ 0).
    #[serde(default)]
    pub inclination_change_1: f64,
    /// Plane change performed by burn 2, at `r2` (radians, ≥ 0). The two
    /// inclination changes add up to Δi.
    #[serde(default)]
    pub inclination_change_2: f64,
}

/// Compute a combined plane change and altitude change maneuver between two
/// circular orbits.
///
/// Model (e.g. Vallado, *Fundamentals of Astrodynamics and Applications*,
/// ch. 6; Curtis, *Orbital Mechanics for Engineering Students*, ch. 6): a
/// Hohmann transfer between radii r₁ and r₂ in which the burn at the larger
/// radius — the apoapsis of the transfer ellipse, where the orbital speed is
/// lowest — performs the speed change *and* the whole inclination change Δi
/// in one impulse. The burn at the smaller radius is coplanar. For a raise
/// (r₂ > r₁):
///
/// * Δv₁ = |v_p − v_c1| (coplanar departure burn)
/// * Δv₂ = √(v_a² + v_c2² − 2·v_a·v_c2·cos Δi) (circularise + plane change)
///
/// where v_p, v_a are the transfer-orbit speeds at r₁, r₂ and v_c1, v_c2 the
/// circular speeds. For a lowering (r₂ < r₁) the roles are mirrored: the
/// plane change is merged into the departure burn at r₁. All of Δi is put
/// into the apoapsis burn; splitting a few degrees into the other burn saves
/// slightly more delta-v — see [`combined_maneuver_optimal`].
///
/// The per-burn fields are in burn order: [`CombinedManeuver::delta_v1`] and
/// [`CombinedManeuver::inclination_change_1`] belong to the burn at r₁, so
/// for a lowering burn 1 carries the whole plane change
/// (`inclination_change_1 = Δi`, `inclination_change_2 = 0`), for a raise
/// burn 2 does.
///
/// The comparison baseline ([`CombinedManeuver::separate_delta_v`]) is the
/// same Hohmann transfer with the plane change done as a separate pure
/// rotation at the transfer apoapsis, 2·v_apo·sin(Δi/2). By the triangle
/// inequality the combined maneuver never costs more, so `savings ≥ 0`.
///
/// # Arguments
///
/// * `r1` — Initial circular orbit radius (m), finite and > 0
/// * `r2` — Final circular orbit radius (m), finite and > 0
/// * `delta_inclination` — Inclination change Δi (radians), in [0, π]
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if radii or μ are not positive or
/// `delta_inclination` is outside [0, π].
#[must_use = "returns the computed combined maneuver"]
#[instrument(level = "trace")]
pub fn combined_maneuver(
    r1: f64,
    r2: f64,
    delta_inclination: f64,
    mu: f64,
) -> Result<CombinedManeuver> {
    validate_positive("combined_maneuver: r1", r1)?;
    validate_positive("combined_maneuver: r2", r2)?;
    validate_positive("combined_maneuver: mu", mu)?;
    validate_inclination_change("combined_maneuver: delta_inclination", delta_inclination)?;

    let s = HohmannSpeeds::new(r1, r2, mu);

    // Coplanar burn at the smaller radius; speed change + full plane change at
    // the larger radius (transfer apoapsis).
    let (dv_periapsis, dv_apoapsis) = if r2 >= r1 {
        (
            (s.v_transfer1 - s.v_circ1).abs(),
            rotation_delta_v(s.v_transfer2, s.v_circ2, delta_inclination),
        )
    } else {
        (
            (s.v_circ2 - s.v_transfer2).abs(),
            rotation_delta_v(s.v_circ1, s.v_transfer1, delta_inclination),
        )
    };
    let combined_dv = dv_periapsis + dv_apoapsis;
    // Per-burn values in burn order (r1 first).
    let (delta_v1, delta_v2, inclination_change_1, inclination_change_2) = if r2 >= r1 {
        (dv_periapsis, dv_apoapsis, 0.0, delta_inclination)
    } else {
        (dv_apoapsis, dv_periapsis, delta_inclination, 0.0)
    };

    // Baseline: coplanar Hohmann + separate plane change at the transfer apoapsis.
    let separate_dv = s.separate_delta_v(r1, r2, delta_inclination);

    Ok(CombinedManeuver {
        delta_v: combined_dv,
        separate_delta_v: separate_dv,
        // Non-negative by the triangle inequality; clamp rounding noise.
        savings: (separate_dv - combined_dv).max(0.0),
        v_initial: s.v_circ1,
        v_final: s.v_circ2,
        delta_v1,
        delta_v2,
        inclination_change_1,
        inclination_change_2,
    })
}

/// Number of grid cells scanned for local minima of the split cost in
/// [`combined_maneuver_optimal`] when the cost is not provably convex.
///
/// The cost has at most a few critical points; a brute-force comparison over
/// 3000 random cases (radius ratios 1/200–200, including ratios within 10⁻⁹
/// of 1, and Δi ∈ (0, π)) found the global minimum with as few as 8 cells.
const SPLIT_GRID_CELLS: u32 = 32;

/// Iteration cap of the safeguarded Newton refinement of the optimal split
/// (bisection alone needs < 60 halvings to reach f64 resolution).
const SPLIT_MAX_ITER: u32 = 100;

/// Compute a combined plane change and altitude change maneuver between two
/// circular orbits, with the plane change split optimally between the two
/// burns.
///
/// Same two-impulse model as [`combined_maneuver`] — a Hohmann transfer
/// between radii r₁ and r₂ — but each burn k performs part α_k of the
/// inclination change, α₁ + α₂ = Δi, at a cost
///
/// * Δv₁ = √(v_c1² + v_t1² − 2·v_c1·v_t1·cos α₁) (burn at r₁)
/// * Δv₂ = √(v_t2² + v_c2² − 2·v_t2·v_c2·cos α₂) (burn at r₂)
///
/// (v_c = circular speeds, v_t = transfer-orbit speeds at r₁ and r₂), with
/// α₁ ∈ [0, Δi] chosen to minimise Δv₁ + Δv₂. A burn that also changes speed
/// can rotate the plane by a small angle at almost no cost (∂Δv/∂α = 0 at
/// α = 0), so for r₁ ≠ r₂ the optimum always moves a little of Δi off the
/// apoapsis burn. Example: LEO (6671 km) → GEO (42 164 km) with Δi = 28.5°
/// performs 2.20° of the plane change at perigee and costs 4233.83 m/s,
/// against 4258.44 m/s for [`combined_maneuver`]. For r₁ = r₂ both burns are
/// pure rotations at the same speed and the optimum is to do all of Δi in one
/// burn, as [`combined_maneuver`] does. The result is never more expensive
/// than [`combined_maneuver`]'s.
///
/// Each burn's Δv is convex in its angle α while cos α ≥ min(v_a, v_b)/
/// max(v_a, v_b) and concave beyond, so the total is convex in α₁ — with a
/// unique minimum, found by safeguarded Newton iteration on its derivative —
/// when Δi is below both burns' limits (e.g. Δi < 40.4° for LEO → GEO). For
/// larger Δi, or radii close to each other, the total can have two local
/// minima; then the derivative is scanned on a 32-cell grid, each minimum is
/// refined the same way and the lowest is kept.
///
/// [`CombinedManeuver::separate_delta_v`] and [`CombinedManeuver::savings`]
/// use the same baseline as [`combined_maneuver`] (coplanar Hohmann plus a
/// separate plane change 2·v_apo·sin(Δi/2) at the transfer apoapsis), so the
/// savings here are at least those of [`combined_maneuver`]. The per-burn
/// fields are in burn order (burn 1 at r₁).
///
/// # Arguments
///
/// * `r1` — Initial circular orbit radius (m), finite and > 0
/// * `r2` — Final circular orbit radius (m), finite and > 0
/// * `delta_inclination` — Inclination change Δi (radians), in [0, π]
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite, and
/// [`FalakError::InvalidParameter`] if radii or μ are not positive or
/// `delta_inclination` is outside [0, π].
#[must_use = "returns the computed combined maneuver"]
#[instrument(level = "trace")]
pub fn combined_maneuver_optimal(
    r1: f64,
    r2: f64,
    delta_inclination: f64,
    mu: f64,
) -> Result<CombinedManeuver> {
    validate_positive("combined_maneuver_optimal: r1", r1)?;
    validate_positive("combined_maneuver_optimal: r2", r2)?;
    validate_positive("combined_maneuver_optimal: mu", mu)?;
    validate_inclination_change(
        "combined_maneuver_optimal: delta_inclination",
        delta_inclination,
    )?;

    let s = HohmannSpeeds::new(r1, r2, mu);
    // Start from combined_maneuver's split: everything at the larger radius.
    let default_split = if r2 >= r1 { 0.0 } else { delta_inclination };
    let alpha1 = s.optimal_split(delta_inclination, default_split);
    let alpha2 = delta_inclination - alpha1;
    let delta_v1 = s.burn1(alpha1);
    let delta_v2 = s.burn2(alpha2);
    let total = delta_v1 + delta_v2;
    let separate_dv = s.separate_delta_v(r1, r2, delta_inclination);

    Ok(CombinedManeuver {
        delta_v: total,
        separate_delta_v: separate_dv,
        savings: (separate_dv - total).max(0.0),
        v_initial: s.v_circ1,
        v_final: s.v_circ2,
        delta_v1,
        delta_v2,
        inclination_change_1: alpha1,
        inclination_change_2: alpha2,
    })
}

/// Circular and transfer-orbit speeds (m/s) of a Hohmann transfer between
/// circular orbits of radii r₁ and r₂.
#[derive(Debug, Clone, Copy)]
struct HohmannSpeeds {
    /// Circular speed at r₁, √(μ/r₁).
    v_circ1: f64,
    /// Circular speed at r₂, √(μ/r₂).
    v_circ2: f64,
    /// Transfer-orbit speed at r₁ (vis-viva).
    v_transfer1: f64,
    /// Transfer-orbit speed at r₂ (vis-viva).
    v_transfer2: f64,
}

impl HohmannSpeeds {
    /// Speeds for radii `r1`, `r2` (m) and gravitational parameter `mu`
    /// (m³/s²).
    #[must_use]
    fn new(r1: f64, r2: f64, mu: f64) -> Self {
        let transfer_sma = (r1 + r2) / 2.0;
        Self {
            v_circ1: (mu / r1).sqrt(),
            v_circ2: (mu / r2).sqrt(),
            v_transfer1: (mu * (2.0 / r1 - 1.0 / transfer_sma)).sqrt(),
            v_transfer2: (mu * (2.0 / r2 - 1.0 / transfer_sma)).sqrt(),
        }
    }

    /// Uncombined baseline (m/s): coplanar Hohmann total plus a separate
    /// plane change of `delta_inclination` (rad) at the transfer apoapsis.
    #[must_use]
    fn separate_delta_v(&self, r1: f64, r2: f64, delta_inclination: f64) -> f64 {
        let v_apoapsis = if r2 >= r1 {
            self.v_transfer2
        } else {
            self.v_transfer1
        };
        let hohmann_dv =
            (self.v_transfer1 - self.v_circ1).abs() + (self.v_circ2 - self.v_transfer2).abs();
        let plane_dv = 2.0 * v_apoapsis * (delta_inclination / 2.0).sin();
        hohmann_dv + plane_dv
    }

    /// Delta-v (m/s) of the burn at r₁ rotating the plane by `angle` (rad).
    #[must_use]
    #[inline]
    fn burn1(&self, angle: f64) -> f64 {
        rotation_delta_v(self.v_circ1, self.v_transfer1, angle)
    }

    /// Delta-v (m/s) of the burn at r₂ rotating the plane by `angle` (rad).
    #[must_use]
    #[inline]
    fn burn2(&self, angle: f64) -> f64 {
        rotation_delta_v(self.v_transfer2, self.v_circ2, angle)
    }

    /// Derivatives d/dα₁ and d²/dα₁² of the total Δv (m/s per rad, per rad²)
    /// when burn 1 rotates by `alpha1` and burn 2 by `delta_inclination − alpha1`.
    #[must_use]
    #[inline]
    fn split_slope(&self, delta_inclination: f64, alpha1: f64) -> (f64, f64) {
        let (_, d1, dd1) = rotation_delta_v_derivs(self.v_circ1, self.v_transfer1, alpha1);
        let (_, d2, dd2) =
            rotation_delta_v_derivs(self.v_transfer2, self.v_circ2, delta_inclination - alpha1);
        (d1 - d2, dd1 + dd2)
    }

    /// `true` if the total Δv is provably convex in α₁ on [0, Δi]: each burn's
    /// Δv is convex in its angle α exactly where cos α ≥ min(v_a, v_b)/
    /// max(v_a, v_b) (its second derivative has the sign of
    /// (v_a − v_b)²·cos α − v_a·v_b·(1 − cos α)²).
    #[must_use]
    fn split_is_convex(&self, delta_inclination: f64) -> bool {
        let ratio = |a: f64, b: f64| a.min(b) / a.max(b);
        let limit =
            ratio(self.v_circ1, self.v_transfer1).max(ratio(self.v_transfer2, self.v_circ2));
        delta_inclination.cos() >= limit
    }

    /// Plane change α₁ (rad) at burn 1 that minimises the total Δv for an
    /// inclination change `delta_inclination` (rad). Ties are resolved in
    /// favour of `default_split` (an endpoint, 0 or Δi).
    #[must_use]
    fn optimal_split(&self, delta_inclination: f64, default_split: f64) -> f64 {
        let cost = |alpha1: f64| self.burn1(alpha1) + self.burn2(delta_inclination - alpha1);
        let mut best = default_split;
        let mut best_cost = cost(best);
        let other_end = delta_inclination - default_split;
        let other_cost = cost(other_end);
        if other_cost < best_cost {
            best = other_end;
            best_cost = other_cost;
        }
        if delta_inclination <= 0.0 {
            return best;
        }

        // Interior local minima are where the derivative changes sign from −
        // to +; scanning cell ends finds each one not paired with a maximum
        // inside the same cell (see SPLIT_GRID_CELLS).
        let cells = if self.split_is_convex(delta_inclination) {
            1
        } else {
            SPLIT_GRID_CELLS
        };
        let width = delta_inclination / f64::from(cells);
        let mut lo = 0.0;
        let mut slope_lo = self.split_slope(delta_inclination, lo).0;
        for k in 1..=cells {
            let hi = if k == cells {
                delta_inclination
            } else {
                width * f64::from(k)
            };
            let slope_hi = self.split_slope(delta_inclination, hi).0;
            if slope_lo < 0.0 && slope_hi >= 0.0 {
                let alpha1 = self.refine_split(delta_inclination, lo, hi);
                let c = cost(alpha1);
                if c < best_cost {
                    best = alpha1;
                    best_cost = c;
                }
            }
            lo = hi;
            slope_lo = slope_hi;
        }
        best
    }

    /// Root of the split derivative in [lo, hi] (rad), where it changes sign
    /// from − to +, by safeguarded Newton iteration (`rtsafe`), to an
    /// absolute accuracy of ≈ 4ε·Δi.
    #[must_use]
    fn refine_split(&self, delta_inclination: f64, mut lo: f64, mut hi: f64) -> f64 {
        let tol = 4.0 * f64::EPSILON * delta_inclination;
        let mut alpha = 0.5 * (lo + hi);
        let mut dx_old = hi - lo;
        let mut dx = dx_old;
        let (mut g, mut h) = self.split_slope(delta_inclination, alpha);
        for _ in 0..SPLIT_MAX_ITER {
            if g < 0.0 {
                lo = alpha;
            } else if g > 0.0 {
                hi = alpha;
            } else {
                // Exact root, or NaN (never expected): keep the current point.
                return alpha;
            }
            let step = g / h;
            // Converged when the Newton correction (tested before the bracket
            // safeguard, which rejects corrections below the resolution of
            // α) or the bracket is negligible.
            if (h > 0.0 && step.abs() <= tol) || hi - lo <= tol {
                return alpha;
            }
            let newton = alpha - step;
            let newton_ok = h > 0.0
                && step.is_finite()
                && newton > lo
                && newton < hi
                && (2.0 * step).abs() <= dx_old.abs();
            dx_old = dx;
            if newton_ok {
                dx = step;
                alpha = newton;
            } else {
                dx = 0.5 * (hi - lo);
                alpha = lo + dx;
            }
            (g, h) = self.split_slope(delta_inclination, alpha);
        }
        alpha
    }
}

/// Magnitude (m/s) of the impulse that turns a velocity of speed `v_a` (m/s)
/// into one of speed `v_b` (m/s) rotated by `angle` (rad):
/// √(v_a² + v_b² − 2·v_a·v_b·cos angle), evaluated as
/// √((v_a − v_b)² + 4·v_a·v_b·sin²(angle/2)) to avoid cancellation.
#[must_use]
#[inline]
fn rotation_delta_v(v_a: f64, v_b: f64, angle: f64) -> f64 {
    let dv = v_a - v_b;
    let s = (0.5 * angle).sin();
    (dv * dv + 4.0 * v_a * v_b * s * s).sqrt()
}

/// [`rotation_delta_v`] f (m/s) and its derivatives with respect to `angle`:
/// f′ = v_a·v_b·sin α/f (m/s per rad) and f″ = (v_a·v_b·cos α − f′²)/f.
/// At the removable singularity f = 0 (v_a = v_b, α = 0) the limits of the
/// pure rotation f = 2v·sin(α/2) are returned: f′ = v, f″ = 0.
#[must_use]
#[inline]
fn rotation_delta_v_derivs(v_a: f64, v_b: f64, angle: f64) -> (f64, f64, f64) {
    let f = rotation_delta_v(v_a, v_b, angle);
    let ab = v_a * v_b;
    if f <= 0.0 {
        return (0.0, ab.sqrt(), 0.0);
    }
    let (sin, cos) = angle.sin_cos();
    let df = ab * sin / f;
    (f, df, (ab * cos - df * df) / f)
}

// ── Lambert problem ──────────────────────────────────────────────────────

/// Solution to Lambert's problem.
///
/// Given two position vectors and a time of flight, the Lambert solver finds
/// the velocity vectors at departure and arrival that connect them on a
/// Keplerian arc.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct LambertSolution {
    /// Departure velocity `[vx, vy, vz]` (m/s, inertial frame).
    pub v1: [f64; 3],
    /// Arrival velocity `[vx, vy, vz]` (m/s, inertial frame).
    pub v2: [f64; 3],
}

/// Maximum iterations of the safeguarded Newton iteration for Lambert.
///
/// Typical solves take 2–15 iterations; the limit leaves room for the
/// bisection fallback to collapse the bracket to floating-point resolution.
const LAMBERT_MAX_ITER: u32 = 200;

/// Relative time-of-flight tolerance for Lambert convergence.
const LAMBERT_TOL: f64 = 1e-12;

/// Largest relative time-of-flight residual accepted once z has been
/// bracketed to floating-point resolution and cannot be refined further.
///
/// The residual is then set by the conditioning of the problem, not by the
/// iteration: e.g. for Δν = 360° − 10⁻⁴° the solution lies within 10⁻⁵ of
/// z = 4π², where adjacent f64 values of z change the time of flight by
/// ~10⁻⁹ relative.
const LAMBERT_TOL_LOOSE: f64 = 1e-6;

/// Smallest sin(Δν) for which the transfer plane is considered defined.
const LAMBERT_COLLINEAR_TOL: f64 = 1e-8;

/// Upper end of the zero-revolution interval of the universal variable,
/// z = (2π)², where the time of flight diverges.
const LAMBERT_Z_MAX: f64 = 4.0 * PI * PI;

/// Maximum number of ×4 expansions when searching for the lower bracket of a
/// long-way hyperbolic transfer (z down to −4·4⁸ ≈ −2.6·10⁵).
const LAMBERT_MAX_EXPANSIONS: u32 = 9;

/// Solve Lambert's problem: find the transfer orbit connecting two positions
/// in a given time of flight.
///
/// Uses the universal-variable formulation (Bate, Mueller & White ch. 5;
/// Curtis Algorithm 5.2) and solves the time-of-flight equation for the
/// universal variable *z* by Newton iteration with an analytic derivative,
/// safeguarded by a bisection bracket. Handles elliptic (z > 0), parabolic
/// (z = 0) and hyperbolic (z < 0) transfers. The transfer angle (from
/// |r₁ × r₂| and r₁·r₂), the Stumpff functions (power series for |z| < 1) and
/// the auxiliary variable y(z) (half-angle form) are evaluated without
/// cancellation, so transfer angles close to 0°, 180° and 360° and
/// near-parabolic transfers keep their accuracy.
///
/// **Single revolution only**: the solver returns the zero-revolution
/// transfer (Δν < 360°, z ∈ (z_min, 4π²)), which exists and is unique for
/// every positive time of flight. When the time of flight is long enough,
/// transfers with N ≥ 1 complete revolutions also exist; use
/// [`lambert_multi_rev`] and [`lambert_min_time_of_flight`] for those.
///
/// # Arguments
///
/// * `r1_vec` — Departure position `[x, y, z]` (metres, inertial frame),
///   finite and non-zero
/// * `r2_vec` — Arrival position `[x, y, z]` (metres, inertial frame),
///   finite, non-zero and not collinear with `r1_vec`
/// * `tof` — Time of flight (seconds), finite and > 0
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
/// * `prograde` — Direction of motion, *not* a short-way/long-way flag
///   (Curtis' convention). `true` selects the arc whose angular momentum
///   r₁ × v₁ has a positive z-component (counter-clockwise seen from +z):
///   the short way (Δν < 180°) when (r₁ × r₂)·ẑ > 0, otherwise the long way
///   (Δν > 180°). `false` selects the opposite, clockwise arc. If the
///   transfer plane contains the z-axis ((r₁ × r₂)·ẑ = 0), `true` selects
///   the short way and `false` the long way.
///
/// # Errors
///
/// * [`FalakError::NonFinite`] — any component of the inputs is NaN or ±∞.
/// * [`FalakError::InvalidParameter`] — `tof` or `mu` is not positive, a
///   position vector is zero (|r| < 10⁻¹⁰ m) or too large to square, or the
///   positions are collinear (sin Δν < 10⁻⁸, i.e. Δν ≈ 0° or 180°), where
///   the transfer plane is undefined.
/// * [`FalakError::ConvergenceError`] — the time-of-flight equation could
///   not be solved to tolerance; only happens for extreme, ill-conditioned
///   inputs (e.g. times of flight so short that the required speed
///   approaches the speed of light).
/// * [`FalakError::MathError`] — the converged solution has a vanishing
///   Lagrange coefficient g or non-finite velocities.
#[must_use = "returns the Lambert solution"]
#[instrument(level = "debug")]
pub fn lambert(
    r1_vec: [f64; 3],
    r2_vec: [f64; 3],
    tof: f64,
    mu: f64,
    prograde: bool,
) -> Result<LambertSolution> {
    require_all_finite(&r1_vec, "lambert: r1_vec")?;
    require_all_finite(&r2_vec, "lambert: r2_vec")?;
    validate_positive("lambert: tof", tof)?;
    validate_positive("lambert: mu", mu)?;

    let geom = lambert_geometry(r1_vec, r2_vec, prograde)?;
    let z = lambert_solve_z(&geom, mu.sqrt() * tof)?;
    lambert_solve_velocities(r1_vec, r2_vec, &geom, z, mu)
}

/// Build the transfer geometry from the (finite) position vectors (m) and the
/// direction of motion, as described for [`lambert`]: reject zero, overflowing
/// and collinear positions, and pick the short or long way from `prograde`
/// and the sign of (r₁ × r₂)·ẑ.
#[must_use = "returns the transfer geometry"]
#[inline(always)]
fn lambert_geometry(r1_vec: [f64; 3], r2_vec: [f64; 3], prograde: bool) -> Result<LambertGeometry> {
    let r1 = (r1_vec[0] * r1_vec[0] + r1_vec[1] * r1_vec[1] + r1_vec[2] * r1_vec[2]).sqrt();
    let r2 = (r2_vec[0] * r2_vec[0] + r2_vec[1] * r2_vec[1] + r2_vec[2] * r2_vec[2]).sqrt();

    if r1 < 1e-10 || r2 < 1e-10 {
        return Err(FalakError::InvalidParameter(
            "position vectors must be non-zero".into(),
        ));
    }
    let r1_r2 = r1 * r2;
    if !r1_r2.is_finite() {
        return Err(FalakError::InvalidParameter(
            "position vector magnitudes are too large to represent".into(),
        ));
    }

    // Transfer angle from the cross and dot products: well conditioned at
    // every angle, unlike acos(cos Δν) near 0° and 180°.
    let cross = [
        r1_vec[1] * r2_vec[2] - r1_vec[2] * r2_vec[1],
        r1_vec[2] * r2_vec[0] - r1_vec[0] * r2_vec[2],
        r1_vec[0] * r2_vec[1] - r1_vec[1] * r2_vec[0],
    ];
    let cross_norm = (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
    let dot = r1_vec[0] * r2_vec[0] + r1_vec[1] * r2_vec[1] + r1_vec[2] * r2_vec[2];

    // sin Δν ≈ 0: Δν = 0° or 180°, the transfer plane is undefined.
    let sin_theta = cross_norm / r1_r2;
    if sin_theta < LAMBERT_COLLINEAR_TOL {
        return Err(FalakError::InvalidParameter(
            "degenerate transfer geometry: positions are collinear (transfer angle 0° or 180°), \
             so the transfer plane is undefined"
                .into(),
        ));
    }

    // Direction of motion (sign of h_z) selects the short or long way.
    let short_way = (cross[2] >= 0.0) == prograde;
    Ok(LambertGeometry::new(
        r1,
        r2,
        sin_theta,
        dot / r1_r2,
        short_way,
    ))
}

/// Stumpff functions C(z), S(z), their derivatives, and the quarter-angle
/// terms used by [`LambertGeometry::y`].
#[derive(Debug, Clone, Copy)]
struct StumpffTerms {
    /// C(z) = (1 − cos√z)/z.
    c2: f64,
    /// S(z) = (√z − sin√z)/√z³.
    c3: f64,
    /// dC/dz.
    dc2: f64,
    /// dS/dz.
    dc3: f64,
    /// sin²(√z/4) for z ≥ 0, sinh²(√−z/4) for z < 0.
    q_sin2: f64,
    /// cos²(√z/4) for z ≥ 0, cosh²(√−z/4) for z < 0.
    q_cos2: f64,
}

/// Series coefficients of C(z) = Σ (−z)ᵏ/(2k+2)!, k = 0..9.
const C2_SERIES: [f64; 10] = [
    0.5,
    0.041_666_666_666_666_664,
    0.001_388_888_888_888_889,
    2.480_158_730_158_73e-5,
    2.755_731_922_398_589e-7,
    2.087_675_698_786_81e-9,
    1.147_074_559_772_972_5e-11,
    4.779_477_332_387_385e-14,
    1.561_920_696_858_622_5e-16,
    4.110_317_623_312_165e-19,
];

/// Series coefficients of S(z) = Σ (−z)ᵏ/(2k+3)!, k = 0..9.
const C3_SERIES: [f64; 10] = [
    0.166_666_666_666_666_66,
    0.008_333_333_333_333_333,
    0.000_198_412_698_412_698_4,
    2.755_731_922_398_589_3e-6,
    2.505_210_838_544_172e-8,
    1.605_904_383_682_161_3e-10,
    7.647_163_731_819_816e-13,
    2.811_457_254_345_520_6e-15,
    8.220_635_246_624_33e-18,
    1.957_294_106_339_126_3e-20,
];

/// Series coefficients of dC/dz = Σ −(k+1)(−z)ᵏ/(2k+4)!, k = 0..8.
const DC2_SERIES: [f64; 9] = [
    -0.041_666_666_666_666_664,
    -0.002_777_777_777_777_778,
    -7.440_476_190_476_191e-5,
    -1.102_292_768_959_435_5e-6,
    -1.043_837_849_393_405e-8,
    -6.882_447_358_637_835e-11,
    -3.345_634_132_671_169_6e-13,
    -1.249_536_557_486_898e-15,
    -3.699_285_860_980_948_5e-18,
];

/// Series coefficients of dS/dz = Σ −(k+1)(−z)ᵏ/(2k+5)!, k = 0..8.
const DC3_SERIES: [f64; 9] = [
    -0.008_333_333_333_333_333,
    -0.000_396_825_396_825_396_8,
    -8.267_195_767_195_768e-6,
    -1.002_084_335_417_668_8e-7,
    -8.029_521_918_410_807e-10,
    -4.588_298_239_091_89e-12,
    -1.968_020_078_041_864_5e-14,
    -6.576_508_197_299_464e-17,
    -1.761_564_695_705_213_6e-19,
];

/// Evaluate the polynomial Σₖ cₖ·wᵏ with coefficients `coeffs` = [c₀, c₁, …] by
/// Horner's rule.
#[must_use]
#[inline]
fn horner(coeffs: &[f64], w: f64) -> f64 {
    coeffs.iter().rev().fold(0.0, |acc, &c| acc * w + c)
}

/// Stumpff functions C(z), S(z) and derivatives, plus quarter-angle terms.
///
/// For |z| < 1 the power series are used (truncation error < 10⁻¹⁸, no
/// cancellation); otherwise the closed forms, written in terms of the
/// half-angle √|z|/2 so that C(z) keeps full relative precision. The closed
/// forms and the derivative identities C′ = (1 − zS − 2C)/(2z),
/// S′ = (C − 3S)/(2z) hold for every z ≥ 1, including the multi-revolution
/// intervals z > 4π²: C = 2·sin²(√z/2)/z ≥ 0 vanishes only at √z = 2πk,
/// where sin(√z/2) = 2·sin(√z/4)·cos(√z/4) is evaluated from the quarter
/// angle without cancellation.
///
/// `inline(always)` here and on [`lambert_scaled_tof`], [`lambert_newton`]
/// and [`lambert_geometry`]: with the extra multi-revolution call sites LLVM
/// stopped inlining them into [`lambert`]'s iteration, costing it ~17 %.
#[must_use]
#[inline(always)]
fn stumpff_terms(z: f64) -> StumpffTerms {
    let (sq, cq) = if z >= 0.0 {
        (0.25 * z.sqrt()).sin_cos()
    } else {
        let q = 0.25 * (-z).sqrt();
        (q.sinh(), q.cosh())
    };
    let q_sin2 = sq * sq;
    let q_cos2 = cq * cq;

    if z.abs() < 1.0 {
        let w = -z;
        return StumpffTerms {
            c2: horner(&C2_SERIES, w),
            c3: horner(&C3_SERIES, w),
            dc2: horner(&DC2_SERIES, w),
            dc3: horner(&DC3_SERIES, w),
            q_sin2,
            q_cos2,
        };
    }

    // s = √|z|, h = s/2; sin h = 2 sin(s/4) cos(s/4), etc.
    let s = z.abs().sqrt();
    let (c2, c3) = if z > 0.0 {
        let sin_h = 2.0 * sq * cq;
        let cos_h = 1.0 - 2.0 * q_sin2;
        let sin_s = 2.0 * sin_h * cos_h;
        (2.0 * sin_h * sin_h / z, (s - sin_s) / (z * s))
    } else {
        let sinh_h = 2.0 * sq * cq;
        let cosh_h = 1.0 + 2.0 * q_sin2;
        let sinh_s = 2.0 * sinh_h * cosh_h;
        (2.0 * sinh_h * sinh_h / (-z), (sinh_s - s) / ((-z) * s))
    };
    StumpffTerms {
        c2,
        c3,
        dc2: (1.0 - z * c3 - 2.0 * c2) / (2.0 * z),
        dc3: (c2 - 3.0 * c3) / (2.0 * z),
        q_sin2,
        q_cos2,
    }
}

/// Transfer geometry for the universal-variable Lambert solver.
///
/// θ ∈ (0, π) is the short-way angle between r₁ and r₂; the transfer angle is
/// Δν = θ (short way) or 2π − θ (long way), plus 2πN for N complete
/// revolutions. Half-angle quantities are stored so that y(z) can be
/// evaluated without cancellation.
#[derive(Debug, Clone, Copy)]
struct LambertGeometry {
    /// |r₁| (m).
    r1: f64,
    /// |r₂| (m).
    r2: f64,
    /// `true` if Δν < 180° (not counting complete revolutions).
    short_way: bool,
    /// `true` if, for z ≥ 0, y(z) contains 1 − cos(θ/2)·cos(√z/2) (sin² form)
    /// rather than 1 + cos(θ/2)·cos(√z/2) (cos² form). The total transfer
    /// angle enters y through cos((Δν + 2πN)/2) = (−1)ᴺ·cos(Δν/2), so this is
    /// the short way with N even or the long way with N odd.
    sin_form: bool,
    /// cos(θ/2), in (0, 1].
    cos_half: f64,
    /// 1 − cos(θ/2) = 2 sin²(θ/4).
    one_minus_cos_half: f64,
    /// (√r₁ − √r₂)² (m).
    radial: f64,
    /// 2√(r₁ r₂) (m).
    two_sqrt_r1r2: f64,
    /// BMW A = sin Δν·√(r₁r₂/(1 − cos Δν)) = ±√(2 r₁ r₂)·cos(θ/2) (m).
    a: f64,
}

impl LambertGeometry {
    /// Build the geometry from |r₁|, |r₂| (m), sin θ and cos θ.
    #[must_use]
    fn new(r1: f64, r2: f64, sin_theta: f64, cos_theta: f64, short_way: bool) -> Self {
        // 1 ± cos θ without cancellation, using (1 − cos θ)(1 + cos θ) = sin²θ.
        let (one_minus_cos, one_plus_cos) = if cos_theta >= 0.0 {
            let one_plus = 1.0 + cos_theta;
            (sin_theta * sin_theta / one_plus, one_plus)
        } else {
            let one_minus = 1.0 - cos_theta;
            (one_minus, sin_theta * sin_theta / one_minus)
        };
        let cos_half = (0.5 * one_plus_cos).sqrt();
        // 1 − cos(θ/2) = sin²(θ/2)/(1 + cos(θ/2)), sin²(θ/2) = (1 − cos θ)/2
        let one_minus_cos_half = 0.5 * one_minus_cos / (1.0 + cos_half);
        let (sqrt_r1, sqrt_r2) = (r1.sqrt(), r2.sqrt());
        let radial = {
            let t = (r1 - r2) / (sqrt_r1 + sqrt_r2);
            t * t
        };
        let a_mag = SQRT_2 * sqrt_r1 * sqrt_r2 * cos_half;
        Self {
            r1,
            r2,
            short_way,
            sin_form: short_way,
            cos_half,
            one_minus_cos_half,
            radial,
            two_sqrt_r1r2: 2.0 * sqrt_r1 * sqrt_r2,
            a: if short_way { a_mag } else { -a_mag },
        }
    }

    /// The same geometry for transfers with `revolutions` complete
    /// revolutions, whose universal variable lies in
    /// ((2πN)², (2π(N + 1))²).
    #[must_use]
    fn with_revolutions(mut self, revolutions: u32) -> Self {
        self.sin_form = self.short_way == revolutions.is_multiple_of(2);
        self
    }

    /// Auxiliary variable y(z) = r₁ + r₂ + A(z·S − 1)/√C (m; Curtis
    /// Algorithm 5.2), evaluated as (√r₁ − √r₂)² + 2√(r₁r₂)·(1 ∓ cos(θ/2)·
    /// cos(√z/2)) with the bracket expanded in quarter-angle terms (cosh for
    /// z < 0), so every term is non-negative except near the short-way
    /// hyperbolic limit y → 0. Equivalently y = 2a·sin²(ΔE/2) for elliptic
    /// transfers (z = ΔE²), which holds on every revolution interval: the
    /// sign of the cosine product flips with the parity of N (`sin_form`),
    /// matching the sign of sin(√z/2) hidden in √C.
    #[must_use]
    #[inline]
    fn y(&self, z: f64, st: &StumpffTerms) -> f64 {
        let k = 2.0 * self.cos_half;
        let core = match (z >= 0.0, self.short_way) {
            // 1 − cos a·cos b = (1 − cos a) + 2 cos a·sin²(b/2)
            (true, _) if self.sin_form => self.one_minus_cos_half + k * st.q_sin2,
            // 1 + cos a·cos b = (1 − cos a) + 2 cos a·cos²(b/2)
            (true, _) => self.one_minus_cos_half + k * st.q_cos2,
            // 1 − cos a·cosh b = (1 − cos a) − 2 cos a·sinh²(b/2)
            (false, true) => self.one_minus_cos_half - k * st.q_sin2,
            // 1 + cos a·cosh b = (1 − cos a) + 2 cos a·cosh²(b/2)
            (false, false) => self.one_minus_cos_half + k * st.q_cos2,
        };
        self.radial + self.two_sqrt_r1r2 * core
    }

    /// Lower end of the zero-revolution interval: the root of y(z) for the
    /// short way (where the time of flight → 0), `None` for the long way
    /// (y > 0 for all z and the time of flight → 0 only as z → −∞).
    #[must_use]
    fn z_lower_bound(&self) -> Option<f64> {
        if !self.short_way {
            return None;
        }
        // y = 0  ⇔  sinh²(√−z/4) = [(1 − cos a) + radial/(2√(r₁r₂))] / (2 cos a)
        let sinh2 =
            (self.one_minus_cos_half + self.radial / self.two_sqrt_r1r2) / (2.0 * self.cos_half);
        let q = sinh2.sqrt().asinh();
        Some(-16.0 * q * q)
    }
}

/// Scaled time of flight F(z) = √μ·t(z) (m^{3/2}) and its derivative dF/dz.
///
/// F = x³·S + A·√y with x = √(y/C) (Curtis Algorithm 5.2), valid on every
/// revolution interval when `geom` was built for that number of revolutions
/// ([`LambertGeometry::with_revolutions`]). F is strictly increasing on the
/// zero-revolution interval; on an N-revolution interval it falls from +∞ to
/// a single minimum and rises back to +∞. Returns F = 0 where y(z) ≤ 0 (below
/// the short-way lower bound) and F = +∞ where C(z) vanishes (z = (2πk)²);
/// the derivative is NaN in both cases.
#[must_use]
#[inline(always)]
fn lambert_scaled_tof(geom: &LambertGeometry, z: f64) -> (f64, f64) {
    let st = stumpff_terms(z);
    let y = geom.y(z, &st);
    if y.is_nan() || y <= 0.0 {
        return (0.0, f64::NAN);
    }
    if st.c2.is_nan() || st.c2 <= 0.0 {
        return (f64::INFINITY, f64::NAN);
    }
    let x = (y / st.c2).sqrt();
    let sqrt_y = y.sqrt();
    let x3 = x * x * x;
    let f = x3 * st.c3 + geom.a * sqrt_y;
    // dy/dz = A·√C/4; dx/dz = (y'·C − y·C')/(2·x·C²)
    let dy = 0.25 * geom.a * st.c2.sqrt();
    let df = 1.5 * x * st.c3 * (dy * st.c2 - y * st.dc2) / (st.c2 * st.c2)
        + x3 * st.dc3
        + 0.5 * geom.a * dy / sqrt_y;
    (f, df)
}

/// Solve F(z) = `target` (= √μ·tof) for the zero-revolution universal
/// variable z.
///
/// F increases strictly from 0 to +∞ over (z_min, 4π²), so the root is
/// unique and can be bracketed; it is then found by [`lambert_newton`].
#[must_use = "returns the universal variable z"]
fn lambert_solve_z(geom: &LambertGeometry, target: f64) -> Result<f64> {
    let (f0, df0) = lambert_scaled_tof(geom, 0.0);
    if (f0 - target).abs() <= LAMBERT_TOL * target {
        return Ok(0.0);
    }

    let lo;
    let mut hi = LAMBERT_Z_MAX;
    let z;
    let (f, df);
    if f0 < target {
        // Elliptic transfer, z ∈ (0, 4π²). Guess z = ΔE² with ΔE = 2π·tof/P
        // for the circular orbit of radius a_m = (r₁ + r₂)/2, i.e.
        // z = (√μ·tof)²/a_m³, kept in the lower half of the interval.
        lo = 0.0;
        let a_m = 0.5 * (geom.r1 + geom.r2);
        let guess = (target / a_m) * (target / a_m) / a_m;
        z = if guess.is_nan() || guess <= 0.0 || guess > 0.5 * LAMBERT_Z_MAX {
            0.5 * LAMBERT_Z_MAX
        } else {
            guess
        };
        (f, df) = lambert_scaled_tof(geom, z);
    } else {
        // Hyperbolic transfer, z < 0.
        hi = 0.0;
        lo = match geom.z_lower_bound() {
            Some(bound) => bound,
            None => {
                // Long way: F → 0 only as z → −∞; expand until F(lo) < target.
                let mut bound = -4.0;
                let mut bracketed = false;
                for _ in 0..LAMBERT_MAX_EXPANSIONS {
                    let (f_bound, _) = lambert_scaled_tof(geom, bound);
                    if f_bound < target {
                        bracketed = true;
                        break;
                    }
                    hi = bound;
                    bound *= 4.0;
                }
                if !bracketed {
                    return Err(FalakError::ConvergenceError {
                        message: "Lambert solver: time of flight too short to bracket the \
                                  long-way hyperbolic solution"
                            .into(),
                        iterations: LAMBERT_MAX_EXPANSIONS,
                    });
                }
                bound
            }
        };
        z = 0.0;
        (f, df) = (f0, df0);
    }

    lambert_newton(geom, target, (lo, hi), (z, f, df), true, LAMBERT_TOL_LOOSE)
}

/// Safeguarded Newton iteration (`rtsafe`) for F(z) = `target` (= √μ·tof)
/// on `bracket` = [lo, hi], on which F is monotonic: increasing if
/// `increasing`, decreasing otherwise. `start` = (z, F(z), F′(z)) with z in
/// the bracket.
///
/// Newton steps are taken while they stay inside the bracket and shrink fast
/// enough, otherwise the step is a bisection. Converges to
/// |F − target| ≤ [`LAMBERT_TOL`]·target, or to the f64 resolution of z when
/// the problem is too ill-conditioned for that (accepted if the residual is
/// within `loose_tol`·target: [`LAMBERT_TOL_LOOSE`] for zero revolutions,
/// [`LAMBERT_MULTI_REV_TOL_LOOSE`] for more).
#[must_use = "returns the universal variable z"]
#[inline(always)]
fn lambert_newton(
    geom: &LambertGeometry,
    target: f64,
    bracket: (f64, f64),
    start: (f64, f64, f64),
    increasing: bool,
    loose_tol: f64,
) -> Result<f64> {
    let (mut lo, mut hi) = bracket;
    let (mut z, mut f, mut df) = start;
    let mut dx_old = hi - lo;
    let mut dx = dx_old;
    for iter in 0..LAMBERT_MAX_ITER {
        let diff = f - target;
        if diff.abs() <= LAMBERT_TOL * target {
            return Ok(z);
        }
        if (diff < 0.0) == increasing {
            lo = lo.max(z);
        } else {
            hi = hi.min(z);
        }

        // Relative resolution only: for small transfer angles the whole
        // solution range of z scales like Δν², so no absolute floor.
        if hi - lo <= 4.0 * f64::EPSILON * lo.abs().max(hi.abs()) {
            // Bracket collapsed: z is as accurate as f64 allows; the residual
            // reflects the conditioning of the problem.
            if diff.abs() <= loose_tol * target {
                return Ok(z);
            }
            return Err(FalakError::ConvergenceError {
                message: format!(
                    "Lambert solver stalled at z = {z} with relative time-of-flight error \
                     {:.3e} (ill-conditioned geometry)",
                    diff / target
                )
                .into(),
                iterations: iter,
            });
        }

        let step = diff / df;
        let z_newton = z - step;
        let slope_ok = if increasing { df > 0.0 } else { df < 0.0 };
        let newton_ok = slope_ok
            && step.is_finite()
            && z_newton > lo
            && z_newton < hi
            && (2.0 * step).abs() <= dx_old.abs();
        dx_old = dx;
        if newton_ok && step.abs() > 4.0 * f64::EPSILON * z.abs() {
            dx = step;
            z = z_newton;
        } else if newton_ok && diff.abs() <= loose_tol * target {
            // Newton step below the resolution of z: converged as far as f64 allows.
            return Ok(z_newton);
        } else {
            dx = 0.5 * (hi - lo);
            z = lo + dx;
        }
        (f, df) = lambert_scaled_tof(geom, z);
    }

    Err(FalakError::ConvergenceError {
        message: format!("Lambert solver did not converge (z = {z})").into(),
        iterations: LAMBERT_MAX_ITER,
    })
}

/// Compute departure and arrival velocities (m/s) from the converged
/// universal variable z via the Lagrange coefficients (Bate, Mueller &
/// White ch. 5; Curtis Algorithm 5.2): f = 1 − y/r₁, g = A·√(y/μ), ġ = 1 − y/r₂,
/// v₁ = (r₂ − f·r₁)/g, v₂ = (ġ·r₂ − r₁)/g.
#[must_use = "returns the Lambert velocities"]
fn lambert_solve_velocities(
    r1_vec: [f64; 3],
    r2_vec: [f64; 3],
    geom: &LambertGeometry,
    z: f64,
    mu: f64,
) -> Result<LambertSolution> {
    let y = geom.y(z, &stumpff_terms(z));
    let f = 1.0 - y / geom.r1;
    let g_dot = 1.0 - y / geom.r2;
    let g = geom.a * (y / mu).sqrt();

    if !g.is_finite() || g.abs() < f64::MIN_POSITIVE {
        return Err(FalakError::MathError(
            format!("Lambert: degenerate Lagrange coefficient g = {g} (y = {y})").into(),
        ));
    }

    let g_inv = 1.0 / g;
    let v1 = [
        (r2_vec[0] - f * r1_vec[0]) * g_inv,
        (r2_vec[1] - f * r1_vec[1]) * g_inv,
        (r2_vec[2] - f * r1_vec[2]) * g_inv,
    ];
    let v2 = [
        (g_dot * r2_vec[0] - r1_vec[0]) * g_inv,
        (g_dot * r2_vec[1] - r1_vec[1]) * g_inv,
        (g_dot * r2_vec[2] - r1_vec[2]) * g_inv,
    ];
    if v1.iter().chain(v2.iter()).any(|c| !c.is_finite()) {
        return Err(FalakError::MathError(
            "Lambert: solution velocities are not finite".into(),
        ));
    }

    Ok(LambertSolution { v1, v2 })
}

// ── Multi-revolution Lambert ─────────────────────────────────────────────

/// Both solutions of an N-revolution Lambert problem.
///
/// For N ≥ 1 complete revolutions and a time of flight above the minimum
/// t_min(N) ([`lambert_min_time_of_flight`]) there are exactly two elliptic
/// transfer orbits; at t_min they coincide (and both fields are equal).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct LambertMultiRev {
    /// Number of complete revolutions N (≥ 1) flown before arrival.
    pub revolutions: u32,
    /// Solution on the transfer orbit with the smaller semi-major axis (the
    /// shorter orbital period).
    pub short_period: LambertSolution,
    /// Solution on the transfer orbit with the larger semi-major axis (the
    /// longer orbital period).
    pub long_period: LambertSolution,
}

/// Largest relative time-of-flight residual accepted for a multi-revolution
/// solution once z has been bracketed to floating-point resolution.
///
/// Much stricter than [`LAMBERT_TOL_LOOSE`]: the residual only exceeds
/// [`LAMBERT_TOL`] when N is so large that z ≈ (2πN)² no longer resolves the
/// eccentric anomaly (≈ 3·10⁵ revolutions of a LEO-like orbit), and a relative
/// time error δ then misses r₂ by ≈ δ·tof·v — kilometres for a transfer lasting
/// decades. Beyond this the solver reports a convergence error instead.
const LAMBERT_MULTI_REV_TOL_LOOSE: f64 = 1e-10;

/// Relative step in z at which the search for the minimum time of flight
/// stops. The minimum is flat, so the error in t_min is of order this
/// squared.
const LAMBERT_MIN_Z_TOL: f64 = 1e-11;

/// Interval ((2πN)², (2π(N + 1))²) of the universal variable z = ΔE² for
/// transfers with N complete revolutions; C(z) vanishes at both ends.
#[must_use]
#[inline]
fn multi_rev_interval(revolutions: u32) -> (f64, f64) {
    let n = f64::from(revolutions);
    let (lo, hi) = (TAU * n, TAU * (n + 1.0));
    (lo * lo, hi * hi)
}

/// Scaled time of flight F(z) = √μ·t(z) (m^{3/2}) with its first and second
/// derivatives with respect to z, for z > 0 (see [`lambert_scaled_tof`]).
///
/// With u = x² = y/C: F = u^{3/2}·S + A·√y,
/// F′ = (3/2)√u·u′·S + u^{3/2}·S′ + A·y′/(2√y),
/// F″ = (3/4)u′²·S/√u + (3/2)√u·(u″·S + 2u′·S′) + u^{3/2}·S″
///      + (A/2)·(y″/√y − y′²/(2y^{3/2})),
/// where y′ = A√C/4, y″ = A·C′/(8√C), u′ = (y′C − yC′)/C²,
/// u″ = ((y″C − yC″)·C − 2C′·(y′C − yC′))/C³, and from the Stumpff
/// identities C″ = (S − C − 8C′)/(4z), S″ = (C′ − 5S′)/(2z). Returns
/// (+∞, NaN, NaN) where C(z) vanishes and (0, NaN, NaN) where y(z) ≤ 0.
#[must_use]
fn lambert_scaled_tof_d2(geom: &LambertGeometry, z: f64) -> (f64, f64, f64) {
    let st = stumpff_terms(z);
    let y = geom.y(z, &st);
    if y.is_nan() || y <= 0.0 {
        return (0.0, f64::NAN, f64::NAN);
    }
    let (c, s, dc, ds) = (st.c2, st.c3, st.dc2, st.dc3);
    if c.is_nan() || c <= 0.0 {
        return (f64::INFINITY, f64::NAN, f64::NAN);
    }
    let a = geom.a;
    let x = (y / c).sqrt();
    let x3 = x * x * x;
    let sqrt_y = y.sqrt();
    let sqrt_c = c.sqrt();
    let d2c = (s - c - 8.0 * dc) / (4.0 * z);
    let d2s = (dc - 5.0 * ds) / (2.0 * z);
    let dy = 0.25 * a * sqrt_c;
    let d2y = 0.125 * a * dc / sqrt_c;
    let num = dy * c - y * dc;
    let du = num / (c * c);
    let d2u = ((d2y * c - y * d2c) * c - 2.0 * dc * num) / (c * c * c);

    let f = x3 * s + a * sqrt_y;
    let df = 1.5 * x * du * s + x3 * ds + 0.5 * a * dy / sqrt_y;
    let d2f = 0.75 * du * du * s / x
        + 1.5 * x * (d2u * s + 2.0 * du * ds)
        + x3 * d2s
        + 0.5 * a * (d2y / sqrt_y - 0.5 * dy * dy / (y * sqrt_y));
    (f, df, d2f)
}

/// Minimum of the scaled time of flight on an N-revolution interval.
#[derive(Debug, Clone, Copy)]
struct LambertMinimum {
    /// Universal variable z at the minimum.
    z: f64,
    /// F(z) = √μ·t_min (m^{3/2}).
    f: f64,
    /// d²F/dz² at the minimum.
    d2f: f64,
}

/// Locate the minimum of F(z) on the N-revolution interval by safeguarded
/// Newton iteration on dF/dz = 0 with the analytic second derivative.
///
/// F → +∞ at both ends of the interval, where dF/dz → ∓∞, and has a single
/// minimum in between, so the sign of dF/dz brackets it; Newton steps outside
/// the bracket, or not shrinking fast enough, are replaced by bisection. The
/// iteration starts where C(z) is largest (√z = 2πN + π), which is never far
/// from the minimum for well-conditioned geometry; for r₁ ≈ r₂ and Δν close
/// to 0° or 360° the minimum approaches an end of the interval and the
/// bisection steps walk there.
#[must_use = "returns the minimum of the time of flight"]
fn lambert_min_z(geom: &LambertGeometry, revolutions: u32) -> Result<LambertMinimum> {
    let (mut lo, mut hi) = multi_rev_interval(revolutions);
    let mut z = {
        let s = TAU * f64::from(revolutions) + PI;
        s * s
    };
    let (mut f, mut g, mut h) = lambert_scaled_tof_d2(geom, z);
    let mut dx_old = hi - lo;
    let mut dx = dx_old;
    for iter in 0..LAMBERT_MAX_ITER {
        if g < 0.0 {
            lo = z;
        } else if g > 0.0 {
            hi = z;
        } else if g == 0.0 {
            return Ok(LambertMinimum { z, f, d2f: h });
        } else {
            return Err(FalakError::ConvergenceError {
                message: format!(
                    "Lambert minimum time of flight: non-finite slope at z = {z} \
                     (degenerate geometry)"
                )
                .into(),
                iterations: iter,
            });
        }
        let step = g / h;
        // Converged when the Newton correction is negligible — tested before
        // the bracket safeguard, which would reject a correction below the
        // resolution of z (z − step == z) and fall back to bisection.
        if (h > 0.0 && step.abs() <= LAMBERT_MIN_Z_TOL * z) || hi - lo <= 4.0 * f64::EPSILON * hi {
            return Ok(LambertMinimum { z, f, d2f: h });
        }

        let z_newton = z - step;
        let newton_ok = h > 0.0
            && step.is_finite()
            && z_newton > lo
            && z_newton < hi
            && (2.0 * step).abs() <= dx_old.abs();
        dx_old = dx;
        if newton_ok {
            dx = step;
            z = z_newton;
        } else {
            dx = 0.5 * (hi - lo);
            z = lo + dx;
        }
        (f, g, h) = lambert_scaled_tof_d2(geom, z);
    }

    Err(FalakError::ConvergenceError {
        message: format!("Lambert minimum time of flight did not converge (z = {z})").into(),
        iterations: LAMBERT_MAX_ITER,
    })
}

/// Solve F(z) = `target` on one side of the minimum: `bracket` is
/// (z at the interval end, z_min) for the left solution (F decreasing,
/// `increasing = false`) or (z_min, z at the interval end) for the right one.
/// `guess` is used as the starting point if it lies inside the bracket,
/// otherwise the midpoint is.
#[must_use = "returns the universal variable z"]
fn lambert_solve_branch(
    geom: &LambertGeometry,
    target: f64,
    bracket: (f64, f64),
    guess: f64,
    increasing: bool,
) -> Result<f64> {
    let (lo, hi) = bracket;
    let z = if guess > lo && guess < hi {
        guess
    } else {
        0.5 * (lo + hi)
    };
    let (f, df) = lambert_scaled_tof(geom, z);
    lambert_newton(
        geom,
        target,
        bracket,
        (z, f, df),
        increasing,
        LAMBERT_MULTI_REV_TOL_LOOSE,
    )
}

/// Semi-major axis (m) of the transfer orbit at universal variable z > 0:
/// a = x²/z = y/(z·C(z)) (z = ΔE², x = √a·ΔE).
#[must_use]
fn lambert_semi_major_axis(geom: &LambertGeometry, z: f64) -> f64 {
    let st = stumpff_terms(z);
    geom.y(z, &st) / (z * st.c2)
}

/// Reject `revolutions == 0` for the multi-revolution solvers.
fn validate_revolutions(context: &'static str, revolutions: u32) -> Result<()> {
    if revolutions == 0 {
        return Err(FalakError::InvalidParameter(
            format!(
                "{context} must be at least 1; use `lambert` for zero-revolution transfers, \
                 which exist for every positive time of flight"
            )
            .into(),
        ));
    }
    Ok(())
}

/// Solve the multi-revolution Lambert problem: find the two transfer orbits
/// that connect two positions in a given time of flight after N complete
/// revolutions.
///
/// The spacecraft sweeps a total angle Δν + 2πN, where Δν ∈ (0°, 360°) is the
/// transfer angle selected by `prograde` exactly as in [`lambert`] (short way
/// if the motion r₁ → r₂ is counter-clockwise about +z for `prograde = true`,
/// long way otherwise). Such transfers are always elliptic and take more than
/// N but less than N + 1 periods of their orbit.
///
/// Uses the same universal-variable formulation as [`lambert`]: an
/// N-revolution transfer has z = ΔE² ∈ ((2πN)², (2π(N + 1))²), ΔE being the
/// change in eccentric anomaly. On that interval the time of flight t(z)
/// tends to +∞ at both ends and has a single minimum t_min(N) (see
/// [`lambert_min_time_of_flight`]), located by safeguarded Newton iteration
/// on dt/dz = 0 with the analytic second derivative. Every tof > t_min has
/// one solution on each side of the minimum, each found by the same bracketed
/// Newton iteration as [`lambert`]; at tof = t_min they merge. The two
/// solutions are labelled by the semi-major axis a = y/(z·C(z)) of their
/// transfer orbits, not by the side of the minimum they lie on.
///
/// Accuracy: the time of flight is matched to 10⁻¹² (relative), as in
/// [`lambert`], so the arrival error grows with the duration of the
/// transfer: for a LEO-like orbit (7000 km → 8000 km, 135°) the solutions
/// reach r₂ within 1 µm at N = 10, 1 mm at N = 1000 and 0.1 m at
/// N = 10⁴. Because z ≈ (2πN)² resolves the change in eccentric anomaly only
/// to ≈ 2πN·ε, the 10⁻¹² tolerance becomes unreachable for N ≳ 10⁵; residuals
/// up to 10⁻¹⁰ are accepted, larger ones (from N ≈ 10⁶ on) are reported as
/// [`FalakError::ConvergenceError`]. Accuracy also degrades when r₁ ≈ r₂ with
/// Δν close to 0° or 360°, where the minimum approaches an end of the
/// interval.
///
/// # Arguments
///
/// * `r1_vec` — Departure position `[x, y, z]` (metres, inertial frame),
///   finite and non-zero
/// * `r2_vec` — Arrival position `[x, y, z]` (metres, inertial frame),
///   finite, non-zero and not collinear with `r1_vec`
/// * `tof` — Time of flight (seconds), finite and ≥ t_min(N)
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
/// * `prograde` — Direction of motion, as for [`lambert`]
/// * `revolutions` — Number of complete revolutions N, ≥ 1
///
/// # Errors
///
/// * [`FalakError::NonFinite`] — any component of the inputs is NaN or ±∞.
/// * [`FalakError::InvalidParameter`] — `tof` or `mu` is not positive, a
///   position vector is zero or too large to square, the positions are
///   collinear (as for [`lambert`]), `revolutions` is 0 (use [`lambert`]), or
///   `tof` is below the minimum time of flight t_min(N) (the message states
///   t_min). A `tof` within 10⁻¹² (relative) of t_min returns the single
///   merged solution in both fields.
/// * [`FalakError::ConvergenceError`] — the minimum or a solution could not
///   be located to tolerance (extreme, ill-conditioned inputs only, such as
///   N ≳ 10⁶ revolutions; see above).
/// * [`FalakError::MathError`] — a converged solution has a vanishing
///   Lagrange coefficient g or non-finite velocities.
#[must_use = "returns the Lambert solutions"]
#[instrument(level = "debug")]
pub fn lambert_multi_rev(
    r1_vec: [f64; 3],
    r2_vec: [f64; 3],
    tof: f64,
    mu: f64,
    prograde: bool,
    revolutions: u32,
) -> Result<LambertMultiRev> {
    require_all_finite(&r1_vec, "lambert_multi_rev: r1_vec")?;
    require_all_finite(&r2_vec, "lambert_multi_rev: r2_vec")?;
    validate_positive("lambert_multi_rev: tof", tof)?;
    validate_positive("lambert_multi_rev: mu", mu)?;
    validate_revolutions("lambert_multi_rev: revolutions", revolutions)?;

    let geom = lambert_geometry(r1_vec, r2_vec, prograde)?.with_revolutions(revolutions);
    let sqrt_mu = mu.sqrt();
    let target = sqrt_mu * tof;
    let min = lambert_min_z(&geom, revolutions)?;
    if target < min.f * (1.0 - LAMBERT_TOL) {
        return Err(FalakError::InvalidParameter(
            format!(
                "time of flight {tof} s is below the minimum {} s for a \
                 {revolutions}-revolution transfer between these positions",
                min.f / sqrt_mu
            )
            .into(),
        ));
    }

    let (z_left, z_right) = if target <= min.f * (1.0 + LAMBERT_TOL) {
        // Within round-off of t_min: the two solutions merge.
        (min.z, min.z)
    } else {
        // Start from the parabola F ≈ F_min + F″·(z − z_min)²/2; a guess
        // outside the bracket (NaN if F″ ≤ 0) falls back to bisection.
        let dz = (2.0 * (target - min.f) / min.d2f).sqrt();
        let (z_lo, z_hi) = multi_rev_interval(revolutions);
        (
            lambert_solve_branch(&geom, target, (z_lo, min.z), min.z - dz, false)?,
            lambert_solve_branch(&geom, target, (min.z, z_hi), min.z + dz, true)?,
        )
    };

    let left = lambert_solve_velocities(r1_vec, r2_vec, &geom, z_left, mu)?;
    let right = lambert_solve_velocities(r1_vec, r2_vec, &geom, z_right, mu)?;
    let (short_period, long_period) =
        if lambert_semi_major_axis(&geom, z_left) <= lambert_semi_major_axis(&geom, z_right) {
            (left, right)
        } else {
            (right, left)
        };
    Ok(LambertMultiRev {
        revolutions,
        short_period,
        long_period,
    })
}

/// Minimum time of flight (s) of a Lambert transfer with N complete
/// revolutions between two positions.
///
/// N-revolution transfers (see [`lambert_multi_rev`]) exist only for
/// tof ≥ t_min(N): with z = ΔE² ∈ ((2πN)², (2π(N + 1))²) the time of flight
/// tends to +∞ at both ends of the interval and has a single minimum inside,
/// found by safeguarded Newton iteration on dt/dz = 0. t_min grows roughly
/// linearly with N. Zero-revolution transfers ([`lambert`]) exist for every
/// tof > 0, so N = 0 is rejected.
///
/// # Arguments
///
/// * `r1_vec` — Departure position `[x, y, z]` (metres, inertial frame),
///   finite and non-zero
/// * `r2_vec` — Arrival position `[x, y, z]` (metres, inertial frame),
///   finite, non-zero and not collinear with `r1_vec`
/// * `mu` — Gravitational parameter μ (m³/s²), finite and > 0
/// * `prograde` — Direction of motion, as for [`lambert`]
/// * `revolutions` — Number of complete revolutions N, ≥ 1
///
/// # Errors
///
/// * [`FalakError::NonFinite`] — any component of the inputs is NaN or ±∞.
/// * [`FalakError::InvalidParameter`] — `mu` is not positive, a position
///   vector is zero or too large to square, the positions are collinear (as
///   for [`lambert`]), or `revolutions` is 0.
/// * [`FalakError::ConvergenceError`] — the minimum could not be located
///   (extreme, ill-conditioned inputs only).
#[must_use = "returns the minimum time of flight"]
#[instrument(level = "debug")]
pub fn lambert_min_time_of_flight(
    r1_vec: [f64; 3],
    r2_vec: [f64; 3],
    mu: f64,
    prograde: bool,
    revolutions: u32,
) -> Result<f64> {
    require_all_finite(&r1_vec, "lambert_min_time_of_flight: r1_vec")?;
    require_all_finite(&r2_vec, "lambert_min_time_of_flight: r2_vec")?;
    validate_positive("lambert_min_time_of_flight: mu", mu)?;
    validate_revolutions("lambert_min_time_of_flight: revolutions", revolutions)?;

    let geom = lambert_geometry(r1_vec, r2_vec, prograde)?.with_revolutions(revolutions);
    let min = lambert_min_z(&geom, revolutions)?;
    Ok(min.f / mu.sqrt())
}

// ── Helpers ───────────────────────────────────────────────────────────────

/// Require `value` to be finite ([`FalakError::NonFinite`]) and strictly
/// positive ([`FalakError::InvalidParameter`]). `context` is "fn: param".
fn validate_positive(context: &'static str, value: f64) -> Result<()> {
    require_finite(value, context)?;
    if value <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("{context} must be positive, got {value}").into(),
        ));
    }
    Ok(())
}

/// Require an inclination change Δi (rad) to be finite and within [0, π].
fn validate_inclination_change(context: &'static str, delta_inclination: f64) -> Result<()> {
    require_finite(delta_inclination, context)?;
    if !(0.0..=PI).contains(&delta_inclination) {
        return Err(FalakError::InvalidParameter(
            format!("{context} must be in [0, π] rad, got {delta_inclination}").into(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU_EARTH: f64 = 3.986_004_418e14;
    const MU_SUN: f64 = 1.327_124_400_18e20;
    const R_LEO: f64 = 6.671e6; // ~300 km altitude
    const R_GEO: f64 = 42_164.0e3;

    fn norm3(v: [f64; 3]) -> f64 {
        (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
    }

    /// Position at angle `deg` (degrees) in the xy-plane at radius `r` (m).
    fn planar(r: f64, deg: f64) -> [f64; 3] {
        let (s, c) = deg.to_radians().sin_cos();
        [r * c, r * s, 0.0]
    }

    fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    /// Independent check: integrate r̈ = −μr/|r|³ with classical RK4 from
    /// (r0, v0) over `tof` seconds and return the final position.
    fn propagate_rk4(r0: [f64; 3], v0: [f64; 3], tof: f64, mu: f64, steps: u32) -> [f64; 3] {
        propagate_rk4_swept(r0, v0, tof, mu, steps).0
    }

    /// RK4 as in [`propagate_rk4`], also returning the total angle (rad)
    /// swept by the position vector about the initial angular momentum,
    /// accumulated step by step (so complete revolutions are counted).
    fn propagate_rk4_swept(
        r0: [f64; 3],
        v0: [f64; 3],
        tof: f64,
        mu: f64,
        steps: u32,
    ) -> ([f64; 3], f64) {
        fn deriv(s: [f64; 6], mu: f64) -> [f64; 6] {
            let d = norm3([s[0], s[1], s[2]]);
            let k = -mu / (d * d * d);
            [s[3], s[4], s[5], k * s[0], k * s[1], k * s[2]]
        }
        fn axpy(s: [f64; 6], k: [f64; 6], h: f64) -> [f64; 6] {
            std::array::from_fn(|i| s[i] + h * k[i])
        }
        let h_vec = cross3(r0, v0);
        let h_hat = h_vec.map(|c| c / norm3(h_vec));
        let h = tof / f64::from(steps);
        let mut s = [r0[0], r0[1], r0[2], v0[0], v0[1], v0[2]];
        let mut swept = 0.0;
        for _ in 0..steps {
            let prev = [s[0], s[1], s[2]];
            let k1 = deriv(s, mu);
            let k2 = deriv(axpy(s, k1, 0.5 * h), mu);
            let k3 = deriv(axpy(s, k2, 0.5 * h), mu);
            let k4 = deriv(axpy(s, k3, h), mu);
            s = std::array::from_fn(|i| {
                s[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            });
            let cur = [s[0], s[1], s[2]];
            swept += dot3(cross3(prev, cur), h_hat).atan2(dot3(prev, cur));
        }
        ([s[0], s[1], s[2]], swept)
    }

    /// Independent arrival state: Keplerian elements of (r1, v1) propagated
    /// analytically for `tof` seconds (crate::kepler / crate::propagate).
    fn kepler_arrival(r1: [f64; 3], v1: [f64; 3], tof: f64, mu: f64) -> crate::kepler::StateVector {
        let el =
            crate::kepler::state_to_elements(&crate::kepler::StateVector::new(r1, v1), mu).unwrap();
        crate::propagate::kepler_to_state(&el, mu, tof).unwrap()
    }

    /// Transfer angle Δν ∈ (0, 2π) (rad) from r1 to r2 for motion about the
    /// direction `h` (independent restatement of `lambert`'s rule).
    fn transfer_angle(r1: [f64; 3], r2: [f64; 3], h: [f64; 3]) -> f64 {
        let c = cross3(r1, r2);
        let theta = norm3(c).atan2(dot3(r1, r2));
        if dot3(c, h) >= 0.0 {
            theta
        } else {
            TAU - theta
        }
    }

    /// Independent N-revolution time of flight (s) from r1 to r2 on the
    /// conic with semi-latus rectum `p` (m) and transfer angle `dnu` (rad):
    /// Lagrange coefficients of the p-iteration method (Bate, Mueller &
    /// White §5.4) give v1 and v2, Kepler's equation the time. NaN unless
    /// the conic is an ellipse.
    fn tof_from_p(r1: [f64; 3], r2: [f64; 3], dnu: f64, p: f64, mu: f64, n: u32) -> f64 {
        let (r1m, r2m) = (norm3(r1), norm3(r2));
        let one_minus_cos = 1.0 - dnu.cos();
        let f = 1.0 - r2m / p * one_minus_cos;
        let g = r1m * r2m * dnu.sin() / (mu * p).sqrt();
        let g_dot = 1.0 - r1m / p * one_minus_cos;
        let v1: [f64; 3] = std::array::from_fn(|i| (r2[i] - f * r1[i]) / g);
        let v2: [f64; 3] = std::array::from_fn(|i| (g_dot * r2[i] - r1[i]) / g);
        let a = 1.0 / (2.0 / r1m - dot3(v1, v1) / mu);
        if a.is_nan() || a <= 0.0 {
            return f64::NAN;
        }
        // e·sin E = r·v/√(μa), e·cos E = 1 − r/a; M = E − e·sin E.
        let sqrt_mu_a = (mu * a).sqrt();
        let (es1, ec1) = (dot3(r1, v1) / sqrt_mu_a, 1.0 - r1m / a);
        let (es2, ec2) = (dot3(r2, v2) / sqrt_mu_a, 1.0 - r2m / a);
        let de = (es2.atan2(ec2) - es1.atan2(ec1)).rem_euclid(TAU) + TAU * f64::from(n);
        (de - (es2 - es1)) * (a * a * a / mu).sqrt()
    }

    /// Brute-force minimum over p of [`tof_from_p`]: log-spaced scan of the
    /// whole range of conics, then golden-section refinement.
    fn brute_force_min_tof(r1: [f64; 3], r2: [f64; 3], dnu: f64, mu: f64, n: u32) -> f64 {
        let scale = (norm3(r1) * norm3(r2)).sqrt();
        let tof = |p: f64| tof_from_p(r1, r2, dnu, p, mu, n);
        let steps = 200_000;
        let (ln_lo, ln_hi) = ((1e-6 * scale).ln(), (1e3 * scale).ln());
        let p_at = |k: i32| (ln_lo + (ln_hi - ln_lo) * f64::from(k) / f64::from(steps)).exp();
        let mut best = (f64::INFINITY, 0);
        for k in 0..=steps {
            let t = tof(p_at(k));
            if t < best.0 {
                best = (t, k);
            }
        }
        assert!(best.0.is_finite(), "no elliptic conic found");
        let (mut lo, mut hi) = (p_at(best.1 - 1), p_at(best.1 + 1));
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..200 {
            let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if tof(a) < tof(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        tof(0.5 * (lo + hi))
    }

    /// Distance (m) between r2 and the RK4-propagated Lambert departure state.
    fn arrival_miss(r1: [f64; 3], r2: [f64; 3], v1: [f64; 3], tof: f64, mu: f64) -> f64 {
        let rf = propagate_rk4(r1, v1, tof, mu, 20_000);
        norm3([rf[0] - r2[0], rf[1] - r2[1], rf[2] - r2[2]])
    }

    /// Period (s) of the orbit through (r, v), NaN if unbound.
    fn orbit_period(r: [f64; 3], v: [f64; 3], mu: f64) -> f64 {
        let a = 1.0 / (2.0 / norm3(r) - norm3(v).powi(2) / mu);
        if a > 0.0 {
            TAU * (a * a * a / mu).sqrt()
        } else {
            f64::NAN
        }
    }

    /// Euler's parabolic time of flight (s) for the short way:
    /// 6√μ·t = (r₁ + r₂ + c)^{3/2} − (r₁ + r₂ − c)^{3/2}.
    fn parabolic_tof_short(r1: [f64; 3], r2: [f64; 3], mu: f64) -> f64 {
        let c = norm3([r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]]);
        let s = norm3(r1) + norm3(r2);
        ((s + c).powf(1.5) - (s - c).powf(1.5)) / (6.0 * mu.sqrt())
    }

    fn assert_vec_close(got: [f64; 3], want: [f64; 3], tol: f64, what: &str) {
        for i in 0..3 {
            assert!(
                (got[i] - want[i]).abs() < tol,
                "{what}[{i}]: got {:.6} want {:.6} (tol {tol})",
                got[i],
                want[i]
            );
        }
    }

    // ── Hohmann ──────────────────────────────────────────────────────

    #[test]
    fn hohmann_leo_to_geo() {
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        // Standard textbook: ~3.9 km/s total
        assert!(
            (h.total_delta_v - 3893.0).abs() < 50.0,
            "LEO→GEO Hohmann Δv: {} m/s",
            h.total_delta_v
        );
        // Time of flight: ~5.26 hours
        let tof_hours = h.time_of_flight / 3600.0;
        assert!((tof_hours - 5.26).abs() < 0.2, "TOF: {tof_hours} hours");
        assert!(h.delta_v1 > 0.0);
        assert!(h.delta_v2 > 0.0);
        assert!(h.delta_v1 > h.delta_v2); // departure burn is larger
    }

    #[test]
    fn hohmann_symmetric() {
        // Transfer up then down should have same total delta-v
        let up = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        let down = hohmann(R_GEO, R_LEO, MU_EARTH).unwrap();
        assert!(
            (up.total_delta_v - down.total_delta_v).abs() < 1e-6,
            "up: {} down: {}",
            up.total_delta_v,
            down.total_delta_v
        );
    }

    #[test]
    fn hohmann_same_orbit() {
        let h = hohmann(R_LEO, R_LEO, MU_EARTH).unwrap();
        assert!(h.total_delta_v < 1e-6, "same orbit Δv: {}", h.total_delta_v);
    }

    #[test]
    fn hohmann_invalid() {
        assert!(hohmann(-1.0, R_GEO, MU_EARTH).is_err());
        assert!(hohmann(R_LEO, -1.0, MU_EARTH).is_err());
        assert!(hohmann(R_LEO, R_GEO, -1.0).is_err());
    }

    #[test]
    fn hohmann_rejects_non_finite() {
        // Regression: NaN/Inf used to return Ok with NaN/Inf fields.
        for (r1, r2, mu) in [
            (f64::NAN, R_GEO, MU_EARTH),
            (f64::INFINITY, R_GEO, MU_EARTH),
            (R_LEO, f64::INFINITY, MU_EARTH),
            (R_LEO, R_GEO, f64::NAN),
        ] {
            assert!(
                matches!(hohmann(r1, r2, mu), Err(FalakError::NonFinite { .. })),
                "hohmann({r1}, {r2}, {mu}) should be NonFinite"
            );
        }
    }

    // ── Bi-elliptic ──────────────────────────────────────────────────

    #[test]
    fn bi_elliptic_basic() {
        let r_inter = R_GEO * 3.0;
        let b = bi_elliptic(R_LEO, R_GEO, r_inter, MU_EARTH).unwrap();
        assert!(b.total_delta_v > 0.0);
        assert!(b.time_of_flight > 0.0);
        assert_eq!(b.intermediate_radius, r_inter);
        // Bi-elliptic should be more expensive than Hohmann for low ratios
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        assert!(
            b.total_delta_v > h.total_delta_v,
            "bi-elliptic {} should cost more than Hohmann {} for r2/r1={:.1}",
            b.total_delta_v,
            h.total_delta_v,
            R_GEO / R_LEO
        );
    }

    #[test]
    fn bi_elliptic_high_ratio() {
        // Ratio 15 lies in the 11.94–15.58 band, where bi-elliptic wins only
        // for a large enough r_b; r_b = 2·r2 is large enough here.
        let r1 = 7e6;
        let r2 = r1 * 15.0; // ratio = 15
        let r_inter = r2 * 2.0;
        let b = bi_elliptic(r1, r2, r_inter, MU_EARTH).unwrap();
        let h = hohmann(r1, r2, MU_EARTH).unwrap();
        assert!(
            b.total_delta_v < h.total_delta_v,
            "bi-elliptic {} should beat Hohmann {} at ratio 15",
            b.total_delta_v,
            h.total_delta_v
        );
    }

    #[test]
    fn bi_elliptic_crossover_regions() {
        // Regression for the doc: the classical thresholds are 11.94 and 15.58.
        let r1 = 7e6;
        let wins = |ratio: f64, rb_over_r1: f64| {
            let r2 = r1 * ratio;
            let b = bi_elliptic(r1, r2, r1 * rb_over_r1, MU_EARTH).unwrap();
            b.total_delta_v < hohmann(r1, r2, MU_EARTH).unwrap().total_delta_v
        };
        // Below 11.94: Hohmann wins even for a huge r_b.
        assert!(!wins(11.5, 1e6));
        // 11.94–15.58: depends on r_b.
        assert!(!wins(13.0, 13.0 * 1.5));
        assert!(wins(13.0, 1e4));
        // Above 15.58: bi-elliptic wins for any r_b > r2.
        assert!(wins(16.0, 16.0 * 1.01));
        assert!(wins(16.0, 1e4));
    }

    #[test]
    fn bi_elliptic_invalid() {
        // r_intermediate must exceed both radii
        assert!(bi_elliptic(R_LEO, R_GEO, R_LEO, MU_EARTH).is_err());
        assert!(bi_elliptic(R_LEO, R_GEO, -1.0, MU_EARTH).is_err());
        assert!(matches!(
            bi_elliptic(R_LEO, R_GEO, f64::INFINITY, MU_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
    }

    // ── Plane change ─────────────────────────────────────────────────

    #[test]
    fn plane_change_basic() {
        let v = (MU_EARTH / R_LEO).sqrt(); // circular LEO speed
        let di = 28.5_f64.to_radians(); // Cape Canaveral latitude
        let pc = plane_change(v, di).unwrap();
        // Should be substantial — several km/s for LEO at 28.5°
        assert!(pc.delta_v > 3000.0, "plane change Δv: {}", pc.delta_v);
        assert!((pc.delta_inclination - di).abs() < 1e-15);
    }

    #[test]
    fn plane_change_zero() {
        let pc = plane_change(7700.0, 0.0).unwrap();
        assert!(pc.delta_v < 1e-10);
    }

    #[test]
    fn plane_change_invalid() {
        assert!(plane_change(-1.0, 0.5).is_err());
        assert!(plane_change(7700.0, -0.1).is_err());
    }

    #[test]
    fn plane_change_angle_domain() {
        // Regression: Δi = 3π used to give a negative Δv.
        assert!(matches!(
            plane_change(7700.0, 3.0 * PI),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            plane_change(7700.0, f64::NAN),
            Err(FalakError::NonFinite { .. })
        ));
        // Δi = π reverses the velocity: Δv = 2v exactly.
        let pc = plane_change(7700.0, PI).unwrap();
        assert!((pc.delta_v - 15_400.0).abs() < 1e-9, "Δv = {}", pc.delta_v);
    }

    // ── Phasing ──────────────────────────────────────────────────────

    #[test]
    fn phasing_basic() {
        let r = 7e6;
        let phase = std::f64::consts::FRAC_PI_4; // 45° phase advance
        let (dv, t_phase) = phasing(r, MU_EARTH, phase, 1).unwrap();
        assert!(dv > 0.0, "phasing Δv should be positive");
        let t_orig = crate::kepler::orbital_period(r, MU_EARTH).unwrap();
        assert!(
            t_phase < t_orig,
            "phasing period should be shorter for positive phase advance"
        );
        // T_phase = T·(1 − 45°/360°) and Δv from vis-viva (independent):
        // a = 6 403 784.99 m, Δv = 359.8628 m/s.
        assert!((t_phase - 0.875 * t_orig).abs() < 1e-9 * t_orig);
        assert!((dv - 359.8628).abs() < 1e-3, "Δv = {dv}");
    }

    #[test]
    fn phasing_invalid() {
        assert!(phasing(-1.0, MU_EARTH, 1.0, 1).is_err());
        assert!(phasing(7e6, MU_EARTH, 1.0, 0).is_err());
    }

    #[test]
    fn phasing_rejects_unphysical_orbit() {
        // Regression: φ = 240° at n = 1 needs a = 3365 km < r/2 (Ok(NaN, …)
        // before); φ = 400° gave a negative period. Bound: n·232.72°.
        let r = 7e6;
        for deg in [240.0, 400.0, 233.0] {
            assert!(
                matches!(
                    phasing(r, MU_EARTH, f64::to_radians(deg), 1),
                    Err(FalakError::InvalidParameter(_))
                ),
                "phase {deg}° should be rejected"
            );
        }
        assert!(matches!(
            phasing(r, MU_EARTH, f64::NAN, 1),
            Err(FalakError::NonFinite { .. })
        ));
        // Just inside the bound the phasing orbit is a real, very eccentric
        // ellipse: a = 3.5132 Mm, other apsis 2a − r = 26.4 km.
        let (dv, t) = phasing(r, MU_EARTH, 232.0_f64.to_radians(), 1).unwrap();
        assert!(dv.is_finite() && t > 0.0);
        assert!((dv - 6891.885).abs() < 0.01, "Δv = {dv}");
        // With two phasing orbits the same angle is easy.
        assert!(phasing(r, MU_EARTH, 240.0_f64.to_radians(), 2).is_ok());
        // Negative phase (target behind): longer period, always valid.
        let (_, t_neg) = phasing(r, MU_EARTH, -400.0_f64.to_radians(), 1).unwrap();
        assert!(t_neg > crate::kepler::orbital_period(r, MU_EARTH).unwrap());
    }

    // ── Lambert ─────────────────────────────────────────────────────────

    #[test]
    fn lambert_recovers_known_orbit() {
        // Create a known orbit, propagate to get two states, then verify
        // Lambert recovers the velocities.
        let elem = crate::orbit::OrbitalElements::new(7e6, 0.1, 0.5, 1.0, 0.5, 0.0).unwrap();
        let state1 = crate::kepler::elements_to_state(&elem, MU_EARTH).unwrap();

        let dt = 1200.0; // 20 minutes
        let state2 = crate::propagate::kepler_to_state(&elem, MU_EARTH, dt).unwrap();

        let sol = lambert(state1.position, state2.position, dt, MU_EARTH, true).unwrap();

        // Departure velocity should match state1.velocity
        for i in 0..3 {
            let diff = (sol.v1[i] - state1.velocity[i]).abs();
            assert!(
                diff < 1.0, // within 1 m/s
                "v1[{i}]: Lambert={:.3} vs expected={:.3}, diff={diff:.3}",
                sol.v1[i],
                state1.velocity[i]
            );
        }

        // Arrival velocity should match state2.velocity
        for i in 0..3 {
            let diff = (sol.v2[i] - state2.velocity[i]).abs();
            assert!(
                diff < 1.0,
                "v2[{i}]: Lambert={:.3} vs expected={:.3}, diff={diff:.3}",
                sol.v2[i],
                state2.velocity[i]
            );
        }
    }

    #[test]
    fn lambert_circular_orbit() {
        // Circular equatorial orbit: 90° transfer
        let r = 7e6;
        let v_circ = (MU_EARTH / r).sqrt();
        let r1 = [r, 0.0, 0.0];
        let r2 = [0.0, r, 0.0]; // 90° ahead

        // TOF for 90° on a circular orbit
        let period = crate::kepler::orbital_period(r, MU_EARTH).unwrap();
        let tof = period / 4.0;

        let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();

        // Departure velocity should be [0, v_circ, 0]
        assert!(
            sol.v1[0].abs() < 1e-6,
            "v1_x should be ~0, got {}",
            sol.v1[0]
        );
        assert!(
            (sol.v1[1] - v_circ).abs() < 1e-6,
            "v1_y should be ~{v_circ}, got {}",
            sol.v1[1]
        );
    }

    #[test]
    fn lambert_textbook_examples() {
        // Curtis, Orbital Mechanics for Engineering Students, Example 5.2
        // (μ = 398 600 km³/s²): v1 = (−5.9925, 1.9254, 3.2456) km/s,
        // v2 = (−3.3125, −4.1966, −0.38529) km/s.
        let mu = 398_600.0e9;
        let sol = lambert(
            [5000e3, 10_000e3, 2100e3],
            [-14_600e3, 2500e3, 7000e3],
            3600.0,
            mu,
            true,
        )
        .unwrap();
        assert_vec_close(sol.v1, [-5992.5, 1925.4, 3245.6], 0.1, "Curtis v1");
        assert_vec_close(sol.v2, [-3312.5, -4196.6, -385.29], 0.1, "Curtis v2");

        // Vallado, Fundamentals of Astrodynamics, Example 7-5:
        // v1 = (2.058913, 2.915965, 0) km/s, v2 = (−3.451565, 0.910315, 0) km/s.
        let sol = lambert(
            [15_945.34e3, 0.0, 0.0],
            [12_214.838_99e3, 10_249.467_31e3, 0.0],
            76.0 * 60.0,
            mu,
            true,
        )
        .unwrap();
        assert_vec_close(sol.v1, [2058.913, 2915.965, 0.0], 0.01, "Vallado v1");
        assert_vec_close(sol.v2, [-3451.565, 910.315, 0.0], 0.01, "Vallado v2");
    }

    #[test]
    fn lambert_near_hohmann() {
        // Verify Lambert gives approximately Hohmann-like delta-v for a
        // near-180° transfer (exact 180° is degenerate for Lambert).
        let r1_mag = R_LEO;
        let r2_mag = R_GEO;
        // Offset slightly from 180° to avoid collinear degeneracy
        let angle = 179.0_f64.to_radians();
        let r1 = [r1_mag, 0.0, 0.0];
        let r2 = [r2_mag * angle.cos(), r2_mag * angle.sin(), 0.0];

        let h = hohmann(r1_mag, r2_mag, MU_EARTH).unwrap();

        let sol = lambert(r1, r2, h.time_of_flight, MU_EARTH, true).unwrap();

        let v_dep = (sol.v1[0] * sol.v1[0] + sol.v1[1] * sol.v1[1] + sol.v1[2] * sol.v1[2]).sqrt();
        let v_circ = (MU_EARTH / r1_mag).sqrt();
        let lambert_dv1 = (v_dep - v_circ).abs();

        // Should be within ~100 m/s of Hohmann (not exact due to geometry offset)
        assert!(
            (lambert_dv1 - h.delta_v1).abs() < 100.0,
            "Lambert Δv1={lambert_dv1:.1} vs Hohmann Δv1={:.1}",
            h.delta_v1
        );
    }

    #[test]
    fn lambert_near_180_degrees_is_accurate() {
        // Regression: Δν from acos(cos Δν) lost ~1e-4 relative accuracy at
        // Δν = π − 10⁻⁶; the solution was Ok but missed r2 by 37.6 km.
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        let ang = PI - 1e-6;
        let r1 = [R_LEO, 0.0, 0.0];
        let r2 = [R_GEO * ang.cos(), R_GEO * ang.sin(), 0.0];
        let sol = lambert(r1, r2, h.time_of_flight, MU_EARTH, true).unwrap();

        let miss = arrival_miss(r1, r2, sol.v1, h.time_of_flight, MU_EARTH);
        assert!(miss < 1.0, "near-180° Lambert misses r2 by {miss} m");
        // Essentially the Hohmann ellipse: departure speed = v_p = 10 157.661 m/s.
        let v_p = (MU_EARTH * (2.0 / R_LEO - 1.0 / h.transfer_sma)).sqrt();
        assert!(
            (norm3(sol.v1) - v_p).abs() < 0.01,
            "|v1| = {} vs Hohmann v_p = {v_p}",
            norm3(sol.v1)
        );
    }

    #[test]
    fn lambert_invalid_inputs() {
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 7e6, 0.0];
        assert!(lambert(r1, r2, -1.0, MU_EARTH, true).is_err());
        assert!(lambert(r1, r2, 1000.0, -1.0, true).is_err());
        assert!(lambert([0.0; 3], r2, 1000.0, MU_EARTH, true).is_err());
    }

    #[test]
    fn lambert_rejects_non_finite() {
        // Regression: NaN inputs surfaced as ConvergenceError.
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 7e6, 0.0];
        let cases = [
            lambert([f64::NAN, 0.0, 0.0], r2, 1000.0, MU_EARTH, true),
            lambert(r1, [0.0, f64::INFINITY, 0.0], 1000.0, MU_EARTH, true),
            lambert(r1, r2, f64::NAN, MU_EARTH, true),
            lambert(r1, r2, f64::INFINITY, MU_EARTH, true),
            lambert(r1, r2, 1000.0, f64::NAN, true),
        ];
        for (i, res) in cases.into_iter().enumerate() {
            assert!(
                matches!(res, Err(FalakError::NonFinite { .. })),
                "case {i}: {res:?}"
            );
        }
    }

    #[test]
    fn lambert_retrograde() {
        // Clockwise transfer from +x to +y: the 270° long way
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 7e6, 0.0];
        let period = crate::kepler::orbital_period(7e6, MU_EARTH).unwrap();
        let tof = period * 0.75; // 270° the long way

        let sol = lambert(r1, r2, tof, MU_EARTH, false).unwrap();

        // Exactly the clockwise circular orbit: v1 = (0, −v_circ, 0).
        let v_circ = (MU_EARTH / 7e6).sqrt();
        assert_vec_close(sol.v1, [0.0, -v_circ, 0.0], 1e-6, "retrograde v1");
        assert_vec_close(sol.v2, [v_circ, 0.0, 0.0], 1e-6, "retrograde v2");
    }

    #[test]
    fn lambert_prograde_means_direction_of_motion() {
        // Regression for the doc: `prograde` selects h_z > 0, not short way.
        let r = 7e6;
        let r1 = [r, 0.0, 0.0];
        let h_z = |v: [f64; 3]| r1[0] * v[1] - r1[1] * v[0];
        // r2 at +90° ((r1×r2)_z > 0): prograde = short way, retrograde = long way.
        let r2 = planar(r, 90.0);
        let pro = lambert(r1, r2, 1500.0, MU_EARTH, true).unwrap();
        let retro = lambert(r1, r2, 4500.0, MU_EARTH, false).unwrap();
        assert!(h_z(pro.v1) > 0.0 && h_z(retro.v1) < 0.0);
        // r2 at −90° ((r1×r2)_z < 0): prograde is now the 270° long way.
        let r2 = planar(r, -90.0);
        let pro = lambert(r1, r2, 4500.0, MU_EARTH, true).unwrap();
        let retro = lambert(r1, r2, 1500.0, MU_EARTH, false).unwrap();
        assert!(h_z(pro.v1) > 0.0 && h_z(retro.v1) < 0.0);
        assert!(arrival_miss(r1, r2, pro.v1, 4500.0, MU_EARTH) < 1e-2);
        assert!(arrival_miss(r1, r2, retro.v1, 1500.0, MU_EARTH) < 1e-2);
    }

    // ── Combined maneuver ─────────────────────────────────────────────

    #[test]
    fn combined_maneuver_pure_altitude() {
        // With zero inclination change, the combined maneuver is a Hohmann transfer.
        let cm = combined_maneuver(R_LEO, R_GEO, 0.0, MU_EARTH).unwrap();
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        assert!((cm.delta_v - h.total_delta_v).abs() < 1e-9);
        assert!((cm.separate_delta_v - h.total_delta_v).abs() < 1e-9);
        assert!(cm.savings.abs() < 1e-9);
    }

    #[test]
    fn combined_maneuver_pure_plane_change() {
        // Same altitude, only plane change: should match plane_change function
        let r = 7e6;
        let di = 28.5_f64.to_radians();
        let cm = combined_maneuver(r, r, di, MU_EARTH).unwrap();
        let pc = plane_change((MU_EARTH / r).sqrt(), di).unwrap();
        assert!(
            (cm.delta_v - pc.delta_v).abs() < 1e-6,
            "combined={:.1} vs plane_change={:.1}",
            cm.delta_v,
            pc.delta_v
        );
    }

    #[test]
    fn combined_maneuver_saves_over_separate() {
        // Large plane change + altitude change: combined should save delta-v
        let cm = combined_maneuver(R_LEO, R_GEO, 28.5_f64.to_radians(), MU_EARTH).unwrap();
        assert!(
            cm.savings > 0.0,
            "combined should save over separate: savings={:.1}",
            cm.savings
        );
        assert!(
            cm.delta_v < cm.separate_delta_v,
            "combined {:.1} should < separate {:.1}",
            cm.delta_v,
            cm.separate_delta_v
        );
    }

    #[test]
    fn combined_maneuver_leo_to_geo_reference() {
        // Regression: the old model used √(v_c1² + v_c2² − 2v_c1v_c2 cos Δi)
        // (velocities that never coexist). Reference (vis-viva, μ_⊕, Δi = 28.5°):
        // Δv1 = v_p − v_c1 = 2427.769 m/s, Δv2 = 1830.670 m/s at GEO,
        // total 4258.439 m/s; Hohmann 3895.336 + 2·v_a·sin(14.25°) = 4686.522 m/s.
        let cm = combined_maneuver(R_LEO, R_GEO, 28.5_f64.to_radians(), MU_EARTH).unwrap();
        assert!((cm.delta_v - 4258.439).abs() < 0.01, "Δv = {}", cm.delta_v);
        assert!(
            (cm.separate_delta_v - 4686.522).abs() < 0.01,
            "separate = {}",
            cm.separate_delta_v
        );
        assert!(
            (cm.savings - 428.082).abs() < 0.01,
            "savings = {}",
            cm.savings
        );
        assert!((cm.v_initial - (MU_EARTH / R_LEO).sqrt()).abs() < 1e-9);
        assert!((cm.v_final - (MU_EARTH / R_GEO).sqrt()).abs() < 1e-9);

        // Lowering is the time reverse of raising: same total cost.
        let down = combined_maneuver(R_GEO, R_LEO, 28.5_f64.to_radians(), MU_EARTH).unwrap();
        assert!((down.delta_v - cm.delta_v).abs() < 1e-9);
        assert!((down.savings - cm.savings).abs() < 1e-9);
    }

    #[test]
    fn combined_maneuver_savings_non_negative() {
        for ratio in [0.2, 0.9, 1.0, 1.5, 6.32, 20.0] {
            for deg in [0.0, 1.0, 10.0, 28.5, 60.0, 90.0, 180.0] {
                let cm = combined_maneuver(R_LEO, R_LEO * ratio, f64::to_radians(deg), MU_EARTH)
                    .unwrap();
                assert!(cm.savings >= 0.0 && cm.delta_v <= cm.separate_delta_v + 1e-9);
            }
        }
    }

    #[test]
    fn combined_maneuver_invalid() {
        assert!(combined_maneuver(-1.0, R_GEO, 0.5, MU_EARTH).is_err());
        assert!(combined_maneuver(R_LEO, R_GEO, -0.1, MU_EARTH).is_err());
        assert!(matches!(
            combined_maneuver(R_LEO, R_GEO, 4.0, MU_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            combined_maneuver(R_LEO, f64::NAN, 0.5, MU_EARTH),
            Err(FalakError::NonFinite { .. })
        ));
    }

    // ── Lambert ─────────────────────────────────────────────────────────

    #[test]
    fn lambert_hyperbolic_short_tof() {
        // Very short TOF forces a hyperbolic transfer (high energy)
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 7e6, 0.0]; // 90°
        let tof = 500.0; // much shorter than quarter-period (~1400s)

        let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();

        // Speed should be higher than circular (hyperbolic excess)
        let v_circ = (MU_EARTH / 7e6).sqrt();
        let v1_mag = (sol.v1[0] * sol.v1[0] + sol.v1[1] * sol.v1[1] + sol.v1[2] * sol.v1[2]).sqrt();
        assert!(
            v1_mag > v_circ * 1.1,
            "short TOF should give higher speed: v1={v1_mag:.0}, v_circ={v_circ:.0}"
        );
        assert!(arrival_miss(r1, r2, sol.v1, tof, MU_EARTH) < 1e-3);
    }

    #[test]
    fn lambert_180_degrees_rejected() {
        // Exactly 180° (collinear, anti-parallel) is degenerate
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [-7e6, 0.0, 0.0]; // exactly opposite
        let result = lambert(r1, r2, 3000.0, MU_EARTH, true);
        assert!(
            matches!(result, Err(FalakError::InvalidParameter(_))),
            "180° transfer should be rejected as degenerate: {result:?}"
        );
    }

    #[test]
    fn lambert_zero_degrees_rejected() {
        // Regression: parallel positions gave A = NaN → ConvergenceError.
        let r1 = [7e6, 0.0, 0.0];
        for r2 in [[14e6, 0.0, 0.0], [7e6, 0.0, 0.0]] {
            for prograde in [true, false] {
                let result = lambert(r1, r2, 3000.0, MU_EARTH, prograde);
                assert!(
                    matches!(result, Err(FalakError::InvalidParameter(_))),
                    "0° transfer should be InvalidParameter: {result:?}"
                );
            }
        }
    }

    #[test]
    fn lambert_3d_inclined() {
        // Transfer with out-of-plane component
        let r1 = [7e6, 0.0, 0.0];
        let r2 = [0.0, 5e6, 5e6]; // inclined target
        let tof = 2000.0;

        let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();

        // Velocity should have z-component (out of plane)
        assert!(
            sol.v1[2].abs() > 100.0,
            "3D transfer should have vz component: vz={}",
            sol.v1[2]
        );

        // Velocities should be finite
        for i in 0..3 {
            assert!(sol.v1[i].is_finite());
            assert!(sol.v2[i].is_finite());
        }
        assert!(arrival_miss(r1, r2, sol.v1, tof, MU_EARTH) < 1e-3);
    }

    #[test]
    fn lambert_tof_beyond_mean_period() {
        // Regression: the initial guess was exactly 4π² when tof ≥ period at
        // (r1 + r2)/2, so C(z) = 0 and the solver failed. A 0-rev solution
        // always exists. References: independent bisection solver, confirmed
        // here by RK4 propagation.
        let r1 = [1.0e11, 0.0, 0.0];
        let r2 = [0.0, 1.5e11, 0.0];
        for (days, v1_ref) in [
            (279.0, 41_706.031_6),
            (280.0, 41_725.475_7),
            (300.0, 42_097.489_4),
            (400.0, 43_566.217_1),
        ] {
            let tof = days * 86_400.0;
            let sol = lambert(r1, r2, tof, MU_SUN, true).unwrap();
            assert!(
                (norm3(sol.v1) - v1_ref).abs() < 1e-3,
                "{days} d: |v1| = {} vs {v1_ref}",
                norm3(sol.v1)
            );
            let miss = arrival_miss(r1, r2, sol.v1, tof, MU_SUN);
            assert!(miss < 10.0, "{days} d: miss {miss} m");
        }

        // Earth, r = 7000 km, 90°, tof = one circular period.
        let r = 7e6;
        let p = crate::kepler::orbital_period(r, MU_EARTH).unwrap();
        let (r1, r2) = ([r, 0.0, 0.0], [0.0, r, 0.0]);
        let sol = lambert(r1, r2, p, MU_EARTH, true).unwrap();
        assert_vec_close(sol.v1, [6_276.634_086, 5_034.317_423, 0.0], 1e-3, "v1");
        assert!(arrival_miss(r1, r2, sol.v1, p, MU_EARTH) < 1e-2);
    }

    #[test]
    fn lambert_short_way_hyperbolic() {
        // Regression: the y < 0 recovery mirrored z's sign and cycled, so
        // about half of short-way hyperbolic transfers failed to converge.
        let r = 7e6;
        let r1 = [r, 0.0, 0.0];
        let r2 = planar(r, 30.0);
        let sol = lambert(r1, r2, 169.29, MU_EARTH, true).unwrap();
        assert_vec_close(sol.v1, [-4_839.328_757, 20_798.463_444, 0.0], 1e-3, "v1");

        // Sweep: tof = ½ × Euler's parabolic time is always hyperbolic.
        for r2_mag in [r, 2.0 * r] {
            for deg in (1..18).map(|k| f64::from(k) * 10.0) {
                let r2 = planar(r2_mag, deg);
                let tof = 0.5 * parabolic_tof_short(r1, r2, MU_EARTH);
                let sol = lambert(r1, r2, tof, MU_EARTH, true)
                    .unwrap_or_else(|e| panic!("Δν = {deg}°, r2 = {r2_mag}: {e}"));
                let energy = 0.5 * norm3(sol.v1).powi(2) - MU_EARTH / r;
                assert!(energy > 0.0, "Δν = {deg}°: not hyperbolic");
                let miss = arrival_miss(r1, r2, sol.v1, tof, MU_EARTH);
                assert!(miss < 1e-2, "Δν = {deg}°, r2 = {r2_mag}: miss {miss} m");
            }
        }
    }

    #[test]
    fn lambert_long_way_stays_zero_revolution() {
        // Regression: unbounded Newton steps jumped past z = 4π² and silently
        // converged on the 1-revolution branch (z = 99.3, 1.28 revs).
        let r = 7e6;
        let r1 = [r, 0.0, 0.0];
        for (deg, tof, v1_ref) in [
            (350.0, 5245.665, [-34.359_131, 7_352.244_408, 0.0]),
            (300.0, 2914.26, [-1_494.607_597, 6_361.891_328, 0.0]),
        ] {
            let r2 = planar(r, deg);
            let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();
            assert_vec_close(sol.v1, v1_ref, 1e-3, "v1");
            // 0-rev: the transfer takes less than one period of its orbit.
            let period = orbit_period(r1, sol.v1, MU_EARTH);
            assert!(tof < period, "Δν = {deg}°: tof {tof} ≥ period {period}");
            let miss = arrival_miss(r1, r2, sol.v1, tof, MU_EARTH);
            assert!(miss < 1e-2, "Δν = {deg}°: miss {miss} m");
        }
    }

    #[test]
    fn lambert_near_parabolic() {
        // Regression: closed-form Stumpff functions lost precision for small
        // |z|, so near-parabolic transfers could not meet the tolerance.
        let r = 7e6;
        let r1 = [r, 0.0, 0.0];
        let r2 = [0.0, 2.0 * r, 0.0];
        let tof = 1_749.168_46;
        let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();
        // Near-parabolic: departure speed ≈ escape speed √(2μ/r) = 10 671.731 m/s.
        let v_esc = (2.0 * MU_EARTH / r).sqrt();
        assert!(
            (norm3(sol.v1) - v_esc).abs() < 0.01,
            "|v1| = {}",
            norm3(sol.v1)
        );
        assert_vec_close(sol.v1, [-0.004_003, 10_671.734_908, 0.0], 1e-3, "v1");

        // tof = t_parabolic·(1 + δ): elliptic for δ > 0, hyperbolic for δ < 0.
        let t_par = parabolic_tof_short(r1, r2, MU_EARTH);
        for delta in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 0.0] {
            for sign in [1.0, -1.0] {
                let tof = t_par * (1.0 + sign * delta);
                let sol = lambert(r1, r2, tof, MU_EARTH, true)
                    .unwrap_or_else(|e| panic!("δ = {}: {e}", sign * delta));
                let miss = arrival_miss(r1, r2, sol.v1, tof, MU_EARTH);
                assert!(miss < 1e-2, "δ = {}: miss {miss} m", sign * delta);
                if delta >= 1e-4 {
                    let energy = 0.5 * norm3(sol.v1).powi(2) - MU_EARTH / r;
                    assert_eq!(energy < 0.0, sign > 0.0, "δ = {}", sign * delta);
                }
            }
        }
    }

    #[test]
    fn lambert_small_transfer_angles() {
        // Half-angle evaluation of y(z) keeps Δν near 0° and 360° accurate.
        let r = 7e6;
        let p = crate::kepler::orbital_period(r, MU_EARTH).unwrap();
        let r1 = [r, 0.0, 0.0];
        // Down to 10⁻⁷ rad, where the short-way solution is z ≈ 7·10⁻¹⁵. The
        // long way approaches z = 4π², where the attainable accuracy is set
        // by the resolution of z (≈ 0.5 m along a 44 000 km arc at 10⁻⁷ rad).
        for (deg, long_tol) in [
            (1.0, 1e-3),
            (0.01, 1e-2),
            (1e-4, 0.1),
            (1e-7_f64.to_degrees(), 1.0),
        ] {
            let r2 = planar(r, deg);
            // Long way (almost a full revolution) in one circular period.
            let sol = lambert(r1, r2, p, MU_EARTH, false).unwrap();
            let miss = arrival_miss(r1, r2, sol.v1, p, MU_EARTH);
            assert!(miss < long_tol, "Δν = 360° − {deg}°: miss {miss} m");
            // Short way in 90 % of the time a circular orbit needs.
            let tof = 0.9 * p * deg / 360.0;
            let sol = lambert(r1, r2, tof, MU_EARTH, true).unwrap();
            let miss = arrival_miss(r1, r2, sol.v1, tof, MU_EARTH);
            assert!(miss < 1e-3, "Δν = {deg}°: miss {miss} m");
        }
    }

    // ── Multi-revolution Lambert ─────────────────────────────────────────

    fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    /// Independent checks of one N-revolution solution: analytic Kepler
    /// propagation of (r1, v1) for `tof` reaches r2 and arrives with v2; the
    /// transfer lasts between N and N + 1 periods; RK4 sweeps Δν + 2πN (to
    /// 10⁻⁴ rad, the accuracy of fixed-step RK4 on the most eccentric cases —
    /// enough to tell revolutions apart); the motion is counter-clockwise
    /// about +z iff `prograde`. Returns the semi-major axis (m) from vis-viva.
    #[allow(clippy::too_many_arguments)]
    fn check_multi_rev(
        r1: [f64; 3],
        r2: [f64; 3],
        tof: f64,
        mu: f64,
        prograde: bool,
        n: u32,
        sol: &LambertSolution,
        what: &str,
    ) -> f64 {
        let arrival = kepler_arrival(r1, sol.v1, tof, mu);
        let miss = norm3(sub3(arrival.position, r2));
        assert!(miss < 1e-9 * norm3(r2), "{what}: misses r2 by {miss} m");
        let dv = norm3(sub3(arrival.velocity, sol.v2));
        assert!(dv < 1e-9 * norm3(sol.v2), "{what}: v2 off by {dv} m/s");

        let a = 1.0 / (2.0 / norm3(r1) - dot3(sol.v1, sol.v1) / mu);
        let periods = tof / (TAU * (a * a * a / mu).sqrt());
        let nf = f64::from(n);
        assert!(
            periods > nf && periods < nf + 1.0,
            "{what}: tof = {periods} periods"
        );

        let h = cross3(r1, sol.v1);
        assert_eq!(h[2] > 0.0, prograde, "{what}: wrong sense of motion");
        let (rf, swept) = propagate_rk4_swept(r1, sol.v1, tof, mu, 10_000 * (n + 1));
        let expected = transfer_angle(r1, r2, h) + TAU * nf;
        assert!(
            (swept - expected).abs() < 1e-4,
            "{what}: swept {swept} rad, expected Δν + 2πN = {expected} rad"
        );
        let rk4_miss = norm3(sub3(rf, r2));
        assert!(rk4_miss < 1e-4 * norm3(r2), "{what}: RK4 miss {rk4_miss} m");
        a
    }

    #[test]
    fn lambert_multi_rev_der_example() {
        // G. J. Der, "The Superior Lambert Algorithm", AMOS 2011, Example 1
        // (also the multi-revolution test case of the lamberthub suite,
        // checked there against the Izzo, Gooding and Arora solvers):
        // μ = 398 600.4418 km³/s², tof = 36 000 s, N = 1.
        let mu = 3.986_004_418e14;
        let r1 = [22_592_145.603, -1_599_915.239, -19_783_950.506];
        let r2 = [1_922_067.697, 4_054_157.051, -8_925_727.465];
        let tof = 36_000.0;
        // (prograde, "high" v1, v2, "low" v1, v2), km/s.
        let cases = [
            (
                true,
                [0.503_357_70, 0.618_694_08, -1.571_769_04],
                [-4.183_346_26, -1.132_627_27, 6.133_070_91],
                [-2.457_595_53, 1.169_458_01, 0.431_612_58],
                [-5.538_413_70, 0.018_222_20, 5.496_410_54],
            ),
            (
                false,
                [1.336_456_55, -0.946_545_65, 0.302_112_11],
                [4.936_286_78, 0.398_634_16, -5.615_930_92],
                [-1.388_616_08, -0.478_366_11, 2.212_801_54],
                [3.929_015_45, 1.508_719_43, -6.529_269_69],
            ),
        ];
        let km = |v: [f64; 3]| v.map(|c| c * 1e3);
        for (prograde, high_v1, high_v2, low_v1, low_v2) in cases {
            let sol = lambert_multi_rev(r1, r2, tof, mu, prograde, 1).unwrap();
            assert_eq!(sol.revolutions, 1);
            // Der's "high" path is the short-period orbit (smaller a, checked
            // by vis-viva in check_multi_rev), "low" the long-period one.
            let tag = if prograde { "prograde" } else { "retrograde" };
            assert_vec_close(sol.short_period.v1, km(high_v1), 1e-3, tag);
            assert_vec_close(sol.short_period.v2, km(high_v2), 1e-3, tag);
            assert_vec_close(sol.long_period.v1, km(low_v1), 1e-3, tag);
            assert_vec_close(sol.long_period.v2, km(low_v2), 1e-3, tag);
            let a_short = check_multi_rev(r1, r2, tof, mu, prograde, 1, &sol.short_period, tag);
            let a_long = check_multi_rev(r1, r2, tof, mu, prograde, 1, &sol.long_period, tag);
            assert!(a_short < a_long);
        }
        // The tabulated values carry 10⁻⁵ m/s resolution; all agree to
        // < 5·10⁻⁶ m/s except the prograde "low" v2, off by 5.2·10⁻⁴ m/s —
        // Kepler propagation of Der's own tabulated v1 gives our v2 (to the
        // 10⁻⁴ m/s that v1's rounding allows), so the table entry is slightly
        // inconsistent. Hence the 1 mm/s tolerance.
        //
        // Der / lamberthub: no one-revolution solution in 5 h.
        assert!(matches!(
            lambert_multi_rev(r1, r2, 5.0 * 3600.0, mu, true, 1),
            Err(FalakError::InvalidParameter(_))
        ));
    }

    #[test]
    fn lambert_multi_rev_reaches_target() {
        // Planar and 3-D geometries, both directions, N = 1, 2, 5: each
        // solution is checked by independent propagation (see check_multi_rev).
        let geometries = [
            (
                "planar 100°",
                MU_EARTH,
                planar(7e6, 0.0),
                planar(9e6, 100.0),
            ),
            (
                "planar 300°",
                MU_EARTH,
                planar(7e6, 0.0),
                planar(7.5e6, 300.0),
            ),
            ("3-D", MU_EARTH, [7e6, 1e6, -2e6], [-3e6, 8e6, 4e6]),
            (
                "heliocentric",
                MU_SUN,
                [1.0e11, 0.0, 0.0],
                [-0.6e11, 1.4e11, 0.1e11],
            ),
        ];
        for (name, mu, r1, r2) in geometries {
            for prograde in [true, false] {
                for n in [1, 2, 5] {
                    let t_min = lambert_min_time_of_flight(r1, r2, mu, prograde, n).unwrap();
                    for factor in [1.0 + 1e-6, 1.05, 1.5, 3.0] {
                        let tof = factor * t_min;
                        let what =
                            format!("{name}, prograde = {prograde}, N = {n}, {factor}·t_min");
                        let sol = lambert_multi_rev(r1, r2, tof, mu, prograde, n)
                            .unwrap_or_else(|e| panic!("{what}: {e}"));
                        let a_short =
                            check_multi_rev(r1, r2, tof, mu, prograde, n, &sol.short_period, &what);
                        let a_long =
                            check_multi_rev(r1, r2, tof, mu, prograde, n, &sol.long_period, &what);
                        assert!(a_short <= a_long, "{what}: {a_short} > {a_long}");
                        assert!(
                            norm3(sub3(sol.short_period.v1, sol.long_period.v1)) > 1e-3,
                            "{what}: the two solutions coincide"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn lambert_min_tof_matches_brute_force_scan() {
        // t_min(N) against a brute-force scan of the time of flight over the
        // whole family of ellipses through r1 and r2 (parametrised by p,
        // timed with Kepler's equation — independent of the z machinery).
        let cases = [
            (MU_EARTH, planar(7e6, 0.0), planar(9e6, 100.0)),
            (MU_EARTH, planar(7e6, 0.0), planar(7.5e6, 300.0)),
            (MU_EARTH, [7e6, 1e6, -2e6], [-3e6, 8e6, 4e6]),
            (MU_EARTH, planar(7e6, 0.0), planar(7e6, 10.0)),
            (MU_SUN, [1.0e11, 0.0, 0.0], [-0.6e11, 1.4e11, 0.1e11]),
        ];
        for (mu, r1, r2) in cases {
            for prograde in [true, false] {
                let c = cross3(r1, r2);
                let h_sign = if (c[2] >= 0.0) == prograde { 1.0 } else { -1.0 };
                let dnu = transfer_angle(r1, r2, c.map(|x| x * h_sign));
                for n in [1, 2, 5] {
                    let t_min = lambert_min_time_of_flight(r1, r2, mu, prograde, n).unwrap();
                    let t_ref = brute_force_min_tof(r1, r2, dnu, mu, n);
                    assert!(
                        (t_min - t_ref).abs() < 1e-9 * t_ref,
                        "Δν = {dnu}, N = {n}: t_min = {t_min} s vs scan {t_ref} s"
                    );
                }
            }
        }
        // Circular-orbit sanity value: for r1 = r2 = 7000 km, Δν = 90° and
        // N = 1 the minimum lies below 1.25 circular periods (the circular
        // orbit itself takes exactly 1.25 periods and is one of the family).
        let p = crate::kepler::orbital_period(7e6, MU_EARTH).unwrap();
        let t_min =
            lambert_min_time_of_flight(planar(7e6, 0.0), planar(7e6, 90.0), MU_EARTH, true, 1)
                .unwrap();
        assert!(
            t_min < 1.25 * p && t_min > p,
            "t_min = {} periods",
            t_min / p
        );
    }

    #[test]
    fn lambert_multi_rev_circular_orbit() {
        // tof = (N + ¼) circular periods at 90°: one solution is exactly the
        // circular orbit.
        let r = 7e6;
        let p = crate::kepler::orbital_period(r, MU_EARTH).unwrap();
        let v_circ = (MU_EARTH / r).sqrt();
        let (r1, r2) = ([r, 0.0, 0.0], [0.0, r, 0.0]);
        for n in [1_u32, 2, 5] {
            let tof = (f64::from(n) + 0.25) * p;
            let sol = lambert_multi_rev(r1, r2, tof, MU_EARTH, true, n).unwrap();
            let circular = [&sol.short_period, &sol.long_period]
                .into_iter()
                .any(|s| norm3(sub3(s.v1, [0.0, v_circ, 0.0])) < 1e-6);
            assert!(circular, "N = {n}: {sol:?}");
        }
    }

    #[test]
    fn lambert_multi_rev_at_and_below_min_tof() {
        let (r1, r2) = (planar(7e6, 0.0), planar(9e6, 100.0));
        for n in [1, 2] {
            let t_min = lambert_min_time_of_flight(r1, r2, MU_EARTH, true, n).unwrap();
            // Below the minimum: InvalidParameter naming t_min.
            match lambert_multi_rev(r1, r2, 0.999 * t_min, MU_EARTH, true, n) {
                Err(FalakError::InvalidParameter(msg)) => {
                    assert!(msg.contains(&t_min.to_string()), "{msg}");
                }
                other => panic!("N = {n}: expected InvalidParameter, got {other:?}"),
            }
            // At the minimum (and within round-off): one merged solution.
            for tof in [t_min, t_min * (1.0 - 1e-13), t_min * (1.0 + 1e-13)] {
                let sol = lambert_multi_rev(r1, r2, tof, MU_EARTH, true, n).unwrap();
                assert_eq!(sol.short_period, sol.long_period);
                check_multi_rev(r1, r2, tof, MU_EARTH, true, n, &sol.short_period, "t_min");
            }
            // Just above: two distinct solutions on either side of z_min.
            let tof = t_min * (1.0 + 1e-9);
            let sol = lambert_multi_rev(r1, r2, tof, MU_EARTH, true, n).unwrap();
            assert_ne!(sol.short_period, sol.long_period);
            check_multi_rev(r1, r2, tof, MU_EARTH, true, n, &sol.short_period, "short");
            check_multi_rev(r1, r2, tof, MU_EARTH, true, n, &sol.long_period, "long");
        }
    }

    #[test]
    fn lambert_multi_rev_many_revolutions() {
        // The arrival error grows with the length of the transfer (the time
        // of flight is matched to 10⁻¹² relative): measured 2·10⁻⁵ m at
        // N = 50 (three days), 9·10⁻⁴ m at N = 1000 (two months).
        let (r1, r2) = (planar(7e6, 0.0), planar(8e6, 135.0));
        for (n, tol) in [(50, 1e-3), (1000, 1e-2)] {
            let t_min = lambert_min_time_of_flight(r1, r2, MU_EARTH, true, n).unwrap();
            let tof = 1.01 * t_min;
            let sol = lambert_multi_rev(r1, r2, tof, MU_EARTH, true, n).unwrap();
            for s in [&sol.short_period, &sol.long_period] {
                let miss = norm3(sub3(kepler_arrival(r1, s.v1, tof, MU_EARTH).position, r2));
                assert!(miss < tol, "N = {n}: miss {miss} m");
                let a = 1.0 / (2.0 / norm3(r1) - dot3(s.v1, s.v1) / MU_EARTH);
                let periods = tof / (TAU * (a * a * a / MU_EARTH).sqrt());
                let nf = f64::from(n);
                assert!(periods > nf && periods < nf + 1.0, "{periods} periods");
            }
        }
        // N = 10⁷: z = ΔE² can no longer resolve the eccentric anomaly; the
        // solver reports it instead of returning a solution kilometres off.
        let n = 10_000_000;
        let t_min = lambert_min_time_of_flight(r1, r2, MU_EARTH, true, n).unwrap();
        assert!(matches!(
            lambert_multi_rev(r1, r2, 1.01 * t_min, MU_EARTH, true, n),
            Err(FalakError::ConvergenceError { .. })
        ));
    }

    #[test]
    fn lambert_multi_rev_tof_curve_is_unimodal() {
        // The claim behind the solver: on each N-revolution interval F(z)
        // falls from +∞ to a single minimum and rises back to +∞. Sample
        // F on a fine grid of √z and count slope sign changes; check the
        // located minimum against the sampled one and F″ against finite
        // differences of F′.
        let geometries = [
            (7e6, 7e6, 0.5_f64.to_radians()),
            (7e6, 7e6, 90_f64.to_radians()),
            (7e6, 9e6, 100_f64.to_radians()),
            (7e6, 70e6, 30_f64.to_radians()),
            (7e6, 0.7e6, 170_f64.to_radians()),
        ];
        for (r1, r2, theta) in geometries {
            for short_way in [true, false] {
                for n in [1, 2, 3, 10] {
                    let geom = LambertGeometry::new(r1, r2, theta.sin(), theta.cos(), short_way)
                        .with_revolutions(n);
                    let base = TAU * f64::from(n);
                    let samples = 4000;
                    let z_at = |k: u32| {
                        let s = base + TAU * f64::from(k) / f64::from(samples);
                        s * s
                    };
                    let f: Vec<f64> = (1..samples)
                        .map(|k| lambert_scaled_tof(&geom, z_at(k)).0)
                        .collect();
                    let sign_changes = f
                        .windows(3)
                        .filter(|w| (w[1] - w[0]).signum() != (w[2] - w[1]).signum())
                        .count();
                    let what = format!("r2 = {r2}, θ = {theta}, short = {short_way}, N = {n}");
                    assert_eq!(sign_changes, 1, "{what}");
                    let k_min = (0..f.len()).min_by(|&i, &j| f[i].total_cmp(&f[j])).unwrap();
                    let k_min = u32::try_from(k_min).unwrap() + 1;
                    let min = lambert_min_z(&geom, n).unwrap();
                    assert!(
                        min.z > z_at(k_min - 1) && min.z < z_at(k_min + 1),
                        "{what}: z_min = {} outside sampled cell",
                        min.z
                    );
                    assert!(min.f <= f[usize::try_from(k_min).unwrap() - 1]);
                    // F″ vs central differences of F′ at a few points.
                    for k in [samples / 5, samples / 2, 4 * samples / 5] {
                        let z = z_at(k);
                        let h = 1e-6 * z;
                        let (_, _, d2) = lambert_scaled_tof_d2(&geom, z);
                        let fd = (lambert_scaled_tof(&geom, z + h).1
                            - lambert_scaled_tof(&geom, z - h).1)
                            / (2.0 * h);
                        assert!((d2 - fd).abs() < 1e-5 * d2.abs(), "{what}: F″ {d2} vs {fd}");
                    }
                }
            }
        }
    }

    #[test]
    fn lambert_multi_rev_invalid_inputs() {
        let (r1, r2) = (planar(7e6, 0.0), planar(9e6, 100.0));
        let tof = 1e5;
        let invalid =
            |res: Result<LambertMultiRev>| matches!(res, Err(FalakError::InvalidParameter(_)));
        // N = 0 points to `lambert`.
        match lambert_multi_rev(r1, r2, tof, MU_EARTH, true, 0) {
            Err(FalakError::InvalidParameter(msg)) => assert!(msg.contains("lambert"), "{msg}"),
            other => panic!("{other:?}"),
        }
        assert!(matches!(
            lambert_min_time_of_flight(r1, r2, MU_EARTH, true, 0),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(invalid(lambert_multi_rev(r1, r2, -1.0, MU_EARTH, true, 1)));
        assert!(invalid(lambert_multi_rev(r1, r2, tof, -1.0, true, 1)));
        assert!(invalid(lambert_multi_rev(
            [0.0; 3], r2, tof, MU_EARTH, true, 1
        )));
        // Collinear (0° and 180°) positions, as in `lambert`.
        for r2 in [[14e6, 0.0, 0.0], [-7e6, 0.0, 0.0]] {
            assert!(invalid(lambert_multi_rev(r1, r2, tof, MU_EARTH, true, 1)));
            assert!(matches!(
                lambert_min_time_of_flight(r1, r2, MU_EARTH, false, 2),
                Err(FalakError::InvalidParameter(_))
            ));
        }
        // Non-finite inputs.
        let cases = [
            lambert_multi_rev([f64::NAN, 0.0, 0.0], r2, tof, MU_EARTH, true, 1),
            lambert_multi_rev(r1, [0.0, f64::INFINITY, 0.0], tof, MU_EARTH, true, 1),
            lambert_multi_rev(r1, r2, f64::NAN, MU_EARTH, true, 1),
            lambert_multi_rev(r1, r2, tof, f64::INFINITY, true, 1),
        ];
        for (i, res) in cases.into_iter().enumerate() {
            assert!(
                matches!(res, Err(FalakError::NonFinite { .. })),
                "case {i}: {res:?}"
            );
        }
        assert!(matches!(
            lambert_min_time_of_flight(r1, r2, f64::NAN, true, 1),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(matches!(
            lambert_min_time_of_flight([f64::NAN; 3], r2, MU_EARTH, true, 1),
            Err(FalakError::NonFinite { .. })
        ));
    }

    #[test]
    fn lambert_multi_rev_serde_roundtrip() {
        let sol = lambert_multi_rev(planar(7e6, 0.0), planar(9e6, 100.0), 2e4, MU_EARTH, true, 1)
            .unwrap();
        let json = serde_json::to_string(&sol).unwrap();
        let back: LambertMultiRev = serde_json::from_str(&json).unwrap();
        assert_eq!(back, sol);
    }

    // ── Combined maneuver: per-burn fields and optimal split ─────────────

    /// Independent brute-force optimum of the plane-change split: vis-viva
    /// speeds, each burn by the law of cosines √(a² + b² − 2ab·cos α), a
    /// uniform scan of α₁ ∈ [0, Δi] and golden-section refinement.
    /// Returns (α₁, total Δv).
    fn brute_force_split(r1: f64, r2: f64, di: f64, mu: f64) -> (f64, f64) {
        let at = 0.5 * (r1 + r2);
        let (vc1, vc2) = ((mu / r1).sqrt(), (mu / r2).sqrt());
        let vt1 = (mu * (2.0 / r1 - 1.0 / at)).sqrt();
        let vt2 = (mu * (2.0 / r2 - 1.0 / at)).sqrt();
        let law = |a: f64, b: f64, x: f64| (a * a + b * b - 2.0 * a * b * x.cos()).max(0.0).sqrt();
        let cost = |x: f64| law(vc1, vt1, x) + law(vt2, vc2, di - x);
        let steps = 20_000;
        let at_k = |k: i32| di * f64::from(k) / f64::from(steps);
        let mut best = (f64::INFINITY, 0);
        for k in 0..=steps {
            let c = cost(at_k(k));
            if c < best.0 {
                best = (c, k);
            }
        }
        let (mut lo, mut hi) = (at_k((best.1 - 1).max(0)), at_k((best.1 + 1).min(steps)));
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..200 {
            let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if cost(a) < cost(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let x = 0.5 * (lo + hi);
        (x, cost(x).min(best.0))
    }

    #[test]
    fn combined_maneuver_per_burn_fields() {
        // Raise LEO → GEO, Δi = 28.5°: burn 1 coplanar (2427.769 m/s), burn 2
        // carries the plane change (1830.670 m/s); see the reference test.
        let di = 28.5_f64.to_radians();
        let up = combined_maneuver(R_LEO, R_GEO, di, MU_EARTH).unwrap();
        assert_eq!(up.delta_v, up.delta_v1 + up.delta_v2);
        assert!(
            (up.delta_v1 - 2427.769).abs() < 1e-3,
            "Δv1 = {}",
            up.delta_v1
        );
        assert!(
            (up.delta_v2 - 1830.670).abs() < 1e-3,
            "Δv2 = {}",
            up.delta_v2
        );
        assert_eq!(
            (up.inclination_change_1, up.inclination_change_2),
            (0.0, di)
        );
        // The coplanar burn equals Hohmann's first burn.
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        assert!((up.delta_v1 - h.delta_v1).abs() < 1e-9);

        // Lowering: the plane change moves to the first burn (at GEO).
        let down = combined_maneuver(R_GEO, R_LEO, di, MU_EARTH).unwrap();
        assert_eq!(down.delta_v, down.delta_v1 + down.delta_v2);
        assert!((down.delta_v1 - up.delta_v2).abs() < 1e-9);
        assert!((down.delta_v2 - up.delta_v1).abs() < 1e-9);
        assert_eq!(
            (down.inclination_change_1, down.inclination_change_2),
            (di, 0.0)
        );
    }

    #[test]
    fn combined_maneuver_optimal_leo_geo_reference() {
        // Reference (independent brute force, law-of-cosines form):
        // α₁ = 2.198007° at perigee, Δv1 = 2451.449 m/s, Δv2 = 1782.382 m/s,
        // total 4233.831 m/s vs 4258.439 m/s with all of Δi at apogee.
        let di = 28.5_f64.to_radians();
        let opt = combined_maneuver_optimal(R_LEO, R_GEO, di, MU_EARTH).unwrap();
        let (alpha_ref, total_ref) = brute_force_split(R_LEO, R_GEO, di, MU_EARTH);
        assert!(
            (opt.delta_v - total_ref).abs() < 1e-6,
            "{} vs {total_ref}",
            opt.delta_v
        );
        assert!((opt.inclination_change_1 - alpha_ref).abs() < 1e-6);
        assert!((opt.inclination_change_1.to_degrees() - 2.198_007).abs() < 1e-5);
        assert!(
            (opt.delta_v - 4233.831).abs() < 1e-3,
            "Δv = {}",
            opt.delta_v
        );
        assert!(
            (opt.delta_v1 - 2451.449).abs() < 1e-3,
            "Δv1 = {}",
            opt.delta_v1
        );
        assert!(
            (opt.delta_v2 - 1782.382).abs() < 1e-3,
            "Δv2 = {}",
            opt.delta_v2
        );
        assert!((opt.inclination_change_1 + opt.inclination_change_2 - di).abs() < 1e-15);
        assert_eq!(opt.delta_v, opt.delta_v1 + opt.delta_v2);

        // Same baseline as combined_maneuver, larger savings.
        let cm = combined_maneuver(R_LEO, R_GEO, di, MU_EARTH).unwrap();
        assert_eq!(opt.separate_delta_v, cm.separate_delta_v);
        assert!((opt.savings - (4686.522 - 4233.831)).abs() < 1e-2);
        assert!(opt.savings > cm.savings);
        assert_eq!((opt.v_initial, opt.v_final), (cm.v_initial, cm.v_final));

        // Lowering mirrors raising: the burns swap.
        let down = combined_maneuver_optimal(R_GEO, R_LEO, di, MU_EARTH).unwrap();
        assert!((down.delta_v - opt.delta_v).abs() < 1e-9);
        assert!((down.delta_v1 - opt.delta_v2).abs() < 1e-6);
        assert!((down.delta_v2 - opt.delta_v1).abs() < 1e-6);
        assert!((down.inclination_change_2 - opt.inclination_change_1).abs() < 1e-9);
    }

    #[test]
    fn combined_maneuver_optimal_matches_brute_force() {
        // Includes non-convex cases with two local minima (radii within a few
        // per cent of each other, or Δi beyond ~90°), where the scan matters.
        for ratio in [
            1.0 + 1e-6,
            1.001,
            1.01,
            1.05,
            1.5,
            2.0,
            6.32,
            20.0,
            0.99,
            0.5,
            0.1,
        ] {
            for deg in [0.5, 5.0, 28.5, 60.0, 90.0, 120.0, 150.0, 170.0, 180.0] {
                let (r1, r2, di) = (R_LEO, R_LEO * ratio, f64::to_radians(deg));
                let opt = combined_maneuver_optimal(r1, r2, di, MU_EARTH).unwrap();
                let (_, total_ref) = brute_force_split(r1, r2, di, MU_EARTH);
                // 1e-5 m/s: the law-of-cosines form of the reference cancels
                // at nearly equal speeds (≈ 1e-6 m/s error at ratio 1 + 10⁻⁶).
                assert!(
                    (opt.delta_v - total_ref).abs() < 1e-5,
                    "ratio {ratio}, Δi = {deg}°: {} vs brute force {total_ref}",
                    opt.delta_v
                );
                // Never worse than putting all of Δi at the larger radius.
                let cm = combined_maneuver(r1, r2, di, MU_EARTH).unwrap();
                assert!(opt.delta_v <= cm.delta_v);
                assert!(opt.savings >= cm.savings && opt.savings >= 0.0);
                assert!(opt.inclination_change_1 >= 0.0 && opt.inclination_change_2 >= 0.0);
            }
        }
    }

    #[test]
    fn combined_maneuver_optimal_limits() {
        // Δi = 0: exactly the Hohmann transfer.
        let opt = combined_maneuver_optimal(R_LEO, R_GEO, 0.0, MU_EARTH).unwrap();
        let h = hohmann(R_LEO, R_GEO, MU_EARTH).unwrap();
        assert!((opt.delta_v - h.total_delta_v).abs() < 1e-9);
        assert!((opt.delta_v1 - h.delta_v1).abs() < 1e-9);
        assert!((opt.delta_v2 - h.delta_v2).abs() < 1e-9);
        assert_eq!(
            (opt.inclination_change_1, opt.inclination_change_2),
            (0.0, 0.0)
        );
        assert!(opt.savings.abs() < 1e-9);

        // r1 = r2: pure plane change, done in one burn (splitting a rotation
        // at constant speed costs more: 2v·sin(α/2) is concave).
        let di = 28.5_f64.to_radians();
        let opt = combined_maneuver_optimal(7e6, 7e6, di, MU_EARTH).unwrap();
        let pc = plane_change((MU_EARTH / 7e6).sqrt(), di).unwrap();
        assert!((opt.delta_v - pc.delta_v).abs() < 1e-6);
        assert!(opt.inclination_change_1 == 0.0 || opt.inclination_change_2 == 0.0);
    }

    #[test]
    fn combined_split_convexity_bound() {
        // Doc claim: √(a² + b² − 2ab·cos α) is convex in α exactly where
        // cos α ≥ min(a, b)/max(a, b). Check the sign of a central second
        // difference on both sides of the inflection.
        for (a, b) in [(7730.0, 10_158.0), (1607.0, 3075.0), (5000.0, 5100.0)] {
            let inflection = (f64::min(a, b) / f64::max(a, b)).acos();
            let f = |x: f64| rotation_delta_v(a, b, x);
            let d2 = |x: f64| {
                let h = 1e-4;
                (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h)
            };
            assert!(d2(0.95 * inflection) > 0.0 && d2(1.05 * inflection) < 0.0);
            // Analytic second derivative agrees.
            let (_, _, dd) = rotation_delta_v_derivs(a, b, 0.5 * inflection);
            assert!((dd - d2(0.5 * inflection)).abs() < 1e-4 * dd.abs());
        }
    }

    #[test]
    fn combined_maneuver_optimal_invalid() {
        assert!(combined_maneuver_optimal(-1.0, R_GEO, 0.5, MU_EARTH).is_err());
        assert!(matches!(
            combined_maneuver_optimal(R_LEO, R_GEO, 4.0, MU_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            combined_maneuver_optimal(R_LEO, R_GEO, -0.1, MU_EARTH),
            Err(FalakError::InvalidParameter(_))
        ));
        assert!(matches!(
            combined_maneuver_optimal(R_LEO, R_GEO, 0.5, 0.0),
            Err(FalakError::InvalidParameter(_))
        ));
        for (r1, r2, di, mu) in [
            (f64::NAN, R_GEO, 0.5, MU_EARTH),
            (R_LEO, f64::INFINITY, 0.5, MU_EARTH),
            (R_LEO, R_GEO, f64::NAN, MU_EARTH),
            (R_LEO, R_GEO, 0.5, f64::NEG_INFINITY),
        ] {
            assert!(matches!(
                combined_maneuver_optimal(r1, r2, di, mu),
                Err(FalakError::NonFinite { .. })
            ));
        }
    }

    /// JSON written by 1.0.x (without the per-burn fields) still
    /// deserializes; the missing fields default to 0.
    #[test]
    fn combined_maneuver_deserializes_1_0_json() {
        let old = r#"{"delta_v":4258.4,"separate_delta_v":4686.5,"savings":428.1,"v_initial":7730.0,"v_final":3074.7}"#;
        let cm: CombinedManeuver = serde_json::from_str(old).unwrap();
        assert_eq!(cm.delta_v, 4258.4);
        assert_eq!((cm.delta_v1, cm.delta_v2), (0.0, 0.0));
        assert_eq!(
            (cm.inclination_change_1, cm.inclination_change_2),
            (0.0, 0.0)
        );
        // And a 1.1 value round-trips with its per-burn fields.
        let new =
            combined_maneuver(6_671e3, 42_164e3, 28.5_f64.to_radians(), 3.986_004_418e14).unwrap();
        let back: CombinedManeuver =
            serde_json::from_str(&serde_json::to_string(&new).unwrap()).unwrap();
        assert_eq!(new, back);
    }
}
