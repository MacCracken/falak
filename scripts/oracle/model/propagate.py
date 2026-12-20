"""propagate.rs: two-body propagation, Cowell's and Encke's methods, and the Brouwer–Lyddane mean elements."""
from typing import NamedTuple

import golden as G

from . import kepler as kep
from . import orbit
from .num import (finite, FRAC_PI_2, PI, TAU, abs_, asin, atan2, ceil, copysign, cos, div, floor, hypot, invalid, is_finite, math_error, max_, min_,
                  powi, rem_euclid, require_all_finite, require_finite, shown, sin, sin_cos, sqrt, to_degrees)

MAX_STEPS, STEP_SNAP = 9007199254740992.0, 1e-6
CRITICAL_BAND_FACTOR, MAX_GAMMA2P = 100.0, 1e-2


class MeanElements(NamedTuple):
    semi_major_axis: float
    eccentricity: float
    inclination: float
    raan: float
    argument_of_periapsis: float
    mean_anomaly: float


def wrap_two_pi(angle):
    r = rem_euclid(angle, TAU)
    return 0.0 if r >= TAU else r


def wrap_pi(angle):
    """To (−π, π]. An angle that is there already stays as it is: by way of 2π, as 1.1.0 goes, a small negative one loses its digits."""
    if -PI < angle <= PI:
        return angle
    r = wrap_two_pi(angle)
    return r - TAU if r > PI else r


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def add3(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def axpy3(a, s, b):
    return (a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2])


def validate_mu(mu, context):
    require_finite(mu, context)
    if mu <= 0.0:
        raise invalid(f"{context}: mu must be positive, got {shown(mu)}")


def plan_fixed_steps(total_time, dt, context):
    require_finite(dt, context)
    if dt <= 0.0:
        raise invalid(f"{context}: time step must be positive, got {shown(dt)}")
    require_finite(total_time, context)
    if total_time == 0.0:
        return (0, dt)
    ratio = abs_(total_time) / dt
    if ratio != ratio or ratio > MAX_STEPS:
        raise invalid(f"{context}: |total_time| / dt = {shown(ratio)} exceeds the supported 2^53 integration steps")
    return (int(max_(ceil(ratio - STEP_SNAP), 1.0)), copysign(dt, total_time))


def step_bounds(k, n_steps, h, total_time):
    return (float(k) * h, total_time if k + 1 == n_steps else float(k + 1) * h)


def finite_state(position, velocity, context):
    if all(map(is_finite, position + velocity)):
        return kep.StateVector(position, velocity)
    raise math_error(f"{context}: integration produced a non-finite state")


def validate_kepler(elements, mu, dt):
    require_all_finite(elements, "propagate::kepler: elements")
    require_finite(mu, "propagate::kepler: mu")
    require_finite(dt, "propagate::kepler: dt")
    if not 0.0 <= elements.eccentricity < 1.0:
        raise invalid(f"two-body propagation requires elliptical orbit (0 <= e < 1), got e={shown(elements.eccentricity)}")


def kepler(elements, mu, dt):
    validate_kepler(elements, mu, dt)
    n = kep.mean_motion(elements.semi_major_axis, mu)
    m0 = kep.true_to_mean_anomaly(elements.true_anomaly, elements.eccentricity)
    nu_new = wrap_two_pi(kep.mean_to_true_anomaly(m0 + n * dt, elements.eccentricity))      # the solver reduces M itself
    return orbit.new(elements.semi_major_axis, elements.eccentricity, elements.inclination, elements.raan,
                     elements.argument_of_periapsis, nu_new)


@finite("propagate::kepler_to_state")
def kepler_to_state(elements, mu, dt):
    """The state straight from the eccentric anomaly. Through ν, as 1.1.0 goes, an ulp of ν is a thousand of the velocity near
    the apoapsis of a long ellipse."""
    validate_kepler(elements, mu, dt)
    a, e, i, raan, argp, _ = elements
    ecc_anom = kep.kepler_signed(kep.true_to_mean_anomaly(elements.true_anomaly, e) + kep.mean_motion(a, mu) * dt, e)
    orbit.new(a, e, i, raan, argp, 0.0)                          # 1.1.0 makes the new elements, which refuses an inclination past π
    s = sin(0.5 * ecc_anom)
    half_r = e * s * s                                           # r = a(1 − e cos E) = a((1 − e) + 2e sin²(E/2))
    r = a * ((1.0 - e) + 2.0 * half_r)
    eta = sqrt((1.0 - e) * (1.0 + e))
    sin_e = sin(ecc_anom)
    rate = sqrt(mu * a) / r
    return kep.from_perifocal((a * ((1.0 - e) - 2.0 * s * s), a * eta * sin_e), (-rate * sin_e, rate * eta * cos(ecc_anom)), i, raan, argp)


def cowell(state, mu, total_time, dt, perturbation):
    validate_mu(mu, "propagate::cowell")
    require_all_finite(state.position, "propagate::cowell: state.position")
    require_all_finite(state.velocity, "propagate::cowell: state.velocity")
    n_steps, h = plan_fixed_steps(total_time, dt, "propagate::cowell")
    pos, vel = state.position, state.velocity
    for k in range(n_steps):
        t0, t1 = step_bounds(k, n_steps, h, total_time)
        pos, vel = rk4_step(pos, vel, mu, t0, t1 - t0, perturbation)
    return finite_state(pos, vel, "propagate::cowell")


def rk4_step(pos, vel, mu, t, dt, perturbation):
    def accel(p, v, time):
        r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
        r = sqrt(r2)
        r3 = r2 * r
        mu_r3 = mu / r3 if r3 > 1e-30 else 0.0
        a = (-mu_r3 * p[0], -mu_r3 * p[1], -mu_r3 * p[2])
        return add3(a, perturbation(p, v, time)) if perturbation is not None else a
    k1v = accel(pos, vel, t)
    k1x = vel
    p2 = axpy3(pos, 0.5 * dt, k1x)
    v2 = axpy3(vel, 0.5 * dt, k1v)
    k2v = accel(p2, v2, t + 0.5 * dt)
    k2x = v2
    p3 = axpy3(pos, 0.5 * dt, k2x)
    v3 = axpy3(vel, 0.5 * dt, k2v)
    k3v = accel(p3, v3, t + 0.5 * dt)
    k3x = v3
    p4 = axpy3(pos, dt, k3x)
    v4 = axpy3(vel, dt, k3v)
    k4v = accel(p4, v4, t + dt)
    k4x = v4
    dt6 = dt / 6.0
    return (tuple(pos[i] + dt6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]) for i in range(3)),
            tuple(vel[i] + dt6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]) for i in range(3)))


def two_body(state, mu, total_time, dt):
    return cowell(state, mu, total_time, dt, None)


def encke_deviation_accel(reference, dr, dv, mu, t, perturbation):
    rho = reference.position
    r = add3(rho, dr)
    v = add3(reference.velocity, dv)
    r_sq = dot3(r, r)
    q = dot3(dr, axpy3(dr, -2.0, r)) / r_sq
    fq = q * (3.0 + 3.0 * q + q * q) / (1.0 + powi(sqrt(1.0 + q), 3))
    rho_sq = dot3(rho, rho)
    mu_rho3 = mu / (rho_sq * sqrt(rho_sq))
    ap = perturbation(r, v, t)
    return tuple(ap[k] - mu_rho3 * (dr[k] + fq * r[k]) for k in range(3))


def encke(elements, mu, total_time, dt, perturbation):
    validate_mu(mu, "propagate::encke")
    n_steps, h = plan_fixed_steps(total_time, dt, "propagate::encke")
    require_all_finite(elements, "propagate::encke: elements")
    if not 0.0 <= elements.eccentricity < 1.0:
        raise invalid("Encke's method requires elliptical reference orbit")
    dr = dv = (0.0, 0.0, 0.0)
    ref_start = kepler_to_state(elements, mu, 0.0)
    for k in range(n_steps):
        t0, t1 = step_bounds(k, n_steps, h, total_time)
        t_mid = t0 + 0.5 * (t1 - t0)
        ref_mid = kepler_to_state(elements, mu, t_mid)
        ref_end = kepler_to_state(elements, mu, t1)
        dr, dv = encke_rk4_step((ref_start, ref_mid, ref_end), (t0, t_mid, t1), dr, dv, mu, perturbation)
        ref_start = ref_end
    return finite_state(add3(ref_start.position, dr), add3(ref_start.velocity, dv), "propagate::encke")


def encke_rk4_step(refs, times, dr, dv, mu, perturbation):
    ref_start, ref_mid, ref_end = refs
    t0, t_mid, t1 = times
    step = t1 - t0
    half = 0.5 * step
    k1x = dv
    k1v = encke_deviation_accel(ref_start, dr, dv, mu, t0, perturbation)
    dr2, dv2 = axpy3(dr, half, k1x), axpy3(dv, half, k1v)
    k2x = dv2
    k2v = encke_deviation_accel(ref_mid, dr2, dv2, mu, t_mid, perturbation)
    dr3, dv3 = axpy3(dr, half, k2x), axpy3(dv, half, k2v)
    k3x = dv3
    k3v = encke_deviation_accel(ref_mid, dr3, dv3, mu, t_mid, perturbation)
    dr4, dv4 = axpy3(dr, step, k3x), axpy3(dv, step, k3v)
    k4x = dv4
    k4v = encke_deviation_accel(ref_end, dr4, dv4, mu, t1, perturbation)
    dt6 = step / 6.0
    return (tuple(dr[i] + dt6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]) for i in range(3)),
            tuple(dv[i] + dt6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]) for i in range(3)))


class KeplerArc:
    def __init__(self, state, epoch, mu, context):
        r0, v0 = state.position, state.velocity
        r0_mag = sqrt(dot3(r0, r0))
        alpha = div(2.0, r0_mag) - dot3(v0, v0) / mu
        a = div(1.0, alpha)
        sqrt_mu_a = sqrt(mu * a)
        ecos0 = 1.0 - r0_mag * alpha
        esin0 = div(dot3(r0, v0), sqrt_mu_a)
        e = hypot(ecos0, esin0)
        h = (r0[1] * v0[2] - r0[2] * v0[1], r0[2] * v0[0] - r0[0] * v0[2], r0[0] * v0[1] - r0[1] * v0[0])
        rectilinear = sqrt(dot3(h, h)) <= 1e-14 * r0_mag * sqrt(dot3(v0, v0))
        if not (alpha > 0.0 and is_finite(a) and is_finite(sqrt_mu_a) and e < 1.0) or rectilinear:
            raise math_error(f"{context}: the re-osculated two-body orbit is not elliptical (1/a = {shown(alpha)} 1/m, e = {shown(e)}); "
                             "Encke's method needs an elliptic reference, use cowell instead")
        ecc0 = atan2(esin0, ecos0)
        self.r0, self.v0, self.epoch, self.r0_mag, self.a, self.sqrt_mu_a = r0, v0, epoch, r0_mag, a, sqrt_mu_a
        self.n, self.e, self.ecos0, self.esin0, self.ecc0 = sqrt_mu_a / (a * a), e, ecos0, esin0, ecc0
        self.m0 = kep.eccentric_to_mean_anomaly(ecc0, e)

    def state_at(self, t):
        dm = self.n * (t - self.epoch)
        d_ecc = wrap_pi(kep.kepler_signed(self.m0 + dm, self.e) - self.ecc0)
        # ΔE so far is good to the last digit of E, which a short step does not forgive. One Newton step on Kepler's equation
        # for the difference, (r₀/a)ΔE + e cos E₀(ΔE − sin ΔE) + e sin E₀(1 − cos ΔE) = ΔM, makes it good to its own.
        sh = sin(0.5 * d_ecc)
        f = (self.r0_mag / self.a * d_ecc + self.ecos0 * kep.x_minus_sin(d_ecc) + self.esin0 * (2.0 * sh * sh)) - dm
        f -= TAU * floor(f / TAU + 0.5)
        d_ecc -= f / (self.r0_mag / self.a + self.ecos0 * (2.0 * sh * sh) + self.esin0 * sin(d_ecc))
        s = sin(d_ecc)
        sh = sin(0.5 * d_ecc)
        one_minus_c = 2.0 * sh * sh
        a = self.a
        r = self.r0_mag + a * (self.ecos0 * one_minus_c + self.esin0 * s)
        f = 1.0 - a / self.r0_mag * one_minus_c
        g = (self.r0_mag / a * s + self.esin0 * one_minus_c) / self.n
        f_dot = -self.sqrt_mu_a * s / (r * self.r0_mag)
        g_dot = 1.0 - a / r * one_minus_c
        return kep.StateVector(tuple(f * self.r0[k] + g * self.v0[k] for k in range(3)),
                               tuple(f_dot * self.r0[k] + g_dot * self.v0[k] for k in range(3)))


def encke_rectified(elements, mu, total_time, dt, perturbation, max_deviation):
    """(the state, how often the reference was re-osculated)."""
    ctx = "propagate::encke_rectified"
    validate_mu(mu, ctx)
    n_steps, h = plan_fixed_steps(total_time, dt, ctx)
    require_all_finite(elements, "propagate::encke_rectified: elements")
    require_finite(max_deviation, "propagate::encke_rectified: max_deviation")
    if max_deviation <= 0.0:
        raise invalid(f"{ctx}: max_deviation must be positive, got {shown(max_deviation)}")
    if not 0.0 <= elements.eccentricity < 1.0:
        raise invalid("Encke's method requires elliptical reference orbit")
    dr = dv = (0.0, 0.0, 0.0)
    arc = None

    def reference_at(t):
        return kepler_to_state(elements, mu, t) if arc is None else arc.state_at(t)
    ref_start = reference_at(0.0)
    rectifications = 0
    for k in range(n_steps):
        t0, t1 = step_bounds(k, n_steps, h, total_time)
        t_mid = t0 + 0.5 * (t1 - t0)
        ref_mid = reference_at(t_mid)
        ref_end = reference_at(t1)
        dr, dv = encke_rk4_step((ref_start, ref_mid, ref_end), (t0, t_mid, t1), dr, dv, mu, perturbation)
        ref_start = ref_end
        if k + 1 < n_steps and sqrt(dot3(dr, dr)) > max_deviation * sqrt(dot3(ref_start.position, ref_start.position)):
            actual = finite_state(add3(ref_start.position, dr), add3(ref_start.velocity, dv), ctx)
            arc = KeplerArc(actual, t1, mu, ctx)
            ref_start = actual
            dr = dv = (0.0, 0.0, 0.0)
            rectifications += 1
    return finite_state(add3(ref_start.position, dr), add3(ref_start.velocity, dv), ctx), rectifications


# ── mean elements ───────────────────────────────────────────────────────────────────────────────────────────────────

def validate_mean_fields(fields, context):
    require_all_finite(fields, context)
    a, e, i, *_ = fields
    if a <= 0.0:
        raise invalid(f"{context}: semi-major axis must be positive, got {shown(a)}")
    if not 0.0 <= e < 1.0:
        raise invalid(f"{context}: eccentricity must be in [0, 1), got {shown(e)}")
    if not 0.0 <= i <= PI:
        raise invalid(f"{context}: inclination must be in [0, pi], got {shown(i)}")


def mean_elements_new(*fields):
    validate_mean_fields(fields, "MeanElements::new")
    return MeanElements(*fields)


def anomalies_from_true(true_anomaly, e):
    f = wrap_pi(true_anomaly)
    sf_half, cf_half = sin_cos(0.5 * f)
    ecc_anom = 2.0 * atan2(sqrt(1.0 - e) * sf_half, sqrt(1.0 + e) * cf_half)
    m = ecc_anom - e * sin(ecc_anom)
    return (f, m)


def anomalies_from_mean(mean_anomaly, e):
    m = wrap_pi(mean_anomaly)
    ecc_anom = kep.kepler_signed(m, e)
    se_half, ce_half = sin_cos(0.5 * ecc_anom)
    f = 2.0 * atan2(sqrt(1.0 + e) * se_half, sqrt(1.0 - e) * ce_half)
    return (f, m)


def brouwer_lyddane_short_period(a, e, i, raan, argp, true_anomaly, j2, r_body, sign):
    f, m = anomalies_from_true(true_anomaly, e)
    return brouwer_lyddane_map(a, e, i, raan, argp, f, m, j2, r_body, sign, False)


def brouwer_lyddane_map(a, e, i, raan, argp, f, m, j2, r_body, sign, long_period):
    raan, argp = wrap_pi(raan), wrap_pi(argp)                  # the sum for ω would round at the size of the angles given
    retrograde = i > FRAC_PI_2
    if retrograde:
        i, raan = PI - i, -raan
    eta2 = 1.0 - e * e
    eta = sqrt(eta2)
    eta3 = eta2 * eta
    eta6 = eta3 * eta3
    gamma2 = sign * 0.5 * j2 * (r_body / a) * (r_body / a)
    gamma2p = gamma2 / (eta2 * eta2)
    sf, cf = sin_cos(f)
    a_r = (1.0 + e * cf) / eta2
    a_r3 = a_r * a_r * a_r
    are2 = a_r * a_r * eta2
    sin_i, cos_i = sin_cos(i)
    c2 = cos_i * cos_i
    s2 = sin_i * sin_i
    two_w = 2.0 * argp
    s_w1, c_w1 = sin_cos(two_w + f)
    s_w2, c_w2 = sin_cos(two_w + 2.0 * f)
    s_w3, c_w3 = sin_cos(two_w + 3.0 * f)
    a_new = a + a * gamma2 * ((3.0 * c2 - 1.0) * (a_r3 - 1.0 / eta3) + 3.0 * s2 * a_r3 * c_w2)
    cubic = 3.0 * cf + 3.0 * e * cf * cf + e * e * cf * cf * cf
    de = 0.5 * eta2 * (gamma2 / eta6 * ((3.0 * c2 - 1.0) * (e * eta + e / (1.0 + eta) + cubic) + 3.0 * s2 * (e + cubic) * c_w2)
                       - gamma2p * s2 * (3.0 * c_w1 + c_w3))
    di = 0.5 * gamma2p * cos_i * sin_i * (3.0 * c_w2 + 3.0 * e * c_w1 + e * c_w3)
    centre = f - m + e * sf
    trig = 3.0 * s_w2 + 3.0 * e * s_w1 + e * s_w3
    draan = -0.5 * gamma2p * cos_i * (6.0 * centre - trig)
    e_dm = -0.25 * gamma2p * eta3 * (2.0 * (3.0 * c2 - 1.0) * (are2 + a_r + 1.0) * sf
                                     + 3.0 * s2 * ((-are2 - a_r + 1.0) * s_w1 + (are2 + a_r + 1.0 / 3.0) * s_w3))
    lam = (m + argp + raan + 0.25 * gamma2p * (-6.0 * (1.0 - 5.0 * c2) * centre + (3.0 - 5.0 * c2) * trig) + draan
           - e / (eta * (1.0 + eta)) * e_dm)
    if long_period and gamma2 != 0.0:
        crit = 1.0 - 5.0 * c2
        ratio = (1.0 - 15.0 * c2) / crit
        k_lp = s2 * ratio
        s_2w, c_2w = sin_cos(two_w)
        g8 = 0.125 * gamma2p
        e2 = e * e
        de += g8 * e * eta2 * k_lp * c_2w
        di -= g8 * e2 * sin_i * cos_i * ratio * c_2w
        e_dm += g8 * e * eta3 * k_lp * s_2w
        draan_lp = -g8 * e2 * cos_i * (11.0 + 80.0 * c2 / crit + 200.0 * c2 * c2 / (crit * crit)) * s_2w
        draan += draan_lp
        dl = g8 * eta3 * k_lp * s_2w
        dg = -0.5 * g8 * (2.0 + e2 - 11.0 * (2.0 + 3.0 * e2) * c2 - 40.0 * (2.0 + 5.0 * e2) * c2 * c2 / crit
                          - 400.0 * e2 * c2 * c2 * c2 / (crit * crit)) * s_2w
        lam += dl + dg + draan_lp
    sm, cm = sin_cos(m)
    e_plus = e + de
    d1 = e_plus * sm + e_dm * cm
    d2 = e_plus * cm - e_dm * sm
    m_new = atan2(d1, d2)
    e_new = hypot(d1, d2)
    sh, ch = sin_cos(0.5 * i)
    so, co = sin_cos(raan)
    s_half = sh + 0.5 * ch * di
    d3 = s_half * so + sh * draan * co
    d4 = s_half * co - sh * draan * so
    raan_new = atan2(d3, d4)
    i_new = 2.0 * asin(min_(hypot(d3, d4), 1.0))
    argp_new = lam - m_new - raan_new
    i_out, raan_out = (PI - i_new, -raan_new) if retrograde else (i_new, raan_new)
    return (a_new, e_new, i_out, wrap_two_pi(raan_out), wrap_two_pi(argp_new), m_new)            # M in [−π, π]: the callers wrap it


def osculating_to_mean(osc, mu, j2, r_body):
    ctx = "propagate::osculating_to_mean"
    require_all_finite(osc, ctx)
    require_all_finite((mu, j2, r_body), ctx)
    if not 0.0 <= osc.eccentricity < 1.0:
        raise invalid("osculating-to-mean conversion requires elliptical orbit")
    if mu <= 0.0 or r_body <= 0.0 or osc.semi_major_axis <= 0.0:
        raise invalid("mu, r_body and the semi-major axis must be positive")
    if not 0.0 <= osc.inclination <= PI:
        raise invalid(f"inclination must be in [0, pi], got {shown(osc.inclination)}")
    out = brouwer_lyddane_short_period(*osc, j2, r_body, -1.0)
    a, e = out[:2]
    if not (is_finite(a) and a > 0.0 and is_finite(e) and e < 1.0) or not all(map(is_finite, out[2:])):
        raise math_error(f"{ctx}: first-order J2 theory not applicable (mean a={shown(a)}, e={shown(e)}); J2 correction is too large "
                         "for this orbit")
    return MeanElements(*out[:5], wrap_two_pi(out[5]))


@finite("propagate::propagate_mean_elements")
def propagate_mean_elements(mean, mu, j2, r_body, dt):
    ctx = "propagate::propagate_mean_elements"
    validate_mean_fields(mean, ctx)
    require_all_finite((mu, j2, r_body, dt), ctx)
    if mu <= 0.0 or r_body <= 0.0:
        raise invalid(f"{ctx}: mu and r_body must be positive")
    a, e, i = mean[:3]
    n = sqrt(div(mu, a * a * a))
    eta2 = 1.0 - e * e
    eta = sqrt(eta2)
    p = a * eta2
    ratio = r_body / p
    k = 1.5 * n * j2 * ratio * ratio
    sin_i, cos_i = sin_cos(i)
    sin2_i = sin_i * sin_i
    d_raan = -k * cos_i
    d_omega = k * (2.0 - 2.5 * sin2_i)
    d_m = n + k * eta * (1.0 - 1.5 * sin2_i)
    return MeanElements(a, e, i, wrap_two_pi(mean.raan + d_raan * dt), wrap_two_pi(mean.argument_of_periapsis + d_omega * dt),
                        wrap_two_pi(mean.mean_anomaly + d_m * dt))


def check_critical_inclination(a, e, i, j2, r_body, context):
    eta2 = 1.0 - e * e
    ratio = r_body / a
    gamma2p = 0.5 * abs_(j2) * ratio * ratio / (eta2 * eta2)
    if gamma2p > MAX_GAMMA2P:
        raise math_error(f"{context}: first-order J2 theory not applicable (γ₂' = (J2/2)(R/p)² = {G.rust_lower_exp(gamma2p, 3)} > "
                         f"{shown(MAX_GAMMA2P)}); J2 correction is too large for this orbit")
    cos_i = cos(i)
    crit = 1.0 - 5.0 * cos_i * cos_i
    if crit * crit < CRITICAL_BAND_FACTOR * gamma2p:
        half_width = sqrt(CRITICAL_BAND_FACTOR * gamma2p)
        raise invalid(f"{context}: inclination {G.rust_fixed(to_degrees(i), 4)}° is inside the critical-inclination band |1 − 5cos²i| < "
                      f"{G.rust_fixed(half_width, 4)} (|1 − 5cos²i| = {G.rust_fixed(abs_(crit), 4)}), where the Brouwer long-period J2 "
                      "terms are singular; use osculating_to_mean (short-period terms only) instead")


def validate_brouwer_constants(mu, j2, r_body, context):
    require_all_finite((mu, j2, r_body), context)
    if mu <= 0.0 or r_body <= 0.0:
        raise invalid(f"{context}: mu and r_body must be positive (mu={shown(mu)}, r_body={shown(r_body)})")


def check_brouwer_output(out, context):
    a, e = out[:2]
    if not (is_finite(a) and a > 0.0 and is_finite(e) and e < 1.0) or not all(map(is_finite, out)):
        raise math_error(f"{context}: first-order J2 theory not applicable (a={shown(a)}, e={shown(e)}); J2 correction is too large "
                         "for this orbit")


def osculating_to_mean_brouwer(osc, mu, j2, r_body):
    ctx = "propagate::osculating_to_mean_brouwer"
    require_all_finite(osc, ctx)
    validate_brouwer_constants(mu, j2, r_body, ctx)
    a, e, i = osc[:3]
    if not 0.0 <= e < 1.0:
        raise invalid(f"{ctx}: eccentricity must be in [0, 1), got {shown(e)}")
    if a <= 0.0:
        raise invalid(f"{ctx}: semi-major axis must be positive, got {shown(a)}")
    if not 0.0 <= i <= PI:
        raise invalid(f"{ctx}: inclination must be in [0, pi], got {shown(i)}")
    check_critical_inclination(a, e, i, j2, r_body, ctx)
    f, m = anomalies_from_true(osc.true_anomaly, e)
    out = brouwer_lyddane_map(a, e, i, osc.raan, osc.argument_of_periapsis, f, m, j2, r_body, -1.0, True)
    check_brouwer_output(out, ctx)
    return MeanElements(*out[:5], wrap_two_pi(out[5]))


def mean_to_osculating(mean, mu, j2, r_body):
    ctx = "propagate::mean_to_osculating"
    validate_mean_fields(mean, ctx)
    validate_brouwer_constants(mu, j2, r_body, ctx)
    a, e, i = mean[:3]
    check_critical_inclination(a, e, i, j2, r_body, ctx)
    f, m = anomalies_from_mean(mean.mean_anomaly, e)
    out = brouwer_lyddane_map(a, e, i, mean.raan, mean.argument_of_periapsis, f, m, j2, r_body, 1.0, True)
    check_brouwer_output(out, ctx)
    a, e, i, raan, argp, m = out
    nu = wrap_two_pi(kep.mean_to_true_anomaly(m, e))
    return orbit.new(a, e, i, raan, argp, nu)
