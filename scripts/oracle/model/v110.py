"""1.1.0's own formulas, for the functions whose form the truth gate changed (ADR 007, the accuracy rows; ADR 008).

Nothing of the port calls these. truth_check.py --old measures them, for the register's figures, and model_check.py compares
them with the spec's text, where the port's own form no longer can be. Each section is one module of 1.1.0.
"""
from . import kepler as kep
from . import orbit
from .ephemeris import EclipseInfo
from .frame import Geodetic, WGS84_A, WGS84_E2, WGS84_F, mean_obliquity, nutation
from .kepler import MAX_ITERATIONS, PARABOLIC_TOLERANCE, StateVector, eccentric_to_true_anomaly, mean_motion, true_to_eccentric_anomaly, sinh_minus_x, x_minus_sin
from .maneuver import G0, LowThrustTransfer, require_non_negative, require_positive
from .num import (EPSILON, FRAC_PI_2, INFINITY, MIN_POSITIVE, NAN, PI, TAU, abs_, acos, asin, atan2, cbrt, clamp, convergence, cos, div, exp, hypot, invalid,
                  is_finite, ln, math_error, max_, min_, powi, rem_euclid, require_all_finite, require_finite, require_finite_vec3,
                  shown, sin, sinh, sin_cos, sqrt)
from .perturbation import ZERO
from .propagate import dot3, wrap_two_pi
from .transfer import (LAMBERT_MAX_EXPANSIONS, LAMBERT_MAX_ITER, LAMBERT_MIN_Z_TOL, LAMBERT_MULTI_REV_TOL_LOOSE, LAMBERT_TOL,
                       LAMBERT_TOL_LOOSE, LAMBERT_Z_MAX, SPLIT_GRID_CELLS, SPLIT_MAX_ITER, BiEllipticTransfer, CombinedManeuver,
                       HohmannTransfer, LambertMultiRev, LambertSolution, lambert_geometry, lower_exp, stumpff_terms,
                       validate_inclination_change, validate_positive, validate_revolutions)


# ── kepler.rs ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def solve_kepler_elliptic(mean_anomaly, eccentricity):
    require_finite(mean_anomaly, "solve_kepler_elliptic: mean_anomaly")
    if not 0.0 <= eccentricity < 1.0:
        raise invalid(f"eccentricity must be in [0, 1) for elliptical, got {shown(eccentricity)}")
    e = eccentricity
    m_full = rem_euclid(mean_anomaly, TAU)
    m, reflect = (TAU - m_full, True) if m_full > PI else (m_full, False)

    def unfold(ecc_anom):
        return TAU - ecc_anom if reflect else ecc_anom
    if m == 0.0:
        return 0.0
    lo = m
    hi = min_(m + e, PI)
    ecc_anom = min_(m + 0.85 * e, hi)
    one_minus_e = 1.0 - e
    rel_tol = 8.0 * EPSILON
    for _ in range(MAX_ITERATIONS):
        if hi - lo <= rel_tol * hi:
            return unfold(0.5 * (lo + hi))
        linear = one_minus_e * ecc_anom
        cubic = e * x_minus_sin(ecc_anom)
        f = linear + cubic - m
        if abs_(f) <= 4.0 * EPSILON * (linear + cubic + m):
            return unfold(ecc_anom)
        if f > 0.0:
            hi = ecc_anom
        else:
            lo = ecc_anom
        half_sin = sin(0.5 * ecc_anom)
        newton = ecc_anom - div(f, one_minus_e + 2.0 * e * half_sin * half_sin)
        nxt = newton if lo <= newton <= hi else 0.5 * (lo + hi)
        step = abs_(nxt - ecc_anom)
        ecc_anom = nxt
        if step <= rel_tol * ecc_anom:
            return unfold(ecc_anom)
    raise convergence(f"Kepler elliptic did not converge for M={shown(mean_anomaly)}, e={shown(eccentricity)}", MAX_ITERATIONS)


def mean_to_true_anomaly(mean_anomaly, eccentricity):
    e_anom = solve_kepler_elliptic(mean_anomaly, eccentricity)
    return eccentric_to_true_anomaly(e_anom, eccentricity)


def solve_kepler_hyperbolic(mean_anomaly, eccentricity):
    require_finite(mean_anomaly, "solve_kepler_hyperbolic: mean_anomaly")
    require_finite(eccentricity, "solve_kepler_hyperbolic: eccentricity")
    if eccentricity <= 1.0:
        raise invalid(f"eccentricity must be > 1 for hyperbolic, got {shown(eccentricity)}")
    e = eccentricity
    m = abs_(mean_anomaly)
    sign = -1.0 if mean_anomaly < 0.0 else 1.0
    h = ln(2.0 * m / e + 1.8)
    e_minus_one = e - 1.0
    for i in range(MAX_ITERATIONS):
        linear = e_minus_one * h
        cubic = e * sinh_minus_x(h)
        f = linear + cubic - m
        if abs_(f) <= 4.0 * EPSILON * (abs_(linear) + abs_(cubic) + m):
            return sign * h
        half_sinh = sinh(0.5 * h)
        f_prime = e_minus_one + 2.0 * e * half_sinh * half_sinh
        if abs_(f_prime) < 1e-300:
            raise convergence("Kepler hyperbolic: near-zero derivative", i)
        step = f / f_prime
        h -= step
        if abs_(step) <= 4.0 * EPSILON * max_(abs_(h), 1.0):
            return sign * h
    raise convergence(f"Kepler hyperbolic did not converge for M={shown(mean_anomaly)}, e={shown(eccentricity)}", MAX_ITERATIONS)


def eccentric_to_mean_anomaly(eccentric_anomaly, eccentricity):
    return eccentric_anomaly - eccentricity * sin(eccentric_anomaly)


def true_to_mean_anomaly(true_anomaly, eccentricity):
    e_anom = true_to_eccentric_anomaly(true_anomaly, eccentricity)
    return eccentric_to_mean_anomaly(e_anom, eccentricity)


def radius_at_true_anomaly(semi_major_axis, eccentricity, true_anomaly):
    p = semi_latus_rectum_from(semi_major_axis, eccentricity)
    return div(p, 1.0 + eccentricity * cos(true_anomaly))


def semi_latus_rectum_from(semi_major_axis, eccentricity):
    if eccentricity == 1.0:
        return semi_major_axis
    return semi_major_axis * (1.0 - eccentricity * eccentricity)


def elements_to_state(elements, mu):
    require_positive(mu, "gravitational parameter")
    a, e, i, omega_big, omega, nu = elements
    require_all_finite((a, e, i, omega_big, omega, nu), "elements_to_state")
    p = semi_latus_rectum_from(a, e)
    if p <= 0.0:
        raise invalid(f"semi-latus rectum must be positive, got {shown(p)} (a={shown(a)}, e={shown(e)})")
    denom = 1.0 + e * cos(nu)
    if denom <= 0.0:
        raise invalid(f"true anomaly {shown(nu)} is beyond the asymptotes for e={shown(e)}")
    r = p / denom
    r_pf = (r * cos(nu), r * sin(nu))
    sqrt_mu_p = sqrt(mu / p)
    v_pf = (-sqrt_mu_p * sin(nu), sqrt_mu_p * (e + cos(nu)))
    cos_o, sin_o = cos(omega_big), sin(omega_big)
    cos_w, sin_w = cos(omega), sin(omega)
    cos_i, sin_i = cos(i), sin(i)
    r11 = cos_o * cos_w - sin_o * sin_w * cos_i
    r12 = -(cos_o * sin_w + sin_o * cos_w * cos_i)
    r21 = sin_o * cos_w + cos_o * sin_w * cos_i
    r22 = -(sin_o * sin_w - cos_o * cos_w * cos_i)
    r31 = sin_w * sin_i
    r32 = cos_w * sin_i
    return StateVector((r11 * r_pf[0] + r12 * r_pf[1], r21 * r_pf[0] + r22 * r_pf[1], r31 * r_pf[0] + r32 * r_pf[1]),
                       (r11 * v_pf[0] + r12 * v_pf[1], r21 * v_pf[0] + r22 * v_pf[1], r31 * v_pf[0] + r32 * v_pf[1]))


def state_to_elements(state, mu):
    require_positive(mu, "gravitational parameter")
    require_finite_vec3(state.position, "state_to_elements: position")
    require_finite_vec3(state.velocity, "state_to_elements: velocity")
    r, v = state.position, state.velocity
    r_mag = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
    if r_mag < 1e-30:
        raise invalid("position vector has zero magnitude")
    v_mag = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    h = (r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0])
    h_mag = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2])
    if h_mag <= 1e-14 * r_mag * v_mag:
        raise invalid("angular momentum is zero (rectilinear motion): orbital elements are undefined")
    n = (-h[1], h[0], 0.0)
    n_mag = sqrt(n[0] * n[0] + n[1] * n[1])
    equatorial = n_mag <= 1e-12 * h_mag
    retrograde = h[2] < 0.0
    v_cross_h = (v[1] * h[2] - v[2] * h[1], v[2] * h[0] - v[0] * h[2], v[0] * h[1] - v[1] * h[0])
    e_vec = (v_cross_h[0] / mu - r[0] / r_mag, v_cross_h[1] / mu - r[1] / r_mag, v_cross_h[2] / mu - r[2] / r_mag)
    ecc = sqrt(e_vec[0] * e_vec[0] + e_vec[1] * e_vec[1] + e_vec[2] * e_vec[2])
    circular = ecc <= 1e-10
    p = h_mag * h_mag / mu
    if abs_(ecc - 1.0) < PARABOLIC_TOLERANCE:
        eccentricity, semi_major_axis = 1.0, p
    else:
        energy = 0.5 * v_mag * v_mag - mu / r_mag
        a = div(-mu, 2.0 * energy)
        consistent = is_finite(a) and (ecc < 1.0) == (a > 0.0)
        eccentricity, semi_major_axis = ecc, a if consistent else div(p, 1.0 - ecc * ecc)
    inclination = acos(clamp(h[2] / h_mag, -1.0, 1.0))

    def angle(cos_val, positive):
        val = acos(clamp(cos_val, -1.0, 1.0))
        return val if positive else TAU - val
    raan = 0.0 if equatorial else angle(n[0] / n_mag, n[1] >= 0.0)
    if circular:
        argument_of_periapsis = 0.0
    elif equatorial:
        lon_peri = rem_euclid(atan2(e_vec[1], e_vec[0]), TAU)
        argument_of_periapsis = rem_euclid(TAU - lon_peri, TAU) if retrograde else lon_peri
    else:
        dot_n_e = n[0] * e_vec[0] + n[1] * e_vec[1] + n[2] * e_vec[2]
        argument_of_periapsis = angle(dot_n_e / (n_mag * ecc), e_vec[2] >= 0.0)
    if not circular:
        dot_e_r = e_vec[0] * r[0] + e_vec[1] * r[1] + e_vec[2] * r[2]
        r_dot_v = r[0] * v[0] + r[1] * v[1] + r[2] * v[2]
        true_anomaly = angle(dot_e_r / (ecc * r_mag), r_dot_v >= 0.0)
    elif not equatorial:
        dot_n_r = n[0] * r[0] + n[1] * r[1] + n[2] * r[2]
        true_anomaly = angle(dot_n_r / (n_mag * r_mag), r[2] >= 0.0)
    else:
        lon = rem_euclid(atan2(r[1], r[0]), TAU)
        true_anomaly = rem_euclid(TAU - lon, TAU) if retrograde else lon
    try:
        return orbit.new(semi_major_axis, eccentricity, inclination, raan, argument_of_periapsis, true_anomaly)
    except Exception as err:
        raise invalid(f"state vector produced invalid elements (a={shown(semi_major_axis)}, e={shown(eccentricity)}): {err}") from err


# ── propagate.rs ───────────────────────────────────────────────────────────────────────────────────────────────────────

def propagate_kepler(elements, mu, dt):
    require_all_finite(elements, "propagate::kepler: elements")
    require_finite(mu, "propagate::kepler: mu")
    require_finite(dt, "propagate::kepler: dt")
    if not 0.0 <= elements.eccentricity < 1.0:
        raise invalid(f"two-body propagation requires elliptical orbit (0 <= e < 1), got e={shown(elements.eccentricity)}")
    n = mean_motion(elements.semi_major_axis, mu)
    m0 = true_to_mean_anomaly(elements.true_anomaly, elements.eccentricity)
    m_new = wrap_two_pi(m0 + n * dt)
    nu_new = wrap_two_pi(mean_to_true_anomaly(m_new, elements.eccentricity))
    return orbit.new(elements.semi_major_axis, elements.eccentricity, elements.inclination, elements.raan,
                     elements.argument_of_periapsis, nu_new)


def kepler_to_state(elements, mu, dt):
    return elements_to_state(propagate_kepler(elements, mu, dt), mu)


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
        self.n, self.e, self.ecos0, self.esin0, self.ecc0, self.m0 = sqrt_mu_a / (a * a), e, ecos0, esin0, ecc0, ecc0 - esin0

    def state_at(self, t):
        ecc1 = solve_kepler_elliptic(self.m0 + self.n * (t - self.epoch), self.e)
        d_ecc = ecc1 - self.ecc0
        s, c = sin_cos(d_ecc)
        sh = sin(0.5 * d_ecc)
        one_minus_c = 2.0 * sh * sh
        a = self.a
        r = a * (1.0 - self.ecos0 * c + self.esin0 * s)
        f = 1.0 - a / self.r0_mag * one_minus_c
        g = ((1.0 - self.ecos0) * s + self.esin0 * one_minus_c) / self.n
        f_dot = -self.sqrt_mu_a * s / (r * self.r0_mag)
        g_dot = 1.0 - a / r * one_minus_c
        return kep.StateVector(tuple(f * self.r0[k] + g * self.v0[k] for k in range(3)),
                               tuple(f_dot * self.r0[k] + g_dot * self.v0[k] for k in range(3)))


# ── perturbation.rs ────────────────────────────────────────────────────────────────────────────────────────────────────

def third_body_acceleration(position, third_body_position, mu_third):
    s = third_body_position
    d = (s[0] - position[0], s[1] - position[1], s[2] - position[2])
    d_mag = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
    r3_mag = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2])
    if d_mag < 1e-10 or r3_mag < 1e-10:
        return ZERO
    d3 = d_mag * d_mag * d_mag
    r3_3 = r3_mag * r3_mag * r3_mag
    return (mu_third * (d[0] / d3 - s[0] / r3_3), mu_third * (d[1] / d3 - s[1] / r3_3), mu_third * (d[2] / d3 - s[2] / r3_3))


# ── maneuver.rs ────────────────────────────────────────────────────────────────────────────────────────────────────────

def propellant_mass_fraction(delta_v, isp):
    require_non_negative(delta_v, "delta_v")
    require_positive(isp, "specific impulse")
    ve = isp * G0
    return 1.0 - exp(-delta_v / ve)


def max_delta_v(propellant_fraction, isp):
    if not 0.0 <= propellant_fraction < 1.0:
        raise invalid(f"propellant fraction must be in [0, 1), got {shown(propellant_fraction)}")
    require_positive(isp, "specific impulse")
    ve = isp * G0
    return ve * ln(1.0 / (1.0 - propellant_fraction))


def low_thrust_spiral(r1, r2, mu, thrust_acceleration):
    require_positive(r1, "r1")
    require_positive(r2, "r2")
    require_positive(mu, "mu")
    require_positive(thrust_acceleration, "thrust acceleration")
    v1 = sqrt(mu / r1)
    v2 = sqrt(mu / r2)
    delta_v = abs_(v1 - v2)
    transfer_time = delta_v / thrust_acceleration
    revolutions = abs_(powi(v1, 4) - powi(v2, 4)) / (8.0 * PI * mu * thrust_acceleration)
    return LowThrustTransfer(delta_v, transfer_time, v1, v2, revolutions)


def edelbaum_delta_v(r1, r2, delta_inclination, mu):
    require_positive(r1, "r1")
    require_positive(r2, "r2")
    require_positive(mu, "mu")
    require_non_negative(delta_inclination, "inclination change")
    if delta_inclination > 2.0:
        raise invalid(f"Edelbaum's approximation is valid for Δi ≤ 2 rad (114.6°), got {shown(delta_inclination)}")
    v1 = sqrt(mu / r1)
    v2 = sqrt(mu / r2)
    return sqrt(v1 * v1 + v2 * v2 - 2.0 * v1 * v2 * cos(FRAC_PI_2 * delta_inclination))


# ── frame.rs ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def ecef_to_geodetic(ecef):
    require_finite_vec3(ecef, "ecef_to_geodetic")
    x, y, z = ecef
    p = sqrt(x * x + y * y)
    if p < 1e-30 and abs_(z) < 1e-30:
        raise invalid("ECEF position is at the origin")
    longitude = atan2(y, x)
    b = WGS84_A * (1.0 - WGS84_F)
    e2 = WGS84_E2
    ep2 = (WGS84_A * WGS84_A - b * b) / (b * b)
    theta = atan2(z, p * (1.0 - WGS84_F))
    lat = atan2(z + ep2 * b * powi(sin(theta), 3), p - e2 * WGS84_A * powi(cos(theta), 3))
    for _ in range(10):
        sin_lat = sin(lat)
        n = WGS84_A / sqrt(1.0 - e2 * sin_lat * sin_lat)
        lat_new = atan2(z + e2 * n * sin_lat, p)
        if abs_(lat_new - lat) < 1e-12:
            lat = lat_new
            break
        lat = lat_new
    sin_lat = sin(lat)
    n = WGS84_A / sqrt(1.0 - e2 * sin_lat * sin_lat)
    altitude = p / cos(lat) - n if abs_(cos(lat)) > 1e-10 else abs_(z) / abs_(sin_lat) - n * (1.0 - e2)
    return Geodetic(lat, longitude, altitude)


def true_obliquity(jd):
    _, deps = nutation(jd)
    return mean_obliquity(jd) + deps


def equation_of_equinoxes(jd):
    dpsi, _ = nutation(jd)
    return dpsi * cos(mean_obliquity(jd))


# ── ephemeris.rs ───────────────────────────────────────────────────────────────────────────────────────────────────────

def eclipse_conical(sat_pos, sun_pos, body_radius, sun_radius):
    sat_mag = sqrt(sat_pos[0] * sat_pos[0] + sat_pos[1] * sat_pos[1] + sat_pos[2] * sat_pos[2])
    sun_mag = sqrt(sun_pos[0] * sun_pos[0] + sun_pos[1] * sun_pos[1] + sun_pos[2] * sun_pos[2])
    if sat_mag < 1e-10 or sun_mag < 1e-10:
        return EclipseInfo("Sunlit", 0.0)
    to_sun = (sun_pos[0] - sat_pos[0], sun_pos[1] - sat_pos[1], sun_pos[2] - sat_pos[2])
    to_sun_mag = sqrt(to_sun[0] * to_sun[0] + to_sun[1] * to_sun[1] + to_sun[2] * to_sun[2])
    if to_sun_mag < 1e-10:
        return EclipseInfo("Sunlit", 0.0)
    theta_body = asin(min_(body_radius / sat_mag, 1.0))
    theta_sun = asin(min_(sun_radius / to_sun_mag, 1.0))
    cos_sep = -(sat_pos[0] * to_sun[0] + sat_pos[1] * to_sun[1] + sat_pos[2] * to_sun[2]) / (sat_mag * to_sun_mag)
    sep = acos(clamp(cos_sep, -1.0, 1.0))
    if sep > theta_body + theta_sun:
        return EclipseInfo("Sunlit", 0.0)
    if sep < theta_body - theta_sun and theta_body > theta_sun:
        return EclipseInfo("Umbra", 1.0)
    if sep < theta_sun - theta_body and theta_sun > theta_body:
        return EclipseInfo("Penumbra", powi(theta_body / theta_sun, 2))
    return EclipseInfo("Penumbra", overlap_fraction(sep, theta_body, theta_sun))


def overlap_fraction(sep, r1, r2):
    if sep >= r1 + r2:
        return 0.0
    if sep <= abs_(r1 - r2):
        return powi(min_(r1, r2), 2) / powi(r2, 2)
    d = sep
    cos_a1 = (d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)
    cos_a2 = (d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)
    a1 = acos(clamp(cos_a1, -1.0, 1.0))
    a2 = acos(clamp(cos_a2, -1.0, 1.0))
    overlap = r1 * r1 * (a1 - sin(a1) * cos(a1)) + r2 * r2 * (a2 - sin(a2) * cos(a2))
    sun_area = PI * r2 * r2
    return clamp(overlap / sun_area, 0.0, 1.0) if sun_area > 0.0 else 0.0


# ── transfer.rs ────────────────────────────────────────────────────────────────────────────────────────────────────────

def hohmann(r1, r2, mu):
    validate_positive("hohmann: r1", r1)
    validate_positive("hohmann: r2", r2)
    validate_positive("hohmann: mu", mu)
    transfer_sma = (r1 + r2) / 2.0
    v_circ1 = sqrt(mu / r1)
    v_transfer_dep = sqrt(mu * (2.0 / r1 - 1.0 / transfer_sma))
    delta_v1 = abs_(v_transfer_dep - v_circ1)
    v_circ2 = sqrt(mu / r2)
    v_transfer_arr = sqrt(mu * (2.0 / r2 - 1.0 / transfer_sma))
    delta_v2 = abs_(v_circ2 - v_transfer_arr)
    total_delta_v = delta_v1 + delta_v2
    time_of_flight = PI * sqrt(transfer_sma * transfer_sma * transfer_sma / mu)
    return HohmannTransfer(delta_v1, delta_v2, total_delta_v, time_of_flight, transfer_sma)


def bi_elliptic(r1, r2, r_intermediate, mu):
    validate_positive("bi_elliptic: r1", r1)
    validate_positive("bi_elliptic: r2", r2)
    validate_positive("bi_elliptic: r_intermediate", r_intermediate)
    validate_positive("bi_elliptic: mu", mu)
    r_max = max_(r1, r2)
    if r_intermediate <= r_max:
        raise invalid(f"intermediate radius ({shown(r_intermediate)}) must be greater than max(r1, r2) = {shown(r_max)}")
    a1 = (r1 + r_intermediate) / 2.0
    v_circ1 = sqrt(mu / r1)
    v_dep = sqrt(mu * (2.0 / r1 - 1.0 / a1))
    delta_v1 = abs_(v_dep - v_circ1)
    a2 = (r2 + r_intermediate) / 2.0
    v_arr1 = sqrt(mu * (2.0 / r_intermediate - 1.0 / a1))
    v_dep2 = sqrt(mu * (2.0 / r_intermediate - 1.0 / a2))
    delta_v2 = abs_(v_dep2 - v_arr1)
    v_arr2 = sqrt(mu * (2.0 / r2 - 1.0 / a2))
    v_circ2 = sqrt(mu / r2)
    delta_v3 = abs_(v_circ2 - v_arr2)
    total_delta_v = delta_v1 + delta_v2 + delta_v3
    tof1 = PI * sqrt(a1 * a1 * a1 / mu)
    tof2 = PI * sqrt(a2 * a2 * a2 / mu)
    return BiEllipticTransfer(delta_v1, delta_v2, delta_v3, total_delta_v, tof1 + tof2, r_intermediate)


def phasing(radius, mu, phase_angle, n_orbits):
    validate_positive("phasing: radius", radius)
    validate_positive("phasing: mu", mu)
    require_finite(phase_angle, "phasing: phase_angle")
    if n_orbits == 0:
        raise invalid("n_orbits must be at least 1")
    t_orig = kep.orbital_period(radius, mu)
    n = float(n_orbits)
    fraction = phase_angle / TAU
    t_phase = t_orig * (n - fraction) / n
    if t_phase != t_phase or t_phase <= 0.0:
        raise invalid(f"phase_angle {shown(phase_angle)} rad with n_orbits = {n_orbits} gives a non-positive phasing period; "
                      "require phase_angle < 2π·n·(1 − 2^(−3/2))")
    a_phase = cbrt(mu * powi(t_phase / TAU, 2))
    other_apsis = 2.0 * a_phase - radius
    if other_apsis != other_apsis or other_apsis <= 0.0:
        raise invalid(f"phase_angle {shown(phase_angle)} rad with n_orbits = {n_orbits} needs a phasing orbit with semi-major axis "
                      f"{shown(a_phase)} m ≤ radius/2 (no real ellipse); require phase_angle < 2π·n·(1 − 2^(−3/2))")
    v_circ = sqrt(mu / radius)
    v_phase = sqrt(mu * (2.0 / radius - 1.0 / a_phase))
    return (abs_(v_phase - v_circ), t_phase)


def combined_maneuver(r1, r2, delta_inclination, mu):
    validate_positive("combined_maneuver: r1", r1)
    validate_positive("combined_maneuver: r2", r2)
    validate_positive("combined_maneuver: mu", mu)
    validate_inclination_change("combined_maneuver: delta_inclination", delta_inclination)
    s = HohmannSpeeds(r1, r2, mu)
    if r2 >= r1:
        dv_periapsis = s.coplanar1()
        dv_apoapsis = s.burn2(delta_inclination)
    else:
        dv_periapsis = s.coplanar2()
        dv_apoapsis = s.burn1(delta_inclination)
    combined_dv = dv_periapsis + dv_apoapsis
    per_burn = (dv_periapsis, dv_apoapsis, 0.0, delta_inclination) if r2 >= r1 else (dv_apoapsis, dv_periapsis, delta_inclination, 0.0)
    separate_dv = s.separate_delta_v(r1, r2, delta_inclination)
    return CombinedManeuver(combined_dv, separate_dv, max_(separate_dv - combined_dv, 0.0), s.v_circ1, s.v_circ2, *per_burn)


def combined_maneuver_optimal(r1, r2, delta_inclination, mu):
    validate_positive("combined_maneuver_optimal: r1", r1)
    validate_positive("combined_maneuver_optimal: r2", r2)
    validate_positive("combined_maneuver_optimal: mu", mu)
    validate_inclination_change("combined_maneuver_optimal: delta_inclination", delta_inclination)
    s = HohmannSpeeds(r1, r2, mu)
    default_split = 0.0 if r2 >= r1 else delta_inclination
    alpha1 = s.optimal_split(delta_inclination, default_split)
    alpha2 = delta_inclination - alpha1
    delta_v1 = s.burn1(alpha1)
    delta_v2 = s.burn2(alpha2)
    total = delta_v1 + delta_v2
    separate_dv = s.separate_delta_v(r1, r2, delta_inclination)
    return CombinedManeuver(total, separate_dv, max_(separate_dv - total, 0.0), s.v_circ1, s.v_circ2, delta_v1, delta_v2, alpha1, alpha2)


class HohmannSpeeds:
    def __init__(self, r1, r2, mu):
        transfer_sma = (r1 + r2) / 2.0
        self.v_circ1 = sqrt(mu / r1)
        self.v_circ2 = sqrt(mu / r2)
        self.v_transfer1 = sqrt(mu * (2.0 / r1 - 1.0 / transfer_sma))
        self.v_transfer2 = sqrt(mu * (2.0 / r2 - 1.0 / transfer_sma))

    def coplanar1(self):
        return abs_(self.v_transfer1 - self.v_circ1)

    def coplanar2(self):
        return abs_(self.v_circ2 - self.v_transfer2)

    def separate_delta_v(self, r1, r2, delta_inclination):
        v_apoapsis = self.v_transfer2 if r2 >= r1 else self.v_transfer1
        hohmann_dv = self.coplanar1() + self.coplanar2()
        plane_dv = 2.0 * v_apoapsis * sin(delta_inclination / 2.0)
        return hohmann_dv + plane_dv

    def burn1(self, angle):
        return rotation_delta_v(self.v_circ1, self.v_transfer1, angle)

    def burn2(self, angle):
        return rotation_delta_v(self.v_transfer2, self.v_circ2, angle)

    def split_slope(self, delta_inclination, alpha1):
        _, d1, dd1 = rotation_delta_v_derivs(self.v_circ1, self.v_transfer1, alpha1)
        _, d2, dd2 = rotation_delta_v_derivs(self.v_transfer2, self.v_circ2, delta_inclination - alpha1)
        return (d1 - d2, dd1 + dd2)

    def split_is_convex(self, delta_inclination):
        def ratio(a, b):
            return min_(a, b) / max_(a, b)
        limit = max_(ratio(self.v_circ1, self.v_transfer1), ratio(self.v_transfer2, self.v_circ2))
        return cos(delta_inclination) >= limit

    def optimal_split(self, delta_inclination, default_split):
        def cost(alpha1):
            return self.burn1(alpha1) + self.burn2(delta_inclination - alpha1)
        best = default_split
        best_cost = cost(best)
        other_end = delta_inclination - default_split
        other_cost = cost(other_end)
        if other_cost < best_cost:
            best = other_end
            best_cost = other_cost
        if delta_inclination <= 0.0:
            return best
        cells = 1 if self.split_is_convex(delta_inclination) else SPLIT_GRID_CELLS
        width = delta_inclination / float(cells)
        lo = 0.0
        slope_lo = self.split_slope(delta_inclination, lo)[0]
        for k in range(1, cells + 1):
            hi = delta_inclination if k == cells else width * float(k)
            slope_hi = self.split_slope(delta_inclination, hi)[0]
            if slope_lo < 0.0 and slope_hi >= 0.0:
                alpha1 = self.refine_split(delta_inclination, lo, hi)
                c = cost(alpha1)
                if c < best_cost:
                    best = alpha1
                    best_cost = c
            lo = hi
            slope_lo = slope_hi
        return best

    def refine_split(self, delta_inclination, lo, hi):
        tol = 4.0 * EPSILON * delta_inclination
        alpha = 0.5 * (lo + hi)
        dx_old = hi - lo
        dx = dx_old
        g, h = self.split_slope(delta_inclination, alpha)
        for _ in range(SPLIT_MAX_ITER):
            if g < 0.0:
                lo = alpha
            elif g > 0.0:
                hi = alpha
            else:
                return alpha
            step = div(g, h)
            if (h > 0.0 and abs_(step) <= tol) or hi - lo <= tol:
                return alpha
            newton = alpha - step
            newton_ok = h > 0.0 and is_finite(step) and lo < newton < hi and abs_(2.0 * step) <= abs_(dx_old)
            dx_old = dx
            if newton_ok:
                dx = step
                alpha = newton
            else:
                dx = 0.5 * (hi - lo)
                alpha = lo + dx
            g, h = self.split_slope(delta_inclination, alpha)
        return alpha


def rotation_delta_v(v_a, v_b, angle):
    dv = v_a - v_b
    s = sin(0.5 * angle)
    return sqrt(dv * dv + 4.0 * v_a * v_b * s * s)


def rotation_delta_v_derivs(v_a, v_b, angle):
    f = rotation_delta_v(v_a, v_b, angle)
    ab = v_a * v_b
    if f <= 0.0:
        return (0.0, sqrt(ab), 0.0)
    s, c = sin_cos(angle)
    df = ab * s / f
    return (f, df, (ab * c - df * df) / f)


def lambert_newton(geom, target, bracket, start, increasing, loose_tol):
    lo, hi = bracket
    z, f, df = start
    dx_old = hi - lo
    dx = dx_old
    for it in range(LAMBERT_MAX_ITER):
        diff = f - target
        if abs_(diff) <= LAMBERT_TOL * target:
            return z
        if (diff < 0.0) == increasing:
            lo = max_(lo, z)
        else:
            hi = min_(hi, z)
        if hi - lo <= 4.0 * EPSILON * max_(abs_(lo), abs_(hi)):
            if abs_(diff) <= loose_tol * target:
                return z
            raise convergence(f"Lambert solver stalled at z = {shown(z)} with relative time-of-flight error "
                              f"{lower_exp(diff / target)} (ill-conditioned geometry)", it)
        step = div(diff, df)
        z_newton = z - step
        slope_ok = df > 0.0 if increasing else df < 0.0
        newton_ok = slope_ok and is_finite(step) and lo < z_newton < hi and abs_(2.0 * step) <= abs_(dx_old)
        dx_old = dx
        if newton_ok and abs_(step) > 4.0 * EPSILON * abs_(z):
            dx = step
            z = z_newton
        elif newton_ok and abs_(diff) <= loose_tol * target:
            return z_newton
        else:
            dx = 0.5 * (hi - lo)
            z = lo + dx
        f, df = lambert_scaled_tof(geom, z)
    raise convergence(f"Lambert solver did not converge (z = {shown(z)})", LAMBERT_MAX_ITER)


def lambert_scaled_tof(geom, z):
    st = stumpff_terms(z)
    y = geom.y(z, st)
    if y != y or y <= 0.0:
        return (0.0, NAN)
    if st.c2 != st.c2 or st.c2 <= 0.0:
        return (INFINITY, NAN)
    x = sqrt(y / st.c2)
    sqrt_y = sqrt(y)
    x3 = x * x * x
    f = x3 * st.c3 + geom.a * sqrt_y
    dy = 0.25 * geom.a * sqrt(st.c2)
    df = 1.5 * x * st.c3 * (dy * st.c2 - y * st.dc2) / (st.c2 * st.c2) + x3 * st.dc3 + 0.5 * geom.a * dy / sqrt_y
    return (f, df)


def lambert_solve_z(geom, target):
    f0, df0 = lambert_scaled_tof(geom, 0.0)
    if abs_(f0 - target) <= LAMBERT_TOL * target:
        return 0.0
    hi = LAMBERT_Z_MAX
    if f0 < target:
        lo = 0.0
        a_m = 0.5 * (geom.r1 + geom.r2)
        guess = (target / a_m) * (target / a_m) / a_m
        z = 0.5 * LAMBERT_Z_MAX if guess != guess or guess <= 0.0 or guess > 0.5 * LAMBERT_Z_MAX else guess
        f, df = lambert_scaled_tof(geom, z)
    else:
        hi = 0.0
        lo = geom.z_lower_bound()
        if lo is None:
            bound = -4.0
            bracketed = False
            for _ in range(LAMBERT_MAX_EXPANSIONS):
                f_bound, _ = lambert_scaled_tof(geom, bound)
                if f_bound < target:
                    bracketed = True
                    break
                hi = bound
                bound *= 4.0
            if not bracketed:
                raise convergence("Lambert solver: time of flight too short to bracket the long-way hyperbolic solution",
                                  LAMBERT_MAX_EXPANSIONS)
            lo = bound
        z = 0.0
        f, df = f0, df0
    return lambert_newton(geom, target, (lo, hi), (z, f, df), True, LAMBERT_TOL_LOOSE)


def multi_rev_interval(revolutions):
    n = float(revolutions)
    lo, hi = TAU * n, TAU * (n + 1.0)
    return (lo * lo, hi * hi)


def lambert_scaled_tof_d2(geom, z):
    st = stumpff_terms(z)
    y = geom.y(z, st)
    if y != y or y <= 0.0:
        return (0.0, NAN, NAN)
    c, s, dc, ds = st.c2, st.c3, st.dc2, st.dc3
    if c != c or c <= 0.0:
        return (INFINITY, NAN, NAN)
    a = geom.a
    x = sqrt(y / c)
    x3 = x * x * x
    sqrt_y = sqrt(y)
    sqrt_c = sqrt(c)
    d2c = (s - c - 8.0 * dc) / (4.0 * z)
    d2s = (dc - 5.0 * ds) / (2.0 * z)
    dy = 0.25 * a * sqrt_c
    d2y = 0.125 * a * dc / sqrt_c
    num = dy * c - y * dc
    du = num / (c * c)
    d2u = ((d2y * c - y * d2c) * c - 2.0 * dc * num) / (c * c * c)
    f = x3 * s + a * sqrt_y
    df = 1.5 * x * du * s + x3 * ds + 0.5 * a * dy / sqrt_y
    d2f = (0.75 * du * du * s / x + 1.5 * x * (d2u * s + 2.0 * du * ds) + x3 * d2s
           + 0.5 * a * (d2y / sqrt_y - 0.5 * dy * dy / (y * sqrt_y)))
    return (f, df, d2f)


def lambert_min_z(geom, revolutions):
    """(z, F, F″) at the least scaled time of flight."""
    lo, hi = multi_rev_interval(revolutions)
    s = TAU * float(revolutions) + PI
    z = s * s
    f, g, h = lambert_scaled_tof_d2(geom, z)
    dx_old = hi - lo
    dx = dx_old
    for it in range(LAMBERT_MAX_ITER):
        if g < 0.0:
            lo = z
        elif g > 0.0:
            hi = z
        elif g == 0.0:
            return (z, f, h)
        else:
            raise convergence(f"Lambert minimum time of flight: non-finite slope at z = {shown(z)} (degenerate geometry)", it)
        step = div(g, h)
        if (h > 0.0 and abs_(step) <= LAMBERT_MIN_Z_TOL * z) or hi - lo <= 4.0 * EPSILON * hi:
            return (z, f, h)
        z_newton = z - step
        newton_ok = h > 0.0 and is_finite(step) and lo < z_newton < hi and abs_(2.0 * step) <= abs_(dx_old)
        dx_old = dx
        if newton_ok:
            dx = step
            z = z_newton
        else:
            dx = 0.5 * (hi - lo)
            z = lo + dx
        f, g, h = lambert_scaled_tof_d2(geom, z)
    raise convergence(f"Lambert minimum time of flight did not converge (z = {shown(z)})", LAMBERT_MAX_ITER)


def lambert_solve_branch(geom, target, bracket, guess, increasing):
    lo, hi = bracket
    z = guess if lo < guess < hi else 0.5 * (lo + hi)
    f, df = lambert_scaled_tof(geom, z)
    return lambert_newton(geom, target, bracket, (z, f, df), increasing, LAMBERT_MULTI_REV_TOL_LOOSE)


def lambert_semi_major_axis(geom, z):
    st = stumpff_terms(z)
    return geom.y(z, st) / (z * st.c2)


def lambert_multi_rev(r1_vec, r2_vec, tof, mu, prograde, revolutions):
    require_all_finite(r1_vec, "lambert_multi_rev: r1_vec")
    require_all_finite(r2_vec, "lambert_multi_rev: r2_vec")
    validate_positive("lambert_multi_rev: tof", tof)
    validate_positive("lambert_multi_rev: mu", mu)
    validate_revolutions("lambert_multi_rev: revolutions", revolutions)
    geom = lambert_geometry(r1_vec, r2_vec, prograde).with_revolutions(revolutions)
    sqrt_mu = sqrt(mu)
    target = sqrt_mu * tof
    min_z, min_f, min_d2f = lambert_min_z(geom, revolutions)
    if target < min_f * (1.0 - LAMBERT_TOL):
        raise invalid(f"time of flight {shown(tof)} s is below the minimum {shown(min_f / sqrt_mu)} s for a {revolutions}-revolution "
                      "transfer between these positions")
    if target <= min_f * (1.0 + LAMBERT_TOL):
        z_left, z_right = min_z, min_z
    else:
        dz = sqrt(div(2.0 * (target - min_f), min_d2f))
        z_lo, z_hi = multi_rev_interval(revolutions)
        z_left = lambert_solve_branch(geom, target, (z_lo, min_z), min_z - dz, False)
        z_right = lambert_solve_branch(geom, target, (min_z, z_hi), min_z + dz, True)
    left = lambert_solve_velocities(r1_vec, r2_vec, geom, z_left, mu)
    right = lambert_solve_velocities(r1_vec, r2_vec, geom, z_right, mu)
    if lambert_semi_major_axis(geom, z_left) <= lambert_semi_major_axis(geom, z_right):
        return LambertMultiRev(revolutions, left, right)
    return LambertMultiRev(revolutions, right, left)


def lambert_min_time_of_flight(r1_vec, r2_vec, mu, prograde, revolutions):
    require_all_finite(r1_vec, "lambert_min_time_of_flight: r1_vec")
    require_all_finite(r2_vec, "lambert_min_time_of_flight: r2_vec")
    validate_positive("lambert_min_time_of_flight: mu", mu)
    validate_revolutions("lambert_min_time_of_flight: revolutions", revolutions)
    geom = lambert_geometry(r1_vec, r2_vec, prograde).with_revolutions(revolutions)
    _, min_f, _ = lambert_min_z(geom, revolutions)
    return min_f / sqrt(mu)


def lambert_solve_velocities(r1_vec, r2_vec, geom, z, mu):
    y = geom.y(z, stumpff_terms(z))
    f = 1.0 - y / geom.r1
    g_dot = 1.0 - y / geom.r2
    g = geom.a * sqrt(y / mu)
    if not is_finite(g) or abs_(g) < MIN_POSITIVE:
        raise math_error(f"Lambert: degenerate Lagrange coefficient g = {shown(g)} (y = {shown(y)})")
    g_inv = 1.0 / g
    v1 = tuple((r2_vec[k] - f * r1_vec[k]) * g_inv for k in range(3))
    v2 = tuple((g_dot * r2_vec[k] - r1_vec[k]) * g_inv for k in range(3))
    if not all(map(is_finite, v1 + v2)):
        raise math_error("Lambert: solution velocities are not finite")
    return LambertSolution(v1, v2)

