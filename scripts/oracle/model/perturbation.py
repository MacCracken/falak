"""perturbation.rs: J2, J3, drag, radiation pressure and the third body."""
from typing import NamedTuple

import constants as K

from .num import finite, cos, div, exp, invalid, max_, powi, require_all_finite, shown, sin, sqrt

J2_EARTH, J3_EARTH, R_EARTH, MU_SUN = (K.value(n) for n in ("J2_EARTH", "J3_EARTH", "R_EARTH", "MU_SUN"))
SOLAR_PRESSURE_1AU, AU_METRES = K.value("SOLAR_PRESSURE_1AU"), K.value("AU_METRES")


class AtmosphereParams(NamedTuple):
    cd: float
    area_mass_ratio: float
    rho0: float
    h0: float
    h_scale: float
    r_body: float


ZERO = (0.0, 0.0, 0.0)


def j2_acceleration(position, mu, j2, r_body):
    x, y, z = position
    r2 = x * x + y * y + z * z
    r = sqrt(r2)
    r5 = r2 * r2 * r
    if r5 < 1e-30:
        return ZERO
    coeff = -1.5 * j2 * mu * r_body * r_body / r5
    z2_r2 = z * z / r2
    return (coeff * x * (1.0 - 5.0 * z2_r2), coeff * y * (1.0 - 5.0 * z2_r2), coeff * z * (3.0 - 5.0 * z2_r2))


@finite("j2_secular_rates")
def j2_secular_rates(semi_major_axis, eccentricity, inclination, mu, j2, r_body):
    require_all_finite((semi_major_axis, eccentricity, inclination, mu, j2, r_body), "j2_secular_rates")
    if not 0.0 <= eccentricity < 1.0:
        raise invalid(f"eccentricity must be in [0, 1), got {shown(eccentricity)}")
    if semi_major_axis <= 0.0:
        raise invalid(f"semi-major axis must be positive, got {shown(semi_major_axis)}")
    if mu <= 0.0:
        raise invalid(f"mu must be positive, got {shown(mu)}")
    a, e = semi_major_axis, eccentricity
    n = sqrt(div(mu, a * a * a))
    p = a * (1.0 - e * e)
    if p <= 0.0:
        raise invalid("semi-latus rectum must be positive")
    ratio = r_body / p
    common = -1.5 * n * j2 * ratio * ratio
    d_raan_dt = common * cos(inclination)
    d_omega_dt = -common * (2.0 - 2.5 * powi(sin(inclination), 2))
    return (d_raan_dt, d_omega_dt)


def j3_acceleration(position, mu, j3, r_body):
    x, y, z = position
    r2 = x * x + y * y + z * z
    r = sqrt(r2)
    r7 = r2 * r2 * r2 * r
    if r7 < 1e-30:
        return ZERO
    re3 = r_body * r_body * r_body
    coeff = -2.5 * j3 * mu * re3 / r7
    z2_r2 = z * z / r2
    return (coeff * x * z * (3.0 - 7.0 * z2_r2), coeff * y * z * (3.0 - 7.0 * z2_r2),
            coeff * (z * z * (6.0 - 7.0 * z2_r2) - 0.6 * r2))


def drag_acceleration(position, velocity, params):
    r = sqrt(position[0] * position[0] + position[1] * position[1] + position[2] * position[2])
    altitude = r - params.r_body
    if altitude < 0.0 or params.h_scale <= 0.0:
        return ZERO
    rho = params.rho0 * exp(-((altitude - params.h0) / params.h_scale))
    v2 = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2]
    v = sqrt(v2)
    if v < 1e-30:
        return ZERO
    factor = -0.5 * rho * params.cd * params.area_mass_ratio * v
    return (factor * velocity[0], factor * velocity[1], factor * velocity[2])


def atmosphere_relative_velocity(position, velocity, rotation_rate):
    return (velocity[0] + rotation_rate * position[1], velocity[1] - rotation_rate * position[0], velocity[2])


def srp_acceleration(position, sun_position, cr, area_mass_ratio):
    dx = sun_position[0] - position[0]
    dy = sun_position[1] - position[1]
    dz = sun_position[2] - position[2]
    d2 = dx * dx + dy * dy + dz * dz
    d = sqrt(d2)
    if d < 1e-10:
        return ZERO
    pressure = SOLAR_PRESSURE_1AU * (AU_METRES * AU_METRES) / d2
    factor = -pressure * cr * area_mass_ratio / d
    return (factor * dx, factor * dy, factor * dz)


def third_body_acceleration(position, third_body_position, mu_third):
    """Battin's form of μ(d/d³ − s/s³): −μ/d³ · (r + f(q)·s), q = r·(r − 2s)/s², f(q) = (1 + q)^(3/2) − 1. The two attractions
    nearly cancel when the third body is far, and here they never meet. 1 + q is (d/s)², which can round below 0 beside the third body."""
    r, s = position, third_body_position
    d = (s[0] - r[0], s[1] - r[1], s[2] - r[2])
    d_mag = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
    s_sq = s[0] * s[0] + s[1] * s[1] + s[2] * s[2]
    if d_mag < 1e-10 or sqrt(s_sq) < 1e-10:
        return ZERO
    q = (r[0] * (r[0] - 2.0 * s[0]) + r[1] * (r[1] - 2.0 * s[1]) + r[2] * (r[2] - 2.0 * s[2])) / s_sq
    fq = q * (3.0 + 3.0 * q + q * q) / (1.0 + powi(sqrt(max_(1.0 + q, 0.0)), 3))
    factor = -mu_third / (d_mag * d_mag * d_mag)
    return (factor * (r[0] + fq * s[0]), factor * (r[1] + fq * s[1]), factor * (r[2] + fq * s[2]))
