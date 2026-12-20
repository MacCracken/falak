"""maneuver.rs: burns, the rocket equation, escape, and low-thrust spirals."""
from typing import NamedTuple

import constants as K

from .num import finite, FRAC_PI_2, PI, abs_, div, exp_m1, invalid, ln_1p, require_finite, shown, sin, sqrt

G0 = K.value("G0")


class LowThrustTransfer(NamedTuple):
    delta_v: float
    transfer_time: float
    v_initial: float
    v_final: float
    revolutions: float


def require_positive(value, what):
    require_finite(value, what)
    if not value > 0.0:
        raise invalid(f"{what} must be positive, got {shown(value)}")


def require_non_negative(value, what):
    require_finite(value, what)
    if not value >= 0.0:
        raise invalid(f"{what} must be non-negative, got {shown(value)}")


def burn_magnitude(prograde, normal, radial):
    return sqrt(prograde * prograde + normal * normal + radial * radial)


def total_delta_v(magnitudes):
    total = -0.0                                   # Iterator::sum's start for floats
    for m in magnitudes:
        total += m
    return total


def propellant_mass_fraction(delta_v, isp):
    require_non_negative(delta_v, "delta_v")
    require_positive(isp, "specific impulse")
    ve = isp * G0
    return -exp_m1(-delta_v / ve)


@finite("max_delta_v")
def max_delta_v(propellant_fraction, isp):
    if not 0.0 <= propellant_fraction < 1.0:
        raise invalid(f"propellant fraction must be in [0, 1), got {shown(propellant_fraction)}")
    require_positive(isp, "specific impulse")
    ve = isp * G0
    return -ve * ln_1p(-propellant_fraction)


@finite("escape_delta_v")
def escape_delta_v(radius, mu, v_infinity):
    require_positive(radius, "radius")
    require_positive(mu, "mu")
    require_non_negative(v_infinity, "v_infinity")
    v_circ = sqrt(mu / radius)
    v_esc = sqrt(2.0 * mu / radius)
    v_departure = sqrt(v_infinity * v_infinity + v_esc * v_esc)
    return v_departure - v_circ


def capture_delta_v(radius, mu, v_infinity):
    return escape_delta_v(radius, mu, v_infinity)


def oberth_factor(orbital_velocity, delta_v):
    if abs_(delta_v) < 1e-30:
        return 1.0
    return 2.0 * orbital_velocity / abs_(delta_v) + 1.0


def speed_gap(v1, v2, r1, r2):
    """|v₁ − v₂| of the circular speeds v = √(μ/r) at two radii, from v₁² − v₂² = μ/r₁ − μ/r₂ (A21, A29): the speeds can agree to nearly every digit."""
    v, near, far = (v2, r2, r1) if r2 < r1 else (v1, r1, r2)
    total = v1 + v2
    if total == 0.0:
        return 0.0
    return v * v * ((far - near) / far) / total


@finite("low_thrust_spiral")
def low_thrust_spiral(r1, r2, mu, thrust_acceleration):
    require_positive(r1, "r1")
    require_positive(r2, "r2")
    require_positive(mu, "mu")
    require_positive(thrust_acceleration, "thrust acceleration")
    v1 = sqrt(mu / r1)
    v2 = sqrt(mu / r2)
    delta_v = speed_gap(v1, v2, r1, r2)
    transfer_time = delta_v / thrust_acceleration
    revolutions = div(delta_v * (v1 + v2) * (v1 * v1 + v2 * v2), 8.0 * PI * mu * thrust_acceleration)      # v₁⁴ − v₂⁴ in its factors
    return LowThrustTransfer(delta_v, transfer_time, v1, v2, revolutions)


@finite("edelbaum_delta_v")
def edelbaum_delta_v(r1, r2, delta_inclination, mu):
    require_positive(r1, "r1")
    require_positive(r2, "r2")
    require_positive(mu, "mu")
    require_non_negative(delta_inclination, "inclination change")
    if delta_inclination > 2.0:
        raise invalid(f"Edelbaum's approximation is valid for Δi ≤ 2 rad (114.6°), got {shown(delta_inclination)}")
    v1 = sqrt(mu / r1)
    v2 = sqrt(mu / r2)
    dv = speed_gap(v1, v2, r1, r2)
    s = sin(0.5 * (FRAC_PI_2 * delta_inclination))
    return sqrt(dv * dv + 4.0 * v1 * v2 * s * s)
