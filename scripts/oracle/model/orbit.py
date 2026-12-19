"""orbit.rs: the classical elements, their validation and the distances that follow from them."""
from typing import NamedTuple

from .num import INFINITY, PI, abs_, cos, invalid, require_all_finite, shown


class OrbitalElements(NamedTuple):
    semi_major_axis: float
    eccentricity: float
    inclination: float
    raan: float
    argument_of_periapsis: float
    true_anomaly: float


def new(semi_major_axis, eccentricity, inclination, raan, argument_of_periapsis, true_anomaly):
    require_all_finite((semi_major_axis, eccentricity, inclination, raan, argument_of_periapsis, true_anomaly), "OrbitalElements::new")
    if eccentricity < 0.0:
        raise invalid(f"eccentricity must be non-negative, got {shown(eccentricity)}")
    if eccentricity < 1.0 and semi_major_axis <= 0.0:
        raise invalid(f"semi-major axis must be positive for elliptical orbits, got {shown(semi_major_axis)}")
    if eccentricity > 1.0 and semi_major_axis >= 0.0:
        raise invalid(f"semi-major axis must be negative for hyperbolic orbits, got {shown(semi_major_axis)}")
    if eccentricity == 1.0 and semi_major_axis <= 0.0:
        raise invalid("semi-latus rectum (stored as semi_major_axis) must be positive for parabolic orbits, "
                      f"got {shown(semi_major_axis)}")
    if not 0.0 <= inclination <= PI:
        raise invalid(f"inclination must be in [0, pi], got {shown(inclination)}")
    if eccentricity >= 1.0 and 1.0 + eccentricity * cos(true_anomaly) <= 0.0:
        raise invalid(f"true anomaly {shown(true_anomaly)} is beyond the asymptotes of an open orbit with e={shown(eccentricity)}")
    return OrbitalElements(semi_major_axis, eccentricity, inclination, raan, argument_of_periapsis, true_anomaly)


def is_elliptical(el):
    return el.eccentricity < 1.0


def is_circular(el):
    return el.eccentricity < 1e-10


def is_parabolic(el):
    return el.eccentricity == 1.0


def is_hyperbolic(el):
    return el.eccentricity > 1.0


def periapsis(el):
    if is_parabolic(el):
        return el.semi_major_axis / 2.0
    return abs_(el.semi_major_axis) * abs_(1.0 - el.eccentricity)


def apoapsis(el):
    if el.eccentricity >= 1.0:
        return INFINITY
    return el.semi_major_axis * (1.0 + el.eccentricity)


def semi_latus_rectum(el):
    if is_parabolic(el):
        return el.semi_major_axis
    return abs_(el.semi_major_axis) * abs_((1.0 - el.eccentricity) * (1.0 + el.eccentricity))
