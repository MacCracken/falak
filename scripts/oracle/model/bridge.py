"""bridge.rs: conversions for the other AGNOS science crates."""
import constants as K

from .kepler import G
from .num import PI, abs_, clamp, cos, div, powf, powi, sin, sqrt, to_radians

L_SUN, STEFAN_BOLTZMANN, M_SUN, T_SUN, EARTH_TILT = (K.value(n) for n in ("L_SUN", "STEFAN_BOLTZMANN", "M_SUN", "T_SUN", "EARTH_TILT"))


def stellar_mass_to_mu(mass_kg):
    return G * mass_kg


def luminosity_to_habitable_zone_au(luminosity_w):
    if luminosity_w <= 0.0:
        return 0.0
    return sqrt(luminosity_w / L_SUN)


def orbital_to_gravity_force(position, central_mass_kg, body_mass_kg):
    r2 = position[0] * position[0] + position[1] * position[1] + position[2] * position[2]
    if r2 < 1e-20:
        return 0.0
    return G * central_mass_kg * body_mass_kg / r2


def escape_energy_deficit(velocity_ms, mu, radius_m):
    if radius_m <= 0.0:
        return 0.0
    v_escape = sqrt(2.0 * mu / radius_m)
    return 0.5 * (v_escape * v_escape - velocity_ms * velocity_ms)


def solar_distance_to_insolation(distance_au, axial_tilt_deg, season_angle_rad):
    if distance_au <= 0.0:
        return 0.0
    base = div(1.0, distance_au * distance_au)
    tilt_effect = sin(to_radians(axial_tilt_deg)) * cos(season_angle_rad)
    return base * (1.0 + 0.5 * tilt_effect)


def eccentricity_to_climate_variation(eccentricity):
    e = clamp(eccentricity, 0.0, 0.99)
    peri = (1.0 + e) * (1.0 + e)
    aph = (1.0 - e) * (1.0 - e)
    return peri / aph


def stellar_luminosity(radius_m, temperature_k):
    if radius_m <= 0.0 or temperature_k <= 0.0:
        return 0.0
    return 4.0 * PI * radius_m * radius_m * STEFAN_BOLTZMANN * powi(temperature_k, 4)


def temperature_to_mass_kg(temperature_k):
    if temperature_k <= 0.0:
        return 0.0
    return M_SUN * powf(temperature_k / T_SUN, 1.6)


def orbital_to_gravity_force_vector(position, central_mass_kg, body_mass_kg):
    r2 = position[0] * position[0] + position[1] * position[1] + position[2] * position[2]
    if r2 < 1e-20:
        return (0.0, 0.0, 0.0)
    r = sqrt(r2)
    factor = -G * central_mass_kg * body_mass_kg / (r2 * r)
    return (factor * position[0], factor * position[1], factor * position[2])


def specific_orbital_energy(velocity_ms, mu, radius_m):
    if radius_m <= 0.0:
        return 0.0
    return 0.5 * velocity_ms * velocity_ms - mu / radius_m


def orbital_distance_extremes_au(semi_major_axis_au, eccentricity):
    inf = float("inf")
    if eccentricity != eccentricity or eccentricity < 0.0:
        return (float("nan"), float("nan"))
    if eccentricity >= 1.0:
        return (abs_(semi_major_axis_au) * (eccentricity - 1.0), inf)
    return (semi_major_axis_au * (1.0 - eccentricity), semi_major_axis_au * (1.0 + eccentricity))


def obliquity_forcing(axial_tilt_deg):
    if axial_tilt_deg <= 0.0:
        return 0.0
    return sin(to_radians(axial_tilt_deg)) / sin(to_radians(EARTH_TILT))


def precession_period_years(apsidal_period_yr, axial_period_yr):
    if not (apsidal_period_yr > 0.0 and axial_period_yr > 0.0):
        return 0.0
    return 1.0 / (1.0 / apsidal_period_yr + 1.0 / axial_period_yr)
