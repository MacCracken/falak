"""The golden modules of the numeric functions, one a Rust file, and the dispatcher that replays them (tests/parity_fns.cyr).

A function is one line of `FNS`: its Rust name, the port's, what it takes and gives, its class (port plan §6.1) and its model. `ins`
has a letter an argument: f an f64, i an integer; and for a record passed by pointer, E the six elements, S a state vector, V a vector, G a place, P and L a planet's and the Moon's position, A an atmosphere's parameters, M mean elements, and Y a state in the synodic frame. `outs` has a
letter a value of the result, f, i, o an Option<f64> or s an EclipseState, after how it is given: nothing for a returned number, `=` for a returned pair or triple, `>` for an
out-pointer, and `!` for an out-pointer of a function that can fail, which returns a code; a refusal's row holds the error's variant and
its Display text.

The arguments are the truth gate's own samples (truth/cases.py), so the formula that a row holds the port to has been held to the
exact value on arguments like it; and `EDGES`, the branch points of port plan §6.1 on both sides, with what no formula makes.
"""
import itertools
import math
import random
import struct
from typing import Callable, NamedTuple

import golden as G
from emit import error, propagate as trajectories
from model import bridge, cr3bp, ephemeris, frame, kepler, maneuver, orbit, perturbation, propagate, transfer
from model.num import FalakError, asin, atan2, sqrt
from truth import cases as T


class Fn(NamedTuple):
    rust: str
    port: str
    ins: str
    outs: str
    cls: str
    model: Callable


def el(fn):
    return lambda e: fn(e)


FNS = [
    Fn("orbit::OrbitalElements::new", "falak_orbital_elements_new", "ffffff", "!ffffff", "C", orbit.new),
    Fn("orbit::OrbitalElements::periapsis", "falak_orbital_elements_periapsis", "E", "f", "B", orbit.periapsis),
    Fn("orbit::OrbitalElements::apoapsis", "falak_orbital_elements_apoapsis", "E", "f", "B", orbit.apoapsis),
    Fn("orbit::OrbitalElements::semi_latus_rectum", "falak_orbital_elements_semi_latus_rectum", "E", "f", "B", orbit.semi_latus_rectum),
    Fn("orbit::OrbitalElements::is_elliptical", "falak_orbital_elements_is_elliptical", "E", "i", "A", orbit.is_elliptical),
    Fn("orbit::OrbitalElements::is_circular", "falak_orbital_elements_is_circular", "E", "i", "A", orbit.is_circular),
    Fn("orbit::OrbitalElements::is_parabolic", "falak_orbital_elements_is_parabolic", "E", "i", "A", orbit.is_parabolic),
    Fn("orbit::OrbitalElements::is_hyperbolic", "falak_orbital_elements_is_hyperbolic", "E", "i", "A", orbit.is_hyperbolic),
    Fn("kepler::orbital_period", "falak_orbital_period", "ff", "!f", "B", kepler.orbital_period),
    Fn("kepler::mean_motion", "falak_mean_motion", "ff", "!f", "B", kepler.mean_motion),
    Fn("kepler::vis_viva", "falak_vis_viva", "fff", "!f", "B", kepler.vis_viva),
    Fn("kepler::solve_kepler_elliptic", "falak_solve_kepler_elliptic", "ff", "!f", "D", kepler.solve_kepler_elliptic),
    Fn("kepler::solve_kepler_hyperbolic", "falak_solve_kepler_hyperbolic", "ff", "!f", "D", kepler.solve_kepler_hyperbolic),
    Fn("kepler::x_minus_sin", "_falak_x_minus_sin", "f", "f", "C", kepler.x_minus_sin),
    Fn("kepler::sinh_minus_x", "_falak_sinh_minus_x", "f", "f", "C", kepler.sinh_minus_x),
    Fn("kepler::eccentric_to_true_anomaly", "falak_eccentric_to_true_anomaly", "ff", "f", "C", kepler.eccentric_to_true_anomaly),
    Fn("kepler::true_to_eccentric_anomaly", "falak_true_to_eccentric_anomaly", "ff", "f", "C", kepler.true_to_eccentric_anomaly),
    Fn("kepler::eccentric_to_mean_anomaly", "falak_eccentric_to_mean_anomaly", "ff", "f", "C", kepler.eccentric_to_mean_anomaly),
    Fn("kepler::mean_to_true_anomaly", "falak_mean_to_true_anomaly", "ff", "!f", "D", kepler.mean_to_true_anomaly),
    Fn("kepler::true_to_mean_anomaly", "falak_true_to_mean_anomaly", "ff", "f", "C", kepler.true_to_mean_anomaly),
    Fn("kepler::hyperbolic_to_true_anomaly", "falak_hyperbolic_to_true_anomaly", "ff", "f", "C", kepler.hyperbolic_to_true_anomaly),
    Fn("kepler::true_to_hyperbolic_anomaly", "falak_true_to_hyperbolic_anomaly", "ff", "f", "C", kepler.true_to_hyperbolic_anomaly),
    Fn("kepler::radius_at_true_anomaly", "falak_radius_at_true_anomaly", "fff", "f", "C", kepler.radius_at_true_anomaly),
    Fn("kepler::elements_to_state", "falak_elements_to_state", "Ef", "!ffffff", "C", kepler.elements_to_state),
    Fn("kepler::state_to_elements", "falak_state_to_elements", "Sf", "!ffffff", "C", kepler.state_to_elements),
    Fn("frame::perifocal_to_eci", "falak_perifocal_to_eci", "Vfff", ">fff", "C", frame.perifocal_to_eci),
    Fn("frame::eci_to_perifocal", "falak_eci_to_perifocal", "Vfff", ">fff", "C", frame.eci_to_perifocal),
    Fn("frame::eci_to_ecef", "falak_eci_to_ecef", "Vf", ">fff", "C", frame.eci_to_ecef),
    Fn("frame::ecef_to_eci", "falak_ecef_to_eci", "Vf", ">fff", "C", frame.ecef_to_eci),
    Fn("frame::inertial_to_rotating", "falak_inertial_to_rotating", "Vf", ">fff", "C", frame.inertial_to_rotating),
    Fn("frame::rotating_to_inertial", "falak_rotating_to_inertial", "Vf", ">fff", "C", frame.rotating_to_inertial),
    Fn("frame::ecef_to_geodetic", "falak_ecef_to_geodetic", "V", "!fff", "D", frame.ecef_to_geodetic),
    Fn("frame::geodetic_to_ecef", "falak_geodetic_to_ecef", "G", ">fff", "C", frame.geodetic_to_ecef),
    Fn("frame::precession_angles", "falak_precession_angles", "f", "=fff", "B", frame.precession_angles),
    Fn("frame::precess_j2000_to_date", "falak_precess_j2000_to_date", "Vf", ">fff", "C", frame.precess_j2000_to_date),
    Fn("frame::precess_date_to_j2000", "falak_precess_date_to_j2000", "Vf", ">fff", "C", frame.precess_date_to_j2000),
    Fn("frame::nutation", "falak_nutation", "f", "=ff", "C", frame.nutation),
    Fn("frame::nutation_iau1980", "falak_nutation_iau1980", "f", "=ff", "C", frame.nutation_iau1980),
    Fn("frame::mean_obliquity", "falak_mean_obliquity", "f", "f", "B", frame.mean_obliquity),
    Fn("frame::true_obliquity", "falak_true_obliquity", "f", "f", "C", frame.true_obliquity),
    Fn("frame::equation_of_equinoxes", "falak_equation_of_equinoxes", "f", "f", "C", frame.equation_of_equinoxes),
    Fn("ephemeris::calendar_to_jd", "falak_calendar_to_jd", "iif", "!f", "B", ephemeris.calendar_to_jd),
    Fn("ephemeris::jd_to_calendar", "falak_jd_to_calendar", "f", "=iif", "B", ephemeris.jd_to_calendar),
    Fn("ephemeris::jd_to_mjd", "falak_jd_to_mjd", "f", "f", "B", ephemeris.jd_to_mjd),
    Fn("ephemeris::mjd_to_jd", "falak_mjd_to_jd", "f", "f", "B", ephemeris.mjd_to_jd),
    Fn("ephemeris::unix_to_jd", "falak_unix_to_jd", "f", "f", "B", ephemeris.unix_to_jd),
    Fn("ephemeris::jd_to_unix", "falak_jd_to_unix", "f", "f", "B", ephemeris.jd_to_unix),
    Fn("ephemeris::julian_centuries_since_j2000", "falak_julian_centuries_since_j2000", "f", "f", "B", ephemeris.julian_centuries_since_j2000),
    Fn("ephemeris::gmst", "falak_gmst", "f", "f", "B", ephemeris.gmst),
    Fn("ephemeris::day_of_year", "falak_day_of_year", "iii", "!i", "A", ephemeris.day_of_year),
    Fn("ephemeris::planetary_position", "falak_planetary_position", "if", "!fff", "D", lambda k, jd: ephemeris.planetary_position(ephemeris.PLANETS[k], jd)),
    Fn("ephemeris::ecliptic_to_cartesian", "falak_ecliptic_to_cartesian", "P", ">fff", "C", ephemeris.ecliptic_to_cartesian),
    Fn("ephemeris::lunar_position", "falak_lunar_position", "f", ">fff", "C", ephemeris.lunar_position),
    Fn("ephemeris::lunar_to_cartesian_metres", "falak_lunar_to_cartesian_metres", "L", ">fff", "C", ephemeris.lunar_to_cartesian_metres),
    Fn("ephemeris::rise_transit_set", "falak_rise_transit_set", "ffffff", "!ooo", "C", ephemeris.rise_transit_set),
    Fn("ephemeris::eclipse_cylindrical", "falak_eclipse_cylindrical", "VVf", ">sf", "B", ephemeris.eclipse_cylindrical),
    Fn("ephemeris::eclipse_conical", "falak_eclipse_conical", "VVff", ">sf", "C", ephemeris.eclipse_conical),
    Fn("ephemeris::overlap_fraction", "_falak_overlap_fraction", "fff", "f", "C", ephemeris.overlap_fraction),
    Fn("perturbation::j2_acceleration", "falak_j2_acceleration", "Vfff", ">fff", "B", perturbation.j2_acceleration),
    Fn("perturbation::j2_secular_rates", "falak_j2_secular_rates", "ffffff", "!ff", "C", perturbation.j2_secular_rates),
    Fn("perturbation::j3_acceleration", "falak_j3_acceleration", "Vfff", ">fff", "B", perturbation.j3_acceleration),
    Fn("perturbation::drag_acceleration", "falak_drag_acceleration", "VVA", ">fff", "C", perturbation.drag_acceleration),
    Fn("perturbation::atmosphere_relative_velocity", "falak_atmosphere_relative_velocity", "VVf", ">fff", "B", perturbation.atmosphere_relative_velocity),
    Fn("perturbation::srp_acceleration", "falak_srp_acceleration", "VVff", ">fff", "B", perturbation.srp_acceleration),
    Fn("perturbation::third_body_acceleration", "falak_third_body_acceleration", "VVf", ">fff", "B", perturbation.third_body_acceleration),
    Fn("cr3bp::lagrange_points", "falak_cr3bp_lagrange_points", "f", "!" + "f" * 15, "D", cr3bp.lagrange_points),
    Fn("cr3bp::jacobi_constant", "falak_cr3bp_jacobi_constant", "Yf", "f", "B", cr3bp.jacobi_constant),
    Fn("cr3bp::pseudo_potential", "falak_cr3bp_pseudo_potential", "ffff", "f", "B", cr3bp.pseudo_potential),
    Fn("cr3bp::zero_velocity_value", "falak_cr3bp_zero_velocity_value", "ffff", "f", "B", cr3bp.zero_velocity_value),
    Fn("cr3bp::equations_of_motion", "falak_cr3bp_equations_of_motion", "Yf", ">ffffff", "B", cr3bp.equations_of_motion),
    Fn("cr3bp::collinear_force", "_falak_collinear_force", "ff", "f", "B", cr3bp.collinear_force),
    Fn("cr3bp::collinear_force_derivative", "_falak_collinear_force_derivative", "ff", "f", "B", cr3bp.collinear_force_derivative),
    Fn("maneuver::ImpulsiveBurn::new", "falak_impulsive_burn_new", "fff", ">ffff", "B", lambda p, n, r: (p, n, r, maneuver.burn_magnitude(p, n, r))),
    Fn("maneuver::ImpulsiveBurn::prograde", "falak_impulsive_burn_prograde", "f", ">ffff", "B", lambda x: (x, 0.0, 0.0, maneuver.burn_magnitude(x, 0.0, 0.0))),
    Fn("maneuver::ImpulsiveBurn::retrograde", "falak_impulsive_burn_retrograde", "f", ">ffff", "B", lambda x: (-abs(x), 0.0, 0.0, maneuver.burn_magnitude(-abs(x), 0.0, 0.0))),
    Fn("maneuver::ImpulsiveBurn::normal", "falak_impulsive_burn_normal", "f", ">ffff", "B", lambda x: (0.0, x, 0.0, maneuver.burn_magnitude(0.0, x, 0.0))),
    Fn("maneuver::ImpulsiveBurn::radial", "falak_impulsive_burn_radial", "f", ">ffff", "B", lambda x: (0.0, 0.0, x, maneuver.burn_magnitude(0.0, 0.0, x))),
    Fn("maneuver::propellant_mass_fraction", "falak_propellant_mass_fraction", "ff", "!f", "C", maneuver.propellant_mass_fraction),
    Fn("maneuver::max_delta_v", "falak_max_delta_v", "ff", "!f", "C", maneuver.max_delta_v),
    Fn("maneuver::escape_delta_v", "falak_escape_delta_v", "fff", "!f", "B", maneuver.escape_delta_v),
    Fn("maneuver::capture_delta_v", "falak_capture_delta_v", "fff", "!f", "B", maneuver.capture_delta_v),
    Fn("maneuver::oberth_factor", "falak_oberth_factor", "ff", "f", "B", maneuver.oberth_factor),
    Fn("maneuver::low_thrust_spiral", "falak_low_thrust_spiral", "ffff", "!fffff", "B", maneuver.low_thrust_spiral),
    Fn("maneuver::edelbaum_delta_v", "falak_edelbaum_delta_v", "ffff", "!f", "C", maneuver.edelbaum_delta_v),
    Fn("transfer::hohmann", "falak_hohmann", "fff", "!fffff", "B", transfer.hohmann),
    Fn("transfer::bi_elliptic", "falak_bi_elliptic", "ffff", "!ffffff", "B", transfer.bi_elliptic),
    Fn("transfer::plane_change", "falak_plane_change", "ff", "!ff", "C", transfer.plane_change),
    Fn("transfer::phasing", "falak_phasing", "fffi", "!ff", "C", transfer.phasing),
    Fn("transfer::combined_maneuver", "falak_combined_maneuver", "ffff", "!fffffffff", "C", transfer.combined_maneuver),
    Fn("transfer::combined_maneuver_optimal", "falak_combined_maneuver_optimal", "ffff", "!fffffffff", "D", transfer.combined_maneuver_optimal),
    Fn("transfer::rotation_delta_v_derivs", "_falak_rotation_delta_v_derivs", "fff", "=fff", "C", transfer.rotation_delta_v_derivs),
    Fn("transfer::lambert", "falak_lambert", "VVffi", "!ffffff", "D", lambda a, b, t, m, way: transfer.lambert(a, b, t, m, bool(way))),
    Fn("transfer::lambert_multi_rev", "falak_lambert_multi_rev", "VVffii", "!i" + "f" * 12, "D", lambda a, b, t, m, way, n: transfer.lambert_multi_rev(a, b, t, m, bool(way), n)),
    Fn("transfer::lambert_min_time_of_flight", "falak_lambert_min_time_of_flight", "VVfii", "!f", "D", lambda a, b, m, way, n: transfer.lambert_min_time_of_flight(a, b, m, bool(way), n)),
    Fn("propagate::kepler", "falak_propagate_kepler", "Eff", "!ffffff", "D", propagate.kepler),
    Fn("propagate::kepler_to_state", "falak_propagate_kepler_to_state", "Eff", "!ffffff", "D", propagate.kepler_to_state),
    Fn("propagate::MeanElements::new", "falak_mean_elements_new", "ffffff", "!ffffff", "A", propagate.mean_elements_new),
    Fn("propagate::osculating_to_mean", "falak_propagate_osculating_to_mean", "Efff", "!ffffff", "C", propagate.osculating_to_mean),
    Fn("propagate::osculating_to_mean_brouwer", "falak_propagate_osculating_to_mean_brouwer", "Efff", "!ffffff", "C", propagate.osculating_to_mean_brouwer),
    Fn("propagate::mean_to_osculating", "falak_propagate_mean_to_osculating", "Mfff", "!ffffff", "D", propagate.mean_to_osculating),
    Fn("propagate::propagate_mean_elements", "falak_propagate_mean_elements", "Mffff", "!ffffff", "C", propagate.propagate_mean_elements),
    Fn("propagate::brouwer_lyddane_map", "_falak_brouwer_map", "ffffffffffi", ">ffffff", "C", lambda *v: propagate.brouwer_lyddane_map(*v[:10], bool(v[10]))),
    Fn("bridge::stellar_mass_to_mu", "falak_stellar_mass_to_mu", "f", "f", "B", bridge.stellar_mass_to_mu),
    Fn("bridge::luminosity_to_habitable_zone_au", "falak_luminosity_to_habitable_zone_au", "f", "f", "B", bridge.luminosity_to_habitable_zone_au),
    Fn("bridge::orbital_to_gravity_force", "falak_orbital_to_gravity_force", "Vff", "f", "B", bridge.orbital_to_gravity_force),
    Fn("bridge::escape_energy_deficit", "falak_escape_energy_deficit", "fff", "f", "B", bridge.escape_energy_deficit),
    Fn("bridge::solar_distance_to_insolation", "falak_solar_distance_to_insolation", "fff", "f", "C", bridge.solar_distance_to_insolation),
    Fn("bridge::eccentricity_to_climate_variation", "falak_eccentricity_to_climate_variation", "f", "f", "B", bridge.eccentricity_to_climate_variation),
    Fn("bridge::stellar_luminosity", "falak_stellar_luminosity", "ff", "f", "C", bridge.stellar_luminosity),
    Fn("bridge::temperature_to_mass_kg", "falak_temperature_to_mass_kg", "f", "f", "C", bridge.temperature_to_mass_kg),
    Fn("bridge::orbital_to_gravity_force_vector", "falak_orbital_to_gravity_force_vector", "Vff", ">fff", "B", bridge.orbital_to_gravity_force_vector),
    Fn("bridge::specific_orbital_energy", "falak_specific_orbital_energy", "fff", "f", "B", bridge.specific_orbital_energy),
    Fn("bridge::orbital_distance_extremes_au", "falak_orbital_distance_extremes_au", "ff", "=ff", "B", bridge.orbital_distance_extremes_au),
    Fn("bridge::obliquity_forcing", "falak_obliquity_forcing", "f", "f", "C", bridge.obliquity_forcing),
    Fn("bridge::precession_period_years", "falak_precession_period_years", "ff", "f", "B", bridge.precession_period_years),
]
RECORDS = {"E": (6, orbit.OrbitalElements), "S": (6, lambda *c: T.SV(c)), "V": (3, lambda *c: c), "G": (3, frame.Geodetic),
           "P": (3, ephemeris.PlanetaryPosition), "L": (3, ephemeris.LunarPosition), "A": (6, perturbation.AtmosphereParams), "Y": (6, lambda *c: c), "M": (6, propagate.MeanElements)}          # a record argument: its cells, and the model's type


# ── arguments ───────────────────────────────────────────────────────────────────────────────────────────────────────

NAN, INF, PI, TAU = math.nan, math.inf, math.pi, 2 * math.pi


def about(x):
    """x and the doubles on either side."""
    return [math.nextafter(x, -INF), x, math.nextafter(x, INF)]


WILD = [NAN, INF, -INF, 5e-324, 1.7976931348623157e308, -1.7976931348623157e308]
ECC = [0.0, -0.0, -0.1, 0.5, *about(1e-10), *about(1.0 - 1e-10), *about(1.0), *about(1.0 + 1e-10), 2.0, 1e10, NAN, INF]
ANGLE = [0.0, -0.0, 5e-324, 1e-300, -1e-60, 1e-40, 1e-27, -1e-15, 1e-9, *about(PI / 2), *about(PI), *about(-PI), *about(TAU), -1e-20, -1.0, 2 * TAU, 3 * PI, -5 * PI, 1e6, 1e15, 1e300, NAN, INF, -INF]
CONIC = [(7e6, 0.1), (7e6, 0.0), (-2e7, 1.5), (14e6, 1.0), (-7e6, 0.1), (2e7, 1.5), (-14e6, 1.0), (0.0, 0.5), (0.0, 1.0), (0.0, 1.5), (7e6, -0.1),
         (1.4e17, 1.0 - 5e-11), (-1.4e17, 1.0 + 5e-11), *((7e6, e) for e in about(1e-10)), (7e6, math.nextafter(1.0, 0.0)), (-7e6, math.nextafter(1.0, 2.0))]


def elements_edges():
    out = [(a, e, 0.5, 1.0, 0.5, 0.8) for a, e in CONIC]
    out += [(7e6, 0.1, i, 1.0, 0.5, 0.8) for i in (0.0, -0.0, 5e-324, -5e-324, -0.1, PI / 2, *about(PI), 4.0)]
    for e in (1.0, math.nextafter(1.0, 2.0), 1.5, 2.0, 100.0):                  # the asymptotes, on both sides
        for nu in (*about(math.acos(-1.0 / e)), *about(-math.acos(-1.0 / e)), PI, -PI, TAU, 3.0):
            out.append((7e6 if e == 1.0 else -7e6, e, 0.5, 1.0, 0.5, nu))
    for k in range(6):                                                           # each element a NaN or an infinity, the first named
        for x in (NAN, INF, -INF):
            out.append(tuple(x if j == k else v for j, v in enumerate((7e6, 0.1, 0.5, 1.0, 0.5, 0.8))))
    return out + [(7e6, NAN, 0.5, INF, 0.5, -INF)]


EDGES = {
    "orbit::OrbitalElements::new": elements_edges(),
    "kepler::orbital_period": [*itertools.product([7e6, 0.0, -0.0, -1.0, *WILD, 1e-200, 1e150], [3.986004418e14, 0.0, -1.0, *WILD])],
    "kepler::vis_viva": [*itertools.product([7e6, 2e7, *about(1.4e7), 0.0, -1.0, NAN, INF, 5e-324], [7e6, -7e6, 0.0, -0.0, NAN, INF, 5e-324], [3.986004418e14, 0.0, NAN])],
    # then four where the solver's step tolerance decides, which one sample in 15,000 shows
    "kepler::solve_kepler_elliptic": [*itertools.product(ANGLE, ECC), (0.033250356995358894, 0.9999996712018726), (0.03455567432493611, 0.9997216381067122),
                                      (3.14159265358694, 1.0131503688779555e-11), (3.141592653626529, 3.7030098612987316e-11)],
    "kepler::solve_kepler_hyperbolic": [*itertools.product([*ANGLE, -1e6, 709.0, 1e17, 1.7976931348623157e308], ECC)],
    "kepler::x_minus_sin": [(x,) for x in (*about(0.5), *about(-0.5), 0.0, -0.0, 5e-324, 1e-110, 1e-100, PI, 1e300, NAN, INF, -INF)],
    "kepler::eccentric_to_true_anomaly": [*itertools.product(ANGLE, ECC)],
    "kepler::radius_at_true_anomaly": [*itertools.product([7e6, -7e6, 0.0, INF], ECC, [0.0, *about(PI), 1.0, 2.0, NAN, INF])],
}
MU = 3.986004418e14


def state_edges():
    """States on both sides of every threshold of state_to_elements, at every orientation that has a convention, and what it refuses."""
    out = []
    for e in (0.0, 0.9e-10, 1.1e-10, 0.1, 1.0 - 1.1e-10, 1.0 - 0.9e-10, 1.0, 1.0 + 0.9e-10, 1.0 + 1.1e-10, 1.5):
        for i in (0.0, 0.9e-12, 1.1e-12, 0.5, PI / 2, PI - 1.1e-12, PI - 0.9e-12, PI):
            for raan, argp, nu in ((0.0, 0.0, 0.0), (1.0, 4.0, 2.0), (4.0, 1.0, -0.7)):
                a = 7e6 if e == 1.0 else 7e6 / (1.0 - e)
                s = kepler.elements_to_state(orbit.OrbitalElements(a, e, i, raan, argp, nu), MU)
                out.append((*s.position, *s.velocity, MU))
    good = (7e6, 1e5, -2e5, 10.0, 7500.0, 300.0)
    out += [tuple(x if j == k else v for j, v in enumerate((*good, MU))) for k in range(7) for x in (NAN, INF, -INF)]
    out += [(*good, 0.0), (*good, -1.0), (0.0, 0.0, 0.0, 1.0, 2.0, 3.0, MU), (1e-31, 0.0, 0.0, 0.0, 1.0, 0.0, MU), (2e-30, 0.0, 0.0, 0.0, 1.0, 0.0, MU)]
    out += [(7e6, 0.0, 0.0, 1000.0, 0.0, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 0.0, 0.0, MU), (7e6, 0.0, 0.0, 1000.0, 1e-11, 0.0, MU), (7e6, 0.0, 0.0, 1000.0, 2e-11, 0.0, MU)]
    out += [(1e200, 0.0, 0.0, 0.0, 1e200, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 1e150, 0.0, MU), (7e6, 0.0, 0.0, 0.0, 1e160, 1e160, 1e-300), (1e-20, 0.0, 0.0, 0.0, 1e-20, 0.0, 1e300)]
    # sizes at which the energy underflows: the a it gives is an infinity, or of the other kind of orbit than e says
    out += [(x, 0.0, 0.0, 0.0, vy, 0.0, mu) for x, vy, mu in (
        (3.87556565058738e+95, 3.439390467863417e-163, 1.525198077456249e-229), (2.8416541715551046e+94, 6.124401305713543e-163, 4.791582976142641e-231),
        (1.1260869022147235e+100, 4.944286922251503e-162, 1.3816733386648215e-223), (1.766535501656474e+116, 2.5009898700644097e-162, 5.408399605231998e-208))]
    # escape speed to the last bit, where the energy's sign and e's disagree (1.0.1's regression)
    return out + [(-27200434.69954179, 30393822.385673143, 0.0, -3788.3544363823057, -2278.910278183557, 0.0, MU)]


ASYMPTOTE = ((10.52906270510444, 1.6659149090819014), (9.301195759169275, 1.6785175946762985), (1.0265089428867356, 2.913837136730227))     # 1 + e cos ν is 0
EDGES["kepler::elements_to_state"] = [(*v, MU) for v in elements_edges()] + [(-7e6, e, 0.5, 1.0, 0.5, nu, MU) for e, nu in ASYMPTOTE] + [(7e6, 0.1, 0.5, 1.0, 0.5, 0.8, mu) for mu in (0.0, -1.0, NAN, INF, 5e-324)]
EDGES["kepler::state_to_elements"] = state_edges()
EDGES["kepler::mean_motion"] = EDGES["kepler::orbital_period"]
EDGES["kepler::mean_to_true_anomaly"] = EDGES["kepler::solve_kepler_elliptic"][::3]
EDGES["kepler::sinh_minus_x"] = EDGES["kepler::x_minus_sin"] + [(x,) for x in (*about(710.4758600739439), 5.0)]
for _n in ("true_to_eccentric", "eccentric_to_mean", "true_to_mean", "hyperbolic_to_true", "true_to_hyperbolic"):
    EDGES[f"kepler::{_n}_anomaly"] = EDGES["kepler::eccentric_to_true_anomaly"][::2]
VECTORS = [(7e6, 0.0, 0.0), (0.0, 7e6, 0.0), (0.0, 0.0, 7e6), (-7e6, 3e6, 1e6), (0.0, 0.0, 0.0), (-0.0, 0.0, -0.0), (1e300, -1e300, 1.0), (5e-324, 1.0, -5e-324),
           (NAN, 1.0, 2.0), (1.0, INF, 2.0)]
DATES = [2451545.0, *about(2451545.0), 0.0, 2400000.5 + 53736.0, 2446895.5, 2415020.0, 2488070.0, 2451545.0 + 36525.0, 1e7, -1e6, 1e15, 1e300, NAN, INF, -INF]
POLE = 6356752.314245179
EDGES |= {
    **{f"frame::{n}": [(*v, a, i, w) for v in VECTORS for a, i, w in ((0.0, 0.0, 0.0), (0.0, PI / 2, 0.0), (1.2, 0.8, 0.5), (-0.0, PI, TAU), (NAN, 0.8, 0.5), (1.2, INF, 0.5))]
       for n in ("perifocal_to_eci", "eci_to_perifocal")},
    **{f"frame::{n}": [(*v, a) for v in VECTORS for a in (0.0, -0.0, PI / 2, PI, TAU, 1.5, 1e6, NAN, INF)]
       for n in ("eci_to_ecef", "ecef_to_eci", "inertial_to_rotating", "rotating_to_inertial")},
    **{f"frame::{n}": [(d,) for d in DATES] for n in ("precession_angles", "nutation", "nutation_iau1980", "mean_obliquity", "true_obliquity", "equation_of_equinoxes")},
    **{f"frame::{n}": [(*v, d) for v in VECTORS for d in (2451545.0, 2462088.69, 1e7, NAN)] for n in ("precess_j2000_to_date", "precess_date_to_j2000")},
    "frame::ecef_to_geodetic": [*VECTORS, (6378137.0, 0.0, 0.0), (-6378137.0, 0.0, 0.0), (-6378137.0, -0.0, 0.0), (0.0, 0.0, POLE), (0.0, 0.0, -POLE), (1e-31, 0.0, 1e-31),
                                (1e-31, 0.0, 1.1e-30), *((x, 0.0, 0.0) for x in about(1e-30)), *((0.0, 0.0, z) for z in about(-1e-30)), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 1.0, 1.0),
                                (42000.0, 0.0, 1e-3), (42000.0, 0.0, 100.0), (100.0, 0.0, 42000.0), (1e200, 1.0, 1.0), (1.0, 2.0, NAN), (1.0, 2.0, -INF),
                                *((10.0 ** k, 0.0, s * POLE) for k in range(-12, 5) for s in (1.0, -1.0)), *((6378137.0, 0.0, 10.0 ** k) for k in range(-12, 5, 2))],
    "frame::geodetic_to_ecef": [(la, lo, h) for la in (0.0, -0.0, PI / 2, -PI / 2, 0.7, NAN) for lo in (0.0, PI, -1.3, INF) for h in (0.0, 35786e3, -7e6, INF)],
}
SUN, EARTH_R, SUN_R, AU = (1.495978707e11, 0.0, 0.0), 6378137.0, 6.957e8, 1.495978707e11
SHADOW = [(x, y, 0.0) for x in (-6778137.0, 6778137.0, -1.5e9, -42164e3, 0.0, -0.0) for y in (0.0, 6378137.0 * 1.001, *about(6378137.0), 6.4e6, 6.35e6, 1e7)]
SHADOW += [(0.0, 0.0, 6356752.3), (-6368137.0, 0.0, 0.0), (6368137.0, 0.0, 0.0), SUN, (NAN, 0.0, 0.0), (1e-11, 0.0, 0.0), (INF, 0.0, 0.0), (1e200, 1e200, 0.0)]


def touching():
    """Eclipses whose discs touch to the last bit: from within at the umbra's edge and the annulus's, and from without. For satellites along a line, the
    body's radius is sought among the f64s about the one that the sines give."""
    norm = lambda v: sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    out = []
    for sun_radius, name, aim, touch in ((SUN_R, "umbra", lambda sep, q: sep + q, lambda sep, b, q: sep == b - q),
                                         (30 * SUN_R, "annulus", lambda sep, q: q - sep, lambda sep, b, q: sep == q - b),
                                         (SUN_R, "outside", lambda sep, q: sep - q, lambda sep, b, q: sep == b + q)):
        for k in range(40):
            p = (-4.2e7, 5.5e6 + 1e4 * k, 1.0e6)
            s = tuple(a - b for a, b in zip(SUN, p))
            cross = (p[1] * SUN[2] - p[2] * SUN[1], p[2] * SUN[0] - p[0] * SUN[2], p[0] * SUN[1] - p[1] * SUN[0])
            sep, q = atan2(norm(cross), -(p[0] * s[0] + p[1] * s[1] + p[2] * s[2])), asin(sun_radius / norm(s))
            r = norm(p) * math.sin(aim(sep, q))
            hit = [x for x in (r + n * math.ulp(r) for n in range(-40, 41)) if touch(sep, asin(x / norm(p)), q)]
            if hit:
                out.append((*p, *SUN, hit[0], sun_radius))
                break
        else:
            raise ValueError(f"no discs that touch: {name}")
    return out


EDGES |= {
    "ephemeris::calendar_to_jd": [(6767, m, d + 1.0 / (d + 2.0)) for m in range(1, 13) for d in range(1, 28)] + [(y, m, d) for y in (1582, 1581, 1583, 2024, 2000, 1900, 333, 0, -1, -4712, -4716, -584, 2 ** 31 - 1, -2 ** 31)
                                  for m, d in ((10, 4.0), (10, 14.999999), (10, 15.0), (9, 30.0), (11, 1.0), (1, 1.5), (2, 29.0), (3, 1.0), (12, 31.0))]
                                 + [(2024, m, 1.0) for m in (0, 13, -1, 2 ** 32)] + [(y, 1, 1.0) for y in (2 ** 31, -2 ** 31 - 1)] + [(2024, 1, x) for x in (NAN, INF, -INF, 0.0, 1e300, -5.5)],
    "ephemeris::jd_to_calendar": [(d,) for d in (*DATES, *about(2299160.5), 2299159.5, 2299161.5, 1842713.0, 0.0, -0.5, *about(59.5), 2460310.5, 5373484.5, -1.0, 1e12)],
    **{f"ephemeris::{n}": [(d,) for d in DATES] for n in ("jd_to_mjd", "mjd_to_jd", "unix_to_jd", "jd_to_unix", "julian_centuries_since_j2000", "lunar_position")},
    "ephemeris::gmst": [(d,) for d in (*DATES, *about(2451544.5), *about(2460389.5), -0.5, 2451645.25)],
    "ephemeris::day_of_year": [(y, m, d) for y in (2024, 2023, 1900, 2000, 0, -4, -1, -400) for m in range(1, 13) for d in (0, 1, 28, 29, 30, 31, 32)]
                              + [(2024, m, 1) for m in (0, 13, -1)] + [(2024, 1, -1), (2024, 1, 2 ** 32), (2 ** 31, 2, 29), (-2 ** 31 - 1, 2, 29), (-2 ** 31, 2, 29)],
    "ephemeris::planetary_position": [(k, d) for k in range(6) for d in (2451545.0, 2448976.5, 2378496.5, 2469807.5, 0.0, 1e8, -1e8, 1e300, NAN, INF)],
    **{f"ephemeris::{n}": [(lo, la, r) for lo in (0.0, PI, 1.5, NAN) for la in (0.0, -0.0, PI / 2, -0.1, INF) for r in (1.0, 0.0, 384400.0)]
       for n in ("ecliptic_to_cartesian", "lunar_to_cartesian_metres")},
    "ephemeris::rise_transit_set": [(2460389.5, ra, dec, lat, lon, h) for ra, lon in ((0.0, 0.0), (2.83, 2.4)) for dec in (0.0, 0.35, -0.0043633, PI / 2, -PI / 2, 1.4, -1.4)
                                    for lat in (0.0, 0.899, PI / 2, -PI / 2, 1.22) for h in (0.0, -0.009890199094634533, PI / 2, -PI / 2, 0.0174533)]
                                   + [tuple(x if j == k else v for j, v in enumerate((2460389.5, 1.0, 0.3, 0.5, 0.1, 0.0))) for k in range(6) for x in (NAN, INF)],
    "ephemeris::eclipse_cylindrical": [(*v, *s, r) for v in SHADOW for s, r in ((SUN, EARTH_R), ((0.0, 0.0, 0.0), EARTH_R), ((1e-11, 0.0, 0.0), EARTH_R), (SUN, 0.0), (SUN, NAN))],
    "ephemeris::eclipse_conical": [(*v, *s, r, q) for v in SHADOW for s, r, q in ((SUN, EARTH_R, SUN_R), ((0.0, 0.0, 0.0), EARTH_R, SUN_R), (SUN, 0.0, SUN_R),
                                                                                (SUN, 6.9e6, SUN_R), (SUN, EARTH_R, 1e12), (SUN, EARTH_R, NAN))]
                                  + [(*SUN, *SUN, 1e12, SUN_R), (1.0, 0.0, 0.0, 1.00000000001, 0.0, 0.0, 2.0, SUN_R), (1.0, 0.0, 0.0, 1.000000001, 0.0, 0.0, 2.0, 1e-12)]
                                  + touching(),
    "ephemeris::overlap_fraction": [(d, a, b) for a, b in ((1.0, 0.5), (0.5, 1.0), (1.0, 1.0), (0.00465, 0.00465), (1.1, 0.0046), (0.004, 0.0046))
                                    for d in (0.0, *about(abs(a - b)), a, b, (a + b) / 2, *about(a + b), a + b + 1.0, NAN)],
}


def root_of(power, bound):
    """The f64s about the length whose `power` is the bound: a threshold on a product of lengths, on both sides."""
    x = bound ** (1.0 / power)
    return [x * (1.0 + k * 2.0 ** -52) for k in (-4, -2, -1, 0, 1, 2, 4)]


def lands_on(power, bound):
    """[a place (x, y, 0) whose length to this power is the bound to the last bit, by the threshold's own products], or [] where no r² is: the fifth power of
    J2 steps over 1e-30."""
    of = {2: lambda q: q, 5: lambda q: q * q * math.sqrt(q), 7: lambda q: q * q * q * math.sqrt(q)}[power]
    near = bound ** (2.0 / power)
    for q in (near + n * math.ulp(near) for n in range(-50, 51)):
        if of(q) != bound:
            continue
        for k in range(1, 4000):
            y = math.sqrt(q) * k / 8000.0
            x = math.sqrt(q - y * y)
            for x in (x + n * math.ulp(x) for n in range(-8, 9)):
                if x * x + y * y == q:
                    return [(x, y, 0.0)]
    return []


def each_wild(args, wild=(NAN, INF, -INF)):
    """The arguments with each one in turn replaced by what no formula makes."""
    return [tuple(x if j == k else v for j, v in enumerate(args)) for k in range(len(args)) for x in wild]


ON_AXES = [(0.0, 0.0, 0.0), (-0.0, 0.0, -0.0), (7e6, 0.0, 0.0), (0.0, 7e6, 0.0), (0.0, 0.0, 7e6), (0.0, 0.0, -7e6), (-7e6, -0.0, 0.0), (4e6, 3e6, 4.5e6), (1e-200, 0.0, 0.0), (1e200, 1.0, 1.0)]
AIR = (2.2, 0.01, 1.225, 0.0, 8500.0, EARTH_R)
EM, MOON_AT = 0.012150585, (384400e3, 0.0, 0.0)
ZONAL = lambda power, j: ([(*p, 3.986004418e14, j, EARTH_R) for p in ON_AXES] + [(x, 0.0, 0.0, 3.986004418e14, j, EARTH_R) for x in root_of(power, 1e-30)]
                          + [(0.0, 0.0, x, 3.986004418e14, j, EARTH_R) for x in root_of(power, 1e-30)] + each_wild((7e6, 1e5, 2e6, 3.986004418e14, j, EARTH_R)) + [(*p, 3.986004418e14, j, EARTH_R) for p in lands_on(power, 1e-30)])
MU_EDGES = [5e-324, 1e-300, 1e-100, 1e-60, 1e-46, 1e-45, 1e-44, 3e-43, 1e-42, 1e-39, 1e-36, 1e-30, 1e-24, 1e-20, 1e-16, 1e-15, 1e-12, 1e-10, 3.003467e-6, EM, 0.1, *about(0.5)]
SYNODIC = [(x, y, 0.0) for x in (0.5, 0.0, -EM, 1.0 - EM, *about(1.0 - EM), -1.005, 0.4878) for y in (0.0, -0.0, 0.3, -0.3, 0.8660254037844386)] + [(0.5, 0.2, 0.1), (1e200, 0.0, 0.0)]
EDGES |= {
    "perturbation::j2_acceleration": ZONAL(5, 1.08263e-3),
    "perturbation::j3_acceleration": ZONAL(7, -2.5327e-6),
    "perturbation::j2_secular_rates": [(a, e, i, m, 1.08263e-3, EARTH_R) for a, e, m in ((7e6, 0.01, 4e14), *((7e6, x, 4e14) for x in ECC), *((x, 0.1, 4e14) for x in (*about(0.0), -1.0, 1e-200, 1e200)),
                                                                                          *((7e6, 0.1, x) for x in (*about(0.0), -1.0)), (5e-324, math.nextafter(1.0, 0.0), 4e14))
                                       for i in (0.0, 1.1065, PI / 2, PI)] + each_wild((7e6, 0.1, 0.9, 4e14, 1e-3, EARTH_R)) + [(-7e6, 1.5, 0.9, -1.0, 1e-3, EARTH_R), (-7e6, 0.5, 0.9, -1.0, 1e-3, EARTH_R)],
    "perturbation::drag_acceleration": [(*p, *v, *air) for p in (*ON_AXES, *((x, 0.0, 0.0) for x in about(EARTH_R)), (6778137.0, 0.0, 0.0)) for v in ((0.0, 7700.0, 0.0), (0.0, 0.0, 0.0), (-5000.0, 3000.0, 1.0))
                                        for air in (AIR, (2.2, 0.01, 1e-11, 4e5, 6e4, EARTH_R))]
                                       + [(6778137.0, 0.0, 0.0, 0.0, 7700.0, 0.0, 2.2, 0.01, 1.0, 0.0, h, EARTH_R) for h in (0.0, -0.0, -1.0, 5e-324, 1.0, 1e300)]
                                       + [(6778137.0, 0.0, 0.0, 0.0, x, 0.0, *AIR) for x in (*about(1e-30), 1e-170, 1e200)] + [(EARTH_R, 0.0, 0.0, 0.0, 7700.0, 0.0, 2.2, 0.01, 1.0, 1e9, 1e3, EARTH_R)]
                                       + each_wild((6778137.0, 1.0, 2.0, 3.0, 7700.0, 4.0, *AIR)),
    "perturbation::atmosphere_relative_velocity": [(*p, *v, w) for p in ON_AXES for v in ((0.0, 7700.0, 0.0), (-0.0, 0.0, -0.0)) for w in (7.292115855306587e-5, 0.0, -1.0)] + each_wild((7e6, 1.0, 2.0, 3.0, 7700.0, 4.0, 1e-4)),
    "perturbation::srp_acceleration": [(*p, *s, 1.5, 0.01) for p in (*ON_AXES, SUN) for s in (SUN, (0.0, 0.0, 0.0), (2.0 * AU, 0.0, 0.0))] + [(0.0, 0.0, 0.0, x, 0.0, 0.0, 1.5, 0.01) for x in about(1e-10)]
                                      + each_wild((7e6, 1.0, 2.0, *SUN, 1.5, 0.01)),
    "perturbation::third_body_acceleration": [(*p, *s, 4.9028e12) for p in (*ON_AXES, MOON_AT, (384400001.0, 2.0, 3.0)) for s in (MOON_AT, SUN, (0.0, 0.0, 0.0), (1e-11, 0.0, 0.0), (7e6, 0.0, 0.0))]
                                             + [(1.0, 0.0, 0.0, 1.0, x, 0.0, 4.9028e12) for x in about(1e-10)] + [(1.0, 0.0, 0.0, 0.0, x, 0.0, 4.9028e12) for x in about(1e-10)]
                                             + [(1048575.9999999994, 0.0, 0.0, 1048575.9999999999, 0.0, 0.0, 4.9e12), (268435455.99999994, 1.0, 0.0, 268435455.99999997, 1.0, 0.0, 4.9e12)]
                                             + each_wild((7e6, 1.0, 2.0, *MOON_AT, 4.9028e12)),
    "cr3bp::lagrange_points": [(m,) for m in (*MU_EDGES, 0.0, -0.0, -0.1, 0.6, 1.0, *WILD)],
    **{f"cr3bp::{n}": [(*p, m) for p in SYNODIC for m in (EM, 0.0, 0.5, 1.0)] + each_wild((0.5, 0.1, 0.2, EM)) for n in ("pseudo_potential", "zero_velocity_value")},
    **{f"cr3bp::{n}": [(*p, *v, EM) for p in SYNODIC for v in ((0.0, 0.0, 0.0), (0.0, 0.3, -0.0), (-1.0, 2.0, 3.0))] + each_wild((0.5, 0.1, 0.2, 0.3, 0.4, 0.5, EM)) for n in ("jacobi_constant", "equations_of_motion")},
    **{f"cr3bp::{n}": [(x, m) for m in (EM, 1e-12, 0.5) for c in (-m, 1.0 - m) for x in (c, *about(c), *(c + s * k * 1e-16 for s in (1, -1) for k in (5, 8, 9, 10, 11, 12, 15, 20)))]
       + [(0.5, EM), (-1.005, EM), (0.0, 0.5), (NAN, EM), (INF, EM), (0.5, NAN)] for n in ("collinear_force", "collinear_force_derivative")},
    **{f"bridge::{n}": [(x,) for x in (0.0, -0.0, -1.0, 1.0, *WILD, *more)] for n, more in (
        ("stellar_mass_to_mu", (1.989e30, 5.972e24)), ("luminosity_to_habitable_zone_au", (3.828e26, 1e20)), ("temperature_to_mass_kg", (5772.0, 5778.0, 1e5)),
        ("eccentricity_to_climate_variation", (*about(0.99), 0.5, 0.0167, 2.0)), ("obliquity_forcing", (23.44, 90.0, 180.0, 360.0, 23.5)))},
    "bridge::orbital_to_gravity_force": [(*p, 5.972e24, 1.0) for p in ON_AXES] + [(x, 0.0, 0.0, 5.972e24, 1.0) for x in root_of(2, 1e-20)] + [(*p, 5.972e24, 1.0) for p in lands_on(2, 1e-20)] + each_wild((7e6, 1.0, 2.0, 5.972e24, 1.0)),
    "bridge::orbital_to_gravity_force_vector": [(*p, 5.972e24, 1.0) for p in ON_AXES] + [(x, 0.0, 0.0, 5.972e24, 1.0) for x in root_of(2, 1e-20)] + [(*p, 5.972e24, 1.0) for p in lands_on(2, 1e-20)] + each_wild((7e6, 1.0, 2.0, 5.972e24, 1.0)),
    **{f"bridge::{n}": [(7700.0, 3.986e14, r) for r in (6.671e6, *about(0.0), -1.0, 1e300)] + [(0.0, 3.986e14, 7e6), (11000.0, 3.986e14, 6.671e6), (1.0, -1.0, 7e6), (1.4e154, 3.986e14, 7e6)] + each_wild((7700.0, 3.986e14, 7e6))
       for n in ("escape_energy_deficit", "specific_orbital_energy")},
    "bridge::solar_distance_to_insolation": [(d, t, s) for d in (1.0, 0.387, *about(0.0), -1.0, 1e-170, 1e170) for t in (23.44, 0.0, 90.0, -23.44) for s in (0.0, PI / 2, PI)] + each_wild((1.0, 23.44, 1.0)),
    "bridge::stellar_luminosity": [(r, t) for r in (6.957e8, *about(0.0), -1.0) for t in (5772.0, *about(0.0), -1.0, 1e90)] + each_wild((6.957e8, 5772.0)),
    "bridge::orbital_distance_extremes_au": [(a, e) for a in (1.0, -1.0, 0.0, -0.0, 5.2) for e in (*ECC, 0.0167, 1.5)] + each_wild((1.0, 0.1)),
    "bridge::precession_period_years": [(a, b) for a in (112000.0, *about(0.0), -1.0, 1e300) for b in (25770.0, *about(0.0), -1.0)] + each_wild((112000.0, 25770.0)),
}
RADII = [(6.778e6, 42164e3), (42164e3, 6.778e6), (7e6, 7e6), (7e6, 7000001.0), (7000001.0, 7e6), *((7e6, x) for x in about(7e6)), (1e-200, 1e200), (1e200, 1e-200), (5e-324, 7e6)]
SIGNS = (*about(0.0), -0.0, -1.0)
EDGES |= {
    "maneuver::ImpulsiveBurn::new": [(3.0, 4.0, 0.0), (0.0, -0.0, 0.0), (-1.0, 2.0, -2.0), (1e200, 0.0, 0.0), (1e-200, 0.0, 0.0)] + each_wild((100.0, -50.0, 25.0)),
    **{f"maneuver::ImpulsiveBurn::{n}": [(x,) for x in (100.0, -100.0, 0.0, -0.0, 1e-170, 1e170, *WILD)] for n in ("prograde", "retrograde", "normal", "radial")},
    "maneuver::propellant_mass_fraction": [(v, i) for v in (3000.0, 1e-5, 1e300, *SIGNS) for i in (300.0, *SIGNS)] + each_wild((3000.0, 300.0)) + [(NAN, NAN), (-1.0, NAN)],
    "maneuver::max_delta_v": [(f, i) for f in (0.5, 1e-12, *about(1.0), 2.0, *SIGNS) for i in (350.0, *SIGNS)] + each_wild((0.5, 350.0)) + [(NAN, NAN), (2.0, NAN)],
    **{f"maneuver::{n}": [(r, m, v) for r in (6.671e6, *SIGNS) for m in (3.986004418e14, *SIGNS) for v in (0.0, 3000.0, -0.0, -1.0, 5e-324)] + [(6.671e6, 3.986004418e14, 1e200)]
       + each_wild((6.671e6, 3.986004418e14, 3000.0)) + [(NAN, NAN, NAN), (1.0, NAN, NAN)] for n in ("escape_delta_v", "capture_delta_v")},
    "maneuver::oberth_factor": [(v, d) for v in (7700.0, 0.0, -0.0, -7700.0) for d in (1000.0, -1000.0, *about(1e-30), *about(-1e-30), 0.0, -0.0)] + each_wild((7700.0, 1000.0)),
    "maneuver::low_thrust_spiral": [(a, b, 3.986004418e14, t) for a, b in RADII for t in (1e-4, 1e-2)] + [(a, b, m, t) for a in SIGNS for b in (7e6, -1.0) for m in (4e14, -1.0) for t in (1e-4, -1.0)]
                                   + [(7e6, 42e6, m, t) for m in SIGNS for t in (1e-4, *SIGNS)] + [(1e300, 1e301, 1e-100, 1e-4), (1.0, 2.0, 5e-324, 1e-4)] + each_wild((7e6, 42e6, 4e14, 1e-4)),
    "maneuver::edelbaum_delta_v": [(a, b, d, 3.986004418e14) for a, b in RADII for d in (0.0, -0.0, 1e-9, 0.4974188, *about(2.0), 2.5, -0.1)]
                                  + [(a, b, d, m) for a in SIGNS for b in (7e6, -1.0) for d in (0.5, -1.0) for m in (4e14, -1.0)] + [(1e300, 1e301, 0.0, 1e-100)] + each_wild((7e6, 42e6, 0.5, 4e14)),
}
APART = [*RADII[:8], (1.0, 1e15), (1e15, 1.0), (7e8, 4.5e12), (1e-200, 1e200), (7e6, 7e6 * (1.0 + 1e-9))]
TURNS = (0.0, -0.0, 5e-324, 1e-170, 1e-30, 1e-9, 0.0087, 0.4974188368183839, 1.0471975511965976, PI / 2, 2.0943951023931953, 2.9670597283903604, *about(PI)[:2])
NOT_TURNS = (about(PI)[2], 4.0, -5e-324, -0.1, NAN, INF)
MU_E = 3.986004418e14
# From 6671 km: (the other radius, the turn) whose split costs least at a point of the 32-cell grid, the slope there 0 to the last bit. Found by bisecting the radius.
ON_GRID = [(7103555.391824411, 0.8726646259971648), (9774112.616632758, 0.8726646259971648), (7682407.777905468, 1.2217304763960306), (19902729.87969275, 1.2217304763960306),
           (9003167.284966296, 1.5707963267948966), (10677995.791825136, 1.7453292519943295), (26299679.432878308, 1.7453292519943295), (8857288.482458636, 2.0943951023931953)]
COMBINED = ([(a, b, d, MU_E) for a, b in APART for d in TURNS] + [(6.671e6, 42164e3, d, MU_E) for d in NOT_TURNS] + [(x, 42164e3, 0.5, MU_E) for x in SIGNS] + [(6.671e6, x, 0.5, MU_E) for x in SIGNS]
            + [(6.671e6, 42164e3, 0.5, x) for x in SIGNS] + each_wild((6.671e6, 42164e3, 0.5, MU_E)) + [(-1.0, NAN, 4.0, 0.0), (6.671e6, 42164e3, 4.0, 0.0)])
EDGES |= {
    "transfer::hohmann": [(a, b, MU_E) for a, b in APART] + [(1e110, 2e110, MU_E), (5e-324, 5e-324, MU_E)] + [(a, b, m) for a in SIGNS for b in (7e6, -1.0) for m in (MU_E, -1.0)] + [(7e6, b, MU_E) for b in SIGNS]
                         + [(7e6, 42e6, m) for m in SIGNS] + each_wild((7e6, 42e6, MU_E)),
    "transfer::bi_elliptic": [(a, b, max(a, b) * k, MU_E) for a, b in APART for k in (2.0, 1.0 + 2.0 ** -52, 1.0, 0.5, 1e4)] + [(1e-200, 1e-200, 1e200, MU_E), (2.5e-182, 2.5e-182, 5e-182, 1e73), (7e6, 8e6, 7.5e6, MU_E)]
                             + [(a, b, 1e8, MU_E) for a in SIGNS for b in (7e6, -1.0)] + [(7e6, 42e6, x, MU_E) for x in SIGNS] + [(7e6, 42e6, 1e8, m) for m in SIGNS] + each_wild((7e6, 42e6, 1e8, MU_E)),
    "transfer::plane_change": [(v, d) for v in (7700.0, 1e-300, *SIGNS) for d in (*TURNS, *NOT_TURNS)] + each_wild((7700.0, 0.5)),
    "transfer::phasing": [(7e6, MU_E, f, n) for n in (1, 2, 100, 4294967295) for f in (0.0, -0.0, PI / 4, 1e-12, -1e-12, 5e-324, 4.0, 4.0492, 4.0614, 4.0617, 4.0668, 4.1888, 2 * PI, 6.9813, -6.9813, 8.0, -1e6, 1e300)]
                         + [(7e6, MU_E, f, n) for a, n in ((4.061743838100403, 1), (8.123487676200806, 2)) for f in about(a)]            # the other apsis at the centre to the bit
                         + [(7e6, MU_E, 0.5, n) for n in (0, -1, 4294967296, 2 ** 62)] + [(x, MU_E, 0.5, 1) for x in (*SIGNS, 1e200, 1e-200)] + [(7e6, x, 0.5, 1) for x in (*SIGNS, 1e300)]
                         + [(*a, 1) for a in each_wild((7e6, MU_E, 0.5))] + [(NAN, -1.0, NAN, 0), (7e6, MU_E, NAN, 0)],
    "transfer::combined_maneuver": COMBINED,
    "transfer::combined_maneuver_optimal": COMBINED + [(6.671e6, b, d, MU_E) for b, d in ON_GRID],
    "transfer::rotation_delta_v_derivs": [(d, ab, a) for d in (0.0, 100.0, -100.0) for ab in (5.5e7, 0.0) for a in (0.0, -0.0, 1e-200, 1e-9, 0.5, PI / 2, PI)] + each_wild((100.0, 5.5e7, 0.5)),
}


def planar(r, deg):
    return (r * math.cos(math.radians(deg)), r * math.sin(math.radians(deg)), 0.0)


def far_apart(rng):
    """Two positions as no mission has them: radii up to 1e8 times apart, or an angle down to the collinear limit."""
    p = T.vec(rng, 1e3, 1e13)
    k, angle = T.lg(rng, 1e-8, 1e8), rng.choice((rng.uniform(0.05, 3.09), T.lg(rng, 1.1e-8, 0.1), PI - T.lg(rng, 1.1e-8, 0.1)))
    u = T.direction(rng)
    d, m = sum(a * b for a, b in zip(p, u)) / sum(a * a for a in p), math.dist(p, (0, 0, 0))
    w = [a - d * b for a, b in zip(u, p)]
    s = math.dist(w, (0, 0, 0))
    return (*p, *(k * (math.cos(angle) * a + math.sin(angle) * b * m / s) for a, b in zip(p, w)))


# (r₁, r₂, time, μ, prograde) far past any mission's, one for each way that Lambert's problem is refused: found by a search of random f64s of every size.
PAST = [(7.759461124768795e+85, 0.0, 0.0, -3.201609576987658e+84, 2.506869579082193e+79, 0.0, 2.9507925735824396e+16, 7.635132210973301e+224, 0),
       (1.5910812165979517e+148, 0.0, 0.0, -6.214888272546587e+159, 3.682886512118682e+156, 0.0, 5.430577940220691e+112, 0.0017520840929594697, 0),
       (1.3878617068713834e-08, 0.0, 0.0, 9.886726158561342e-12, 1.7122426881515614e-12, 0.0, 372502458.5707704, 2.684360880800131e-28, 1),
       (1.8326283155930013e+125, 0.0, 0.0, 2.8443305311218715e+131, 1.981858942979834e+125, 0.0, 9.576852212265215e-92, 8.721658367085441e+250, 0),
       (16579819939343.434, 0.0, 0.0, -3129.811143306043, 0.1749089440382748, 0.0, 5.402236361891389e-76, 1.3500243380125327e+186, 0),
       (8.985185679583488e+87, 0.0, 0.0, 1.5974480445379523e+81, 8.777644208376487e+79, 0.0, 5.662497787453019e+268, 1.9096647234589615e-279, 1),
       (4.600992244716757e+22, 0.0, 0.0, -15049669791424.941, 3515134630467.205, 0.0, 2.244025713727749e+286, 4.620332088918399e-295, 0),
       (1.3427978615171596e+58, 0.0, 0.0, -2.6013305349787805e+61, 1.0619302682234374e+56, 0.0, 2.832058402776822e+289, 5.179267481775511e-266, 1),
       (6.095485796429691e+139, 0.0, 0.0, 5.332160596506509e+137, 2.1775619923830745e+137, 0.0, 6.943480733479311e+294, 6.393081288118889e+174, 1),
       (8.571535489111363e+19, 0.0, 0.0, 1.2521187299483048e+20, 3941557597128.257, 0.0, 3.09537490217309e+135, 3.076758100229566e+163, 1),
       (3.966638144374978e+129, 0.0, 0.0, -1.147621189476874e+131, 1.1869766838398124e+131, 0.0, 6.125336633524225e+268, 3.436798485749182e-145, 1),
       (5.665720912353361e+61, 0.0, 0.0, 4.024563150090106e+63, 1.0870413861001111e+64, 0.0, 8.345413598427724e-188, 7.591521639896967e+192, 1),
       (1.1247659021205084e+65, 0.0, 0.0, 3.390767562847821e+60, 1.7332715397159622e+60, 0.0, 4.9672200181542074e+221, 9.315352022053306e-251, 0),
       (2.4308275751139927e+41, 0.0, 0.0, -5.21285164362271e+29, 6.757209427040217e+29, 0.0, 3.917493215210881e+143, 3.0458219322204033e-274, 0),
       (9.378779757268927e+88, 0.0, 0.0, -1.8362557180853081e+92, 5.249256190775572e+84, 0.0, 1.1786236833722764e+295, 2.1951308310765757e+31, 1),
       (5.058927493043674e-08, 0.0, 0.0, 7.781517886153204e-08, 5.049539431541777e-08, 0.0, 8.823639021866618e-162, 7.643782325207761e+298, 1)]


# Problems that land on a comparison to the last bit. Found by searches that ran the model with the comparison changed, until the answer was another.
# The solver passes a z where y is 0; the time is that of z = -4, -16 or -64, which the long way's bracket tries; and velocities that are infinite, with no NaN among them.
LANDS = [(1428517.125031941, 0.0, 0.0, 1428380.1012397115, 19785.42119729084, 0.0, 1.666105709857495e-08, 3.986004418e14, 1),
         (8578858.254958017, 0.0, 0.0, 15977541.227516284, 288271.9140255692, 0.0, 3.7794525215357433e-35, 3.986004418e14, 1),
         (3593046.728012972, 0.0, 0.0, 6877244.463274929, 68277.5938398417, 0.0, 3.1724739991702205e-21, 3.986004418e14, 1),
         *((7e6, 0.0, 0.0, 0.0, 7e6, 0.0, t, 1.0, 0) for t in (18259586718.494583, 13203639497.717567, 5612199492.74482)),
         *((7e6, 1e6, -2e6, -3e6, 8e6, 4e6, t, 1.0, 0) for t in (24711873572.41697, 17075484943.892216, 6836448193.240495)),
         *((7e6, 1e6, -2e6, -3e6, 8e6, 4e6, t, 1.7e308, 1) for t in (1e-143, 1e-140))]
# (the second position): from 7000 km on the x axis, three turns the long way, whose least time is in the very middle of the turn.
MIDDLE = [(-172534334.8544027, 158043916.18593007, 0.0), (-37086341.819612004, 13185300.863684628, 0.0)]


def lambert_edges():
    """(for lambert, for lambert_multi_rev, for the least time): the published examples, the sides of every branch, refusals, and problems far past any mission's."""
    rng = random.Random("lambert")
    q1, q2, sun = (7e6, 0.0, 0.0), planar(7e6, 90.0), T.SUN
    period = kepler.orbital_period(7e6, MU_E)
    pairs = [(q1, planar(9e6, 100.0)), (q1, planar(7.5e6, 300.0)), ((7e6, 1e6, -2e6), (-3e6, 8e6, 4e6)), (q1, planar(7e6, 10.0)), (q1, (0.0, 5e6, 5e6)), (q1, planar(7e6, 179.9999)),
             (q1, planar(7e6, 1e-5)), ((0.0, 0.0, 7e6), (9e6, 0.0, 1e6)), ((0.0, 7e6, 1e6), (0.0, -1e6, 8e6)), ((22592145.603, -1599915.239, -19783950.506), (1922067.697, 4054157.051, -8925727.465))]
    single = [(5e6, 1e7, 2.1e6, -14.6e6, 2.5e6, 7e6, 3600.0, 3.986e14, 1), (15945.34e3, 0.0, 0.0, 12214.83899e3, 10249.46731e3, 0.0, 4560.0, 3.986e14, 1),
              *((1e11, 0.0, 0.0, 0.0, 1.5e11, 0.0, d * 86400.0, sun, w) for d in (100.0, 279.0, 280.0, 300.0, 400.0, 1e5) for w in (0, 1))]
    for a, b in pairs:
        for w in (0, 1):
            g = transfer.lambert_geometry(a, b, bool(w))
            flat, middle = transfer.lambert_scaled_tof(g, 0.0)[0] / math.sqrt(MU_E), transfer.turn_tof(g, 1.0, -1, PI / 2)[0] / math.sqrt(MU_E)
            times = [flat, *(flat * (1.0 + s * 10.0 ** -e) for e in (14, 13, 12, 11, 8, 4, 2) for s in (1, -1)), *about(middle), middle * 1.5, flat * 0.5, flat * 0.01, flat * 1e-6, flat * 1e-12, flat * 1e-30, period, 1e9]
            single += [(*a, *b, t, MU_E, w) for t in times]
    many, least = [], []
    for a, b in pairs:
        for w in (0, 1):
            for n in (1, 2, 5, 1000, 4294967295):
                t = transfer.lambert_min_time_of_flight(a, b, MU_E, bool(w), n)
                least.append((*a, *b, MU_E, w, n))
                many += [(*a, *b, t * k, MU_E, w, n) for k in (1.0, 1.0 - 1e-13, 1.0 + 1e-13, 0.999, 1.0 + 1e-9, 1.05, 3.0)]
    for _ in range(150):
        e, mu, w = far_apart(rng), rng.choice((MU_E, sun, T.lg(rng, 1e3, 1e22))), rng.randrange(2)
        size = math.sqrt((0.5 * (math.dist(e[:3], (0, 0, 0)) + math.dist(e[3:], (0, 0, 0)))) ** 3 / mu)
        single += [(*e, size * T.lg(rng, *span), mu, w) for span in ((1e-9, 0.05), (0.05, 30.0), (30.0, 1e8))]
        n = int(T.lg(rng, 1.0, 4294967295.0))
        try:
            t = transfer.lambert_min_time_of_flight(e[:3], e[3:], mu, bool(w), n)
        except FalakError:
            continue
        least.append((*e, mu, w, n))
        many.append((*e, t * (1.0 + T.lg(rng, 1e-15, 1e6)), mu, w, n))
    single += PAST + LANDS
    for b in MIDDLE:
        least.append((*q1, *b, MU_E, 0, 3))
        many += [(*q1, *b, transfer.lambert_min_time_of_flight(q1, b, MU_E, False, 3) * k, MU_E, 0, 3) for k in (1.0, 1.0 + 1e-9, 1.01, 2.0)]
    many += [(*a, n) for a in PAST for n in (1, 7, 4294967295)]
    least += [(*a[:6], *a[7:], 3) for a in PAST]
    none = [(0.0, 0.0, 0.0), (1e-11, 0.0, 0.0), (14e6, 0.0, 0.0), (-7e6, 0.0, 0.0), (7e6, 0.0, 0.0), (7e6, 0.069, 0.0), (7e6, 0.071, 0.0), (1e154, 1e154, 0.0), (1e200, 0.0, 1e200)]
    wild1, wild2 = each_wild((*q1, *q2, 1500.0, MU_E)), each_wild((*q1, *q2, MU_E))
    single += [(*a, *b, 1500.0, MU_E, w) for v in none for a, b in ((q1, v), (v, q1)) for w in (0, 1)] + [(*q1, *q2, t, MU_E, 1) for t in SIGNS] + [(*q1, *q2, 1500.0, m, 1) for m in (*SIGNS, 1e-300, 1e300)]
    single += [(*a, 1) for a in wild1] + [(*q1, *q2, 1500.0, MU_E, w) for w in (2, -1)]
    many += [(*q1, *v, 1e5, MU_E, 1, 1) for v in none] + [(*q1, *q2, 1e5, MU_E, 1, n) for n in (0, -1, 4294967296)] + [(*q1, *q2, t, MU_E, 1, 1) for t in SIGNS] + [(*q1, *q2, 1e5, m, 1, 1) for m in SIGNS] + [(*a, 1, 1) for a in wild1]
    least += [(*q1, *v, MU_E, 0, 2) for v in none] + [(*q1, *q2, MU_E, 1, n) for n in (0, -1, 4294967296)] + [(*q1, *q2, m, 1, 1) for m in SIGNS] + [(*a, 1, 1) for a in wild2]
    return single, many, least


EDGES |= dict(zip(("transfer::lambert", "transfer::lambert_multi_rev", "transfer::lambert_min_time_of_flight"), lambert_edges()))
ELLIPSE = (7e6, 0.1, 0.5, 1.0, 0.5)
for _n in ("kepler", "kepler_to_state"):
    EDGES[f"propagate::{_n}"] = ([(*ELLIPSE, nu, MU_E, t) for nu in ANGLE for t in (0.0, -0.0, 1000.0, -1000.0)] + [(7e6, e, *ELLIPSE[2:], nu, MU_E, t) for e in ECC for nu, t in ((0.0, 0.0), (1.0, 100.0), (-1e-9, 1e-7), (3.0, -1e5))]
                                 + [(*ELLIPSE, 1.0, MU_E, t) for t in (*WILD, 1e12, 1e17, 1e300, 5e-320)] + [(7e6, 0.1, i, 1.0, 0.5, 1.0, MU_E, 10.0) for i in (0.0, -0.0, -5e-324, *about(PI), -0.1)]
                                 + [(a, 0.1, 0.5, 1.0, 0.5, 1.0, MU_E, 10.0) for a in (*SIGNS, 1e-200, 1e200)] + [(*ELLIPSE, 1.0, m, 10.0) for m in (*SIGNS, 1e300)] + each_wild((*ELLIPSE, 1.0, MU_E, 10.0))
                                 + [(-7e6, 1.5, *ELLIPSE[2:], 0.5, MU_E, 10.0), (-7e6, NAN, 4.0, 1.0, 0.5, 1.0, -1.0, INF), (-7e6, 0.1, 4.0, 1.0, 0.5, 1.0, -1.0, 1.0), (7e6, 0.1, 4.0, 1.0, 0.5, 1.0, -1.0, 1.0)])
J2, TILTS = 1.0826261738522225e-3, (0.0, -0.0, 5e-324, 1e-9, 0.5, *about(PI / 2), 2.5, *about(PI), -0.1, 4.0)


def band_edges():
    """Inclinations on either side of both edges of both critical bands, for an orbit of a = 7e6, e = 0.01, to the f64."""
    gamma2p = 0.5 * J2 * (EARTH_R / 7e6) ** 2 / (1.0 - 0.01 ** 2) ** 2
    half = math.sqrt(100.0 * gamma2p)
    at = [math.acos(s * math.sqrt((1.0 + t * half) / 5.0)) for s in (1, -1) for t in (1, -1)]
    return [x + k * math.ulp(x) for x in at for k in (-6, -3, -2, -1, 0, 1, 2, 3, 6)] + [math.acos(math.sqrt(0.2)), PI - math.acos(math.sqrt(0.2))]


MEAN, BODY_ARGS = (7e6, 0.01, 0.9, 1.0, 0.5, 2.0), (MU_E, J2, EARTH_R)
MEANS = ([(*MEAN, *c) for c in each_wild(BODY_ARGS)] + [(*c, *BODY_ARGS) for c in each_wild(MEAN)] + [(7e6, e, *MEAN[2:], *BODY_ARGS) for e in (*ECC, 0.95, 0.99, 0.9999)] + [(a, *MEAN[1:], *BODY_ARGS) for a in (*SIGNS, 1e-200, 1e200)]
         + [(7e6, e, i, 1.0, 0.5, 2.0, *BODY_ARGS) for e in (0.0, 0.01, 0.3) for i in (*TILTS, *band_edges())] + [(*MEAN, m, J2, r) for m, r in ((0.0, EARTH_R), (-1.0, EARTH_R), (MU_E, 0.0), (MU_E, -1.0), (5e-324, EARTH_R), (MU_E, 5e-324))]
         + [(*MEAN, MU_E, j, EARTH_R) for j in (0.0, -0.0, 5e-324, -J2, 0.1, -0.1, 1.0, -1.0, 1e3, 1e300, -1e300)] + [(7e6, e, i, o, w, n, *BODY_ARGS) for e, i in ((0.1, 0.5), (0.0, 0.0), (0.99, 2.0)) for o, w, n in itertools.product((0.0, -1e-12, 40.0, PI, -PI), (0.0, -1e-12, -40.0), (0.0, -1e-12, 1e-12, -40.0, PI, -PI))]
         + [(1e7, 0.0, i, 1.0, 0.5, 2.0, MU_E, j, 1e7) for j in about(0.02) for i in (0.0, PI / 2, 0.3)]                                                    # γ₂' on its bound, and beside it 1 − 5cos²i on the band's
         + [(-1.0, NAN, 4.0, 1.0, 0.5, 2.0, -1.0, INF, -1.0), (-1.0, 1.5, 4.0, 1.0, 0.5, 2.0, -1.0, J2, -1.0), (-1.0, 0.5, 4.0, 1.0, 0.5, 2.0, MU_E, J2, EARTH_R), (-1.0, 1.5, 4.0, 1.0, 0.5, 2.0, MU_E, J2, EARTH_R)])
for _n in ("osculating_to_mean", "osculating_to_mean_brouwer", "mean_to_osculating"):
    EDGES[f"propagate::{_n}"] = MEANS
# An axis that the maps take past the largest f64. (No f64 is an inclination where 1 − 5cos²i is 0 to the bit: they are too far apart there.)
MEANS += [(1.79e308, 0.0, PI / 2, 1.0, w, 0.0, MU_E, 0.02, 1.79e308) for w in (0.0, PI / 2)]
for _n, _w in (("osculating_to_mean", PI / 2), ("osculating_to_mean_brouwer", PI / 2), ("mean_to_osculating", 0.0)):
    _make = orbit.OrbitalElements if _n[0] == "o" else propagate.MeanElements
    try:
        getattr(propagate, _n)(_make(1.79e308, 0.0, PI / 2, 1.0, _w, 0.0), MU_E, 0.02, 1.79e308)
        raise ValueError(f"{_n}: the axis does not overflow")
    except FalakError as e:
        assert "=inf" in str(e), (_n, str(e))
EDGES["propagate::propagate_mean_elements"] = [(*a, t) for a in MEANS[::2] for t in (0.0, 1e4)] + [(*MEAN, *BODY_ARGS, t) for t in (*WILD, -0.0, -1e-9, -1e7, 1e12)]
EDGES["propagate::MeanElements::new"] = [a[:6] for a in MEANS]
EDGES["propagate::brouwer_lyddane_map"] = [(*a[:5], 0.3, 0.25, *a[7:], s, k) for a in MEANS[60:200] for s, k in ((1.0, 0), (-1.0, 1))]
SAMPLES = {c.name: c.sample for c in T.CASES}


def with_mu(r):
    """Elements for Brouwer's maps as the truth gate draws them, with the Earth's μ."""
    v = T.mean_args(r)
    return (*v[:6], MU_E, *v[6:])


def strong(r):
    """The same with a J2 up to a thousand times the Earth's, of either sign: the maps' terms and refusals at sizes that show."""
    v = with_mu(r)
    return (*v[:7], T.sgn(r) * T.lg(r, 1e-4, 1.0), v[8]) if r.random() < 0.4 else v


SAMPLES |= {f"propagate.{n}": strong for n in ("osculating_to_mean", "osculating_to_mean_brouwer", "mean_to_osculating")}
SAMPLES["propagate.MeanElements.new"] = lambda r: T.mean_args(r)[:6]
SAMPLES["propagate.brouwer_lyddane_map"] = lambda r: (lambda v: (*v[:5], *propagate.anomalies_from_true(v[5], v[1]), *v[7:], r.choice((1.0, -1.0)), r.randrange(2)))(strong(r))
SAMPLES["propagate.kepler"] = SAMPLES["propagate.kepler_to_state"]
SAMPLES["transfer.lambert"] = lambda r: (lambda a: (*a[:8], int(a[8])))(T.lambert_args(r))
SAMPLES["transfer.lambert_multi_rev"] = lambda r: (lambda a: (*a[:8], int(a[8]), a[9]))(T.multi_args(r))
SAMPLES["transfer.lambert_min_time_of_flight"] = lambda r: (lambda a: (*a[:6], a[7], int(a[8]), a[9]))(T.multi_args(r))
SAMPLES["transfer.rotation_delta_v_derivs"] = lambda r: (T.sgn(r) * T.lg(r, 1e-6, 1e4), T.lg(r, 1.0, 1e9), T.bend(r))
SAMPLES["maneuver.ImpulsiveBurn.new"] = SAMPLES["maneuver.ImpulsiveBurn.magnitude"]
SAMPLES |= {f"maneuver.ImpulsiveBurn.{n}": lambda r: (T.sgn(r) * T.lg(r, 1e-3, 1e5),) for n in ("prograde", "retrograde", "normal", "radial")}
SAMPLES["maneuver.capture_delta_v"] = SAMPLES["maneuver.escape_delta_v"]
SAMPLES["cr3bp.collinear_force_derivative"] = SAMPLES["cr3bp.collinear_force"]
SAMPLES |= {f"ephemeris.{n}": lambda r: (T.jd(r),) for n in ("jd_to_mjd", "jd_to_unix", "julian_centuries_since_j2000")}
SAMPLES |= {"ephemeris.mjd_to_jd": lambda r: (r.uniform(-1e5, 1e5),), "ephemeris.unix_to_jd": lambda r: (r.uniform(-1e11, 1e11),),
            "ephemeris.day_of_year": lambda r: (r.randrange(-3000, 3000), r.randrange(1, 13), r.randrange(1, 32)),
            "ephemeris.overlap_fraction": lambda r: (lambda a, b: (r.uniform(abs(a - b), a + b), a, b))(r.uniform(0.001, 1.5), r.uniform(0.001, 1.5))}
SAMPLES["ephemeris.eclipse_cylindrical"] = lambda r: T.eclipse_args(r)[:7]


def sample(fn, rng):
    """One set of flat arguments as the truth gate draws them."""
    if fn.rust == "orbit::OrbitalElements::new":
        return T.any_conic(rng)
    if fn.ins == "E":
        return T.any_conic(rng)
    return SAMPLES[fn.rust.replace("::", ".")](rng)


# ── rows ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def call(fn, flat):
    """The model's answer to flat arguments, as a list of cells."""
    args, k = [], 0
    for kind in fn.ins:
        width, make = RECORDS.get(kind, (1, None))
        args.append(make(*flat[k:k + width]) if make else flat[k])
        k += width
    assert k == len(flat), (fn.rust, flat)
    return spread(fn.model(*args))


def spread(x):
    return [c for y in x for c in spread(y)] if isinstance(x, (tuple, list)) else [x]


def token(kind, x):
    if kind == "o":
        return G.NONE if x is None else G.f(x)
    return G.i(x) if kind == "i" else G.e("EclipseState", x) if kind == "s" else G.f(x)


def total_order(x):
    """A key that orders f64s as Rust's total_cmp does."""
    b = struct.unpack("<q", struct.pack("<d", x))[0]
    return b ^ 0x7FFFFFFFFFFFFFFF if b < 0 else b


def plans(m):
    """What takes a list. A plan of burns added at these times: which burn, by the order they came in, stands where, and the time from the first to the last. And the
    sum of magnitudes, of a slice and of a plan, from Rust's -0.0 on."""
    rng = random.Random("plans")
    pool = [0.0, -0.0, 100.0, 200.0, 200.0, -50.0, 5e-324, INF, -INF, NAN, 1e300]
    lists = [[], [NAN], [100.0, 200.0, 300.0, NAN, 50.0, 200.0], [1.0] * 9, [0.0, -0.0, 0.0, -0.0], [float(k) for k in range(20)], [float(-k) for k in range(20)]]
    lists += [[rng.choice(pool) if rng.random() < 0.6 else rng.uniform(0.0, 1e6) for _ in range(rng.randrange(1, 25))] for _ in range(60)]
    for times in lists:
        order = []
        for k, t in enumerate(times):
            order.insert(sum(total_order(times[j]) <= total_order(t) for j in order), k)
        last = times[order[-1]] - times[order[0]] if order else 0.0
        m.row("maneuver::ManeuverPlan::add_burn", "A", [G.f(t) for t in times], [*(G.i(k) for k in order), G.f(last)])
    for sizes in ([], [-0.0], [0.0], [100.0, 200.0, 50.0], [0.1] * 10, [1e16, 1.0, -1e16], [NAN, 1.0], [INF, -INF], *([rng.lognormvariate(3, 4) for _ in range(rng.randrange(1, 40))] for _ in range(40))):
        total = maneuver.total_delta_v(sizes)
        m.row("maneuver::total_delta_v", "A", [G.f(x) for x in sizes], [G.f(total), G.f(total)])


def module(name):
    """The golden module of one Rust file."""
    m = G.Module(name)
    for fn in (f for f in FNS if f.rust.split("::")[0] == name):
        rng = random.Random(fn.rust)
        kinds = "".join("f" * RECORDS[k][0] if k in RECORDS else k for k in fn.ins)
        outs = fn.outs.lstrip("!>=")
        edges = EDGES.get(fn.rust) or [a for a in EDGES["orbit::OrbitalElements::new"] if not any(map(math.isnan, a))][:18]
        for flat in [*edges, *(sample(fn, rng) for _ in range(150))]:
            ins = [token(k, x) for k, x in zip(kinds, flat, strict=True)]
            try:
                got = call(fn, flat)
            except FalakError as e:
                if fn.outs[0] != "!":
                    raise
                m.row(fn.rust, fn.cls, ins, error.refusal(e))
                continue
            m.row(fn.rust, fn.cls, ins, [token(k, x) for k, x in zip(outs, got, strict=True)])
    if name == "maneuver":
        plans(m)
    if name == "propagate":
        trajectories.runs(m)
    return m


MODULES = [lambda name=name: module(name) for name in dict.fromkeys(f.rust.split("::")[0] for f in FNS)]


# ── tests/parity_fns.cyr ────────────────────────────────────────────────────────────────────────────────────────────

def parity_fns(mark):
    most = 0                                                                         # the cells that an f64 argument comes from
    for f in FNS:
        k = 0
        for kind in f.ins:
            k += RECORDS.get(kind, (1,))[0]
            most = max(most, k) if kind == "f" else most
    cells = max(sum(2 if c == "o" else 1 for c in f.outs.lstrip("!>=")) for f in FNS)
    lines = [mark, "#", "# The replay's calls of the numeric functions (scripts/oracle/emit/physics.py), for tests/parity.tcyr.", "",
             "# Calls the function that the `n` bytes at `p` name on the row's inputs and records what it gives: 1, or 0 for no such",
             "# function. One that can fail starts with 7.0 in each cell of its output, which a refusal has to leave. One that fills a",
             "# record is called again with that record laid over each argument with the room.",
             "fn _par_fn(p, n, err: *FalakError, text: *FalakBuf): i64 {", f"    var out: f64[{cells}];", "    var kept: f64[24];", "    var in_at = &_par_in_val;", "    var k = 0;",
             f"    while (k < {cells}) {{", "        out[k] = 7.0;", "        k = k + 1;", "    }",
             *(f"    var x{k}: f64 = load64(in_at + {8 * k});" for k in range(most))]
    for f in FNS:
        args, k = [], 0
        for kind in f.ins:
            args.append(f"in_at + {8 * k}" if kind in RECORDS else f"x{k}" if kind == "f" else f"load64(in_at + {8 * k})")
            k += RECORDS.get(kind, (1,))[0]
        lines.append(f'    if (_par_eq(p, n, "{f.rust}") == 1) {{')
        if f.outs[0] in "!>":
            lines.append(f"        var code = {f.port}(&out, {', '.join(args)}{', err' if f.outs[0] == '!' else ''});")
            lines += in_place(f, args, k)
            lines.append(f'        return 1 + _par_got_code(code, &out, "{f.outs[1:]}", err, text);')
        elif f.outs[0] == "=":
            names = [f"y{j}" for j in range(len(f.outs) - 1)]
            lines += [f"        var {', '.join(names)} = {f.port}({', '.join(args)});", "        return 1 + " + " + ".join(f"_par_got(105, {y})" if c == "i" else f"_par_got_f({y})" for y, c in zip(names, f.outs[1:])) + ";"]
        else:
            lines.append(f"        return 1 + {'_par_got(105, ' if f.outs == 'i' else '_par_got_f('}{f.port}({', '.join(args)}));")
        lines.append("    }")
    return "\n".join([y for x in lines for y in wrapped(x)] + ["    return 0;", "}"]) + "\n"


def in_place(f, args, cells):
    """The lines that call it again with its result laid over each record argument that has the room: the same bits, whatever it overwrites."""
    need, over = len(f.outs) - 1, [a for a, kind in zip(args, f.ins) if kind in RECORDS and RECORDS[kind][0] >= len(f.outs) - 1]
    if not over or "o" in f.outs:
        return []
    out = ["        if (code == FALAK_ERR_NONE) {", f"            memcpy(&kept, in_at, {8 * cells});"]
    for a in over:
        out += [f"            {f.port}({a}, {', '.join(args)}{', 0' if f.outs[0] == '!' else ''});", f"            _par_in_place(&out, {a}, {need});",
                f"            memcpy(in_at, &kept, {8 * cells});"]
    return out + ["        }"]


def wrapped(line):
    """A line of code in pieces of at most 120 columns, broken after a comma and indented as `cyrius fmt` has it."""
    if len(line) <= 120:
        return [line]
    cut = line.rindex(", ", 0, 119) + 1
    return [line[:cut], " " * (len(line) - len(line.lstrip()) + 2) + line[cut + 1:]]
