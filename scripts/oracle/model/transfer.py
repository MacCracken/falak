"""transfer.rs: Hohmann, bi-elliptic, phasing and combined maneuvers, and Lambert's problem by universal variables."""
from typing import NamedTuple

import constants as K

from . import kepler
from .num import (EPSILON, FRAC_PI_2, INFINITY, MIN_POSITIVE, NAN, PI, SQRT_2, TAU, abs_, asinh, cbrt, convergence, cos, cosh, div, ensure_finite,
                  finite, invalid, is_finite, math_error, max_, min_, powi, require_all_finite, require_finite, shown, sin, sin_cos, sinh, sqrt)

SPLIT_GRID_CELLS, SPLIT_MAX_ITER = 32, 100
LAMBERT_MAX_ITER, LAMBERT_MAX_EXPANSIONS = 200, 9
LAMBERT_TOL, LAMBERT_TOL_LOOSE, LAMBERT_COLLINEAR_TOL = 1e-12, 1e-6, 1e-8
LAMBERT_MULTI_REV_TOL_LOOSE, LAMBERT_MIN_Z_TOL = 1e-10, 1e-11
LAMBERT_Z_MAX = K.value("LAMBERT_Z_MAX")
C2_SERIES, C3_SERIES, DC2_SERIES, DC3_SERIES = (K.port_numbers(n) for n in ("C2_SERIES", "C3_SERIES", "DC2_SERIES", "DC3_SERIES"))


class HohmannTransfer(NamedTuple):
    delta_v1: float
    delta_v2: float
    total_delta_v: float
    time_of_flight: float
    transfer_sma: float


class BiEllipticTransfer(NamedTuple):
    delta_v1: float
    delta_v2: float
    delta_v3: float
    total_delta_v: float
    time_of_flight: float
    intermediate_radius: float


class PlaneChange(NamedTuple):
    delta_v: float
    delta_inclination: float


class CombinedManeuver(NamedTuple):
    delta_v: float
    separate_delta_v: float
    savings: float
    v_initial: float
    v_final: float
    delta_v1: float
    delta_v2: float
    inclination_change_1: float
    inclination_change_2: float


class LambertSolution(NamedTuple):
    v1: tuple
    v2: tuple


class LambertMultiRev(NamedTuple):
    revolutions: int
    short_period: LambertSolution
    long_period: LambertSolution


def apsis_ratio(r, other):
    """The speed at the apsis r of the ellipse to the apsis `other`, over the circular speed there."""
    return sqrt(2.0 * other / (r + other))


def apsis_gain(v_circ, r, other):
    """That speed less the circular one: v² = v_c²(1 + x) with x = (other − r)/(other + r), so v − v_c = v_c·x/(1 + v/v_c). Nothing nearly
    equal is subtracted but the radii; 1 + x itself loses the digits of a far smaller `other`, so v/v_c is apsis_ratio's."""
    x = (other - r) / (other + r)
    return v_circ * x / (1.0 + apsis_ratio(r, other))


def apsis_speed(v_circ, r, other):
    return v_circ * apsis_ratio(r, other)


@finite("hohmann")
def hohmann(r1, r2, mu):
    validate_positive("hohmann: r1", r1)
    validate_positive("hohmann: r2", r2)
    validate_positive("hohmann: mu", mu)
    transfer_sma = (r1 + r2) / 2.0
    delta_v1 = abs_(apsis_gain(sqrt(mu / r1), r1, r2))
    delta_v2 = abs_(apsis_gain(sqrt(mu / r2), r2, r1))
    total_delta_v = delta_v1 + delta_v2
    time_of_flight = PI * sqrt(transfer_sma * transfer_sma * transfer_sma / mu)
    return HohmannTransfer(delta_v1, delta_v2, total_delta_v, time_of_flight, transfer_sma)


@finite("bi_elliptic")
def bi_elliptic(r1, r2, r_intermediate, mu):
    validate_positive("bi_elliptic: r1", r1)
    validate_positive("bi_elliptic: r2", r2)
    validate_positive("bi_elliptic: r_intermediate", r_intermediate)
    validate_positive("bi_elliptic: mu", mu)
    r_max = max_(r1, r2)
    if r_intermediate <= r_max:
        raise invalid(f"intermediate radius ({shown(r_intermediate)}) must be greater than max(r1, r2) = {shown(r_max)}")
    rb = r_intermediate
    a1 = (r1 + rb) / 2.0
    a2 = (r2 + rb) / 2.0
    delta_v1 = abs_(apsis_gain(sqrt(mu / r1), r1, rb))
    both = apsis_ratio(rb, r1) + apsis_ratio(rb, r2)             # the squares of the two differ by 2rb(r₂ − r₁)/((r₁ + rb)(r₂ + rb))
    gap = abs_((r2 - r1) / (r1 + rb)) * (2.0 * rb / (r2 + rb))
    delta_v2 = sqrt(mu / rb) * gap / both if both > 0.0 else 0.0
    delta_v3 = abs_(apsis_gain(sqrt(mu / r2), r2, rb))
    total_delta_v = delta_v1 + delta_v2 + delta_v3
    tof1 = PI * sqrt(a1 * a1 * a1 / mu)
    tof2 = PI * sqrt(a2 * a2 * a2 / mu)
    return BiEllipticTransfer(delta_v1, delta_v2, delta_v3, total_delta_v, tof1 + tof2, r_intermediate)


@finite("plane_change")
def plane_change(velocity, delta_inclination):
    validate_positive("plane_change: velocity", velocity)
    validate_inclination_change("plane_change: delta_inclination", delta_inclination)
    return PlaneChange(2.0 * velocity * sin(delta_inclination / 2.0), delta_inclination)


@finite("phasing")
def phasing(radius, mu, phase_angle, n_orbits):
    validate_positive("phasing: radius", radius)
    validate_positive("phasing: mu", mu)
    require_finite(phase_angle, "phasing: phase_angle")
    if n_orbits < 1:
        raise invalid("n_orbits must be at least 1")
    if n_orbits >= 2 ** 32:
        raise invalid(f"n_orbits must fit a u32, got {n_orbits}")
    t_orig = kepler.orbital_period(radius, mu)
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
    u = fraction / n                                             # a/r = c² with c³ = 1 − u, and 1 − c = u/(1 + c + c²)
    c = cbrt(1.0 - u)
    x = -u * (1.0 + c) / (c * c * (1.0 + c + c * c))             # v² = v_c²(2 − r/a) = v_c²(1 + x)
    delta_v = abs_(sqrt(mu / radius) * x / (1.0 + sqrt(max_(1.0 + x, 0.0))))      # where the ellipse ends x can round to below −1
    return (delta_v, t_phase)


@finite("combined_maneuver")
def combined_maneuver(r1, r2, delta_inclination, mu):
    validate_positive("combined_maneuver: r1", r1)
    validate_positive("combined_maneuver: r2", r2)
    validate_positive("combined_maneuver: mu", mu)
    validate_inclination_change("combined_maneuver: delta_inclination", delta_inclination)
    return HohmannSpeeds(r1, r2, mu).budget(delta_inclination, 0.0)


@finite("combined_maneuver_optimal")
def combined_maneuver_optimal(r1, r2, delta_inclination, mu):
    validate_positive("combined_maneuver_optimal: r1", r1)
    validate_positive("combined_maneuver_optimal: r2", r2)
    validate_positive("combined_maneuver_optimal: mu", mu)
    validate_inclination_change("combined_maneuver_optimal: delta_inclination", delta_inclination)
    s = HohmannSpeeds(r1, r2, mu)
    return s.budget(delta_inclination, s.optimal_split(delta_inclination))


class HohmannSpeeds:
    """The two burns by where they are: `near` at the smaller radius, the transfer's periapsis, and `far` at the larger. Each is
    (circular speed, transfer speed, transfer less circular). A split is given by the angle turned at the near burn, which is
    the small one; 1.1.0 uses the first burn's, and when that is the far one it keeps the small angle as a difference."""

    def __init__(self, r1, r2, mu):
        self.outward = r2 >= r1
        first, second = self.at(r1, r2, mu), self.at(r2, r1, mu)
        self.near, self.far = (first, second) if self.outward else (second, first)

    @staticmethod
    def at(r, other, mu):
        v_circ = sqrt(mu / r)
        return (v_circ, apsis_speed(v_circ, r, other), apsis_gain(v_circ, r, other))

    @staticmethod
    def burn(end, angle):
        v_circ, v_transfer, gain = end
        return rotation_delta_v(gain, v_circ * v_transfer, angle)

    def budget(self, delta_inclination, near_angle):
        """The maneuver with near_angle of the plane change at the periapsis, against a coplanar Hohmann transfer and a plane
        change at the apoapsis."""
        far_angle = delta_inclination - near_angle
        near_dv, far_dv = self.burn(self.near, near_angle), self.burn(self.far, far_angle)
        separate_dv = abs_(self.near[2]) + abs_(self.far[2]) + 2.0 * self.far[1] * sin(delta_inclination / 2.0)
        savings = max_(self.saving(delta_inclination, near_angle), 0.0)
        if self.outward:
            return CombinedManeuver(near_dv + far_dv, separate_dv, savings, self.near[0], self.far[0], near_dv, far_dv, near_angle, far_angle)
        return CombinedManeuver(near_dv + far_dv, separate_dv, savings, self.far[0], self.near[0], far_dv, near_dv, far_angle, near_angle)

    def saving(self, delta_inclination, near_angle):
        """The separate total less this one's, found without subtracting them: they can agree to the last digit. With the whole
        turn at the apoapsis it is A + 2ts − √(A² + 4t(t + A)s²) = 4tA·s(1 − s)/(their sum), A = v_c − t there, s = sin(Δi/2)."""
        s, c = sin_cos(delta_inclination / 2.0)
        v_circ, v_transfer, gain = self.far
        whole = self.burn(self.far, delta_inclination)
        total = abs_(gain) + 2.0 * v_transfer * s + whole
        saved = 4.0 * v_transfer * abs_(gain) * s * (c * c / (1.0 + s)) / total if total > 0.0 else 0.0
        if near_angle > 0.0:                                     # and what moving near_angle to the periapsis burn saves
            half = sin(0.5 * near_angle)
            moved = div(v_circ * v_transfer * sin(delta_inclination - 0.5 * near_angle), whole + self.burn(self.far, delta_inclination - near_angle))
            spent = div(self.near[0] * self.near[1] * half, self.burn(self.near, near_angle) + abs_(self.near[2]))
            saved += 4.0 * half * (moved - spent)                # a NaN for an angle whose square is 0: then it is not taken
        return saved

    def split_slope(self, delta_inclination, near_angle):
        _, d1, dd1 = rotation_delta_v_derivs(self.near[2], self.near[0] * self.near[1], near_angle)
        _, d2, dd2 = rotation_delta_v_derivs(self.far[2], self.far[0] * self.far[1], delta_inclination - near_angle)
        return (d1 - d2, dd1 + dd2)

    def split_is_convex(self, delta_inclination):
        def ratio(a, b):
            return div(min_(a, b), max_(a, b))
        limit = max_(ratio(self.near[0], self.near[1]), ratio(self.far[1], self.far[0]))
        return cos(delta_inclination) >= limit

    def optimal_split(self, delta_inclination):
        best = 0.0
        most = self.saving(delta_inclination, 0.0)
        other = self.saving(delta_inclination, delta_inclination)
        if other > most:
            best = delta_inclination
            most = other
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
                angle = self.refine_split(delta_inclination, lo, hi)
                saved = self.saving(delta_inclination, angle)
                if saved > most:
                    best = angle
                    most = saved
            lo = hi
            slope_lo = slope_hi
        return best

    def refine_split(self, delta_inclination, lo, hi):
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
            tol = 4.0 * EPSILON * alpha                          # of the angle found, which can be far smaller than Δi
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


def rotation_delta_v(dv, ab, angle):
    """|v_b − v_a| of two velocities an angle apart, from the difference and the product of their speeds."""
    s = sin(0.5 * angle)
    return sqrt(dv * dv + 4.0 * ab * s * s)


def rotation_delta_v_derivs(dv, ab, angle):
    f = rotation_delta_v(dv, ab, angle)
    if f <= 0.0:
        return (0.0, sqrt(ab), 0.0)
    s, c = sin_cos(angle)
    df = ab * s / f
    return (f, df, (ab * c - df * df) / f)


# ── Lambert ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def lambert(r1_vec, r2_vec, tof, mu, prograde):
    require_all_finite(r1_vec, "lambert: r1_vec")
    require_all_finite(r2_vec, "lambert: r2_vec")
    validate_positive("lambert: tof", tof)
    validate_positive("lambert: mu", mu)
    geom = lambert_geometry(r1_vec, r2_vec, prograde)
    target = ensure_finite(sqrt(mu) * tof, "lambert: sqrt(mu) * tof")
    if target > turn_tof(geom, 1.0, -1, FRAC_PI_2)[0]:           # past z = π²: z runs into 4π² there and loses the rest
        u = lambert_turn_branch(geom, 1.0, -1, target, 0.0, FRAC_PI_2, 0.0)
        return velocities_at(r1_vec, r2_vec, geom, *turn_shape(geom, -1, u), mu)
    z = lambert_solve_z(geom, target)
    return lambert_solve_velocities(r1_vec, r2_vec, geom, z, target, mu)


def lambert_geometry(r1_vec, r2_vec, prograde):
    r1 = sqrt(r1_vec[0] * r1_vec[0] + r1_vec[1] * r1_vec[1] + r1_vec[2] * r1_vec[2])
    r2 = sqrt(r2_vec[0] * r2_vec[0] + r2_vec[1] * r2_vec[1] + r2_vec[2] * r2_vec[2])
    if r1 < 1e-10 or r2 < 1e-10:
        raise invalid("position vectors must be non-zero")
    r1_r2 = r1 * r2
    cross = (r1_vec[1] * r2_vec[2] - r1_vec[2] * r2_vec[1], r1_vec[2] * r2_vec[0] - r1_vec[0] * r2_vec[2],
             r1_vec[0] * r2_vec[1] - r1_vec[1] * r2_vec[0])
    cross_norm = sqrt(cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2])
    if not is_finite(r1_r2) or not is_finite(cross_norm):
        raise invalid("position vector magnitudes are too large to represent")
    dot = r1_vec[0] * r2_vec[0] + r1_vec[1] * r2_vec[1] + r1_vec[2] * r2_vec[2]
    sin_theta = cross_norm / r1_r2
    if sin_theta < LAMBERT_COLLINEAR_TOL:
        raise invalid("degenerate transfer geometry: positions are collinear (transfer angle 0° or 180°), so the transfer plane is "
                      "undefined")
    short_way = (cross[2] >= 0.0) == prograde
    geom = LambertGeometry(r1, r2, sin_theta, dot / r1_r2, short_way)
    # The transverse directions at both ends, from r₁ towards r₂: n × r̂ with n along r₁ × r₂.
    geom.t1 = tuple(c / (cross_norm * r1) for c in cross3(cross, r1_vec))
    geom.t2 = tuple(c / (cross_norm * r2) for c in cross3(cross, r2_vec))
    return geom


def cross3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def horner(coeffs, w):
    acc = 0.0
    for c in reversed(coeffs):
        acc = acc * w + c
    return acc


class StumpffTerms(NamedTuple):
    c2: float
    c3: float
    dc2: float
    dc3: float
    q_sin2: float
    q_cos2: float


def stumpff_terms(z):
    if z >= 0.0:
        sq, cq = sin_cos(0.25 * sqrt(z))
    else:
        q = 0.25 * sqrt(-z)
        sq, cq = sinh(q), cosh(q)
    q_sin2 = sq * sq
    q_cos2 = cq * cq
    if abs_(z) < 1.0:
        w = -z
        return StumpffTerms(horner(C2_SERIES, w), horner(C3_SERIES, w), horner(DC2_SERIES, w), horner(DC3_SERIES, w), q_sin2, q_cos2)
    s = sqrt(abs_(z))
    if z > 0.0:
        sin_h = 2.0 * sq * cq
        cos_h = 1.0 - 2.0 * q_sin2
        sin_s = 2.0 * sin_h * cos_h
        c2, c3 = 2.0 * sin_h * sin_h / z, (s - sin_s) / (z * s)
    else:
        sinh_h = 2.0 * sq * cq
        cosh_h = 1.0 + 2.0 * q_sin2
        sinh_s = 2.0 * sinh_h * cosh_h
        c2, c3 = 2.0 * sinh_h * sinh_h / (-z), (sinh_s - s) / ((-z) * s)
    return StumpffTerms(c2, c3, (1.0 - z * c3 - 2.0 * c2) / (2.0 * z), (c2 - 3.0 * c3) / (2.0 * z), q_sin2, q_cos2)


class LambertGeometry:
    def __init__(self, r1, r2, sin_theta, cos_theta, short_way):
        if cos_theta >= 0.0:
            one_plus_cos = 1.0 + cos_theta
            one_minus_cos = sin_theta * sin_theta / one_plus_cos
        else:
            one_minus_cos = 1.0 - cos_theta
            one_plus_cos = sin_theta * sin_theta / one_minus_cos
        cos_half = sqrt(0.5 * one_plus_cos)
        self.one_minus_cos_half = 0.5 * one_minus_cos / (1.0 + cos_half)
        sqrt_r1, sqrt_r2 = sqrt(r1), sqrt(r2)
        t = (r1 - r2) / (sqrt_r1 + sqrt_r2)
        self.radial = t * t
        a_mag = SQRT_2 * sqrt_r1 * sqrt_r2 * cos_half
        self.r1, self.r2, self.short_way, self.sin_form, self.cos_half = r1, r2, short_way, short_way, cos_half
        self.two_sqrt_r1r2 = 2.0 * sqrt_r1 * sqrt_r2
        self.a = a_mag if short_way else -a_mag
        self.sin_half = sqrt(0.5 * one_minus_cos)
        self.ratio1 = (r2 - r1) / (sqrt_r1 * (sqrt_r1 + sqrt_r2))                              # √(r₂/r₁) − 1
        self.ratio2 = (r1 - r2) / (sqrt_r2 * (sqrt_r1 + sqrt_r2))                              # √(r₁/r₂) − 1

    def with_revolutions(self, revolutions):
        self.sin_form = self.short_way == (revolutions % 2 == 0)
        return self

    def y(self, z, st):
        k = 2.0 * self.cos_half
        if z >= 0.0:
            core = self.one_minus_cos_half + k * (st.q_sin2 if self.sin_form else st.q_cos2)
        elif self.short_way:
            core = self.one_minus_cos_half - k * st.q_sin2
        else:
            core = self.one_minus_cos_half + k * st.q_cos2
        return self.radial + self.two_sqrt_r1r2 * core

    def z_lower_bound(self):
        if not self.short_way:
            return None
        sinh2 = (self.one_minus_cos_half + self.radial / self.two_sqrt_r1r2) / (2.0 * self.cos_half)
        q = asinh(sqrt(sinh2))
        return -16.0 * q * q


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
    f = x3 / y * tof_factor(geom, z, st)
    dy = 0.25 * geom.a * sqrt(st.c2)
    df = 1.5 * x * st.c3 * (dy * st.c2 - y * st.dc2) / (st.c2 * st.c2) + x3 * st.dc3 + 0.5 * geom.a * dy / sqrt_y
    return (f, df)


def tof_factor(geom, z, st):
    """(r₁ + r₂)S(z) ± √(r₁r₂)cos(θ/2)·(C(z/4) − S(z/4))/2, for which F = x³S + A√y = (√y/C^(3/2)) times this. 1.1.0 adds the two
    terms; the long way round A is negative, and for a fast transfer they nearly cancel. Here that part is gone exactly."""
    half = 0.25 * geom.two_sqrt_r1r2 * geom.cos_half * c2_minus_c3(0.25 * z, st)
    return (geom.r1 + geom.r2) * st.c3 + (half if geom.short_way else -half)


def c2_minus_c3(w, st):
    """C(w) − S(w) at w = z/4, whose half-angle terms st already holds."""
    if abs_(w) < 0.25:
        return horner(C2_SERIES, -w) - horner(C3_SERIES, -w)
    h = sqrt(abs_(w))
    s3 = kepler.x_minus_sin(h) if w > 0.0 else kepler.sinh_minus_x(h)
    return 2.0 * st.q_sin2 / abs_(w) - s3 / (abs_(w) * h)


def lambert_solve_z(geom, target):
    f0, df0 = lambert_scaled_tof(geom, 0.0)
    if abs_(f0 - target) <= LAMBERT_TOL * target:
        polished = -div(f0 - target, df0)
        return polished if is_finite(polished) else 0.0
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


def lambert_newton(geom, target, bracket, start, increasing, loose_tol):
    lo, hi = bracket
    z, f, df = start
    dx_old = hi - lo
    dx = dx_old
    for it in range(LAMBERT_MAX_ITER):
        diff = f - target
        if abs_(diff) <= LAMBERT_TOL * target:
            polished = z - div(diff, df)                         # one step more: from 1e-12 Newton lands on the rounding
            return polished if is_finite(polished) and lo <= polished <= hi else z
        if (diff < 0.0) == increasing:
            lo = max_(lo, z)
        else:
            hi = min_(hi, z)
        if hi - lo <= 4.0 * EPSILON * max_(abs_(lo), abs_(hi)):
            # Fast the short way, z is beside where y is 0 and tells the time no closer; the velocities take y from the time.
            if hi <= 0.0 and geom.short_way or abs_(diff) <= loose_tol * target:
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


def lower_exp(x):
    import golden
    return golden.rust_lower_exp(x, 3)


def lambert_solve_velocities(r1_vec, r2_vec, geom, z, target, mu):
    """y comes from the time of flight, √y = F·C^(3/2)/factor, which hardly depends on z. As a function of z it is what is left of
    two larger terms when the transfer is fast, and z has not the digits for it."""
    st = stumpff_terms(z)
    if geom.short_way:                                           # 1 − cos(√z/2), or its hyperbolic form
        part = 2.0 * st.q_sin2 if z >= 0.0 else -2.0 * st.q_sin2
    else:                                                        # 1 + cos(√z/2)
        part = 2.0 * st.q_cos2
    root_y = target * st.c2 * sqrt(st.c2) / tof_factor(geom, z, st)
    return velocities_at(r1_vec, r2_vec, geom, root_y * root_y, part, mu)


def velocities_at(r1_vec, r2_vec, geom, y, part, mu):
    """v₁ and v₂ along and across each radius. With k = cos(θ/2), c = cos(√z/2) and y = r₁ + r₂ ∓ 2√(r₁r₂)·kc, the f and g
    functions reduce to v_r1 = √(2μ/y)(±k√(r₂/r₁) − c), v_t1 = ±√(2μ/y)√(r₂/r₁)·sin(θ/2), and the like at r₂: near 180° the
    small cos(θ/2) divides out, where r₂ − f·r₁ over g is a small difference over a small number. `part` is 1 ∓ c."""
    g = geom.a * sqrt(y / mu)
    if not is_finite(g) or abs_(g) < MIN_POSITIVE:
        raise math_error(f"Lambert: degenerate Lagrange coefficient g = {shown(g)} (y = {shown(y)})")
    root = sqrt(2.0 * mu / y)
    k, omk = geom.cos_half, geom.one_minus_cos_half
    if geom.short_way:
        vr1, vr2 = k * geom.ratio1 + (part - omk), (omk - part) - k * geom.ratio2
    else:
        vr1, vr2 = (omk - part) - k * geom.ratio1, (part - omk) + k * geom.ratio2
    vt1, vt2 = (1.0 + geom.ratio1) * geom.sin_half, (1.0 + geom.ratio2) * geom.sin_half
    if not geom.short_way:
        vt1, vt2 = -vt1, -vt2
    v1 = tuple(root * (vr1 * (r1_vec[j] / geom.r1) + vt1 * geom.t1[j]) for j in range(3))
    v2 = tuple(root * (vr2 * (r2_vec[j] / geom.r2) + vt2 * geom.t2[j]) for j in range(3))
    if not all(map(is_finite, v1 + v2)):
        raise math_error("Lambert: solution velocities are not finite")
    return LambertSolution(v1, v2)


# With N whole revolutions the change in eccentric anomaly is 2πN + 2h, 0 < h < π. 1.1.0 solves for its square, where one
# binary64 cannot tell where in the last turn the solution is. Here the unknown is h itself, or u = π − h on the side where h
# runs into π: the same equations, with the turns counted apart (port plan §3.3, R21).

def turn_shape(geom, side, h):
    """(y, 1 ∓ c) at the angle h of one side, c = ±cos h: y = r₁ + r₂ − 2√(r₁r₂)·(±k)·c without cancellation."""
    if (side > 0) == geom.short_way:
        q = sin(0.5 * h)
    else:
        q = cos(0.5 * h)
    part = 2.0 * q * q
    return (geom.radial + geom.two_sqrt_r1r2 * (geom.one_minus_cos_half + geom.cos_half * part), part)


def turn_tof(geom, turns, side, h):
    """√μ·tof, its first and second derivative at the angle h of one side: side +1 measures h from the N-th turn, −1 back from
    the (N + 1)-th. y = r₁ + r₂ ∓ B cos h, and √μ·tof = y^(3/2)·Φ/(2√2·sin³h) + B√y/√2, Φ = 2π·turns ± (2h − sin 2h)."""
    s, c = sin_cos(h)
    b = geom.two_sqrt_r1r2 * (geom.cos_half if geom.short_way else -geom.cos_half)
    y, _ = turn_shape(geom, side, h)
    sb = b if side > 0 else -b                                   # y′ = sb·sin h
    two = kepler.x_minus_sin(2.0 * h)
    phi = TAU * turns + (two if side > 0 else -two)
    dphi = 4.0 * s * s if side > 0 else -4.0 * s * s
    sqrt_y = sqrt(y)
    s3 = s * s * s
    k = 1.0 / (2.0 * SQRT_2)
    f = k * y * sqrt_y * phi / s3 + b * sqrt_y / SQRT_2
    e1 = 1.5 * sb * phi / (s * s) + y * (dphi / s3 - 3.0 * phi * c / (s3 * s))
    df = k * sqrt_y * e1 + b * sb * s / (2.0 * SQRT_2 * sqrt_y)
    d2phi = 8.0 * s * c if side > 0 else -8.0 * s * c
    de1 = (1.5 * sb * (dphi / (s * s) - 2.0 * phi * c / s3) + sb * s * (dphi / s3 - 3.0 * phi * c / (s3 * s))
           + y * (d2phi / s3 - 6.0 * dphi * c / (s3 * s) + 3.0 * phi / s3 + 12.0 * phi * c * c / (s3 * s * s)))
    d2f = k * (0.5 * sb * s / sqrt_y * e1 + sqrt_y * de1) + b * sb / (2.0 * SQRT_2) * (c / sqrt_y - 0.5 * sb * s * s / (y * sqrt_y))
    return (f, df, d2f)


def lambert_min_turn(geom, revolutions):
    """(side, h, F, F″) at the least scaled time of flight, sought from the middle of the turn, on the side it lies on."""
    n = float(revolutions)
    _, g, _ = turn_tof(geom, n, 1, FRAC_PI_2)
    side, turns = (1, n) if g >= 0.0 else (-1, n + 1.0)          # rising at the middle: the minimum is before it
    lo, hi = 0.0, FRAC_PI_2
    h = FRAC_PI_2
    f, g, d2 = turn_tof(geom, turns, side, h)
    dx_old = hi - lo
    dx = dx_old
    for it in range(LAMBERT_MAX_ITER):
        if g < 0.0:
            lo = h
        elif g > 0.0:
            hi = h
        elif g == 0.0:
            return (side, h, f, d2)
        else:
            raise convergence(f"Lambert minimum time of flight: non-finite slope at h = {shown(h)} (degenerate geometry)", it)
        step = div(g, d2)
        if (d2 > 0.0 and abs_(step) <= LAMBERT_MIN_Z_TOL * h) or hi - lo <= 4.0 * EPSILON * hi:
            return (side, h, f, d2)
        newton = h - step
        newton_ok = d2 > 0.0 and is_finite(step) and lo < newton < hi and abs_(2.0 * step) <= abs_(dx_old)
        dx_old = dx
        if newton_ok:
            dx = step
            h = newton
        else:
            dx = 0.5 * (hi - lo)
            h = lo + dx
        f, g, d2 = turn_tof(geom, turns, side, h)
    raise convergence(f"Lambert minimum time of flight did not converge (h = {shown(h)})", LAMBERT_MAX_ITER)


def lambert_turn_branch(geom, turns, side, target, lo, hi, guess):
    """The h in (lo, hi) with F(h) = target, F falling in h: Newton inside a bracket, as lambert_newton, with one last step."""
    h = guess if lo < guess < hi else 0.5 * (lo + hi)
    dx_old = hi - lo
    dx = dx_old
    for it in range(LAMBERT_MAX_ITER):
        f, df, _ = turn_tof(geom, turns, side, h)
        diff = f - target
        step = div(diff, df)
        newton = h - step
        if abs_(diff) <= LAMBERT_TOL * target:
            return newton if is_finite(newton) and lo <= newton <= hi else h
        if diff > 0.0:
            lo = h
        else:
            hi = h
        if hi - lo <= 4.0 * EPSILON * hi:
            if abs_(diff) <= LAMBERT_MULTI_REV_TOL_LOOSE * target:
                return h
            raise convergence(f"Lambert solver stalled at h = {shown(h)} with relative time-of-flight error "
                              f"{lower_exp(diff / target)} (ill-conditioned geometry)", it)
        newton_ok = df < 0.0 and is_finite(step) and lo < newton < hi and abs_(2.0 * step) <= abs_(dx_old)
        dx_old = dx
        if newton_ok:
            dx = step
            h = newton
        else:
            dx = 0.5 * (hi - lo)
            h = lo + dx
    raise convergence(f"Lambert solver did not converge (h = {shown(h)})", LAMBERT_MAX_ITER)


def validate_revolutions(context, revolutions):
    if revolutions < 1:
        raise invalid(f"{context} must be at least 1; use `lambert` for zero-revolution transfers, which exist for every positive time "
                      "of flight")
    if revolutions >= 2 ** 32:
        raise invalid(f"{context} must fit a u32, got {revolutions}")


def lambert_multi_rev(r1_vec, r2_vec, tof, mu, prograde, revolutions):
    require_all_finite(r1_vec, "lambert_multi_rev: r1_vec")
    require_all_finite(r2_vec, "lambert_multi_rev: r2_vec")
    validate_positive("lambert_multi_rev: tof", tof)
    validate_positive("lambert_multi_rev: mu", mu)
    validate_revolutions("lambert_multi_rev: revolutions", revolutions)
    geom = lambert_geometry(r1_vec, r2_vec, prograde)
    sqrt_mu = sqrt(mu)
    target = ensure_finite(sqrt_mu * tof, "lambert_multi_rev: sqrt(mu) * tof")
    side, h_min, min_f, min_d2f = lambert_min_turn(geom, revolutions)
    if target < min_f * (1.0 - LAMBERT_TOL):
        raise invalid(f"time of flight {shown(tof)} s is below the minimum {shown(min_f / sqrt_mu)} s for a {revolutions}-revolution "
                      "transfer between these positions")
    n = float(revolutions)
    if target <= min_f * (1.0 + LAMBERT_TOL):
        found = [(side, h_min), (side, h_min)]
    else:
        dh = sqrt(div(2.0 * (target - min_f), min_d2f))
        found = []
        for way in (1, -1):                                      # the solution before the minimum, then the one after it
            turns = n if way > 0 else n + 1.0
            here = h_min if side == way else PI - h_min
            found.append((way, lambert_turn_branch(geom, turns, way, target, 0.0, here, here - dh)))
    sols = []
    for way, h in found:
        y, part = turn_shape(geom, way, h)
        s = sin(h)
        sols.append((y / (2.0 * s * s), velocities_at(r1_vec, r2_vec, geom, y, part, mu)))
    (a1, first), (a2, second) = sols
    return LambertMultiRev(revolutions, first, second) if a1 <= a2 else LambertMultiRev(revolutions, second, first)


@finite("lambert_min_time_of_flight")
def lambert_min_time_of_flight(r1_vec, r2_vec, mu, prograde, revolutions):
    require_all_finite(r1_vec, "lambert_min_time_of_flight: r1_vec")
    require_all_finite(r2_vec, "lambert_min_time_of_flight: r2_vec")
    validate_positive("lambert_min_time_of_flight: mu", mu)
    validate_revolutions("lambert_min_time_of_flight: revolutions", revolutions)
    geom = lambert_geometry(r1_vec, r2_vec, prograde)
    return lambert_min_turn(geom, revolutions)[2] / sqrt(mu)


def validate_positive(context, value):
    require_finite(value, context)
    if value <= 0.0:
        raise invalid(f"{context} must be positive, got {shown(value)}")


def validate_inclination_change(context, delta_inclination):
    require_finite(delta_inclination, context)
    if not 0.0 <= delta_inclination <= PI:
        raise invalid(f"{context} must be in [0, π] rad, got {shown(delta_inclination)}")
