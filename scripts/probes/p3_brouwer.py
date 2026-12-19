"""Probe P3, the Brouwer–Lyddane map: 1.1.0's coefficients against Schaub's own code (port plan §5).

    python3 -I -B scripts/probes/p3_brouwer.py .

The map has 63 literals in 1.1.0 (`brouwer_lyddane_map`, Schaub & Junkins Appendix F with the F.11 correction). No copy of
the book is open here, so the check is the code of the book's first author: AVS Lab's Basilisk `clMeanOscMapImpl`, which
applies the same correction, and `legacyClMeanOscMap`, the book's equations as printed. Their C is cut from the pinned
file (published.py) and compiled as it is; nothing of it is retyped. 1.1.0's map is evaluated below as its text writes it,
in binary64. Both take the same elements, and their results are compared as a fraction of the J2 correction, so the
comparison is of the coefficients, not of rounding. Run where the downloads are; it needs gcc.
"""
import math
import random
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))
import published as P  # noqa: E402

TAU, PI = 2 * math.pi, math.pi
NAMES = ("keplerAnomalyDifference", "f2E", "E2M", "M2E", "E2f", "safeAsin", "validEllipticElements", "clMeanOscMapImpl",
         "legacyClMeanOscMap")
PRELUDE = r"""
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#define MPI M_PI
#define BSK_PRINT(...) ((void)0)
typedef struct { double a, e, i, Omega, omega, f; } ClassicElements;
static double safeAsin(double x) { return asin(x > 1.0 ? 1.0 : x < -1.0 ? -1.0 : x); }
"""
MAIN = r"""
int main(void) {
    double v[8];
    while (scanf("%la %la %la %la %la %la %la %la", v, v + 1, v + 2, v + 3, v + 4, v + 5, v + 6, v + 7) == 8) {
        ClassicElements in = {v[0], v[1], v[2], v[3], v[4], v[5]}, now, old;
        clMeanOscMapImpl(1.0, v[6], &in, &now, v[7], 0);
        legacyClMeanOscMap(1.0, v[6], &in, &old, v[7]);
        printf("%a %a %a %a %a %a %a %a %a %a %a %a\n", now.a, now.e, now.i, now.Omega, now.omega, now.f,
               old.a, old.e, old.i, old.Omega, old.omega, old.f);
    }
    return 0;
}
"""


def cut(src, name):
    """One function's text, from its first line to the closing brace at column 0."""
    m = re.search(rf"^(?:static )?(?:double|void|int) {name}\(.*?^}}\n", src, re.S | re.M)
    if not m:
        raise ValueError(f"{name} is not in the file")
    return m.group()


def build():
    src = P.text("basilisk_orbitalMotion.c")
    out = ROOT / "build" / "probes"
    out.mkdir(parents=True, exist_ok=True)
    c = out / "p3_basilisk.c"
    c.write_text(PRELUDE + "".join(cut(src, n) for n in NAMES if n != "safeAsin") + MAIN, encoding="utf-8")
    exe = out / "p3_basilisk"
    subprocess.run(["gcc", "-O2", "-ffp-contract=off", "-o", str(exe), str(c), "-lm"], check=True)
    return exe


# 1.1.0's map, as propagate.rs writes it (fns brouwer_lyddane_map, anomalies_from_true, wrap_two_pi).
def wrap_two_pi(x):
    r = x % TAU
    return 0.0 if r >= TAU else r


def wrap_pi(x):
    r = wrap_two_pi(x)
    return r - TAU if r > PI else r


def anomalies_from_true(nu, e):
    f = wrap_pi(nu)
    ea = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(0.5 * f), math.sqrt(1.0 + e) * math.cos(0.5 * f))
    return f, ea - e * math.sin(ea)


def falak_map(a, e, i, raan, argp, f, m, j2, r_body, sign, long_period):
    retrograde = i > PI / 2
    if retrograde:
        i, raan = PI - i, -raan
    eta2 = 1.0 - e * e
    eta = math.sqrt(eta2)
    eta3 = eta2 * eta
    eta6 = eta3 * eta3
    gamma2 = sign * 0.5 * j2 * (r_body / a) * (r_body / a)
    gamma2p = gamma2 / (eta2 * eta2)
    sf, cf = math.sin(f), math.cos(f)
    a_r = (1.0 + e * cf) / eta2
    a_r3 = a_r * a_r * a_r
    are2 = a_r * a_r * eta2
    sin_i, cos_i = math.sin(i), math.cos(i)
    c2, s2 = cos_i * cos_i, sin_i * sin_i
    two_w = 2.0 * argp
    s_w1, c_w1 = math.sin(two_w + f), math.cos(two_w + f)
    s_w2, c_w2 = math.sin(two_w + 2.0 * f), math.cos(two_w + 2.0 * f)
    s_w3, c_w3 = math.sin(two_w + 3.0 * f), math.cos(two_w + 3.0 * f)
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
        s_2w, c_2w = math.sin(two_w), math.cos(two_w)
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
    sm, cm = math.sin(m), math.cos(m)
    e_plus = e + de
    d1, d2 = e_plus * sm + e_dm * cm, e_plus * cm - e_dm * sm
    m_new, e_new = math.atan2(d1, d2), math.hypot(d1, d2)
    sh, ch = math.sin(0.5 * i), math.cos(0.5 * i)
    so, co = math.sin(raan), math.cos(raan)
    s_half = sh + 0.5 * ch * di
    d3, d4 = s_half * so + sh * draan * co, s_half * co - sh * draan * so
    raan_new = math.atan2(d3, d4)
    i_new = 2.0 * math.asin(min(math.hypot(d3, d4), 1.0))
    argp_new = lam - m_new - raan_new
    if retrograde:
        i_new, raan_new = PI - i_new, -raan_new
    return [a_new, e_new, i_new, wrap_two_pi(raan_new), wrap_two_pi(argp_new), wrap_two_pi(m_new)]


def mean_anomaly(f, e):
    ea = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(0.5 * f), math.sqrt(1.0 + e) * math.cos(0.5 * f))
    return ea - e * math.sin(ea)


def cases(n, rng):
    out = []
    while len(out) < n:
        a = rng.uniform(1.04, 7.0)                         # in units of the body's radius: LEO to GEO
        e = rng.choice((0.0, rng.uniform(0.0, 0.05), rng.uniform(0.0, min(0.85, 1.0 - 1.03 / a))))
        i = rng.choice((rng.uniform(0.0, PI), rng.uniform(0.0, 1e-3), PI - rng.uniform(0.0, 1e-3)))
        if abs(1.0 - 5.0 * math.cos(i) ** 2) < 0.15 or e >= 1.0 - 1.02 / a:
            continue
        out.append((a, e, i, rng.uniform(0, TAU), rng.uniform(0, TAU), rng.uniform(-PI, PI), rng.choice((1.08e-3, 1e-5)),
                    rng.choice((1.0, -1.0))))
    return out


def main():
    exe = build()
    rng = random.Random(20261219)
    rows = cases(40000, rng)
    stdin = "".join(" ".join(float.hex(x) for x in r) + "\n" for r in rows)
    got = subprocess.run([str(exe)], input=stdin, capture_output=True, text=True, check=True).stdout.splitlines()
    worst = {(name, j2): [0.0] * 6 for name in ("current", "legacy") for j2 in (1.08e-3, 1e-5)}
    for r, line in zip(rows, got):
        a, e, i, raan, argp, nu, j2, sign = r
        f, m = anomalies_from_true(nu, e)
        mine = falak_map(a, e, i, raan, argp, f, m, j2, 1.0, sign, True)
        scale = 0.5 * j2 / a ** 2 / (1 - e * e) ** 2             # γ₂′, the size of every correction
        out = [float.fromhex(x) for x in line.split()]
        for name, theirs in (("current", out[:6]), ("legacy", out[6:])):
            if not all(map(math.isfinite, theirs)):
                continue
            theirs = theirs[:5] + [wrap_two_pi(mean_anomaly(theirs[5], theirs[1]))]
            diff = [abs(mine[0] - theirs[0]) / a, abs(mine[1] - theirs[1]), abs(mine[2] - theirs[2])]
            diff += [abs(math.remainder(mine[k] - theirs[k], TAU)) for k in (3, 4, 5)]
            if e < 1e-3:                                          # ω and M are undefined alone; ω + M is what counts
                diff[4] = diff[5] = abs(math.remainder(mine[4] + mine[5] - theirs[4] - theirs[5], TAU))
            if i < 2e-3 or i > PI - 2e-3:                         # Ω and ω likewise, near the equator
                diff[3] = diff[4] = abs(math.remainder(mine[3] + mine[4] - theirs[3] - theirs[4], TAU))
            worst[name, j2] = [max(w, d / scale) for w, d in zip(worst[name, j2], diff)]
    print(f"p3_brouwer: {len(rows)} element sets, a from 1.04 to 7 radii, e to 0.85, every inclination outside the critical band, "
          "both directions; each difference as a fraction of γ₂′")
    for (name, j2), w in worst.items():
        print(f"  1.1.0 against Basilisk's {name:8} map, J2 = {j2:.2e}: a {w[0]:.1e}, e {w[1]:.1e}, i {w[2]:.1e}, Ω {w[3]:.1e}, "
              f"ω {w[4]:.1e}, M {w[5]:.1e}")
    # A wrong coefficient is a fixed fraction of γ₂′ at any J2; rounding is a fraction that falls as J2 grows. One coefficient
    # off in its last digit (11 for 12, say) is a fraction of 1e-2 or more.
    small, large = max(worst["current", 1e-5]), max(worst["current", 1.08e-3])
    same = large < 1e-6 and large < small
    print("  the coefficients agree with the current map" if same else "  THE COEFFICIENTS DIFFER")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
