"""The reference trajectories: J2 motion, with or without drag, integrated in C's __float128 (ADR 008, measured only).

    python3 -I -B scripts/oracle/quad_ref.py .     # build build/quad/orbit, and its self-checks

`orbit(state, times, …)` gives the states at the times. The self-checks: halving the step changes no bit that matters, and
without J2 the integration lands on the exact two-body solution (truth/motion.py).
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ROOT = HERE.parents[1]
SRC, OUT = HERE / "quad" / "orbit.c", ROOT / "build" / "quad" / "orbit"
STEP = 60.0


def build():
    if not OUT.exists() or OUT.stat().st_mtime < SRC.stat().st_mtime:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["gcc", "-O2", "-Wall", "-Wextra", "-Werror", "-o", str(OUT), str(SRC), "-lquadmath", "-lm"], check=True)
    return OUT


def orbit(position, velocity, times, mu, j2, body, drag=(0.0, 0.0, 0.0, 0.0, 1.0, 0.0), step=STEP):
    """[(x, y, z, vx, vy, vz)] at each of `times`. `drag` is cd, area/mass, ρ₀, h₀, scale height and the atmosphere's rate."""
    head = [mu, j2, body, *drag, *position, *velocity, step]
    text = " ".join(float(x).hex() for x in head) + f" {len(times)}\n" + "\n".join(float(t).hex() for t in times) + "\n"
    r = subprocess.run([str(build())], input=text, capture_output=True, text=True, check=True)
    return [tuple(map(float.fromhex, line.split())) for line in r.stdout.splitlines()]


def self_checks():
    import math

    from model import kepler, orbit as el
    from truth import motion
    from truth import real as T
    mu, body = 3.986004418e14, 6378137.0
    s = kepler.elements_to_state(el.new(8e6, 0.15, 0.9, 1.0, 2.0, 0.5), mu)
    drag = (2.2, 0.01, 3e-12, 4e5, 6e4, 7.29e-5)
    a = orbit(s.position, s.velocity, [86400.0, 0.0], mu, 1.0826e-3, body, drag)
    b = orbit(s.position, s.velocity, [86400.0, 0.0], mu, 1.0826e-3, body, drag, STEP / 2)
    halved = max(abs(x - y) for x, y in zip(a[0], b[0]))
    back = max(abs(x - y) for x, y in zip(a[1], (*s.position, *s.velocity)))
    free = orbit(s.position, s.velocity, [86400.0], mu, 0.0, body)[0]
    with T.wide_range():
        exact = [float(x) for x in motion.arc_state(*s.position, *s.velocity, mu, 86400.0)]
    kepler_gap = math.dist(free[:3], exact[:3])
    print(f"quad_ref: over a day, halving the step moves nothing by more than {halved:.1e}, going back lands within {back:.1e}, "
          f"and without J2 the exact two-body state is {kepler_gap:.1e} m away")
    return halved < 1e-8 and back < 1e-8 and kepler_gap < 1e-8


if __name__ == "__main__":
    sys.exit(0 if self_checks() else 1)
