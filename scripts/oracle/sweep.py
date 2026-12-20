"""More rows than the gate has, for an audit: the golden corpus drawn with other seeds, and every numeric function on extreme and random arguments, the port
against the model bit for bit.

    python3 -I -B scripts/oracle/sweep.py . --fresh 4 --hostile 8        # so many corpora of each; --salt moves them all; --workers 3

A fresh corpus is gen.py's, some 62,000 rows. A hostile one takes each function's own samples and makes one to all of their f64s a special, the neighbour of one,
random bits, or 2^±600 times as large, and their integers the ends of the Rust types: some 34,000 rows. The rows are built under build/sweep/ and replayed on x86_64.
A row whose formula divides by zero in Python, where IEEE 754 has an infinity, is left out and counted. truth_check.py --rows does the same for the truth gate.
"""
import argparse
import math
import random
import shutil
import signal
import struct
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import golden as G  # noqa: E402
from emit import error  # noqa: E402
from emit import physics as P  # noqa: E402
from model.num import FalakError  # noqa: E402

SPECIAL = [0.0, -0.0, math.inf, -math.inf, math.nan, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, -1.7976931348623157e308, 1.0, -1.0, math.pi, -math.pi,
           2 * math.pi, math.pi / 2, math.nextafter(math.pi, 4), math.nextafter(1.0, 0), math.nextafter(1.0, 2), 1e-300, 1e300, 1e155, 1e-155, 1e16, -1e16, 9.3e18, 1e22]
WHOLE = [0, 1, -1, 2, 2 ** 31, 2 ** 32 - 1, 2 ** 32, -2 ** 63, 2 ** 63 - 1]
MEMBERS = ("ephemeris::planetary_position", "propagate::brouwer_lyddane_map")        # their integer is an enum's or a flag's, which parity_fns.cyr passes on unchecked


def evil(r, x, kind):
    if kind == "i":
        return r.choice([x, *WHOLE])
    if not isinstance(x, float):
        return x
    c = r.random()
    if c < 0.45:
        return r.choice(SPECIAL)
    if c < 0.70:
        return struct.unpack("<d", struct.pack("<Q", r.getrandbits(64)))[0]
    if c < 0.85:
        return x * 2.0 ** r.randrange(-600, 600) if math.isfinite(x) else x
    return math.nextafter(x, r.choice((-math.inf, math.inf))) if r.random() < 0.5 else -x


def hostile(salt):
    """({path: text} of the hostile modules, what was left out)."""
    mods, odd = {}, Counter()
    for fn in P.FNS:
        name = fn.rust.split("::")[0]
        m, r = mods.setdefault(name, G.Module(name)), random.Random(f"{salt}:{fn.rust}")
        kinds = "".join("f" * P.RECORDS[k][0] if k in P.RECORDS else k for k in fn.ins)
        for _ in range(300):
            flat = list(P.sample(fn, r))
            for k in r.sample(range(len(flat)), min(len(flat), r.choice((1, 1, 1, 2, 2, 3, len(flat))))):
                flat[k] = flat[k] if kinds[k] == "i" and fn.rust in MEMBERS else evil(r, flat[k], kinds[k])
            ins = [P.token(k, x) for k, x in zip(kinds, flat, strict=True)]
            signal.setitimer(signal.ITIMER_REAL, 5)
            try:
                out = [P.token(k, x) for k, x in zip(fn.outs.lstrip("!>="), P.call(fn, flat), strict=True)]
            except FalakError as e:
                out = error.refusal(e)
            except ZeroDivisionError:
                odd[fn.rust] += 1
                continue
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
            m.row(fn.rust, fn.cls, ins, out)
    files = {f"tests/golden/{n}.tsv": m.render() for n, m in mods.items()}
    return {**files, "tests/golden/modules.txt": "".join(f"{n}\n" for n in mods)}, odd


def fresh(salt):
    base = random.Random

    class Salted(base):
        def __init__(self, seed=None):
            super().__init__(f"{salt}:{seed}")
    random.Random = Salted
    import gen
    try:
        return gen.corpus(), Counter()
    finally:
        random.Random = base


def ring(*_):
    raise RuntimeError("the model takes more than 5 s for a row")


def one(job):
    root, kind, salt = job
    signal.signal(signal.SIGALRM, ring)
    files, odd = (hostile if kind == "hostile" else fresh)(salt)
    here = root / "build" / "sweep" / f"{kind}-{salt}"
    shutil.rmtree(here, ignore_errors=True)
    for p, t in files.items():
        (here / p).parent.mkdir(parents=True, exist_ok=True)
        (here / p).write_text(t, encoding="utf-8")
    try:
        r = subprocess.run([str(root / "build/sweep/parity")], cwd=here, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return kind, salt, "the port did not come back within ten minutes", odd, False
    (here / "log").write_text(r.stdout, encoding="utf-8")
    said = next((x for x in r.stdout.split("\n") if "parity summary" in x), "no summary")
    if r.returncode == 0:
        shutil.rmtree(here)
    return kind, salt, said, odd, r.returncode == 0


def main(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("root")
    p.add_argument("--fresh", type=int, default=2)
    p.add_argument("--hostile", type=int, default=4)
    p.add_argument("--salt", default="sweep")
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args(argv[1:])
    root = Path(a.root).resolve()
    (root / "build" / "sweep").mkdir(parents=True, exist_ok=True)
    (root / "build/sweep/parity.cyr").write_text('include "lib/assert.cyr"\ninclude "tests/parity.tcyr"\n', encoding="utf-8")
    made = subprocess.run(["cyrius", "build", "build/sweep/parity.cyr", "build/sweep/parity"], cwd=root, capture_output=True, text=True)
    if made.returncode:
        print(made.stdout + made.stderr)
        return 2
    jobs = [(root, "fresh", f"{a.salt}{k}") for k in range(a.fresh)] + [(root, "hostile", f"{a.salt}{k}") for k in range(a.hostile)]
    bad, out = 0, Counter()
    with ProcessPoolExecutor(a.workers, max_tasks_per_child=1) as pool:
        for kind, salt, said, odd, good in pool.map(one, jobs):
            print(f"{kind} {salt}: {said}", flush=True)
            bad += not good
            out += odd
    print("left out:", dict(out))
    print(f"sweep: {len(jobs)} corpora, {bad} with a difference (their rows and logs are in build/sweep/)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
