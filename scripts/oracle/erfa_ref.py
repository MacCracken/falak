"""ERFA 2.0.1, built from the pinned release and called through ctypes: a third reference, measured and never gated (ADR 008).

    python3 -I -B scripts/oracle/erfa_ref.py .     # build build/erfa/liberfa.so if needed, run ERFA's own test suite

The release comes from published.py's downloads; it is unpacked and built under build/erfa/, never committed. gcc builds it
at -O2 with -ffp-contract=off, so no fused multiply-add changes its results. ERFA is derived from the IAU's SOFA, and
says it is not SOFA: its results are ERFA's.
"""
import concurrent.futures
import ctypes as C
import functools
import os
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import published as P  # noqa: E402

ROOT = HERE.parents[1]
OUT = ROOT / "build" / "erfa"
LIB = OUT / "liberfa.so"
FLAGS = ["-O2", "-ffp-contract=off", "-fPIC", "-w"]


def build():
    """Unpacks and compiles ERFA unless the library is newer than the release, then runs t_erfa_c. Returns the library."""
    release = P.DOWNLOADS / "erfa-2.0.1.tar.xz"
    if LIB.exists() and LIB.stat().st_mtime > release.stat().st_mtime:
        return LIB
    P.text("erfa-2.0.1.tar.xz")                                       # the pinned file, or this raises
    OUT.mkdir(parents=True, exist_ok=True)
    with tarfile.open(release) as tar:
        tar.extractall(OUT, members=[m for m in tar.getmembers() if m.name.startswith("erfa-2.0.1/src/")], filter="data")
    src = OUT / "erfa-2.0.1" / "src"
    files = sorted(p for p in src.glob("*.c") if not p.name.startswith("t_erfa") and p.name != "erfaversion.c")
    obj = OUT / "obj"
    obj.mkdir(exist_ok=True)

    def compile_one(p):
        subprocess.run(["gcc", *FLAGS, "-c", str(p), "-o", str(obj / (p.stem + ".o"))], check=True)
    with concurrent.futures.ThreadPoolExecutor(min(12, os.cpu_count() or 1)) as pool:
        list(pool.map(compile_one, files))
    subprocess.run(["gcc", "-shared", "-o", str(LIB), *sorted(map(str, obj.glob("*.o"))), "-lm"], check=True)
    test = OUT / "t_erfa_c"
    subprocess.run(["gcc", "-O2", "-w", f"-I{src}", "-o", str(test), str(src / "t_erfa_c.c"), str(LIB), "-lm"], check=True)
    run = subprocess.run([str(test)], capture_output=True, text=True, env={**os.environ, "LD_LIBRARY_PATH": str(OUT)})
    if run.returncode != 0 or "validation successful" not in run.stdout:
        LIB.unlink()
        raise RuntimeError(f"ERFA's own tests failed: {run.stdout[-400:]}")
    return LIB


D, I = C.c_double, C.c_int
PV = (D * 3) * 2
MAT = (D * 3) * 3
SIGNATURES = {"eraPlan94": ([D, D, I, PV], I), "eraMoon98": ([D, D, PV], None), "eraEpv00": ([D, D, PV, PV], I),
              "eraNut80": ([D, D, C.POINTER(D), C.POINTER(D)], None), "eraObl06": ([D, D], D), "eraGmst82": ([D, D], D),
              "eraEqeq94": ([D, D], D), "eraGd2gc": ([I, D, D, D, D * 3], I), "eraGc2gd": ([I, D * 3, C.POINTER(D), C.POINTER(D), C.POINTER(D)], I),
              "eraPmat06": ([D, D, MAT], None), "eraEcm06": ([D, D, MAT], None),
              "eraCal2jd": ([I, I, I, C.POINTER(D), C.POINTER(D)], I),
              "eraJd2cal": ([D, D, C.POINTER(I), C.POINTER(I), C.POINTER(I), C.POINTER(D)], I)}


@functools.cache
def lib():
    lib = C.CDLL(str(build()))
    for name, (args, res) in SIGNATURES.items():
        getattr(lib, name).argtypes, getattr(lib, name).restype = args, res
    return lib


def two(jd):
    """A Julian date as ERFA's two parts, J2000 first: the second carries the fraction with every bit it has."""
    return 2451545.0, jd - 2451545.0


def plan94(jd, planet):
    pv = PV()
    status = lib().eraPlan94(*two(jd), planet, pv)
    if status < 0:
        raise ValueError(f"eraPlan94 status {status}")
    return tuple(pv[0])


def moon98(jd):
    pv = PV()
    lib().eraMoon98(*two(jd), pv)
    return tuple(pv[0])


def epv00(jd):
    """The Earth's heliocentric position (au, BCRS)."""
    h, b = PV(), PV()
    lib().eraEpv00(*two(jd), h, b)
    return tuple(h[0])


def nut80(jd):
    a, b = D(), D()
    lib().eraNut80(*two(jd), a, b)
    return a.value, b.value


def obl06(jd):
    return lib().eraObl06(*two(jd))


def gmst82(jd_0h, fraction):
    return lib().eraGmst82(jd_0h, fraction)


def eqeq94(jd):
    return lib().eraEqeq94(*two(jd))


def gd2gc(lat, lon, height):
    """WGS 84's ellipsoid, as the port has it; ERFA takes the longitude first."""
    v = (D * 3)()
    if lib().eraGd2gc(1, lon, lat, height, v) != 0:
        raise ValueError("eraGd2gc")
    return tuple(v)


def gc2gd(v):
    lon, lat, height = D(), D(), D()
    if lib().eraGc2gd(1, (D * 3)(*v), lon, lat, height) != 0:
        raise ValueError("eraGc2gd")
    return lat.value, lon.value, height.value


def matrix(name, jd):
    m = MAT()
    getattr(lib(), name)(*two(jd), m)
    return [list(row) for row in m]


def cal2jd(y, m, d):
    a, b = D(), D()
    status = lib().eraCal2jd(y, m, d, a, b)
    return status, a.value + b.value


def jd2cal(jd):
    y, m, d, f = I(), I(), I(), D()
    status = lib().eraJd2cal(jd, 0.0, y, m, d, f)
    return status, y.value, m.value, d.value, f.value


def main(argv):
    if len(argv) != 2:
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    path = build()
    print(f"erfa_ref: {path.relative_to(ROOT)} built from the pinned release; ERFA's t_erfa_c passes; "
          f"{len(SIGNATURES)} functions bound")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
