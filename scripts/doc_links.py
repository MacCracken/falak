"""Every relative link in the documentation names a file that exists, and every name of falak's that a reader is told to use is
one the library has.

    python3 -I -B scripts/doc_links.py .

Reads the Markdown files at the root and under docs/ and scripts/; links to other sites and to headings are not followed. The
names are those in the README and the guides, read against src/ and the names the surface gate will ask for. (tara 2.1.0's script.)
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import surface_parity  # noqa: E402


def main(argv):
    root = Path(argv[1] if len(argv) > 1 else ".")
    files = [*root.glob("*.md"), *(root / "docs").rglob("*.md"), *(root / "scripts").rglob("*.md")]
    links = [(f, m) for f in sorted(files) for m in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", f.read_text(encoding="utf-8"))
             if not re.match(r"[a-z]+:", m)]
    broken = [(f, m) for f, m in links if not (f.parent / m).exists()]
    for f, m in broken:
        print(f"  {f}: {m}")
    # FALAK_LOG is a variable of the environment, FALAK_LOGGING a flag of the build; `falak_*` and the like are patterns.
    has = set(re.findall(r"\w+", "\n".join(b.read_text(encoding="utf-8") for b in (root / "src").glob("*.cyr")))) | {"FALAK_LOG", "FALAK_LOGGING"}
    has |= set(re.findall(r"\w+", " ".join(want for *_, want in surface_parity.items() if want)))
    used = {(f, n) for f in (root / "README.md", *sorted((root / "docs" / "guides").glob("*.md")))
            for n in re.findall(r"\b(?:falak_|Falak(?=[A-Z])|FALAK_)\w+(?![\w*])", f.read_text(encoding="utf-8"))}
    unknown = sorted((str(f), n) for f, n in used if n not in has)
    for f, n in unknown:
        print(f"  {f}: {n} is no name of the library")
    print(f"doc links: {len(links)} relative links in {len(files)} files, {len(broken)} broken, {len({n for _, n in used})} names, "
          f"{len(unknown)} unknown")
    return 1 if broken or unknown or not links else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
