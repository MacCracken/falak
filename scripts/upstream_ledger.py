"""The upstream ledger (port plan §10) against the code and the upstream repositories.

    python3 -I -B scripts/upstream_ledger.py [--check]
    python3 -I -B scripts/upstream_ledger.py --self-test

§10's table has one row a gap: | Ln | upstream | request | existing issue | stand-in | status |. A status begins with `open`,
`resolved` or `not filed`; a request already filed is written `I/<file>` or `P/<file>` for cyrius's docs/development/issues/ and
proposals/, and `G/<file>` for ganita's docs/development/issues/, without the `.md`. The rules (tara 2.1.0's script, with ganita
added):

1. every `UPSTREAM(Ln)` note in src/ names an open row, so no stand-in outlives its gap or goes unrecorded;
2. every open row names a request, and the request is still open there: one moved to `archived/` is resolved, and its row must
   say so. Without the checkout beside this one (CI) this is reported as unverified;
3. no row is listed twice.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "docs" / "development" / "falak-port-plan.md"
WHERE = {"I": ROOT.parent / "cyrius/docs/development/issues", "P": ROOT.parent / "cyrius/docs/development/proposals",
         "G": ROOT.parent / "ganita/docs/development/issues"}
NOTE = re.compile(r"UPSTREAM\((L\d+)\)")
REQUEST = re.compile(r"\b([IPG])/(\d{4}-\d{2}-\d{2}-[a-z0-9-]+)")


def rows_of(plan):
    """({id: (status, requests)}, problems)."""
    rows, problems = {}, []
    section = plan[plan.index("## 10. "):plan.index("## 11. ")]
    for line in section.splitlines():
        m = re.match(r"\| (L\d+) \|", line)
        if not m:
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        status = next((s for s in ("open", "resolved", "not filed") if cells[-1].startswith(s)), None)
        if m[1] in rows:
            problems.append(f"{m[1]} is listed twice")
        if status is None or len(cells) != 6:
            problems.append(f"{m[1]}: its status is none of open, resolved, not filed, or it has not six columns")
        rows[m[1]] = (status, REQUEST.findall(cells[3]) if len(cells) > 3 else [])
    return rows, problems


def check(plan, src, exists):
    """The problems of a plan's text, {src file: text} and `exists(kind, name)`: "open", "archived", "missing", or None where
    there is no checkout."""
    rows, problems = rows_of(plan)
    if not rows:
        problems.append("§10 has no row")
    for path, text in sorted(src.items()):
        for n, line in enumerate(text.splitlines(), 1):
            problems += [f"{path}:{n}: UPSTREAM({r}) names no open row" for r in NOTE.findall(line)
                         if rows.get(r, (None,))[0] != "open"]
    unverified = 0
    for rid, (status, requests) in rows.items():
        if status == "open" and not requests:
            problems.append(f"{rid} is open and names no request")
        for kind, name in requests if status == "open" else ():
            where = exists(kind, name)
            unverified += where is None
            if where == "archived":
                problems.append(f"{rid}: {name} is archived upstream: resolved, so the row and its stand-in are due a look")
            elif where == "missing":
                problems.append(f"{rid}: no {name} upstream")
    return rows, problems, unverified


def upstream(kind, name):
    d = WHERE[kind]
    if not d.is_dir():
        return None
    return "open" if (d / f"{name}.md").exists() else "archived" if (d / "archived" / f"{name}.md").exists() else "missing"


def self_test():
    def plan(*rows): return "## 10. Ledger\n" + "\n".join(rows) + "\n## 11. Risks\n"
    a = "| L1 | ganita | an ask | G/2026-01-01-an-issue | a stand-in | open |"
    b = "| L2 | cyrius | another | none | none | not filed: no need |"
    here = lambda k, n: "open"                                                      # noqa: E731
    cases = [((plan(a, b), {"src/x.cyr": "# UPSTREAM(L1)"}, here), 0),
             ((plan(a, b), {"src/x.cyr": "# UPSTREAM(L2)"}, here), 1),               # a note on a row that is not open
             ((plan(a, b), {"src/x.cyr": "# UPSTREAM(L9)"}, here), 1),
             ((plan(a, a), {}, here), 1), ((plan(a.replace("| open |", "| maybe |")), {}, here), 1),
             ((plan(a.replace("G/2026-01-01-an-issue", "none")), {}, here), 1), ((plan(), {}, here), 1),
             ((plan(a), {}, lambda k, n: "archived"), 1), ((plan(a), {}, lambda k, n: "missing"), 1), ((plan(a), {}, lambda k, n: None), 0)]
    for k, (args, want) in enumerate(cases):
        got = check(*args)[1]
        assert len(got) == want, (k, got)
    print(f"upstream_ledger --self-test: ok ({len(cases)} cases)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    src = {str(p.relative_to(ROOT)): p.read_text(encoding="utf-8") for p in (ROOT / "src").rglob("*.cyr")}
    rows, problems, unverified = check(PLAN.read_text(encoding="utf-8"), src, upstream)
    for rid, (status, requests) in rows.items():
        notes = sum(len(re.findall(rf"UPSTREAM\({rid}\)", t)) for t in src.values())
        print(f"  {rid} {status}: {', '.join(n for _, n in requests) or 'no request'}; {notes} notes in src/")
    for p in problems:
        print("  PROBLEM: " + p)
    print(f"upstream ledger: {len(rows)} rows, {len(problems)} problems"
          + (f"; {unverified} requests unverified (no checkout beside this one)" if unverified else ""))
    return 1 if problems and argv[1:] == ["--check"] else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
