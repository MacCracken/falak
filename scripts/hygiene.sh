#!/usr/bin/env bash
# Every Cyrius file formatted, lint-clean and documented, the entry vetted, and each bundle lint-clean and vetted; and no
# suite that counts live blocks with the counting off. One line a refusal. (tara 2.1.0's script, with the last check added.)
#
# `cyrius lint` exits 0 with warnings, so its warning lines are read, not only its status.
set -u
cd "$(dirname "$0")/.." || exit 2
fails=0
files=0
fail() { echo "FAIL $*"; fails=$((fails + 1)); }
lint() { # lint <file> <warnings allowed>
    local out rc n
    out=$(cyrius lint "$1" 2>&1)
    rc=$?
    n=$(echo "$out" | grep -cE '^ +warn |: warning')
    if [ "$rc" -ne 0 ] || [ "$n" -ne "$2" ]; then
        fail "lint $1 (exit $rc, $n warnings, $2 allowed)"
        echo "$out" | grep -E '^ +warn |: warning|error' | head -5
    fi
}
while read -r f; do
    files=$((files + 1))
    cyrius fmt --check "$f" > /dev/null 2>&1 || fail "fmt $f"
    out=$(cyrius doc --check "$f" 2>&1)
    rc=$?
    if [ "$rc" -ne 0 ] || echo "$out" | grep -qE '[1-9][0-9]* undocumented'; then
        fail "doc $f (exit $rc: $(echo "$out" | tail -1))"
    fi
    lint "$f" 0
done < <(find src tests scripts/probes docs/examples -name '*.*cyr' -type f | LC_ALL=C sort)
[ "$files" -gt 0 ] || fail "no Cyrius file found"
# fl_live_count is 0 unless poison mode is on, so "no block is left behind" cannot fail without it.
while read -r f; do
    grep -q 'fl_poison_enable()' "$f" || fail "$f calls fl_live_count and never fl_poison_enable: it counts nothing"
done < <(grep -l 'fl_live_count()' tests/*.tcyr tests/*.fcyr)
cyrius vet src/main.cyr > /dev/null 2>&1 || fail "vet src/main.cyr"
shopt -s nullglob
bundles=(dist/*.cyr)
for b in "${bundles[@]}"; do
    lint "$b" 0
    cyrius vet "$b" > /dev/null 2>&1 || fail "vet $b"
done
echo "hygiene: $files files (fmt, lint, doc) and ${#bundles[@]} bundles (lint, vet): $fails failures"
[ "$fails" -eq 0 ]
