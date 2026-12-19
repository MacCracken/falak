#!/usr/bin/env bash
# The M0 probes that gate: P1's language forms and P7's number text, on x86_64 ELF, aarch64 (qemu) and PE (wine), one target
# at a time. P2 is scripts/oracle/cr_verify.py. Every log is in build/probes/.
#
#   bash scripts/probes/run.sh              # the gated checks
#   bash scripts/probes/run.sh --timing     # P1's costs only: alone on the host, one pinned core, seven processes
set -u
cd "$(dirname "$0")/../.." || exit 2
OUT=build/probes
mkdir -p "$OUT"
export WINEDEBUG=-all
ulimit -c 0
fail=0

build() { # build <flags> <source> <output>: any warning fails it
    if ! cyrius build $1 "$2" "$OUT/$3" > "$OUT/$3.build" 2>&1 || grep -qi 'warning' "$OUT/$3.build"; then
        cat "$OUT/$3.build"
        echo "FAIL: $2 $1 did not build cleanly"
        return 1
    fi
}

if [ "${1:-}" = "--timing" ]; then
    build "" scripts/probes/p1_layout.cyr p1-layout || exit 1
    uptime
    for i in 1 2 3 4 5 6 7; do taskset -c 10 "$OUT/p1-layout" || exit 1; done > "$OUT/p1-layout.out"
    uptime
    # Each form: the least of the processes' minima, and the spread of those minima.
    awk '$2 == "min_ps" { if (!($1 in lo) || $3 < lo[$1]) lo[$1] = $3; if ($3 > hi[$1]) hi[$1] = $3; if (!seen[$1]++) order[++k] = $1 }
         END { for (i = 1; i <= k; i++) { f = order[i]
                 printf "%-15s %7.2f ns an operation  (minima spread %4.1f %%)\n", f, lo[f] / 1000, 100 * (hi[f] / lo[f] - 1) } }' "$OUT/p1-layout.out"
    grep -c 'every form of a shape gives the same bits' "$OUT/p1-layout.out"
    exit 0
fi

for t in elf aarch64 pe; do
    case $t in
        elf) flags=""; bin=p1; run="" ;;
        aarch64) flags="--aarch64"; bin=p1-aarch64; run="qemu-aarch64" ;;
        pe) flags="--win"; bin=p1.exe; run="wine" ;;
    esac
    build "$flags" scripts/probes/p1_lang.cyr "$bin" || { fail=1; continue; }
    $run "$OUT/$bin" > "$OUT/p1-$t.out" 2> "$OUT/p1-$t.err"
    rc=$?
    tr -d '\r' < "$OUT/p1-$t.out" > "$OUT/p1-$t.txt"
    echo "$t: $(tail -1 "$OUT/p1-$t.txt")"
    if [ "$rc" -ne 0 ] || ! grep -qE '^p1_lang: [1-9][0-9]* checks, 0 failed$' "$OUT/p1-$t.txt"; then
        cat "$OUT/p1-$t.txt"
        echo "FAIL: p1_lang on $t (exit $rc)"
        fail=1
    fi
    cmp -s "$OUT/p1-elf.txt" "$OUT/p1-$t.txt" || { echo "FAIL: p1_lang's output on $t differs from ELF's"; fail=1; }
done
python3 -I -B scripts/probes/p7_text.py || fail=1
[ "$fail" -eq 0 ] && echo "probes: all pass"
exit "$fail"
