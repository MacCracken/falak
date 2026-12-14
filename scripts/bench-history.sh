#!/usr/bin/env bash
set -euo pipefail

# bench-history.sh — Run criterion benchmarks, append CSV, generate markdown
#
# Usage:
#   ./scripts/bench-history.sh           # Full run (100 samples)
#   BENCH_SAMPLES=10 ./scripts/bench-history.sh  # Quick CI run

SAMPLES="${BENCH_SAMPLES:-100}"
CSV="bench-history.csv"
MD="BENCHMARKS.md"
COMMIT=$(git rev-parse --short HEAD 2>/dev/null || echo "unknown")
# Mark runs on uncommitted code so they are not confused with HEAD's numbers.
if [ "$COMMIT" != "unknown" ] && ! git diff --quiet HEAD -- 2>/dev/null; then
    COMMIT="$COMMIT-dirty"
fi
BRANCH=$(git branch --show-current 2>/dev/null || echo "unknown")
TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")

echo "Running benchmarks (samples=$SAMPLES, commit=$COMMIT)..."
BENCH_OUTPUT=$(cargo bench --all-features --bench benchmarks -- --sample-size "$SAMPLES" 2>&1) || true

# Initialize CSV if needed
if [ ! -f "$CSV" ]; then
    echo "timestamp,commit,branch,benchmark,time_ns,unit" > "$CSV"
fi

# Parse criterion output
# Format: "benchmark_name   time:   [low mid high]"
# Or wrapped: "benchmark_name\n                        time:   [low mid high]"
parse_benchmarks() {
    local current_name=""
    while IFS= read -r line; do
        # Line with "Benchmarking <name>" — capture name
        if echo "$line" | grep -qP '^Benchmarking [a-zA-Z]' && ! echo "$line" | grep -q "Warming\|Collecting\|Analyzing"; then
            # Commas would split the CSV row, so map them to semicolons.
            current_name=$(echo "$line" | sed 's/^Benchmarking //' | xargs | tr ',' ';')
        fi

        # Line with "time:" — extract mid value
        if echo "$line" | grep -qP 'time:\s+\['; then
            local bracket=$(echo "$line" | grep -oP '\[\K[^\]]+')
            local mid=$(echo "$bracket" | awk '{print $3}')
            local unit=$(echo "$bracket" | awk '{print $4}')

            # Normalize to nanoseconds (awk is POSIX; bc is often not installed)
            local scale
            case "$unit" in
                ps) scale=0.001 ;;
                ns) scale=1 ;;
                "µs"|us) scale=1000 ;;
                ms) scale=1000000 ;;
                s)  scale=1000000000 ;;
                *)  scale=1 ;;
            esac
            local ns
            ns=$(awk -v m="$mid" -v s="$scale" 'BEGIN { printf "%.6g", m * s }')

            if [ -n "$current_name" ] && [ -n "$ns" ]; then
                echo "$TIMESTAMP,$COMMIT,$BRANCH,$current_name,$ns,$unit"
            fi
            current_name=""
        fi
    done
}

# Append to CSV
NEW_ROWS=$(echo "$BENCH_OUTPUT" | parse_benchmarks)
if [ -n "$NEW_ROWS" ]; then
    echo "$NEW_ROWS" >> "$CSV"
    ROW_COUNT=$(echo "$NEW_ROWS" | wc -l)
    echo "Appended $ROW_COUNT benchmark results to $CSV"
else
    echo "Warning: No benchmark results parsed from output"
    echo "--- Raw output (last 20 lines) ---"
    echo "$BENCH_OUTPUT" | tail -20
fi

# Generate markdown table
{
    echo "# Benchmarks"
    echo ""
    echo "> Last run: $TIMESTAMP | Commit: \`$COMMIT\` | Branch: \`$BRANCH\` | Samples: $SAMPLES"
    echo ""
    echo "| Benchmark | Time | ns |"
    echo "|-----------|-----:|---:|"

    if [ -n "$NEW_ROWS" ]; then
        echo "$NEW_ROWS" | while IFS=, read -r ts co br name time_ns unit; do
            # Human-readable display
            display=$(awk -v t="$time_ns" 'BEGIN {
                if (t < 1e3)      printf "%.1f ns", t
                else if (t < 1e6) printf "%.1f µs", t / 1e3
                else if (t < 1e9) printf "%.1f ms", t / 1e6
                else              printf "%.2f s",  t / 1e9
            }')
            echo "| \`$name\` | $display | $time_ns |"
        done
    fi
} > "$MD"

echo "Generated $MD"
echo "Done."
