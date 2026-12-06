#!/usr/bin/env bash
# One command for the presentation: the microbiome pipeline with the live `clawbio observe` page.
#
#   bash scripts/demo_microbiome_observe.sh --demo --output out/show-demo
#   bash scripts/demo_microbiome_observe.sh --input READS --metadata SHEET.csv \
#        --kraken2-db DB --compare mother,infant --threads 8 --output out/show-real
#
# Every argument is passed to `clawbio run microbiome-pipeline` unchanged. The script:
#   1. starts the observer web page (http://127.0.0.1:$CLAWBIO_OBSERVE_PORT, default 8765) and opens it;
#   2. runs the pipeline, each step held open CLAWBIO_DEMO_PACE seconds (default 1; 0 = full speed).
#      The pace never changes what a skill computes;
#   3. saves the run as one self-contained page next to the output folder (<output>.observe.html),
#      outside it so the run's checksums stay valid, and opens the report.
# The observer keeps serving until you press Ctrl-C.
set -euo pipefail
cd "$(dirname "$0")/.."

out=""
prev=""
for a in "$@"; do
  [ "$prev" = "--output" ] && out="$a"
  case "$a" in --output=*) out="${a#--output=}" ;; esac
  prev="$a"
done
if [ -z "$out" ]; then
  echo "usage: bash scripts/demo_microbiome_observe.sh [pipeline flags] --output DIR" >&2
  exit 2
fi

port="${CLAWBIO_OBSERVE_PORT:-8765}"
export CLAWBIO_DEMO_PACE="${CLAWBIO_DEMO_PACE:-1}"

opener=""
if command -v open >/dev/null 2>&1; then opener=open
elif command -v xdg-open >/dev/null 2>&1; then opener=xdg-open
fi

uv run python clawbio.py observe --web --port "$port" &
observer=$!
trap 'kill "$observer" 2>/dev/null || true' EXIT INT TERM
sleep 2

status=0
uv run python clawbio.py run microbiome-pipeline "$@" || status=$?

page="${out%/}.observe.html"
uv run python clawbio.py observe export --latest -o "$page" || echo "observer page not written" >&2
echo "Pipeline exit code: $status"
echo "Report:        $out/report.html"
echo "Observer page: $page (saved copy)   live: http://127.0.0.1:$port/"
if [ -n "$opener" ] && [ -f "$out/report.html" ]; then "$opener" "$out/report.html"; fi

echo "Observer still running. Press Ctrl-C to stop it."
wait "$observer" || true
exit "$status"
