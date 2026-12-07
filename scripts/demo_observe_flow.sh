#!/usr/bin/env bash
# Demo for `clawbio observe`: two skills as one run, each step held open for
# CLAWBIO_DEMO_PACE seconds (default 2) so it can be followed live.
#
#   terminal 1:  uv run python clawbio.py observe --web
#   terminal 2:  bash scripts/demo_observe_flow.sh
set -euo pipefail
cd "$(dirname "$0")/.."

export CLAWBIO_DEMO_PACE="${CLAWBIO_DEMO_PACE:-2}"
# One TRACEPARENT for both runs, so the viewer shows them as a single chain.
TRACEPARENT="$(uv run python -c 'import secrets; print(f"00-{secrets.token_hex(16)}-{secrets.token_hex(8)}-01")')"
export TRACEPARENT

uv run python clawbio.py run pharmgx --demo --output out/observe-demo/pharmgx
uv run python clawbio.py run nutrigx --demo --output out/observe-demo/nutrigx
