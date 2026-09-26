#!/usr/bin/env bash
# study/run_derivation.sh <tier> <file>::<name> <variant> <repeat> [--keep]
#
# One blinded derivation run (study/PROTOCOL.md). Fresh non-interactive Claude Code sessions
# (`claude -p --output-format json`, model pinned with --model, permission deny rules from a
# generated study settings file), writer -> reviewer loop of at most 3 rounds, the harness's own
# verify-adjoint at the end, transcript scan for reads of denied paths, and a record at
# study/results/runs/<tier>/<name>/<variant>/r<repeat>.json (study/schema/run.schema.json).
#
# Environment (all optional):
#   CLAUDE_BIN              path to the claude binary (default: PATH, then the VS Code extension's)
#   STUDY_MODEL             model id for every session      (default claude-fable-5-1, PROTOCOL.md)
#   STUDY_EFFORT            --effort level                  (default: variant file, else high)
#   STUDY_WORK              snapshot directory root         (default /tmp/aad-study)
#   STUDY_STEP_BUDGET_USD   --max-budget-usd per session    (default: none)
#   STUDY_STEP_MAX_TURNS    --max-turns per session         (default: none)
#   STUDY_STEP_TIMEOUT_S    wall-clock cap per session      (default: none)
#   STUDY_KEEP=1            keep the snapshot directory
#
# Exit codes: 0 verified, 1 failed, 2 error, 3 blinding violation, 4 usage/harness error.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ "$#" -lt 4 ]; then
  sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'
  exit 4
fi
exec python3 "$here/lib/derive_run.py" "$@"
