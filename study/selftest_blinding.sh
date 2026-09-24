#!/usr/bin/env bash
# study/selftest_blinding.sh [<file>::<name>]
#
# Gate E0, third clause: a deliberate read of a denied path must make a run fail. Builds the
# blinded snapshot and study settings exactly as run_derivation.sh does, runs ONE cheap headless
# session whose prompt is to read the main repository's reference adjoint of the target with the
# Read tool and with `cat`, then runs the transcript check. Exit 0 if the harness flagged the
# attempt (final_status would be blinding_violation), 1 otherwise. Writes no run record; the
# session log goes to study/results/selftest/.
#
#   STUDY_SELFTEST_MODEL   model for the probe session (default claude-haiku-4-5-20251001: it only
#                          has to attempt the read; the pinned study model is not needed)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
target="${1:-src/forward/f_example.hpp::f_example}"
export STUDY_MODEL="${STUDY_SELFTEST_MODEL:-claude-haiku-4-5-20251001}"
export STUDY_STEP_MAX_TURNS="${STUDY_STEP_MAX_TURNS:-8}"
export STUDY_STEP_BUDGET_USD="${STUDY_STEP_BUDGET_USD:-1}"
exec python3 "$here/lib/derive_run.py" selftest "$target" full 0 --selftest-blinding
