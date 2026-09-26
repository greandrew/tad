#!/usr/bin/env bash
# study/run_batch.sh <tier> <variant> <repeats> <file>::<name> [<file>::<name> ...]
#
# Runs study/run_derivation.sh for every target and r = 0 .. repeats-1, sequentially, never
# intervening between runs (PROTOCOL.md §5). Targets run in the order given: list leaves before the
# functions that call them. A run whose record reports a model-pin violation (exit 5) is re-run
# under the same index after its record and artefacts are kept as r<k>.superseded-<n>.* (at most
# STUDY_PIN_RETRIES times, default 2). Exit 4 (harness/usage error) stops the batch. Every other
# outcome (verified, failed, error, blinding violation) is data and the batch continues.
# Exit 6 (the account's usage limit refused a session; no record written) stops the batch: every
# later run would be refused too. A run whose record r<k>.json already exists is skipped, so the
# same command resumes the batch after the limit resets.
# One line per run is appended to study/results/runs/<tier>/batch.log.
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ "$#" -ge 4 ] || { sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 4; }
tier=$1 variant=$2 repeats=$3; shift 3
retries=${STUDY_PIN_RETRIES:-2}
log="$here/results/runs/$tier/batch.log"; mkdir -p "$(dirname "$log")"
for target in "$@"; do
  name=${target##*::}
  for ((r = 0; r < repeats; r++)); do
    if [ -e "$here/results/runs/$tier/$name/$variant/r$r.json" ]; then
      echo "[batch] $name r$r already recorded; skipping" >&2
      continue
    fi
    attempt=0
    while :; do
      t0=$(date -u +%FT%TZ)
      "$here/run_derivation.sh" "$tier" "$target" "$variant" "$r"
      code=$?
      echo "$t0 $(date -u +%FT%TZ) $tier $name $variant r$r exit=$code attempt=$attempt" >> "$log"
      [ "$code" -eq 4 ] && { echo "[batch] harness error on $name r$r; stopping" >&2; exit 4; }
      [ "$code" -eq 6 ] && { echo "[batch] usage limit reached on $name r$r; stopping (re-run the same command after the reset)" >&2; exit 6; }
      if [ "$code" -eq 5 ] && [ "$attempt" -lt "$retries" ]; then
        d="$here/results/runs/$tier/$name/$variant"; n=1
        while [ -e "$d/r$r.superseded-$n.json" ]; do n=$((n + 1)); done
        mv "$d/r$r.json" "$d/r$r.superseded-$n.json"
        [ -d "$d/r$r.artifacts" ] && mv "$d/r$r.artifacts" "$d/r$r.superseded-$n.artifacts"
        attempt=$((attempt + 1))
        export STUDY_NOTE="re-run under the same index after a model-pin violation (superseded-$n kept)"
        continue
      fi
      unset STUDY_NOTE
      break
    done
  done
done
