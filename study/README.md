# study/ — evaluation harness for the paper

Read `PROTOCOL.md` first; it is normative. `HANDOFF.md` says where the study stands and what comes next. Quick reference:

```
study/run_derivation.sh <tier> src/forward/<file>.hpp::<name> <variant> <repeat>   # one blinded run
study/run_batch.sh <tier> <variant> <repeats> <file>::<name>...                   # sequential runs, leaves first
study/collect.py                                   # validate records → results/summary.csv, results/tables/
study/bench/run_perf.sh <tier> [name ...]          # timing → results/perf/<tier>/<name>.json
study/selftest_blinding.sh [<file>::<name>]        # Gate E0: a denied read is flagged
study/check_blinding.py results/runs/**/r*.json    # re-run the transcript check on records
```

Environment knobs are documented in each script's header. Records follow
`schema/run.schema.json`; variants live in `variants/`; denied directories in `denied_paths.txt`.
The harness needs Python 3.11+ (`tomllib`), `jsonschema`, CMake, a C++20 compiler, and a Claude
Code binary (`CLAUDE_BIN`, `PATH`, or the VS Code extension's).
