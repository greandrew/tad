---
name: adjoint-registry
description: How adjoints.toml works and how to keep it consistent — adding entries, updating hashes, resolving stale/pending/failed status, dependency order. Use when editing adjoints.toml, when tools/check_stale.py prints anything, when a forward function is renamed or deleted, or when asked "which adjoints are stale/missing/out of date".
---

# adjoint registry

`adjoints.toml` is the single list of differentiable functions. Every forward function under
`src/forward/` with AAD markers must have an entry; every entry must have a verified adjoint or a
status explaining why not.

## Entry
```toml
[[function]]
name           = "f_example"
forward        = "src/forward/f_example.hpp"
forward_sha256 = "<hash of the text between AAD-FORWARD-BEGIN/END f_example>"
adjoint        = "src/adjoint/f_example_adj.hpp"
test           = "tests/adjoint/test_f_example.cpp"
depends_on     = ["g"]
status         = "verified"      # pending | verified | stale | failed
verified_at    = "2026-09-22"
reviewer_notes = ""
```

## Tool
- `python3 tools/check_stale.py` — lists entries whose forward hash no longer matches, entries
  whose files are missing, and marked forward functions with no entry. Exit 1 if any.
- `python3 tools/check_stale.py --update <name>` — recompute and store the hash (only after verification).
- `--hook` mode runs after every edit; it only reports (exit 2 → message shown to Claude) when the
  edited file is a registered forward file whose hash changed.

## Rules
- A hash is only updated by `--update` after `verify-adjoint` passes and the reviewer approved.
- If `f` depends on `g` and `g` becomes stale, `f` is also stale (transitively). Re-derive leaves first.
- Renaming or deleting a forward function: update or remove the entry in the same commit; never leave dangling paths.
- `failed` entries block CI. `pending` entries do not, but are listed in the CI summary.
