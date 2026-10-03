---
name: adjoint-registry
description: How adjoints.toml works and how to keep it consistent — adding entries, updating hashes, the pending/review/verified/failed state machine, dependency order. Use when editing adjoints.toml, when tools/check_stale.py prints anything, when a forward function is renamed or deleted, or when asked "which adjoints are stale/missing/out of date".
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
depends_on     = ["g"]           # other registered functions called by this one
shared         = []              # arguments accessed via aad::shared(...) (DESIGN §8, R9)
profile        = "host"          # only for AAD_HOST (host-only) functions, DESIGN R5; omitted otherwise
status         = "verified"      # pending | review | verified | failed
verified_at    = "2026-09-22"
reviewer_notes = ""
```

## State machine (the only way `status` changes)
| status | meaning | who sets it | CI |
|---|---|---|---|
| `pending` | entry exists, adjoint not derived yet; hash may be empty | whoever registers the forward function | passes, listed as `PENDING:` |
| `verified` | the gate passed: V1–V3, acceptance tests, the domain check for top-level composites | `adjoint-writer` (derive-adjoint step 7) | passes |
| `failed` | the gate failed twice | `adjoint-writer`, with the failing output in `reviewer_notes` | **fails** |
| `review` | escalated: a failed entry or a model-changing judgement call awaits the reviewer | the main agent | passes |

- `stale` is **derived** by `check_stale.py` (stored hash ≠ current hash of the marked region);
  it is never written to the file. A stale entry fails CI whatever its status.
- The hash means "the forward text this adjoint mirrors". The writer sets it with `--update` at
  derivation time; nobody edits it by hand. `verify-adjoint` never changes status.
- On escalation the reviewer is read-only; its verdict text is authoritative and the main agent transcribes it.

## Tool
- `python3 tools/check_stale.py` — lists STALE (incl. transitive), MISSING files, MISSING MARKERS,
  UNREGISTERED forward functions and dependencies, FAILED entries. Exit 1 if any. `PENDING:` lines
  are informational.
- `python3 tools/check_stale.py --update <name>` — recompute and store the hash (writer, step 7).
- `--hook` mode runs after every Edit/Write; it reports (exit 2 → message shown to Claude) when the
  edited file is a registered forward file whose stored hash no longer matches, or a forward file
  containing a marked function with no registry entry. Entries with an empty hash are ignored.

## Rules
- If `f` depends on `g` and `g`'s **adjoint signature** changes, `f` is stale; re-derive leaves first. If only `g`'s
  body changed, `f` is not stale: re-run `f`'s tests (and acceptance tests) against the new `g_adj`; passing is enough.
- Renaming or deleting a forward function: update or remove the entry in the same commit; never leave dangling paths.
- `failed` and stale entries block CI. `pending` and `review` do not, but are listed in the CI summary.
