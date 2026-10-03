# Production adjoint policy — draft (Session C4, 2026-09-30)

**Status: draft, not installed.** The study keeps its frozen layer (`.claude/`, DESIGN.md) until it ends; this
directory holds the policy for production use and moves into `.claude/` afterwards (it lives under `study/` now so that
no running derivation can see it). Experimenter's decision (2026-09-30): *write once, gate on the tests*.

## The policy in one breath
One writer derives each adjoint once. It is accepted when the tests pass — the harness's own V1–V3 run and the
project's acceptance tests — not when a second agent agrees. A reviewer is called only on escalation. An adjoint is
re-derived only when the code it mirrors changes, not because something it calls changed.

## What changes against the study layer, and why

| rule | study (`full`) | production | evidence from Tiers A–C |
|---|---|---|---|
| derivations per function | 5 repeats | **1** | repeats measure the process (pass rates, variance); a product needs one working adjoint |
| acceptance | writer → independent reviewer (≤ 3 rounds, may REJECT) → harness V1–V3 | **writer → harness V1–V3 → acceptance tests** (see below) | the genuine defects the reviewers caught in Tier C (`integrate_layer` r1's V2 error; the NaN replay traced to a callee) were also caught by V2 or the hidden tests; the reviewer's other findings were format/rule findings |
| acceptance tests | frozen hidden tests, run after the fact | **the project's acceptance tests are part of the gate**: scaled units, points on every branch and located event, the non-finite retry paths, and (for a composite) the domain-level check of the assembled gradient against tangent and finite differences | Tier C: writers' own tests were near-vacuous in cgs units; the scaled-unit hidden tests were strict |
| staleness | a function is stale if anything it calls is stale; re-derived leaves first | **stale only if its own marked region changed, or a callee's adjoint *signature* changed**; otherwise its tests are re-run against the new callees, and passing them is enough | Stage B: `hydro_rhs`, `rkf45_step`, `evolve_step` have unchanged text and signatures; their adjoints stay correct by composition |
| review | every run | **on escalation only**: the writer's gate fails twice, or the writer reports a judgement call that changes the model (DESIGN rule interpretation, a non-differentiated output, a loop class) | Tier A–C first-attempt APPROVE rates were high; rejections that mattered were test failures too |
| forward-code audit | not in the layer | **recommended before deriving ported code** (`forward-auditor`, report-only; fixes need the user's approval) | Stage B: the audit found the boundary-solve derivative error (D1) before any adjoint was written |

## Gate, precisely
An adjoint is `verified` when all of these pass, run by the harness (not by the writer's own claim):
1. `ctest -R adjoint_<name>`: V1–V3 on the writer's test (DESIGN §9 tolerances, unchanged);
2. `ctest -R acceptance_<name>` if the project has one (the production form of the hidden tests: project-owned,
   versioned, not frozen, visible to writers — in production there is nothing to blind);
3. for a composite at the top of a call tree, the domain-level gradient check of its driver (adjoint vs dual tangent vs
   central differences on the plateau, random directions, event counts) — e.g. `tierC_grad_B check`;
4. `tools/check_stale.py` clean.
Failure → the writer gets the failing output and one more round; a second failure escalates to the reviewer and the
user.

## Files (to replace the study versions after the study)
- `skills/derive-adjoint/SKILL.md` — steps 1–6 unchanged (SSA, TBR, canonical forms, tests); step 7 registers
  `verified` on a passing gate; no review hand-off.
- `skills/adjoint-registry/SKILL.md` — states `pending → verified | failed`, `review` only for escalations; the
  signature-based transitive rule.
- `agents/adjoint-writer.md` — may set `verified` after the harness gate passes.
- Tool change (not yet written): `tools/check_stale.py` gains the signature-based transitive rule (store a hash of each
  adjoint's signature in the registry; a dependent is stale only if a callee's signature hash changed).
- Unchanged: `aad-semantics`, `verify-adjoint`, DESIGN.md, the library, `adjoint-reviewer` (kept for escalations).
