## Review: f_example_adj — APPROVE

I found no rule violations, and the V1, V2 and V3 tests pass when I run them.

**Did my own derivation match the writer's?** Yes, with no differences.
- **Forward sweep:** `ad<T> t = x1 * x2; y = aad::sin(t) + x1;`
- **Reverse sweep:** `adj(y) = aad::sin(t) + x1; adj(t) = x1 * x2;`
- **TBR:** only `t` needs to be live, because the reverse step needs cos(t). The inputs stay live under R1, and nothing needs to be stored or snapshotted.
- **ARGS:** x1 and x2 are both private. The registry `shared` list is empty.
- **Math:** `*`, `+` and `sin` (partial cos u) all have rows in `partials.md`. None has a kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- `src/adjoint/f_example_adj.hpp:6`: the signature is `(ad<T>& x1, ad<T>& x2, ad<T>& out)`, which follows the DESIGN.md §4 mapping: inputs first, then one trailing output. Qualifying the type as `aad::ad<T>` and naming the output `out` instead of `y` is harmless.
- Lines 7–8 are the TBR and ARGS block: exactly two lines in the required format, naming only the local `t`, with no prose. They agree with my step-1 conclusions.
- Lines 9–14 contain only the two sweep markers and their statements, and the reverse sweep mirrors the forward text exactly.
- Grepping for the R8 patterns (`= [a-z_]*;` and `= [a-z_]*\[`) and the R9 tokens (`atomic`, `__shfl`, `__sync`, `#if`) found nothing. Nothing is wrapped in `aad::shared`, which matches the empty `shared` list.

**Tests (run by me with `ctest -R adjoint_f_example -V`, after a clean rebuild):**
- **V1** (finite difference): max relative error 8.64e-11 over 12 points.
- **V2** (dot product): max absolute error 5.55e-17.
- **V3** (contract): ok.
- **Test file:** it includes the shared harness `verify.hpp`, which was last modified on 2026-09-23, before this derivation. Its hard-coded tolerances (1e-6, 1e-12, 1e-14) match DESIGN.md §9, and the test sets no tolerance of its own. The domain [-2,2]² is fine because the function has no constraints. No kink points are needed. The extra points are the origin, x1=0, t=π/2 (where cos t = 0) and a mixed-sign point. There are no index parameters, so no aliasing case is needed.

**Findings:** none.

**Not done: the stale-registry check.** Running `python3 tools/check_stale.py` was denied because this session cannot approve permission prompts, so I could not confirm that `forward_sha256` matches the current forward source. The forward body I read is identical to the DESIGN.md §4 example. Before setting `verified`, please run `python3 tools/check_stale.py` yourself. An earlier grep was also denied because it combined `cd` with a relative path; I got the same information by reading those files directly.

**Summary for reviewer_notes:** Independent SSA/TBR agrees; the adjoint is the exact §4 canonical mirror, R1–R9 are clean, and V1 8.6e-11, V2 5.6e-17 and V3 ok were run by the reviewer. check_stale was not run (permission denied).