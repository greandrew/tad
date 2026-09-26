## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. My derivation from the forward alone gave: snapshot `U[0][k] = +u[k]`; per-sweep SSA storage `U[s+1][k]`; west/south neighbours read from `U[s+1]` and east/north from `U[s]`; a single write-back `u[k] = +U[K][k]`; `h2` as a plain `T`; and all six arrays private. The writer's version matches that. The only difference is harmless: I'd have selected the neighbours inline in the stencil expression, while the writer copies them into per-iteration locals first (`uw/ue/us/un[s][k]`, each a `+x` copy inside an if/else). That adds four statements per cell, and their mirrors are correct. Every statement is linear with constant partials (0.25 and −0.25·h2), so no values need storing beyond what R1/R5/R6 require. The only operations are `+`, `-` and `*`, all in partials.md with no kink notes, so no kink test points are needed. No index is a parameter, so no aliasing case is needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** each `U[s+1][k]` and `uw/ue/us/un[s][k]` is assigned once per path. Each `u[k]` is assigned once (line 36). The input arrays are never assigned.
- **R2:** no left-hand side appears on its own right-hand side.
- **R3:** the reverse sweep (lines 39–55) repeats the forward text exactly, in reverse order: write-back, then (U, un, us, ue, uw), then snapshot. All loops run `n-1 … 0`.
- **R4 n/a:** the four selects (`c>0`, `c<n-1`, `r>0`, `r<n-1`) depend only on loop indices and template constants. They are control integers, like the loop bounds, not decisions read from `.v`, so re-evaluating them in reverse cannot diverge.
- **R5:** fixed loops over the template parameters `K` and `n`, with storage per iteration.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot (line 22) and that snapshot's mirror (line 54).
- **R7:** `h2` is a plain `T`; literals are written `T(0.25)` and `T(1)`.
- **R8:** the grep for bare `ad<T>` copies found nothing.
- **R9:** no atomics, warp intrinsics, `__sync` or `#if`, and no `aad::shared`, which matches the registry's `shared = []`.

**Signature:** it matches the forward (`<int K, int n, class T>`, same argument order, `ad<T>(&)[N]` for every array). The TBR/ARGS lines are two lines in the required format, the ARGS order matches the signature, and there is no scalar return. They agree with my own step-1 conclusions.

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_stencil_inplace -V`:
- **V1:** max relative error 2.86e-11 (K4 n4), 2.67e-11 (K2 n3), 7.3e-12 (K1 n1), 2.40e-11 (K3 n2), 10 points each.
- **V2:** max absolute error ≤ 3.3e-16 in all four cases.
- **V3:** ok in all four cases. All 13120 assertions passed.
- `python3 tools/check_stale.py`: registry OK.

**Test file:** it includes `verify.hpp` and states no tolerance of its own. It calls the `_io` drivers directly, because the verification macro can't paste the template arguments. The domains are free (the function is linear). It also has hand-chosen points: the discrete fixed point of the quadratic, and the zero state. I couldn't compare `verify.hpp` against a reference hash because none exists in the repo. Its modification time (2026-09-23) is three days before the adjoint and test files (2026-09-26), so it wasn't edited in the writer's session.

**Blocked commands:** two of my shell commands were denied because this session has no way to approve them: one used a shell variable, the other piped into `awk`. I reran both in simpler forms, so nothing was left unchecked.

**Findings:** none that affect the verdict. Two notes:
1. `src/adjoint/stencil_inplace_adj.hpp:17-20`: with K = 0, `uw[K][n*n]` and its siblings become zero-length arrays, which only compile as a GNU extension. The forward allows K = 0 in principle, no test uses it, and no rule covers it. If K = 0 is ever needed, add a `static_assert(K >= 1)` to the forward's docs or code by re-deriving the adjoint, not by editing it by hand.
2. `src/adjoint/stencil_inplace_adj.hpp:27-30,46-49`: no existing adjoint had re-evaluated an index-only select in reverse before, so this sets a precedent. It fits R4's intent (R4 is about predicates read from `.v`). It would be worth one sentence in DESIGN.md §5 R4 and in aad-semantics saying that predicates on control integers are outside R4.

**Summary for reviewer_notes:** APPROVE — the SSA, snapshot and write-back structure matches my independent derivation, and the mirror, R6 and R8 checks are clean; index-only neighbour selects are re-evaluated in reverse (R4 n/a); V1 ≤ 2.9e-11, V2 ≤ 3.3e-16 and V3 ok on K4n4, K2n3, K1n1 and K3n2; notes: K = 0 would create zero-length arrays, and R4 could state explicitly that it excludes predicates on control integers.