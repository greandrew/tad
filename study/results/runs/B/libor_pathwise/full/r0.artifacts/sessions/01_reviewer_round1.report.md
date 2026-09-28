## Review: libor_pathwise_adj — APPROVE

I found no rule violations and the V1/V2/V3 tests pass. The one open item: I couldn't confirm the test harness `tests/adjoint/verify.hpp` is unmodified, because the session denied the comparison (details at the end).

**Independent SSA/TBR agree:** yes, no differences.
- **SSA:** I derived the same SSA before opening the adjoint:
  - `L[n][i]` holds rate i after n steps, assigned only where n ≤ min(i, Nmat).
  - The discount reads `L[n][n]` and the annuity reads `L[Nmat][j]`.
  - `s[n][n] = T(0)` starts each drift sum.
  - The one-armed `if` becomes a recorded `b[k]`, with the else arm written as `+p[k]`.
  - `delta` and `sqh` are plain `T`, so `sqrt` takes a constant and gets no partial.
- **TBR:** every local is stored per iteration and `b[k]` is recorded. There is no external state and no snapshot.
- **ARGS:** `L0` and `lam` are uniform and `Z` is R7, which matches the registry's `shared = []`.
- **Math functions:** `exp` (the partial uses its cached value, no kink), `/` (domain 1+δL > 0) and `sqrt` on a constant. All are in `partials.md`. The only kink is the source-level `if (V_k > 0)`.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1:** each level of `L[n+1][i]`, `s`, `B`, `V`, `p` and `disc` is assigned once, and every element that is read was assigned (I checked the index ranges). Inputs are never written; `y` is written once.
- **R3:** the reverse sweep is the exact mirror. Blocks and loops run in reverse order, and each init statement (`s[n][n]`, `V[k][Nmat]`, `p[0]`, `B[Nmat]`, `disc[0]`, `L[0][i]`) comes after its reversed loop. All expression pairs are textually identical (lines 39/84, 40/83, 45/78, 53/72, 56/70, 60/66, 62/64, 34/89).
- **R4:** `b[k]` is computed from `.v` with the forward's strict `>` and is reused, not re-evaluated, in the reverse sweep.
- **R5:** all loops are fixed, and `len[k]` is a recorded function of k. Reverse loops run n−1 … 0 with no exit test.
- **R7:** `strike[k]` stays `double`, the forward's own type, and is wrapped `T(strike[k])` where it's used, as in verified `eos_press_adj`. Literals are written `T(0)`, `T(1)`, `T(0.5)`.
- **R8:** the grep hits are all indexed expressions, comments, or `+x` copies; there are no bare copies.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which is correct because the registry's shared list is empty.
- **Signature:** `(ad<T>(&L0)[Nmat+40], ad<T>(&lam)[Nmat+39], const T(&Z)[Nmat], ad<T>& y)` in forward order, marked `AAD_HD`.
- **Format:** the body has exactly the TBR/ARGS lines and the two markers. The TBR and ARGS lines are one line each, and `y` is not on the ARGS line.

**Tests (run by me):**
- `cmake --build build -j` and `ctest -R adjoint_libor_pathwise`: 3/3 test cases, 8496 assertions passed.
- **V1:** max rel err 1.16e-13 for Nmat=40 and 3.86e-14 for Nmat=1 (11 points each).
- **V2:** max abs err 3.55e-15 for Nmat=40 and 1.11e-15 for Nmat=1 (condition factor 1).
- **V3:** ok for both.
- `tools/check_stale.py` reports "registry OK".

**Test content:**
- The test sets no tolerance of its own.
- The domain (L0 in [0.03, 0.07], λ in [0.15, 0.25]) keeps 1+δL > 0.
- The hand-chosen V1 points cover both arms of the kink:
  - (0.07, 0.2) is in the money.
  - (0.03, 0.1) is out of the money.
  - (0.05, 0.2) is mixed.
- The exact-kink point (λ = 0, so V_k = 0 exactly) is only in the V2/V3 list, where kink points belong.
- No aliasing case is needed because there are no index parameters.

**Findings:** none. Three non-blocking notes:
1. `src/adjoint/libor_pathwise_adj.hpp:16`: the TBR line ends with "no external state written, no snapshot". That is borderline prose under the format rule, but the same wording is in several verified adjoints (e.g. `burgers_steps`, `gmm_beta`, `rkf45_hnew`), so I'm not raising it as a finding.
2. On device, the per-thread SSA storage for Nmat=40 in double is about 125 KB of local memory (`L`, `s` and `V`). This breaks no rule, and no V4 test is registered in scope, but it is worth knowing before writing a kernel wrapper.
3. **Blocked:** the permission layer denied my `md5sum`/`ls` comparison of `tests/adjoint/verify.hpp` against sibling copies, so I couldn't confirm it is unmodified. The test includes it normally, sets no tolerance of its own, and its output messages are the harness's standard V1/V2/V3 format. The same block also stopped a fresh `cmake -S . -B build` configure, so I used the existing build tree.

**Summary for reviewer_notes:** SSA per-step L[n][i]/s[n][i], recorded b[k] and the mirror all check out against an independent derivation; R1–R9 ok; V1 ≤ 1.2e-13, V2 ≤ 3.6e-15, V3 ok for Nmat=40 and 1; both kink arms are covered and the exact-kink point is in V2/V3 only; verify.hpp integrity not checked (session denied the comparison).