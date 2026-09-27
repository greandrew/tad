## Review: evolve_step_adj — APPROVE

Independent SSA/TBR agree: **yes.** I worked through the forward first. My statements, per-iteration storage, early-exit chain, argument order and ARGS classes all match the adjoint. No differences.
- **Statements:** `dt = t1 − t0`. On the reuse==0 arm, `r` and `k1` come from `hydro_rhs` and a recorded bool chooses `gs[0] = +r` or `+g0`. On the reuse==1 arm, `k1 = +dydt_in`.
- **Per-iteration storage:** `hs[i]` (`+h` for i=0, the constant `hn` on retries), the clip bool `bf[i]`, `hc[i]`, the loop-carried density guess `gs[i+1]` from `rkf45_step`, `y1[i]`, `d1[i]`, `tn[i]`, and the executed count `n`.
- **Early exits:** a recorded start-derivative failure; after the loop, "attempt not finite" (`bb[n-1]`) and failure versus accept, which differ only in the non-differentiated outputs.
- **Math:** only `+`, `−` and `+x` copies are differentiated. `abs` runs on control values only. Every callee (`hydro_rhs`, `rkf45_step`, `rkf45_hnew`) is registry-verified.
- **Arguments:** everything is private; the registry's `shared` list is empty and nothing is wrapped in `aad::shared`.

Rules: R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** every reverse statement repeats its forward expression text in reverse order, reusing the same recorded bools. `rkf45_step` becomes `rkf45_step_adj` and `hydro_rhs` becomes `hydro_rhs_adj`, each with the same argument order and at the mirrored position.
- **R5:** this is the host-only form, which is allowed because the forward is `AAD_HOST`. Storage is `std::deque` with `emplace_back()` before each assignment, `n` is recorded once, and the reverse loop runs `n-1 … 0` with no exit test. Accesses to the deques filled only after the finiteness check (`tn`, `hn`, `brej`, `bre`) are always guarded by `!bb[i]` or short-circuiting.
- **R8/R9:** the greps found only plain `T`/`int`/`bool` assignments and `+x` copies, and no atomic, warp or `#if` tokens.
- **Signature:** matches DESIGN.md §4 (`T eps_rel`, then `T& h_next`, `int& status`, and the trailing `out`).

Tests (run by me):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| in Fe hcp fresh | 6.1e-10 | 8.9e-16 | ok |
| out Brg fresh | 7.9e-10 | 2.7e-15 | ok |
| in Fe hcp reuse | 5.4e-10 | 1.8e-15 | ok |
| out PPv clip | 2.0e-9 | 1.1e-14 | ok |

- Condition factor 1 throughout; 6798/6798 assertions pass and `check_stale.py` reports the registry OK. There is no V4, because the function is host-only.
- The test sets no tolerance of its own.
- **Domain:** every stage time stays below `Mtot`.
- **Reuse:** both the 0 and 1 arms are tested.
- **Clip kink (`hs == dt`):** random points are all clipped. A V1 hand point sits on the unclipped side, 5e23 from the kink, which is well over 10× the finite-difference step (about 1e21). `h == dt` exactly is a V2/V3 point.
- **Retry:** the retry point is V2/V3 only, which is correct. The retried step is a non-differentiated constant, so a finite difference in `h` measures a different function. I did not independently confirm that this point actually retries.
- **Aliasing:** does not apply, since there are no index parameters.

Findings (none blocks approval):
1. **Format, `src/adjoint/evolve_step_adj.hpp:38`:** the ARGS line lists `t private`. `t` is a scalar output slot, not an input, an in-out slot or an array output slot, and it is seeded rather than accumulated. Fix: drop `; t private`.
2. **Format nit, `src/adjoint/evolve_step_adj.hpp:37`:** some TBR items carry extra prose, such as "forward sweep only" and "recomputed identically by rkf45_step_adj". Fix: trim each item to `<name> (stmt k) <status> (R#)`. The `rkf45_step_adj` precedent was accepted with the same wording.
3. **Coverage, not a rule violation, `tests/adjoint/test_evolve_step.cpp:33-38`:** four paths are not exercised:
   - the two not-finite exits (`b_bad0` and `bb[n-1]`);
   - the failure status;
   - the `dt < 0` arm of the clip predicate.

   The first two are excluded with a stated reason: the mirrored callee adjoints produce NaN input adjoints there (0·NaN), the same exclusion `rkf45_step` has. The failure arm runs the same differentiated statements as accept. The `dt < 0` arm only changes the recorded bool, not the statements. I accept the exclusions but note them.

Tooling limits: the sandbox blocked listing anything outside this tree, so I could not diff `tests/adjoint/verify.hpp` against a pristine copy. It is included without any redefinition around it. My first build command was also blocked because it chained steps with shell operators; I reran configure, build and ctest as separate commands and they worked.

Summary for reviewer_notes: Exact mirror of evolve_step in the host-only deque form (density guess stored per iteration, retried step an R7 constant, recorded clip/finite/reject bools, n recorded, rkf45_step_adj/hydro_rhs_adj at mirrored positions); V1/V2/V3 pass on 4 cases (fresh in/out, reuse, clip; retry and h==dt as V2/V3 points); format findings: ARGS lists scalar output slot t, TBR items carry prose; badfunc/failure paths untested (documented NaN exclusion).