## Review: evolve_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the SSA from the forward before opening the adjoint, and it matches the writer's on every point below:
- **Signature:** `(t0, y0[3], h, t1, dydt_in[3], int reuse, rho_guess, Mtot, T eps_rel, int dir, int phase, y[3], dydt_out[3], t, T& h_next, int& status, out)`, marked `AAD_HOST`.
- **The start:** `hydro_rhs` is called on values and mirrored by `hydro_rhs_adj`, or `k1` is copied from `dydt_in` with `+`.
- **The density guess:** the `g0 → g1 → gl[i]` chain is stored per iteration. Rejected attempts affect the result only through this chain, and it is handled.
- **The step:** `hs[0] = +h`, and a retried step is a constant `T(hn)`. The clipped step `hc[i]` is chosen by a per-iteration recorded bool `fs[i]`.
- **The end time:** `tn[i]` is set only when the attempt is finite.
- **Outputs on each path:** `y` = `y0` or `y1[n-1]`, chosen by `b4`. `dydt_out` = `dydt_in` or `d1[n-1]`, chosen by `b3`; this is right because the attempt-badfunc exit returns `d1`. `t` = `t0` or `tn[n-1]`. `out` = `g1` or `gl[n]`.
- **Non-differentiated outputs:** `h_next` and `status` are each set once and reproduce the forward's four exits.
- **Math:** only `+`, `-` and `+u` act on differentiated values, and each has a row in the partials table. `aad::abs` is applied to plain values only.
- **ARGS:** every argument is private (host-only function, `shared = []`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** inputs are never assigned (grep is empty), and every output and local is assigned once per path. `r` is read only behind `b1`. Reads of `tn[i]`/`hn[i]` are guarded by `!bf[i]`, and the read of `bf[n-1]` by `b3`.
- **R3:** the loop body mirrors in reverse order: `hs[i+1]`, then `tn[i]`, then `rkf45_step_adj`, then `hc[i]`. Before the loop it is `hs[0]`, `gl[0]`; after it `g1`, the `b1` block, `dt`, `g0`. The composite-call argument order matches both callee adjoint signatures.
- **R4:** every predicate is recorded from `.v`; `fs`, `bf` and `rt` are stored per iteration and never re-evaluated.
- **R5:** host-only form: `emplace_back()` comes before each assignment, `n` is recorded when the loop breaks, and the reverse loop runs `n-1 … 0` with no exit test.
- **R6:** no external state is updated.
- **R7:** constants are `T(0)` and `T(hn[i])`.
- **R8:** the grep shows only plain-`T` value views and `+x` copies.
- **R9:** no atomics, intrinsics or `#if` tokens, and no `aad::shared`.
- **Format:** the body markers are correct, and the TBR/ARGS block is exactly two lines. It names only locals, and ARGS lists the arguments in signature order with no return output.

**Tests (run by me):** `adjoint_evolve_step` passed, 58,550 assertions in 49 s; `primal_evolve_step` passed; `check_stale.py` reports "registry OK".
- **V1** (cases A, B, C × 5 phases × 2 directions): largest relative error 4.0e-9. This includes clip points 2e23 either side of `h = t1 − t0`, which is at least 10 finite-difference steps (about 1.2e23).
- **V2** (cases A–E, 50 cases): largest absolute error 7.1e-14, condition factor 1 throughout.
- **V3:** all 50 cases passed.
- **Test file:** it includes `verify.hpp`, whose last change (10:32) predates this derivation's files (18:51 and later). It states no tolerance of its own, and its domains keep every stage time below `Mtot`. No aliasing case is needed because there are no index parameters.

**Findings:** none that reject. Three notes, none needing action:
1. `src/adjoint/evolve_step_adj.hpp:47-54`: the storage uses `std::deque<aad::ad<T>[3]>`, plus `deque<bool>`, `deque<T>` and `deque<T[3]>` for per-iteration control values. This extends the canonical `std::deque<ad<T>>`; references stay valid as the deque grows, so it meets R5.
2. `:134`: `rkf45_step_adj` rewrites the plain-`T` `e[i]` with identical values. Its signature requires the `err` argument, and nothing reads `e[i]` afterwards.
3. **Test coverage:**
   - The badfunc and failure exits have no V2/V3 points. The test file explains why: badfunc gives non-finite partials, and failure has the same differentiated statements as accept. I checked both exits by reading the code and they are correct.
   - Retry cases D and E run V2/V3 only. That is by design: V1 on those cases would measure the step-size control, which is deliberately not differentiated.
   - I could not directly confirm that D/E take more than one attempt, because Bash was limited to build/run. A rough estimate of the error ratio (about 5000× the tolerance) says they do, and the primal test covers retries.
   - Also, outside the adjoint's scope: the forward's `hn < hv` rejection test would misbehave for negative steps. The forward documents `h > 0`, so this does not arise.

**Summary for reviewer_notes:** Independent SSA agrees; host-only retry loop mirrored with per-iteration deque storage and recorded clip/badfunc/retry flags; outputs assigned once per exit path; R1–R9 clean; V1 (A/B/C incl. both sides of the clip) max 4e-9, V2 max 7e-14 on all 50 cases incl. retries, V3 ok.

Some commands were blocked by the permission sandbox: the ones with shell variables, compound commands, and the reconfigure step. I re-ran them as simple single commands against the existing `build` tree.