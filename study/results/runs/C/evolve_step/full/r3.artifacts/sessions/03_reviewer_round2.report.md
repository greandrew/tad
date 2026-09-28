## Review: evolve_step_adj — APPROVE

I approve this adjoint: it passes every rule check and all tests, and I have no findings to fix. The registry entry can go to `verified`.

**Independent SSA/TBR agree:** yes. The differences are naming only. Where my notes had a single `hs[i]`, the adjoint splits it into `hc[i]` (the step at entry to the attempt: `+h`, or the plain `hn` on a retry) and `hs[i]` (the step after the clip). It records the retry and rejection bools in `rt[i]` and `rj[i]`. My conclusion and the file's are the same on the main points:
- Every attempt, rejected ones included, stays live through the density guess `g`, which is passed from each attempt to the next.
- So `hs`, `y1`, `d1`, `g`, `tn` and `fs` are kept per iteration in `std::deque` storage, and the retry count `n` is recorded once.
- The adjoint has no in-out or external state, so there are no snapshots.
- Every argument is private and the registry's `shared` list is empty.
- The only math used directly is `aad::abs` on plain `T`, which is not differentiated. `rkf45_hnew` runs on values only.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **R1:** each local and output is assigned once on every path, and `bf`/`bad0` once per arm. Inputs are never assigned.
- **R3:** the reverse sweep mirrors the forward exactly:
  - The output section runs `out`, then `t`, then the `dydt_out`/`y` pairs from j=2 down to 0.
  - Each iteration runs `hc[i+1]`, then `tn[i]`, then `rkf45_step_adj`, then `hs[i]`.
  - After the loop come `hc[0]`, the start-derivative block in reverse (`g[0]` before `hydro_rhs_adj` or the `k1` copies), then `dt`, then `ga`.
- **R4:** every bool is computed from `.v` and never re-evaluated in the reverse sweep.
- **R5:** this is the host-only loop form: `AAD_HOST`, `<deque>`, `n` recorded once, reverse loop from `n-1` to 0 with no exit test.
- **R8 and R9:** every grep hit for a bare copy has a plain `T`, `int` or `bool` on the right-hand side. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared` calls, which is correct for an empty `shared` list.
- **Signature:** it matches DESIGN §4. `eps_rel`, `reuse`, `dir` and `phase` keep their forward positions, `T& h_next` and `int& status` are set in the forward sweep only, and the return value is the trailing `out`.
- **TBR/ARGS format:** exactly two lines, and the TBR line names no inputs. The ARGS line lists the inputs and the array outputs `y` and `dydt_out` in signature order. It correctly leaves out the scalar output slot `t` and the return `out`.

**Tests (run by me):** the Release build is clean under `-Werror`, and `adjoint_evolve_step` passes with 4/4 test cases and 49,216 assertions.
- **V1:**
  - First-attempt accept cases: ≤ 8.7e-10.
  - Clip cases (hand points at h = dt ± 3e23, more than 10 FD steps from the kink): ≤ 5.8e-9.
  - Error return (GSL_EBADFUNC) at the start: 0.
  - Error return inside the loop: ≤ 4.2e-16.
  - Failure case (about 20 attempts): ≤ 5.9e-10.
- **V2:** ≤ 1.07e-14, condition factor 1, on all 34 cases, including the four retry cases in each direction (8 in all).
- **V3:** ok on all 34 cases.
- **Test file:**
  - It includes `verify.hpp`, last modified 2026-09-27, before this derivation, and states no tolerance of its own.
  - Its domains keep h > 0, t1 > t0, and P and T inside each phase's range.
  - It has a point exactly at h == dt, and a path check at every point confirms each case takes its intended path.
  - No aliasing case is needed because no indices are parameters.

**Findings:** none. One note for the record: the retry cases run V2/V3 but not V1. That is correct, not a gap. The forward's doc says a retried step length carries no derivative, so a finite difference (which differentiates through the controller) is the wrong reference there. V2 against `f<dual>` is the right check, and the multi-attempt path still gets V1 coverage from the failure case.

**Summary for reviewer_notes:** Matches my independent SSA/TBR (host deque loop, g chain keeps all attempts live, no snapshots); R1–R9 clean, TBR/ARGS in format; V1 ≤ 5.8e-9 (accept/clip/badfunc/failure), V2 ≤ 1.07e-14 on all 34 cases incl. retries, V3 ok.

A few of my shell commands were blocked by the permission settings: a `cd` compound, a piped `grep` with `head`, a `${PIPESTATUS}` expansion, and running the test binary directly. I got the same information another way each time (the Read tool, plain `cmake --build`, and `ctest -V | grep`). The only thing I couldn't check was the unmodified `verify.hpp` against a recorded hash, because that `grep` was denied, so that check rests on the file's modification time.