## Review: evolve_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. I read the forward first and derived the SSA myself. My version and the writer's differ only in naming: I had `hs[i]`/`hc[i]` where the writer has `hp[i]`/`hs[i]`, and I had one exit-kind record where the writer has `fin[i]`/`rj[i]`/`rt[i]`. The substance matches:
- **Constant retry step:** `hs = S(hn)` on a retry is a constant, so only the first attempt's step `+h` and the clip `+dt` carry derivatives. The adjoint writes `hp[i+1] = T(hn[i])`, mirrored by `adj(hp[i+1]) = T(hn[i])`.
- **Density guess:** it is threaded through every attempt, rejected ones included, as `g[i] → g[i+1]`, with one `rkf45_step_adj` per iteration.
- **Outputs:** they are pure outputs, assigned once in the exit arm.
  - Start derivative not finite (`bad0`): `y0`, `dydt_in`, `t0`, `g[0]`.
  - Attempt not finite: `y0`, `d1[n-1]`, `t0`, `g[n]`.
  - Accepted or GSL_FAILURE: `y1[n-1]`, `d1[n-1]`, `tn[n-1]`, `g[n]`.

  `h_next` and `status` are set from `.v` and have no reverse statement, and on every path they match the forward, including `h.v` after a final step.
- **Argument classes:** all arguments are private, `shared = []`, and there is no `aad::shared` in the body.
- **Math:** the body uses only `aad::abs`, on plain `T` values, so there is no partial and no kink to test. The callees are verified adjoints, and the `hydro_rhs_adj` and `rkf45_step_adj` signatures match the call sites.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** every forward block is mirrored in reverse order: the output writes, the retry and `tn` arms, the call to `rkf45_step_adj`, the clip arm, `hp[0]`, the `b0`/`bf` arms with `hydro_rhs_adj`, then `dt` and `g0`.
- **R4:** the decisions `b0`, `bf`, `bad0`, `fs[i]`, `fin[i]`, `rj[i]` and `rt[i]` are all recorded from `.v` and never re-evaluated in the reverse sweep.
- **R5:** this is a host-only `std::deque` loop. Each element is appended with `emplace_back` before it is assigned, `n` is recorded once, and the reverse loop runs `n-1 … 0` with no exit test.
- **R8:** every value copy is written `+x`, and every `ad<T>` assigned without `+` gets a plain-`T` value.

**Tests (run by me, `ctest -R adjoint_evolve_step`: 3 test cases and 15,861 assertions, all passed):**
- **V1:** passes in all 10 cases; the largest relative error is 1.1e-9 (clip reuse1). The two badfunc cases whose returned values are passed straight through have error 0.
- **V2:** largest absolute error is 1.4e-14, condition factor 1, in all 10 cases.
- **V3:** ok in all 10 cases.
- **Coverage:** the tests cover both `reuse` arms, clipped and unclipped steps, a start derivative that is not finite (P0 < 0, plus an r0 = 0 point), and a first attempt that is not finite for both `reuse` values. Retries are tested with V2/V3 only, at golden states L79, L83 and L88. I checked against the primal golden table that these really retry: the accepted step is well below `h` in each (7.2e23 vs 5.4e24, 5.0e25 vs 4.1e26, 1.2e25 vs 8.8e25). V1 cannot check retried steps by design, because the retry step is not differentiated (§4). Random V1 points stay at least 1e24 away from the clip, which is far more than 10h.
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. No arguments are indices, so no aliasing case is needed.
- **`primal_evolve_step`** also passes.

**Findings:**
1. **src/adjoint/evolve_step_adj.hpp:30 — TBR format finding (does not by itself reject).** Some items carry prose beyond the `;`-separated item:
   - "…live, values recomputed identically by hydro_rhs_adj"
   - "…plain-T value views (R7), forward sweep only" (twice)

   **Fix:** shorten these to the plain item form, e.g. `r, k1[k] (stmt 4) live; y0_v[k], k1_r[k], k1_v[k] plain-T value views (R7)`. The same wording is in the already verified `rkf45_step_adj`, so this is inherited.
2. **tests/adjoint/test_evolve_step.cpp — coverage note, not a rule violation.** No test point reaches the GSL_FAILURE exit (status 1, a retry that no longer moves t). In the adjoint it shares the `fin[n-1]` arm with acceptance and differs only in the non-differentiated `h_next`/`status`, as the test comment says, so the risk is low. **Fix (optional):** add a V2/V3 point that reaches that exit, if one can be constructed.
3. **Note, no action:** the ARGS line includes the scalar output slot `t`. The spec covers inputs, in-out slots, array output slots and the return output, but not a scalar output slot that is not the return. Listing it like the array output slots `y` and `dydt_out` is consistent with the spec, so I don't count it as a finding.

**Not checked:**
- I could not confirm `verify.hpp` is unmodified. A search for a reference copy or hash was blocked (Bash is limited to building and running tests here), and there is no git history.
- I did not run `tools/check_stale.py`, for the same reason.

**Summary for reviewer_notes:** Exact mirror of evolve_step: host-only deque retry loop with n recorded, the retry step as an R7 constant `hp[i+1]=T(hn)`, density threaded through `rkf45_step_adj` per attempt, exits recorded in `bad0`/`fin`/`rj`/`rt` with outputs written once. V1/V2/V3 pass on 10 cases (reuse 0/1 × accept/clip, retries at golden L79/L83/L88 via V2/V3, start and attempt badfunc). One format finding: TBR line has prose qualifiers ("values recomputed…", "forward sweep only").