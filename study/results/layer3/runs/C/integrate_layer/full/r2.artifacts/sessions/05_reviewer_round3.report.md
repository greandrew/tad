## Review: integrate_layer_adj — REJECT

My independent SSA/TBR agrees with the writer's: yes. I found no differences.
- **Arguments:** `m0, y0, h0, rho0, m_end, Mtot` are differentiated. `P_stop` and `ode_tol` are plain `T` (R7). `ctl` is `T(&)[4]` with no reverse statement. `pM/pP/pT` feed only `ctl`, so plain `T` is right.
- **Storage:** the outer loop and the halving do‑loop use host `std::deque`. The Newton loop is bounded (`nb_max`) with its count recorded in `KN`.
- **Carried state:** `gx` is carried from `evolve_step` through the badfunc `continue` (`GX[i+1] = +Xd[i][0]`) and through the halving loop.
- **Calls:** `evolve_step` resets `status` on entry, so passing it a fresh `ES[i]` is safe. `rkf45_hnew`, `find_phase` and `finite` are used only as tests on values.
- **ARGS:** all private (`shared = []`), and `out` is correctly listed.
- **Math:** `abs` appears only inside tests on values. `min`/`max` in the Newton update are differentiated, and partials.md says a tie goes to the first argument.

Rules: R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1/R4:** every arm of each branch assigns the same set of values. The exit-count variables `n`, `ND`, `KN` and the flags `wf`, `fl` are control integers. All tests use `.v`.
- **R3:** the reverse sweep mirrors the forward sweep's order and expression text. That includes the exit positions for `lo`, `nq` and `nf`, the `!(cx&&br)` block before the `cx` block, and each composite `_adj` call at its mirrored position.
- **R7:** `H` and `Hd` hold constants in `ad<T>` after the first step. The callees' `h` parameter requires `ad<T>&`, so I accept this.
- **R8/R9:** every hit from the grep patterns is a plain `int`/`bool` assignment. There are no device primitives and no `shared` wrapping.
- **Build:** clean under `-Werror`. `check_stale.py` reports "registry OK".

Tests (run by me with `ctest -R adjoint_integrate_layer` → **FAILED**):
- **V1:** passes on 7 cases, max relative error 9.6e‑7 ("core out melt"); "core in freeze" (line 1) is 4.7e‑7.
- **V2:** passes on 8 of 9 cases, max 1.7e‑10 ("core in"). It **fails** at "core in freeze" point 8: ⟨x̄,ẋ⟩ = NaN while ⟨ȳ,ẏ⟩ = −0.55.
- **V3:** passes on 8 of 9 cases. It **fails** at the same point: x̄ is NaN in slots 0–5.
- The test includes `verify.hpp`, sets no tolerance of its own, and the declared domains respect the function's constraints (the old PPv m0/m_end overlap is gone).

Findings:
1. **Tests fail (reject).** `tests/adjoint/test_integrate_layer.cpp:148` (V2/V3 hand point) and `:65-71` (comment admitting a "KNOWN FAILURE"). The retry arm (`!eo && rt`) produces NaN input adjoints where the `f<dual>` tangent is finite.
   - This file mirrors the call correctly: `src/adjoint/integrate_layer_adj.hpp:662` is at the right position, and every other reverse statement in that arm is a `+x` copy.
   - The writer's diagnosis is that `evolve_step_adj` reverses the failed attempt's `rkf45_step`, whose intermediate values are not finite, so a zero adjoint times NaN poisons every input. That is consistent with the evidence, but I did not reproduce it on `evolve_step_adj` alone.
   - **Fix:** reopen `evolve_step` (its current `verified` status doesn't cover a bad-function exit). Either change the forward so the failed attempt's values don't reach the returned density's dependency chain, or record a DESIGN-level rule for zero-seed propagation through NaN partials. Add a V2 point for the bad-function exit to `test_evolve_step.cpp`, re-derive `evolve_step`, then re-run this test unchanged. A test must not ship with a documented failing point.
2. **Coverage gap: Newton clamp.** The clamp `s = min(max(s − gs/slope, 0), 1)` at `src/adjoint/integrate_layer_adj.hpp:444/559` has no test point where it is active. The Newton loop itself only runs in "core out melt coarse", with one iteration.
   - **Fix:** add a V2/V3 point where the Newton update leaves [0, 1] (root within rounding of a step end, coarse `ode_tol`). If that can't be reached, add it to the "Not reached, and why" list at `test_integrate_layer.cpp:82-94`, which currently omits it.
3. **Format finding.** `src/adjoint/integrate_layer_adj.hpp:89` breaks the TBR line format in three ways:
   - It lists the argument slots `out[k]` and `ctl[k]`, which are neither locals nor external state.
   - It ends with an item that names nothing ("no external state updated in place, no snapshot (R6)").
   - Several items carry prose beyond the item itself ("values recomputed identically by …").
   - **Fix:** drop the `out`/`ctl` items and the closing item, and cut each item down to name + statement + class.
4. **Note, not rejecting on its own.** "core out melt Mars" is V2/V3 only (`v1 = false`, `test_integrate_layer.cpp:149`). The reason given is that the forward's step control is not differentiated, which the forward's documentation acknowledges (it matches finite differences only to about 300·`ode_tol`). V1 on a line‑1 crossing is covered by "core in freeze", which passes, so this is acceptable as documented.

Summary for reviewer_notes: REJECT: the adjoint mirrors the forward exactly (R1–R9 ok, V1 ≤9.6e-7 on 7 cases, V2 ≤1.7e-10) but ctest fails, with V2/V3 NaN at "core in freeze" point 8 (bad-function retry), apparently from evolve_step_adj reversing a failed rkf45 attempt (reopen evolve_step); Newton min/max clamp has no test point; TBR line lists out/ctl and an empty closing item (format).

Two Bash commands were blocked because this session can't grant approvals: a loop to print the callees' signatures (I used `grep` instead) and running the test binary directly (I used `ctest -V` instead). Neither changed the verdict.