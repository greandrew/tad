## Review: integrate_layer_adj — REJECT

The adjoint body itself passes every rule check (R1–R9) and all tests pass. I'm rejecting because the tests miss a branch that step 3 requires them to cover. The fix is to the test only; no change to the adjoint body is needed.

Two commands were blocked by the permission prompt because they used shell variable expansion. I reran both with literal paths, so nothing was skipped. The directory is not a git repository, so I could not diff `verify.hpp` against a pristine copy. It is included from the standard location, and the test declares no tolerance of its own.

**Independent SSA/TBR agree:** yes, with one difference that I accept. I expected the step length `h` to become a plain `T` after the first step, because it is not differentiated from then on. The adjoint keeps it in `ad<T>` storage (`H`, `Hd`) that is written only from constants and discarded by constant reverse statements. That is needed because `evolve_step_adj` and `rkf45_step_adj` require an `ad<T>&` for the step length.

Everything else matches my own analysis:
- **Outer layer loop and halving loop:** host-only, per-iteration storage in `std::deque`, iteration counts recorded.
- **Newton loop:** bounded at `nb_max = 8`, with its iteration count recorded in `KN[i]`.
- **Values that only feed decisions or `ctl`:** `pM/pP/pT`, `hmax`, `dm`, `size` and the `cP…c0` constants are plain `T`.
- **External state:** none, so no snapshots are needed.
- **ARGS:** `m0, y0, h0, rho0, m_end, Mtot, out`, all private, nothing shared.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** I checked the mirror block by block, including the partial last iteration at both halving-loop exits (`lo`, `nq`) and the `cx && !br` path.
- **R8:** the grep hits are all plain `T`/`int`/`bool` assignments, or plain-`T` value views copied into `ad<T>` (the same idiom `rkf45_step_adj` uses).
- **R9:** no hits.
- **Other checks:** the signature follows DESIGN §4, and the callee `_adj` signatures match the calls. `evolve_step` writes `status` before reading it, so not carrying `status` between outer iterations is correct.

**Tests (run by me, rebuilt, `ctest -R adjoint_integrate_layer`):** passed, 3137/3137 assertions.

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| core out | 4.5e-9 | 2.6e-15 | ok |
| core in | 4.2e-9 | 1.7e-10 | ok |
| mantle out | 9.4e-7 | 1.4e-14 | ok |
| mantle in PPv | 8.2e-11 | 4.4e-16 | ok |
| mantle in PPv-Brg | 4.2e-8 | 1.1e-15 | ok |

**Findings:**
1. **`tests/adjoint/test_integrate_layer.cpp:61-93` — the core phase-boundary crossing is untested.** Both core cases stay in phase 0. But `magrathea_find_phase` can return 1 (liquid Fe) for the core, so the adjoint's `layer == 0` crossing path (`src/adjoint/integrate_layer_adj.hpp:388-402`: `line1` selection, `CP`/`C0` for the Fe melting lines) never runs. The mantle cases only cover the crossings with q = 3, 4, 5 and 6.
   - **Fix:** add a core case (either direction) whose layer crosses the melting line `T = 12.8·P + 2424 / 13.7·P + 2328` (P in GPa). Include V1 hand points at least 10h away from where the binding line switches (P ≈ 106.7 GPa). If the forward reaches `!line1`, add a point on each side.
2. **`src/adjoint/integrate_layer_adj.hpp:89` — format finding (does not by itself reject).**
   - **Fix:** remove the items naming `out[k]` and `ctl[k]` from the TBR line; they are arguments, not locals or external state.
   - **Fix:** remove the prose on that line ("values recomputed identically by evolve_step_adj / hydro_rhs_adj / rkf45_step_adj", "no external state updated, no snapshot"), keeping only the `;`-separated items.
3. **Note, not a rule violation.** Some forward paths tolerate a non-finite trial value: a non-finite `r` (`!fr`), `!f1`, `!f2`, and `cx && !br` with a non-finite `g1`. On those paths the mirrored `hydro_rhs_adj` / `rkf45_step_adj` calls send a zero seed through the callee's partials. If any partial is inf or NaN, 0·NaN can put NaN into the input adjoints, even though `f<dual>` gives finite tangents. This comes with the tapeless mirror and affects the callees too. None of the current cases exercises these paths. A retry case would show whether it happens in practice.

**Summary for reviewer_notes:** REJECT: the body passes R1–R9 by statement-by-statement check and V1/V2/V3 pass on 5 cases; the layer-0 (Fe melting) phase-boundary crossing branch has no test case (add a core crossing case, V1 points ≥10h from the P≈106.7 GPa line switch); TBR line names out/ctl and carries prose (format).