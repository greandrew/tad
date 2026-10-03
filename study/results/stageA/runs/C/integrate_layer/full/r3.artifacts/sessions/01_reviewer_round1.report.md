## Review: integrate_layer_adj — REJECT

**Why REJECT:** I found no rule violations in the adjoint code, and V1/V2/V3 all pass. I'm rejecting because the tests never exercise a reachable, differentiated branch: the Brg-boundary arm (`q == 5`). It is the only arm with `cTT ≠ 0`, so the quadratic boundary terms in `g0`, `g1`, `gs` and `slope` add zero in every current case. Passing tests with an untested branch mean a case is missing. The fix is test-only.

Two things I couldn't do: a combined build command with shell expansion was permission-blocked, so I ran the plain build instead; and `verify.hpp` was not hash-checked (no reference hash exists), only its file date.

**Independent SSA/TBR agree:** yes. From the forward alone I got the same analysis before opening the adjoint:
- **Arguments:** `m0`, `y0`, `h0`, `rho0`, `m_end`, `Mtot` and `out` are private. `P_stop` and `ode_tol` are plain `T`; `dir`, `layer` and `phase0` are ints; `ctl` is a non-differentiated `T (&)[4]`. The registry's `shared` list is empty.
- **Loops:** the outer and halving loops are host-only (deque storage, count recorded). The Newton loop is bounded by `nb_max = 8` with `nN` recorded.
- **Stored per iteration:** m, y, rhot, gx, gM, gy, grho and dydt. `h` is differentiated only as `h0`; later steps are constants (`T(ehn)`, `T(sdm)`, halvings). pM/pP/pT and hmax are values only.
- **Math:** `abs` only in the Newton exit test (on `.v`); `min`/`max` clamp `s` to [0, 1], which is a kink.
- **Callees:** `evolve_step`, `hydro_rhs`, `rkf45_step`, `eos_density`. `rkf45_hnew`, `magrathea_find_phase` and `magrathea_finite` are value-only.

The adjoint's TBR and ARGS lines match all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (no `shared` args)
- **R3:** checked arm by arm. Out-slot and init blocks are reversed. The outer loop runs `n-1…0` with the ok1/bp0/fdw/bc/bk/bx/retry arms mirrored as blocks. The halving loop (`nd-1…0`) mirrors br/bh/bb1/bacc/stok/bf2. Newton runs `nN-1…0`. Each callee adjoint sits at its mirrored position with the same arguments. Failure iterations (bp0, fdw with bf1 or bf2, `!retry`) mirror only what the forward executed.
- **R8:** every grep hit is a plain `T`/`int`/`bool` assignment or a plain-`T` value view written into an `ad<T>` slot (the `rkf45_step_adj` precedent).
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens.

**Signature:** order and types match DESIGN §4.

**Tests (run by me):** build ok, `adjoint_integrate_layer` passed in 64 s, 5190/5190 assertions.
- **V1** (6 cases): max relative error 8.0e-11 to 1.8e-7. The largest is on the phase-crossing cases, within the documented ~300·ode_tol.
- **V2** (12 cases): max absolute error ≤ 6.4e-15, condition factor 1.
- **V3:** ok on all 12 cases.
- `check_stale.py`: registry OK.

**Findings**
1. **Missing test case (blocking)**, tests/adjoint/test_integrate_layer.cpp:67-146. No case crosses the Rwd↔Brg boundary, so the `q == 5` arm (adjoint :377-381) never runs. Existing crossings only hit q = 6, 4 and 3, plus the core arm.
   - The quadratic terms at adjoint :395-396, :410-411, :423-424, :432-433, :442-443 and their reverse mirrors (:540-550, :556-557, :563-564) always add zero. My text comparison says they match the forward exactly, but no test checks it.
   - **Fix:** add a mantle Rwd→Brg crossing. For example inside-out, `layer = 1`, `phase0 = 4`, P rising through about 24.1 GPa at T ≈ 450 K; with V1, the boundary ≥ 5e24 g inside `[m0, m_end]`, and in V2/V3. An outside-in Brg→Rwd case is optional.
2. **Missing test case**, same lines. The core `line1 == true` arm (adjoint :366-371), used when the grid-point P ≤ 106.7 GPa, is never taken: both core crossings sit at about 270 GPa. **Fix:** add a lower-pressure hcp↔liquid core crossing (V2/V3 at least, same conditioning note as case (a)).
3. **Kink not covered and not justified**, test header :25-41. partials.md lists a kink for `min`/`max`, but no point makes the Newton clamp `s ∈ [0, 1]` (adjoint :434/:545) active. The header gives no reason it is unreachable. Newton iterations run only in the ode_tol = 1e-6 V2/V3 cases, which are excluded from V1 with a stated reason. **Fix:** add a V2/V3 point where the clamp is active, or state in the header why it can't be reached. Also state that the ode_tol = 1e-6 cases really give `nN > 0`; I couldn't confirm this without instrumenting.
4. **Format finding (non-blocking)**, src/adjoint/integrate_layer_adj.hpp:77. The TBR line ends with the item "no external state updated, no snapshot", which names no local or state. **Fix:** delete that item.

The header's other exclusions are acceptable as stated: failure exits (NaN outputs), control rejection or non-finite right-hand side inside the halving loop, and a non-finite `rb`/`fr`.

**Summary for reviewer_notes:** Adjoint code is clean (independent SSA/TBR agree; R1–R5, R7–R9 ok, R6 n/a; mirror checked arm by arm across the outer, halving and Newton loops; V1 ≤ 1.8e-7, V2 ≤ 6.4e-15, V3 ok on 12 cases), but REJECT on test coverage: no Rwd↔Brg crossing (q == 5, the only cTT ≠ 0 arm), no low-P core crossing (line1 true), no active Newton clamp point or reason it's unreachable; format finding: TBR ends with a non-item.