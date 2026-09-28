## Review: integrate_layer_adj — REJECT

The adjoint body itself is correct, but the test fails on a reachable path. The NaN comes from the `evolve_step_adj` dependency, not from this file.

**Independent SSA/TBR agree: yes.** My own pass over the forward, done before opening the adjoint, reached the same conclusions:
- **Arguments:** `m0`, `y0[3]`, `h0`, `rho0`, `m_end`, `Mtot` are differentiated; `P_stop`, `ode_tol`, `dir`, `layer`, `phase0` are R7; `out[4]` is an array output; `ctl[4]` is a non-differentiated `T(&)[4]`. All private, `shared = []`.
- **Non-differentiated values:** `h` after the first accepted step (`S(hn)`, `value(h)/2`, `value(dm)`) is a constant, and so are `hmax`, `dm`, `pM`/`pP`/`pT`, `size` and every predicate.
- **Loops:**
  - The outer loop and the halving do-while are host-only loops, with `std::deque` storage for all carried state. That state is `m`, `y`, `dydt`, `gx`, `rhot`, `gM`, `gy`, `grho`, plus the fixed-step locals.
  - The Newton loop is bounded by `nb_max`. It stores `s`, `sh`, `gb`, `yb`, `db`, `gs` and `slope` per iteration, and records `nb`.
- **Math:** only `aad::min`/`max` on `s` are differentiated; both are in `partials.md` with "tie → first argument", so the clamp is the kink. `abs` appears only on values.

The adjoint's TBR and ARGS lines match all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- R3: I checked every block of the reverse sweep against the forward: the init, the outer loop's A–E stages, all halving-loop arms (restore or new grid point, b1F, fnF, rjF, aok, fp), the crossing step, the chord and the Newton loop, the joins and the outputs. Each one is mirrored in the right order with the same recorded bools. Every call `g` maps to `g_adj` with the same argument order, including the returned guess `gxI[i][0]`, `gbs[k+2]` and `rF`.
- Signature follows DESIGN.md §4. There are no format findings on the TBR/ARGS lines.
- The R8 grep hits are all plain `T`/`int` values or the value views of a callee's outputs (the `evolve_step_adj` precedent).

**Tests (run by me, `ctest -R adjoint_integrate_layer`):**
- **V1 passes on all 6 cases.** Worst errors: 5.3e-7 (core in hcp-liquid), 4.0e-7 (line 1), 1.7e-7 (mantle out), 2.7e-8, 7.4e-10, 5.6e-10.
- **V2 passes on 7 of 8 cases**, with a worst error of 1.8e-12 and condition factor 1. On "mantle in badfunc" ⟨x̄,ẋ⟩ is NaN at all 8 points, while ⟨ȳ,ẏ⟩ is finite.
- **V3 passes on 7 of 8 cases.** On "mantle in badfunc" x̄ is NaN, so the doubling check fails.
- 56 assertions failed and the test exits FAILED.

**Findings:**
1. **tests/adjoint/test_integrate_layer.cpp:150 ("mantle in badfunc"): V2/V3 fail with NaN adjoints on a reachable path** (the first step overshoots to P < 0 and the retry halves it).
   - **Cause** (src/adjoint/evolve_step_adj.hpp, reverse loop, ~line 186): `evolve_step_adj` mirrors the non-finite attempt with `rkf45_step_adj` evaluated at NaN values. The zero seeds on the discarded outputs meet NaN partials (0·NaN = NaN), and the result lands in `t0`, `h`, `rho_guess` and `y0` of `integrate_layer`. The forward tangent stays finite because the non-finite values are dropped by selects, not multiplied.
   - **Blame:** the `integrate_layer_adj` body is not at fault. It must call `evolve_step_adj` at the mirrored position.
   - **Coverage gap:** `evolve_step` is marked `verified`, but tests/adjoint/test_evolve_step.cpp:36 says its badfunc exits are not covered, so its verification is incomplete.
   - **Fix:** in `evolve_step_adj`, or as a DESIGN.md/library decision on how a non-finite attempt that gets discarded is differentiated. Then add a badfunc case to test_evolve_step.cpp, re-verify `evolve_step`, and re-run this test with no changes to it.
2. **Coverage (does not block by itself):** the tests never exercise:
   - the halving-loop arms `b1F`, `!fnF` and `rjF`;
   - the restore after a `failure` status;
   - the clamp `s → 1`.

   The test gives reasons why these are unreachable, which I accept. It does test the clamp `s → 0` and the non-bracketing crossing in V2/V3.
3. **Process:** `adjoints.toml` has `integrate_layer` at `failed`, not `review`, when it was handed to me. Its `reviewer_notes` hold an earlier verdict that I saw while reading the registry. My conclusion comes from my own read and my own test run.

**Summary for reviewer_notes:** Adjoint body is an exact mirror (R1–R9 ok, independent SSA/TBR agree, no format findings); V1 passes on all 6 cases (≤5.3e-7) and V2/V3 on 7 of 8, but "mantle in badfunc" gives NaN on all 8 points because evolve_step_adj reverses its non-finite attempt through NaN partials (0·NaN). Fix evolve_step_adj or the library, add a badfunc case to evolve_step's test, then re-verify.