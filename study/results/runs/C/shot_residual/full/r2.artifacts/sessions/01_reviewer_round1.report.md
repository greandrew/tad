I tried to write that probe to a scratch file outside the repo, and that was also denied. So I could not check the `bx` behaviour myself. I'm relying on the test file's own description of it, which is a gap in my evidence.

## Review: shot_residual_adj — REJECT

**Independent SSA/TBR agree:** yes, with one difference. I have `rho1` (forward line 95, adjoint stmt 22) as dead in the reverse sweep: its value only feeds the b3 finiteness test, and its adjoint is always zero. The TBR line calls it "live" and mirrors it with a full `eos_density_adj` call. Everything else matches my list:
- the renames Mfit0/1, rho_g0/1, the i1/i2/i3 and o1/o2/o3 chains;
- `ctl`-derived values as plain `T`;
- dead-adjoint `ad<T>` locals only where a callee's `ad<T>&` parameter forces them (cm1a–d, yo[1..2], rs_o0);
- recorded bools bf, bg, bm/bk, bx, bc/bl, by and the cumulative failure bools b1–b13;
- no external state, so no snapshots.

ARGS: Rp, Pc, Tc, M, fc, F all private, `shared = []`. This agrees with mine.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok (minor note: `bg` is set twice on its path) · R5 n/a (the loops are in callees) · R6 n/a · R7 see Finding 2 · R8 ok (every grep hit has a plain `T`/`int` right-hand side) · R9 ok (no device tokens, no `shared`).
- **Mirror:** all blocks and arms are mirrored in exact reverse order (b13 → bl → b12 → bc → b10 → b9 → b7 → bk → b6 → bm → b4 → b3 → b2 → b1 → bf). Every reverse statement's text matches its forward statement.
- **Composite calls:** `integrate_layer_adj`, `eos_density_adj` and `eos_dP_adj` are called with arguments in the same order as the callees' signatures, at the mirrored positions.
- **Signature and format:** the signature matches DESIGN §4. The TBR/ARGS block has exactly two lines, lists no inputs, and the ARGS line is in signature order with F as array output slots.

**Tests (run by me, `ctest -R adjoint_shot_residual -V`, 318 s, all pass):**

| Check | Earth fc 0.325 | fc 0.2 shifted | liquid centre |
|---|---|---|---|
| V1 max rel err | 7.7e-7 | 3.8e-7 | 7.2e-7 |
| V2 max abs err | 3.3e-12 (condition factor 611) | 2.5e-14 | 3.6e-15 |
| V3 | ok | ok | ok |

- **Arms covered:** bf both ways, bm/bk, bc/bl, the fc = 0.2 `min` kink (kept away from), phase cases 0 and 1.
- **`by` arm:** V2/V3 only. The stated reason holds: the forward specifies that the interpolation through the `ctl` point is not differentiated.
- **`verify.hpp`:** included unchanged and the test sets no tolerance of its own. I could not compare its checksum against another tree because that command was denied.

**Findings:**
1. **`tests/adjoint/test_shot_residual.cpp:40-44` — missing branch case (step 3).** The `bx` inside-out extrapolation (adjoint lines 160-166 and 314-319) has no test point.
   - The test's own explanation is that `integrate_layer_adj` returns NaN adjoints when an integration ends at its P_stop exit. The forward and its tangent stay finite there.
   - This arm is reachable: the primal golden table's own trial point (Pc = 8.687e11, line 71) takes it, and a shooting solver will visit it too. So on a reachable path, `shot_residual_adj` gives NaN gradients.
   - I read the `bx` block as a correct mirror, so the fault appears to be in the callee.
   - Fix:
     - Set `integrate_layer` to `failed`. Its review note already says the P_stop arm was "checked by inspection only, no test points".
     - Re-derive its P_stop exit and add P_stop points to `test_integrate_layer`.
     - Then add the golden `bx` trial point to this test. Use V2/V3 only, because Tprev/Mprev are `ctl` values, as with `by`.
     - Re-review afterwards.
2. **`src/adjoint/shot_residual_adj.hpp:97,365` and the TBR line — R7/TBR.** `rho1` is an `ad<T>` whose adjoint is always zero, and no callee signature forces that. The reverse call at line 365 runs a complete Newton solve only to push zeros. The adjoint already treats `rho_surf` the right way. Fix:
   - Replace it with `T rho1_v = eos_density(P1.v, T1.v, rho_s.v, ph_c);` in the forward sweep, used by `b3`.
   - Delete line 365.
   - Change the TBR item to "rho1_v plain-T R7, predicate only".
3. **`src/adjoint/shot_residual_adj.hpp:59,86` — R4 (minor).** `bool bg = false;` is assigned again inside the b2 block, so this recorded bool gets two assignments. Fix: record it once, for example `const bool bg = b2 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));`.

**Summary for reviewer_notes:** REJECT: body is an exact mirror (R1–R3, R8, R9 ok; V1 ≤7.7e-7, V2 ≤3.3e-12, V3 ok on 3 cases), but the reachable bx extrapolation arm is untested because integrate_layer_adj returns NaN adjoints at its P_stop exit (fix the callee first, then add a bx point); also make rho1 a plain-T predicate value (R7) and record bg once.