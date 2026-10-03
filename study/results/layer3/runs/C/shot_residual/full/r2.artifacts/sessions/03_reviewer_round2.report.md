## Review: shot_residual_adj — REJECT

The adjoint body is a correct, exact mirror of the forward function and every test I ran passes. I still reject it: one reachable branch (the inside-out extrapolation, `bx`) has no test point, and the test file says the adjoint returns NaN there. The cause is in the callee, `integrate_layer_adj`, not in this body.

**Independent SSA/TBR agree:** yes. The adjoint's locals, recorded bools and plain-T values match what I derived from the forward before opening it:
- **Recorded bools:** bf, bg, bm/bk, bx, bc/bl, by, plus the guard chain b1–b13.
- **Plain-T values:** `rho1_v` and `rho_surf` (each only feeds a finiteness test), and `Mprev*`/`Tprev*`/`Mnext*`/`Pnext*`/`Tnext*`, which come from the non-differentiated `ctl` outputs.
- **No R6:** there is no external state, so nothing needs snapshotting.
- **Output written once:** F is written exactly once on every path; the failure path is the `else` arm with NaN.
- **ARGS:** Rp, Pc, Tc, M, fc and F are private; Tsurf, P0 and ode_tol are R7 constants and correctly left off the line.
- **Dead-adjoint locals are forced by the callees:** `cm1a`–`cm1d`, `yo[1]`, `yo[2]` and `rs_o0` exist only because `eos_density_adj` and `integrate_layer_adj` take `ad<T>&` parameters there.

**Rules:** R1 finding (1 below) · R2 ok · R3 ok (checked block by block; each `integrate_layer`, `eos_density` and `eos_dP` call becomes its `_adj` at the mirrored position) · R4 ok (`bg` is now recorded once, `rho1_v` is plain T) · R5 n/a (the loops are inside the callees) · R6 n/a · R7 ok · R8 ok (every hit from the `= name;` / `= name[` grep has a plain-T right-hand side) · R9 ok (no device tokens, `shared` list empty). The signature matches DESIGN §4.

**Math and kinks:**
- **Math used:** `min`, `cbrt`, `pow(u,c)`, and `abs` only inside a predicate; all are in partials.md.
- **Covered kinks:** the Mfit shift `bf` at fc = 0.2 ± 1e-4 is kept ≥ 2e-5 away (more than 10h = 1.2e-5). Both arms of `min(Mfit, Mc·ME)` and of `min(Mtot−Mfit, Mm·ME)` are exercised by cases 1 and 2.
- **Kinks that are never reached:** `min(1e14, 0.9·Mc·ME)` needs Mc ≈ 2e-14 Earth masses, and `cbrt` would need an argument of exactly 0.

**Tests (my run):** built, then ran `ctest -R adjoint_shot_residual -V`, 323 s.
- **V1:** max relative error 7.74e-7 (Earth, 11 points), 3.76e-7 (fc 0.2, 9 points), 7.20e-7 (liquid centre, 8 points).
- **V2:** max absolute error 3.28e-12 (Earth, condition factor 611), 2.49e-14 (fc 0.2), 3.55e-15 (liquid centre).
- **V3:** ok for all 3 cases.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:**
1. **`bx` extrapolation arm has no test point — this is why I reject.** Adjoint lines 160–166 and 314–319; test lines 40–48. The arm is reached at a golden trial point of the real shooting run (Pc = 8.687e11).
   - The test comment says that at this point `integrate_layer_adj` returns NaN adjoints when its integration stops at the surface-pressure exit (`P_stop`), while the forward and its tangent stay finite. It gives x̄ = NaN for Pc, Tc, M and fc, and says this was re-checked today.
   - Reproducing it would have meant writing a scratch probe, which is outside my remit, so this rests on the test's own record. It matches the previous round's finding, and `integrate_layer`'s registry entry (hash and notes) is unchanged since then.
   - The mirror in this body is correct. But the function as a whole gives NaN gradients on a reachable branch, and a V2 point there would fail.
   - **Fix:** mark `integrate_layer` as `failed` and re-derive `integrate_layer_adj` for its `P_stop` exit (its own review notes say that exit was never tested). Then add the golden point (Rp 627777825.43873799, Pc 868746155267.51465, Tc 610.03110387664265, M 1, fc 0.325, ode_tol 1e-10) to case 1's V2/V3 list. It should not go into V1, because the arm interpolates using the non-differentiated `ctl` values.
2. **R1, `src/adjoint/shot_residual_adj.hpp:60,73–74` (minor).** `double mmol = NAN, …` is assigned at declaration and then again in `case 0`/`case 1`, so those paths assign the phase table twice. The verified `eos_dTdm_adj`, `eos_density_adj` and `eos_dP_adj` use single-assignment form. **Fix:** declare the five locals without initialisers and add `default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;`. The `T(0)` and `-1` placeholders on lines 56–59 are fine: they are declaration placeholders for values set inside guarded blocks, the same as the default-constructed `ad<T>` locals.
3. **`bg` arm untested (accepted, no action).** It needs a finite central density below 0.01, which no physical Pc, Tc produces; the test documents this. The failure exits are the constant-NaN arm.
4. **Not checked by me (no finding).** I could not confirm that `tests/adjoint/verify.hpp` is unmodified: the checksum comparison against the other study trees was blocked by the permission system. The test does `#include "verify.hpp"` and states no tolerance of its own. A combined grep over the callee headers was also blocked, and I got the same information with single-file commands.

**Format:** no finding. There are exactly two lines; the TBR line names only locals and no inputs or outputs, and the ARGS line lists all six accumulating arguments in signature order.

Summary for reviewer_notes: REJECT: the body is an exact mirror (R2–R9 ok; V1 ≤ 7.7e-7, V2 ≤ 3.3e-12 with condition factor 611, V3 ok on 3 cases), but the reachable bx extrapolation arm is still untested and, per the test's own record, gets NaN adjoints from integrate_layer_adj at its P_stop exit; re-derive that callee, add the golden Pc = 8.687e11 point to V2/V3, and put the phase table (lines 60, 73–74) in single-assignment form with a default arm.