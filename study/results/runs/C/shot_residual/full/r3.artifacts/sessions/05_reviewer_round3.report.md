## Review: shot_residual_adj — REJECT

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same things independently:
- **SSA renaming:** each forward `return` becomes one step in a chain of recorded guards `ok1…ok13`.
- **Recorded branch bools:** `bfit`, `bg`, `bml`, `bex`, `bco`, `bex2`.
- **Plain T:** `rho1` and `rho_surf` (they only feed return tests), the `ctl[]` values, and Mprev, Tprev, Mnext, Pnext, Tnext.
- **Constant-valued ad locals:** `rg_*` (the −1 density guesses), `yo[1]`, `yo[2]` and `rs_o0`. They are ad<T> only because the callees take `ad<T>&`.
- **Storage:** there is no external state, so nothing needs a snapshot.
- **ARGS:** Rp, Pc, Tc, M, fc, F all private; registry `shared = []`, and no `aad::shared` appears.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I checked the reverse sweep against the forward block by block and statement by statement. It is the exact mirror: blocks run ok13 → ok12 → bco → ok10 → ok9 → ok7 → ok6 → bml → ok4 → ok3 → ok2 → ok1 → Mfit. Every composite call's `_adj` has the forward argument order.
- **R4:** every predicate is read from `.v` and none is re-evaluated in the reverse sweep.
- **R5:** the only loops are fixed j-loops for value views and the NaN fill.
- **R8:** every RHS the grep flagged is plain T.
- **R9:** no device tokens.
- **Signature:** matches DESIGN §4 and is `AAD_HOST`.

**Math functions (all have partials.md rows):**
- `abs` is used only in a predicate.
- `min` kinks at fc≈0.2 (lines 104 and 147) cannot be reached: the Mfit-shift band around 0.2 makes them jumps at |fc−0.2| = 1e-4 instead. The kink at Mc≈1.9e-14 M⊕ is outside the domain.
- `cbrt` never reaches v=0 on the test points.
- `pow(u,c)`.

**Test:** it includes `verify.hpp` and sets no tolerance of its own; I checked that verify.hpp's constants match DESIGN §9. The domains are valid, and there are points for:
- both sides of fc=0.2 and inside the `bfit` band, at least 5e-5 from its edges (10h is about 1.2e-5);
- `bml` and `bco` in both arms;
- a liquid core (ph_c=1);
- both extrapolation arms (`bex`, `bex2`), as V2/V3-only points (a loop-count kink for V1).

No index parameters, so no aliasing case is needed.

**Tests (as run by me, `ctest -R adjoint_shot_residual`, Release, 343 s):**
- **V1:** passes on all 4 cases. Max relative error 8.1e-7 (earth), 5.8e-7 (fit shift), 7.8e-7 (small core), 8.1e-7 (liquid core).
- **V2:** fails at earth points 10 and 11, the `bex` points at Pc/5 and Pc/20. ⟨ȳ,ẏ⟩ is −6340 and −1.6e8, but ⟨x̄,ẋ⟩ is NaN. All other points pass: max error 7.0e-12 (condition factor 326), 7e-15, 8e-15, 1.7e-14.
- **V3:** fails at earth points 10 and 11: x̄ is NaN for Pc, Tc, M and fc (slots 1–4). Rp (slot 0) is finite. The other three cases pass.

**Findings:**
1. **V2/V3 failure (blocking): x̄ is NaN at the reachable inside-out extrapolation path, while the tangent is finite.**
   - **Where the NaN comes from:** Rp's adjoint stays finite, so the outside-in chain is clean and the NaN enters through the inside-out chain. On these points `bml` is false, so the only inside-out integration adjoint is `integrate_layer_adj(M1, yi, …)` at `src/adjoint/shot_residual_adj.hpp:433`. The same statements, including every eos call, run without NaN at the other earth points. The one new feature here is that the integration ends on the **P_stop exit** (P ≤ P0 before the fitting mass).
   - **The gap in `integrate_layer`:** its registry notes say the P_stop arm was "checked by inspection only, no test points". `tests/adjoint/test_integrate_layer.cpp:40-43` lists it as not covered, together with "a non-finite right-hand side leaves non-finite values in the reverse sweep". Near the surface a trial step overshooting P0 plausibly produces a non-finite right-hand side. Mirroring those statements with zero seeds then gives 0·NaN = NaN.
   - **shot_residual_adj's own statements** in the `bex` block (`:236-242`, mirrored at `:393-399`) are correct and have finite partials there.
   - **Fix:** add V2/V3 points for the P_stop exit to `test_integrate_layer.cpp`. For example, a core inside-out case with `P_stop = 1e5` and `m_end` beyond the surface, taken from these shots' Pc/5 and Pc/20 core legs. Reproduce the NaN there, then fix `integrate_layer_adj` via `derive-adjoint`. Its `verified` status should be revisited. Then rerun this test unchanged.
2. **Format (non-blocking):** `:145`, `:177` and `:248` are section comments written `// ---- … ----`, copied from the forward. They look like the sweep markers and would confuse any tool that parses markers. Fix: drop the `----` decoration.
3. **Format (non-blocking):** several TBR items carry sub-clauses beyond the canonical `(stmt k) live`, such as `live, constant value` and `live, value recomputed identically by eos_density_adj`. They are within `;`-separated items and have a precedent in `integrate_layer_adj`. Fix: shorten them to `(stmt k) live`.

**Summary for reviewer_notes:** Body passes R1–R9 and SSA/TBR/ARGS agree; V1 ≤ 8.1e-7 on 4 cases, but V2/V3 give x̄ = NaN (finite tangent) for Pc/Tc/M/fc at the inside-out extrapolation points (earth 10–11), traced to `integrate_layer_adj` at its untested P_stop exit. Test that exit in `integrate_layer` and fix it, then rerun. Minor format: `// ---- …` section comments, TBR sub-clauses.

Three commands were blocked by the permission sandbox and not run: a grep using a shell variable (rerun with literal paths), a hash of `verify.hpp` against sibling study trees (replaced by checking its tolerance constants against DESIGN §9), and a configure step logging outside the workspace (the existing build tree was used).