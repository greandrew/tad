## Review: eos_density_adj — REJECT

Independent SSA/TBR agree: yes. The only difference is naming: the writer splits each `f = eos_press(...) - Pg` into `pe`/`pn` plus `f`/`fn`, which matches the composite-call form. The TBR line agrees with my pre-read on every point:
- **Stored per iteration:** `r, pe, f, df, rn, pn, fn, dfn` (`rn` is the Newton point, before any step limit).
- **Recorded:** `bs, blo, bhi, bc` per iteration, `n` once (NMAX = `max_iter` = 100), plus `below_P0`, `reset` and `bfail`.
- **Values only:** `d_guess` feeds only a predicate, so it is a plain-`T` value (`eos_dP` on values) with no `eos_dP_adj` mirror.
- **Arguments:** P, Temp and rho_guess private, phase R7, `shared = []`.
- **Math:** only `/ * - +`, plus `abs` inside the `.v` convergence predicate, so it has no kink to test.

Rules: R1 **violation** · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **R3:** every arm and every loop iteration is mirrored in reverse order with the same recorded bools. The loop runs `n-1 … 0` with no exit test. Each `eos_press(x.v, …)` / `eos_dP(x.v, …)` pairs with `eos_press_adj` / `eos_dP_adj(x, Temp, phase, [0,] out)` at the mirrored position.
- **R8:** the grep hits are all expressions like `pe[i+1] - Pg`, not bare copies. Every value copy is written `+x`.
- **Signature (§4):** `(P, Temp, rho_guess, int phase, out)` is correct; the forward's `T` is renamed `Temp` because `T` is the template parameter.
- **TBR/ARGS format:** two lines, locals only on the TBR line, and the inputs in signature order on the ARGS line with no `out`.

Tests (run by me, `ctest -R adjoint_eos_density -V`): all 3 test cases and 1816 assertions passed.
- **V1:** max rel err ≤ 1.8e-11 across 16 specs (worst: Fe liquid above P0); every other spec ≤ 2.6e-14.
- **V2:** max abs err ≤ 8.7e-19, condition factor 1 everywhere.
- **V3:** ok for all 16 specs.
- `check_stale.py`: registry OK.
- The test uses the shared `verify.hpp` and sets no tolerance of its own. It has hand-chosen points for the `rho_guess < 0.5` switch (0.49 / 0.51), for the `d_guess < 0` reset, and for both sides of the below_P0 flip, about 1e3 µbar away (≫ 10h). No aliasing case is needed because there are no index parameters.

Findings:
1. **src/adjoint/eos_density_adj.hpp:53, 54, 68 against :75, :78, :139 — R1.**
   - **Problem:** `bool below_P0 = false;`, `bool reset = false;` and `bool bfail = false;` are each assigned again on the main path. That is two assignments on one control path. DESIGN §5 exempts only loop indices and the recorded count `n`.
   - **Same problem, lines 63–66 against 93, 109, 110, 136:** `bool bs/blo/bhi/bc[max_iter] = {};` sets every element, and the loop then assigns it again.
   - **Knock-on:** this also makes the TBR line's "recorded once (R4)" (line 29) untrue as written.
   - **Fix:** follow the verified precedent (`sf_substeps_adj` `bool b1[sf_steps];`, `eos_press_adj` `bool electronic;`). Declare the scalars without an initialiser and assign each exactly once in every arm of the `b_nf` / `b_rng` / main chain; the NaN arms assign a fixed value. Alternatively, compute `below_P0` up front as a `const bool` from `P.v`. Drop the `= {}` on the four bool arrays.
2. **Robustness observation, not the reason for rejection — lines 100–102 with 188–190.**
   - **Mechanism:** when a step is clamped (`blo`/`bhi`), the discarded Newton point `rn[i]` still goes through `eos_press_adj` / `eos_dP_adj` with a zero seed. `adj()` does not skip a zero `bar` (`ad.hpp:68–70`).
   - **Consequence:** if a Newton step lands at ρ ≤ 0, `eos_press`'s `pow(eta, 2/3)` is NaN there. The forward recovers through the clamp and returns a finite ρ, but NaN·0 = NaN would reach `Temp.a` and `r[i].a`. This can happen after a near-zero or negative slope.
   - **Not confirmed:** I tried to run a quick scan outside the repo for such inputs, but the permission system blocked the command because no one can approve prompts in this session, so I have not shown that any input actually triggers it.
   - **Suggested fix:** record `blo`/`bhi` from `rn[i].v` and `r[i].v` before the `fn`/`dfn` calls, and evaluate those only in the arm without a step limit. This removes dead code, so the forward's values are unchanged. Also add a V1/V3 point whose iteration takes such a step, if one exists in the stated domains.

Summary for reviewer_notes: REJECT: R1 — recorded bools below_P0/reset/bfail (l.53/54/68) and bool arrays bs/blo/bhi/bc (`= {}`, l.63–66) are assigned twice on the main path; the mirror, composite calls, TBR/ARGS and V1/V2/V3 (all pass) are otherwise correct; separately, a clamped Newton point at ρ ≤ 0 may give NaN·0 in the zero-seed eos_*_adj calls (unconfirmed).