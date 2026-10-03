## Review: rkf45_step_adj — APPROVE

**Independent SSA/TBR agree: yes** (no differences)

My own analysis, done before I opened the adjoint:
- **Inputs:** t, h, y[3], k1[3], Mtot and rho_guess are differentiated. dir and phase are R7 ints. y1[3] and dydt_out[3] are output slots; y1 is also read as the input of the end-point call. err is `T(&)[3]` (not differentiated), and the return value is the trailing `out`. All arguments are private and there is no shared state.
- **Density guess:** g is an SSA chain g1…g7. Each step is a recorded `finite(rho_j.v)` bool whose two arms are both `+x` copies.
- **Stage times:** t + a_j·h become ad locals, because `hydro_rhs_adj` takes its mass coordinate by reference.
- **Stages:** six composite `hydro_rhs` calls, run on values in the forward sweep and mirrored by `hydro_rhs_adj`.
- **Storage:** every value the reverse sweep needs is already an SSA local, so nothing is stored or snapshotted.
- **Math:** only +, −, ×, so no partials.md rows are needed. The kinks sit inside the callee: eos_density's T0 = 300 K expansion switch, the rho_guess < 0.5 reset, and changes in the Newton iteration count.

The adjoint matches this item by item. I checked every mirrored expression's text against its forward line (40↔152, 52↔148, 64↔144, 77↔139, 91–92↔132–133, 105↔126, and the six stage-time lines). The composite order holds at each stage: forward is yt loop, t_j, call, g_j; reverse is g_j, `hydro_rhs_adj`, adj(t_j), adj(yt).

**Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok**
- **R1:** each local is assigned once per path, inputs are never assigned, and each output slot is assigned once.
- **R3:** the value views (`yt_j_v`, `k_j_v`) and the `k_j[i] = k_j_v[i]` / `dydt_out[i] = d_v[i]` loops belong to the forward half of the composite call. They follow the verified `gmm_loglik` precedent, and `hydro_rhs_adj` is their mirror.
- **R4:** f2…f7 are read from `.v` once and reused as-is in the reverse sweep.
- **R5:** only fixed 3-element loops over independent elements, reversed 2…0 in the reverse sweep.
- **R8:** the grep hits are all expressions, plus `d_v[i]`, which is a plain `T`. No bare `ad<T>` appears on any right-hand side.
- **R9:** no forbidden tokens; `shared = []` and nothing is wrapped in `aad::shared`.
- **Signature:** matches DESIGN.md §4, including `T (&err)[3]` in place and `out` last.
- **ARGS line:** in signature order and correct; it omits `out` and `err`.

**Tests** (as run by me; `ctest -R adjoint_rkf45_step`): 3/3 test cases, 24,814/24,814 assertions passed.
- **V1:** max relative error ≤ 3.83e-10 across 8 cases (4 phase/direction combinations × toy and planet scale) and the end-point-failure case (f7 false).
- **V2:** passes on every io spec and every per-output projection, with condition factor 1 everywhere except Fe hcp inside-out planet (2.08).
- **V3:** ok for every spec.
- **Hand points:** f7 false; eos_density's T0 kink at exactly T = 300 with k1T = 0; rho_guess = 0.5 exactly. The last two are in V2/V3 only, which is correct since they sit on kinks.
- **Domains:** the random domains keep every stage finite and more than 10h from T0. The writer's argument that f2…f6 false leaves no finite output to check holds, because the NaN spreads into every later stage.
- **Aliasing:** n/a, since there are no index parameters.
- **Registry:** `check_stale.py` reports OK.
- **verify.hpp:** the test includes it and sets no tolerance of its own. I couldn't confirm it is byte-identical to a reference copy: there is no git history, and hashing it inside a compound command was blocked for needing approval.

**Findings:**
1. src/adjoint/rkf45_step_adj.hpp:24 — **format finding (TBR line)**, non-blocking. The TBR line names argument slots (`y1[i]`, `dydt_out[i]`, `err[i]`), and its last clause "no external state written, no snapshot" is prose rather than a named item. The norm says the TBR line lists only locals and external state. Verified adjoints (e.g. the ring_fractions entry) use the same style, so this is consistent with the repo but not with the letter of the rule. **Fix:** drop the argument-slot items and the closing prose.

**Summary for reviewer_notes:** Independent SSA/TBR agree; six hydro_rhs composites on values (value views yt_j_v/k_j_v, gmm_loglik precedent) mirrored by hydro_rhs_adj, guess chain g1…g7 via recorded f2…f7 with +x arms, y1 correctly read as the end-point call's input before its own reverse statement; R1–R5, R7–R9 ok (R6 n/a); V1 ≤ 3.8e-10, V2 ok (factor ≤ 2.08), V3 ok over 8 cases plus the f7-false case, with hand points at the T0 = 300 and rho_guess = 0.5 kinks; one non-blocking TBR format note (argument slots and prose on the TBR line).

**Blocked actions:** two shell commands were auto-denied for needing approval. The first combined listing the study directory with an md5 of verify.hpp; the second redirected configure output to a file outside the working directory. I reran the build without the redirect and read the test with the file reader, so the review is complete. The only thing I couldn't do was the byte-check on verify.hpp.