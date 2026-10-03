## Review: eos_density_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA from the forward alone matches the adjoint's line for line, with no differences:
- **Constants and recorded bools:** the phase table (`mmol`, `V0`, `P0`) is R7, selected by `phase`. The input checks are recorded bools (`b0`, `b1`), then come `Pg`, `below_P0`, and the reset predicate from `bg` and `d_guess`.
- **`d_guess`:** it is a plain `T` computed from `.v`. It only decides the predicate, so it correctly has no `eos_dP_adj`.
- **Loop storage:** `rho[i]`, `f[i]`, `df[i]` and the Newton candidate `rn`/`pn`/`fn`/`dfn[i]`, plus the limited-point `pl[i]`, are stored per iteration. `bn`, `bl`, `bh`, `cv[i]` are recorded per iteration.
- **Loop count and final test:** `n` is recorded under the forward's cap `max_iter = 100`. The final test `!finite(rho[n]) || !cv[n-1]` matches the forward's exit condition exactly.
- **Arguments and math:** no external state, so no snapshot. P, T and rho_guess are all private. The only math function is `abs`, used only in the convergence predicate on `.v`, so it has no partial and no kink.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok (shared list empty, no `aad::shared`).
- **R3:** every arm is mirrored as a block in reverse order. The composite calls `eos_press`/`eos_dP` map to `eos_press_adj`/`eos_dP_adj` at the mirrored positions with the same argument order. The loop is reversed `n-1…0` with no exit test.
- **R8:** the grep hits are only the `double` constant table and `int n`. Every value copy is written `+x`.
- **Signature:** `(ad P, ad Temp, ad rho_guess, int phase, ad out)`. Renaming T to `Temp` is required because of the template parameter `T`.
- **TBR/ARGS format:** two lines, locals only, ARGS in signature order without `out`. This follows the normative format.

**Tests (my run, after a full rebuild):** `adjoint_eos_density` passes, 2001 assertions across 16 cases (7 phases × default/guess start, plus the two below-P0 cases for phase 1).
- **V1:** max relative error 9.4e-14.
- **V2:** max absolute error 9.8e-17, condition factor 1 everywhere.
- **V3:** ok on all 16 cases.
- **Test file:** it includes `verify.hpp` and states no tolerance of its own. The domains respect P ∈ [0, 1e16] and T > 0.
- **Kink points:** below-P0 V1 points are at P = 2e5 (the flip is at 1e6), and P = 1e6 and P = 0 are V2/V3 points.
- **Aliasing and staleness:** no aliasing case is needed (no index parameters). `check_stale.py` reports "registry OK".

**Findings (none of these reject):**
1. `tests/adjoint/test_eos_density.cpp:32–81` has a test-coverage gap. There is no V2/V3 point at the reset threshold `rho_guess = 0.5`. There is also no point for the reset caused by a negative slope (`d_guess < 0` with guess ≥ 0.5). The bg-reset cases do cover the reverse statements of that arm; only the value predicate differs. Fix: add V2/V3 points at `rho_guess = 0.5` and, if one exists, a guess whose `eos_dP` is negative.
2. An observation at `src/adjoint/eos_density_adj.hpp:192–194`, not a violation (R3 requires the exact mirror). When a step is limited, the reverse sweep still calls `eos_dP_adj`/`eos_press_adj` at the discarded point `rn[i]` with a zero seed. If the partials there were ever non-finite (an overshoot into a bad region), 0·inf would put NaN into the gradient. None of the tested points shows this. It is worth a V2 point where a Newton step overshoots to rn ≤ 0, if one can be constructed.
3. Also a note: the loop storage is about 14 KB of local memory per thread on device (9 arrays × 100 `ad<double>`). No rule applies; it matters for V4 occupancy.

**Summary for reviewer_notes:** Bounded Newton loop (cap 100, n recorded from .v) with per-iteration rho/f/df/rn storage and bn/bl/bh/cv recorded bools is an exact mirror; `d_guess` is correctly R7 with no reverse call, and `eos_press_adj`/`eos_dP_adj` sit at mirrored positions. V1/V2/V3 pass on all 16 cases (7 phases × default/guess, plus phase 1 below P0). Non-blocking: no V2/V3 point at the `rho_guess = 0.5` reset threshold or the negative-slope reset arm.