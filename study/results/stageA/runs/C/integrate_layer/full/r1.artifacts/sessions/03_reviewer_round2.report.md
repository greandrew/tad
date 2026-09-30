## Review: integrate_layer_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same design it uses:
- The two uncapped loops (the layer loop and the phase-boundary do‑loop) keep every loop-carried `ad<T>` in `std::deque` storage, one element per pass. The Newton loop is bounded by `nb_max = 8`, and its trip count is recorded once.
- `P_stop` and `ode_tol` are plain `T`. `pM`/`pP`/`pT`, `dm`, `size` and the boundary coefficients are plain values, used only by the step control, the stop tests and `ctl`.
- Every predicate is recorded as a `bool` or `int`, including the loop counts `n`, `nd[i]` and `nbn[i]`.
- `out` is private. `ctl` is a non-differentiated `T&` output with no reverse statement.
- No arguments are shared, and there is no in-out slot, so no composite call passes an in-out argument.
- Math used: `abs` (only inside the Newton exit test, computed on values), and `min`/`max` for the Newton clamp (tie → first argument). The clamp's kink is covered by test points at 0 and at 1.

The only difference from my derivation is that step lengths after the first are held as `ad<T>` constants whose adjoints go nowhere. That's forced by the `ad<T>& h` parameters of `rkf45_step_adj` and `evolve_step_adj`, and `evolve_step_adj` (verified) already does the same. It gives the correct zero derivative.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **R3:** I compared both sweeps arm by arm and the reverse is the exact mirror:
  - the retry arm, the grid-point tail, and the tail of the phase-boundary crossing step (the Newton loop reversed `k = nbn-1…0`, then the chord);
  - the crossing block, where all the step-fraction solves' `rkf45_step_adj` calls add into `xkb` before `hydro_rhs_adj` uses it up;
  - the do‑loop reversed `j = nd-1…0`, with both `br`/`bh` arms and the rejected and non-finite fixed-step arms;
  - the do-loop entry copies, then `eos_density_adj`, then `evolve_step_adj`.

  The expression text is identical at `:449↔574`, `:462↔566`, `:464↔565`, `:473↔558`, `:425↔591`, `:439↔584`, `:455↔569` and `:470↔560`.
- **R5:** Host-only form. `emplace_back` comes before each assignment, the reverse loops have no exit test, and the Newton storage is sized `[nb_max+1]`.
- **R8:** Every bare right-hand side found by the grep is an `int`, `bool` or plain-`T` value view.
- **R9:** No `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which matches the registry's `shared = []`.

Signature order follows DESIGN §4, and the adjoint is marked `AAD_HOST`. The TBR and ARGS lines are in the normative format: exactly two lines, locals only, and ARGS reads `m0; y0; h0; rho0; m_end; Mtot; out`, all private, in signature order. The prose problem on the TBR line from the earlier round is fixed.

**Tests:** `ctest -R adjoint_integrate_layer` passed (3/3 test cases, 7258 assertions); `check_stale.py` reports the registry OK.
- **V1:** worst 6.6e‑8 ("6 PPv to Brg in"), then 6.4e‑8 ("4 Rwd to Brg out") and 4.3e‑8 (Brg→Rwd→Wds); every other case is at or below 3.1e‑9.
- **V2:** worst 1.4e‑14 ("Fe liquid loose out"), all others ≤ 4.4e‑15; condition factor 1 in all 12 cases.
- **V3:** ok in all 12 cases.

The test includes `verify.hpp`, which was last modified before this derivation, so it's consistent with being unmodified. The test sets no tolerance of its own, and its domains respect h0 > 0, P, T > 0 and m0 < m_end. The earlier round's coverage gaps are closed:
- **q == 6:** the PPv→Brg case, with V1.
- **Non-bracketing crossing:** "Fe liquid loose out".
- **Clamp at 1 and at 0:** V2/V3 points, which DESIGN §9 allows on a kink.
- **Also covered:** both `line1` arms (V2/V3), the badfunc retry, and the P_stop exit.

For the do‑loop arms it can't reach, the test gives reasons:
- **Proven unreachable:** the unhalved-step arm (`bh` false) and the too-small-step exit (`fh`). `h > hmax` holds at every pass entry, so the step is always halved and `h/2 > hmax/10`.
- **Argued, not proven:** a rejected fixed step, a non-finite fixed step, and `xfin` false. The case is the h⁵ error scaling inside the accepted interval, backed by a search over about 2e4 inputs. I checked the mirror of these arms by reading instead (`:337–370` against `:600–626`).

I didn't confirm branch-by-branch which arms each test point hits. That would need a probe program, and my Bash use is limited to building and running tests. So the per-point coverage rests on the test's own documentation, which fits the per-case results above.

**Findings:** none that block. Two notes:
1. `src/adjoint/integrate_layer_adj.hpp:77`: the TBR line leaves out the `constexpr` constants (`ME`, `ok`, `failure`, `badfunc`, `nb_max`, `g_rel`), which neighbouring adjoints list as "R7 constant". This isn't one of the normative format findings. Optionally add them on the next derivation.
2. `tests/adjoint/test_integrate_layer.cpp:43–56`: four do‑loop arms are argued unreachable rather than exercised, two of them only by search. Nothing to fix now. If the forward's step control ever changes, these arms need to be looked at again.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R5, R7–R9 ok, R6 n/a, mirror checked arm by arm incl. do-loop and Newton; TBR/ARGS in format; V1 ≤ 6.6e-8, V2 ≤ 1.4e-14 (factor 1), V3 ok on 12 cases; earlier coverage gaps closed (q==6, non-bracketing, clamp at 0/1), remaining do-loop arms argued unreachable in the test.