## Review: eos_density_adj — APPROVE

The adjoint matches my own derivation statement for statement and passes V1, V2 and V3 on all 8 cases. It has two minor findings that don't block approval: a TBR-line format issue and a test comment that promises a point the test doesn't contain.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived the following from the forward alone, and the adjoint matches all of it:
- **Constants and bools:** mmol, V0 and P0 are R7 constants. `d_guess` is a plain `T` used only for the `reset` decision, so it gets no `eos_dP_adj` call. The early-exit bools and `below_P0` are recorded once.
- **State before the loop:** `Pg`, the start point `r[0]`, and the start residual and slope `f[0]`, `df[0]` via the value calls `eos_press` / `eos_dP`.
- **Loop:** bounded, cap 100. Per iteration it has a Newton-step bool, the Newton point with its residual and slope re-evaluated, lower/upper limiter bools with the limited point re-evaluated, and a convergence flag decided on `.v`. The count `n` is recorded.
- **Output:** a final NaN decision, otherwise `out = +r[n]`.
- **ARGS:** P, T and rho_guess are all private; nothing is shared or uniform.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (bounded) · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `out`, `Pg`, `p0` and each `pn[i]`/`pc[i]` are assigned once on every path.
- **R3:** each iteration's limiter block is mirrored before its Newton block. Inside each block the order is `eos_dP_adj`, then `adj(f)`, then `eos_press_adj`. The start state is undone before `r[0]`, then `Pg`. Argument order is (rho, Temp, phase[, wrt], out).
- **R4:** the step bool, both limiter bools, `below_P0` and `bf` are recorded from `.v` and never re-evaluated. Computing the predicates before the early-exit chain has no side effects.
- **R5:** the cap is the forward's `max_iter`; `n` is set once at the `break`; the reverse loop runs `n-1 … 0` with no exit test.
- **R8:** the grep hits for bare copies are all compound expressions (`r[i] - f[i]/df[i]`, `pc[i] - Pg`, …).
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens; `shared = []` and nothing is wrapped.
- The phase-table constants are held in `double`, which follows the precedent of the verified `eos_press_adj` and `eos_dP_adj`.

**Signature:** `(P, Temp, rho_guess, int phase, out)` follows §4. The rename `T` → `Temp` is needed because `T` is the template parameter.

**Tests (as run by me, after a full rebuild):**
- **V1:** passes on all 8 cases (12–13 points each). Max relative error 1.1e-13 (Fe hcp), and 3.3e-21 for Fe liquid below P0.
- **V2:** passes on all 8 cases. Max absolute error between 7.9e-31 and 1.4e-18, condition factor 1.
- **V3:** ok on all 8 cases.
- ctest reports 1284 of 1284 assertions passed.

The test includes `verify.hpp` and states no tolerance of its own. Its domains are inside the forward's constraints, and every branch has hand-chosen points: reset, spinodal reset, both limiter directions, a zero Newton step at P = 0, the below-P0 case for Fe liquid on both sides, and all 7 phases. The V1 points sit at least 10h from the real discontinuities (rho_guess = 0.5 and P = 1e6 µbar in the below-P0 case). No indices are parameters, so no aliasing case is needed.

**Findings (neither causes rejection):**
1. **Format** — `src/adjoint/eos_density_adj.hpp:26`: the TBR line lumps several R7 constants and recorded bools into shared items with prose qualifiers. Examples are "rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO R7 constants (stmt 0)", "b0, b1, below_P0, b_rg, reset recorded once (R4)" and "d_guess R7, forward sweep only (stmt 2)". The normative format asks for one `;`-separated item per local. Fix: list each constant and bool as its own item (e.g. `mmol R7 (stmt 1); V0 R7 (stmt 1); …; below_P0 recorded (R4); …`) and drop "forward sweep only". Lumping the per-iteration arrays with "stored per iteration … n recorded (R5)" is the canonical form and is fine.
2. **Test comment vs data** — `tests/adjoint/test_eos_density.cpp:24` says "P = 1e6 exactly in V2/V3 only", but the V2/V3 list at line 47 has no P = 1e6 point. Both sides of the `below_P0` branch are already covered, so no branch goes untested. Fix: either add `{1e6, 3000.0, 7.0}` to that V2/V3 list, or correct the comment.

**Other things to know:**
- **Weak V1 check on P:** because P is in µbar, V1's floor of 1 makes its bound on ∂ρ/∂P effectively 1e-6 absolute, while the derivative is about 1e-12. So V1 on P is loose, and the P-derivative rests on V2 (observed error at least 6 orders of magnitude below the derivative) and on my line-by-line mirror check. This comes from the harness, not this adjoint.
- **Blocked checks:** two things I tried were refused by the sandbox. I couldn't compare `verify.hpp`'s hash with other study trees, so "unmodified" is based only on the test including it and overriding nothing. I also couldn't print V1's per-component output (`-s`).
- **Stack use:** each call keeps about 13 KB of per-iteration storage (8 × 101 `ad<double>` plus the bool arrays). That's a device performance note, not a rule issue.

**Summary for reviewer_notes:** MAGRATHEA Newton density adjoint is an exact bounded-loop mirror (cap 100, n recorded, per-iteration r/f/df/rn/fn/dfn/pn/pc with bn/blo/bhi/cv bools, eos_press_adj/eos_dP_adj at mirrored positions, d_guess plain T for the reset predicate only); V1/V2/V3 pass on all 7 phases plus the Fe-liquid below-P0 regime; format finding: lumped R7 constants/bools and prose on the TBR line; test comment claims a P = 1e6 V2/V3 point that is absent.