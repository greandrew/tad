## Review: shot_residual_adj — REJECT

**Independent SSA/TBR agree:** yes. The signature matches: Rp, Pc, Tc, M and fc as `ad<T>&`; Tsurf, P0 and ode_tol as plain `T` (R7); `ad<T>(&F)[3]`. My SSA chain matches the adjoint's:
- Mc → Mm → Mtot → Mfit0 → bf/Mfit.
- The centre, then the adiabatic step with `Pcx` and `dPs` locals, then four `integrate_layer` legs.
- Recorded choices bm/bc between the output copies, and bxi/bxo for the corrections.

rho1 and rho_surf are plain `T`. The S(−1) density guesses and the constant slots (`yo[1]`, `yo[2]`, `rs_o0`) are constant `ad<T>` locals, which `_adj` needs because those parameters are `ad<T>&`. Every `ad<T>` local is SSA and live, nothing is overwritten, there is no loop at this level, and the ctl values are plain `T`. Each ARGS class matches mine (all private: the five inputs and F). The math functions are abs (in a predicate only), min, cbrt and pow with a constant exponent, and all four have rows in `partials.md`.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** each early return is a recorded guard (sA…sM), and F is written once per path.
- **R3:** checked statement by statement, including the order of the composite calls and every guarded block.
- **R4:** bf, bg, bm, bc, bxi and bxo are computed once from `.v`, with the same literals as the forward.
- **R8:** every grep hit has a plain `T` or `double` right-hand side.
- **R9:** no forbidden tokens, and `shared = []` so nothing is wrapped.
- **Format:** the TBR and ARGS blocks are one line each, the TBR line lists no inputs, the ARGS line is in signature order, and the body layout is correct. No format findings.

**Tests (my run, after a full rebuild):**
- V1: max rel err 4.61e-7 (Earth-like, 8 points) and 8.02e-7 (fitting-mass shift, 10 points).
- V2: 9.31e-10 at condition factor 18.96, and 1.15e-14 at condition factor 1.
- V3: ok in both cases.
- 823/823 assertions passed; `check_stale.py` reports "registry OK".
- `verify.hpp` is included, contains nothing specific to this function, and the test sets no tolerance of its own.
- The bf window edge is covered with V1 points 2e-5 away in fc, far more than 10h (about 1e-7). The branches bf, bm, bc, bxi and bxo are all taken.

**Findings:**
1. **Test coverage: a reachable branch has no test point.**
   - Where: `tests/adjoint/test_shot_residual.cpp:62-76` (the case list) and `:32-34` (the list of branches the test says are not reached).
   - What's missing: the `ph_c == 1` arm (liquid Fe centre) of the core-phase switch (`src/adjoint/shot_residual_adj.hpp:124`) is never taken. Every case uses Pc ≥ 1e11 with Tc ≤ 5500, which lands in hcp iron. This arm carries its own constants (V0 = 7.957, gamma0 = 2.033, beta = 1.168, gammainf = 0) in `gam`. Unlike bg and the M1 kink, it is reachable and the comment doesn't mention it.
   - Why it matters: I checked the adjoint's copy of that constant table against the forward by eye and it is identical. But step 3 requires a test point for every branch, and a wrong copy would only show up in V1.
   - Fix: add a liquid-core case, for example a Mars-like planet with M ≈ 0.1, fc ≈ 0.25, Rp ≈ 3.4e8, Pc ≈ 4e11 and Tc ≈ 4000 (liquid under `magrathea_find_phase(0, …)`), and include it in V1/V2/V3. If no such configuration gives a finite residual, add it to the "not reached" comment with the reason. The adjoint body needs no change.

**Summary for reviewer_notes:** REJECT (test only): the adjoint is an exact mirror, R1–R9 are clean, TBR/ARGS are in format, and V1 ≤ 8.0e-7, V2 ok (9.3e-10 at condition factor 18.96 / 1.2e-14), V3 ok; but no test case reaches the ph_c == 1 (liquid Fe centre) arm of the core-phase table, so add a liquid-core case or document why it can't be reached.