## eos_density_adj
Files:
- written `/tmp/aad-study/C-eos_density-full-r0/src/adjoint/eos_density_adj.hpp`
- written `/tmp/aad-study/C-eos_density-full-r0/tests/adjoint/test_eos_density.cpp`
- changed `/tmp/aad-study/C-eos_density-full-r0/adjoints.toml`: `depends_on`, `status = "review"`, hash set via `--update`

SSA: signature `eos_density_adj(ad<T>& P, ad<T>& Temp, ad<T>& rho_guess, int phase, ad<T>& out)`
1–7 `rho_eps_rel`, `eps_abs`, `max_iter = 100`, `mFe`, `mSi`, `mMg`, `mO` (R7 constexpr) · 8 phase table `mmol`, `V0`, `P0`: every arm, default included, assigns each once (R7) · 9 `b_in = !finite(P.v) || !finite(Temp.v)` · 10 `b_rng = P.v < 0 || P.v > 1e16` · 11 `out = T(NAN)` (b_in arm) · 12 `out = T(NAN)` (b_rng arm) · else arm:
- 13 `Pg = P / T(1E10)`
- 14 `below_P0 = Pg.v < T(P0)`
- 15 `b_guess = rho_guess.v < 0.5 || !finite`
- 16 `reset = true` (b_guess arm)
- 17 `d_guess` = `T(0)` or `eos_dP(rho_guess.v, Temp.v, phase, 0)` (R7)
- 18 `reset = d_guess < 0`
- 19 `rho[0]` = `T(mmol/V0) + Pg/T(1E3)` or `+rho_guess`
- 20 `p0 = eos_press(rho[0].v, …)` · 21 `f[0]` = `p0 - Pg` or `T(P0) - Pg` · 22 `df[0]` = `eos_dP(rho[0].v, …, 0)` or `T(0)`
- bounded loop over `i`, cap `max_iter`:
  - 23 `rho0[i] = +rho[i]`
  - 24 `bN[i] = !(df[i].v == 0)`
  - 25 `rn[i]` = `rho0[i] - f[i]/df[i]` or `+rho0[i]`
  - 26 `pn[i] = eos_press(rn[i].v, …)` · 27 `fn[i]` = `pn[i] - Pg` / `T(P0) - Pg` / `+f[i]` · 28 `dfn[i]` = `eos_dP(rn[i].v, …)` / `T(0)` / `+df[i]`
  - 29–30 `bl[i]`, `bh[i]`
  - 31 `rho[i+1]` = `T(0.95)*rho0[i]` / `T(1.05)*rho0[i]` / `+rn[i]`
  - 32 `pl[i] = eos_press(rho[i+1].v, …)` · 33 `f[i+1]` · 34 `df[i+1]` (same arms)
  - 35 `cv[i]` (stopping test on `.v`) · 36 `n = i+1; break` when `cv[i]` or rho not finite
- 37 `b_fail = !finite(rho[n].v) || !cv[n-1]`
- 38 `out` = `T(NAN)` or `+rho[n]`

The reverse sweep is this list mirrored. `g(….v)` becomes `eos_press_adj` / `eos_dP_adj(…, 0, …)` at the mirrored positions; the reverse loop runs `n-1 … 0`.

TBR: every local is live under R1/R2, and none has a prose exception.
- **Per iteration (R5):** `rho[i+1]`, `f[i+1]`, `df[i+1]`, `rho0[i]`, `rn[i]`, `pn[i]`, `fn[i]`, `dfn[i]` and `pl[i]` are stored. `bN[i]`, `bl[i]`, `bh[i]` and `cv[i]` are recorded (R4, R5).
- **Loop count:** `n` is recorded (R5).
- **Recorded once (R4):** `b_in`, `b_rng`, `below_P0`, `b_guess`, `reset`, `b_fail`.
- **Plain values:** `d_guess` is R7 and read in the forward sweep only. The phase table and constexpr scalars are R7 constants.
- **External state:** none written, so no snapshots.

Args: P: private, Temp: private, rho_guess: private (`shared = []`)
Depends on: eos_press, eos_dP
Tests (8 cases: phases 0–6, plus phase 1 with P below P0):
- V1 max rel err 2.0e-10 (Fo; the other cases are at or below 1.3e-13)
- V2 max abs err 2.3e-16 (condition factor 1 in every case)
- V3 ok in all 8 cases

All 30 `adjoint_*` tests pass, and `check_stale.py` reports `registry OK`, with no stale or transitive entries.

Status: review

Judgement calls:
1. **`d_guess` is R7.** The `eos_dP` call that feeds it only decides `reset`, so it is a plain `T` with no `eos_dP_adj` mirror. R7 forbids an `ad<T>` whose adjoint is never used.
2. **Early returns and the final NaN test.** They follow the `debye3_adj` pattern: an if / else-if chain on `b_in` and `b_rng`, both recorded up front. The else arm's locals and bools are declared ahead of the chain without initialisers and assigned once in the arm, so they are not `const`. The forward's `iter`/`converged` become `n` and `cv[i]`, and the final test reads `cv[n-1]`.
3. **Two limiter arms share one output array.** The `bl` and `bh` arms both write their `eos_press` result into `pl[i]`; they are mutually exclusive, so it is still assigned once per path. `rho0` is kept as the value copy `rho0[i] = +rho[i]` rather than copy-propagated into `rho[i]`.
4. **Some mirrored arms never run.** The `below_P0` arms inside the Newton and limiter stages are unreachable in practice: `df` is 0 there, so there is no Newton step and no limiting. They are mirrored anyway.
5. **NaN outputs give NaN adjoints, not 0.** When the forward returns NaN because the iteration failed, the reverse loop pushes a zero seed through non-finite iterates, and 0·inf gives NaN input adjoints. The `dual` tangent gives 0 there. This follows mechanically from mirroring the iterations executed. It is not tested, because V1–V3 cannot compare NaN.
6. **Test domains.**
   - `rho_guess` in Brg starts at 3.5: from 0.54 at P ≈ 5e12 the forward does not converge in 100 iterations and returns NaN. The reset arm is still covered by a hand point at −1.
   - `below_P0` jumps, so it is a real kink and gets its own case with P in [1e3, 9e5].
   - The other value-dependent switches (reset, zero slope, limiter, iteration count) move the converged value by less than the stopping tolerance, so they are treated as §9 count flips, not kinks.
7. **The harness barely tests the P derivative.** dρ/dP is about 1e-12 per µbar (cgs), while V1's floor is 1e-6·max(1,…) and V2's is 1e-12·scale. A per-component scratch comparison against the `dual` tangent was not possible because writing outside the repo was not approved. The primal test does check the forward's dρ/dP against 1/(∂P/∂ρ), but that is the forward, not the adjoint.