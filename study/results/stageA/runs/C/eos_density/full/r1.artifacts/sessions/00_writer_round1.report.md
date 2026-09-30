## eos_density_adj
Files: written `/tmp/aad-study/C-eos_density-full-r1/src/adjoint/eos_density_adj.hpp` and `/tmp/aad-study/C-eos_density-full-r1/tests/adjoint/test_eos_density.cpp`; changed `/tmp/aad-study/C-eos_density-full-r1/adjoints.toml` (entry `eos_density`, hash from `--update` `c5dca84e…`)
SSA: forward `T` is renamed `Temp`. Statements 11–34 run in the final else arm of the `b0`/`b1` chain.
1–7. R7 constants `rho_eps_rel, eps_abs, max_iter(=100), mFe, mSi, mMg, mO`
8. phase table `mmol, V0, P0`, assigned once in every switch arm including default (R7)
9. `b0 = !finite(P.v) || !finite(Temp.v)` → `out = T(NAN)`
10. `b1 = P.v < 0 || P.v > 1e16` → `out = T(NAN)`
11. `Pg = P / T(1E10)`
12. `below_P0 = Pg.v < T(P0)`
13. `bg = rho_guess.v < T(0.5) || !finite(rho_guess.v)`
14. `d_guess = (bg || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0)` (R7, predicate only)
15. `reset = bg || d_guess < T(0)`
16. `reset ? rho[0] = T(mmol/V0) + Pg/T(1E3) : rho[0] = +rho_guess`
17–19. if `below_P0`: `f[0] = T(P0) - Pg; df[0] = T(0)`; else: `pe = eos_press(rho[0].v,…)`, `f[0] = pe - Pg`, `df[0] = eos_dP(rho[0].v,…,0)`
Bounded loop over `i`, cap `max_iter`:
20. `bn[i] = !(df[i].v == 0)`
21–24. if `bn[i]`: `rn[i] = rho[i] - f[i]/df[i]`, then `fn[i]`, `dfn[i]` (with `pn[i] = eos_press(rn[i].v,…)`), or the `below_P0` constants; else the copies `+rho[i]`, `+f[i]`, `+df[i]`
25–26. `bl[i] = rn[i].v < 0.95·rho[i].v`, `bh[i] = rn[i].v > 1.05·rho[i].v`
27–30. if `bl[i]`/`bh[i]`: `rho[i+1] = T(0.95|1.05)*rho[i]`, `pl[i] = eos_press(rho[i+1].v,…)`, `f[i+1]`, `df[i+1]` (or the `below_P0` constants); else the copies `+rn[i]`, `+fn[i]`, `+dfn[i]`
31. `cv[i]` = the GSL delta test on `.v`
32. exit on `cv[i] || !finite(rho[i+1].v)` sets `n = i+1`
33. `bfail = !finite(rho[n].v) || !cv[n-1]`
34. `bfail ? out = T(NAN) : out = +rho[n]`
The reverse sweep is the exact mirror: `i = n-1 … 0`, no exit test, and `g(...)` becomes `g_adj(...)` at the mirrored positions.
TBR: all locals are SSA and live. `rn, pn, fn, dfn, rho, pl, f, df` are stored per iteration (R5). `bn, bl, bh, cv` are recorded per iteration, and `b0, b1, below_P0, bg, reset, bfail` once (R4). `n` is recorded (R5). `d_guess` is R7 and read only in the forward sweep. There is no external state, so no snapshot.
Args: P: private, Temp: private, rho_guess: private (`shared = []`)
Depends on: eos_press, eos_dP (both verified)
Tests: V1 max rel err 9.38e-14 (worst case, 0 Fe hcp default) | V2 max abs err 9.79e-17 (worst case, 2 Fo guess; condition factor 1 in every case) | V3 ok in all 16 cases. There are 7 phases, each run with the default start and a near-root guess, plus 2 Fe-liquid below-P0 cases. doctest: 2001/2001 assertions pass, and all 30 `adjoint_` ctests pass.
Status: review
Judgement calls:
1. **Test weakness on the P input.** The harness floors V1's scale at 1, and dρ/dP is only about 1e-12 per µbar, so V1 barely tests the P component. I checked this by temporarily flipping one sign (`adj(fn[i]) = pn[i] + Pg`) and then restoring it. V1 still passed, with its worst error at 7e-12. V2 did catch it, with 34 failures, but only by 1–60× over its 1e-12 floor. The harness is off-limits to me, so I'm only reporting this; the main agent may want to take it up. T and rho_guess are tested properly: in the below-P0 guess case dρ/drho_guess = 1.
2. **Early NaN returns.** The two early returns are the `b0`/`b1` arms of one if/else-if chain, recorded up front from input values, as in `debye3_adj`. The Newton sweep's locals are declared before the chain. The control bools `below_P0, bg, reset, bfail` and `d_guess` are declared without a value and assigned once, in the last arm. The Release `-Werror` build gave no warnings.
3. **`d_guess` is R7.** It is `eos_dP` on values and has no reverse statement, because it only feeds the `reset` predicate.
4. **Zero-slope and unlimited paths.** When the slope is zero or the step is not limited, the forward leaves rho/f/df unchanged. I wrote these as `+x` value copies into the next SSA elements (R8) rather than conditional indexing.
5. **Test points in the NaN arms.** `P < 0` and `P > 1e16` points are left out entirely, because V3 cannot compare NaN results. P = 0 and the below-P0 flip point P = 1e6 appear only in the V2/V3 lists.