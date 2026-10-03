I derived `integrate_layer_adj` and registered it at `status = "review"`. V1, V2 and V3 pass on all 11 test cases. The full suite passes (55/55) and `check_stale.py` reports the registry OK with nothing stale. Nothing is committed.

Three things you should know before handing it to the reviewer:

- **Forward issue, not an adjoint bug.** The forward's own derivative (the dual tangent) drifts away from finite differences near phase crossings as `ode_tol` gets tighter. For a core crossing, dT_out/dT0 is off by 2e-8 at `ode_tol` 1e-9, 3e-6 at 1e-10, 8e-5 at 1e-12 and 2e-3 at 1e-13. Finite differences are stable to 1e-9 across tolerances and step sizes, and the adjoint matches the tangent to 1e-15 throughout. My reading of the cause: at tight tolerance the crossing step is at most M_earth·`ode_tol` long. The boundary fraction is then the chord g0/(g0−g1), whose denominator is only about 1e2–1e3 times the rounding of g's cancelling terms. The Newton step, which uses an analytic slope, is skipped because the chord's residual already passes. The forward's doc claim of agreement "to about 300·`ode_tol`" does not hold here. This is not mine to change.
- **What V1 does not cover.** Retries ending at `P_stop`, the backup loop at loose tolerance, tight core crossings and full golden layers are checked by V2/V3 only. A finite difference there sees step-control effects that the forward deliberately does not differentiate. Tight core crossings also fail V1 (8e-6 at 1e-9) because the backup loop re-places grid points at every perturbation.
- **What no test reaches.** Failure exits (all outputs NaN) cannot be compared by the harness. Also unreached: the no-bracket arm, a backup fixed step rejected by the control, and non-finite right-hand sides inside the backup loop and crossing step.

## integrate_layer_adj
Files: written `/tmp/aad-study/C-integrate_layer-full-r2/src/adjoint/integrate_layer_adj.hpp` and `/tmp/aad-study/C-integrate_layer-full-r2/tests/adjoint/test_integrate_layer.cpp`; changed the `integrate_layer` entry in `/tmp/aad-study/C-integrate_layer-full-r2/adjoints.toml` (status, depends_on, hash via `--update`).
SSA:
0. `hmax` (R7); `bdir = (dir > 0)`, recorded once.
1. `m[0] = +m0`, `y[0][k] = +y0[k]`, `h[0] = +h0`, `rt[0] = +rho0`, `gx[0] = +rho0`, `ph[0] = phase0`.
2. `gM[0] = bdir ? +m0 : Mtot - m0`, `gy[0][k] = +y0[k]`, `gr[0] = +rho0`; `pM/pP/pT[0]` plain; `cn[0] = 0`; `dy[0][k] = T(0)`.
3. Layer loop i (host-only, deque storage): while-test on `.v`, `n = i` on exit.
4. `evolve_step` on values produces `gxe[i]`, `ye[i][k]`, `de[i][k]`, `te[i]` (plain `hne[i]`, `ste[i]`, `reu[i]`).
5. `bok[i]` recorded.
6. `npA[i]`, `bnf[i]`.
7. `rtA[i] = eos_density(ye[i][1], ye[i][2], rt[i], npA[i])`.
8. `bpc[i]`; `dmv` plain; `bbk[i]`.
9. Backup version 0 = value copies of the stage after 4–7; `hD[i][0] = bbk ? dmv : hne`.
10. Backup loop j (nested deque): `hD[i][j+1]` plain; `brs` restore/grid arms (`cR`, `gxR`, `yR`, `mR`, `gMD`/`gyD`/`grD[j+1]`); `bsm`; `rF`, `k1F = hydro_rhs(...)`; `brf` selects `gx3`; `bb1` copies; else `hf = T(h)`, `rkf45_step` gives `gxD`, `y1F`, `eF`, `dyD[j+1]`; `acc` selects `mD[j+1] = mR + T(hD)` and `yD[j+1] = +y1F` or copies; `npD`, `bnD`, `rtD[j+1] = eos_density(...)` or copies; exits set `fD[i]`, `nd[i]`.
11. `bcr[i]`; `cP`, `cT`, `cTT`, `c0` (R7, every arm assigns all four).
12. `mb0[i]`, `hc[i] = mD - mb0`, `gg0[i] = g(gyD)`, `gb0[i] = +grD`.
13. `rb`, `kb = hydro_rhs(...)`; `brb` selects `gb1`.
14. `gb2`, `yc`, `ec`, `dc = rkf45_step(mb0, hc, ...)`; `gg1 = g(yc)`; `bbr[i]`.
15. `sN[0] = gg0/(gg0 - gg1)`, `hsN[0] = sN[0]*hc`, `rkf45_step` gives `gbN/ybN/ebN/dbN[0]`, `gsN[0]`.
16. Newton nb (bounded by `nb_max`, `nn[i]`): `size` plain; `slN[nb]`; `sN[nb+1] = min(max(sN[nb] - gsN[nb]/slN[nb], T(0)), T(1))`; `hsN[nb+1]`; `rkf45_step`; `gsN[nb+1]`.
17. Version i+1 after a phase change: `m = mb0 + sN*hc`, `y = +ybN`, `dy = +dbN`, `rt = eos_density(...)`, or copies of backup version `nd[i]`; `h[i+1] = T(hD)`.
18. No phase change: copies of `te/ye/de/rtA`, `h[i+1] = T(hne[i])`.
19. Retry: copies of version i (`gx` from `gxe`), `h[i+1] = T(h[i].v / T(2))`.
20. `fl[i]`, `bng[i]`; grid point `gM/gy/gr/gx[i+1]`; `n = i + 1` on `fl`.
21. `failed`: `out = T(NAN)`, or `out = +m[n], +y[n][k]`; `ctl` from `.v`.
TBR: all locals are SSA per-iteration deque storage (layer, backup and Newton levels) and stay live. Branch and loop decisions are recorded as per-iteration bools and counts (`n`, `nd[i]`, `nn[i]`), never re-evaluated. Callee outputs are recomputed identically by the `_adj` calls, and the adjoints of `kb`/`k1F` are collected from every `rkf45_step_adj` before `hydro_rhs_adj`. Plain-T value views are used in the forward sweep only. No external state is updated, so there are no snapshots (R6 n/a).
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (no shared-scattered or uniform arguments; ctl is a non-differentiated output, not accumulated)
Depends on: evolve_step, eos_density, hydro_rhs, rkf45_step, rkf45_hnew
Tests: V1 max rel err 7.05e-7 (worst of 11 cases; others 5.7e-7 down to 2.6e-12) | V2 max abs err 1.16e-10 (golden core, within its scale-relative bound, condition factor 1; all other cases ≤ 2.7e-15) | V3 ok (11/11)
Status: review
Judgement calls:
1. Copy-propagation: `m = tn; y = y1; dydt = d1` after `evolve_step`, `const S t0 = m`, and `dydt = d1` after `rkf45_step` are dropped; the callee output slots are used directly as the new versions.
2. Step lengths after the first are plain T (`hne`, `hD`), since the forward takes them from `aad::value`. The `ad<T>` slots `h[i]` (i ≥ 1) and `hf[i][j]` exist only because `evolve_step_adj`/`rkf45_step_adj` take `ad<T>&`; they hold constants and their mirrors consume the seed (the evolve_step `T(hn)` precedent). `m = t0 + h` in the backup loop is written `mR + T(hD)`.
3. The forward's `break`/`continue` exits are per-iteration recorded bools with one exit test at the end of each body (evolve_step precedent). The while-test sits at the top of the loop with `n = i`; `failed` is recorded from `fl[n-1]`. The forward's dead initial `status = ok` / `failed = false` get no statement, and status is not carried across layer iterations.
4. The backup loop nested inside the layer loop uses `std::deque<std::deque<...>>` storage. Backup version 0 is assigned on every phase-change path, with `nd[i] = 0` when there is no backup, so the post-backup state is always version `nd[i]`.
5. Newton's exit test stays at the top of its body, as in the forward; `nn[i]` counts the updates actually executed.
6. The TBR line is long but a single line, as required.