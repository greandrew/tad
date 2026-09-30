## integrate_layer_adj
Files: changed `/tmp/aad-study/C-integrate_layer-full-r0/src/adjoint/integrate_layer_adj.hpp` (TBR line, R7 literals), `/tmp/aad-study/C-integrate_layer-full-r0/tests/adjoint/test_integrate_layer.cpp` (DEV block removed, one new case, three new V2/V3 points, header text), `/tmp/aad-study/C-integrate_layer-full-r0/adjoints.toml` (status only)
SSA: unchanged from the previous derivation; I re-checked it against the forward and the reviewer's independent SSA matched it. It uses the host-only layer loop over pass i, a host-only halving loop over k nested in pass i, and a bounded Newton loop (cap nb_max).
1. `m[0], y[0][j], hs[0], rh[0], gx[0], gM[0], gy[0][j], gr[0] = +inputs` (gM via `Mtot - m0` when outside-in); `dy[0][j] = T(0)`; recorded `n`.
2. Per pass i: `gxe[i] = evolve_step(values)` gives `y1, d1, tn`; recorded `okE[i]`, `rt[i]`.
3. okE: `wm/wy/wd/wg/wgM/wgy/wgr[i][0] = +…`; `np[i] = find_phase`; `wr[i][0] = eos_density(…)`; recorded `nf[i]`, `pc[i]`, `hv[i]`.
4. Halving pass k: restore arm (`ag, ay, am, wgM, wgy, wgr[k+1]`) or keep arm (`wgM, wgy, wgr[k+1], ag, ay, am`) under the recorded `rs[i][k]`. Then `hk = wh[k+1]`, `rr = hydro_rhs`, `bg = fr ? +rr : +ag`, `fg = rkf45_step`, `wg/wd[k+1]`. Then `wm[k+1] = am + hk` with `wy[k+1] = +fy` and `wr[k+1] = eos_density`, or the not-accepted copies. Recorded `hf, pf, acc, okr, fr, fin`; `nh[i]` and `hfl[i]` recorded.
5. Crossing (cr): `mb0, hc = wm[q] - mb0, g0a` (or `pb0, g0` with Dunaeva), `gb0, rb = hydro_rhs, gb1, gb2 = rkf45_step (ye, de), g1a` (or `pb1, g1`). Recorded `br`.
6. Bracket (br): `s[0] = g0/(g0-g1)`, `sh[0]`, `gbn[0]`, `gsa[0]` (or `pbs[0], gs[0]`). Newton k < nn[i]: `sla[k]` (or `pbt, dTt, sl[k]`), `s[k+1] = min(max(s[k] - gs[k]/sl[k], T(-1)), T(2))`, `sh[k+1]`, `gbn[k+1]`, `gsa[k+1]` (or `pbs, gs[k+1]`). Then `mx = mb0 + s[nn]·hc`, `rx = eos_density`.
7. Join of pass i+1: `m, y, dy, rh` from the crossing or from `w*[q]`; `hs[i+1] = wh[q]` (a constant); then `gM, gy, gr, gx[i+1]`. On the retry arm, value copies of pass i with `hs[i].v / T(2)`.
8. `out[j] = +m[n] / +y[n][j]`, or `T(NAN)` when the recorded `failed` is set. `ctl` is computed from `.v` and has no reverse statement.

The reverse sweep mirrors 8…1 with the same recorded bools and counts, and `g(values)` becomes `g_adj(...)`.
TBR: unchanged except for the reviewer's format fix. The line lists only locals and recorded quantities: the per-pass, per-halving-pass and per-Newton-iteration storage (R5), the recorded bools and counts (R4/R5), and the R7 value views and coefficients. The `out[j]`, `ctl[j]` and "no snapshot" items are gone. No external state is updated in place, so there is no R6 snapshot.
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density
Tests: V1 max rel err 9.87e-07 (the worst of 7 cases, mantle outside-in; the others are 1.7e-09 to 4.95e-07; the new Ice VI case is 2.76e-08) | V2 max abs err 6.74e-07 (hot core, condition factor 1.12; the new Ice VI case is 5.98e-09, condition factor 5.73) | V3 ok (all 7 cases). doctest: 5/5 test cases, 4835/4835 assertions, 206.6 s. The full build shows no warnings. `check_stale.py`: registry OK, no STALE (transitive) dependents; the only other line is `PENDING: shot_residual`.
Status: review
Judgement calls:
- **Finding 1:** the DEV block is deleted. The test compiles, and nothing in it refers to `scratch` or `il_instr` any more.
- **Finding 2:** the TBR line now ends at "…n recorded (R5); failed recorded once from fl[n - 1] (R4)".
- **Finding 3:** I chose `T(literal)` for the coefficients (`cP[i] = T(1)`, `line1 ? T(-12.8) : T(-13.7)`, and so on) rather than storing them as `double`.
- **Finding 4:** I used a temporary instrumented copy of the forward in `build/scratch/` and a temporary `tests/adjoint/test_zzprobe_scratch.cpp` to see which inputs take which path. Both are deleted and the build tree is reconfigured; the probe matched `integrate_layer` bitwise on every run.
  - **cr && !br:** reachable. It is a V2/V3 point in the hydrosphere case: Ice Ih one ulp below 0.208566 GPa, whose crossing step ends exactly on the line, so g1 == 0.
  - **Clamp at 2 and −1:** reachable only on the Dunaeva curve at the rounding level (raw values 2.139 and −1.015). That needs phase0 = 9, so I added a realistic case, "9 Ice VI outside-in VI-VII", whose random points all cross via the Dunaeva curve. The two clamp points are V2/V3 only, with m0 = 0, which lies outside that case's domain; the harness doesn't check hand points against the domain.
  - **hf:** stated as unreachable in the test header. It needs three control rejections of fixed steps that are at most half an accepted adaptive step. The probe saw no rejection on any case's inputs at ode_tol from 1e-10 to 1e-2.
  - **Ice VI | VII vertical line:** not a non-bracket route. The triple point is at about 2.2159 GPa, so Ice VI never reaches 2.216 GPa.
- **Registry:** I left `reviewer_notes`, which still holds the old REJECT text, for the main agent to overwrite.