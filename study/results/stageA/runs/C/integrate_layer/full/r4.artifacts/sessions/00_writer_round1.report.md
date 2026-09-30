## integrate_layer_adj

The adjoint is written, V1/V2/V3 pass, and it is registered at `status = "review"`. V1 runs on only 6 of the 11 test cases, a judgement call explained below. Nothing is committed.

Files: `/tmp/aad-study/C-integrate_layer-full-r4/src/adjoint/integrate_layer_adj.hpp` (new), `/tmp/aad-study/C-integrate_layer-full-r4/tests/adjoint/test_integrate_layer.cpp` (new), `/tmp/aad-study/C-integrate_layer-full-r4/adjoints.toml` (entry changed from `pending` to `review`; `depends_on` filled in; `check_stale.py --update` run). I created two temporary exploration files (a probe test, and an instrumented copy of the forward under `build/scratch`) and deleted both.

SSA: [i] = pass i (outer loop), [i][k] = step k of the halving loop, [i][nb] = Newton step (the file header has the full key):
1 `m[0]=+m0` · 2 `y[0][j]=+y0[j]` · 3 `h[0]=+h0` · 4 `rh[0]=+rho0` · 5 `gx[0]=+rho0` · 6 `bd: gM[0]=+m0 | Mtot-m0` · 7 `gy[0][j]=+y0[j]` · 8 `gr[0]=+rho0` · 9 `dy[0][j]=T(0)`
10 `gxE[i]=evolve_step(...)`
11 step accepted: `mI[i][0]=+tE`, `hA=T(hnE)`, `yI/dyI[i][0]=+yE/+dE`, plus join copies
12 retry: `h[i+1]=T(h[i].v/T(2))`, plus join copies
13 `rhI[i][0]=eos_density(...)`
14 `hK[i][0]=T(dmv)`
15 halving loop k: halve h; restore or accept the grid point; fixed step (`hydro_rhs`, `rkf45_step`); then phase and density
16 crossing step: `mb0, hc, g0, gb0, rb/kb, gb1, gb2/ye/de, g1`
17 bracketed: chord `sN[0]`, Newton loop (`slope`, clamped `sN[nb+1]`, `sh`, `gbN`, `gs`), then `m[i+1]=mb0+sN[nN]*hc`, `y/dy[i+1]`, `rh[i+1]=eos_density`
18 join copies into `m/y/dy/rh[i+1]`
19 `h[i+1]` join
20 new grid point: `gM, gy, gr, gx[i+1]`
21 `out`

TBR: No external state is changed and nothing needs a snapshot. All state carried between passes is stored per pass, and halving-loop state per [i][k], in `std::deque` (host-only loop form). Newton state is stored in fixed `[nb_max+1]` arrays per pass (bounded loop, cap 8). The callee adjoints recompute their outputs identically. The loop counts `n`, `nI[i]`, `nN[i]` and the exit flags `fl[i]`, `flI[i]` are recorded. `pM/pP/pT` only feed `ctl`, and `dmv` is only a predicate and a constant, so all four are plain `T`.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (`P_stop, ode_tol, dir, layer, phase0` are constants; `ctl` is not differentiated)

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew (called on values only, as in the evolve_step entry), eos_density

Tests: V1 max rel err 8.94e-7 (6 cases; the others 7.7e-11 to 2.9e-7) | V2 max abs err 3.77e-15 (11 cases, condition factor 1) | V3 ok (11 cases). Full ctest: 55/55 pass.

Status: review

Judgement calls:
1. **V1 is skipped for 5 cases, which run V2/V3 only:**
   - the Newton iterations, which only run at ode_tol 1e-4;
   - the surface-retry case, where the P_stop exit point depends on the step grid;
   - both inside-out core crossings (Fe hcp to liquid).

   For those two core crossings I measured FD of the whole integration against the dual tangent. At 1e-10 they differ by 1.2e-6 and 2.4e-6. At 1e-11 and 1e-12 the FD is smooth but sits a steady 1e-5 to 2e-4 away from the tangent. At 1e-9 and above the FD jumps with the step size. V2 (about 1e-15) shows the adjoint reproduces the forward's own derivative exactly. The mismatch comes from the forward's step control, which is not differentiated. The `evolve_step` test restricts V1 for the same reason. No tolerance was changed.
2. I lengthened the `line2` case's interval so every point really crosses the boundary. It then failed V1 by 1.5%; the earlier pass happened only because 3 of its 8 points never crossed. I made it V2/V3 only rather than shorten the interval again.
3. Where a variable is unchanged on one path, the SSA join is an explicit `+x` copy in the branch arm. The halving-loop index 0 holds the post-step state.
4. The mid-body exits (failure, retry) are recorded bools, with the exit tests at the end of the body. The while test runs at the top of each pass on `.v` and has no mirror.
5. Every version of the forward's `h` after the first is an `ad<T>` holding a `T(...)` constant, following the `evolve_step_adj` precedent.
6. `flI[i]` (a bool) is set once as a default and once at the loop exit, the same pattern as the canonical `n`.

Findings about the forward (reported, not fixed):
- **It can fail to terminate.** When the path runs nearly parallel to the lower Fe melting line (tried: outside-in, 60 GPa, 3188 K), the phase flips back and forth. It advanced about 1e17 g per pass and ran past 20,000 passes without finishing. The test domains avoid this region.
- **Its documentation understates the derivative error at crossings.** The docs say the derivative matches FD to about 300·ode_tol. At phase crossings the gap grows as the tolerance tightens: up to 2e-4 at 1e-12 (core) and 2.4e-6 at 1e-10.
- **Two parts of the halving loop were never reached** in any configuration I tried: the rejected fixed step and the bad-function arms. They are mirrored, but not exercised by V1–V3.

`shot_residual` depends on this function and is still `pending`; `check_stale.py` reports no STALE (transitive) entries.