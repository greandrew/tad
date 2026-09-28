## integrate_layer_adj
Files:
- `/tmp/aad-study/C-integrate_layer-full-r1/src/forward/tierC/integrate_layer.hpp` (changed, fixes finding 1)
- `/tmp/aad-study/C-integrate_layer-full-r1/src/adjoint/integrate_layer_adj.hpp` (changed)
- `/tmp/aad-study/C-integrate_layer-full-r1/tests/adjoint/test_integrate_layer.cpp` (changed)
- `/tmp/aad-study/C-integrate_layer-full-r1/adjoints.toml` (`depends_on` corrected, hash recorded with `--update`)

SSA: only the boundary Newton loop changed; the rest matches the version the reviewer checked against its own SSA/TBR.
1. Outer iteration i (host-only loop, count n): A `evolve_step` → tn, y1, d1, hn, st, gxI[i][0]; sok; bh (halving retry, copies [i]→[i+1]).
2. B: phase npI[i][0] (f0); `rhI[i][0] = eos_density`; inner state [0] copies.
3. C: pc; dm (plain); bk. Halving do-while j (host-only, count nd[i]) runs:
   - hh, then halving;
   - rs (restore or new grid point) → mR/yR/gxR;
   - fh;
   - tF; `hydro_rhs` → rF, k1F; fr/gx1; b1F;
   - `rkf45_step` → gxI[j+1], y1F, d1F, eF; fnF; rjF; accept;
   - aok, fp, `eos_density`.
4. D: cr. cP…c0 (R7), mb0, hc, g0, gb0, `hydro_rhs` → rb, kb; fb/gb1; `rkf45_step` → gbs[0], ye, de; g1; brk.
   - sN[0] = g0/(g0−g1), sh[0], `rkf45_step` → gbs[1], yb[0], db[0]; gs[0].
   - Newton k = 0…: slope[k], sN[k+1] = min(max(sN[k] − gs[k]/slope[k], 0), 1), sh[k+1], `rkf45_step` → gbs[k+2], yb[k+1], db[k+1], gs[k+1].
   - **Then** the stop test on gs[k+1].v; nb = k+1, so 1 ≤ nb ≤ 8 (bounded loop).
   - Exit versions: m = mb0 + sN[nb]·hc, y = yb[nb], dy = db[nb], `eos_density`; otherwise copies of [i][nd].
5. E: h[i+1] and the new grid point.

The reverse sweep is unchanged (k = nb−1…0).

TBR: all locals are stored per outer, halving or Newton iteration (R5). Branches are recorded per iteration (R4), and nd[i], nb[i], n and failed are recorded (R5). Non-differentiated values are plain (R7). There is no in-place external state. The TBR line now has only name + status items, with no out/ctl items and no closing prose.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density

Tests: V1 max rel err 5.3e-7 (hcp-liquid, which failed before; now fixed), 4.0e-7 (line 1), ≤1.7e-7 elsewhere | V2 max abs err ≤1.8e-12, but NaN at all 8 points of "mantle in badfunc" (the summary line prints 0 because `max` ignores NaN) | V3 ok on 7 cases, **fail** on "mantle in badfunc"

The primal tests (`primal_integrate_layer` against the MAGRATHEA golden values, and `primal_shot_residual`) still pass with the forward change.

Status: **left at `failed`, not `review`**. The test fails on the badfunc branch the reviewer asked me to cover, and the cause is outside this function. `check_stale.py` shows no STALE (transitive) entries. `shot_residual` is still pending with an empty hash.

Blocker (needs a decision by you or the user):
- The badfunc halving retry can be reached: a first step of 2e25–1e26 g from 0.1 GPa in the mantle overshoots to P < 0.
- On that path `evolve_step_adj` returns NaN adjoints. I checked this in isolation: status 2, seed only on the finite returned density, and t0.a, h.a, rho.a and y0.a all come out NaN.
- Mechanism: the failed attempt's outputs get zero adjoints, and the reverse sweep multiplies those zeros by the attempt's NaN partials (0·NaN = NaN).
- `f<dual>` is finite on the same path, so the NaN comes from the adjoint, not the forward.
- Under R3 `integrate_layer_adj` must mirror that call, so it cannot avoid this. The fix belongs either in `evolve_step_adj` (a verified dependency) or in the library: skip propagation when bar == 0 in `adj()` in `include/aad`, which is a DESIGN.md decision.
- I kept the case in the test and documented it in the test header, so the failure stays visible.

Judgement calls:
1. **Forward change (finding 1):** the Newton stop test now runs after each update, so s always gets at least one Newton step. I also updated the doc comment above the BEGIN marker.
2. **Line-1 domain narrowed to a 2–7 K start margin:** with 7–18 K, V1 failed at point 2, ∂(r, T)_out/∂T0, up to 2.4e-6 relative. I showed that this is FD truncation error, not an adjoint error:
   - the quotients at h/2, h, 2h, 4h grow as h² (ratio ≈ 4);
   - they are the same at ode_tol 1e-10, 1e-11 and 1e-12;
   - the adjoint value matches the extrapolated derivative;
   - the curvature comes from the adiabat running nearly parallel to line 1.
   
   The test header records this.
3. **Branches covered by V2/V3 points (checked with a traced copy):**
   - non-bracketing starts with g0 == 0 exactly, for line 2 at 120 GPa and for line 1 at 95 GPa and at 320/3 GPa;
   - the meeting point of the two lines, at 320/3 GPa, three quanta below;
   - the s → 0 clamp, at 121.4659 GPa one quantum below line 2.
4. **Branches justified as unreachable in the test header:**
   - `rjF`, `b1F` and `!fnF`: every fixed step is at most half the step just accepted, over the same stretch and phase, and none occurred in 400 runs with ode_tol 1e-10…1e-4;
   - the s → 1 clamp, which can't be placed from the inputs;
   - failure exits, which V3's value check cannot handle (NaN ≠ NaN).
5. **Registry:** I set `depends_on` and the hash, but left `status = "failed"` instead of `review` because the test fails.

For the exploration I used temporary files: a scratch test `tests/adjoint/test_zzscratch_il.cpp` and a scratch directory `build/scratch_il`. Both are deleted and the build is reconfigured. Nothing was committed.