## integrate_layer_adj
Files: written `/tmp/aad-study/C-integrate_layer-full-r3/src/adjoint/integrate_layer_adj.hpp` and `/tmp/aad-study/C-integrate_layer-full-r3/tests/adjoint/test_integrate_layer.cpp`; changed `/tmp/aad-study/C-integrate_layer-full-r3/adjoints.toml` (the `integrate_layer` entry: `depends_on`, `status = "review"`, hash set by `--update`). Nothing under `include/`, `DESIGN.md`, `.claude/` or `verify.hpp` was touched. Nothing committed. Scratch files used during exploration have been deleted.

SSA (the full numbered key is in the adjoint header). Every loop-carried variable gets a version per layer iteration `k` (`s*[k]`) and per halving-loop iteration `j` (`w*[k][j]`). Where branch arms leave a variable in different versions, both arms assign the next version with `+x`.
1. `hmax` (plain); 2. `in = dir > 0` recorded; 3–13. initial state `sm[0]`, `sy[0][i]`, `sh[0]`, `srt[0]`, `sgx[0]`, `sgM[0]` (`+m0` | `Mtot - m0`), `sgy[0][i]`, `sgr[0]`, `sd[0][i] = T(0)`, plus plain `spM/spP/spT`, `scnt`, `ph`.
14. Layer loop (host-only; the top-of-loop test sets `n`); 15. `reuse[k]`; 16. `eg[k] = evolve_step(…)` with `ey`, `ed`, `et`, and plain `ehn`, `est`; 17. `ok1[k]`.
18–22. Accepted arm: `wm[k][0] = +et`, `hA[k] = T(ehn)`, `wy`/`wd` copies, merge copies of `gx`, `gM`, `gy`, `grho`.
23–24. `wnp[k][0]`, `bp0[k]`; `wrt[k][0] = eos_density(…)`.
25. `cross[k]`, `sdm[k]`, `big[k]` (= cross && dm > hmax).
26–37. Halving loop (host-only, count `nd[k]`): halve (`bh`), restore or new grid point (`br`), `bf1`, `hydro_rhs`, `fgx1`, badfunc arm | `rkf45_step`, `bb2`, `bacc`, accept arm; `stok`, phase, `eos_density`; after the loop, `fdw[k]` is recorded.
38–53. Crossing (`bc`): `cP..c0`, `mb0`, `hc`, `g0`, `gb0`, `rb`/`kb`, `gb1`, `gb2 = rkf45_step`, `g1`, `bk`; chord `s[0]`, `shc[0]`, `gbn[0]`, `gs[0]`; Newton loop (bounded, cap 8, `nN[k]`) over `slope`, `s`, `shc`, `gbn`, `gs`.
54. `bx`: `sm[k+1] = mb0 + s*hc`, `sy`/`sd` copies, `srt[k+1] = eos_density(…)`, else copies from slot `nd[k]`.
55. New grid point: `sh`, `sgM`, `sgy`, `sgr`, `sgx` for `k+1`.
56. Retry arm: `sh[k+1] = T(sh[k].v / T(2))` plus copies.
57. Failure exit (`n = k+1`, `failed`).
58. Outputs: `out`, or `T(NAN)` on failure; `ctl` from `.v`.

TBR: every local is SSA or per-iteration deque storage (nested for the halving loop, fixed arrays of `nb_max+1` for Newton). Callee outputs are recomputed identically by the `_adj` calls. Branch and count decisions are recorded (`bool`/`int`, R4/R5). Step control, phase ids and the boundary coefficients are plain T or int (R7). No external state is updated, so no R6 snapshot is needed.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private.

Depends on: evolve_step, hydro_rhs, rkf45_step, eos_density.

Tests: V1 max rel err 1.8e-7 (worst of 6 cases: 8.0e-11, 1.5e-10, 1.3e-10, 9.5e-8, 1.8e-7, 8.0e-11) | V2 max abs err 6.4e-15 (12 cases, condition factor 1 in all) | V3 ok (all 12 cases). 5190 assertions pass in 64.6 s. `check_stale.py`: registry OK, no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Six test cases are V2/V3 only.** The harness runs V1 on every case's random points, so these cases are excluded from V1 through a `with_v1` flag. The test header gives the reason for each:
   - **Core hcp↔liquid crossings (two cases).** The forward's own tangent is badly conditioned there, and the adjoint equals that tangent to 1e-14. The chord `s = g0/(g0 - g1)` divides by a difference of about (dg/dm)·hc ≤ (dg/dm)·M_earth·ode_tol, computed from terms of about 6000 K. This makes the tangent noisy at about 2e-6 (tol 1e-10) and 2e-4 (tol 1e-12) relative, while the finite difference is smooth and stable (8010.19 across FD steps from 1e-3 to 1e-7). V1 would fail there because of the forward, not the adjoint. This looks worth a forward-side follow-up. It also contradicts the forward doc's "≈300·ode_tol" agreement claim for core crossings.
   - **P_stop stops (two cases: the surface case with retries, and a core stop).** Where the stop falls depends on the step grid, so the output is not differentiable there.
   - **`ode_tol = 1e-6` (two cases).** This is the only regime where the Newton loop runs at all. At 1e-10 the chord is already converged. At 1e-6 the whole-integration FD agreement is only about 1e-3.
2. **Restructured control flow, mirrored in both sweeps.** Mid-body `break`/`continue` exits became recorded branches with one exit test per loop body (the same approach `evolve_step_adj` takes). The forward's nested `if (new_phase != phase) { if (dm > hmax) … }` became one recorded `big[k]`. The copy `t0 = m` became the SSA rename `rm`, and the `s * hc` argument became the SSA local `shc` because the callee adjoint needs an lvalue.
3. **Branches not covered by any test.** None of these can be reached with finite outputs:
   - the failure exits (outputs are NaN);
   - inside the halving loop, a fixed step with a non-finite RHS (`bb1`/`bb2`) or rejected by the control (`bacc` false);
   - the "status not ok" arm of the phase update.
   All other branches are exercised across the random and hand points: no crossing, cut right after halving, cut one step later, double crossing, non-bracketed crossing (inconsistent `phase0`), retries, P_stop, and Newton iterations.
4. **Header comment.** The adjoint carries a `//` header with an SSA key above `#pragma once`, following the `evolve_step_adj` precedent. It is not Doxygen.