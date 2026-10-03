## mode8_loglik_adj
Files:
- written: `/tmp/aad-study/C-mode8_loglik-full-r4/src/adjoint/mode8_loglik_adj.hpp`
- written: `/tmp/aad-study/C-mode8_loglik-full-r4/tests/adjoint/test_mode8_loglik.cpp`
- changed: `/tmp/aad-study/C-mode8_loglik-full-r4/adjoints.toml` (status `pending` → `review`; hash recorded with `check_stale.py --update mode8_loglik`, `3ff3c3315e34…`)

SSA:
1. `chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2))`
2. `chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2))`
3. `out = T(-0.5) * (chi2_mass + chi2_rad)`

The reverse sweep is statements 3, 2, 1 with `adj(...)` on the left-hand side. There are no branches, loops, in-place updates or composite calls.

TBR: `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. No external state is written, so nothing needs a snapshot.

Args: M: private, R: private. `M_obs`, `sigma_M`, `R_obs` and `sigma_R` are R7 plain `T` in their forward positions. They get no accumulation, so they are not on the ARGS line.

Signature: `mode8_loglik_adj(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`

Depends on: none

Tests: V1 max rel err 5.53e-15 (Earth-like), 3.90e-15 (TRAPPIST-1e-like) | V2 max abs err 1.42e-14 (both cases, condition factor 1) | V3 ok (both cases). 224/224 assertions passed.

Status: review

Judgement calls:
1. The forward's doc comment says "all arguments private, the observations uniform", but it also marks the observations and sigmas "not differentiated (R7)". I followed R7 and DESIGN §4 (a non-differentiated parameter keeps its forward type as plain `T`), as `rkf45_hnew_adj`'s `T eps_rel` does. That means the observations get no adjoint and are neither uniform nor shared on the ARGS line. The main agent may want the doc comment's "uniform" wording aligned with this; I did not edit it, because the forward is not mine to change.
2. The test fixes the four R7 data values in wrapper lambdas, as `test_llsq_term.cpp` does. There are two cases: Earth-like (1.0 ± 0.1, 1.0 ± 0.02) and TRAPPIST-1e-like (0.692 ± 0.022, 0.920 ± 0.013). The function is smooth, with no kink, so the hand-chosen points are the observation itself (pow base exactly 0, zero gradient) and the domain corners.

`check_stale.py` reports "registry OK" (exit 0) with no STALE (transitive) dependents; the only other lines are 8 informational PENDING entries. Nothing was committed.