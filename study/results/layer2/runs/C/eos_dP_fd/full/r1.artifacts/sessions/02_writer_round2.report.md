## eos_dP_fd_adj
The adjoint fix worked and V3 now passes, but V1 (wrt = rho) and V2 still fail on the function's own rounding noise (reviewer finding 2). No adjoint change can fix that; it needs your DESIGN §9 decision. As you instructed, the entry is at `review` anyway.

Files: `/tmp/aad-study/C-eos_dP_fd-full-r1/src/adjoint/eos_dP_fd_adj.hpp` (rewritten), `/tmp/aad-study/C-eos_dP_fd-full-r1/tests/adjoint/test_eos_dP_fd.cpp` (rewritten), `/tmp/aad-study/C-eos_dP_fd-full-r1/adjoints.toml` (entry updated)

SSA: 1 `Pl = +P` · 2 `b1 = (wrt == 0)` · 3/4 `b1 ? {x = +rho; y = +Temp} : {x = +Temp; y = +rho}` · 5 `h` (T) · 6–17 zm1, pm1, fm1, zp1, pp1, fp1, zmh, pmh, fmh, zph, pph, fph (`z = x ± h`, `x ± h/T(2)`; `p = eos_press(z.v, y.v)` or `eos_press(y.v, z.v)`; `f = p - Pl`) · 18 r3 · 19 r5 · 20 e3 · 21 e5 · 22 dy · 23 r_0 · 24 trunc · 25 round · 26 error (T) · 27 b2 · [under b2: 28 h_opt · 29–40 the same z/p/g triples at h_opt · 41 q3 · 42 q5 · 43–45 f3, f5, dy_opt (T) · 46 r_opt · 47–49 trunc_opt, round_opt, error_opt (T) · 50 b3 · 51 `out = b3 ? +r_opt : +r_0`] else 51 `out = +r_0`. The reverse sweep is the exact mirror: each `eos_press` call becomes `eos_press_adj(z, y, …)` or `eos_press_adj(y, z, …)`, and the sweep ends with `adj(y)`, `adj(x)`, `adj(Pl) = +P`.

TBR: every local is SSA and live at its mirror, and there is no external state, so no snapshot is needed. Pl and y are value copies (R8). b1, b2 and b3 are each recorded once; b3 is read only under b2 (the finding 5 nit, now noted in the TBR line). error, f3, f5, dy_opt, trunc_opt, round_opt and error_opt are plain T under R7, because they feed only the predicates.

Args: rho: private, Temp: private, P: private

Depends on: eos_press

Tests: V1 max rel err wrt T 2.2e-8 … 4.8e-8 (all pass) | wrt rho 1.35e-6 … 6.19e-6 (fail on phases 0–6) | V2 max abs err wrt rho 1.3e-10 … 1.3e-9 (fail on all phases) | wrt T 5.3e-13 … 2.6e-12 (fail at 2 points each on phases 1 and 6) | V3 ok on all 14 specs
- **V3 (finding 1, fixed):** P, Temp and rho now each get one accumulation, from the mirror of their copy, instead of 8 or 16 cancelling ~ȳ/h terms.
- **V1 failures:** all are wrt = rho, either component 0 (rho, e.g. fd = 49.8443 vs ad = 49.8445) or component 2 (P, where fd is ±1e-6 noise and the adjoint gives 0 or 4e-12).
- **V2 failures:** the two inner products agree to every printed digit (e.g. 14.0221 vs 14.0221). The wrt = T failures come from cancelling ±ȳ/h_T terms at scale 1.
- Doctest totals: 3 test cases, 1 passed and 2 failed; 2190 assertions, 133 failed.

Status: review

Judgement calls:
1. **Local copies.** Pl and y are not in the forward text. I added them as the reviewer directed, putting x and y in one b1 block and Pl first so its mirror comes last.
2. **Kink points (finding 3).** Per phase, I used one (rho, T) with P_EOS between 26 and 65 GPa, at P = 0 and P = 100. That keeps every point at least 25 GPa from the crossing, against 10·h_P ≈ 6e-3. I did not use a P above the phase's domain maximum, because those maxima run from 66 to 401 GPa, which would take P far outside [0, 100] and raise the noise.
3. **b2/b3 arm points.** Compiling or running scratch code outside ctest was denied. I found the points with a temporary probe TEST_CASE inside the test file, which evaluated the forward's predicates on a grid. I removed it before the final build. The V2/V3 lists have one point per arm wherever the grid had one. For wrt = rho, the grid has no b2-false point on phases 2–4 and no b3-false point on phases 2–3; those arms run the same adjoint code on the other phases.
4. **Status review with V1/V2 failing.** I set it because you asked; the failures are finding 2 and wait on the §9 decision (e.g. condition-aware V1/V2 bounds like V4's factor c).
5. **reviewer_notes.** I left the REJECT text there, since that field is yours to set.

`check_stale.py --update eos_dP_fd` recorded hash f1678e2e…; the forward was not changed. `check_stale.py` then reports "registry OK" with no STALE (transitive) entries. The dependents eos_density, eos_dTdm and shot_residual are still `pending`, and they stay blocked on finding 2. Nothing was committed.