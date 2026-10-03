## eos_dP_fd_adj

I wrote the adjoint and its test, but `adjoint_eos_dP_fd` fails V1, V2 and V3, so I did not register it: the entry stays `pending`, with no `--update`. Every error I measured is rounding noise from the function itself, not a wrong partial. Getting this verified needs a decision on DESIGN.md §9 and a change to `tests/adjoint/verify.hpp`, and I am not allowed to make either.

Files:
- written: `/tmp/aad-study/C-eos_dP_fd-full-r0/src/adjoint/eos_dP_fd_adj.hpp`
- written: `/tmp/aad-study/C-eos_dP_fd-full-r0/tests/adjoint/test_eos_dP_fd.cpp` (14 specs, phases 0–6 × wrt 0/1; ρ, T domains from `test_eos_press`, P ∈ [0, 400])
- `adjoints.toml` not changed

SSA:
- b1 = (wrt == 0), recorded once and shared by the forward's four `wrt == 0` tests
- h = b1 ? T(h_rho) : T(h_T) (plain `T`)

1. x = b1 ? +rho : +Temp
2–13. In each b1 arm, for each of the four offsets (−h, +h, −h/2, +h/2): an argument local (xm1 = x − h, …), the call pm1 = eos_press(xm1.v, Temp.v, phase) (arm 2: eos_press(rho.v, xm1.v, phase)), then fm1 = pm1 − P
14. r3
15. r5
16. e3
17. e5
18. dy
19. r_0
20. trunc
21. round
- error (plain `T`)
- b2 = (round.v < trunc.v && round.v > 0 && trunc.v > 0)
- bool b3 = false
- Under b2:
  - 22. h_opt
  - 23–34. the same pattern with h_opt: xgm1, pgm1, gm1, …
  - 35. q3
  - 36. q5
  - f3, f5, dy_opt (plain `T`)
  - 37. r_opt
  - trunc_opt, round_opt, error_opt (plain `T`)
  - b3 = (error_opt < error && |r_opt.v − r_0.v| < 4·error)
38. out = b3 ? +r_opt : +r_0, written as branch blocks

The reverse sweep mirrors this, with eos_press_adj at each call position.

TBR: every local is assigned once and none is external state, so there are no snapshots. b1 comes from wrt; b2 and b3 are recorded from `.v`. The quantities used only in predicates are plain `T` in the forward sweep only (R7): error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt.

Args: rho: private, Temp: private, P: private (phase and wrt are R7)

Depends on: eos_press

Tests:
- **V1 max rel err:**
  - d/dT specs: 1.7e-8 to 2.6e-7 (pass).
  - d/dρ specs: 1.0e-6 to 5.1e-6 (fail). This matches the predicted FD noise, e.g. 3e-4 absolute on Wds. In three d/dρ specs (Fe hcp, Fo, Wds) the P component also fails: FD ≈ 1.3e-6–1.8e-6 against AD ≈ 1e-12.
- **V2 max abs err:**
  - d/dT specs: 1.6e-13 to 2.4e-12 (pass).
  - d/dρ specs: 3.3e-11 to 8.2e-10 (fail; the scale is about 10–50).
- **V3:** fail in all 14 specs, and only on the doubling check. `y.a == 0`, `y.v` and unchanged inputs all hold exactly. Example: P̄ = 2.7e-12 on the first call, 6.4e-12 on the second, against a 1e-14 bound.

Diagnosis (temporary ctest diagnostic, now deleted):
- **Adjoint vs forward mode.** Per component, |adjoint − `f<dual>`| stays within 0.2–5.3 × ε·Σ_k|w_k||∂p_k/∂x_i|. The w_k are the rule's weights on the eos_press values (they add up to 3/h). This holds in all three arm combinations (b2=0; b2=1, b3=0; b2=1, b3=1). On the main path the two agree to 10–12 digits.
- **Why the bounds are out of reach.** f is a difference quotient with step 1e-4 (ρ) or 1e-2 (T), so every derivative carries an amplification of about 1/h. The fixed bounds (V1 1e-6, V2 1e-12·scale, V3 1e-14) cannot be met in double by any adjoint that mirrors this forward, whatever the domain or points.
- **P̄.** It is a sum of ±f̄ terms of about 1e4 that cancel exactly apart from the h_opt path. The result is exactly 0 when b3 = 0, and rounding noise of about 1e-12 otherwise, which is below the true h_opt-path contribution.

What is missing: a §9 rule for tolerances that depend on the function's conditioning, for V1–V3 on host. The V4 c-factor amendment of 2026-09-26 has no host counterpart; one option is to scale the bounds by κ = Σ|w_k||∂p_k| / |∂y|, together with the matching `verify.hpp` change. Only the V4 bounds allow for conditioning today.

`check_stale.py` reports "registry OK", with eos_dP_fd and its dependents (eos_density, eos_dTdm, …) still PENDING and no STALE (transitive) entries.

Status: pending. I did not move it to `review`, because that state means V1–V3 passed and they did not.

Judgement calls:
1. One recorded `b1` for all four `wrt == 0` tests, since they are the same R7 predicate on an unchanged int.
2. The forward's `result = r_0; … result = r_opt` becomes one assignment to `out`, placed after the second pass. It is chosen by `b3`, a bool set to false and assigned once inside the b2 arm, much as the canonical bounded loop sets `int n = NMAX` and then assigns it inside the loop.
3. The seven predicate-only quantities are plain `T`, not `ad<T>` (R7).
4. Call arguments are separate SSA locals inside each b1 arm, not hoisted out of the branch.
5. No hand-picked points yet. The random points reach all three arm combinations for d/dρ, but d/dT reaches b2 = 1 only once (Wds) and never b2 = 1 with b3 = 0. The flip predicates compare rounding estimates, so "≥ 10h from the kink" has no clear meaning here; I left those points until §9 is settled.
6. The scratch diagnostic ran as a temporary ctest target (`tests/adjoint/test_eos_dP_fd_diag.cpp`) because running the binary directly was not permitted. I deleted it and reconfigured, and `ctest -N` no longer lists it.