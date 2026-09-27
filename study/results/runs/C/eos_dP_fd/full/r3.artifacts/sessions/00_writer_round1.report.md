## eos_dP_fd_adj

I wrote the adjoint, but V1, V2 and V3 all fail, so I stopped before step 7: it is **not registered** and the registry entry is still `pending`. Every failure I checked traces to the function's conditioning (a finite-difference quotient with 1/h ≈ 1e4 amplification). Passing needs a DESIGN §9 / `verify.hpp` change, which is not mine to make.

The test file is in the tree and `ctest -R adjoint_eos_dP_fd` currently fails (3 of 3 test cases). You can keep it to reproduce the result or remove it.

```
## eos_dP_fd_adj
Files: written /tmp/aad-study/C-eos_dP_fd-full-r3/src/adjoint/eos_dP_fd_adj.hpp, /tmp/aad-study/C-eos_dP_fd-full-r3/tests/adjoint/test_eos_dP_fd.cpp; adjoints.toml unchanged
SSA: 1 b1=(wrt==0) recorded; 2 x = +rho | +Temp; 3 h = b1 ? T(h_rho) : T(h_T) (R7 plain);
     4-15 per b1 arm, for each of (x-h, x+h, x-h/T(2), x+h/T(2)): z = arg; pz = eos_press(z.v, Temp.v, phase)
          [arm wrt=1: eos_press(rho.v, z.v, phase)]; f = pz - P   (zm1,pzm1,fm1 … zph,pzph,fph);
     16 r3; 17 r5; 18 e3; 19 e5; 20 dy; 21 r_0; 22 trunc; 23 round; 24 error;
     25 b2 = (round.v<trunc.v && (round.v>0 && trunc.v>0)) recorded;
     26 [b2] h_opt; 27-38 [b2] same 12 statements with h_opt (wm1,pwm1,gm1 … wph,pwph,gph);
     39-47 [b2] q3, q5, f3, f5, dy_opt, r_opt, trunc_opt, round_opt, error_opt;
     48 b3 = b2 && (error_opt.v<error.v && |r_opt.v-r_0.v| < 4·error.v) recorded; 49 out = +r_opt | +r_0.
     Reverse: exact mirror; each eos_press call becomes eos_press_adj(z, Temp, phase, pz) / eos_press_adj(rho, z, phase, pz).
TBR: every local is live by R1/R2 (one item per local in the // TBR: line); b1, b2, b3 recorded once (R4); no external state written, no snapshot
Args: rho: private, Temp: private, P: private (phase, wrt are R7: not listed)
Depends on: eos_press
Tests: V1 max rel err 6.19e-06 (worst, phase 4 wrt rho; wrt T specs ≤ 6.9e-08) FAIL | V2 max abs err 1.31e-09 (worst, phase 4 wrt rho; wrt T ≤ 2.6e-12) FAIL | V3 fail (all 14 specs, doubling check only)
Status: pending (not registered: blocked on the §9 tolerances; no --update run)
Judgement calls: see below
```

**Why I believe the adjoint is right**
- **V2 vs. the rounding floor:** a temporary diagnostic, now removed, replicated V2's tangents. In all 14 specs the V2 error is only 0.34–2.3 × eps·|ȳ|·Σ|w_k·ḟ_k|/h_eff, the size of the terms that cancel in the difference quotient. A wrong or missing partial would give ratios of about 1e4 or more.
- **V1:** 46 failing checks.
  - 16 are on the rho component for wrt=rho, with rel err ≤ 6.2e-6. The result carries about 1e-9–1e-8 of rounding noise, and V1 takes a second finite difference of it with a step of about 2.5e-5.
  - 30 are on the P component. The adjoint gives about 1e-12, because P cancels exactly except through h_opt. The finite difference resolves only rounding noise, about 2.6e-6.
  - All rho and T components pass for wrt=T.
- **V3:** 105 failing checks, all the doubling check. `y.a == 0`, `y.v` and inputs-unchanged pass everywhere. Leaves receive cancelling contributions of about ±1e4·ȳ (1/h), so the second call's running sum rounds at about 1e-12 against a limit of 1e-14·max(1,|x̄|).

**What is missing (your decision, not mine):** either condition-aware V1/V2/V3 bounds in DESIGN §9 and `verify.hpp`, like the 2026-09-26 V4 amendment (the measured V2 ratio ≤ 2.3 suggests an eps·Σ|terms| bound), or a decision that callers (`eos_density`, `eos_dTdm`, `shot_residual`) treat `eos_dP_fd` as not differentiated.

**Judgement calls**
1. The forward's parameter `T` is renamed `Temp` because `T` is the template scalar. `eos_press_adj` does the same.
2. All four `wrt == 0` tests (the two ternaries and both `if` blocks) share one recorded `b1`, since they test the same unchanged int.
3. `result = r_0; … result = r_opt;` becomes one assignment of `out` from `b3 = b2 && (…)`. Only the value of `b3` is recorded; the forward's nested `if` is flattened into this `&&`, so `b3` is `const` and recorded once.
4. The `eos_press` arguments are SSA locals inside each `b1` arm, as written in the source, not hoisted out of it.
5. Statements whose adjoints are always zero (`error`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`, which only feed predicates) are kept in the mirror.
6. There are no hand-chosen points at the `b2`/`b3` flips, because their location has no closed form. Random points already cover all three outcomes. Each spec adds one P = 0 point.
7. The registry entry has `depends_on = []`, which is wrong: it should be `["eos_press"]`. I left it for whoever registers.

`python3 tools/check_stale.py` reports "registry OK" with 8 PENDING entries and no STALE dependents. I did not commit anything.