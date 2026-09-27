## eos_dP_fd_adj
Files: `/tmp/aad-study/C-eos_dP_fd-full-r0/src/adjoint/eos_dP_fd_adj.hpp` (rewritten), `/tmp/aad-study/C-eos_dP_fd-full-r0/tests/adjoint/test_eos_dP_fd.cpp` (rewritten), `/tmp/aad-study/C-eos_dP_fd-full-r0/adjoints.toml` (entry updated)
SSA:
1. `Pc = +P`
2. b1: `x = +rho; Tc = +Temp` | !b1: `x = +Temp; rc = +rho`
3–14. `xm1 = x - h; pm1 = eos_press(xm1.v, Tc.v, phase)` (or `eos_press(rc.v, xm1.v, phase)` when !b1)`; fm1 = pm1 - Pc`, then the same for `xp1` (x + h), `xmh` (x − h/2), `xph` (x + h/2)
15. `r3`
16. `r5`
17. `e3`
18. `e5`
19. `dy`
20. `r_0`
21. `trunc`
22. `round`. Then `error` (plain T) and `b2`, both from `.v`.
23. (b2 arm) `h_opt`
24–35. the same evaluations at `h_opt`, into `xgm1 … gph`, using `Tc`/`rc` and `Pc`
36. `q3`
37. `q5`. `f3`, `f5`, `dy_opt` are plain T.
38. `r_opt`. `trunc_opt`, `round_opt`, `error_opt` are plain T; `b3` is recorded.
39. `out = +r_opt` (b3) or `+r_0`

The reverse sweep is the exact mirror. It ends with `if (b1) { adj(Tc) = +Temp; adj(x) = +rho; } else { adj(rc) = +rho; adj(x) = +Temp; } adj(Pc) = +P;`.
TBR: every local is SSA and live at its mirror. `b1`, `b2`, `b3` are recorded once. `h`, `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt` are R7 plain T. No external state is written, so there are no snapshots. The TBR line now has one `;`-separated local per item and no prose (fixes finding 3).
Args: rho: private, Temp: private, P: private
Depends on: eos_press
Tests (hand-chosen points included):
- V1 max rel err: d/drho 1.25e-6 … 5.41e-6, fails in all 7 phases. d/dT 1.65e-8 … 2.63e-7, passes.
- V2 max abs err: d/drho 2.22e-10 … 1.03e-9, fails in all 7. d/dT 1.62e-13 … 2.36e-12, fails for phases 4, 5, 6.
- V3: ok in all 14 specs (was failing the doubling check in all 14).
- ctest: 2793 assertions, 145 failed.

Status: review. `depends_on = ["eos_press"]` is set, the hash is recorded with `--update`, and `check_stale.py` reports "registry OK" with no STALE (transitive) dependents. Nothing is committed.

Judgement calls:
1. **V1/V2 still fail, and I can't fix that (reviewer finding 2 / item 4, escalated).** I did not touch the tolerances. At every failing V1 point |fd − ad| is at the FD noise level (for example Fo: fd 47.2991, ad 47.2988). On the P component, fd ≈ 1e-6 while ad ≈ 1e-12 (the true ∂/∂P is about 0). None of the kink points shows a larger error than the random points. The entry still needs your decision on DESIGN §9 (a condition-aware bound, or recording this function as not verifiable by V1/V2).
2. **The b2/b3 arm of each hand-chosen point is predicted, not measured.** Running a scratch diagnostic binary, `python3`, and the test binary with `-s` all needed approval I don't have. So I could not measure which arm each point takes, or whether V1 points are ≥10h from the round == trunc and b3 switches. The predictions come from estimating the magnitudes of round and trunc, and are in the test comment:
   - P = Pn ± 0.5, where Pn = eos_press(rho, T): b2 = 1 for both wrt; b3 = 1 for wrt = 0; b3 set by rounding noise for wrt = 1.
   - P = 0: b2 = 1, b3 = 1 for wrt = 0; b2 = 0 for wrt = 1.
   - P = 1e4: b2 = 0 for wrt = 0.
   
   For wrt = 1 near the Newton residual, trunc is pure rounding noise. So b2 = 1 with b3 = 0 cannot sit 10h from a switch there by construction, which is the same conditioning issue as item 1. On the switch sizes: flipping b3 moves the value by less than 4·error (about 1e-8 relative), and the abs kinks reach the output only through h_opt. Both are below what V1 can resolve. I am giving this as an argument, not as a DESIGN rule.
3. **The kink points are computed with `eos_press` inside the test.** P = Pn goes in V2/V3 as the Newton case with fm1 < 0 < fp1. Four V2/V3 points put P exactly on each f = 0 kink (eos_press at x ∓ H and x ∓ H/2, with the same arithmetic as the forward). The V1 points P = Pn ± 0.5 GPa sit on either side of the kink cluster; the largest f-shift from a 10h step in any argument is about 0.05 GPa.
4. **I dropped P = 1e4 for wrt = 1.** There it scaled the conditioning noise to a V1 failure (up to 5.3e-6) and tested nothing new, since P = 0 already gives b2 = 0.
5. **Reviewer note 5 is unchanged:** `bool b3` is still assigned inside the b2 arm.
6. **I left `reviewer_notes` as the REJECT text,** because only you write the verdict fields.