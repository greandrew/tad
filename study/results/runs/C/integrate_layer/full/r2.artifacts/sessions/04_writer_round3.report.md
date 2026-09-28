## integrate_layer_adj

Three of the four findings are resolved, but finding 2 is not: covering the retry arm exposed a real defect. At that one point the adjoint returns NaN input adjoints (x̄) where the tangent is finite, so the suite has 7 failing assertions there (1 V2, 6 V3). All seven are at the "core in freeze" surface point; every other check passes.

**Why it fails:** on its bad-function exit, evolve_step returns a finite density with a finite tangent (dg/dh = −4.0e-27). But `evolve_step_adj` still runs `rkf45_step_adj` over the failed attempt, whose stage values are not finite, and each reverse statement pushes 0·NaN into every input. I reproduced this on `evolve_step_adj` alone at the first retry state, seeding only the returned density: every input adjoint is NaN. `integrate_layer_adj` must mirror that call (R3), so it cannot avoid this. The fix belongs to evolve_step/rkf45_step, or to a library rule that skips propagation when the incoming adjoint is 0 (a DESIGN §3 / `include/aad` change). Either needs your decision.

```
## integrate_layer_adj
Files: /tmp/aad-study/C-integrate_layer-full-r2/tests/adjoint/test_integrate_layer.cpp (rewritten); /tmp/aad-study/C-integrate_layer-full-r2/src/adjoint/integrate_layer_adj.hpp (TBR line only, body unchanged); /tmp/aad-study/C-integrate_layer-full-r2/adjoints.toml (status = "review", hash re-recorded, unchanged)
SSA: unchanged from the previous derivation, statements 1–71 listed in the adjoint's header: 1 hmax, 2 bd, 3–13 loop state i=0 (M, Y, H, RT, GX, PH, GM, GY, GR, PM/PP/PT, CN, DY); outer iteration i: 14 RU, 15 Xd[i][0]=evolve_step(…)→EY, ED, ET, EH, ES, 16 eo; eo arm 17 Md/Hd/Yd/Dd[0], 18 Nd[0]/nf, 19 Rd[0]=eos_density, 20 GMd/GYd/GRd[0], 21 pc/DM/dw, 22 Hd[1]=T(DM); halving loop j 23 ha→Hd[j+2], 24 rs arms (restore or keep), 25 lo, 26 T0, 27 RR=hydro_rhs→K1, 28 fr→XA, 29 !f1 arm, 30 Xd[j+1]=rkf45_step→Y1, EE, D1, 31 Dd[j+1], 32 !f2 arm, 33 HN/sk, 34 sk arm, 35 accept Md/Yd, 36 so→Nd/nq/Rd, 37 exit; 38 cx/HF; 39 CP/CT/CTT/C0, 40 MB, 41 HC, 42 G0, 43 GB0, 44 RB=hydro_rhs→KB, 45 fb→GB1, 46 GB2=rkf45_step→YE, EC, DE, 47 G1, 48 br; 49 SS[0], 50 SH[0], 51 GN[0]=rkf45_step→YB, EB, DB, 52 GS[0]; Newton k: 53 SL, 54 SS[k+1], 55 SH[k+1], 56 GN[k+1], 57 GS[k+1]; 58 M[i+1], 59 Y/DY/CN, 60 RT=eos_density; 61 !(cx&&br) arm; 62 H[i+1], 63 PH/PM/PP/PT, 64 GM, 65 GY, 66 GR, 67 GX; !eo arm 68 rt, 69 retry state; 70/71 outputs.
TBR: one ;-separated item per local (was grouped). Outer and halving-loop ad<T> state stored per iteration (R5, std::deque, nested for j). Newton storage per iteration (R5, cap nb_max) with KN recorded. Branch bools recorded per (inner) iteration (R4); n and fl recorded. Control and non-differentiated values are plain (R7). Value views are plain T, forward sweep only. Composite-call outputs are recomputed identically by their _adj. out slots are written once; ctl has no reverse statement; no in-place external state, no snapshot (R6).
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density (no STALE (transitive) dependents; check_stale: registry OK)
Tests: V1 max rel err 4.5e-9 core out | 4.2e-9 core in | 9.6e-7 core out melt | 4.7e-7 core in freeze | 9.4e-7 mantle out | 8.1e-11 mantle in PPv | 4.2e-8 mantle in PPv-Brg — all pass (Mars and coarse: V2/V3 only) | V2 max abs err ≤ 2.8e-14 on every case except core in (1.7e-10), all within bound, except 1 fail: core in freeze point 8 (⟨x̄,ẋ⟩ = NaN, ⟨ȳ,ẏ⟩ = −0.55) | V3 ok on 9 cases, fail on core in freeze (point 8 only, NaN doubling checks); 4951 assertions, 7 failed, all at that point
Status: review
Judgement calls: see the list after this block.
```

**Judgement calls**

1. **Finding 1 (line1 V1).** I added a new line1 case, "core in freeze", which passes V1 (4.7e-7).
   - It is an inside-out outer core of a Mercury-like planet: liquid at 8 GPa, 5–16 K above the melting line, freezing at 7.4–7.8 GPa, ode_tol 3e-12.
   - It is robust beyond the seeded points: worst ratio 0.74 over 32 further random points.
   - The Mars case is kept but runs V2/V3 only. I measured why its V1 cannot pass at any ode_tol, and both causes are in the forward:
     - the chord's tangent error from g0 − g1 grows as 1/ode_tol (1.4e-5 at 5e-12);
     - the jumps from the step after the switch grow with ode_tol (20–57× the bound at 2e-10 to 5e-10).
   - The previous derivation only tried ode_tol from 1e-10 down to 2e-12.
2. **Finding 2 (arm coverage).**
   - !br: three V2/V3 points on "core out melt". Two are steps that straddle the 106.7 GPa line switch, found by bisecting T0. The third starts phase0 = 1 at a state below the melting line.
   - Retry arm: covered, and it fails as described above. I kept the failing point in the suite rather than drop a case.
   - !f1 and the similar !fb arm: unreachable by construction; the reason is documented in the test.
   - !f2 and sk (the latter was not flagged): not reachable in any configuration I tried (ode_tol from 1e-14 to 1e-5, near-surface layers of both layers); the reason is documented.
3. **Newton loop, not flagged by the reviewer.** No point in the old suite ran the boundary Newton iteration. I added "core out melt coarse" (V2/V3 only, ode_tol 1e-5), where all 9 points run one iteration.
4. **Finding 3.** The PPv m0 range is now [1.12e27, 1.123e27], strictly below the smallest m_end of 1.1236e27.
5. **Units.** The test now has per-case power-of-two units, and outputs are scaled by their own units rather than the input units. Existing cases keep their old units, so their results are unchanged.
6. **Registry.** Following my instructions I set `status = "review"` despite the known failure, and left the old REJECT text in `reviewer_notes`. That field is the main agent's to update.

Nothing was committed. Evidence: `/tmp/aad-study/C-integrate_layer-full-r2/build/il_run2.log` is the final verbose test output; `il_run0.log` is the baseline before changes.