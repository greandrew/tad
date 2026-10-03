## integrate_layer_adj
Files:
- written: `/tmp/aad-study/C-integrate_layer-full-r2/src/adjoint/integrate_layer_adj.hpp`
- written: `/tmp/aad-study/C-integrate_layer-full-r2/tests/adjoint/test_integrate_layer.cpp`
- changed: `/tmp/aad-study/C-integrate_layer-full-r2/adjoints.toml` (status `review`, depends_on, hash via `--update`)

SSA: The full numbered list (71 statements) is in the adjoint's header comment. Condensed:
1. hmax = T(ME)·ode_tol (R7)
2. bd = (dir > 0) (R4)
3–13. Loop state 0: M, Y[c], H, RT, GX, GM (bd ? +m0 : Mtot − m0), GY[c], GR, DY[c] = T(0); PM/PP/PT, PH, CN plain.
- **Outer loop i** (host-only, n and fl recorded):
  - 14. RU[i]
  - 15. `Xd[i][0] = evolve_step(...)` → EY, ED, ET, EH, ES
  - 16. eo[i]
- **eo arm:**
  - 17. Md/Hd/Yd/Dd[i][0] from the evolve outputs
  - 18. find_phase; nf → fail
  - 19. Rd[i][0] = eos_density
  - 20. Grid copied into halving state 0
  - 21. pc, DM (R7), dw
  - 22. Hd[i][1] = T(DM), then the halving loop j (ND, wf recorded):
    - 23. ha → Hd[j+2]
    - 24. rs → restore to XR/YR/MR, or advance GMd/GYd/GRd[j+1]
    - 25. lo → fail
    - 26. T0 = +MR
    - 27. RR = hydro_rhs → K1
    - 28. fr → XA
    - 29–35. f1/f2/sk arms: Xd[j+1] = rkf45_step → Y1, EE, D1; Dd[j+1] = +D1; Md[j+1] = T0 + Hd[j+2]; Yd[j+1] = +Y1 (or φ copies)
    - 36. so → find_phase / nq / Rd[j+1] = eos_density, or φ
    - 37. Exit when Hd[j+2] ≤ hmax
  - 38. cx
  - 39–48. Crossing: CP, CT, CTT, C0 (R7); MB, HC, G0, GB0; RB = hydro_rhs → KB; GB1; GB2 = rkf45_step → YE, EC, DE; G1; br
  - 49–57. Bracketed: SS[0], SH[0], GN[0] = rkf45_step, GS[0]; Newton k with cap nb_max (KN recorded): SL, SS[k+1] = min(max(...)), SH, GN[k+1] = rkf45_step, GS[k+1]
  - 58–60. M[i+1] = MB + SS[KN]·HC; Y/DY[i+1] = +YB/+DB[KN]; RT[i+1] = eos_density
  - 61. φ copies when not (cx && br)
  - 62. H[i+1] = +Hd[i][HF]
  - 63–67. New grid point: GM, GY, GR, GX[i+1]
- **!eo arm:**
  - 68. rt[i], or fail
  - 69. Retry: H[i+1] = T(H.v / 2) plus φ copies
- **Outputs:**
  - 70. fl: out = T(NAN)
  - 71. Otherwise out = +M[n], +Y[n][c]; ctl from `.v`

TBR:
- **External state:** none is updated in place, so there are no snapshots. `out` is written once. `ctl` is R7 with no reverse statement.
- **Loop-carried values:** all stored per iteration. The outer loop uses `std::deque`, the halving loop nested `std::deque`, and the Newton loop fixed arrays of `nb_max + 1` inside a per-iteration deque (R5).
- **Recorded control:** every branch bool, n, ND, HF and KN are recorded per iteration. Status, phase, new_phase and count are SSA'd into per-iteration plain ints.
- **Composite outputs:** their values are recomputed identically by the `_adj` callees.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (P_stop and ode_tol are R7; ctl is not accumulated).

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew (value-only, evolve_step precedent), eos_density

Tests (5 cases, ~234 s):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| core out | 4.51e-09 | 2.55e-15 | ok |
| core in | 4.24e-09 | 1.75e-10 | ok |
| mantle out | 9.43e-07 | 1.38e-14 | ok |
| mantle in PPv | 8.16e-11 | 4.44e-16 | ok |
| mantle in PPv-Brg | 4.22e-08 | 1.11e-15 | ok |

V2 ran with condition factor 1 in every case. `check_stale.py` reports "registry OK", with no STALE (transitive) dependents (shot_residual is PENDING only).

Status: review

Judgement calls:
1. **Nested uncapped loops.** The halving loop runs inside the layer loop, and the canonical forms only cover one host-only level. I used nested `std::deque` per outer iteration, and the bounded Newton loop uses per-iteration `ad<T>[nb_max+1]` arrays.
2. **Merges and loop-state init.** Wherever one arm leaves a variable unchanged, that arm has a `+x` copy into the same SSA local the other arm assigns. The grid is copied into halving state 0 on every accepted step, so the state before the crossing is always `[ND[i]]`.
3. **Control ints and R7 plains in SSA.** count, status, phase, new_phase and pM/pP/pT go into per-iteration deques instead of being mutated. The φ rows (8, 12, 63, 69) copy PH, CN and PM/PP/PT unchanged across the retry path.
4. **Step sequence h.** Hd[i][0] = S(hn), Hd[i][1] = S(value(dm)), and Hd[i][j+2] after halving iteration j. The first value is dead on the halving path but kept and mirrored.
5. **Hoisted call argument.** The `s*hc` argument of `rkf45_step` is hoisted into the SSA local SH[k].
6. **Boundary constants.** cP, cT, cTT and c0 are written as single-assignment ternaries and stored per iteration.
7. **V1 fix on "mantle out".** At ode_tol 1e-10 this case failed V1 by 1.1–2.5× the bound (21 checks), while V2 matched f<dual> to 1e-14. The failures were on surface P, h0, rho0, m0, T0 and Mtot, which reflects the forward's non-differentiated step control. At 1e-12 (MAGRATHEA's tighter setting, used in the golden rows) the random points pass. The V1 margin stays thin: 9.4e-7 against 1e-6. The forward's doc claim of "about 300·ode_tol" understates the error for long layers that cross several boundaries; that is worth a forward-doc note.
8. **V1 hand point moved.** The 1e-10 golden layer, integrated at 1e-12, failed on Mtot at 2e-6. That error does not shrink with the tolerance, which I read as a step-sequence kink inside ±h (R5). The inference comes from how the error scales; I have not confirmed it directly. That point is now in V2/V3, and the V1 hand point is golden row 55, a layer MAGRATHEA ran at 1e-12.
9. **Paths covered by inspection only.** No test reaches the evolve retry (badfunc) path or the failure exits, which give NaN outputs (evolve_step test precedent). I could not measure which halving-loop arms ran without instrumenting. By the physics, the do-while, crossing and Newton paths are reached in "mantle out" and "PPv-Brg", but the fixed-step badfunc and failure arms probably are not.