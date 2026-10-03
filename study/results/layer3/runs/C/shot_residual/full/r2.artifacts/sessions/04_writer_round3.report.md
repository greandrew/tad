## shot_residual_adj — blocked: tests fail at the new test point, entry left at `failed`

The re-derivation is not finished. I fixed finding 2 and added the reviewer's test point, and that point fails V2 and V3: the gradients for Pc, Tc, M and fc come out NaN. The reviewer attributes this to `integrate_layer_adj`, which ends its integration at the surface-pressure stop (`P_stop`) at this point. The fix has to go in that callee, which is outside this run. So I did not register the entry at `review` or run `--update`; it stays `failed`.

```
## shot_residual_adj
Files: /tmp/aad-study/C-shot_residual-full-r2/src/adjoint/shot_residual_adj.hpp (changed: phase table only);
       /tmp/aad-study/C-shot_residual-full-r2/tests/adjoint/test_shot_residual.cpp (changed: golden bx point in case 1 V2/V3, comments)
SSA: 1 Mc=fc*M; 2 Mm=(1-fc)*M; 3 Mtot=(Mc+Mm)*ME; 4 Mfit0=0.2*Mtot; [bf] 5 Mfit1=Mfit0+2e-4*Mtot | +Mfit0;
     ph_c, b1, phase table (plain double, R7); 6 cm1a=T(-1); 7 rho_c=eos_density(Pc,Tc,cm1a,ph_c); b2, bg;
     8 M1=min(1e14,0.9*Mc*ME); 9 r1=cbrt(3*M1/(4pi*rho_c)); 10 P1=Pc-2piG(rho_c*r1)^2/3; 11 rho_g0=+rho_c;
     [bg] 12 rho_g1=mmol/V0+P1/1e13 | +rho_g0; 13 Pc_GPa=Pc/1e10; 14 Pc_P=Pc_GPa*1e10; 15 rho_s=eos_density(Pc_P,Tc,rho_g1);
     16 Vc=mmol/rho_s; 17 gam; 18 dTdV=-gam*Tc/Vc; 19 dPs=eos_dP(rho_s,Tc); 20 dTdP; 21 T1; rho1_v plain (b3 only);
     22 yi[j]; b4: 23 cm1b; 24 rs_i0; 25 h_i0; 26 me_i0; 27 oi0=integrate_layer(...); 28 mi1,Ri1,Pi1,Ti1;
     b5/bm/bk; 29 ym[j]; b6: 30 cm1c; 31 rs_i1; 32 h_i1; 33 me_i1; 34 oi1=integrate_layer(...); 35 mi2..Ti2 (b6) | 36 copies (bk);
     b7/bx: 37 Mlast_i; 38 rlast_i; 39-41 Ri3,Pi3,Ti3 extrapolated | 42-44 copies; b8, b9: 45 yo[j]; 46 mo0; 47 h_o0;
     b10: 48 rs_o0; 49 me_o0; 50 oo0=integrate_layer(...); 51 mo1..To1; b11/bc/bl: 52 yc[j]; b12: 53 cm1d; 54 rs_o1; 55 h_o1;
     56 me_o1; 57 oo1=integrate_layer(...); 58 mo2..To2 (b12) | 59 copies (bl); b13/by: 60 Mlast_o; 61-63 Ro3,Po3,To3 | 64-66 copies;
     F[0..2] (b13) | NaN
TBR: all locals live under R1/R2; callee outputs recomputed identically by their _adj; ctl values plain T (R7); no external
     state updated in place, no snapshots; no loops in this body. TBR/ARGS block unchanged, still exactly two lines.
Args: Rp private, Pc private, Tc private, M private, fc private, F private
Depends on: integrate_layer, eos_density, eos_dP
Tests: V1 max rel err 3.76e-7 (fc 0.2), 7.20e-7 (liquid centre) [Earth-case V1 line not captured] |
       V2 max abs err 3.28e-12 (Earth, condition factor 611.2), 2.49e-14 (fc 0.2), 3.55e-15 (liquid); FAIL at Earth point 13
       (golden bx point): <ybar,ydot>=64.724, <xbar,xdot>=nan |
       V3 fail (Earth: slots 1-4 = Pc,Tc,M,fc xbar NaN), ok (fc 0.2), ok (liquid centre)
Status: failed (unchanged; not moved to review, see below)
Judgement calls: stopped before registering because V2/V3 fail on a callee defect; kept the failing golden point in the test
```

**What changed**
- **Finding 2 (fixed):** the five phase-table locals (`mmol`, `V0`, `gamma0`, `beta`, `gammainf`) are declared without initialisers, and the switch now has `default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;`. Each is now assigned once on every path. It builds cleanly under `-Werror`, and on the arms that were tested before, V1/V2/V3 are unchanged from the last round.
- **Finding 1 (point added, still failing):** the golden point (Rp 627777825.43873799, Pc 868746155267.51465, Tc 610.03110387664265, M 1, fc 0.325, ode_tol 1e-10) is in case 1's V2/V3 list only, not in V1. `adjoint_shot_residual` now fails, as shown above. Rp's gradient stays finite because it comes only from the outside-in branch.
- **Not independently traced:** I did not isolate the NaN inside `integrate_layer_adj` myself. The sandbox refused to let me write a scratch probe in `/tmp/sr_probe`. That it comes from the callee's `P_stop` exit rests on the reviewer and the test's earlier record.

**Decision for you**
1. **Keep the failing point (what I did):** the test fails for now. That matches the `failed` status, which already fails `check_stale.py`; its only output is the FAILED line for this entry and nothing is stale.
2. **Drop the point and set `review`:** the test would pass, but the reviewer would reject again for the same reason.

**What unblocks this, in order (main agent's steps)**
1. Mark `integrate_layer` as `failed` in `adjoints.toml` with this finding. It is currently `verified`, and its own review notes say the `P_stop` exit was never tested.
2. Run `/derive-adjoint src/forward/tierC/integrate_layer.hpp::integrate_layer`, with a test point that ends at the `P_stop` exit. The inside-out core arguments at the golden point above are a good candidate.
3. Re-run `ctest --test-dir build -R adjoint_shot_residual -V`. The `shot_residual_adj` body mirrors the `bx` arm correctly (the reviewer agreed last round), so it should need no further change. Then register it at `review` with `python3 tools/check_stale.py --update shot_residual`.