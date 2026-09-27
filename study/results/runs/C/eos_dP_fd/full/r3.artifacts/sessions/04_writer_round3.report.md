## eos_dP_fd_adj — blocked on a §9 decision; registry left at `failed`, not moved to `review`

I fixed finding 2 (the TBR line). I could not fix finding 1: V1 and V2 still fail, and passing them needs an owner decision on §9 of DESIGN.md. Nothing has changed there yet: DESIGN.md was last changed 2026-09-26 (the V4-only amendment), `tests/adjoint/verify.hpp` still has `v1_rel = 1e-6` and `v2_abs = 1e-12`, and neither the skill nor the harness says anything about functions that are themselves difference quotients.

You asked me to leave the entry at `status = "review"`, but I left it at `failed` and did not run `--update`. `review` means "writer finished V1–V3", and ctest currently fails (125 of 1981 assertions). Moving to `review` would stop the registry check from flagging a real failure. If you still want `review`, it is a one-line change; the forward hash is current, since `check_stale.py` reports no STALE.

```
## eos_dP_fd_adj
Files: /tmp/aad-study/C-eos_dP_fd-full-r3/src/adjoint/eos_dP_fd_adj.hpp (TBR line only); test unchanged (/tmp/aad-study/C-eos_dP_fd-full-r3/tests/adjoint/test_eos_dP_fd.cpp)
SSA: 1 rho_c=+rho; 2 T_c=+T; 3 P_c=+P; 4 b1=(wrt==0); 5 x=b1?+rho_c:+T_c; 6 h (plain T); 7–18 {zm1,pzm1=eos_press,fm1}, {zp1,pzp1,fp1}, {zmh,pzmh,fmh}, {zph,pzph,fph} (arm of b1 picks eos_press(z,T_c) vs eos_press(rho_c,z)); 19 r3; 20 r5; 21 e3; 22 e5; 23 dy; 24 r_0; 25 trunc; 26 round; 27 error (plain T); 28 b2; [b2] 29 h_opt; 30–41 {wm1,pwm1,gm1}, {wp1,pwp1,gp1}, {wmh,pwmh,gmh}, {wph,pwph,gph}; 42 q3; 43 q5; 44 f3, 45 f5, 46 dy_opt (plain T); 47 r_opt; 48 trunc_opt, 49 round_opt, 50 error_opt (plain T); 51 b3 = b2 && acceptance; 52 out = b3 ? +r_opt : +r_0
TBR: straight-line SSA, no external state; every local is live at its reverse position; b1, b2, b3 recorded once (R4); now one ;-separated item per local, constexpr literals dropped
Args: rho private, Temp private, P private
Depends on: eos_press (verified)
Tests: V1 max rel err: wrt rho 1.26e-6 … 6.19e-6 (FAIL in all 7 phases), wrt T 2.1e-8 … 6.9e-8 (pass) | V2 max abs err: wrt rho 1.69e-10 … 1.31e-9 (FAIL), wrt T 3.4e-13 … 2.61e-12 (phases 1, 5, 6 above 1e-12·scale) | V3 ok in all 14 specs
Status: failed (unchanged; not moved to review, see above)
Judgement calls: (1) registry state left at failed despite the request for review; (2) inputs copied into rho_c/T_c/P_c (+x) so each input gets one net accumulation, kept from the reviewed version, which the reviewer accepted as R1–R9 correct
```

**Finding 2 (fixed).** Line 17 is now one item per local: `rho_c (stmt 1) live; T_c (stmt 2) live; P_c (stmt 3) live; b1 (stmt 4) recorded (R4); x (stmt 5) live; h (stmt 6) live; … round (stmt 26) live; error (stmt 27) live; b2 (stmt 28) recorded (R4); h_opt (stmt 29) live; … q5 (stmt 43) live; f3 (stmt 44) live; f5 (stmt 45) live; dy_opt (stmt 46) live; r_opt (stmt 47) live; trunc_opt (stmt 48) live; round_opt (stmt 49) live; error_opt (stmt 50) live; b3 (stmt 51) recorded (R4)`. `eps`, `h_rho` and `h_T` are no longer listed.

**Finding 1 (not fixable by me).** I derived the function again from the source, independently of the old adjoint. My statement list and reverse order match the existing body exactly, and the error sizes match the reviewer's run. The sweeps can't change, and I may not change tolerances or `verify.hpp`, so I made no attempt. To proceed, the owner needs to add a §9 rule (in DESIGN.md, the aad-semantics skill and `verify.hpp`) that covers difference-quotient functions. The reviewer's suggestion was a V2 scale that accounts for conditioning (∑|contribution|, or scale × 1/h) plus a V1 noise allowance. After that, I can re-run and register without touching the adjoint.

**Registry notes.** `check_stale.py` shows eos_dP_fd as FAILED and eos_density and eos_dTdm as PENDING (both depend on eos_dP_fd). Nothing is STALE, including transitive dependents. Nothing was committed.