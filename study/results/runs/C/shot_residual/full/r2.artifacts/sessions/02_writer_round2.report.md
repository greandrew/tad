I fixed findings 2 and 3 and all tests pass, but finding 1 is still open. The bx extrapolation arm has no test point, because `integrate_layer_adj` still returns NaN adjoints at its P_stop exit. That needs the callee fixed first, which is outside this run. So I've set the entry to `review` as asked, but a re-review will probably flag the missing bx point again.

## shot_residual_adj
Files:
- `/tmp/aad-study/C-shot_residual-full-r2/src/adjoint/shot_residual_adj.hpp` (changed)
- `/tmp/aad-study/C-shot_residual-full-r2/tests/adjoint/test_shot_residual.cpp` (comment only; the point list is unchanged)
- `/tmp/aad-study/C-shot_residual-full-r2/adjoints.toml` (status `failed` → `review`; hash re-recorded with `--update`, forward unchanged)

SSA: 1 Mc; 2 Mm; 3 Mtot; 4 Mfit0; 5 Mfit1 [bf / copy]; 6 cm1a; 7 rho_c = eos_density [b1]; 8 M1; 9 r1; 10 P1; 11 rho_g0 = +rho_c; 12 rho_g1 [bg / copy]; 13 Pc_GPa; 14 Pc_P; 15 rho_s = eos_density; 16 Vc; 17 gam; 18 dTdV; 19 dPs = eos_dP; 20 dTdP; 21 T1 [8–21 under b2]; (rho1_v plain T, not an SSA statement); 22 yi[0..2] [b3]; 23 cm1b; 24 rs_i0; 25 h_i0; 26 me_i0; 27 oi0 = integrate_layer; 28 mi1/Ri1/Pi1/Ti1 [b4]; 29 ym[0..2] [bm]; 30 cm1c; 31 rs_i1; 32 h_i1; 33 me_i1; 34 oi1 = integrate_layer; 35 mi2..Ti2 from oi1 [b6]; 36 mi2..Ti2 copies [bk]; 37 Mlast_i; 38 rlast_i; 39–41 Ri3/Pi3/Ti3 extrapolated [bx]; 42–44 copies [!bx]; 45 yo; 46 mo0; 47 h_o0 [b9]; 48 rs_o0; 49 me_o0; 50 oo0 = integrate_layer; 51 mo1..To1 [b10]; 52 yc [bc]; 53 cm1d; 54 rs_o1; 55 h_o1; 56 me_o1; 57 oo1 = integrate_layer; 58 mo2..To2 [b12]; 59 copies [bl]; 60 Mlast_o; 61–63 Ro3/Po3/To3 [by]; 64–66 copies [!by]; then F[0..2] [b13], or NaN.

TBR: The only change from the rejected version is that the rho1 item became "rho1_v plain-T R7, predicate only", so statements 23–67 became 22–66. Everything else is as before:
- Every ad<T> local is live (SSA).
- The outputs of `eos_density`, `eos_dP` and `integrate_layer` are recomputed identically by their `_adj`.
- The ctl-derived Mprev/Tprev/Mnext/Pnext/Tnext, rho_surf, rs_o0_v and rho1_v are plain T (R7).
- All branch bools are recorded once, now including `bg`.
- There are no loops in the body.

Args: Rp private, Pc private, Tc private, M private, fc private, F private

Depends on: integrate_layer, eos_density, eos_dP

Tests:
- V1 max rel err 7.74e-07 (Earth fc 0.325), 3.76e-07 (fc 0.2 shifted), 7.20e-07 (liquid centre)
- V2 max abs err 3.28e-12 (condition factor 611), 2.49e-14, 3.55e-15
- V3 ok on all 3 cases
- `check_stale.py`: registry OK, no STALE (transitive) dependents

Status: review

Findings:
- **Finding 2, fixed:** `rho1` is now plain T: `rho1_v = eos_density(P1.v, T1.v, rho_s.v, ph_c);` in the b2 block, used only by b3. The reverse `eos_density_adj(P1, T1, rho_s, ph_c, rho1)` is deleted.
- **Finding 3, fixed:** `bg` is recorded once: `const bool bg = b2 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));`.
- **Finding 1, blocked on the callee:** I added the golden bx point (row 71: Rp 627777825.43873799, Pc 868746155267.51465, Tc 610.03110387664265, M 1, fc 0.325, ode_tol 1e-10) to the V2/V3 list and ran it.
  - V2 point 13: ⟨ȳ,ẏ⟩ = 64.724 (finite) but ⟨x̄,ẋ⟩ = NaN.
  - V3: x̄ is NaN for Pc, Tc, M and fc; Rp is finite. That matches NaN coming from the inside-out `integrate_layer_adj` calls.
  - `integrate_layer` is still `status = "verified"` (verified_at 2026-09-27) and has not been re-derived, so the reviewer's fix order (set it to `failed`, re-derive its P_stop exit, add P_stop points to `test_integrate_layer`) hasn't happened. That needs you and a separate leaves-first run.
  - I removed the point again so the test passes, and the test's "Not covered" note now records this run's result and the exact point to add once the callee is fixed.
  - I tried an instrumented probe in /tmp to show which callee adjoint output turns NaN; the permission system denied it and I did not retry. So the callee attribution rests on the pattern above, the earlier standalone reproduction and the reviewer's reading, not on a fresh isolated run.

Judgement calls:
1. `bg` reads `rho_c.v`, as the reviewer suggested, instead of the forward's `rho_g`. The values are identical because `rho_g0 = +rho_c`, and it lets `bg` be recorded before the b2 block.
2. `rho1_v` is declared at the top as `T rho1_v = T(0)` and assigned once in the b2 block, following the existing `rho_surf` pattern. It has to outlive the block because b3 reads it.
3. I set `status = "review"` as instructed even though finding 1 is still open (reasons above).
4. I left the old REJECT text in `reviewer_notes`, since that field is yours to set.

Nothing was committed.