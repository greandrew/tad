## integrate_layer_adj

I stopped before registering: the fix needs a library change (or a forward change), which is outside my remit. Three of the reviewer's gaps are now covered and pass. The fourth, the outer badfunc retry, turns out to be a real bug and not just a missing test point: on that path the adjoint puts NaN into every input adjoint. The registry entry is still `failed`. I did not run `--update`, set `review`, or commit.

**The bug.** Case J starts in the mantle near the surface with a large h0, so evolve_step's RK stages reach P < 0, it returns badfunc, and the outer loop retries with h/2. At all 9 points the forward tangent ⟨ȳ,ẏ⟩ is finite, but every input adjoint is NaN.
- **Where it starts:** `hydro_rhs_adj` at P < 0 with all seeds zero gives NaN in `x.a`, `y[0].a` and `y[2].a`. Its reverse statements for `dydx[0] = 1/(4π r² ρ)` and `dydx[2] = eos_dTdm(…, ρ, …)` take partials at ρ = NaN, and `adj()` multiplies them by the zero seed (0·NaN = NaN).
- **How it spreads:** `rkf45_step_adj` and then `evolve_step_adj` carry it into their inputs. On its own badfunc path, `evolve_step_adj` returns NaN input adjoints even with every seed zero, while `f<dual>` of the same call is finite.
- **Why I can't fix it here:** `integrate_layer_adj`'s retry arm is clean, and its body is unchanged and still an exact mirror. The fault is in verified dependencies whose tests list this path as not covered.

**Decision for you — one of:**
1. **Library change:** `adj()`/`propagate` skip a zero seed ("strong zero"). This is a DESIGN.md §3/§6 change under `include/aad/`, plus the matching update to `aad-semantics`. I expect it fixes J, but I could not check that without editing `include/aad/`.
2. **Forward change:** change `hydro_rhs`, `rkf45_step` or `evolve_step` so a failed attempt's non-finite values never enter differentiated statements. Their adjoints and every dependent would then need re-deriving.

Either way, `evolve_step`, `rkf45_step` and `hydro_rhs` have the same defect on their own non-finite paths.

```
## integrate_layer_adj
Files: tests/adjoint/test_integrate_layer.cpp (changed); src/adjoint/integrate_layer_adj.hpp unchanged; adjoints.toml unchanged
SSA: unchanged from the adjoint's forward sweep: 1 locals seeded from inputs at state [0]; per layer iteration i:
  2 evolve_step -> GXd/Yd/Dd/Md[i][0], acc/rt recorded; 3 retry arm: hE = T(H.v/2), state copies [i]->[i+1];
  4 np, pf, Rd[i][0] = eos_density; 5 grid entry copies, pc, DM, bd, Hd[i][0]; 6 halving loop j (ha, rs restore/grid,
  lo, hydro_rhs RR/K1, fr, fk, rkf45_step, fy, rj, ac, Md/Yd, npd, fe, Rd); 7 df; 8 cq, cut constants, MB0, HC, G0,
  RB/KB, GB, full step YE/DE, G1, br; 9 chord SS[0], SH[0], YB/DB[0], GS[0]; Newton loop SL, SS (min/max clamp), SH,
  YB/DB, GS, nbn recorded; 10 mF/yF/dF/rF (cut, or copies); 11 grid point writes [i+1]; 12 out from [n] or NaN
TBR: unchanged: all loop state in std::deque per iteration/step (R5 host-only), n, nd[i], nbn[i] recorded; bools
  recorded once per iteration/step (R4); dependency outputs recomputed identically by their _adj; no external state
Args: m0 private, y0 private, h0 private, rho0 private, m_end private, Mtot private, out private
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density
Tests: V1 max rel err 7.9e-7 (A B C D E H I; ≤ 6.6e-7 on new H, 1.5e-9 on new I) | V2 max abs err 1.6e-13 on 10 of 11 cases; case J: NaN at all 9 points | V3 ok on 10 cases, fail on J
Status: failed (unchanged; not moved to review, see the decision above)
Judgement calls: new cases H/I run at ode_tol 2e-3 so one crossing step spans ~2 GPa; per-case P_stop field added; fixed-step !fk/!fy arms listed as not covered with the reason; J kept in the test although it fails
```

**Coverage per reviewer finding** (all V1 points ≥ 10h from their kinks; scratch runs confirmed every random point takes its intended branch):
1. **Crossing with no halving:** new B point (tol 1e-10, `m_end − m0` = 5e17 < hmax, T 1e-7 K below the line), V2/V3 only. New case H (hcp to liquid at 86 GPa, tol 2e-3) takes this arm at every random point, and V1 runs there.
2. **No-bracket arm:** new case I (outside-in core, crossing the corner of the two melting lines at 106.67 GPa) takes it at all 8 random points and one extra hand point, g0 ≥ 10h from the window edges, and V1 runs.
3. **Newton clamp kinks:** two V2/V3 points in H near the tangency of the hcp adiabat with the melting line (~73 GPa). One sends the update to −0.14 (the `max` kink). The other sends it to 1.03–1.31 (the `min` kink) in all 8 iterations, which also exercises the `nbn = nb_max` exit.
4. **Outer retry:** case J, which is the failing case above (12–27 retries per point). The fixed-step `!fk`/`!fy` arms and a non-finite `g1` are listed under "not covered" with the reason: no point could be constructed, since every fixed step stays inside a span the same phase just stepped through with finite right-hand sides.
5. **Pressure stop:** J ends on it inside-out; new case K (as D, `P_stop` = 42 GPa) ends on it outside-in. Both are V2/V3 only.

The harness prints "V2 max abs err 0" for J because `std::max` drops NaN; the failing CHECKs show `nan`.

`check_stale.py` lists only `FAILED: integrate_layer` and `PENDING: shot_residual`; nothing is stale. The temporary exploration test and `build/scratch` are deleted and CMake reconfigured.

Files: `/tmp/aad-study/C-integrate_layer-full-r4/tests/adjoint/test_integrate_layer.cpp` (changed), `/tmp/aad-study/C-integrate_layer-full-r4/src/adjoint/integrate_layer_adj.hpp` (unchanged); the fault is in `/tmp/aad-study/C-integrate_layer-full-r4/src/adjoint/hydro_rhs_adj.hpp`, which `rkf45_step_adj.hpp` and `evolve_step_adj.hpp` call.