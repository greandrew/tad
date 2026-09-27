## eos_dP_fd_adj
**Blocked: V1, V2 and V3 fail, so I did not register the entry and it stays `pending`.** I did not run `--update`, and I did not loosen or touch any tolerance. My diagnosis is that the failures come from how badly conditioned the function is, not from an error in the mirror. The DESIGN §9 bounds can't be met for this function as written. That needs a decision on the verification protocol, which is not the writer's to make. Evidence is under Tests below.

Files: written `/tmp/aad-study/C-eos_dP_fd-full-r1/src/adjoint/eos_dP_fd_adj.hpp` and `/tmp/aad-study/C-eos_dP_fd-full-r1/tests/adjoint/test_eos_dP_fd.cpp`. `adjoints.toml` is unchanged.
SSA: 1 `b1 = (wrt == 0)` · 2 `x = +rho | +Temp` (b1) · 3 `h = b1 ? T(h_rho) : T(h_T)` (plain T) · 4–15, per b1 arm: `zm1 = x - h; pm1 = eos_press(zm1.v, Temp.v, phase) | eos_press(rho.v, zm1.v, phase); fm1 = pm1 - P`, then the same for zp1/pp1/fp1, zmh/pmh/fmh (`x - h / T(2)`) and zph/pph/fph · 16 r3 · 17 r5 · 18 e3 · 19 e5 · 20 dy · 21 r_0 · 22 trunc · 23 round · 24 error (plain T) · 25 `b2 = (round.v < trunc.v && (round.v > T(0) && trunc.v > T(0)))` · b2 arm: 26 h_opt · 27–38 the second-pass `z·_opt / p·_opt / g·` per b1 arm · 39 q3 · 40 q5 · 41–43 f3, f5, dy_opt (plain T) · 44 r_opt · 45–47 trunc_opt, round_opt, error_opt (plain T) · 48 b3 · 49 `out = +r_opt | +r_0` (b3); else arm 49′ `out = +r_0`. In the reverse sweep each `eos_press` call becomes `eos_press_adj` at the mirrored position.
TBR: every `ad<T>` local is single-assignment and live at its reverse position. b1, b2 and b3 are each recorded once. `h` is a plain-T R7 constant. error, f3, f5, dy_opt, trunc_opt, round_opt and error_opt only feed the predicates, so they are plain T in the forward sweep only. No external state is written, so there is no snapshot.
Args: rho: private, Temp: private, P: private (phase and wrt are R7 ints and receive no accumulation).
Depends on: eos_press
Tests: all 14 specs (7 phases × 2 values of wrt), 8 random points each; the adjoint builds cleanly under `-Werror`.
- **V1 max rel err:** 1.35e-6 to 6.19e-6 for wrt=rho (fails); 2.1e-8 to 4.8e-8 for wrt=T (passes).
- **V2 max abs err:** 1.3e-10 to 1.3e-9 for wrt=rho (fails, about 1e-11 relative on ⟨ȳ,ẏ⟩ of about 1 to 10); 1.7e-13 to 2.6e-12 for wrt=T (partial fails where the scale is 1).
- **V3:** fail in all 14 specs, only on the P adjoint.
- Summary: 188 of 1456 assertions failed.
Status: pending (not registered as `review`, because V1–V3 did not pass)
Judgement calls:
- **Why the tests fail.** The forward is itself a finite-difference quotient with step h = 1e-4 or 1e-2, and h_opt is about 1e-5. Any derivative of it multiplies rounding error by 1/h.
  - **V2:** it fails even at b2=false points, where the adjoint is just the mirror of `r_0 = r5/h`. There, tangent and adjoint both form (4/3)·(∂P/∂ρ(x+h/2) − ∂P/∂ρ(x−h/2))/h. That means terms of about ±7e5 that cancel to about 50, each carrying about 1e-10 of rounding in a different summation order.
  - **V3:** P̄ is exactly 0 in exact arithmetic on the r_0 path, but it is the sum of eight ±(4/3)·ȳ/h ≈ ±1e4 contributions. The leftover is about 2e-12, while the doubling tolerance is 1e-14 absolute. The rho and T adjoints double correctly.
  - **V1:** the forward's output carries rounding noise of about ε·|P|/h, up to about 1e-8 on the h_opt path. The b2 and b3 predicates are decided on rounding noise (round/trunc runs from 0.35 to inf over the random points), so no point can be placed ≥10h from a branch flip. On the P component, the fd value of about 1e-6 is noise and the adjoint is about 1e-12.
  - An O(1) V2 mismatch would point to a real mirror error. None appears on any arm.
- **What is needed (not mine to change):** a DESIGN §9 / `verify.hpp` rule for functions that are themselves finite differences. One option is a condition-aware V2/V3 bound like V4's factor c; another is scaling the V3 doubling check by the size of the individual contributions.
- **b3 declaration.** b3 needs values computed inside the b2 arm, so it is declared `bool b3 = false;` before the arm and assigned once inside it. This is modelled on the bounded-loop `int n = NMAX; … n = i + 1;` pattern. It is only read under b2.
- **Predicate-only quantities.** The eight quantities that only feed b2/b3, plus `h`, are plain T per R7, following debye3_adj's `q`. All `wrt == 0` tests in both passes reuse the one recorded b1.
- **Coverage gap.** For wrt=T, the random points reach b2=true only once (phase 4), and there b3 is false. So the wrt=T second-pass arm is never run with a nonzero adjoint. It needs a hand-chosen V2/V3 point once the tolerance question is settled.
- **Registry check.** `check_stale.py` reports `registry OK`, with eos_dP_fd still PENDING and no `STALE (transitive)` dependents.