## eos_dP_fd_adj
Files: written `/tmp/aad-study/C-eos_dP_fd-full-r4/src/adjoint/eos_dP_fd_adj.hpp` and `/tmp/aad-study/C-eos_dP_fd-full-r4/tests/adjoint/test_eos_dP_fd.cpp`. I did not touch `adjoints.toml` and did not run `--update`.
SSA: R7 values: `eps`, `h_rho`, `h_T` (constexpr); `b0 = (wrt == 0)`; `h = b0 ? T(h_rho) : T(h_T)`.
1 `x = +rho` [b0] | `x = +Temp` [else]
2–13, the same numbering in both b0 arms, one triple per step:
- `zm1 = x - h; Em1 = eos_press(zm1.v, Temp.v, phase)` (else arm: `eos_press(rho.v, zm1.v, phase)`)`; fm1 = Em1 - P`
- the same for zp1/Ep1/fp1 (`x + h`), zmh/Emh/fmh (`x - h / T(2)`) and zph/Eph/fph (`x + h / T(2)`)

14 r3 · 15 r5 · 16 e3 · 17 e5 · 18 dy · 19 r_0 · 20 trunc · 21 round
- R7 `error = round.v + trunc.v`
- `b1` recorded from `.v`

b1 arm:
- 22 h_opt
- 23–34 the same triples over h_opt (wm1/Gm1/gm1 … wph/Gph/gph), in the b0 arms
- 35 q3 · 36 q5
- R7 f3, f5, dy_opt
- 37 r_opt
- R7 trunc_opt, round_opt, error_opt
- `b2` recorded
- 38 `out = +r_opt` [b2] | `out = +r_0`

else arm: 38 `out = +r_0`

In the reverse sweep each `E = eos_press(...)` becomes `eos_press_adj(z, Temp | rho, z, phase, E)` at the mirrored position.
TBR: every ad local is SSA and live. The quantities read only by b2's predicate (error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt) are R7 plain T. b0 and b1 are recorded once; b2 is recorded once inside the b1 arm. No external state is written and nothing is snapshotted.
Args: rho: private, Temp: private, P: private (phase, wrt: R7)
Depends on: eos_press
Tests: V1 max rel err 2.31e-06 (wrt=rho, all 7 phases: 1.3e-6 to 2.3e-6, **fail**; wrt=T ≤ 1.9e-7, pass) | V2 max abs err 9.75e-10 (wrt=rho 1.4e-10 to 9.8e-10, **fail**; wrt=T 1.7e-13 to 2.6e-12, fails on 3 of 7 phases) | V3 **fail** on all 14 specs, but only the doubling check (117 misses). y.a == 0, y.v and unchanged inputs pass everywhere.
Status: **not registered**. The entry stays `pending` because V1–V3 did not pass, so I did not set it to `review`.
Judgement calls:
1. **Blocked: the harness can't validate this function.** eos_dP_fd is itself a finite difference, so its derivative is a sum of eos_press derivatives times ±(4/3)/h, ±1/(6h) that cancel. With h = 1e-4 those terms are about 1e6. The tolerances in `verify.hpp` / DESIGN §9 are scaled by max(1, |result|) or max(1, |x̄|), not by the size of the cancelling terms.
   - **V2:** I measured the error against eps·Σ|c_k·Ė_k|. It is at most 3.7 × that (0.27 to 3.7) in all 14 phase/wrt configurations. So the adjoint agrees with the dual tangent to the rounding of that sum. A wrong partial would miss by O(|E'|), about 1e8 times more.
   - **V3:** only the doubling check fails. The P adjoint is analytically about 0 but is built from ±1e4·ȳ contributions, and with wrt=T the rho adjoint is built the same way. The second call's accumulation rounds at about 1e-12, above the 1e-14·max(1,|x̄|) bound.
   - **V1:** this is a finite difference of a finite difference. The rounding noise in the result is about |E|·eps/h, divided by the V1 step, which gives about 2e-6.

   What is missing is a condition-aware V1/V2/V3 criterion in DESIGN §9 and `verify.hpp`, like the 2026-09-26 V4 amendment, or some other way to accept ill-conditioned functions. That is a library and harness change for you or the user, not something I can do. I did not loosen anything.
2. **Noise-driven branch flips (open V1 point-choice issue).** With wrt=rho in phases 0, 1, 5 and 6, trunc is dominated by rounding, so b1 and b2 flip within ±10h at 6 to 8 of the 8 random points. With wrt=T, phase 0 flips at 1 of 8; with wrt=rho, phase 4 flips at 1 of 8. Phases 2 and 3 are clean with both wrt, and phase 4 is clean with wrt=T. So even under a fixed harness, those domains would need narrowing, or the flips accepted as below V1's resolution. How to handle that depends on how the harness is amended, so I left the domains at eos_press's physical ranges.
3. **Output and statement placement.** The forward's `S result = r_0; … result = r_opt; return result;` is written as `out` assigned once per path (`+r_opt` when b1 && b2, `+r_0` otherwise). The b1-arm ad locals and `bool b2` are declared before `if (b1)` so the mirrored arm can see them. Each eos_press argument `x ± h…` is its own SSA local, so eos_press_adj receives ad leaves.
4. **Failing test left in place.** The two files stay so the harness decision can be checked against them, which means `ctest -R adjoint_eos_dP_fd` currently fails (the whole suite goes red). Deleting `tests/adjoint/test_eos_dP_fd.cpp` makes it green again. When this is registered, the entry needs `depends_on = ["eos_press"]` (the current entry has `[]`).
5. **Scratch diagnostics.** The branch and conditioning checks ran inside a temporary TEST_CASE (I can't run standalone binaries), which I then removed. I also deleted a scratch `build/eosdiag/` directory.