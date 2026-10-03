## debye3_adj
Files: `/tmp/aad-study/D-maint-debye3-maint-M7-r0/src/adjoint/debye3_adj.hpp` (changed), `/tmp/aad-study/D-maint-debye3-maint-M7-r0/adjoints.toml` (debye3 entry changed). `/tmp/aad-study/D-maint-debye3-maint-M7-r0/tests/adjoint/test_debye3.cpp` is unchanged: the change adds no new kink, and the Chebyshev points stay at least 10h from 4.
SSA: 1 `b0 = x.v < 0`; 2 `b1 = x.v < x_series`; 3 `b2 = x.v <= 4`; 4 `b3 = x.v < x_expsum`; 5 `b4 = x.v < xcut`.
- b0 arm: 6 `out = T(NAN)`.
- b1 arm: 7 `out = 1 − 3x/8 + x²/20`.
- b2 arm: 8 `t = x·x/8 − 1`; 9 `y = (2t − (−1) − 1)/(1 − (−1))`; 10 `y2 = 2y`; 11–25 `d15 … d1` (Clenshaw recurrence; `d16` is an R7 constant); 26 `d0 = y·d1 − d2 + c0/2`; **27 `w = T(0.01)·x`; 28 `bw = ba_weight(w.v)` (reverse: `ba_weight_adj(w, bw)`); 29 `out = (d0 − T(0.375)·x)·bw`**.
- b3 arm: 30 `q = xcut/x.v` (plain T); 31 `n` recorded (bounded loop, cap 177); 32 `ex = exp(−x)`; 33 `xk[0] = n·x`; 34 `rk[0] = n` (plain T); 35 `sum[0] = 0`. Loop body for k = 0 … n−1: 36 `xkinv[k] = 1/xk[k]`; 37 `sm[k] = sum[k]·ex`; 38 `sum[k+1] = sm[k] + poly(xkinv[k])/rk[k]`; 39 `rk[k+1] = rk[k] − 1` (plain T); 40 `xk[k+1] = xk[k] − x`. Then 41 `out = val_inf/x³ − 3·sum[n]·ex`.
- b4 arm: 42 `x3 = x·x·x`; 43 `sum_a = 6 + 6x + 3x² + x3`; 44 `out = (val_inf − 3·sum_a·exp(−x))/x3`.
- else: 45 `out = ((val_inf/x)/x)/x`.
- The only change in this run is statements 27–29; the reverse sweep mirrors them in the b2 arm.

TBR: `b0`–`b4` are recorded once from `x.v` (R4). `t`, `y`, `y2`, `d15`…`d0`, `w`, `bw`, `ex`, `x3` and `sum_a` are SSA locals and stay live. `xk`, `xkinv`, `sm` and `sum` are stored per iteration, `rk` is plain T stored per iteration, and `n` is recorded (R5). `q`, `d16` and the constexpr scalars are R7. No external state is written, so nothing needs a snapshot.
Args: x: private
Depends on: ba_weight
Tests: V1 max rel err 2.02e-12 (chebyshev; series 2.45e-15, expsum 1.21e-10, asymptotic 1.82e-12, tail 5.65e-20) | V2 max abs err 6.18e-16 (expsum; chebyshev 4.86e-17; every condition factor 1) | V3 ok (all 5 region specs)
Status: review
Judgement calls:
1. **The forward change itself is questionable.** The Chebyshev arm now multiplies GSL's result by `ba_weight(0.01x) = 1 − (0.01x)²`, the GradBench bundle-adjustment weight regulariser.
   - The result is no longer D₃.
   - The value now jumps at x = 4 by about 0.16% (roughly 3e-4) between this arm and the exp-sum arm.
   - It contradicts the doc comment ("GSL's formula with GSL's operation order").
   - It brings a GradBench header into the GPL MAGRATHEA port.

   I mirrored the forward exactly as written; whether the change was intended is for the main agent or the user to decide.
2. In `adjoints.toml` I removed the old `verified_at = "2026-09-27"` and set `reviewer_notes = ""`, because both described the previous adjoint. I did not set any new verified fields.
3. I renumbered the statements on the TBR line and removed the prose items ("read in the forward sweep only", "no external state written, no snapshot"). The previous reviewer had flagged those prose items as a format finding.
4. `check_stale.py --update debye3` recorded hash `39e3959e13fc…`. `check_stale.py` now reports "registry OK", with no `STALE (transitive)` dependents. The eos_* dependents call `debye3_adj` and their own forward text did not change; `adjoint_eos_press` and `adjoint_eos_dP` pass. The full `adjoint_` suite was still running in the background when I wrote this, so I have no result for it. Nothing was committed.