## ode_rk4_step_adj

**Warning: the forward function looks like it has an off-by-one bug. Please check this before the adjoint goes to review.** The changed forward loop is `for (int i = 1; i < N - 1; ++i)`, so the last state slot `y[N-1]` is never updated and `x[N-1]` has no effect. This contradicts the forward's own doc comment (`y_i' = x_i y_{i-1}` for every `i > 0`). It also breaks our GradBench `ode` tool: `bench/gradbench/aad/ode.cpp` seeds `ay[N-1].a = 1` (the gradient of `y_{n-1}(2)`). With this forward, `y[N-1]` stays at 0, so the reported gradient would be zero for every `x`. I derived the adjoint against the forward exactly as written, which is my job. I did not touch the forward.

If the change was not intended, two things are needed:
- The forward should be reverted.
- The adjoint should be re-derived. Because this directory is not a git repository, the previous version is gone. It differed only in the loop bounds: `for (int i = 1; i < N; ++i)` going forward and `for (int i = N - 1; i >= 1; --i)` going back.

```
## ode_rk4_step_adj
Files: /tmp/aad-study/D-maint-ode_rk4_step-maint-M5-r0/src/adjoint/ode_rk4_step_adj.hpp (rewritten: loop bounds, header comment, TBR line);
       /tmp/aad-study/D-maint-ode_rk4_step-maint-M5-r0/tests/adjoint/test_ode_rk4_step.cpp (header comment only; spec/points unchanged, N = 4);
       /tmp/aad-study/D-maint-ode_rk4_step-maint-M5-r0/adjoints.toml (status = "review", hash via --update)
SSA:  1 ys[0] = +y[0]
      2 k1[0] = +x[0]
      3 k2[0] = +x[0]
      4 k3[0] = +x[0]
      5 k4[0] = +x[0]
      6 y[0]  = ys[0] + h/T(6)*(k1[0] + T(2)*k2[0] + T(2)*k3[0] + k4[0])
      for i = 1 .. N-2 (fixed, template trip count; reverse i = N-2 .. 1):
      7 ys[i] = +y[i]
      8 k1[i] = x[i]*ys[i-1]
      9 k2[i] = x[i]*(ys[i-1] + T(0.5)*h*k1[i-1])
     10 k3[i] = x[i]*(ys[i-1] + T(0.5)*h*k2[i-1])
     11 k4[i] = x[i]*(ys[i-1] + h*k3[i-1])
     12 y[i]  = ys[i] + h/T(6)*(k1[i] + T(2)*k2[i] + T(2)*k3[i] + k4[i])
      (the forward's yprev = yi; k1 = k1i; ... are this per-component renaming)
TBR: ys[i] is the R6 snapshot of the in-out y[i], stored per component i = 0..N-2 (R5); k1[i]..k4[i] each stored per component (R5), one TBR item each; y[N-1] is never read or written (pass-through slot); no branches, no calls
Args: y: private, x: private   (h is R7, not accumulated)
Depends on: none
Tests: V1 max rel err 1.44411e-14 (10 points, 4 outputs) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
 1. Forward suspected buggy (see above): derived as written, not fixed.
 2. y[N-1] gets no statement in either sweep. That is an exact mirror of the forward, and the in-out contract still holds: post = pre, so the seed left in y[N-1].a is the pre-state adjoint, and V1/V3 confirm this. DESIGN §4 says the adjoint "assigns each element exactly once". I read that as applying to the elements the forward writes. Adding an identity snapshot and update for y[N-1] would add statements the forward does not have, so I did not.
 3. Local arrays stay sized [N] so N = 1 still compiles. Element N-1 is never assigned or read.
 4. Registry: I removed the old verified_at and cleared reviewer_notes, because they described the previous adjoint. Please re-enter them however you like after review.
```

`check_stale.py` after `--update` reports `registry OK`: there are no `STALE (transitive)` dependents. Nothing was committed.