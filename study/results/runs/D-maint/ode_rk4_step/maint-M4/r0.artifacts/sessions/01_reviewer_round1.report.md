## Review: ode_rk4_step_adj — APPROVE

I approve: the adjoint follows every rule and passes V1, V2 and V3 as I ran them. Device tests (V4) were not run because there is no CUDA build tree and no device test for this function.

**Independent SSA/TBR agree:** yes. No differences from my own analysis, which I wrote before opening the adjoint.
- **SSA:** the pre-step snapshot is `ys[0]`, and `yp[0] = +ys[0]`. `k1[0]` to `k4[0]` are copies of `x[0]`. In the loop, `ys[i]` snapshots `y[i]`, then `k1[i]`…`k4[i]` use `yp[i-1]` and the previous step's `k`. Then `y[i]` is written once, `b[i]` is recorded and `yp[i]` is set.
- **TBR:** the loop-carried `yprev` and `k1`…`k4` need per-iteration arrays. Each in-out `y[i]` needs a snapshot before it is written. `x` is never written, so `x[i].v` is still live in the reverse sweep. `b[N-1]` and `yp[N-1]` are computed but never used; that is harmless and mirrored consistently.
- **Arguments:** `y` is an in-out array (private), `x` an input (private), `h` a constant (R7). The registry's `shared` list is `[]`, which matches.
- **Math functions:** none, only `+`, `*` and `>`. The one discontinuity is the predicate `x[i] > x[i-1]`.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 ok R7 ok R8 ok R9 ok
- **R1/R2:** every array element is assigned once, `x` is never assigned, each `y[j]` is written exactly once, and no left-hand side appears on its own right-hand side.
- **R3:** the reverse sweep runs in the exact mirrored order with identical expression text: the loop goes `N-1 … 1` (yp, y, k4, k3, k2, k1, ys), then the prologue in reverse.
- **R4:** `b[i]` is computed from `.v` and reused in the reverse sweep, never re-evaluated.
- **R5:** the loop has a fixed trip count `N`, with per-iteration storage.
- **R6:** `y[i]` appears on a right-hand side only inside its `+y[i]` snapshot.
- **R7:** constants are written `T(6)`, `T(2)`, `T(0.5)`.
- **R8:** the grep only hit expressions such as `x[i] * …` and `ys[0] + …`, not bare copies.
- **R9:** none of the forbidden tokens appear, and no argument is wrapped in `aad::shared`.
- **Structure and format:** the body has exactly the TBR block and the two sweep markers. The signature follows §4: `ad<T> (&y)[N], ad<T> (&x)[N], T h`. The block has exactly two lines. The TBR line names only locals and the `y[i]` external state, never an input. The ARGS line (`y private; x private`) lists the arguments in signature order and leaves out `h`, which is correct.

**Tests (as run by me, `ctest -R adjoint_ode_rk4_step -V`):**
- V1 max rel err 7.86e-15 (13 points, 4 outputs)
- V2 max abs err 4.44e-16 (condition factor 1)
- V3 ok; 671/671 assertions pass
- `check_stale.py`: registry OK
- V4: not run (no CUDA tree, no `cuda_` test for this function)

**Test content:**
- The test includes `verify.hpp` and sets no tolerances of its own. I could not confirm `verify.hpp` is unmodified: there is no git history here, and the one directory-listing command I tried was denied for needing approval.
- There is no domain restriction, since the function is polynomial.
- Hand-chosen V1 points cover all four `(b1, b2)` combinations, each with `|x[i]-x[i-1]| ≥ 0.5`, far more than the 10h margin (about 1.2e-4).
- The random domains keep both live predicates at least 0.25 away from equality.
- `b3` only sets the unused `yprev` after the last component, so leaving `x3` unconstrained is correct.
- V2/V3 include exact ties (`x1 == x0`, `x2 == x1`).
- No aliasing case is needed because there are no index parameters.

**Findings:** none.

**Summary for reviewer_notes:** Branch-recorded RK4 step adjoint is an exact canonical mirror (per-component storage, `y[i]` snapshots, `b[i]` from `.v`). V1 7.9e-15, V2 4.4e-16, V3 ok, all four branch combinations tested; V4 not run (no CUDA tree).