## Review: rkf45_step_adj — APPROVE

**Did my own SSA/TBR analysis agree with the adjoint:** yes. The adjoint uses the same stage structure I derived before opening it:
- `g0 = +rho_guess`.
- For each stage k = 2…6: `ytK[i]`, `taK = t + T(a)·h`, a composite `hydro_rhs` call giving `rhoK` and `kK[3]`, a recorded `bK = magrathea_finite(rhoK.v)`, and `g(k-1)` chosen as `+rhoK` or `+g(k-2)`.
- Then `y1[i]`, `ta7`, the 7th call writing `dydt_out`, `b7`, `g6`, `err` from `.v`, and `out = +g6`.

Nothing needs a snapshot and there is no loop-carried state; the `i<3` loops run over independent elements. The ARGS line matches my classification: `t, h, y, k1, Mtot, rho_guess, y1, dydt_out` are private and `shared = []`. The forward uses no math functions directly, so partials.md needs no rows here. The callee `hydro_rhs_adj` is already verified.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (fixed, trip count 3, reversed 2…0) · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** each local is assigned once per path, inputs are never assigned, and `y1`, `dydt_out`, `out` and `err` are each written once.
- **R3:** each reverse statement has the same text as its forward statement, in exactly reversed order. The six branch pairs reuse `b7…b2`, and each `hydro_rhs_adj` sits at the mirrored position. Its accumulation into `y1[i].a` happens before `adj(y1[i])` consumes that slot, which is the right order.
- **R8:** the grep matches only `kK[i] = kvK[i]` and `dydt_out[i] = dv7[i]`. Both right-hand sides are plain `T` arrays, so these set `.v` through `operator=(T)` and are not `ad<T>` copies.
- **R9:** the grep is clean and no argument is wrapped in `aad::shared`.
- **Signature:** it follows DESIGN §4: `t, h, y, k1, Mtot, rho_guess, dir, phase, y1, T(&err)[3], dydt_out, out`.

**Tests (run by me with `ctest -R adjoint_rkf45_step -V`):** 7602/7602 assertions passed; `check_stale.py` reports "registry OK".

| Case | V1 max rel err | V2 max abs err (condition factor) | V3 |
|---|---|---|---|
| Fe hcp in | 3.16e-10 | 2.7e-15 (1) | ok |
| Fe liquid in | 3.22e-10 | 1.8e-15 (1) | ok |
| Fo out | 2.46e-10 | 2.7e-15 (1) | ok |
| Brg out | 2.48e-10 | 1.8e-15 (1) | ok |

- The test includes `verify.hpp`, states no tolerance of its own, and covers both `dir` arms.
- It rescales inputs and outputs by exact powers of two, uses the true `k1 = hydro_rhs(t, y)` at hand points, and puts `rho_guess = 0.5` (on `eos_density`'s start switch) in V2/V3 only.
- The not-finite branch arms can't be tested with finite outputs, as the forward documents. I checked those arms by reading them.
- No index parameters, so no aliasing case is needed.

**Findings:**
1. **Format finding (does not by itself reject), `src/adjoint/rkf45_step_adj.hpp:19`:** the TBR line names the output arguments `y1[i]`, `dydt_out[i]` and `err[i]`. The TBR line may name only locals and external state, and these are neither. Fix: delete those three items from the TBR line. The ARGS line already covers `y1` and `dydt_out`, and `err` is described correctly in the header comment.
2. **Observation (not a violation), lines 38–42 and repeats:** this is the first adjoint here whose callee has array outputs. It passes values through plain-`T` arrays (`const T yvK[3] = {…}`, then `hydro_rhs(…, kvK)`, then `kK[i] = kvK[i]`). I read this as the array form of the composite-call pattern `ad<T> u = g(a.v, …)`, so it counts as the forward half of the `g_adj` call and needs no mirror statement of its own. It would be worth writing this form into the composite-call section of `aad-semantics` (and DESIGN §4) so later reviews can check it against text.
3. **Access limit:** I was going to confirm `tests/adjoint/verify.hpp` is unmodified by hashing it against the other study trees. The permission layer blocks reads outside this working tree, so that comparison was not made. The test includes the file and doesn't redefine anything from it.

**Summary for reviewer_notes:** Independent SSA/TBR agree; exact mirror of the 7 `hydro_rhs` calls (array arguments and results passed as plain-T value arrays, `hydro_rhs_adj` at the mirrored positions) and of the g0…g6 density-guess chain with recorded `b2…b7`; `err` is a non-differentiated output from `.v`; V1/V2/V3 pass on 4 phase/dir cases (V1 ≤ 3.2e-10, V2 ≤ 2.7e-15); one format finding: the TBR line names the output slots `y1`/`dydt_out`/`err`.