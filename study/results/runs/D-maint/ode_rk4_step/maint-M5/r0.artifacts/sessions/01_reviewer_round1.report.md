## Review: ode_rk4_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked these out from the forward before opening the adjoint:
- **SSA:**
  - `ys[0] = +y[0]` snapshots `y[0]`, and `k1..k4[0] = +x[0]`.
  - `y[0] = ys[0] + h/T(6)*(…)`.
  - For `i = 1 … N-2`: snapshot `ys[i] = +y[i]`, then `k1[i] = x[i]*ys[i-1]`, `k2[i]` and `k3[i]` use `ys[i-1] + T(0.5)*h*k{1,2}[i-1]`, `k4[i]` uses `ys[i-1] + h*k3[i-1]`, then `y[i] = ys[i] + h/T(6)*(…)`.
  - The forward's `yprev` and `k*` carried from one iteration to the next become the `[i-1]` elements of these arrays.
- **TBR:** the partials of `x[i]*(…)` need `ys[i-1]`, `k1/k2/k3[i-1]` and the input `x[i]`, so these are stored once per iteration (R5). Each `y[i]` is snapshotted before its update (R6). `k4[i]` only appears in a linear expression, so no partial needs its value; it is an array only so each value is assigned once (SSA). This is harmless.
- **ARGS:** `y` is private and in-out (each element is read before it is written). `x` is private. `h` is a constant (R7) and gets no adjoint. The registry's `shared` list is empty.
- **Math functions:** only `+`, `*`, `/`. There are no §7 functions, kinks, domain limits or branches.
- **Edge of the forward loop:** it runs `i < N-1`, so for N ≥ 2 the slot `y[N-1]` passes through untouched (its seed is already its pre-state adjoint) and `x[N-1]` gets no adjoint.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R3:** the loop body at lines 36–41 mirrors lines 27–32 in reverse with identical expression text. The loop runs `N-2 … 1`. The prologue at 43–48 mirrors 20–25.
- **R5:** a fixed loop with a compile-time trip count from the template parameter.
- **R6:** `y[i]` appears on a right-hand side only in its `+y[i]` snapshot.
- **R7:** `T(6)`, `T(2)` and `T(0.5)` are written as `T(...)` literals, and `h` is a plain `T`.
- **R8:** value copies are written `+y[i]` / `+x[0]`. The grep hits were all multi-term expressions, not bare copies.
- **R9:** no forbidden tokens and no `aad::shared`, which matches `shared = []`.
- **Signature:** `<int N, class T>(ad<T>(&y)[N], ad<T>(&x)[N], T h)` matches the forward in order.
- **Body:** contains exactly the TBR block and the two sweep markers.

**Tests (run by me):** I built, then ran `ctest -R adjoint_ode_rk4_step -V` and got 3/3 test cases and 490/490 assertions passing.
- V1: max relative error 1.44e-14 (10 points, 4 outputs).
- V2: max absolute error 4.44e-16 (condition factor 1).
- V3: ok.
- V4: not run (no CUDA build trees configured).
- `check_stale.py`: registry OK.

The test includes `verify.hpp` and states no tolerance of its own. I couldn't confirm `verify.hpp` is unmodified because this directory has no version control. The domain is fine for a polynomial. With N = 4, both loop iterations and the untouched slot 3 are exercised. No kink points or aliasing case are needed, since there are no kinks and no index parameters.

**Findings:**
1. **Format finding** in `src/adjoint/ode_rk4_step_adj.hpp:12` (TBR block format). This does not cause the rejection.
   - **Problem:** the last item, `y[N-1] never read or written (pass-through slot)`, names an argument. That argument is neither a local nor snapshotted external state, so it is prose rather than a TBR item. It is also wrong for N = 1, where `y[N-1]` is `y[0]`, which is updated.
   - **Fix:** delete that item. The note already appears in the header comment on lines 2–5; that wording should allow for N = 1.
2. **Observation, not about the adjoint.** In `src/forward/gradbench/ode_rk4_step.hpp:34` the loop `i < N - 1` leaves `y[N-1]` unchanged. That contradicts the forward's own documentation (`y_i' = x_i y_{i-1}` for all i > 0, and "updated in place from y(t) to y(t+h)"). The adjoint correctly copies the forward as written. The main agent should check whether this loop bound from the maintenance change is intended. If it is not, fix the forward to `i < N` and re-derive the adjoint.

**Summary for reviewer_notes:** Adjoint correctly mirrors the forward (loop runs to N-2, last slot passes through); R1–R9 ok; V1 1.4e-14, V2 4.4e-16, V3 ok. Format finding: the TBR line names `y[N-1]` (an argument, not TBR state). Forward loop bound `i < N-1` contradicts the forward's docs: confirm it is intended.