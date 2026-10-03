## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one difference. I classified `sigma`, `rho` and `beta` as private and the writer chose uniform. Both are valid under DESIGN §8 because Lorenz parameters are "a constant being calibrated", `shared = []`, and the class doesn't change the body.

My step-1 conclusions all match the adjoint:
- **Shape:** fixed loop over the template parameter `N` (R5), no branches, arithmetic only (`+ - * /`). There are no kinks and no math functions with domain notes in partials.md.
- **SSA:** state arrays `x/y/z/e[N+1]`, all 21 RK4 stage values stored per iteration in `[N]` arrays, `h` a plain `T` (R7), output `out = z[N] + T(0.1) * e[N]`.
- **Maintenance change:** the adjoint includes the new `e` accumulator term.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each element is assigned once and inputs are never assigned. `out` is assigned once (line 72).
- **R3:** I compared every line by hand. Reverse lines 74–105 have the same text as forward lines 72…40 in exactly reverse order:
  - in the loop: `e, z, y, x, k4z … k1x`
  - after the loop: `e[0], z0, y0, x0`
  - the reverse loop runs `N-1 … 0` with no exit test.
- **R7:** `T(0.5)`, `T(6)`, `T(2)`, `T(0.1)`. `lorenz_dt` is a `constexpr double` and `h` is a `const T`.
- **R8 / R9:** none of the forbidden forms appear, and nothing is wrapped in `aad::shared`, which matches `shared = []`.
- **Body shape:** the body is exactly the TBR block, the forward-sweep marker and the reverse-sweep marker.
- **Signature:** `template <int N, class T>`, six `ad<T>&` inputs in forward order, then a trailing `out`.
- **TBR/ARGS block:** exactly two lines. The TBR line names only locals, and the ARGS line lists the six inputs in signature order without `out`. No format findings.

**Tests (run by me):** build ok, `ctest -R adjoint_lorenz_rk4`: 1006/1006 assertions passed.

| Spec | V1 max rel err | V2 max abs err (cond 1) | V3 |
|---|---|---|---|
| N=32 (10 pts) | 6.40e-7 | 5.3e-15 | ok |
| N=1 (10 pts) | 4.2e-14 | 2.2e-16 | ok |
| B2 points, N=32 (12 pts) | 6.4e-8 | 1.8e-14 | ok |
| B2 points, N=1 (13 pts) | 2.4e-13 | 5.6e-17 | ok |

- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp` and sets no tolerances of its own. The function is a polynomial, so it has no domain constraints, and the declared domains are reasonable. No kinks exist, so no kink points are needed; there are no index arguments, so no aliasing case is needed. Hand-chosen points include the origin saddle, which is used for V1 only at N=1, with a documented reason.
- **Not checked:** I couldn't confirm `verify.hpp` is unmodified, because there's no git history or reference copy to compare against. V4 (device) was not run.

**Findings:** none that reject. Two notes:
1. `src/adjoint/lorenz_rk4_adj.hpp:44,102` — `e[0] = T(0)` / `adj(e[0]) = T(0)` (R7, observation only). This is the constant start of loop-carried state that is differentiated from step 1 on, mirroring the forward's `S e = S(0)`. `ad.hpp:40,65` provide the plain-`T` assignment and the "constant RHS: seed consumed" reverse overload for exactly this case. Making it a plain `T` would need a different expression for iteration 0 and would break the mirror. No change needed.
2. `src/forward/tierB/lorenz_rk4.hpp:10,20` (docs, not the adjoint) — the Doxygen text still says the function returns the final `z`, but it now returns `z + 0.1·e`. Fix: update `@brief` and `@return` above `// AAD-FORWARD-BEGIN`. This doesn't change the hash, and it is for the documentation-engineer, not a re-derivation.

**Summary for reviewer_notes:** Independent SSA matches. Fixed-loop RK4 with the e-accumulator mirrored exactly. R1–R9 ok, TBR/ARGS format ok. V1 ≤ 6.4e-7, V2 ≤ 1.8e-14, V3 ok for N=32 and N=1 incl. B2 points. Forward doc `@return` is stale (docs only).

Process note: one `grep` call (searching the adjoint and the other adjoints for `= T(0)` precedent and R8/R9 tokens) was blocked by the permission sandbox. I did those checks by reading the adjoint file directly. The precedent search across other adjoints was not done, and `ad.hpp` settled the question instead.