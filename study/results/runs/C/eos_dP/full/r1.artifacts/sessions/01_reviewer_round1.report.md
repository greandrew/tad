## Review: eos_dP_adj — APPROVE

**Verdict:** the adjoint is an exact mirror, V1/V2/V3 pass on all 14 specs, and I found no rule violations.

**Independent SSA/TBR agree:** yes. Before opening the adjoint I listed the same locals:
- shared part: V, x, xb, gamma, Theta, y, Dy (a `debye3` call), Dpy
- wrt=0 arm: eta, the three cold-curve arms (e23 / u, dPc_du / Keane), dPc_deta, Eth, y0, D0 (a `debye3` call), Eth0, dE, Dp0, dgamma_dx, dTheta_dx, ddE_dx
- two in-place updates under `electronic` need renaming: dPth_dx becomes dPth_dx0 → C → dPth_dx1, and result becomes result0 → result1.

Every local is live at its mirror. There is no loop or external state, so nothing needs storing or snapshotting. ARGS should be `rho private; Temp private`; `phase` and `wrt` are ints and receive no accumulation. The adjoint matches all of this. The math used is `pow(u,c)`, `exp`, `expm1`, arithmetic and the verified `debye3`. None of those partials.md rows has a kink, so the only value-dependent switch is debye3's y = 4 boundary, for both y = Θ/T and y0 = Θ/T0.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (the registry's `shared` list is empty and no `aad::shared` is used)

- **Shape:** the body is exactly the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- **R1:** each phase-table local is assigned once in every switch arm, including `default`. Branch locals are declared ahead of their branch and assigned once in their arm. The output is written once (`out = +result1`).
- **R3:** each reverse statement has the same expression text as its forward statement (lines 142–189 against 93–140). The order is reversed, including the nested bw / b0 / b1 / b2 arms. `debye3(y.v)` pairs with `debye3_adj(y, Dy)` and `debye3(y0.v)` with `debye3_adj(y0, D0)`, each at the mirrored position.
- **R4:** bw, b0, b1 and b2 are recorded once from control ints and reused in the reverse sweep.
- **R8:** the only value copies are `+dPth_dx0`, `+result0` and `+result1`.
- **Signature:** the mapping follows DESIGN.md §4. The forward's `T` is renamed `Temp` because it clashes with the template parameter.
- **TBR format:** exactly two lines, no inputs and no output on them, and the ARGS line names rho and Temp in signature order.
- **Tests:** they include the unmodified `verify.hpp` with no tolerance of their own. Domains follow MAGRATHEA's range per phase. All 7 phases × both wrt values are covered. Hand-chosen points sit on each side of y = 4 and y0 = 4, plus the reference state (ρ0, T0). There is no aliasing case because there are no index parameters. I did not compute the margin from y = 4 at those points myself. The test says it is far larger than 10h, and V1 passes at them and at the random points.

**Tests (my own run of `ctest -R adjoint_eos_dP -V`):**

| Check | Result |
|---|---|
| V1 | pass, 14 specs. Worst relative error 8.5e-10 (PPv ∂ρ); all ∂T specs ≤ 4.2e-12 |
| V2 | pass, 14 specs, condition factor 1. Worst absolute error 2.1e-14 |
| V3 | ok, 14/14 |
| Assertions | 1596/1596 |
| `check_stale.py` | registry OK; eos_dP is not stale |

**Findings:** none. One observation that is not a rule violation: the phase-table constants are `double`, the forward's own type, rather than `T`. Every use is wrapped `T(...)`, so for `T = double` it is identical. It also matches the forward's `S(double-expr)` rounding and the already-verified `eos_press_adj`.

**Summary for reviewer_notes:** Exact mirror of MAGRATHEA's analytic ∂P/∂ρ|_T and ∂P/∂T|_ρ, with the phase table in single-assignment form, branches recorded in bw/b0/b1/b2, in-place updates renamed with `+x` copies, and two `debye3_adj` calls at mirrored positions; V1/V2/V3 pass on all 14 specs (7 phases × wrt 0/1), with V1 points on both sides of debye3's Θ/T = 4 boundary; no findings.