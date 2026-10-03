## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I worked out the following from the forward function alone:
- **Values needed in reverse:** the flux at step n needs the pre-update state uⁿ for its partial (∂F/∂u_s = u_s) and for its branch. The in-place update overwrites uⁿ, so every step's state has to be kept (or recomputed from u0).
- **No storage needed:** the update and the J sum are linear, and the wave speed `a` only decides the branch.
- **Arguments:** `u0` is a private input; nothing is shared or uniform. J is a scalar return, so it is seeded and does not go on the ARGS line.
- **Math:** only +, −, *, ≥. All of them have rows in `partials.md`, and no library math is used. The one kink is the branch at u_i + u_{i+1} = 0. The flux is continuous there but its derivative is not.

The adjoint matches this:
- **Stored state:** it keeps every step's state (`U[n][i]`, N+1 rows) and records the branch per step in `b[n][i]`, taken from `.v` with the same arithmetic as the forward pass. It also keeps the flux (`F[n][i]`) and the running sum (`Js`) as single-assignment locals.
- **Reverse order:** it runs the J sum backwards, then for each step from n = N−1 down to 0 reverses the update and then the flux. It ends with `adj(U[0][i]) = +u0[i]`, which adds into `u0.a`.
- **Body and signature:** the body is exactly the TBR block plus the two sweeps. The signature `(ad<T> (&u0)[M], ad<T>& J)` follows DESIGN §4.
- **TBR/ARGS format:** exactly two lines in the same style as the skill examples, listing only locals. `// ARGS: u0 private` is correct and leaves J out.
- **Repeated cells:** when M=2 or M=1 the update reads the same flux twice; the reverse sweep handles this because pushes into a leaf add up.

**Tests (run by me with `ctest -R adjoint_burgers_steps -V`):**

| Case | V1 max rel err | V2 max abs err (condition factor 1) | V3 |
|---|---|---|---|
| N10 M6 positive | 2.9e-12 | 1.1e-15 | ok |
| N10 M6 negative | 2.0e-12 | 4.4e-15 | ok |
| N4 M4 mixed | 2.9e-11 | 8.9e-16 | ok |
| N3 M2 | 1.2e-10 | 1.1e-16 | ok |
| N1 M1 | 2.8e-15 | 5.6e-17 | ok |

795 of 795 assertions pass, and `check_stale.py` reports `registry OK`.

**Test review:**
- **Harness:** the test includes `verify.hpp`, which predates this derivation (unmodified), and states no tolerance of its own.
- **Domains:** the declared domains, [0.2, 1] and [−1, −0.2], stay inside the stable range |u| ≤ 1.
- **Both branch arms in V1:** these points are well away from the kink. I re-ran the mixed point [0.8, 0.4, −0.3, −0.6] by hand; the smallest |a| is 0.0294, at interface 3 in step 3. That matches the test's comment and is far beyond 10h ≈ 6e-5. The M=2 points keep a = ±0.2 exactly, because the scheme conserves the sum.
- **Exact kink (a = 0) in V2/V3:** alternating ±0.5, the zero state and a centred shock.
- **Repeated cells:** these indices are computed, not passed in, so there is no index-parameter aliasing to test. The case where they coincide is covered by M=2 (left and right neighbour are the same cell) and M=1 (the cell is its own neighbour).

**Findings:** none.

Two non-blocking observations:
1. The adjoint keeps about 2·N·M + M `ad<T>` values plus N·M bools on the stack. That is allowed because N and M are compile-time constants, but it limits how large N×M can be when used on the GPU.
2. The specs at `tests/adjoint/test_burgers_steps.cpp:78-89` declare the domain [0.2, 1] but also contain negative hand-chosen points. This has no effect: the domain only sets the random draws and the finite-difference scale, and the scale is 1 either way.

**Summary for reviewer_notes:** SSA/TBR/ARGS match an independent derivation (per-step state U[n][i] and branch b[n][i] stored, u0 private, J not listed). V1 1.2e-10, V2 4.4e-15, V3 ok. Both arms are covered in V1 with a margin of at least 0.029, the exact a=0 tie in V2/V3, and the repeated-cell cases M=2 and M=1.