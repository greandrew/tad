## Review: eos_dP_fd_adj — REJECT

The adjoint mirrors the forward correctly statement by statement, but it can't be marked `verified`. The ctest fails in all 3 test cases (213 of 1638 assertions), and there is one R7 violation.

**Independent SSA/TBR agree:** yes, with one difference. I found no external state and nothing to snapshot. The ARGS classification matches mine (`rho`, `Temp`, `P` all private; registry `shared = []`). Every math function has a row in `partials.md`:
- `abs`
- `max`
- `pow(u, c)`, where `u > 0` is guaranteed by `b2`
- `eos_press`, as a composite call

The difference: `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` only feed the recorded predicate `b3` through `.v`. So they are not differentiated and should be plain `T` (finding 2).

**Rules:** R1 ok · R2 ok · R3 ok (every reverse statement has the same text as its forward statement, in reverse order; each `eos_press(a.v, b.v, phase)` is mirrored by `eos_press_adj(a, b, phase, u)`) · R4 ok (`b1`/`b2`/`b3` are computed from `wrt`/`.v` and never re-evaluated) · R5 n/a · R6 n/a · **R7 violated** · R8 ok (the grep finds no bare `ad<T>` on any RHS) · R9 ok (no device tokens, and no `shared` in the registry). The signature and argument order follow §4 (`T` renamed to `Temp`).

**Tests** (I built and ran `adjoint_eos_dP_fd`; `verify.hpp` is included and the test sets no tolerance of its own):
- **V1:** passes in all 7 wrt = T specs (max relative error about 5e-8). Fails in all 7 wrt = rho specs (max relative error 1.3e-6 to 4.5e-6).
  - Component P: FD gives about 2e-6 while the adjoint gives about 1e-12. The exact derivative is about 0, because P cancels in every difference.
  - Component rho: absolute error about 5e-5 on values of about 50.
- **V2:** passes in the wrt = T specs (max about 1.6e-12). Fails in the wrt = rho specs (errors 1.7e-10 to 9e-10 on dot products of about 10, which is still about 11 matching digits).
- **V3:** fails in all 14 specs, always on the "doubled" check. `y.a` is consumed, `y.v` is correct and inputs are unchanged. Examples:
  - wrt = T, input `rho`: x̄₁ = 2.02624e-4, x̄₂ = 4.05249e-4.
  - wrt = rho, input `P`: x̄₁ = -2.05e-12, x̄₂ = -3.87e-12.

**Findings:**
1. **V3 failure (DESIGN §9), fixable in the adjoint.** `src/adjoint/eos_dP_fd_adj.hpp:32–53, 73–94, 122–145, 160–184`.
   - **Cause:** the `- P` statements and the `eos_press_adj(rho, …)` / `eos_press_adj(…, Temp, …)` calls add large contributions that cancel each other (about ±bar/h) straight into the caller's `P.a`, `rho.a` and `Temp.a`. When those slots already hold a value, the rounding changes, so x̄₂ ≠ 2x̄₁ within 1e-14. `x` is already a local copy, which is why its input passes.
   - **Fix:** start the forward sweep with value copies `ad<T> rho_c = +rho; ad<T> T_c = +Temp; ad<T> P_c = +P;` and use them everywhere, including for `x`. End the reverse sweep with the mirrors `adj(P_c) = +P; adj(T_c) = +Temp; adj(rho_c) = +rho;`. Each input then receives one net addition, and doubling holds.
2. **R7 (DESIGN.md:196: "never an `ad<T>` with a dead adjoint").**
   - **Where:** `:64` (`error`) and `:67, :99–105` (`f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`). Their reverse statements (`:112–114`, `:116–118`, `:150`) only push zeros.
   - **Fix:** compute them as `const T … = …` from `.v`, using `aad::abs`/`aad::max` on `T`, for example `const T error = round.v + trunc.v;`. Delete their reverse statements and remove them from the TBR line.
3. **V1/V2 failures in the wrt = rho specs need escalation; neither the writer nor the test can fix them.**
   - **Cause:** tangent and adjoint agree to about 1e-11 relative, so I see no adjoint error. The misses come from the function itself. d r₀/dρ is formed by cancelling terms of about 1e5–1e6 down to about 10, which puts V2's rounding floor near 1e-10. V1 differentiates a finite difference with a step (about 8e-5) close to the internal one (1e-4), and `b2`/`b3` can switch between the ± evaluations. The P component, whose exact derivative is about 0, shows pure rounding noise of about 2e-6.
   - **Why the test can't absorb it:** §9 forbids per-test tolerances.
   - **Needed:** the main agent or a human decides whether §9 needs a condition-aware V1/V2 bound for functions whose output is a finite difference (as it already has for V4). Until then, this adjoint cannot reach `verified` even after fixes 1 and 2.
4. **Test coverage (branch points).** `tests/adjoint/test_eos_dP_fd.cpp:13–17, 20–47`.
   - **Gap:** the only hand-chosen point per spec is P = 0. By the test's own comment, `b2`/`b3` outcomes occur only in the wrt = rho specs. So the `b2 ∧ ¬b1` branch of the adjoint (`:84–95`, `:135–146`) is not shown to run. There are also no deliberate points for `b2` false, `b2 ∧ ¬b3` or `b2 ∧ b3` in each wrt.
   - **Fix:** probe the forward to find points that give each outcome for wrt = 0 and wrt = 1. Add them as `v1_points` (at least 10h from any flip) and as `v23_points`.
5. **Format (does not reject by itself).** `src/adjoint/eos_dP_fd_adj.hpp:18`. The TBR line ends with the item "no external state written, no snapshot", which names no local or external state; that is prose. Delete it, and shorten the constants item once finding 2 is applied.
6. **Registry, for the main agent.** `adjoints.toml:338–347`: the entry is `status = "pending"` rather than `review`, and `depends_on = []` although the function calls `eos_press`. Set `depends_on = ["eos_press"]` and fill `forward_sha256` via the registry workflow.

**Summary for reviewer_notes:** REJECT: the mirror is correct and matches the tangent to about 1e-11 relative, but V3 fails in all 14 specs (cancelling eos_press_adj contributions go straight into the caller's rho/Temp/P adjoints; accumulate through +x copies), R7 is violated by 7 predicate-only `ad<T>` locals, `b2` points for wrt = T are missing, and the V1/V2 misses in the wrt = rho specs come from the finite-difference function's own conditioning and need a §9 decision.