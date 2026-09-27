## Review: eos_dP_fd_adj — REJECT

**The adjoint code looks correct, but the test fails as I ran it, so I can't approve.** V1 fails in all 7 d/dρ specs and V2 fails in 10 of 14 specs. The failures look like rounding noise in the finite-difference function itself, not a mistake in the adjoint. The writer can't fix this within the current rules; it needs a decision from you on DESIGN.md §9.

Independent SSA/TBR agree: yes. The adjoint matches my step-1 derivation:
- Every eos_press argument gets its own local, then `p = eos_press(…)` and `f = p − P`.
- `r3, r5, e3, e5, dy, r_0, trunc, round` and `h_opt, q3, q5, r_opt` are `ad<T>`.
- `error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt` only feed a predicate, so they are plain `T` computed from `.v`.
- `b1` is recorded from `wrt`; `b2` and `b3` are recorded from `.v`.
- No loops, no external state, nothing stored or snapshotted. ARGS: rho, Temp, P private; shared = [].
- The extra value copies (`Pc = +P`, `x`, `Tc`, `rc`) are allowed R8 copies, mirrored last. They don't change the function.

Rules: R1 ok (see note 3) R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok

**Checks on the adjoint body:**
- **R3:** every reverse statement has the same expression text as its forward statement, in exact reverse order. Each `eos_press(a.v, b.v, phase)` is mirrored by `eos_press_adj(a, b, phase, p)`, which matches the callee's signature.
- **Signature:** `(rho, Temp, P, int phase, int wrt, out)` follows DESIGN §4. `T` is renamed to `Temp` because `T` is the template parameter.
- **Greps:** R8 finds only `bool b3 = false;`, which is not an ad copy. R9 finds nothing, and no argument is wrapped in `aad::shared`, which matches shared = [].

**Math functions and test points:**
- `abs` kinks at f = 0: covered at P = Pn ± 0.5 (≥ 10h away), plus the exact kink points in V2/V3.
- `max` tie: its effect is scaled by eps, so it can't show up at V1's resolution.
- `pow(u, c)`: u > 0 whenever b2 is true.
- wrt 0 and 1: one spec each for all 7 phases.
- Aliasing case: not needed, since there are no index parameters.
- The test includes `verify.hpp` and sets no tolerance of its own. There is no reference hash for `verify.hpp`; its timestamp (Sep 23) is older than this run.

Tests (run by me after a full rebuild, `ctest -R adjoint_eos_dP_fd`): 145 of 2793 assertions fail.

| Check | d/dρ (wrt = 0), 7 specs | d/dT (wrt = 1), 7 specs |
|---|---|---|
| V1 (limit 1e-6) | all fail, worst relative error 1.25e-6 to 5.4e-6 | all pass, worst 2.6e-7 |
| V2 (limit 1e-12·scale) | all fail, errors 2.2e-10 to 1.03e-9 | phases 4, 5, 6 fail (1.6e-12 to 2.4e-12 at scale 1); phases 0–3 pass |
| V3 | ok | ok |

**Why I think the failures are conditioning, not a bug:**
- **V1, ρ component:** the adjoint and the finite difference agree to 6–7 significant digits, for example fd = 49.4444 vs ad = 49.4441.
- **V1, P component:** the adjoint gives ∂/∂P ≈ 1e-12 (the P terms cancel exactly), while the finite difference gives 1.2e-6 to 1.8e-6. That is noise in eos_dP_fd itself (about eps·|P|/h per evaluation, divided by 2h).
- **V2:** the two sides agree to about 1e-11 relative. That's what you'd expect when four terms of size ~1/h·p′ ≈ 1e6 cancel down to a result of ~10: the tangent and the adjoint add them in a different order.
- **Limit:** because of the eps scaling and cancellation, a bug on the `h_opt` path that is smaller than this noise would not show in the numbers. For that path I'm relying on the exact textual mirror.

Findings:
1. **tests/adjoint/test_eos_dP_fd.cpp:92–93 — V1/V2 fail (DESIGN §9).** Neither the adjoint nor the test can fix this: V1 noise comes from the forward, V2 noise is inherent in the cancellation, and tolerances can't be set per test. **Fix:** you decide on DESIGN §9. One option is a condition-aware V1/V2 bound for functions that are themselves difference quotients, analogous to the V4 factor `c`, implemented in `verify.hpp` with the aad-semantics skill updated in the same change. Then re-run this review.
2. **src/adjoint/eos_dP_fd_adj.hpp:21 — format finding (TBR block).** The line lists constexpr constants (`eps, h_rho, h_T`), `h`, and the predicate-only plain-`T` values with prose ("plain-T R7, forward sweep only"), and several items contain commas. **Fix:** list only values live in the reverse sweep, one short `;`-separated item each, e.g. `x (stmt 2) live; … r_opt (stmt 38, b2 arm) live`, and drop the constant and forward-only items.
3. **src/adjoint/eos_dP_fd_adj.hpp:89/144 — note, not blocking (R1/R4 strictness).** `bool b3 = false;` is overwritten inside the b2 arm. That's the same init-then-overwrite pattern the bounded-loop canonical form uses for `n`, and it is correct. For strict single assignment, write `bool b3;` and assign it exactly once in each arm of `b2`.
4. **Not verified: the test's b2/b3 coverage.** The test's comments claim b2 and b3 each take both values; I could only build and run tests, so I didn't instrument the branches to check. Consider having the test assert which branch each hand-chosen point takes.

Two of my Bash commands (pipelines through `awk`/`sort`) were denied because they needed approval. I reran with simple `ctest | grep` commands and got the same information, so nothing was lost.

Summary for reviewer_notes: REJECT. Mirror, SSA, R1–R9 and ARGS agree with an independent derivation and V3 passes, but V1 fails in all 7 d/dρ specs (up to 5.4e-6) and V2 fails in 10 of 14 specs (up to 1.0e-9), from cancellation and rounding in the difference quotient rather than an adjoint error; needs a DESIGN §9 decision on a condition-aware bound, plus a TBR format nit.