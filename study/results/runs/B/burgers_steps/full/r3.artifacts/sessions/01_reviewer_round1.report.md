## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. I derived the adjoint from the forward before opening it, and it came out the same. The states `U[n][i]` and fluxes `F[n][i]` are stored per step. The branch decision `b[n][i]` is recorded from `.v` using the forward's exact expression `T(0.5)*(u_i + u_ip) >= T(0)`. The wave speed `a` is a plain `T` used only in the predicate. The `J` sum uses per-iteration partial sums. `u0` is private, and there is nothing shared or uniform. The only operations are `+ - *`, so no rows from `partials.md` apply. The one kink is the source-level branch at `u_i + u_{i+1} = 0`. There is one difference from my version, and it's valid: the writer peeled the first iteration of the `J` loop (`J[0] = U[N][0]*U[N][0]`) so that no `ad<T>` holds the constant 0. In floating point `0 + x == x` exactly, so values and derivatives are unchanged.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every `U`, `F` and `J` element and `out` is assigned once. `u0` is never assigned. No statement has its left-hand side on its right.
- **R3:** each reverse statement has the same text as its forward counterpart (lines 22↔58, 29↔54, 33↔50, 36↔46, 38↔44, 40↔42). Loops run `n = N-1…0`, and each inner loop runs `i = M-1…0` with the update loop reversed before the flux loop. The indices `ip`/`im` are recomputed from the loop index; they are control integers, not value predicates.
- **R4:** the reverse sweep uses the recorded `b[n][i]`; the predicate is never re-evaluated.
- **R5:** fixed trip counts from the template parameters `N` and `M`.
- **R7:** constants are `T(0.5)` and `T(burgers_lambda)`, where `burgers_lambda` is a `constexpr` scalar.
- **R8:** checked by reading all 60 lines instead of grepping (see the note on the blocked command below). Every value copy uses `+x` (`+u0[i]`, `+J[M-1]`), and no bare `ad<T>` appears on any right-hand side.
- **R9:** no atomics, intrinsics or `#if`. The registry's `shared = []` matches the absence of `aad::shared`.
- **Signature (§4):** `(ad<T> (&u0)[M], ad<T>& out)` with template `<N, M, T>` is correct.
- **ARGS line:** `u0 private` is correct and leaves out the scalar output.

**Tests (my own run):** fresh Release build with `-Werror`, no warnings. `ctest -R adjoint_burgers_steps`: 709/709 assertions passed.
- **V1:** max relative error 1.1e-10 (<4,8> right-moving, 10 points), 6.4e-11 (<4,8> left), 3.6e-11 (<1,2>), 2.5e-12 (<3,1>).
- **V2:** max absolute error ≤ 5.0e-16 in all four cases.
- **V3:** ok in all four cases.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The harness tolerances match DESIGN §9, but there is no version control here, so I couldn't diff `verify.hpp` against a reference to prove it is unmodified. The domains stay within |u| ≤ 1. V1 exercises both branch arms through the shock and expansion points and the <1,2> points. The writer states these stay at least 0.029 from the kink at every step, far above 10h ≈ 6e-5; I didn't recompute that, but V1 passing is consistent with it. V2/V3 include points exactly on the kink (alternating ±0.5, all zeros). The M=1 and M=2 cases cover the periodic wrap where `ip == im`. No aliasing case is needed because no index is a parameter.
- **Registry:** `check_stale.py` reports "registry OK", so the hash matches the forward I reviewed.

**Findings:**
1. **Format finding** (non-blocking), `src/adjoint/burgers_steps_adj.hpp:13`: the TBR line has descriptive items for locals that are not needed in the reverse sweep. These are "burgers_lambda constexpr scalar (R7)" and "a plain T per interface, forward sweep only (R7)", and the second one has a comma inside the item. Fix: `// TBR: U[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4); J[i] stored per iteration (R5)`.
2. **Observation** (no rule applies, non-blocking), lines 18–19: instantiating with `N = 0` would declare zero-length arrays `F[0][M]` and `b[0][M]`. Standard C++ doesn't allow that (GCC accepts it as an extension), yet the forward accepts `N = 0`. No test uses `N = 0`. If `N = 0` should be supported, add a `static_assert(N >= 1)` to the forward's documentation contract or size the arrays with `N > 0 ? N : 1`. Either change needs a separate forward change.

One command was blocked: a combined shell command (grep checks for R8/R9, the registry entry, and other adjoints' file headers) was denied by the permission system. I covered the same checks by reading the adjoint and `adjoints.toml` directly. I did not compare other adjoints' file headers. `burgers_steps_adj.hpp` opens with plain `//` comments above `#pragma once`, outside the function, which the rules I checked don't forbid. I left a build directory `build-review/` and a log `build-review.cfg.log` in the repo root.

**Summary for reviewer_notes:** Independent SSA/TBR match (U/F stored per step, recorded b[n][i], plain-T a, J loop peeled for R7); R1–R9 clean; V1 ≤ 1.1e-10, V2 ≤ 5.0e-16, V3 ok on <4,8> both directions, <1,2>, <3,1>, with shock/expansion arms and exact a == 0 ties covered; one format finding: prose items on the TBR line (adj.hpp:13).