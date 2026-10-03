## Review: lorenz_rk4_adj — APPROVE

**Do my own SSA and TBR agree with the writer's?** Yes, with two differences, neither of them an error:
- **Storage.** I worked out that only the state history `x[n]`, `y[n]`, `z[n]` must be stored, because every stage value can be recomputed from it. The adjoint instead stores all 21 stage values for every step plus the state, about 12 KB of stack per call at N = 32. That gives the same partials, and its TBR line says exactly what it does.
- **ARGS.** I classified `sigma`, `rho` and `beta` as private, since they are scalar by-value inputs. The writer classified them as uniform, the class the skill uses for calibration-type parameters. Both readings are defensible, and the body is identical either way: plain `+=`, no `shared()`.

The forward function uses only `+`, `−`, `*` and division by a constant, all of which have rows in `partials.md`. It has no math functions, kinks, branches, domain limits or index arguments.

**Adjoint check, statement by statement:**
- The body is the TBR and ARGS lines, then the forward sweep, then the reverse sweep, and nothing else.
- The signature matches DESIGN.md §4: six `ad<T>&` inputs in their forward positions, then a trailing `out`.
- Within each step the reverse statements mirror the forward ones in exact reverse order, including z→y→x for the state update and for each stage group.
- Each state adjoint `x[n+1].a` collects every use from step n+1 (k1, the x2/x3/x4 stages and the update) before step n consumes it.
- `out` is seeded and consumed, and the final `adj(x[0]) = +x0` (and the matching y and z lines) write the initial-state adjoints.
- **Format:** exactly two comment lines. The TBR line names only locals (`h` and the per-step arrays), with `;`-separated items in the normative style. The ARGS line lists all six inputs in signature order and leaves out `out`.

**Test:** it includes `verify.hpp` and sets no tolerance of its own. The domain is x0, y0 ∈ [−10, 10], z0 ∈ [10, 30], σ ∈ [8, 12], ρ ∈ [20, 35], β ∈ [2, 3.5]. Hand-chosen points are the classical start, the origin fixed point and a start on the z-axis. Both N = 32 and N = 1 are instantiated. No kink points or aliasing case are needed.

**Tests, as I ran them** (`ctest -R adjoint_lorenz_rk4`, Release, host; 484 of 484 assertions passed):

| Test | N = 32 | N = 1 |
|---|---|---|
| V1, max relative error | 2.17e-8 | 2.6e-14 |
| V2, max absolute error (condition factor 1) | 2.2e-15 | 1.1e-16 |
| V3 | ok | ok |

**Findings:** no errors and no format findings. Three non-blocking notes:
1. `src/adjoint/lorenz_rk4_adj.hpp:15-16`: storing all 21 stage arrays per step is correct but costly. A future re-derivation could store only `x/y/z[N+1]` and recompute each step's stages at the start of its reverse iteration. That would cut per-call stack from 24·N to 3·(N+1) values, which matters for device local memory.
2. `tests/adjoint/test_lorenz_rk4.cpp:21`: two hand-chosen points use z0 = 1 and z0 = 0, outside the declared z0 range of [10, 30]. This is harmless because the function has no domain constraint and V1's step uses the domain size. The comment at lines 11–13 could say this is intentional.
3. I could not confirm that `tests/adjoint/verify.hpp` is unmodified. The directory is not a git repo and I had no reference copy; I only confirmed the test includes it and sets no tolerance. A grep command I tried early on was also auto-denied (no approval was available in this session). I read the files it targeted, `partials.md` and the semantics skill, with the Read tool instead, so the review is not affected.

**Summary for reviewer_notes:** Adjoint correct (full per-step store of state and stages, exact reverse mirror, format compliant); V1 2.2e-8 / V2 2.2e-15 / V3 ok for N=32 and N=1; non-blocking: storing only x/y/z per step would shrink stack use.