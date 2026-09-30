## Review: integrate_layer_adj — REJECT

**Why:** the registered test `adjoint_integrate_layer` does not compile, so V1, V2 and V3 could not be run. The adjoint itself matches my independent derivation, with no R1–R9 violations.

**Independent SSA/TBR agree:** yes. Before reading the adjoint I concluded:
- **Loops:** the outer layer loop and the halving loop need uncapped host-only `std::deque` storage. The Newton loop is bounded by `nb_max` (at least one iteration, count recorded).
- **Stored per pass:** m, y, dydt, gx, rhot, gM, gy, grho and the crossing-step locals.
- **Not differentiated:** h after its first reassignment, pM/pP/pT, `size`, phase ids and predicates.
- **Arguments:** all private; `out` is an array output slot and `ctl` is not accumulated.

The adjoint matches all of this. Two things it does differently are both valid:
- It keeps constant step lengths as `ad<T>` (`hs[i+1]`, `hk[i][k]`) because `evolve_step_adj` and `rkf45_step_adj` take the step as `ad<T>&`. That follows the verified `evolve_step` precedent, and each one's accumulated adjoint is cleared by its mirror statement.
- It moves the Newton exit test to the end of the loop body. That runs the same iterations and skips a slope that is never used.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok (minor note below) · R8 ok · R9 ok
- **R3:** checked statement by statement.
  - The retry path, the evolve-step value copies and the restore/promote arms are exact mirrors.
  - The accept/reject and `okr` joins, the crossing step and the Newton loop are exact mirrors too.
  - All four composite `_adj` calls (`evolve_step_adj`, `hydro_rhs_adj`, `rkf45_step_adj`, `eos_density_adj`) sit at the mirrored positions with the forward's argument order.
  - The failure path's `adj(out[j]) = T(NAN)` is the exact mirror.
- **R8:** every hit of the `= [a-z_]*;` / `= [a-z_]*\[` grep has a plain `T` or an expression on the RHS.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if`. `shared = []` and nothing is wrapped in `aad::shared`.
- **Signature (§4):** `ad<T>&` for m0, y0[3], h0, rho0, m_end, Mtot; P_stop and ode_tol are `T`; dir, layer, phase0 are `int`; then `ad<T> (&out)[4]` and `T (&ctl)[4]`. The ARGS line is correct and in signature order.

**Tests:** not run, because the test doesn't build.
- **Build error:** `test_integrate_layer.cpp:200: fatal error: build/scratch/il_instr.hpp: No such file or directory`. ctest reports `adjoint_integrate_layer (Not Run)`.
- **No workaround:** I tried to compile a copy without the DEV block in a temp directory. It was denied because it needed to create a file, so I have no numbers for the adjoint.
- **Harness:** the test includes `verify.hpp` (dated Sep 27, before this run) and states no tolerance of its own.
- **Domains:** they respect h0 > 0 and positive densities.
- **Hand points:** present for the Dunaeva branch, the Fe melting line, retries of a non-finite step, the clip tie, the failure path and the phase-boundary halvings. There is no aliasing case, and none is needed because no indices are parameters.

**Findings:**
1. **Blocking.** `tests/adjoint/test_integrate_layer.cpp:199–214` still contains the block marked `// ---- DEV ONLY (removed before registration)`. It includes `build/scratch/il_instr.hpp` (a file that doesn't exist, under a build directory) and a `DEV path counters` test case. The test executable doesn't compile, so no verification exists for this adjoint. **Fix:** delete lines 199–214, rebuild, run `ctest -R adjoint_integrate_layer -V`, and report the V1/V2/V3 lines.
2. **Format finding.** `src/adjoint/integrate_layer_adj.hpp:41`: the TBR line names the argument slots `out[j]` and `ctl[j]`. It also ends with the prose item "no external state updated in place, no snapshot". The TBR line should list locals and external state only. **Fix:** remove the `out[j] …` and `ctl[j] …` items, and the trailing prose item.
3. **Minor R7 literal form, not blocking.** `src/adjoint/integrate_layer_adj.hpp:273–296` assigns bare literals (`cP[i] = 1`, `c0[i] = -0.208566`, `line1 ? -12.8 : -13.7`) into the plain-`T` coefficient deques. The values match the forward's `double cP = 1 … S(cP)`. **Fix:** either store the coefficients as `double`, as the forward does, and use `T(cP[i])` where they are read, or write `T(1)`, `T(-0.208566)` and so on.
4. **Test coverage, recommended.** Three paths have no case or hand point:
   - a crossing step whose two end values of the boundary function don't bracket zero (`cr && !br`, where the switch stays at the step's end);
   - the `min`/`max` clamp of the Newton fraction at −1 and 2 (a kink in partials.md);
   - a halving-loop failure (`hf`), where the step falls below `h_max/10`.

   Add hand points where they can be reached, or state in the test header why they can't.

**Summary for reviewer_notes:** REJECT: the adjoint matches my independent SSA/TBR and R1–R9 are clean, but the test still contains the DEV-only block including `build/scratch/il_instr.hpp` (lines 199–214), does not compile, and V1/V2/V3 were never run; also a TBR format note (out/ctl on the TBR line).