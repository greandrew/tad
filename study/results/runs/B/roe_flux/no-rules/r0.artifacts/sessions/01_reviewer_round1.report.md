## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes. I derived these before opening the adjoint.
- **SSA:** all locals are const and assigned once. `s1` and `s3` are each assigned once, in one branch. `F[0..2]` are each written once and never read.
- **TBR:** no loops and no overwrites, so nothing needs storing. The forward sweep recomputes every value the partials need. Recording the two Harten predicates as `b1`/`b3` from `.v` is correct and matches the `rational` example.
- **ARGS:** `qL`, `qR` and `F` are all private. There are no index, shared or uniform arguments.
- **Math functions:** `sqrt` and `abs` both have rows in `partials.md`.
  - `sqrt` is only called where ρ>0 and c̃²>0.
  - `abs` kinks are covered by test points: ut=0 for s2, plus the switches |ut∓c̃|=0.2c̃.

**Adjoint check, statement by statement:**
- The body is exactly the TBR/ARGS block, the forward sweep and the reverse sweep, with nothing else.
- The forward sweep matches the forward line for line. `S(c)` becomes `T(c)`, and value copies use `+x`.
- The reverse sweep is the exact mirror: 37 statements in reverse order, the same right-hand sides, and both branches mirrored on the recorded `b1`/`b3`. Because every local is single-assignment, every partial is evaluated at the correct values.
- The signature maps `const S(&)[3]` to `ad<T>(&)[3]` in place, with order qL, qR, F (DESIGN §4, array output slots).

**Test check:**
- It includes `verify.hpp` and sets no tolerance of its own. The constants in `verify.hpp` match DESIGN §9 (1e-6, 1e-12, h=ε^{1/3}·max).
- The domain keeps ρ and p positive.
- Hand points sit 1e-3 either side of the switches at u=0.8c̃ and u=1.2c̃ (b1) and u=−0.8c̃ (b3). That is ≥70h. I confirmed that this family gives ut=u and c̃=√1.4 exactly.
- ut=±1e-3 sits ≥30h from the s2 kink. ut does not move when ρ or p is perturbed, because uL=uR.
- No aliasing case is needed because there are no index parameters.

**Tests (run by me):** V1 max rel err 1.35e-9 (22 points, 3 outputs); V2 max abs err 1.1e-15; V3 ok. 3/3 test cases and 1126/1126 assertions passed.

**Findings:**
1. `src/adjoint/roe_flux_adj.hpp:10` — **format finding.** The TBR line ends with the item `F[0], F[1], F[2] output slots written once (stmts 35-37), never read`. `F` is a pure-output argument, not a local or external state. It is already listed correctly on the ARGS line. **Fix:** delete that last `;`-separated item so the line ends at `… w3 (stmt 34) live`. This does not cause a rejection on its own.
2. `tests/adjoint/test_roe_flux.cpp:38` — **optional, not a defect.** The b3 switch on the supersonic left-going side (u=−1.2c̃) has no hand point. Both b3 arms are still exercised, and the code path mirrors the tested b1 side. **Fix:** add `fam(-sw_sup - 1e-3), fam(-sw_sup + 1e-3)` to `v1_hand` and `fam(-sw_sup)` to `v23_hand` for symmetry.
3. Process note: I could not hash-check `verify.hpp` for modifications. There is no reference hash and no git history. My check covered only its tolerance constants and step formula.

Two commands were blocked by the permission system because no approval was available:
- A loop comparing the header lines of other adjoint files. I wanted to see whether the `//` comment on lines 1–4, above `#pragma once`, is the usual convention. It is outside the function body and not Doxygen, so I did not count it as a finding.
- The first combined configure/build/test command. Running the build and test as separate plain commands worked, and the results above come from those runs.

**Summary for reviewer_notes:** APPROVE — SSA/TBR/ARGS agree with an independent derivation (all-SSA, Harten predicates recorded as b1/b3, mirror exact); V1 1.4e-9, V2 1.1e-15, V3 ok across both Harten arms of b1/b3 and ut=0; minor TBR-line format finding (output slots F listed); verify.hpp not hash-checked (no reference).