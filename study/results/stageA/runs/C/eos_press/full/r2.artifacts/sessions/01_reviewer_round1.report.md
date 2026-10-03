## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived this from the forward alone:
- **SSA:** `V`, `eta`, `Pcold` (3 arms), `x`, `xb`, `gamma`, `Theta`, `thT = Theta/T`, `DT = debye3(thT.v)`, `Eth`, `thT0 = Theta/T0`, `DT0 = debye3(thT0.v)`, `Eth0`, `Pth` (2 arms), `out`.
- **Liveness:** every local is live. There is no loop in this body, no external state and nothing that needs a snapshot.
- **ARGS:** `rho private; T private`. `phase` is an int and `out` is seeded, so neither is listed.
- **Math:** `/ * + -`, `pow(u,c)`, `exp`, `log` and the verified composite `debye3` are all in `partials.md`. Their domain needs η, x > 0, which ρ > 0 guarantees.
- **Kinks:** only `debye3`'s region boundaries matter, at 4, ≈35.35 and ≈708.4. They apply to both Theta/T and Theta/T0; the second depends on ρ.

The adjoint's TBR and ARGS lines match all of this. The TBR line also lists the R7 constants and b1–b3; those are locals, so that's allowed.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok (`shared = []`, nothing wrapped)
- **R3:** each of the 15 statements has the same text in both sweeps, in exactly reversed order. The two `debye3_adj(thT0, DT0)` / `debye3_adj(thT, DT)` calls sit at the mirrored positions.
- **R1:** the switch writes every phase constant (and every forward default) exactly once in each arm. I checked each arm's values against the forward, and they match. The switch holds no `ad<T>` statements, so it needs no mirror.
- **R4:** the branches use `b1`, `b2`, `b3`, recorded once from R7 ints and never re-evaluated.
- **R7:** the phase constants stay `double`, as in the forward, and are wrapped `T(...)` wherever used. That keeps the `float` path the same as the forward's. `Kinfp` is moved to the top so it is computed on every path; it is only a constant and changes nothing.
- **R8:** the grep hits are all plain `double`, `int` or `bool` assignments. No `ad<T>` object is copied.
- **R9:** no atomic, warp-intrinsic or `#if` tokens.
- **Signature:** matches DESIGN.md §4. The forward's `T` is renamed `Temp` because `T` is the template parameter.

**Tests (as run by me):** `ctest -R adjoint_eos_press` passed: 3 test cases, 854 assertions.
- **V1:** worst relative error per phase between 1.9e-11 (Rwd) and 2.4e-10 (Fe hcp), over 11–13 points per phase.
- **V2:** worst absolute error ≤ 3.6e-14, condition factor 1.
- **V3:** ok for all 7 phases.
- **Coverage:** all 7 phases; the BM3, Vinet and Keane cold curves and the electronic term; Theta/T in the Chebyshev, exp-sum and asymptotic regions of `debye3`; Theta/T0 on both sides of 4 (Brg at ρ 4.0 and 5.5).
- **Kink distance:** my arithmetic spot-checks show the hand-chosen V1 points are ≥ 10h from each kink (e.g. Fe hcp at T = 5 against the kink at T ≈ 12.65).
- **Aliasing:** not applicable, since no argument is an index.
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own.

**Two checks I couldn't do** (both are about process, not the adjoint):
1. `cmake` configure and build were denied because this session can't grant approval. So I ran the binary already in `build/`. Its V1 point counts (5, 4, 4, 3, 3, 4, 4 hand-chosen points plus 8 random each) match the current test file, which strongly suggests it isn't stale. I couldn't confirm that from a fresh build.
2. Comparing the hash of `verify.hpp` against the other study trees was also denied. I only confirmed that the test includes it unchanged and adds no tolerance.

**Findings:** none.

**Summary for reviewer_notes:** Phase-table switch keeps R7 `double` constants, assigned once per arm and matching the forward; the 3-arm cold curve and electronic branch use recorded b1–b3; the two debye3 composite calls are mirrored in exact reverse with identical text; V1/V2/V3 pass on all 7 phases, with Theta/T in every debye3 region and Theta/T0 on both sides of 4 (run from the existing build tree; rebuild was denied).