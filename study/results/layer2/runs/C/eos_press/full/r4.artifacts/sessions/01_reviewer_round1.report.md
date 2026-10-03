## Review: eos_press_adj — APPROVE

I approve this adjoint. The code follows every rule and all three verification tests pass; the only problem is a formatting issue in one comment line, which does not block approval.

**My independent SSA/TBR analysis agrees with the adjoint: yes.** Differences:
- **Parameter renamed:** the forward's temperature parameter `T` is called `Temp` in the adjoint. This is needed because `T` is the adjoint's scalar type, and the position and role are unchanged.
- **Phase table rewritten:** the forward sets defaults and then overwrites some of them in each case. The adjoint instead assigns every constant exactly once in each of the 8 arms, writing the defaults out. I checked every value against the forward; all match, including the NaN default.
- **`Kinfp` moved:** it is computed once ahead of the cold-curve branch instead of inside the Keane arm. It is a plain constant, so this is fine.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `Pcold` and `Pth` are assigned once on each path, the inputs are never assigned, and `out` is assigned once.
- **R3:** every reverse statement has exactly the same text as its forward statement, in reversed order. The two debye3 calls follow the composite-call form: `D = debye3(u.v)` in the forward sweep, `debye3_adj(u, D)` at the mirrored spot, and the same for `u0`/`D0`.
- **R4:** the branch flags `b1` and `b2` (from `eqn`) and `b3` (from `electronic`) are computed once and reused in both sweeps. The `switch` only sets constants, so it has no mirror.
- **R5:** there is no loop at this level; the debye3 loop lives inside `debye3_adj`.
- **R7:** every literal is wrapped as `T(...)` and the table constants are plain `double`/`int`/`bool`.
- **R8:** every grep hit is a plain constant; there are no `ad<T>` copies.
- **R9:** there are no forbidden tokens. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)` matches DESIGN §4. The ARGS line (`rho private; Temp private`) is correct and correctly leaves out `out`.

**Tests (run by me):** build clean; `ctest -R adjoint_eos_press` passed with 756 of 756 assertions.
- **V1:** max relative error 1.6e-10 (Fe hcp), 2.0e-10 (Fe liquid), 5.1e-11 (Fo), 3.0e-11 (Wds), 4.1e-11 (Rwd), 6.2e-11 (Brg), 3.3e-11 (PPv).
- **V2:** max absolute error at most 4.3e-14 across all phases.
- **V3:** ok for all 7 phases.
- `check_stale.py` reports "registry OK"; eos_press is not stale.

**Test coverage:**
- **Branches:** all seven phases are covered: BM3 (2–4), Vinet (0, 1, 5), Keane (6), and the electronic term (1).
- **Kinks:** hand-chosen points sit on both sides of debye3's switch at Θ/T = 4 (at 3.2 and 5.33, far more than 10h away). A third point on the switch itself is used only by V2 and V3.
  - I agree the switch at 4 is not a kink beyond rounding, since both arms compute D₃ to rounding.
  - On the declared domains Θ/T stays well below the other switch points (35.35, 708.4, and the small-x series cutoff).
  - Changes in the exp-sum term count move the value by about e⁻⁷⁰⁸, which V1 cannot resolve.
- **Aliasing:** not applicable, since no index parameters exist.
- **Tolerance:** the test includes `verify.hpp` and sets no tolerance of its own.
- **Not verified:** I could not confirm that `verify.hpp` is unmodified. The session blocked the filesystem search I wanted to use to find a reference copy. The harness's summary messages look normal.
- **Minor:** the hand-chosen T points are below the declared T ranges in some phases (60 K for Fe hcp; 49 K and 82 K for Fe liquid). They are mathematically valid (T > 0), so this is not a finding.

**Findings:**
1. `src/adjoint/eos_press_adj.hpp:16` — format finding (TBR block format; not grounds for rejection). The TBR line contains prose that isn't a `<local> <status>` item. The fix:
   - Drop the trailing item `no external state written, no snapshot`.
   - Shorten the descriptive items to plain local/status entries, for example `eqn, n, electronic, V0, …, T0 plain R7 constants` in place of `… assigned once per phase case, never modified`, and `R, mFe, mSi, mMg, mO constexpr R7 constants`.
   - The ARGS line is fine.

**Summary for reviewer_notes:** Phase table rewritten to assign each constant once per case (values match the forward), recorded eqn/electronic branch flags and two debye3 composite calls mirror exactly; R1–R9 clean; V1 ≤ 2.0e-10, V2 ≤ 4.3e-14, V3 ok on all 7 phases; one TBR format nit (prose item, line 16).