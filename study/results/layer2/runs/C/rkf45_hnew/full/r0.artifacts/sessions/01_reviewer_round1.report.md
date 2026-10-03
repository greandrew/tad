## Review: rkf45_hnew_adj — APPROVE

I approve it: all nine rules hold, V1–V3 pass, and there is one minor format finding. One caveat: the configure-and-build commands were blocked, so I ran the existing `build/` binary without rebuilding it. Its messages match the current test file's line numbers, but I can't prove it was built from the current adjoint file. Rebuilding and re-running `adjoint_rkf45_hnew` before recording `verified` would close that gap.

**Independent SSA/TBR agree:** yes. My step-1 analysis matches the adjoint:
- **Locals:** `D0..D2`, `r0..r2`, `rmax`, and one `r` per arm, each assigned once per path.
- **Recorded branches:** `b1 = rmax.v > T(1.1)` and `b2 = rmax.v < T(0.5)`. `b2` is recorded up front but only used when `b1` is false, which is equivalent because the two regions can't overlap.
- **TBR:** every local stays live through SSA; there are no loops, no external state and no snapshots.
- **ARGS:** `h`, `y` and `err` are private. `eps_rel` is R7 and gets no accumulation. `out` is correctly not listed.
- **Signature (§4):** `(ad<T>& h, ad<T> (&y)[3], ad<T> (&err)[3], T eps_rel, ad<T>& out)`, which is correct.
- **Math functions:** `abs`, `max` (including the scalar-left form), `min`, `pow(u,c)`, `/`, `*`, `+`. All have rows in partials.md.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok (`shared = []`, nothing wrapped)
- **R3:** the reverse sweep mirrors lines 20–37 textually and in reverse order, including the `if / else if / else` chain on the same `b1`/`b2`.
- **R7:** the `constexpr double` and `int` locals are allowed by §8 and are only read through `T(...)`.

**Tests:** I ran them with `ctest -R adjoint_rkf45_hnew -V`: 1549 of 1549 assertions passed.
- **V1:** 61 points across 6 cases. The largest relative error was 1.3e-9, against a 1e-6 limit.
- **V2:** passed in every case (largest absolute error 9.5e-7, in the tight-`eps_rel` case, which has large gradients).
- **V3:** ok in all 6 cases.
- **Test file:** it includes `verify.hpp`, whose tolerances match DESIGN §9, and declares no tolerance of its own.
- **Kink coverage:**
  - Every random domain stays inside one region.
  - Hand V1 points sit 1–3 % either side of: the thresholds 1.1 and 0.5, the 0.2 clip (`rmax ≈ 1845`), the clip at 5 (`rmax ≈ 3.4e-5`), and near-ties between the `r_i`.
  - V2/V3 cover exact thresholds found by ulp search, exact ties, `y_i = 0`, `err_i = 0`, and all errors zero (`rmax = DBL_MIN`).
  - No aliasing case is needed because no indices are parameters.

**Findings:**
1. `src/adjoint/rkf45_hnew_adj.hpp:13` — TBR format finding (§9 / skill "TBR block"). The last `;` item, "no external state written, no snapshot", is prose rather than a local or external state. **Fix:** delete that item; the rest of the line stays as it is. This doesn't block approval on its own.

**Note (not a rule violation, forward-level):** when `S = float`, `S(dbl_min)` rounds to 0. So all-zero `err` gives `rmax = 0`, and inside the adjoint's inc arm that multiplies 0 by infinity, which makes the gradient NaN. The double path is unaffected. This matters for any float device (V4) work on `rkf45_hnew`, including its callers `evolve_step` and `integrate_layer`.

**Summary for reviewer_notes:** APPROVE. The SSA/mirror/branch chain matches an independent derivation and R1–R9 are clean; V1/V2/V3 pass (V1 at most 1.3e-9) with kink and threshold coverage on both sides of every clip. There is one TBR format nit (a prose item on line 13), and the float all-zero-`err` case gives NaN because `DBL_MIN` rounds to 0 in float.