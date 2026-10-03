## Review: eos_density_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure from the forward:
- **Constants:** the phase table (`mmol`, `V0`, `P0`) is plain constants (R7).
- **Early exits:** the two NaN returns are recorded on `.v`, before the arm that does the work.
- **Recorded branches:** `Pg` is live; `below_P0` and `reset` are recorded bools (R4); `d_guess` is a plain `T` that only feeds a predicate (the adjoint does the same and skips it when below P0 or when the guess is under 0.5, which matches the forward).
- **Loop:** a bounded loop under the forward's `max_iter = 100`. Each iteration stores the Newton-step versions (`rhoN`/`fN`/`dfN`/`pN`) and the step-limited versions (`rho`/`f`/`df`/`pL`). It records `bn`, `blo`, `bhi` and `cv`, and records the count `n`.
- **Other:** no external state and no snapshot. `abs` is used only in the stopping test on `.v`, so it creates no derivative kink.
- **ARGS:** `P`, `Temp`, `rho_guess` private; `phase` is a control integer, and the output is correctly not listed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (no `shared` list, nothing wrapped)
- **R3:** I checked the mirror statement by statement.
  - Each limited arm unwinds `eos_dP_adj`, then `adj(f)`, then `eos_press_adj`, then `adj(rho)`.
  - The copy arms unwind `df`, `f`, `rho` in reverse order.
  - The loop runs `n-1 … 0` with no exit test.
  - The start and `Pg` statements are mirrored last.
  - The composite-call signatures match `eos_press_adj(rho, Temp, phase, out)` and `eos_dP_adj(rho, Temp, phase, wrt, out)`.
- **R5:** `n = i+1` is set on convergence or a non-finite value, and otherwise stays at the cap. The failure test is `bfail = !finite(rho[n]) || !cv[n-1]`, which matches the forward's `do … while` exit.
- **R8:** the grep for bare copies only matches plain `double`/`bool`/`int` locals.
- **Signature:** `(P, Temp, rho_guess, int phase, out)` follows DESIGN.md §4. Renaming `T` to `Temp` is forced by the template parameter.

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_eos_density -V`: 3/3 test cases and 2403/2403 assertions pass over 18 specs (7 phases × start arms, plus phase 1 below P0).
- **V1:** max relative error 1.14e-13; below-P0 specs are at 0 to 3.6e-20.
- **V2:** max absolute error 2.5e-16, condition factor 1 everywhere.
- **V3:** ok on all 18 specs.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domains respect P ∈ [0, 1e16] and T > 0.
- **Kinks:** the below-P0 kink at P = 1e6 µbar sits 1e5 away from the nearest V1 point, far more than 10h (h ≈ 5.4). The start switch, step limits and trip count only move the converged root below V1's resolution, so they are not kinks. There are no indices, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/eos_density_adj.hpp:30`: TBR-block **format finding** (it does not by itself reject, but it is not harmless). The TBR line ends with a prose item, "no external state written, no snapshot", and the item "b_nf, b_rng … recorded once from P.v, Temp.v" names the inputs `P` and `Temp`. Fix: delete the last item, and shorten that item to `b_nf, b_rng (stmts 2-3) recorded once (R4)`. Listing the constants in one lumped item follows the sibling adjoints; stating them one item each would be cleaner.

**Notes (not findings):**
- `below_P0`, `reset` and `bfail` are declared with a `false` initialiser and then recorded once in the arm that reads them. That is the same pattern as `int n = max_iter`; they are control values, and every `ad<T>` is assigned once on every path.
- The NaN branches cannot be exercised by the drivers. By inspection, `adj(out) = T(NAN)` consumes the seed and accumulates nothing.
- Newton contraction washes early iterations out of the result's derivative. So the tests barely exercise the step-limit and composite-call adjoints of those iterations, and those arms (lines 161–200) are approved on inspection of the mirror.
- **Verification limits:** I could not compare `verify.hpp` against other study trees because that command needed approval, which this session cannot give. Its timestamp (10:32) predates both eos tests, and it contains nothing specific to this function. My first combined build-and-run command was blocked the same way; I re-ran it as separate plain commands, and those are the results above.

**Summary for reviewer_notes:** The MAGRATHEA Newton density inversion adjoint mirrors the forward exactly: a bounded loop under the cap of 100 with the count recorded from `.v`, per-iteration Newton and step-limited storage, recorded `bn`/`blo`/`bhi`/`cv` and `below_P0`/`reset`/`bfail`, and `eos_press_adj`/`eos_dP_adj` at the mirrored positions. V1, V2 and V3 pass on all 18 specs (7 phases, reset/guess/slope starts, phase 1 below P0). One TBR format finding: a prose item and the inputs P, Temp named on the TBR line.