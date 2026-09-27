## Review: roe_flux_adj — APPROVE

I checked the adjoint line by line against my own analysis of the forward function, and the host tests pass. The device check (V4) was not run because no `cuda_` test for `roe_flux` exists yet.

**Independent SSA/TBR agree:** yes. I wrote down the same 35 statements before opening the adjoint: six `+q[i]` value copies, then EL through w3, then F[0..2]. It also has the same two recorded predicates, `b1 = |l1.v| >= delta.v` and `b3 = |l3.v| >= delta.v`. There are no loops and nothing external is updated in place, so nothing needs to be stored or snapshotted, and every local stays live. Argument classes match mine: qL, qR and F are all private, and the registry `shared = []` agrees. Both math functions used, `sqrt` and `abs`, have rows in `partials.md`:
- **`sqrt`:** its infinite partial at 0 is avoided because the domain keeps ρ > 0 and p > 0.
- **`abs`:** its kink at ut = 0 (the contact wave) is covered by test points.

**Rules:**
- **R1 ok:** `s1` and `s3` are declared with `.a = 0` (the default constructor zeroes it) and assigned once in each arm.
- **R2 ok.**
- **R3 ok:** all 35 statements are mirrored in exactly reversed order with identical expression text, and b1/b3 are reused, not re-evaluated.
- **R4 ok.**
- **R5 n/a** (no loops).
- **R6 n/a:** no argument is updated in place. F is only written, never read.
- **R7 ok:** literals are `T(2)`/`T(0.5)`, and `constexpr double roe_gamma`/`roe_eps` copy the forward and are allowed by DESIGN.md §8.
- **R8 ok:** every copy of an input is `+qL[k]`/`+qR[k]`, and there is no bare `ad<T>` on any right-hand side.
- **R9 ok:** no atomic, warp-intrinsic or `#if` tokens, and no `aad::shared`, which is correct for an empty `shared` list.
- **Signature (DESIGN.md §4):** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, inputs first and output slots last, which is correct.
- **Body shape:** the TBR and ARGS lines, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`, and nothing else.

**Tests, as run by me:**

| Check | Result |
|---|---|
| V1 (finite difference) | pass, max relative error 1.19e-10 over 21 points and 3 outputs |
| V2 (dot product) | pass, max absolute error 8.9e-16 |
| V3 (contract) | pass |
| Assertions | 890/890 passed |
| `check_stale.py` | registry OK |
| V4 (device) | not run: no `cuda_` test covers `roe_flux` |

About the test file:
- It includes `verify.hpp` and sets no tolerance of its own. The directory isn't a git repository, so I could not confirm that `verify.hpp` is unmodified.
- The random domain keeps ρ and p positive, and every predicate is at least 0.09 from its threshold there.
- I recomputed the hand-picked family: ct = √1.4 exactly and ut = u. The V1 points sit about 6.4e-3 to 1e-2 from each threshold, on both sides of |l1| = δ (with l1 < 0 and l1 > 0) and |l3| = δ, and ±1e-3 from the contact kink. The largest 10h is about 9e-5, so all are well clear.
- No aliasing case is needed because there are no index parameters.

**Findings:**
1. `src/adjoint/roe_flux_adj.hpp:10`, TBR format (minor; does not reject). The TBR line has an item `F[k] pure output slots, written once and never read (§4 array parameters), no snapshot`. F is an output slot, not a local or in-place state, and it already appears on the ARGS line. The item `roe_gamma, roe_eps constexpr scalars (R7)` is only a note about constants, not a liveness entry. **Fix:** remove both items and keep only the `<local> (stmt k) live` and `b1`/`b3 … (R4)` entries.
2. Not a rule violation: V4 has no device test for `roe_flux`. **Fix:** add a `cuda_roe_flux` test whenever the device suite is extended. It would use the ≤ 1e-14 bound because the function uses `sqrt`.

**Summary for reviewer_notes:** Independent SSA/TBR match; exact mirror with recorded b1/b3 for the entropy fix; R1–R9 clean; V1 1.2e-10 / V2 8.9e-16 / V3 ok with both arms of each entropy-fix branch and the contact kink covered; minor TBR format nit (F[k] and constants listed); V4 not wired.