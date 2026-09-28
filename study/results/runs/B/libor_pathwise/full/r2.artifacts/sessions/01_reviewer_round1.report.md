## Review: libor_pathwise_adj — APPROVE

The adjoint is correct and passes V1, V2 and V3 at all three test sizes. The one finding is a format issue in the TBR comment line; it does not block approval.

**Independent SSA/TBR agree:** yes, no differences.
- **SSA:** I derived the same structure before opening the adjoint:
  - the rate array is renamed per step as `L[n][i]`;
  - drift sums `sum[n][i+1]` start from `T(0)`;
  - `v[n][i] = +lam[...]` is a value copy;
  - `B`, `V[k][·]`, `payoff[k]` and `disc[n]` are chains;
  - `b[k]` records the `V > 0` test from `.v`;
  - `out = disc[Nmat] * payoff[15]`.
- **Frozen rates:** they are read at the right SSA positions: `L[n][n]` for the discount, `L[Nmat][j]` for the payoff, and `L[n][i]` (i > n) for the drift and update. None of them is read before it is assigned.
- **Constants:** `delta`, `sqh`, `len[k]` and `strike[k]` are plain R7 constants.
- **Arguments:** L0 and lam are uniform (every path reads the same values); Z is R7 and not listed. This matches the adjoint's ARGS line.
- **Math:** `sqrt` is only applied to the constant `delta`, so it has no domain issue. `exp` has none either.
- **Kinks:** the 15 exercise tests `V_k > 0` are the only ones.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok (fixed loops), R6 n/a, R7 ok, R8 ok, R9 ok.
- **R3:** every reverse statement's expression matches its forward statement exactly (lines 43/88, 44/87, 49/82, 57/76, 60/74, 64/70, 66/68). Order is correctly reversed at the top level, inside the k loop and inside the per-step loop (L, then sum, then v).
- **R5:** the `sum[0]`-style starts from `T(0)` follow the same pattern as `debye3` and `gmm_beta`, so I don't count them as an R7 dead adjoint.
- **R8:** the grep only matched expressions and `+x` copies.
- **R9:** no atomic, shuffle, sync or `#if` tokens. The registry's `shared` list is empty and nothing is wrapped.
- **Signature:** `(ad<T>(&)[Nmat+40], ad<T>(&)[Nmat+39], const T(&)[Nmat], ad<T>& out)` follows DESIGN §4.

**Test:**
- It includes `verify.hpp` and states no tolerance of its own. The directory isn't a git repo, so I couldn't diff `verify.hpp` against the original, but its output lines are the standard harness messages.
- Domains are L0 ∈ [0.03, 0.07] and lam ∈ [0.1, 0.3], which keep `1 + δL` away from 0.
- The kink is covered: V2/V3 include a point sitting exactly on it (lam = 0, L0 = 0.05, so the five strike-0.05 swaptions tie at V_k = 0). V1 points claim min|V_k| ≥ 7.8e-5, far beyond the 10h distance (about 4e-6 for L0 and 2e-5 for lam); V1 passing at 1e-13 supports that claim.
- No aliasing case is needed because no index is a parameter.

**Tests as I ran them:**

| Case | V1 max rel err | V2 max abs err (condition factor 1) | V3 |
|---|---|---|---|
| Nmat = 1 | 4.9e-14 | 2.2e-15 | ok |
| Nmat = 8 | 6.9e-14 | 2.0e-15 | ok |
| Nmat = 40 | 1.7e-13 | 1.3e-15 | ok |

- doctest reported 10852 of 10852 assertions passed, and `check_stale.py` reports "registry OK".
- V4 was not run because no CUDA build tree is configured here.

**Findings:**
1. `src/adjoint/libor_pathwise_adj.hpp:18` — format finding (TBR block), not blocking. The TBR line has two problems:
   - The first item, "delta, sqh, len[k], strike[k] R7 plain constants", packs four locals into one item instead of one item each.
   - The last item, "no external state written, no snapshot", is prose rather than a local or external state.

   Fix: split the first item into one `;`-separated item per local and drop the prose item.

**Summary for reviewer_notes:** Independent SSA/TBR agrees, R1–R9 clean, and V1/V2/V3 pass for Nmat 1/8/40 (V1 ≤ 1.7e-13, V2 ≤ 2.2e-15); the TBR line needs a format fix (items should be split, prose item dropped), and V4 was not run because there is no CUDA tree.