## Review: gmm_beta_adj — REJECT

The adjoint gives the right numbers and all tests pass. I'm rejecting it on one explicit rule (R7), plus a minor format finding in the TBR line.

**Independent SSA/TBR agree:** yes. My own SSA before reading the adjoint matched the adjoint's structure exactly:
- `d[j] = x[j] − mu[kD+j]`
- per row, `z[i][0] = exp(q)·d[i]` then `z[i][j+1] = z[i][j] + l·d[j]`
- `sq` and `sumq` accumulated per iteration, then `out = alpha[k] + sumq − T(0.5)·sq`

I had `d[j]` live and `z`, `sq`, `sumq` stored per iteration (R5), with no external state and no snapshots. For ARGS I had alpha, mu, q and l as uniform, x and k as R7, and the registry `shared = []`. The only math function is `exp`, which has a partials.md row with no kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok (see note) · R6 n/a · **R7 FAIL** · R8 ok (the grep matches are all expression right-hand sides, not bare copies) · R9 ok (no forbidden tokens, nothing wrapped in `aad::shared`, which matches the registry)

**Tests (as I ran them):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| D3K2 k=0 | 1.18e-10 | 1.33e-15 | ok |
| D3K2 k=1 | 5.15e-11 | 8.88e-16 | ok |
| D4K3 k=1 | 1.17e-10 | 1.78e-15 | ok |

- 2670 of 2670 assertions passed and `check_stale.py` says the registry is OK.
- The test includes `verify.hpp` and sets no tolerance of its own. The domain [-1, 1] keeps `exp(q)` moderate.
- No kink points are needed. No aliasing case is needed either: `k` only selects rows to read and nothing external is written.
- `verify.hpp` looks untouched, but I couldn't compare it with a reference copy. The filesystem-wide search for one was blocked because it needed approval.
- The R7 finding can't be caught by any test because it doesn't change the numbers.

**Findings:**
1. **src/adjoint/gmm_beta_adj.hpp:22–23 and 43–44 — R7.** `sumq[0] = T(0); sq[0] = T(0);` are `ad<T>` elements holding a constant. Their adjoints are dead: they collect a value and then `adj(sumq[0]) = T(0)` / `adj(sq[0]) = T(0)` throw it away. DESIGN.md §5 R7 says: "Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint."
   - **Fix:** don't start the sums from zero; start them from the first real term. The doc comment requires D ≥ 2, so this is always possible. For example:
     1. Compute all rows of `z` in a first loop.
     2. Write `sq[0] = z[0][0] * z[0][0]; sumq[0] = +q[k * D];`.
     3. Loop `for (int i = 1; i < D; ++i) { sq[i] = sq[i - 1] + z[i][i] * z[i][i]; sumq[i] = sumq[i - 1] + q[k * D + i]; }`.
     4. Write `beta = alpha[k] + sumq[D - 1] - T(0.5) * sq[D - 1];`.
     5. Mirror all of it in the reverse sweep, with arrays sized `[D]`.
2. **src/adjoint/gmm_beta_adj.hpp:11 — TBR format.** The last item, "no external state written, no snapshots", and the aside "each element assigned once" are prose, not locals or external state.
   - **Fix:** `// TBR: d[j] (stmt 1) live; sumq[i] stored per iteration (R5); sq[i] stored per iteration (R5); z[i][j] stored per iteration of the nested loop (R5)`, updated to the new indices after fix 1.

**R5 note (not a finding):** the inner loop's trip count is the outer index `i`, which is not literally a `constexpr`. The full set of iterations is still fixed at compile time and never depends on data, and the reverse loops mirror it exactly, so I accepted it. DESIGN.md §5 could say explicitly that triangular nests like this are allowed.

**Summary for reviewer_notes:** REJECT: the math and the mirror are correct and V1/V2/V3 pass, but lines 22–23/43–44 violate R7 (constant `ad<T>` `sumq[0]`/`sq[0]` with dead adjoints; start the sums from the first term instead), and the TBR line contains prose items.