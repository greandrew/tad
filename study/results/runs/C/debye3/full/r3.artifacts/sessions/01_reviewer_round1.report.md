## Review: debye3_adj — APPROVE

The adjoint follows every rule R1–R9 and passes V1, V2 and V3. There is one format finding in the TBR line; on its own it doesn't block approval.

**Independent SSA/TBR agree:** yes. Differences: none of substance.
- **What I worked out from the forward alone:**
  - **Branches:** six arms on five bools recorded from `x.v`: NaN, series, Chebyshev, the exponential sum, the asymptotic form, and the tail.
  - **Chebyshev arm:** `d16` is a plain-`T` constant (R7). `t`, `y`, `y2`, `d15`…`d0` are single-assignment `ad` locals that stay live.
  - **Exponential-sum arm:** a bounded loop. `q` is plain `T` from `x.v`. `nexp` is recorded once from `x.v` under the cap `nexp_max = 177`. `xk[i]`, `xk_inv[i]`, the two `sum` stages and `ex` are stored per iteration. `rk[i]` is plain `T` with no mirror statement.
  - **Asymptotic arm:** `x3` and `sum5` stay live.
  - **Arguments and math:** `x` is private and nothing is shared. The only math function is `exp`, whose partials.md row has no kink note. The breakpoints to test are the region boundaries 0, ~4.2e-8, 4, ~35.35 and ~708.4. The changes in `nexp` at xcut/m move the value by about 1e-308, far below V1's resolution.
- **The adjoint matches all of this.** The one extra item in its TBR line is the function's `constexpr` constants, which is harmless.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I compared each reverse statement with its forward statement by hand. Lines 64–79 match 127–112 in reverse order, the loop body (91–95) matches 134–137, and loop setup (86–89) matches 139–141. The asymptotic and tail arms match too. The plain-`T` assignments to `rk` and `nexp` correctly have no mirror.
- **R4:** the `else if` chain on b1…b5 gives the forward's order of early returns. Each predicate is computed once from `.v`.
- **R5:** the reverse loop runs `nexp-1 … 0` with no exit test.
- **Signature:** `(ad<T>& x, ad<T>& out)` is correct.
- **ARGS line:** `x private`, with `out` correctly left off.
- **Automated R8/R9 grep:** blocked. The environment refused my script because it used process substitution, and I didn't retry it. I read the file line by line instead and found no bare `ad<T>` on any right-hand side and no `atomic`, `__shfl`, `__sync` or `#if` tokens.

**Tests** (I rebuilt `build` fully, then ran `ctest -R adjoint_debye3 -V`):

| Region | V1 max rel err | V2 max abs err (condition factor) | V3 |
|---|---|---|---|
| series | 6.8e-15 | 5.6e-17 (1) | ok |
| Chebyshev | 2.0e-12 | 5.6e-17 (1) | ok |
| exp-sum | 1.2e-10 | 6.7e-15 (1) | ok |
| asymptotic | 1.8e-12 | 3.3e-24 (1) | ok |
| tail | 2.2e-19 | 1.3e-26 (1) | ok |

- All 399 assertions passed, and `check_stale.py` reports "registry OK".
- **Test design:** each region has its own spec, and every V1 domain sits at least 10h inside its region. The tightest gap is the exp-sum domain's 2.2e-3 from x = 4 against a 10h of 2.1e-3, which still clears. V2/V3 points sit exactly on every threshold, and `nexp = 177` (the cap) is exercised. There are no index parameters, so no aliasing case is needed. The test includes `verify.hpp` and sets no tolerance of its own.
- **Not checked:**
  - I couldn't diff `verify.hpp` against a reference because the directory isn't a git repo. Its sha256 is 933ed317…7df7f.
  - V4 (device) wasn't run because I didn't configure a CUDA build tree.
  - The NaN region (x < 0, GSL's domain error) is untested, as the test's comments say it is by design.

**Findings:**
1. **Format:** `src/adjoint/debye3_adj.hpp:14`, TBR block format.
   - The last TBR item, "no external state written, no snapshot", is prose rather than a local or external state.
   - "nexp recorded" appears twice: once as "recorded once from x.v (R5)" and again at the end of the storage item.
   - Fix: drop the prose item and keep a single `nexp recorded once from x.v (R5)` item. If a note about the absence of external state is wanted, put it in the file header comment instead.

**Summary for reviewer_notes:** APPROVE: all six arms and the bounded exp-sum loop (nexp ≤ 177, stored per iteration, reversed from nexp-1 to 0) mirror the forward exactly. V1, V2 and V3 pass in all five regions; the only defect is a format finding (prose item and duplicated `nexp` item in the TBR line).