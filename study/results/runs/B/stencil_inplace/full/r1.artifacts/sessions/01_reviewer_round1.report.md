## Review: stencil_inplace_adj — APPROVE

I recommend APPROVE: the adjoint matches my own derivation, all nine rules pass, and all nine tests pass on the build I ran. The only issue is a format finding on the TBR line (line 13), which doesn't block approval.

**Independent SSA/TBR agree: yes.**
- **Storage:** the grid is updated in place and each sweep depends on the previous one. I expected a snapshot of `u` into `w[0]`, one stored copy of the grid per sweep (`w[K+1][n*n]`, R5), and a single final write `u[k] = +w[K][k]`. The adjoint does exactly this.
- **Values needed in reverse:** every statement is linear, so no stored value is needed to compute a partial. The storage exists only because each local must be assigned once (R1/R5).
- **Constants:** `h2` is a plain `T` and the literal is `T(0.25)` (R7).
- **Arguments:** `u` is in-out, and `west`, `east`, `south`, `north` and `f` are pure inputs. All are private, which matches the ARGS line and the registry's `shared = []`.
- **Math functions:** none (only `+ - *`), so partials.md needs no rows and there are no kinks.
- **Differences:** the writer added identity locals (`uw`/`ue`/`us`/`un`) and recorded bools for the four neighbour choices. Those choices depend only on loop indices, so the bools aren't strictly needed. Both additions are valid single-assignment code and are mirrored exactly, so they aren't findings.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1/R2:** every element of `w`, `uw`/`ue`/`us`/`un` and the bools is assigned once. Inputs are never assigned, and each `u[k]` is written once (line 42). No left-hand side appears on its own right-hand side.
- **R3:** the reverse sweep mirrors the forward sweep in reverse order with identical expression text:
  - it starts with `adj(u[k])` (line 44) and ends with the mirror of the snapshot (line 56);
  - the loops over s, r and c all run backwards;
  - within each cell the order is `w`, then `un`, `us`, `ue`, `uw`, each taking the same recorded bool;
  - every stored value's adjoint is fully collected before it is consumed.
- **R4:** the neighbour choices depend on indices, not values; they are recorded once and never recomputed in the reverse sweep.
- **R5:** `K` and `n` are template parameters, and the grid values are stored per sweep and cell.
- **R6:** `u` appears on a right-hand side only in its snapshot (line 26) and that line's mirror (line 56).
- **R8:** the grep for bare `ad<T>` on a right-hand side found nothing; every copy is written `+x`.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which is correct for an empty `shared` list.
- **Signature:** `<int K, int n, class T>`, with every array parameter kept in place as `ad<T> (&)[N]`. `const` is dropped so the inputs can accumulate, which is correct.

**Tests (run by me):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| `<1,1>` | 1.4e-11 | 5.6e-17 | ok |
| `<2,3>` | 1.9e-11 | 1.4e-16 | ok |
| `<3,4>` | 3.0e-11 | 2.2e-16 | ok |

That is 9/9 test cases and 9720 assertions passed.
- The test includes `verify.hpp` and sets no tolerance of its own. I didn't check that `verify.hpp` itself is unmodified; I only confirmed the test doesn't override anything in it.
- The domain has no constraints to respect.
- Every branch arm is reached through the grid sizes: n=1 takes all four boundary arms, and n=3 and n=4 take corner, edge and interior cells.
- There are no kinks, and no aliasing case is needed because no index is a parameter.

**Findings:**
1. `src/adjoint/stencil_inplace_adj.hpp:13`, TBR line format (doesn't block approval). Two problems:
   - It groups several locals into one item (`uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration` and `bw…bn recorded per iteration`).
   - It ends with a prose item (`every partial is constant (…), so no value is needed at a reverse position`) that names no local or external state.

   **Fix:** give each local its own `;`-separated item (e.g. `uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); …`) and delete the trailing prose item.

**Summary for reviewer_notes:** Independent SSA/TBR agree (per-sweep w storage with R6 snapshot of u, linear partials, all arguments private); R1–R9 clean with an exact mirror; V1 ≤ 3.0e-11, V2 ≤ 2.2e-16, V3 ok on <1,1>, <2,3>, <3,4>; one TBR-line format finding (grouped uw/ue/us/un and bool items plus a trailing prose item at line 13).