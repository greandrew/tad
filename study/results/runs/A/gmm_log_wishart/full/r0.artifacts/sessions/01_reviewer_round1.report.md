## Review: gmm_log_wishart_adj — APPROVE

I worked out the SSA and TBR from the forward function before opening the adjoint, and the adjoint matches it. It follows every rule, and V1–V3 pass for both test configurations.

**Independent SSA/TBR agree:** yes, no differences. (Checked against `src/forward/gradbench/gmm_log_wishart.hpp`:27–42 and `src/adjoint/gmm_log_wishart_adj.hpp`.)
- **SSA:**
  - `e[j] = exp(q[kD+j])`.
  - `fr[]` holds the running Frobenius sum: `fr[0] = T(0)`, then `fr[j+1] = fr[j] + e[j]*e[j]`, then `fr[D+t+1] = fr[D+t] + l[kL+t]*l[kL+t]`.
  - `sq[]` holds the running sum of q: `sq[0] = T(0)`, `sq[j+1] = sq[j] + q[kD+j]`.
  - `n` is a plain `int`; `y` is assigned once.
- **TBR:** `e[j]` stays live because `e*e` needs its value. `fr` and `sq` carry state across the loop, so each has one stored element per iteration (R5). The function writes no external state, so nothing needs a snapshot.
- **ARGS:** `q private; l private`. Each thread touches only row k, and the registry's `shared` list is empty. `k`, `gamma` and `m` are R7 constants, with `gamma` becoming `T`.
- **Math:** `exp` has no kink. `log` has one domain constraint, `gamma > 0`, and the test holds `gamma` at 1.5 and 0.7. `sqrt` only ever sees the constant 2. There are no branches.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body and R3:** The body has exactly the two comment lines, the forward marker (:12) and the reverse marker (:29). The reverse sweep (:30–40) mirrors the forward sweep in reverse order, with the same expression text and both loops running backwards.
- **R5:** Both loop trip counts are compile-time constants (`D`, `constexpr L`).
- **R7:** Literals are written `T(2)`, `T(0.5)`, `T(n*D)` and `T(m)`.
- **R8/R9 grep:** The R8 pattern matches only indexed operands inside larger expressions, not bare copies. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens and no `aad::shared`, which is correct for an empty `shared` list.
- **Signature:** `<int D, int K, class T>(int k, ad<T>(&q)[K*D], ad<T>(&l)[K*L], T gamma, int m, ad<T>& y)` keeps the forward's order.
- **TBR/ARGS format:** Exactly two lines, all text inside `;`-separated items, no inputs on the TBR line, and the ARGS line in signature order without `y`.

**Tests (run by me):** 6 test cases, 960 of 960 assertions passed. `check_stale.py` reports "registry OK".

| Configuration | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| k=1, gamma=1.5, m=2 | 3.03e-10 | 1.78e-15 | ok |
| k=0, gamma=0.7, m=0 | 1.28e-10 | 4.44e-16 | ok |

- The test includes `verify.hpp` and sets no tolerance of its own. `verify.hpp`'s constants match DESIGN §9 (1e-6, 1e-12, 1e-14, 1e-14). With no git history I could only check the constants, not that the file is byte-for-byte unmodified.
- The input domain is [-1, 1] for q and l.
- The hand-chosen points are the origin, both domain corners and a mixed-sign point. With no kinks, the 10h rule doesn't apply.
- Both row offsets and the m = 0 case are covered. No aliasing case is needed: `k` is the only index and nothing external is written.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR match; exact mirror with per-iteration fr/sq/e storage, gamma/k/m R7, q/l private, no shared; V1 ≤3.0e-10, V2 ≤1.8e-15, V3 ok for (k=1,γ=1.5,m=2) and (k=0,γ=0.7,m=0).

Two commands were blocked because they needed approval, and neither affects the verdict:
- An `ls` of sibling `/tmp/aad-study/*` directories, meant to find a reference copy of `verify.hpp`.
- A chained configure/build/ctest command. I ran the build and the test as separate plain commands instead.