## Review: gmm_loglik_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before reading the adjoint, I worked out the following from the forward function alone:
- **SSA:**
  - `beta[k]` is a composite call to `gmm_beta` for each k.
  - The max chains are `bm[0] = +beta[0]`, `am[0] = +alpha[0]`, then `bm[k] = max(bm[k-1], beta[k])` and `am[k] = max(am[k-1], alpha[k])` for k = 1…K−1.
  - The sums start at `bs[0] = as[0] = T(0)`, then `bs[k+1] = bs[k] + exp(beta[k] − bm[K−1])` and `as[k+1] = as[k] + exp(alpha[k] − am[K−1])`.
  - One return statement with the constant `T(0.5*D*log 2π)`.
- **TBR:** `beta`, `bm`, `am`, `bs` and `as` are stored per iteration (R5). No external state is written, so nothing needs a snapshot.
- **ARGS:** `alpha`, `mu`, `q` and `l` are uniform, since every data point reads the same mixture parameters. `x` is data (R7) and gets no accumulation. The scalar output is not listed.
- **Math functions:**
  - `max`: needs a tie point, where the first argument wins.
  - `exp`: no domain issue.
  - `log`: no domain issue, because each sum is ≥ 1.

The adjoint agrees on every point. Its plain-`T` value views `alpha_v`, `mu_v`, `q_v`, `l_v` are how it passes `g(a.v, …)` to an array-taking callee. They are forward-only non-differentiated locals, the same as `constexpr int L` and recorded bools, so they correctly have no mirror.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every array element is assigned once; `out` is assigned once; inputs are never assigned.
- **R3:** each loop runs backwards with its body in reverse order (`asum` before `bsum`, `amax` before `bmax`). `adj(asum[0])` / `adj(bsum[0])` and `adj(amax[0])` / `adj(bmax[0])` are mirrored in reverse order. `gmm_beta_adj<D,K>(k, alpha, mu, q, l, x, beta[k])` matches the callee's signature and runs after all adjoints for `beta[k]` have been collected.
- **R4:** the only branches are library `aad::max` calls, which need no recorded bool.
- **R5:** the trip count is the template parameter `K`.
- **R6:** nothing external is written.
- **R7:** constants are `T(0)` and `T(0.5 * D * 1.8378770664093453)`; `x` is `const T(&)[D]`.
- **R8:** the only value copies are `+beta[0]` and `+alpha[0]`.
- **R9:** the registry's `shared` list is `[]`, nothing is wrapped, and there are no device tokens.
- **Signature (§4):** matches.
- **Body shape:** matches (TBR/ARGS lines, forward marker, reverse marker, nothing else).

**Tests (run by me after a full rebuild, `ctest -R adjoint_gmm_loglik`):**
- **V1:** max relative error 3.54e-10 (D3 K2, 9 points) and 1.88e-10 (D4 K3, 9 points).
- **V2:** max absolute error 8.9e-16 and 1.3e-15.
- **V3:** ok for both cases.
- **Overall:** 1965/1965 assertions pass.
- **Harness and domain:** the test includes `verify.hpp`, whose tolerances match §9 (1e-6 / 1e-12 / 1e-14), and states no tolerance of its own. The domain is fine: nothing is constrained.
- **Tie points:**
  - The exact tie (all rows equal) is in V2/V3.
  - The near tie (gap 0.01, well over 10h ≈ 1e-4) is in V1.
  - The function is actually smooth at these ties because the max shift cancels, so V1 is safe either way.
- **Aliasing:** no aliasing case is needed, because no index is a parameter.

**Findings:**
1. `src/adjoint/gmm_loglik_adj.hpp:14` — TBR format finding (it does not reject on its own).
   - (a) The trailing item "no external state written, no snapshot" is prose, not a local or external state. The same finding was made on `gmm_beta_adj`.
   - (b) The first item puts four locals (`alpha_v, mu_v, q_v, l_v`) into one item, but the format requires one `;`-separated item per local.
   - Fix: `// TBR: alpha_v forward-only value view (R7); mu_v forward-only value view (R7); q_v forward-only value view (R7); l_v forward-only value view (R7); beta[k] stored per component (R5); bmax[k] stored per iteration (R5); amax[k] stored per iteration (R5); bsum[k] stored per iteration (R5); asum[k] stored per iteration (R5)`. Dropping the four value-view items is also fine.
2. A note, not a finding: DESIGN §4 doesn't yet spell out how an array argument is passed by value (the `.v` array) in a composite forward call. The approach here fits R7, but §4 and the aad-semantics composite form should record it so the next composite with array arguments is checked against the same text.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (composite gmm_beta via plain-T value views, max/sum loops mirrored, T(0) inits mirrored); V1 ≤3.6e-10, V2 ≤1.4e-15, V3 ok on 2 cases incl. exact and near max ties; one TBR-line format finding (grouped item + trailing prose at line 14).