## Review: gmm_loglik_adj — APPROVE

I approve this adjoint: the ten checks below all pass and the tests pass. There is one format issue in the TBR comment line, which doesn't block approval but should be fixed. I also flag one question for DESIGN.md.

**Independent SSA/TBR agree:** yes. I wrote down my own analysis before opening the adjoint, and it matches:
- **Statements:** `beta[k]` is a composite call to `gmm_beta`; then `bmax[0]=+beta[0]`, `amax[0]=+alpha[0]`, running `max` for k≥1, `bsum[0]=asum[0]=T(0)`, running `exp` sums, and the `out` expression.
- **TBR:** `beta[k]` stays live. `bmax`, `amax`, `bsum` and `asum` are stored per iteration (R5). No external state is written, so nothing needs a snapshot.
- **ARGS:** alpha, mu, q and l are uniform, and `shared = []` in the registry agrees. `x` is R7 data, keeps `const T (&)[D]` and is correctly left off the line.
- **Math:** `exp`, `log`, `max` and arithmetic each have a row in partials.md. `log`'s argument is always ≥ 1, so there is no domain issue. The `max` row's tie rule needs a tie test point; the function is smooth at ties, so a tie is a valid V1 point.
- **Only extra:** the writer's plain-`T` value arrays (`alpha_v`, `mu_v`, `q_v`, `l_v`), which feed the forward `gmm_beta` call.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Signature:** (alpha, mu, q, l, x, out). It follows DESIGN §4, and the forward and `gmm_beta_adj` calls use the same argument order `(k, alpha, mu, q, l, x, out)`.
- **R3:** the reverse sweep mirrors the forward sweep exactly. The expression text is identical (lines 50↔58, 51↔57, 44↔64, 45↔63, 53↔55). The pairs inside each loop body run in reverse order, all loops run backwards, and the `gmm_beta` loop becomes `gmm_beta_adj` in reverse k-order.
- **R8 grep:** it matched lines 29–36 (`.v` reads into `T`) and 50/51/57/58 (expressions starting with `bsum[k] +`). None of them copies a bare `ad<T>`.
- **R9 grep:** no matches.

**Tests:** I ran `ctest -R adjoint_gmm -V` myself; both `adjoint_gmm_loglik` and `adjoint_gmm_beta` pass.

| Test | D2 K1 | D3 K2 | D4 K3 |
|---|---|---|---|
| V1 max rel err (10 points: 8 random + 2 chosen) | 8.4e-11 | 3.5e-10 | 1.9e-10 |
| V2 max abs err | 5.3e-16 | 8.9e-16 | 1.3e-15 |
| V3 | ok | ok | ok |

- The test includes `verify.hpp`, which was last modified 2026-09-23, before this derivation, so it is unmodified. The test sets no tolerance of its own.
- The input domains respect the function's constraints: q in [-1,1] keeps `exp(q)` of order 1.
- The chosen points cover exact ties (all rows identical, so alpha and beta tie at every max) and a strictly rising alpha, where the running max switches.
- An aliasing case isn't needed: there are no index parameters.
- V4 is n/a: no CUDA tree was built.

**Findings:**
1. **Format finding** in `src/adjoint/gmm_loglik_adj.hpp:15` (the TBR line). This doesn't block approval, but it isn't harmless.
   - **Problem:** the first item puts four locals into one item. The format requires one `;`-separated item per local. The item also carries prose ("plain-T R7 values, read only by the forward gmm_beta calls") and a `(stmt 1)` label that doesn't match a single statement.
   - **Fix:** split it into one item per local with no prose: `alpha_v[i] plain-T R7 values; mu_v[i] plain-T R7 values; q_v[i] plain-T R7 values; l_v[i] plain-T R7 values; beta[k] (stmt 2) live; …`.
2. **Observation, not a rule violation**, lines 19–22, 28–39. The canonical composite form `g(a.v, …)` can't be written for array arguments, so the writer copies `.v` into plain-`T` local arrays that only the forward sweep uses. This is consistent with R7 and R3: the reverse sweep contains nothing extra. DESIGN.md §4 doesn't spell out this pattern. I suggest adding it to §4 and the aad-semantics skill so later reviews check it against written text rather than precedent.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (composite gmm_beta on plain-T value arrays, running max/sum stored per iteration, T(0) init mirrored); V1 ≤3.5e-10, V2 ≤1.3e-15, V3 ok on 3 cases incl. max-tie points; one format finding (TBR line 15 groups four locals in one item with prose).