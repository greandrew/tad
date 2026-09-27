## Review: rkf45_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** I wrote my own SSA before opening the adjoint, and the adjoint matches it:
- **Carried guess:** renamed `g0 … g6`. Each `if (magrathea_finite(rho_k)) g = rho_k;` becomes a recorded bool `b2 … b7`, with arms `+rho_k` / `+g_prev`.
- **Stage arguments:** `x2 … x7 = t + a·h` are SSA locals.
- **Stage states:** the `yt_k[i]` loops run over independent elements, so they need no storage. They are mirrored `2 … 0`.
- **Outputs:** `y1[i]` is written once and then read as the input to the stage-7 call. The seed plus stage 7's accumulation reach `adj(y1[i])` correctly.
- **`err`:** plain `T` from `.v`, computed with the same expression order as `aad::value(...)`, with no reverse statement.
- **Snapshots:** none needed, and none present.
- **ARGS line:** `t, h, y, k1, Mtot, rho_guess, y1, dydt_out` all private, in signature order. It correctly leaves out `err` (not differentiated) and the scalar return. This matches the registry (`shared = []`).
- **Math:** only `+`/`*` in this body. `pow` and the EOS partials are inside `hydro_rhs`, which is already verified.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok.
- **R3:** the order is exactly mirrored: `out → g6 → hydro_rhs_adj(stage 7) → x7 → y1 loop → g5 → … → g0`.
- **R4:** the six bools are taken from `.v` and reused in the reverse sweep, never re-evaluated.
- **R5:** only fixed `i < 3` loops.
- **R7:** constants are `constexpr double` written as `T(...)`, and `err` is `T(&)[3]`.
- **R8:** the grep flags lines 46/58/70/84/99/111 (`k2[i] = k2_v[i]` etc.), but the right-hand side is a plain `T` buffer element. That goes through `ad::operator=(T)`, which sets `.v` only, so there is no struct copy.
- **R9:** no atomic, intrinsic, `#if`, `shared` or `std::` tokens.
- **Signature:** matches DESIGN.md §4 (arrays become `ad<T>(&)[3]`, `err` becomes `T(&)[3]`, a trailing `ad<T>& out`).
- **Body markers:** correct.

**Tests (run by me):** build ok, `ctest -R adjoint_rkf45_step`: 21700/21700 assertions passed. `check_stale.py` prints "registry OK".
- **V1:** max relative error 6.5e-10 to 7.9e-09 across 14 cases (7 phases × both `dir` arms, 10 points each, 7 outputs).
- **V2:** max absolute error ≤ 2.8e-14, condition factor 1.
- **V3:** ok in all 14 cases.
- **Test itself:**
  - It includes `verify.hpp` and sets no tolerance of its own. I have no baseline hash to prove `verify.hpp` is unmodified; its hash is `933ed317…`.
  - The domain keeps `h > 0` and `Mtot − t > 0` and stays inside `eos_density`'s converging box.
  - It uses exact power-of-two unit rescaling.
  - The only branches of the function itself are the finiteness tests. Their false arm always gives NaN outputs, so it can't be tested for derivatives; the test documents this and keeps every point on the finite path.
  - There are no index parameters, so no aliasing case is needed.

**Findings:** none that violate a rule or the format.

Two observations, neither a reason to reject:
1. `src/adjoint/rkf45_step_adj.hpp:41-46` (and the same pattern at 53-58, 65-70, 79-84, 94-99, 107-111): passing values into a callee and getting an array output back uses a `T` value view, a `T` buffer, and a transfer loop into the `ad<T>` slots, with no mirror of its own (the mirror is `hydro_rhs_adj`). This is the natural array version of the canonical `ad<T> u = g(a.v, …)`, and value views were accepted in the `gmm_loglik` review. But neither DESIGN.md §4 nor the aad-semantics skill spells out the array-output case. Suggested fix: add this as a canonical form so future reviews don't have to decide it again.
2. `src/adjoint/rkf45_step_adj.hpp:23`: the TBR line is one line with `;`-separated items, which is within format. It is long, though: it lists every constant, and three items name output slots (`y1[i]`, `dydt_out[i]`, `err[i]`), not locals. Output slots are external state, so this is allowed; trimming them would be cleaner.

**Summary for reviewer_notes:** Independent SSA/TBR agree; exact mirror with guess chain g0…g6 under recorded bools b2…b7, seven hydro_rhs/hydro_rhs_adj composite pairs via plain-T value views and output buffers (array-output transfer is forward-only, ad::operator=(T) sets .v only), err is plain T from .v; V1 ≤ 7.9e-9, V2 ≤ 2.8e-14, V3 ok on 7 phases × both dir arms; no rule or format findings (array-output composite form worth adding to the canonical forms).