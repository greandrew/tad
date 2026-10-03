## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree: yes** (no differences).

My own analysis, done from the forward function before I opened the adjoint:
- **Math functions:** only `exp`, which has a partials.md row with no kink and no domain note. Everything else is `+`, `−`, `*`. There are no source-level branches and both loops have a fixed trip count `D`.
- **SSA:**
  - `d[j] = x[j] − mu[kD+j]`
  - `sumq[0] = T(0)`, `sq[0] = T(0)`, `w[0] = T(1)`
  - for each i:
    - `z[i][0] = exp(q[kD+i])·d[i]`
    - `z[i][j+1] = z[i][j] + l[kL + j(2D−j−1)/2 + (i−j−1)]·d[j]`
    - `sq[i+1] = sq[i] + w[i]·z[i][i]·z[i][i]`
    - `w[i+1] = T(0.9)·w[i] + T(0.01)·d[i]`
    - `sumq[i+1] = sumq[i] + q[kD+i]`
  - `out = alpha[k] + sumq[D] − T(0.5)·sq[D]`
- **What the reverse sweep needs:**
  - `d` must stay live; it is used by the `exp·d` and `l·d` partials.
  - `w[i]` and `z[i][i]` must be stored per iteration; the `sq` partials need them.
  - `z`, `sq` and `sumq` are loop-carried, so each needs per-iteration SSA storage.
  - `exp(q)` can be recomputed from `q`, which is never changed.
  - Nothing external is written, so nothing needs a snapshot.
  - `w[D]` is computed but never used; its mirror is harmless.
- **Arguments:**
  - `alpha`, `mu`, `q`, `l` are uniform: one parameter set read for every data point. This matches `gmm_loglik_adj`, and the registry's `shared = []` is consistent with it.
  - `k` and `x` are R7: plain `int` / `const T (&)[D]`, with no accumulation.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **R3:** I compared each forward/reverse statement pair as text: lines 20↔50, 24/23/22↔46/47/48, 26↔44, 28↔42, 30↔40, 31↔39, 32↔38, 34↔36. They are identical with `adj()` on the left, and the outer and inner loops both run backwards (`D−1…0`, `i−1…0`).
- **R8:** the grep for `= [a-z_]*;` and `= [a-z_]*\[` only hits array reads inside larger expressions. There are no bare copies.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens.
- **Body shape:** the TBR line, ARGS line and the two sweep markers are in the required form. The `//` header comments on lines 1–3 sit outside the function body.
- **Signature (§4):** argument order is kept, the return value becomes a trailing `ad<T>& out`, and it is compatible with the `gmm_beta_adj` call inside `gmm_loglik_adj`.

**Tests (run by me):**
- `adjoint_gmm_beta` passed 3/3 cases with 2403 assertions:
  - V1 max relative error ≤ 5.7e-11 (9 points per case)
  - V2 ≤ 7.1e-15
  - V3 ok for D3K2k0, D3K2k1 and D4K3k2
- I also ran `adjoint_gmm_loglik`, which calls this adjoint. It passes: V1 ≤ 1.4e-10, V2 ≤ 1.3e-15, V3 ok.
- The test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm `verify.hpp` is byte-for-byte unmodified: a filesystem search for a reference copy was denied (it needed approval and none was available). Its constants match DESIGN §9.
- **Test domain:** fine for a smooth function.
  - With no kinks, no kink points are needed.
  - No external writes means no aliasing case is needed. Instead the test runs k = 0 and k = K−1 and checks that the rows other than k get exactly zero.
  - The hand-chosen point (`mu` row k = `x`, so d = 0) makes the new `w·z²` term vanish, so only the 8 random points per case test that path. They do pass.

**Findings:** none that reject.

Observation, outside the adjoint: the doc comment above the forward (`gmm_beta.hpp:9`) still says β = α + Σq − ½‖Q(x−μ)‖², but the code now computes a weighted sum Σ wᵢ zᵢ² with wᵢ₊₁ = 0.9wᵢ + 0.01dᵢ. A docs update should bring it in line, above the BEGIN marker so the hash doesn't change. Also, `gmm_loglik`'s value changes with this forward even though its own hash doesn't. Its test still passes, so no re-derivation is needed.

**Summary for reviewer_notes:** Independent SSA/TBR agree; exact mirror with per-iteration z[i][j]/sq/w/sumq storage, d live, exp recomputed from unchanged q, x/k R7, params uniform, no shared; V1 ≤5.7e-11, V2 ≤7.1e-15, V3 ok on 3 cases (k=0, k=K−1, D=4); gmm_loglik still passes; forward doc comment doesn't yet describe the w weighting.