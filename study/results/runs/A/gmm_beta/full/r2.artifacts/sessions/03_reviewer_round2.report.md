## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree:** yes. There are two structural differences from the forward code. Neither changes any value, and both are mirrored correctly:
- The forward code does all its work in one `i` loop. The adjoint splits it into a z loop (lines 22–27) and a separate sq/sumq loop (lines 28–33). No statement moves ahead of the values it reads, and sq is still added up in the same order.
- The forward code starts both sums at `S(0)`. The adjoint starts them at the first term instead: `sq[0] = z0*z0` and `sumq[0] = +q[kD]`. Adding zero changes nothing here: z0*z0 is never negative, and for q the only case is q = −0.0, where the result is +0.0 either way.

This is my own analysis, done before I opened the adjoint:
- **SSA:**
  - `d[j] = x[j] − mu[kD+j]`
  - `z[i][0] = exp(q[kD+i])·d[i]`
  - `z[i][j+1] = z[i][j] + l[kL + j(2D−j−1)/2 + i−j−1]·d[j]`
  - `sq[i+1] = sq[i] + z_i²`
  - `sumq[i+1] = sumq[i] + q[kD+i]`
  - `β = alpha[k] + sumq − ½·sq`
- **What the reverse sweep needs:**
  - `d[j]` stays live.
  - `z` and the two running sums (`sq`, `sumq`) are stored per iteration (R5).
  - `exp` is recomputed from its cached value, so nothing extra is stored.
  - No external state is written, so nothing needs a snapshot (R6 n/a).
- **Arguments:**
  - alpha, mu, q and l are uniform: every data-point thread reads them. This matches the empty `shared` list in the registry.
  - k and x are R7 and are not accumulated.
  - β is the scalar return and is not listed.
- **Math:** only `exp`. Its partials.md row has no kink or domain note, so the tests need no kink points. The domain only has to keep `exp(q)` moderate.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every `d`, `z[i][0..i]`, `sq[i]` and `sumq[i]` is assigned once, inputs are never assigned, and `beta` is assigned once.
- **R3:** the reverse sweep is the exact mirror of the adjoint's own forward sweep, with identical expression text:
  - `beta` first;
  - then `i` runs D−1…1 with `sumq` before `sq`;
  - then `sumq[0]`, then `sq[0]`;
  - then the z loop with `i` and `j` both running backwards and `z[i][0]` last;
  - then `d`, reversed.
- **R5:** the outer loops run a constexpr D times. The inner loop runs `j < i` times, which is fixed by the outer index and doesn't depend on data. The bounds are mirrored.
- **R7:** x is `const T(&)[D]`, the literal is `T(0.5)` and k is `int`.
- **R8:** every grep hit is a compound expression, not a bare copy.
- **R9:** no forbidden tokens, and no `aad::shared` (the `shared` list is empty).

**Signature (§4):** `<int D, int K, class T>(int k, ad(&alpha)[K], ad(&mu)[K*D], ad(&q)[K*D], ad(&l)[K*L], const T(&x)[D], ad& beta)` is correct.

**TBR/ARGS format:** exactly two lines. The TBR line names locals only, and the ARGS line lists alpha, mu, q and l in signature order, with no x or beta. Both agree with my analysis.

**Tests:** I ran them myself (host build, Release).
- The test includes `verify.hpp`, which is older than the gmm_beta files, so it looks unmodified. The test sets no tolerance of its own.
- The domain is [-1, 1] for every argument, so `exp(q)` stays between about 0.37 and 2.7.
- There are three configurations: D=3/K=2 with k=0 and k=1, and D=4/K=3 with k=1. The rows other than k are checked to get a zero adjoint.
- The hand-chosen points are d = 0 (mu row equals x) and q row = 0.
- No aliasing case is needed because nothing external is written.

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| D3 K2 k0 | 1.18e-10 | 1.33e-15 | ok |
| D3 K2 k1 | 5.15e-11 | 8.88e-16 | ok |
| D4 K3 k1 | 1.17e-10 | 1.78e-15 | ok |

2670 of 2670 assertions passed. `check_stale.py` reports "registry OK". V4 (device) was not run because I have no CUDA build tree.

**Findings:** none.

These observations don't block approval:
1. `src/adjoint/gmm_beta_adj.hpp:24,44`, R5 wording: the inner trip count is `i`, which the skill's short form ("constexpr or a template parameter") doesn't literally cover. It is fixed and doesn't depend on data, and it is mirrored exactly. If triangular loops are meant to be allowed, the skill text could say so.
2. `src/adjoint/gmm_beta_adj.hpp:16`: `z[D][D]` leaves the upper triangle unused. That costs some memory but is harmless.

**Summary for reviewer_notes:** Independent SSA/TBR agrees (the fused loop is split into a z loop and an sq/sumq loop, and the zero-initialised sums are folded into their first term, which changes no values); R1–R9 ok; alpha/mu/q/l uniform; V1 ≤1.2e-10, V2 ≤1.8e-15, V3 ok on D3K2 k0/k1 and D4K3 k1; V4 not run.