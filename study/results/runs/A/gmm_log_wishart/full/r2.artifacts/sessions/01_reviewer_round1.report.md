## Review: gmm_log_wishart_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived:
- **SSA:** `e[j] = exp(q[kD+j])`, then two sums built one step per iteration: `fr[j+1] = fr[j] + e[j]*e[j]` and `sq[j+1] = sq[j] + q[kD+j]`. The `l` sum continues in the same `fr` array. `n` is a plain int. The return statement uses `T(nD)*log(gamma/sqrt(T(2)))`, which is constant.
- **TBR:** `e[j]` must be kept per iteration because the product needs it in the reverse sweep. The two running sums need one array slot per iteration (R5). No external state is written, so nothing needs a snapshot.
- **Arguments:** `q` and `l` are pure differentiated inputs, and `shared = []` in the registry, so both are private. `k`, `gamma` and `m` are R7 constants.
- **Math functions:** `exp` has no kink. `log` and `sqrt` only touch the constant `gamma` (which needs gamma > 0), so no kink test points are needed.

The adjoint's layout (`fr[D+L+1]`, `sq[D+1]`, `e[D]`), its TBR line (`fr`, `sq`, `e` kept per iteration; `n`) and its ARGS line (`q private; l private`) match all of this.

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **Layout:** the body is exactly the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. `constexpr int L` and `const int n` sit inside the forward sweep.
- **R3 (mirror):** the return statement's expression text is identical in both sweeps (lines 28/30). The `t` loop is reversed with the same text (25/32). Inside the `j` loop, the forward order e → fr → sq becomes sq → fr → e in the reverse sweep (35–37). The start values are mirrored in reverse order: `sq[0]`, then `fr[0]` (39–40).
- **R1:** every element of `fr`, `sq` and `e` is assigned once. `q` and `l` are never assigned. `out` is assigned once.
- **R5:** the loop counts `D` and `L` are template/constexpr values, and the loops run backwards in the reverse sweep.
- **R7:** constants are written `T(0)`, `T(0.5)`, `T(m)`, `T(n * D)`, `T(2)`.
- **R8:** no bare `ad<T>` appears on any right-hand side.
- **R9:** no atomics, `__shfl`, `__sync` or `#if` tokens appear, and nothing is wrapped in `aad::shared`, which matches `shared = []`.
- **Signature (§4):** the template order is `<int D, int K, class T>`. The arguments are `(int k, ad<T>(&q)[K*D], ad<T>(&l)[K*L], T gamma, int m, ad<T>& out)`. R7 arguments keep their type and position, and the output comes last.

**Tests** (run by me; the build succeeded, `adjoint_gmm_log_wishart` 6/6 cases and 960/960 assertions passed):

| Configuration | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| k=1, γ=1.3, m=2 | 2.09e-10 | 1.42e-14 | ok |
| k=0, γ=0.7, m=0 | 1.11e-10 | 4.44e-16 | ok |

- The test includes `verify.hpp` and sets no tolerance of its own. The harness constants (1e-6 / 1e-12 / 1e-14 / 1e-14) match DESIGN §9.
- The domains are valid: gamma > 0, m ≥ 0 (including m = 0), and k covers both 0 and K−1.
- Both rows of `q` and `l` are free inputs, so V1 also checks that the row not selected by `k` gets a zero adjoint. That is the relevant index case here, since nothing is written back.
- There are no kinks, so the hand-picked points (zeros, both domain corners, mixed signs) are enough.
- `check_stale.py` reports "registry OK".

**Findings:**
1. **Format finding (does not reject).** At `src/adjoint/gmm_log_wishart_adj.hpp:10`, the last TBR item, `no external state updated, no snapshot (R6)`, is prose and names no local or external state. Fix: drop that item, so the line reads `// TBR: fr[i] stored per iteration (R5); sq[j] stored per iteration (R5); e[j] stored per iteration (R5); n (stmt 7) plain int live`.

**What I could not check:** whether `verify.hpp` is unmodified. The directory is not a git repo, and my command to compare it with the other copies under `/tmp/aad-study/` was denied automatically (no one can approve prompts in this session). Its tolerance constants and step-size formula do match DESIGN §9.

**Summary for reviewer_notes:** Mirror, SSA, R1–R9 and signature correct; V1 ≤2.1e-10, V2 ≤1.4e-14, V3 ok for (k=1, γ=1.3, m=2) and (k=0, γ=0.7, m=0); one format nit: prose item in the TBR line.