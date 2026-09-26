## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the forward function before opening the adjoint, and it matches on every point:
- **Rates:** each step's rates are stored separately as `Lh[n][i]`. The rate frozen at maturity n is read as `Lh[n][n]`, which is used both in the discount chain and in the step's own drift.
- **Running sum:** stored per (step, index) as `sum[n][i]`, starting from `sum[n][n] = T(0)`.
- **Volatility:** `v[n][i]` is a value copy of `lam` (`+lam[i - n - 1]`), mirroring the forward's `const S v`.
- **Discount factors and swaption values:** `B[j]` is stored per index with `B[Nmat] = T(1)`, and `Vs[k][i]` per swaption and index.
- **Payoff branch:** the 15 `V_k > 0` tests are recorded in bools `b[k]` from `.v`. The payoff chain `p[k]` handles the missing else arm as `+p[k]`.
- **Discount chain:** `d[n]` is stored per step.
- **Constants:** `delta` and `sqh` are plain `T`.
- **External state:** nothing outside the function is written, so R6 does not apply.
- **Math used:** `/` and `exp` (both use cached values), and `sqrt` of the constant 0.25 (plain `T`, no domain issue). Each has a row in partials.md. The only kinks are the 15 `V_k > 0` branches.
- **ARGS:** `L0` and `lam` are uniform; `Z` is R7 data, and `y` is the seeded return output. The adjoint's ARGS line (`L0 uniform; lam uniform`) matches.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (registry `shared = []`, no `aad::shared`)
- **R3:** the reverse blocks run in the mirrored order: `y`, then `d`, then `p`/`Vs` per k, then `B`, then the path with the inner order `Lh`, `sum`, `v`, then the initial copy. The expression text is identical, loops run backwards, and the same `b[k]` is reused.
- **R5:** every trip count comes from `constexpr` values or `Nmat`.
- **R8:** the grep hit at lines 59/61 (`= d[Nmat] * …`) is an expression, not a bare copy.
- **Signature:** matches DESIGN §4. `Z` stays `const T (&)[Nmat]` in its forward position, and the output is the trailing `ad<T>&`.
- **TBR block:** exactly two lines, naming locals only (no inputs), with `y` absent from ARGS.

**Tests (as run by me, after a full rebuild):**

| Check | Nmat = 40 | Nmat = 4 | Nmat = 1 |
|---|---|---|---|
| V1 max rel err (11 points) | 8.1e-11 | 2.8e-10 | 6.3e-11 |
| V2 max abs err | 4.4e-16 | 3.6e-15 | 1.6e-15 |
| V3 | ok | ok | ok |

- All 11589 assertions passed, and `check_stale.py` reports `registry OK`.
- The test includes `verify.hpp`, sets no tolerance of its own, and has nothing libor-specific in the harness.
- The declared domain keeps `1 + δL > 0`.
- There are hand-chosen points on each side of the kink: "itm" and "otm" (lam = 0, L0 = 0.0501 and 0.0499), which by my estimate sit about 100× more than 10h from `V = 0`. The exact-kink point `L0 = 0.05, lam = 0` is used for V2/V3 only, which is correct.
- No index parameters, so no aliasing case is needed.

**Findings:** none.

These three observations don't block approval:
1. `src/adjoint/libor_pathwise_adj.hpp:25`: the `double strike[]` local mirrors the forward's `const double strike`, and `T(strike[k])` rounds the same way as `S(strike)`. It is not an `ad<T>`, so R7 is met.
2. `tests/adjoint/test_libor_pathwise.cpp:76`: by my rough estimate, the paper point for Nmat = 40 leaves all 15 swaptions out of the money. There, V1 only checks a zero gradient. The nonzero path derivatives with lam > 0 are covered by the random points and by Nmat = 4 and 1. An optional improvement is a hand-chosen Nmat = 40 point with some swaptions exercised and lam > 0.
3. For Nmat = 40 the per-thread storage is roughly 150 KB. That matters for V4 device occupancy, not correctness.

One command was blocked: a combined grep of DESIGN.md's R7 text and other adjoints' header conventions needed approval, and this session can't grant it. I used a narrower grep of DESIGN.md for R7 instead, so I didn't compare this file's header comment against the other adjoints.

**Summary for reviewer_notes:** Independent SSA/TBR match (per-step Lh, per-(n,i) sum, 15 recorded exercise bools, `+p` phi); R1–R9 and TBR/ARGS format clean; V1 ≤ 2.8e-10, V2 ≤ 3.6e-15, V3 ok for Nmat 40/4/1; itm/otm kink points well clear of V = 0.