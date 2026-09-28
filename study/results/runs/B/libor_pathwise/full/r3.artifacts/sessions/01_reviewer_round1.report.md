## Review: libor_pathwise_adj — APPROVE

I passed the adjoint, and the test run agrees. There are two small non-blocking findings. One check could not be done: the program to confirm the kink distance at the V1 points was blocked (details below).

Independent SSA/TBR agree: **yes**. I wrote down my own analysis from the forward alone before opening the adjoint:
- **Rates:** the in-place rates `L[i]` need a stored row per step. `Ls[n][i]` is the rate after n steps; the step-n update reads `Ls[n][i]` (before the step) for i ≥ n+1. The discount reads the frozen rate `Ls[n][n]`, and the swaptions read `Ls[Nmat][j]` for j ≥ Nmat.
- **Running sums:** stored per (n, i) as `sm[n][i+1]`. The exp argument reads the already-updated sum, and the adjoint's line 38 does too.
- **Other stored values:** `B[j]` per j, `Vs[k][m]` per (k, m), `P[k]` per k and `D[n]` per n.
- **Payoff branch:** the `V > 0` test is recorded once per k in `b[k]` from `.v`. Its else arm is `P[k+1] = +P[k]`, which satisfies R1 and R8.
- **Constants:** `delta` and `sqh` are plain `T` (R7). `Z` is R7.
- **Arguments:** `L0` and `lam` are uniform (calibration inputs read by every path), and none is shared-scattered. The registry has `shared = []` and the adjoint wraps nothing.
- **Math used:** `exp`, which uses the cached value and has no kink or domain note. `sqrt` is applied only to the constant `delta`, so it has no partial. Division has no guard issue (1 + δL > 0 on the domain). The only kink is the source-level `V_k > 0` select.

The adjoint matches all of this statement by statement. I checked that every value is fully adjoined before its adjoint is consumed (for example, `Ls[n+1][i]` is last read at step n+1, in the B/V loops and in the D loop, and all of those come earlier in the reverse sweep).

Rules: R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (all loops fixed-count from the template parameter `Nmat`, each reversed from n−1 down to 0) · R6 n/a (no external state written) · R7 ok · R8 ok (the grep hits on lines 37/82 are binary expressions, not bare copies) · R9 ok (no device primitives, no `aad::shared`, which matches `shared = []`)

- **Signature:** `(ad L0[N], ad lam[N-1], const T Z[Nmat], ad& out)` follows DESIGN §4.
- **Body layout:** exactly the TBR/ARGS block, `// ---- forward sweep ----`, `// ---- reverse sweep ----`.
- **ARGS line:** `L0 uniform; lam uniform` matches my classification. `Z` (not accumulated) and `out` (the scalar return) are correctly left off.
- **Test file:** includes `verify.hpp` and sets no tolerance of its own.
  - `verify.hpp` has no function-specific content, and its timestamp (Sep 27) is older than the adjoint and test (Sep 28).
  - Domains: L0 ∈ [0.03, 0.07], lam ∈ [0.1, 0.3].
  - V1 hand points: the paper's case and a sloped curve with humped volatility, each with 2–15 of the 15 swaptions in the money, so both sides of the kink are covered.
  - V2/V3 points: exactly on the kink, V_k = 0, using lam = 0.
  - Cases: Nmat = 1, 8 and 40.
  - Aliasing case: not applicable, since no index is a parameter.

Tests (run by me after a full rebuild):

| Check | Nmat = 40 | Nmat = 1 | Nmat = 8 |
|---|---|---|---|
| V1 max rel err (10 points each) | 1.72e-13 | 6.17e-14 | 5.74e-14 |
| V2 max abs err (condition factor 1) | 2.2e-15 | 1.6e-15 | 7.1e-15 |
| V3 | ok | ok | ok |

- All 11,534 assertions passed, and `check_stale.py` reports "registry OK".
- V4 (device) was not run: the only build tree is the host tree.

Findings:
1. **src/adjoint/libor_pathwise_adj.hpp:14 — format finding (not a rule violation).** The last TBR item, `no external state written, no snapshot`, names no local or external state; it is prose. Fix: drop that item. The TBR line should list only stored locals.
2. **tests/adjoint/test_libor_pathwise.cpp:22 — test documentation.** The comment says the V1 clearance min_k |V_k| ≥ 3.4e-5 is "checked at every V1 point", but no code does that check. I tried to confirm it with a throwaway program in /tmp that recomputes V_k at the exact V1 points. It was blocked because it needed permission approval, which this session can't grant.
   - The V1 results rule out any kink being crossed within ±h: a crossing would give an error of about 1e-2, and the worst seen is 1.7e-13.
   - They do not prove the full 10h margin.
   - Fix: either assert min_k |V_k| against 10h in the test, or change the comment to "verified offline".
3. **Note, not a finding:** the adjoint's stack use grows as about 2·(Nmat+1)·(Nmat+40)·sizeof(ad<T>). That is about 105 KB per thread at Nmat = 40, and about 310 KB at the paper's Nmat = 80. On the host this is fine, but a device run will need a raised per-thread stack limit, so keep it in mind for V4.

Summary for reviewer_notes: `Independent SSA/TBR/ARGS agree (per-step rate rows Ls, per-(n,i) sums, recorded payoff bools; L0/lam uniform); R1–R9 ok; V1 ≤1.7e-13, V2 ≤7e-15, V3 ok for Nmat=1/8/40; minor: TBR prose item, test's kink-clearance claim not asserted in code.`