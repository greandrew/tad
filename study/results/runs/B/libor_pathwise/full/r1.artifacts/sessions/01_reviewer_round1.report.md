## Review: libor_pathwise_adj — APPROVE

I found no rule violations and all V1–V3 tests pass. There is one minor format point in the TBR line, which does not block approval.

**Independent SSA/TBR agree:** yes (differences: none of substance).
- **Rate storage:** I expected rates stored per step, with each final rate read from the step it froze at. The adjoint does exactly that (`L[Nmat][j]` for the swaptions, `L[n][n]` for the discount factors). Each row is assigned only for the indices later statements read.
- **Other stored values:** the running drift sums, `B`, each swaption value `V[k]`, the payoff running sum `P`, the discount running product `D`, and the in-the-money flags `b[k]` are stored per iteration, as I expected.
- **Extra copy of lam:** the adjoint keeps a copy `v[n][i] = +lam[i-n-1]` for each step and rate. This mirrors the forward's local `v`; it costs extra storage but is correct.
- **No external state is written**, so no snapshots are needed.
- **ARGS:** `L0 uniform; lam uniform` matches my classification: in a Monte Carlo kernel these are read by every path. Z gets no accumulation and the output is correctly left off the line.
- **Math functions:** `exp` has no notes in partials.md. `sqrt` is only applied to the constant 0.25 (plain `T`). Division needs `1+δL ≠ 0`, which the test's domain guarantees. The only kink is the source-level `V_k > 0`.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **Signature:** `ad<T> (&L0)[Nmat+40], ad<T> (&lam)[Nmat+39], const T (&Z)[Nmat], ad<T>& out`, in DESIGN §4 order. Z keeps its forward type.
- **R3:** every reverse statement has the same text as its forward statement, in exact reverse order, and all loops run backwards over the same bounds. The plain `len`, `strike` and `b` locals are not mirrored, as the branch form requires.
- **R4:** `b[k]` is computed from `.v` and reused in the reverse sweep, never re-evaluated. The missing else arm becomes `P[k+1] = +P[k]`.
- **R5:** the trip counts are `constexpr` or the template parameter. The inner loop over `len[k]` depends only on the swaption index k, never on data.
- **R7:** `strike[k]` is a `double`, the forward's own type, converted with `T(strike[k])` at the same place as the forward's `S(strike)`.
- **Constant loop-state starts:** `B[Nmat]`, `P[0]`, `V[k][0]`, `D[0]` and `sum[n][n]` are set from constants, and verified adjoints already do the same (`llsq_term`, `gmm_*`).
- **R8:** the grep hits only expression right-hand sides; there are no bare copies.
- **R9:** no device tokens; the registry `shared` list is empty and nothing is wrapped in `aad::shared`.

**Tests:** built and run by me with `ctest -R adjoint_libor_pathwise -V`:
- **V1:** max relative error 5.7e-11 (Nmat=3, 11 points) and 2.2e-10 (Nmat=40, 11 points).
- **V2:** max absolute error 6.9e-17 (Nmat=3) and 1.4e-16 (Nmat=40).
- **V3:** ok for both cases.
- 7644/7644 assertions passed, and `check_stale.py` reports the registry OK.

The test includes `verify.hpp`, whose tolerances match DESIGN §9 (1e-6, 1e-12, 1e-14, 1e-14), and sets none of its own. The domains are L0 ∈ [0.03,0.07] and lam ∈ [0.1,0.3]. For the kink, the hand-chosen points use lam = 0, so the rates stay exactly at L0:
- **V1:** L0 = 0.05 ± 1e-4 puts the strike-0.05 swaptions on either side of the kink, far more than 10h away (h ≈ 4.2e-7 for L0, ≈ 1.8e-6 for lam).
- **V2/V3:** L0 = 0.05 puts those swaptions exactly on the kink (V_k = 0 exactly).
- The paper's case (L0 = 0.05, lam = 0.2) is also included.
- No aliasing case is needed because no indices are parameters.

**Findings:**
1. `src/adjoint/libor_pathwise_adj.hpp:13` — TBR format finding (does not by itself reject). The last item, "no external state written, no snapshot", is prose rather than a local or an external-state item. **Fix:** drop that item. The line should end at `...; D[n] stored per period (R5)`.

**Summary for reviewer_notes:** APPROVE — mirror, SSA and storage for rates, drift sums, B, V, P, D and the recorded `b[k]` all match my independent analysis; ARGS L0/lam uniform; V1 ≤ 2.2e-10, V2 ≤ 1.4e-16, V3 ok for Nmat 3 and 40 with kink points on both sides; one minor TBR format finding (line 13 trailing prose item).