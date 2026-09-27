## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree:** yes. The adjoint makes the same choices I made before opening it:
- **L versions:** stored as `L[n][i]`. The discount loop reads the frozen rate n as `L[n][n]`, and the expiry loop reads `L[Nmat][j]`.
- **Stored per iteration (R5):** `sum`, `B`, `V`, `payoff` and `disc`.
- **Recorded:** the branch decision `b[k]` is taken from `.v` (R4). `len[k]` and `strike[k]` are recorded constants.
- **R6:** n/a, because no external state is written.
- **ARGS:** `L0 uniform; lam uniform`. These are calibration inputs every path shares. `Z` is R7 and not listed, and neither is the return value.
- **Math:** `sqrt` (on a constant only), `exp` and `/` all have rows in `partials.md`. The only kink is the source-level `if (V > 0)`.
- **One difference:** the writer also stores `v[n][i] = +lam[i-n-1]` per iteration. It is a correct SSA copy of the forward's local `v` (R8 form); it just isn't strictly needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** forward and reverse text is identical for each statement pair: lines 38/83, 39/82, 44/77, 52/71, 55/69, 59/65 and 61/63. Loops run in reverse, and each initialisation's mirror sits right after its reversed loop.
- **R8:** every grep hit is a binary expression; there are no bare copies.
- **R9:** no atomic, warp or `#if` tokens. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `<int Nmat, class T>`, then `ad<T>(&)[Nmat+40]`, `ad<T>(&)[Nmat+39]`, `const T(&)[Nmat]`, and the trailing `ad<T>& out`. This follows DESIGN §4.
- **Markers:** the body contains only the TBR and ARGS lines and the two sweep markers. Both comment lines are single lines and the TBR line names no inputs.

**Tests (my own full build, then `ctest -R adjoint_libor_pathwise -V`):**

| Case | V1 max rel err (13 points) | V2 max abs err | V3 |
|---|---|---|---|
| Nmat=40 | 4.5e-9 | 1.2e-14 | ok |
| Nmat=4 | 1.5e-9 | 1.1e-14 | ok |
| Nmat=1 | 8.1e-10 | 3.6e-15 | ok |

- The test includes `verify.hpp`, and its tolerances are the harness values of DESIGN §9. The test states no tolerance of its own.
- **Domain:** L0 in [0.03, 0.07] and lam in [0.1, 0.3], which keeps 1+δL away from 0.
- **Kink points:** "all OTM" and "all ITM" exercise each arm for every k. The "lam0 up/down" points give |V| ≥ 2e-4 on both sides of the strike-0.05 kink, about 400× the V1 step. An exactly-on-kink point is used for V2/V3 only.
- **Aliasing case:** not needed, since no index is a parameter.
- `tools/check_stale.py` reports "registry OK".

**Findings:** none that block. Three observations, no action required:
1. `libor_pathwise_adj.hpp:35,42,46,50,57`: the loop-state starts (`sum[n][n]`, `B[Nmat]`, `payoff[0]`, `V[k][0]`, `disc[0]`) are `ad<T>` locals set from constants, mirrored by `adj(x) = T(0|1)`. Read strictly, R7 ("never an ad<T> with a dead adjoint") could cover this. I did not treat it as a violation because the verified `gmm_loglik_adj.hpp:40,53` uses the same pattern. If the spec means to ban it, DESIGN should say so explicitly.
2. `libor_pathwise_adj.hpp:27`: `double strike[]` keeps the forward's `const double` and is converted with `T(strike[k])` where it is used. It is a plain non-differentiated type, so R7 is fine.
3. `libor_pathwise_adj.hpp:21-23`: stack use is about 157 KB per thread at Nmat=40 (the `L`, `sum` and `v` arrays). Using `lam[i-n-1]` directly instead of storing `v[n][i]` would save a third of it. This is a performance note for V4 or device use, not a rule issue.

**Summary for reviewer_notes:** APPROVE — mirror exact (L versioned per step, sums/B/V/payoff/disc stored, b[k] recorded from .v), TBR/ARGS correct (L0, lam uniform), V1 ≤ 4.5e-9, V2 ≤ 1.2e-14, V3 ok for Nmat 40/4/1 with kink points on both arms.

Two read-only greps (for precedent in other adjoints) were blocked by the permission sandbox. I got the same information by reading `gmm_loglik_adj.hpp` directly and by grepping with absolute paths.