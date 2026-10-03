## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree: yes.** I wrote my own analysis before opening the adjoint, and the writer's version matches it:
- **SSA renaming:** `Ls[n][i]` is rate i after n steps, defined for i ≥ n, so the frozen rate is `Ls[n][n]` and the terminal rate is `Ls[Nmat][j]`. `sm`, `Vs`, `P` and `D` are the running sums renamed per iteration. `B` was already single-assignment.
- **Storage:** the in-place `L` is stored per step and `sum` per (n,i), which the lam partial `sum·δ − vδ + sqh·Z` needs. The source-level `V > 0` branch is recorded in `b[k]` from `.v`, and its else arm is mirrored by `P[k+1] = +P[k]`. No external or in-out state is written.
- **Reverse order:** I checked every consumer. Each adjoint is fully accumulated before its reverse statement consumes it:
  - D runs before P/V, P/V before B, and B before the path.
  - Inside step n, with i descending, `sm[n][i]` is consumed only after both of its readers, the `exp` statement at i and `sm[n][i+1]`.
  - `Ls[n][i]` is consumed only in reverse step n−1, after step n and the D/B/V reads.
- **Reverse statements:** they are exact textual mirrors of the forward ones, so partials are evaluated on values that are never overwritten.
- **Signature (DESIGN §4):** `<int Nmat, class T>`. L0 and lam become `ad<T>(&)[…]` in their original positions. Z stays `const T(&)[Nmat]`, and the return becomes the trailing `ad<T>& out`.
- **ARGS:** `L0 uniform; lam uniform` matches my classification: in the Monte Carlo setting every path reads the same curve and volatilities. Z is not listed (no accumulation) and the return output is correctly omitted.
- **Math rows in partials.md:** `exp` and `/` (cached value). `sqrt` is applied only to the constant 0.25, so its v = 0 note cannot trigger. The test domain (L0 ∈ [0.04, 0.06]) keeps the divisor 1 + δL away from zero.
- **Body shape:** the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----` are all present, with nothing else in the body. The `//` header comment above `#pragma once` is outside the function and is not Doxygen, so it is fine.

**Test review:**
- It includes `verify.hpp` and states no tolerance of its own. The harness was last changed Sep 27, before this derivation (Oct 3), so the writer did not modify it. I did not hash-check it against a reference.
- **Kinks:**
  - Points sit exactly on V_k = 0 for each strike (lam = 0, L0 = K flat) and are used by V2/V3 only.
  - V1 points at K ± 1e-4 have a margin of about 1e-4, against 10h of about 3.6e-6 for L0 and a lam effect of about 1e-7.
  - L0 = 0.03 and L0 = 0.07 cover the all-out-of-the-money and all-in-the-money arms.
- **Drift path:** at lam = 0 the drift/`sum` path carries no derivative, but the 8 random V1 points (lam ∈ [0.1, 0.3]) exercise it.
- **Aliasing case:** not applicable, since there are no index parameters (Nmat is a compile-time constant).
- Cases Nmat = 1, 4 and 40 are covered.

**Tests (run by me):**
- My first build-and-run command chained shell operators, needed approval and was denied. I re-ran the plain `cmake --build build -j` and then `ctest --test-dir build -R adjoint_libor_pathwise -V`. The build was already up to date.

| Check | Nmat = 1 | Nmat = 4 | Nmat = 40 |
|---|---|---|---|
| V1 max rel err (16 points each) | 3.3e-14 | 5.9e-14 | 1.6e-13 |
| V2 max abs err (condition factor 1) | 1.3e-15 | 1.3e-15 | 1.6e-15 |
| V3 | ok | ok | ok |

- All 13224 assertions passed, and `check_stale.py` reports the registry as OK.
- V4 (device) was not run because no CUDA tree was configured in this session.

**Findings:**
1. **Format finding** (does not by itself reject), `src/adjoint/libor_pathwise_adj.hpp:14`. The TBR line breaks the one-local-per-`;`-item format in three ways:
   - `delta (stmt 1), sqh (stmt 2) constants, not differentiated` and `len, strike not differentiated, recomputed from k` each pack two non-differentiated constants into one item.
   - The final item, `no external state written, no snapshot`, is prose that names no local or external state.

   **Fix:** drop those three items and keep only the stored or live locals, one per item:
   `// TBR: Ls[n][i] stored per step (stmt 3, 7); vv[n][i] stored per iteration (stmt 5); sm[n][i] stored per iteration (stmt 4, 6); B[j] live (stmt 8, 9); Vs[k][m] stored per iteration (stmt 11, 12); b[k] recorded from .v (stmt 13); P[k] stored per iteration (stmt 10, 14); D[n] stored per iteration (stmt 15, 16)`

   (This is an observation, not a finding.) `Ls`, `vv` and `sm` take about 150 KB per call of local memory at Nmat = 40, so a device kernel wrapper would need a larger per-thread stack.

**Summary for reviewer_notes:** APPROVE — my independent SSA/storage analysis agrees (per-step snapshots of L, stored `sum`, recorded V_k>0 branch, reverse order checked); V1 ≤ 1.6e-13, V2 ≤ 1.6e-15, V3 ok for Nmat = 1/4/40 with points on both sides of every strike's kink; minor TBR-line format finding (constants and a prose item listed); V4 not run.