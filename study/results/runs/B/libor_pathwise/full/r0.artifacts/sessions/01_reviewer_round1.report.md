## Review: libor_pathwise_adj — APPROVE

Independent SSA/TBR agree: yes. Before opening the adjoint I derived, from the forward function alone:
- **Rates:** per-step rates `Lr[n][i]`, starting from `+L0`. Rate n is frozen at its maturity as `Lr[n][n]`, and the rates at expiry are `Lr[Nmat][i]`.
- **Drift sums:** `sm[n][i]` with `sm[n][n] = T(0)`.
- **Other locals:** `B[j]`, `V[k][m]`, the recorded `b[k] = V.v > 0` (else arm `+P[k]`), `P[k]` and `disc[n]`.
- **TBR and ARGS:** every local is live and stored per iteration (R5). No external state is written, so R6 does not apply. L0 and lam are uniform, Z is R7, the registry `shared` list is empty, and there are no index parameters, so no aliasing case is needed.
- **Math functions:** `exp` (has a partials.md row, cached v) and `sqrt` on a constant only. The only kink is the `V_k > 0` branch.

The adjoint matches all of this exactly. It also stores `v[n][i] = +lam[...]`, a valid value copy under R8.

Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R1:** each element of `Lr`, `sm`, `v`, `B`, `V`, `P` and `disc` is assigned once. Unused slots such as `Lr[n+1][i≤n]` are never read. Inputs are never assigned.
- **R3:** the reverse sweep is the exact mirror, with identical expression text in reverse order. The branch uses the same `b[k]` and all loops run backwards.
- **R8 and R9:** the only copies are `+L0[i]`, `+lam[...]` and `+P[k]`. There are no atomic, `__shfl`, `__sync` or `#if` tokens and no `aad::shared`, which matches `shared = []`.
- **Signature:** L0 and lam are `ad<T>(&)[]` in place, `Z` stays `const T(&)[Nmat]`, and `ad<T>& out` comes last (§4).
- **ARGS line:** `L0 uniform; lam uniform` is correct. Z is not accumulated and the scalar output is not listed.

Tests (I built and ran them: `ctest -R adjoint_libor_pathwise -V`):
- **V1:** max relative error 5.49e-9 (Nmat 40, paper case, 12 points) and 7.71e-10 (Nmat 4, mixed case, 12 points).
- **V2:** max absolute error 3.55e-15 (paper) and 2.22e-15 (mixed).
- **V3:** ok in both cases.
- **All:** 8452 of 8452 assertions passed, and `check_stale.py` reports the registry OK.

On test content, the test includes `verify.hpp` and states no tolerance of its own. The domains respect 1+δL > 0. The V1 points cover both branch arms (all in, all out, mixed). The smallest |V_k| is 4.8e-4, and the FD step moves V_k by about 1e-7, so every point is far more than 10h from the kink. V2/V3 also run exactly on the kink (lam = 0, V_k == 0), which exercises the recorded else arm. This folder is not a git repo, so I could only check that `verify.hpp` is unmodified from the harness output, not with a diff. The source checks on DESIGN.md and ad.hpp were done by reading the files, because a compound grep in Bash was denied (no approval is possible in this session).

Findings:
1. `src/adjoint/libor_pathwise_adj.hpp:13` — format finding on the TBR block. It does not reject the adjoint, but it is not harmless.
   - **Prose item:** the last item, `no external state written, no snapshot`, is prose, not a local or external state.
   - **Grouped locals:** two items each name more than one local (`delta, sqh …` and `len[k], strike[k] …`), but the format allows one local per item.
   - **Fix:** drop the prose item and split the grouped ones, e.g. `// TBR: delta plain T (R7); sqh plain T (R7); Lr[n][i] stored per step and rate (R5); v[n][i] stored per step and rate (R5); sm[n][i] stored per step and rate (R5); B[j] stored per iteration (R5); len[k] plain int per swaption; strike[k] plain per swaption; V[k][m] stored per swaption and period (R5); b[k] recorded from .v (R4); P[k] stored per iteration (R5); disc[n] stored per iteration (R5)`.

Summary for reviewer_notes: Independent SSA/TBR agree; R1–R9 clean (per-step Lr/sm storage, recorded b[k], mirrored reverse); V1 5.5e-9 / 7.7e-10, V2 ≤3.6e-15, V3 ok on Nmat 40 and Nmat 4; one format finding: the TBR line (adj.hpp:13) has a prose item and grouped locals.