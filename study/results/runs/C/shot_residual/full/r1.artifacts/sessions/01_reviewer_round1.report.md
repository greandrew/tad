## Review: shot_residual_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA list from the forward alone matches the adjoint's 65-statement key. Both find no loop of its own and no external state, so nothing is stored or snapshotted. Every branch is a bool recorded once from `.v` (`bfit`, `bg`, `bm`, `bx`, `bo`, `by`), and the early returns become a chain of recorded `ok1…ok13` flags. `rho1` and `rho_surf` feed only finiteness checks, so they are plain `T` in the forward sweep only. Mprev, Tprev, Mnext, Pnext and Tnext come from `ctl` and are plain `T` with no reverse statement. ARGS agree: Rp, Pc, Tc, M, fc and F are all private; registry `shared = []`. Every math function used (`abs` only in a predicate, `min`, `cbrt`, `pow(u,c)`) has a row in partials.md. The calls to `eos_density`, `eos_dP` and `integrate_layer` match the `_adj` signatures, and all three are `verified`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every F slot is written once on each path (NaN on every failure path).
- **R3:** I compared the text of every statement pair. The reverse sweep is in exact reverse order, and each block uses the same guards (`ok*`, `bm`, `bo`, `bx`, `by`, `bg`, `bfit`). Every `g(….v)` call has its `g_adj(…)` at the mirrored position, with the same argument order.
- **R5:** the only loops are `k` loops over independent elements.
- **R8:** the grep hits are all plain `T`/`double` assignments or `.v` reads; there are no bare `ad<T>` copies.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `shared` wrapping (none required).
- **Signature and format:** the signature follows DESIGN §4 (Tsurf, P0, ode_tol stay plain `T` in place; F is `ad<T> (&)[3]`) and is `AAD_HOST`. The body is exactly TBR block + forward marker + reverse marker. TBR and ARGS are one line each; TBR names no inputs, and ARGS lists the arguments in signature order, with F as array output slots. No format findings.

**Tests (my runs):**
- The test includes `tests/adjoint/verify.hpp` and states no tolerance of its own. `verify.hpp` was last modified on 2026-09-27, before this tree was created. The domains are valid (fc inside (0,1), all physical inputs positive).
- Build is up to date; `ctest -R adjoint_shot_residual -V` passed 3/3 cases with 1117/1117 assertions:

| Case | V1 max rel err | V2 max abs err (condition factor) | V3 |
|---|---|---|---|
| core fit | 8.20e-7 | 6.29e-9 (7.68) | ok |
| mantle fit | 8.08e-7 | 3.38e-14 (1) | ok |
| core fit hot | 8.64e-7 | 1.24e-14 (1) | ok |

- `check_stale.py`: registry OK.
- Branch coverage:
  - **fc = 0.2 split and min kinks:** covered on both sides by the two cases' domains and by V1 points at 0.20005 and 0.20015.
  - **`bfit` window:** V1 points at 0.20005 (inside) and 0.20015 (outside), about 41h and 24h from the threshold. V2/V3 points at 0.2 and exactly on the threshold 0.2001.
  - **`bx`/`by` extrapolations:** V2/V3 only. That is justified, because the forward documents that the grid point they use is not differentiated.
  - **`bg`, `min(1e14,…)`, `min(Mtot−Mfit, Mtot)`:** cannot switch; I checked the mirrors by inspection.
  - **Aliasing:** n/a (no index parameters).

**Findings** (none of them blocking):
1. **Test coverage, tests/adjoint/test_shot_residual.cpp:67–68, 73–76.** The liquid-centre arm (`ph_c = 1`, the `case 1` constants on adjoint lines 134 and 152) is only reached at the V2/V3 point Pc = 3e11, which also takes `bx`. So that arm is never checked against finite differences, and the "hot" case stays solid at the centre (Tc ≈ 6000 K is below the 7032/7260 K melting lines at 360 GPa). The arm only swaps plain constants, and the `eos_density`/`eos_dP` adjoints already pass V1 on phase 1, so the risk is low. Fix: add a converged liquid-centre case, e.g. Tc in [7400, 7600] K at Pc ≈ 3.6e12, with random V1 points.
2. **Note on R7 (no fix required), adjoint lines 138/168/184/252, 230–231, 238.** Some `ad<T>` locals can never receive a useful adjoint: the `rg_*` constants (−1), `yo[1]` and `yo[2]` (P0, Tsurf), and `rs_o0`. They are forced by the callees' `ad<T>&` parameters, the header comment says so, and the verified `integrate_layer_adj` does the same. The phase-table and physical constants are `double` rather than `T`, as in the forward, and every use is wrapped in `T(…)`, so there is no effect at `T = double`.

**Summary for reviewer_notes:** Matches my independent SSA/TBR/ARGS; R1–R9 clean; TBR/ARGS lines correctly formatted. The early returns are recorded as the ok1…ok13 chain, with the `bfit`/`bg`/`bm`/`bx`/`bo`/`by` branches and the three composite calls mirrored exactly. V1 ≤ 8.6e-7, V2 ≤ 6.3e-9 (condition factor 7.7) and V3 ok on all 3 cases. Non-blocking: the liquid centre (`ph_c = 1`) is tested by V2/V3 only; add a V1 case with Tc ≈ 7500 K.

Two commands were blocked by permissions: a brace-expansion grep for the callee signatures (I got the same information with separate reads) and a checksum comparison of `verify.hpp` against other trees under `/tmp/aad-study` (I used the file dates inside this tree instead). Neither affects the verdict.