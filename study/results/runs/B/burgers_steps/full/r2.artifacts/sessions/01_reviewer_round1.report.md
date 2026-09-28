## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I worked out the same structure it uses:
- The state is stored for every step and cell, `U[N+1][M]`, starting from `U[0][i] = +u0[i]`.
- The upwind choice is recorded per step and interface, `b[n][i]`, computed from `.v`.
- `F[n][i]` is either `T(0.5)*U[n][i]*U[n][i]` or `T(0.5)*U[n][ip]*U[n][ip]`, and the update is linear in F.
- The sum J is built from per-iteration partial sums `J[M+1]`.
- The only arithmetic whose partials need values is the squaring in F and in J, and it needs `U`. `F` and `J` are kept as SSA storage for their adjoints; their values are never read in reverse.
- Arguments: `u0` is private, and the scalar return `out` is not listed. Nothing is shared or uniform, which matches the registry's `shared = []`.
- No functions from the math library are used, only `+ - *`, so partials.md has nothing to check. The one kink is where `u_i + u_{i+1} = 0`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (fixed form) · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each `U[n][i]`, `F[n][i]` (on either branch), `J[i]` and `b[n][i]` is assigned once. `u0` is never assigned, and `out` is assigned once (line 37).
- **R3:** the reverse sweep mirrors the forward exactly:
  - `adj(out)`
  - the J loop from `M-1` down to 0, then `adj(J[0]) = T(0)`
  - for `n = N-1…0`: the U-update loop reversed, then the flux loop reversed with the same `b[n][i]` and the same text in each branch
  - `adj(U[0][i]) = +u0[i]`

  `ip` and `im` are loop-index integers. The wave speed `a` is not recomputed in reverse.
- **R4:** line 24 computes `a` as a plain `T` from `.v`, and line 25 records `b[n][i]`. The reverse sweep only reads `b`.
- **R5:** `N` and `M` are template parameters.
- **R7:** `T(0.5)` and `T(burgers_lambda)`; the `constexpr double` constant is the same scalar the forward uses.
- **R8:** value copies are written `+u0[i]` and `+J[M]`. I checked the whole file for a bare `ad<T>` on a right-hand side and found none.
- **R9:** none of the tokens `atomic`, `__shfl`, `__sync`, `#if` or `shared` appear.

**Structure and format:**
- The signature maps correctly: `template<int N,int M,class T> AAD_HD void burgers_steps_adj(ad<T>(&u0)[M], ad<T>& out)`.
- The body is exactly the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- The TBR block is exactly two lines. The TBR line names only locals, and the ARGS line reads `u0 private` with no output listed.

**Test:**
- It includes `verify.hpp` and sets no tolerance of its own.
- Domains are [-1,1], [0.2,1] and [-1,-0.2], which stay inside |u| ≤ 1 (the stability condition).
- V1 hand points (sine, shock, rarefaction) are stated to keep every wave speed at least 2.6e-3 from zero, well beyond 10h ≈ 6e-5. The V1 errors of about 1e-10 are consistent with no difference step crossing the kink.
- V2/V3 points sit exactly on the kink (`alt8` and `zero8`).
- The M=1 case makes `ip == im == i`, which covers aliasing.

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_burgers_steps -V`. 1536 of 1536 checks passed.
- **V1:** max relative error 1.2e-10 (mixed), 2.1e-11 (positive), 1.4e-11 (negative), 1.4e-10 (N16 long), 8.4e-11 (M2), 2.0e-15 (M1).
- **V2:** max absolute error at most 1.6e-14 on every spec, condition factor 1.
- **V3:** ok on all 7 specs.
- **Registry:** `tools/check_stale.py` reports "registry OK". V4 was not run (no CUDA tree was requested).

**Not checked:** I couldn't confirm that `verify.hpp` is byte-identical to its original. I have no baseline copy, and a Bash command that combined a file read with grep and ls was blocked (it needed approval, which isn't available here). I also didn't recompute the stated 2.6e-3 minimum wave speed for the mixed V1 points myself, since Bash is limited to building and running tests. I relied on the stated value and the V1 results.

**Findings:** none that block approval. One optional wording nit: at `src/adjoint/burgers_steps_adj.hpp:10`, the TBR item for `a` ("a plain T (R7), read only by the predicate, not needed in reverse") is wordier than the canonical item style. It could read `a plain T from .v, not live (R7)`. It is still a single `;`-separated item naming a local, so it is not a format finding.

**Summary for reviewer_notes:** Independent SSA/TBR agrees (U stored per step, b recorded from .v, F/J as SSA storage); reverse is an exact mirror, R1–R9 clean; V1 ≤1.4e-10, V2 ≤1.6e-14 (cond 1), V3 ok on 7 specs including on-kink and M=1 aliasing cases.