## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint, I expected per-step state arrays `x/y/z[N+1]` starting from `+x0/+y0/+z0`, with all 21 stage locals stored per iteration, because every product needs its operands' forward values in the reverse sweep. I also expected `h` to be a plain `T` constant, the output to be `out = +z[N]`, and no external state or snapshots. The only math is `+ - * /`; all have rows in partials.md and none has a kink or domain note. The adjoint matches all of this. On the ARGS line, sigma, rho and beta are `uniform`, one of the two classifications I considered acceptable. It agrees with the registry (`shared = []`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each array element is assigned once, inputs are never assigned, and `out` is assigned once (line 69).
- **R2:** the LHS is always `x[n+1]` while the RHS reads `x[n]`.
- **R3:** I compared lines 73–96 with lines 44–67 by eye. The expression text is identical, the order is exactly reversed, `adj(out) = +z[N]` comes first and `adj(z[0]) / adj(y[0]) / adj(x[0])` come last. My mechanical diff was blocked by the permission prompt, so this comparison is manual.
- **R5:** fixed loop with template `N`; the reverse loop runs `N-1 … 0` with no exit test.
- **R7:** constants are `T(0.5)`, `T(2)`, `T(6)`, plus `const T h` from a `constexpr double`.
- **R8:** every hit of the bare-copy grep is the first operand of a compound expression, not a copy. Value copies are written `+x`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens, and none are needed.
- **Signature:** `template <int N, class T>`, the six inputs in forward order, then the trailing `ad<T>& out`. Correct.
- **TBR block:** exactly two lines. The TBR line names locals only (no inputs); the ARGS line lists the six inputs in signature order and not `out`. Format is fine.

**Tests (run by me, `ctest -R adjoint_lorenz_rk4 -V` after a full rebuild):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=32 | 1.59e-9 | 2.66e-15 | ok |
| N=1 | 5.82e-11 | 1.53e-16 | ok |

- 528/528 assertions passed, and `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. It calls `verify::v1/v2/v3` directly (needed for the `<N>` template argument), which does the same as `AAD_VERIFY_ADJOINT` and is also done in other test files.
- The domains are sensible, there are no kinks to cover, and aliasing doesn't apply. The four hand-picked points are: the classic start (1, 1, 1), the origin equilibrium, the nontrivial equilibrium C+, and a run with rho = 0.5.
- **V4 was not run:** only the host `build` tree exists, with no CUDA trees. DESIGN §9's condition-aware V4 bound applies to this function once a GPU tree exists.

**Findings:** none. The permission prompt auto-denied two of my commands (a process-substitution diff and an `ls`/`nvidia-smi` probe). I fell back to the manual R3 check above and to listing the build directories.

**Summary for reviewer_notes:** Fixed-loop RK4 adjoint with per-step storage of all states and stages; exact mirror, R1–R9 clean, TBR/ARGS well-formed (sigma/rho/beta uniform); V1 1.6e-9, V2 2.7e-15, V3 ok for N=32 and N=1; V4 not run (no CUDA tree).