## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes. Differences:
- **Stage values:** my step-1 analysis matches the adjoint exactly. It keeps the loop state as `ad<T> x/y/z[N+1]` starting from `+x0/+y0/+z0`, and stores all 21 stage locals (`k1x…k4z`, `x2…z4`) as `ad<T>[N]`. These locals are leaves in later statements, and recomputing them in the reverse loop would break R3, so storing them is required.
- **Constants:** `h`, `T(0.5)`, `T(6)` and `T(2)` are plain `T`.
- **Output:** `out = +z[N]`.
- **ARGS:** `x0, y0, z0` private and `sigma, rho, beta` uniform. My step-1 analysis allowed either private or uniform for the three parameters. Uniform is a valid choice and is consistent with the registry's `shared = []`.
- **Math:** only `+ - * /`. All have rows in `partials.md` and none has a kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each array element is assigned once, inputs are never assigned, and `out` is assigned once.
- **R2:** no statement has its LHS on its RHS; `x[n+1]` and `x[n]` are different elements.
- **R3:** checked line by line. Lines 72–95 are lines 43–66 in reverse order with the same text. Lines 97–99 mirror lines 39–41 in reverse, and line 70 mirrors line 68.
- **R5:** `N` is a template parameter and the reverse loop runs `N-1 … 0`.
- **R8:** the grep hits are all whole expressions; no right-hand side is a bare `ad<T>`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared`, which matches `shared = []`.
- **Signature:** `template <int N, class T>` with inputs in forward order and the trailing `out` matches DESIGN §4.
- **Body layout:** exactly the TBR/ARGS block, then the forward-sweep marker, then the reverse-sweep marker.
- **ARGS line:** in signature order, and does not list `out`.

**Tests (run by me, host):**
- **V1:** max rel err 5.56e-08 over 13 points (8 random + 5 hand-chosen).
- **V2:** max abs err 1.42e-14.
- **V3:** ok.
- **Overall:** 3/3 test cases, 286/286 assertions, and `check_stale.py` reports "registry OK".
- **V4:** not run, because no CUDA tree was configured in this review.
- **Test file:** includes `verify.hpp`, and the harness tolerances (1e-6 / 1e-12 / 1e-14 / 1e-14) match DESIGN §9. There is no git history here, so I could not diff it against the original; I only checked the tolerance constants. The test sets no tolerance of its own.
- **Domain:** σ∈[8,12], ρ∈[20,32], β∈[2,3.5], x0,y0∈[-10,10], z0∈[5,40], which keeps RK4 stable at dt = 0.025.
- **Hand-chosen points:** the classic start, the origin, a ±(x,y) symmetric pair, and ρ = 0.5. There are no kinks or index parameters, so no kink-distance or aliasing cases are needed.

**Findings:** one minor format note that does not by itself cause rejection. At `src/adjoint/lorenz_rk4_adj.hpp:10`, the `// TBR:` line lists `lorenz_dt` and `h`, which are unrecorded R7 constants, with prose inside the items ("constexpr double (R7), not differentiated"). They are locals, so this is not strictly outside the format, but it is noise. Fix: drop those two items and keep only the `x/y/z[n]` and stage-array "stored per iteration (R5)" items.

Two things were blocked in this session because they needed approval: a directory listing using a relative path after `cd`, and a build command using `$?`. I re-ran the same build and test steps as plain commands, so no verification was lost.

**Summary for reviewer_notes:** SSA/mirror matches independent derivation (x/y/z[N+1] + 21 stage arrays[N], R5); R1–R9 clean; host V1 5.6e-8, V2 1.4e-14, V3 ok (V4 not run); minor: TBR line lists R7 constants lorenz_dt/h.