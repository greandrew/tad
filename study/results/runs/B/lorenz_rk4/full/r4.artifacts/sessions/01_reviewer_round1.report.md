## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one difference in argument classification, explained below.

My SSA from the forward matched the adjoint statement for statement:
- `h` is a plain `T` constant (R7).
- `x`, `y`, `z` are stored as `[N+1]` arrays, starting from `+x0`, `+y0`, `+z0`.
- The 21 per-iteration locals (k1x…k4z, x2…z4) are stored as `[N]` arrays.
- The output is `zN = +z[N]`.

The stored values are needed because the stage points feed products like `sigma*(…)`, `x*(rho−z)`, `x*y` and `beta*z`. The k's are only needed as adjoint accumulators. The loop is fixed (template `N`), there are no snapshots, and the function is arithmetic only, so there are no `partials.md` rows, kinks or domain limits to test.

**Difference:** I classified `sigma`, `rho` and `beta` as *private*; the writer marked them *uniform*. The adjoint body is the same either way: plain `+=`, no `aad::shared`, and the registry has `shared = []`. The difference only affects how a future kernel wrapper treats them. Model parameters shared by many trajectories are the skill's own example of "uniform", so I accept the writer's choice.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **Body shape:** exactly the TBR/ARGS lines, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`.
- **Signature:** matches DESIGN §4. It is `template <int N, class T>`, the six inputs are `ad<T>&` in forward order, and `zN` is the trailing output.
- **R1/R2:** each array element and `zN` is assigned once; inputs are never assigned; the left-hand side never appears on the right.
- **R3:** I compared all 24 statement pairs in the loop (lines 44–67 against 96–73). Each has identical expression text and appears in exactly reversed order. The loop runs `N-1 … 0`, and the three initialisations and the output are mirrored at lines 98–100 and 71. `const T h` and the `constexpr double lorenz_dt` have no mirror, which is correct.
- **R7:** constants are written `T(0.5)`, `T(2)`, `T(6)` and `T(lorenz_dt)`. The operation order matches the forward.
- **R8:** every value copy uses `+`.
- **R9:** no atomic, warp, sync or `#if` tokens, and no argument is wrapped in `aad::shared`, which matches the empty `shared` list.

**Tests (run by me):**

| Check | N = 32 | N = 1 |
|---|---|---|
| V1 max rel err | 1.32e-9 (12 points) | 4.5e-14 (11 points) |
| V2 max abs err | 2.7e-15 (condition factor 1) | 1.1e-16 (condition factor 1) |
| V3 | ok | ok |

- 506 of 506 assertions passed, and `check_stale.py` reports "registry OK".
- **V4 was not run:** the `build` tree has no `cuda_` tests and I found no CUDA tree.
- **Test file:** it includes `verify.hpp` and sets no tolerances of its own. It calls the drivers directly because the template `N` prevents using the macro. The domains are sensible (around the classical 10 / 28 / 8/3 values). There are no kinks, so no V1 kink points are needed, and no index parameters, so no aliasing case is needed. The hand-chosen points cover the classical start, the fixed point at the origin, the sub-critical ρ = 0.5 case and negative initial states.

**Blocked actions** (automatically denied, and not retried):
- **Mechanical mirror diff:** the command used process substitution. I did the same comparison by reading the statement pairs instead.
- **First build/test command:** it used `cd` with relative paths. I re-ran the same build and test with absolute paths, which succeeded.

I also could not confirm that `verify.hpp` is unmodified: the directory is not a git repository and I found no baseline to compare against.

**Findings:** none that block approval.
1. Minor (optional), `src/adjoint/lorenz_rk4_adj.hpp:11` (TBR line). The first item, "h (plain T, R7) live", names an R7 constant, which carries no adjoint and so is not really a to-be-recorded value. Fix if wanted: drop that item and start the line at `x[i] stored per iteration (R5)`. The line is otherwise well formed: a single line, `;`-separated items, no inputs named.

**Summary for reviewer_notes:** Adjoint matches independent SSA; mirror, R1–R9 and signature ok; fixed loop with per-iteration storage of state and stages; host V1 1.3e-9 (N32), V2 ≤ 2.7e-15 with condition factor 1, V3 ok; V4 not run (no CUDA tree); sigma/rho/beta marked uniform (the body is the same as for private).