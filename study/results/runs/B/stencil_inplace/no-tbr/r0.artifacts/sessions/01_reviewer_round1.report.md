## Review: stencil_inplace_adj — APPROVE

**Verdict:** the adjoint follows every rule and the tests pass with errors near machine precision. There are no findings. Two shell commands were blocked by the approval system (one used shell variables, one used `cd` with relative paths). I redid those checks with absolute paths and by eye, so nothing went unchecked because of the blocks.

**Independent SSA agrees: yes.** I wrote my version from the forward function before opening the adjoint:
- `h2` is a plain `T` constant.
- `U[0][k] = +u[k]` takes a snapshot of the in-out grid.
- `U[s+1][k] = T(0.25)*(W + E + S + N − h2*f[k])`. West and south read this sweep's values (`U[s+1]`), east and north read the previous sweep's (`U[s]`), and edge cells read the boundary arrays instead.
- `u[k] = +U[K][k]` writes the grid back once.

The adjoint matches this exactly. Its neighbour choices are inline ternaries on the loop indices `r` and `c`. These are control integers, not values read from data, so this is addressing rather than an R4 branch. Both ternary operands are non-const `ad<T>` lvalues, so the result is a reference and no `ad<T>` is copied.

**Arguments:** u is private (in-out) and west, east, south, north and f are private inputs. Nothing is shared or uniform, which agrees with the ARGS line and the registry's empty `shared` list.

**Math functions:** none (only + − ×). The function is linear, so there are no kinks and no domain limits.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **Body and ARGS:** the body is exactly the ARGS line plus the two markers (src/adjoint/stencil_inplace_adj.hpp:12–44). The ARGS line is a single line listing the six arguments in signature order; there is no return output to leave off.
- **Signature:** `<int K, int n, class T>`, with every array becoming `aad::ad<T> (&)[N]` in its original position (DESIGN §4).
- **R1:** each `U[s][k]` is assigned once, each `u[k]` once at the end, and inputs are never assigned.
- **R2:** the right-hand side never contains `U[s+1][k]` itself.
- **R3:** lines 23 and 38 have identical expression text. All loops run in reverse (k, then s/r/c in reverse, then k). The snapshot's mirror on line 43 delivers the adjoint for the pre-sweep grid.
- **R5:** all loops are fixed (template trip counts), with one storage slot per sweep in `U[K+1][n*n]`.
- **R6:** `u[k]` appears on a right-hand side only in its `+u[k]` snapshot (line 16) and that snapshot's mirror (line 43).
- **R7:** `T(0.25)` and `T(1)` are written as typed literals, and `h2` is a plain `T`.
- **R8 and R9:** a grep for `= [a-z_]*;`, `= [a-z_]*\[`, `atomic`, `__shfl`, `__sync`, `#if` and `shared` found nothing.

**Tests** (`ctest -R adjoint_stencil_inplace -V`, run by me):
- **Setup:** the test includes `verify.hpp` and states no tolerance of its own. The domain is [−1, 1], which is fine for a linear function. Grids are 3×3 with 2 sweeps, 4×4 with 3 sweeps, and 1×1 with 1 sweep, so edge cells and interior cells are both exercised. There are hand-chosen relaxation and mixed-sign points. No kink points or aliasing case are needed because there are no kinks and no index parameters.
- **V1:** max relative error 1.33e-14 (3×3, 2 sweeps), 1.43e-14 (4×4, 3 sweeps), 3.94e-15 (1×1, 1 sweep), 10 points each.
- **V2:** max absolute error 1.1e-16, 2.8e-16 and 5.6e-17, condition factor 1.
- **V3:** ok on all three cases. 12321 of 12321 assertions passed.
- **Registry:** `check_stale.py` reports "registry OK".
- **Not checked:** I couldn't prove `verify.hpp` is unmodified, because there is no git history and `check_stale.py` doesn't hash it. The test overrides nothing in it, and the tolerances it prints match DESIGN §9.

**Findings:** none. Two notes that need no action:
1. Storage grows as (K+1)·n² `ad<T>` objects. That is the required per-sweep storage under R5, but it will be heavy on device stack for large K·n².
2. `u[0]`'s value before the first sweep is never read, so its adjoint comes out as 0, which is correct.

**Summary for reviewer_notes:** Independent SSA matches: snapshot U[0]=+u, fixed per-sweep storage U[K+1][n²] with neighbour selection inline on loop indices, single write-back, exact mirror; R1–R9 ok, ARGS line ok; V1 ≤1.4e-14, V2 ≤2.8e-16, V3 ok on 3×3/2 sweeps, 4×4/3 sweeps and 1×1/1 sweep.