## Review: lorenz_rk4_adj — APPROVE

**Do my SSA/TBR conclusions (worked out before opening the adjoint) agree?** Yes, with one difference in the ARGS line:
- **SSA:** the loop-carried `x, y, z` become `x[N+1], y[N+1], z[N+1]`, and the 21 stage values per step are stored per iteration. Recomputing them in the reverse sweep would break R1, so storing them is required.
- **TBR:** the products need `sigma.v`, `rho.v`, `beta.v` and every stage state at its reverse position, and all of them are stored. `h` is a plain `T` (R7). There is no external state.
- **Math:** only `+ - * /`, whose rows are in `partials.md` with no kink or domain notes. `/` appears only as `h/T(6)`, which is constant/constant.
- **ARGS difference:** I had all six arguments as *private*. The adjoint marks `sigma`, `rho` and `beta` as *uniform*. That fits DESIGN §8 ("a constant being calibrated"), since the Lorenz parameters are normally shared across trajectories. It doesn't change the adjoint body: the registry `shared` list is empty and nothing is wrapped. I accept it.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I compared all 24 statements per iteration, the 3 initial copies and the `out` statement. The expression text matches, the order is exactly reversed, the loop runs `N-1 … 0`, and the initial copies are undone as `z[0], y[0], x[0]` after the loop.
- **R5:** a fixed loop over the template `N`, with storage for each iteration.
- **R7:** `T(0.5)`, `T(2)`, `T(6)`, `const T h`.
- **R8:** nothing matches `= [a-z_]*;` or `= [a-z_]*\[`. All copies are `+x0`, `+z[N]`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if`. `shared = []` and nothing is wrapped in `aad::shared`.
- **Signature:** the six inputs are `ad<T>&` in place and the return value is the trailing `ad<T>& out`, matching DESIGN §4.
- **Body shape:** the body is exactly the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`. The ARGS line lists all six inputs in signature order and does not list `out`.

**Tests (run by me, Release build, `-Werror` clean):** `adjoint_lorenz_rk4` passed, 792 of 792 assertions.
- **V1:** max relative error 1.59e-9 (N=32), 9.4e-11 (N=8), 5.8e-11 (N=1), 12 points each.
- **V2:** max absolute error 2.7e-15, 4.4e-16, 1.5e-16.
- **V3:** passed for N=32, 8 and 1.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. It has hand-chosen points: the classical case, the origin fixed point, ρ = 0.5 and the equilibrium C+. With no kinks, branches or index parameters, no kink or aliasing points are needed.
- **Not checked:** I could not confirm that `verify.hpp` is unmodified. The directory is not a git repo, and my command to look at file timestamps and the device-test registration was denied by the permission policy (it was outside the build-and-test scope for Bash anyway). For the same reason I did not check whether a CUDA/V4 test exists for this function. The main agent should check both if they matter.

**Findings:**
1. `src/adjoint/lorenz_rk4_adj.hpp:12` — **format finding** (TBR line format; it does not by itself reject). The last item, `no external state written, no snapshot`, is prose: it names neither a local nor external state. The fix is to delete that item. Listing `lorenz_dt` and `h` is fine because they are locals, but they could be shortened to `h (stmt 0) R7 constant`.

**Summary for reviewer_notes:** Exact mirror of the fixed-loop RK4 with per-step SSA storage, R1–R9 clean; V1 ≤ 1.6e-9, V2 ≤ 2.7e-15, V3 ok for N=32/8/1; one format finding: remove the prose item "no external state written, no snapshot" from the TBR line.