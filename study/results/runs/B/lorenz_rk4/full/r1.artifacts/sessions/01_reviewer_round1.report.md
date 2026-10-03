## Review: lorenz_rk4_adj — APPROVE

I approve this adjoint. It mirrors the forward exactly, breaks none of R1–R9, and passes V1, V2 and V3 at all three step counts I ran.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived it myself, and the two match:
- **Loop and state:** a fixed loop of N steps, where N is a template parameter, so no recorded count is needed. The x, y, z state is renamed into `x[N+1]`, `y[N+1]`, `z[N+1]`, starting from `x[0] = +x0` and so on.
- **Per-step locals:** each of the 21 per-step locals (k1x..k4z and x2..z4) gets its own `[N]` array.
- **What the reverse pass needs:** it reads x[n], y[n], z[n], the stage points x2..z4, and the inputs sigma, rho and beta. The k values only enter linearly, but R1 still stores them per step. There is no external state and nothing to snapshot.
- **Arguments:** x0, y0 and z0 are private. sigma, rho and beta are model parameters, so "uniform" is a valid class, and it generates the same code as private. Nothing is shared-scattered, which matches the registry's `shared = []`.
- **Math used:** only `+ − * /`, so there are no partials.md rows to check and no kinks or domain limits to cover with test points.

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1:** every array element and `zout` is assigned once, and the inputs are never assigned.
- **R2:** each left-hand side is always a different element from anything on its right-hand side (e.g. `x[n+1]` vs `x[n]`).
- **R3:** I compared all 24 statement pairs (lines 40–69 against 71–100). The expression text is identical, the order is reversed, and the reverse loop runs N−1 down to 0.
- **R5:** it follows the fixed-loop form with per-step storage.
- **R7:** `h` is a plain `T`, the literals are `T(0.5)`, `T(2)`, `T(6)`, and `lorenz_dt` is a `constexpr` scalar.
- **R8:** every right-hand side is a full expression; the only copies are the value copies `+x0`, `+y0`, `+z0` and `+z[N]`.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens and no `aad::shared`, which is correct because the registry's `shared` list is empty.
- **Signature:** `<int N, class T>`, then the six inputs in forward order, then the trailing `ad<T>& zout`.
- **Body layout:** it is exactly the TBR block plus the two sweep markers.
- **TBR/ARGS lines:** exactly two lines. The TBR line names only locals, grouped by per-step storage in the same way as the canonical fixed-loop example. The ARGS line lists all six inputs in signature order and leaves out the return output. I have no format findings.

**Tests:** the test includes `verify.hpp`, sets no tolerance of its own, and has no kinks or index arguments to cover. The domain box and the three hand points (the classical start, the fixed point C+ and the origin) are all valid. My run, after rebuilding:

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=32 | 4.8e-10 | 6.7e-16 (condition factor 1) | ok |
| N=4 | 3.0e-12 | 1.3e-16 | ok |
| N=1 | 3.7e-14 | 1.7e-16 | ok |

Doctest ran 726 of 726 assertions, and `check_stale.py` reports "registry OK". There is no device test for this function, so I did not run V4.

**Not fully checked:**
- Two permission denials stopped me. My first combined command, which searched the registry and listed the adjoint and test files, was blocked, so I read those files directly instead. A second command, meant to list the verify-adjoint skill folder, a `study` folder and the build directory, was also blocked; I read the skill file directly.
- I have no reference hash, so I could not prove `verify.hpp` is unmodified. I did confirm it contains nothing specific to lorenz.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (fixed N-step loop, x/y/z[N+1] and 21 per-step arrays, sigma/rho/beta uniform); exact mirror, R1–R9 and TBR format clean; V1 ≤4.8e-10, V2 ≤6.7e-16 (condition factor 1), V3 ok for N=32/4/1; verify.hpp integrity not hash-checked.