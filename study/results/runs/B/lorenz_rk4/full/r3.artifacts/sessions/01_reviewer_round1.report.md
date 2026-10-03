## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree: yes.** There is one difference, in the ARGS classification: I classed `sigma`, `rho` and `beta` as *private*, and the writer classed them as *uniform*.
- **My SSA:** the loop-carried state becomes `x[N+1]`, `y[N+1]`, `z[N+1]`, with `x[0] = +x0` and so on. Each of the 21 stage locals (`k1x…k4z`, `x2…z4`) gets its own per-step array `[N]`. `h` is a plain `T`, the loop is fixed at `N`, and the output is `out = +z[N]`.
- **Liveness:** the reverse sweep needs the values of `x[n]`, `y[n]`, `z[n]` and the stage states `x2…z4` (for the products). The `k` values enter only linearly, so their values aren't needed. They still need their own storage because each is an SSA leaf. Nothing external is written, so no snapshot is needed.
- **Math functions:** none. Only `+ - *` and constant scaling are used, so no `partials.md` rows are needed and there are no kinks.
- **The ARGS difference doesn't reject:** *uniform* is a valid DESIGN §8 class for model constants shared across an ensemble ("a constant being calibrated"). Uniform arguments are accumulated thread-privately, so the adjoint body is the same either way, and the registry has `shared = []` under both readings. The kernel wrapper has to do a block-level reduction for these three.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each array element is assigned once, inputs are never assigned and `out` is assigned once.
- **R3:** I checked lines 73–96 against 44–67 one by one: the expression text is identical and the order is reversed. The initial copies (98–100) mirror 39–41 and `adj(out)` mirrors `out` (69/71).
- **R5:** it's a fixed loop with template `N`; the reverse loop runs `N-1 … 0` with no exit test.
- **R7:** constants are written `T(0.5)`, `T(2)`, `T(6)`, and `h` is a `const T`.
- **R8:** every grep hit for bare copies is inside an arithmetic expression; the value copies use `+x0` / `+z[N]`.
- **R9:** there are no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens, which matches the registry's `shared = []`.
- **Signature:** `template <int N, class T>`, then `x0, y0, z0, sigma, rho, beta`, then the trailing `ad<T>& out`, per §4.
- **Body shape:** the TBR/ARGS lines, then the forward sweep, then the reverse sweep, and nothing else inside the function.

**Tests (my run of `ctest -R adjoint_lorenz_rk4 -V`):** all 440 assertions passed; `check_stale.py` reports nothing stale.

| Check | N=32 | N=1 |
|---|---|---|
| V1 max rel err | 8.51e-10 (10 points) | 3.73e-14 (10 points) |
| V2 max abs err | 1.11e-15 (condition factor 1) | 2.22e-16 |
| V3 | ok | ok |

- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. `verify.hpp`'s timestamp is Sep 27 10:32, before this session.
- **Domain:** sensible (states around the attractor, parameters around the classical chaotic values). The hand points are the classical start and the origin (a fixed point).
- **Kinks and aliasing:** no kinks, so no kink points are needed. No index parameters, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/lorenz_rk4_adj.hpp:11` — **format finding** (TBR block format). It doesn't reject on its own:
   - The line lists `lorenz_dt, h R7 constants` as an item, but constants aren't recorded state.
   - It ends with prose (`no external state written, no snapshot`) beyond the `;`-separated items.
   - **Fix:** `// TBR: x[n], y[n], z[n] stored per iteration (R5); k1x..k1z[n], x2..z2[n], k2x..k2z[n], x3..z3[n], k3x..k3z[n], x4..z4[n], k4x..k4z[n] stored per iteration (R5)`

**Summary for reviewer_notes:** RK4 Lorenz adjoint mirrors the forward exactly with per-step SSA arrays (fixed N); V1/V2/V3 pass for N=32 and N=1 (V1 8.5e-10, V2 1.1e-15); format finding: the TBR line contains the R7 constants and trailing prose; sigma/rho/beta are classed uniform and need a wrapper reduction.

My first attempt to list files and grep the registry was blocked: it was a relative-path read after `cd`, which needs approval this session can't give. I redid it with absolute paths, so nothing was skipped.