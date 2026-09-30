## Review: hydro_rhs_adj — APPROVE

Independent SSA/TBR agree: **yes.** Before opening the adjoint I derived the same statements: the `eos_density` result as a live local `rho`; `b0 = (dir > 0)` recorded once; a local `mx = Mtot - x` for the composite argument in the `dir ≤ 0` arm; and `dTm` negated into `dydx[2]` in that arm, while the `dir > 0` arm writes `eos_dTdm` straight into `dydx[2]`. `eos_density_adj` runs last, so `rho` has collected its full adjoint first (seed, `dydx[0]`, `dydx[2]`). Nothing is stored or snapshotted: `dydx` is a pure output. All arguments are private and the return output is not listed. The only math functions are arithmetic and `pow(u, c)`, which has a row in `partials.md` with no kink note. The kinks come from the callees: `eos_dTdm`'s r < 1, and `eos_density`'s reset start, below_P0 and Newton count. The writer's TBR/ARGS lines match all of this.

Rules: R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** `mx` and `dTm` are declared outside the branch and assigned only in the `dir ≤ 0` arm. Each `dydx[k]` and `out` is assigned once per path, and no input is ever assigned.
- **R3:** The reverse sweep is the exact mirror, forward lines 23–38 against reverse lines 40–52, with the same expression text on every mirrored pair (28/44, 29/43, 32/50, 33/49, 34/48, 36/46). Each call `g(…​.v)` is paired with `g_adj` at the mirrored position, with arguments in forward order.
- **R4:** `b0` is computed once, from the plain `int dir`.
- **R6:** `dydx` elements never appear on any right-hand side.
- **R7:** Constants are `T(1)`, `T(-1)`, `T(4 * pi)`, `T(±G)` and `T(4)`, with `pi` and `G` as `constexpr double` inside the forward sweep, the same as in the verified `eos_dTdm_adj`.
- **R8/R9:** The greps for bare copies, atomics, `__shfl`, `__sync`, `#if` and `shared` all came back empty. The registry `shared` list is `[]` and nothing is wrapped.
- **Signature:** `(x, y[3], Mtot, rho_guess, dir, phase, dydx[3], out)` matches DESIGN.md §4.
- **Body shape:** exactly the TBR/ARGS lines, then the forward sweep, then the reverse sweep.
- **TBR/ARGS format:** two lines, `;`-separated items. The item describing `dydx` as pure output slots has a verified precedent (`frac[i]`). ARGS lists inputs and array output slots in signature order and leaves out `out`.

Tests (I ran `ctest -R adjoint_hydro_rhs -V`; all 3 test cases and 10644 assertions pass):
- **V1:** max relative error ≤ 2.5e-8 across 16 cases (7 phases × dir = ±1, plus two centre cases with r < 1).
- **V2:** passes for every case; the absolute errors are small relative to `scale`.
  - The outputs are rescaled exactly by 2^40–2^190, so the inner products reach about 1e29. The absolute errors of up to 2e17 are relative errors of roughly 1e-15 to 1e-13.
  - The harness's condition factors range from 1 to 1490 (Fo).
- **V3:** ok for all 16 cases.
- **Registry:** `check_stale.py` reports "registry OK" and does not flag hydro_rhs as stale.

Test content:
- It includes `verify.hpp` and sets no tolerance of its own. I could only check that `verify.hpp` is unmodified indirectly: its mtime (10:32) is hours before this derivation (16:00). The hash comparison against the other study trees was blocked by a permission prompt, since this session has no way to approve one.
- The domains respect the function's constraints: r > 0 (r = 0 excluded) and Mtot − x ≥ 1e27 (≥ 50 g in the centre cases).
- Both `dir` arms are tested for every phase.
- eos_dTdm's r = 1: V1 is at r = 0.5, which is ≥ 10h from the kink, and V2/V3 add r = 1 − 1e-7 and r = 1.
- eos_density's reset threshold is covered by ρ_guess = −1 and 0.5, and the domains [−1, …] span both sides.
- Phase 1's below_P0 threshold is covered at P = 1e6 µbar, and P = 0 appears for several phases.
- No indices are parameters, so an aliasing case is n/a.

Findings: none. One non-issue for the record: in the `dir ≤ 0` arm, the `dydx[1]` statement repeats `(Mtot - x)` instead of reading `mx`. This matches the forward text, mirrors exactly, and is correct.

Summary for reviewer_notes: Exact mirror with the dir > 0 branch recorded in b0, eos_density_adj last (after rho collects the seed plus the dydx[0] and dydx[2] contributions), and eos_dTdm_adj mirrored in both arms (Mtot − x as the SSA local mx, the negated result as dTm). V1/V2/V3 pass on all 7 phases × dir = ±1 plus r < 1 centre cases, with threshold points at r = 1, ρ_guess = 0.5 and below_P0. No format findings.