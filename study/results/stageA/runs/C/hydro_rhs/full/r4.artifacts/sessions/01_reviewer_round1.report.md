## Review: hydro_rhs_adj — APPROVE

I found no rule violations. Every check I ran passed: V1, V2 and V3 on all 30 cases, and the registry check.

**Independent SSA/TBR agree:** yes. The differences are only in wording:
- **SSA:** before reading the adjoint I worked out the same form. `rho` is a local that calls `eos_density` on values and is mirrored by `eos_density_adj`, and `out = +rho` returns it. The branch `dir > 0` is recorded once in a `bool`. In the +1 arm, `eos_dTdm` writes straight into `dydx[2]`. In the −1 arm, the locals `m = Mtot - x` and `dTdm` are declared at function scope and feed `dydx[2] = -dTdm`.
- **TBR:** `rho`, `m` and `dTdm` stay live. There is no loop, and nothing is stored or snapshotted, because `dydx` is a pure output that is never read.
- **ARGS:** `x`, `y`, `Mtot`, `rho_guess` and `dydx` are all private. `shared = []`, and `out` is correctly left off the ARGS line.
- **Math:** `pow(u, c)` with c = 4 has no kink. The kinks that need test points come from the two called functions: `eos_dTdm` switches at r = 1, and `eos_density` has a below-P0 branch, two starting-guess branches and a Newton count that can change.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 ok R7 ok R8 ok R9 ok
- **R1:** each local and output is assigned once on each path. `m` and `dTdm` are declared without a value and assigned only in the else arm. No input is assigned.
- **R3:** each reverse statement uses the same text as its forward statement, in reverse order (lines 28–38 against 40–52). Both composite calls pass the adjoint the same arguments, in the same order, as the forward call.
- **R4:** `b1` is recorded once and reused in the reverse sweep.
- **R6:** `dydx[k]` and `out` never appear on a right-hand side. `dydx[2]` appears only as the output argument of `eos_dTdm_adj`.
- **R7:** `constexpr double pi` and `G` are copied exactly from the forward, so `T(4 * pi)` gives the same bits as the forward's `S(4 * pi)`. The already-verified `eos_dTdm_adj` does the same. All literals are written as `T(...)`.
- **R8 and R9:** a grep for bare `ad<T>` copies and for `atomic`, `__shfl`, `__sync`, `#if` and `shared` found nothing.
- **Signature:** matches DESIGN §4. `y` becomes `ad<T>(&)[3]`, `dydx` becomes `ad<T>(&)[3]` as output slots, the density is the trailing `out`, and `dir` and `phase` stay in place.
- **Format:** the TBR and ARGS comments are exactly two lines, and the ARGS line lists its items in signature order.

**Tests (as I ran them):** `ctest -R adjoint_hydro_rhs` passed, with 22,498 assertions over 3 test cases. The cases cover both values of `dir`, all 7 phases, and three geometries: "outer", "centre" (the r < 1 branch) and a phase-1 below-P0 case.
- **V1:** largest relative error 3.76e-8, in m2 Fo centre.
- **V2:** passed on all 30 cases, with condition factors up to 21.1. The absolute errors look large because the outputs are rescaled by exact powers of two, the same approach as the verified `test_eos_dTdm.cpp`.
- **V3:** ok on all 30 cases.
- **Registry check:** `check_stale.py` reports `registry OK`.

**How the test is built:**
- It includes `verify.hpp` and sets no tolerance of its own. The harness constants (1e-6, 1e-12, 1e-14) match DESIGN §9.
- The input ranges respect the function's limits: `Mtot − x ≥ 1e27` in "outer" and `≥ 100` in "centre", r > 0, and P kept at least 10h from 0 and from 1e6.
- Every V1 point is more than 10h from r = 1. Points on and next to r = 1, at P = 0 and at P = 999999 appear only in V2/V3.
- No aliasing case is needed because no index is a parameter.

**Findings:** none. I have two notes that do not affect the verdict:
1. `src/adjoint/hydro_rhs_adj.hpp:18` — the TBR line also names the output slots `dydx[k]` ("pure output slots … no snapshot"). This isn't one of the listed format violations, since they are external state and not inputs, but the entry could be shortened.
2. I couldn't confirm byte for byte that `verify.hpp` is unmodified. There is no git history here, and my command to compare its hash with the other study trees in `/tmp/aad-study` was blocked (it needed approval, which isn't available in this session). I only confirmed its tolerance constants match DESIGN §9. The main agent can close this by running `sha256sum` on that file in each tree.

**Summary for reviewer_notes:** The adjoint mirrors the forward exactly (dir > 0 recorded in b1, rho a local returned as out = +rho, eos_density_adj and eos_dTdm_adj called at the mirrored positions, locals m and dTdm in the outside-in arm), and V1/V2/V3 pass on both dir arms × 7 phases × outer/centre geometries plus a below-P0 case, with outputs rescaled exactly by powers of two. No findings.