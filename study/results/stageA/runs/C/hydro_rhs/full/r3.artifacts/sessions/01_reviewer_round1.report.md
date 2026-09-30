## Review: hydro_rhs_adj — APPROVE

**Independent SSA/TBR agree:** yes. My step-1 analysis, done before I opened the adjoint, gave:
- **Composite call:** `rho = eos_density(y1.v, y2.v, rho_guess.v, phase)`.
- **Branch:** `dir > 0` recorded once as a bool.
- **Arm +:** `dydx[0]` and `dydx[1]` are straight-line statements; `dydx[2]` is set directly by the composite `eos_dTdm`.
- **Arm −:** needs a local for `Mtot − x`, because the composite call must take it as an `ad<T>` lvalue, plus a local for the `eos_dTdm` value, which is negated into `dydx[2]`.
- **Return:** `out = +rho`.
- **TBR:** `rho` live; `xm` and `dT` live; `b0` recorded; no external state and no snapshots.
- **ARGS:** all private, and `shared = []` in the registry.
- **Math:** only `pow(u, c)`, which has a row in partials.md with no kink note; the rest is `+ − * /` and unary `−`.

The adjoint matches all of this. The only differences are names (`b0`, `xm`, `dT`). The TBR line also lists the `constexpr` locals `pi` and `G` as R7 constants. They are locals, so this is allowed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `xm` and `dT` are declared before the branch (so `.a` starts at 0) and assigned only in the `else` arm. Each `dydx[k]` is assigned once per path, `out` once, and no input is assigned.
- **R3:** the reverse sweep is the exact mirror:
  - `adj(out) = +rho` comes first.
  - In each arm the statements run in reverse with identical expression text (hydro_rhs_adj.hpp lines 29↔45, 30↔44, 33↔51, 34↔50, 35↔49, 37↔47).
  - `eos_dTdm` becomes `eos_dTdm_adj` in the same position, with argument order matching the callee's signature.
  - `eos_density_adj(y[1], y[2], rho_guess, phase, rho)` comes last.
- **R4:** `b0` comes from the int `dir` and is reused unchanged in the reverse sweep.
- **R8 and R9 greps:** no matches.
- **Signature:** matches DESIGN.md §4. `dir` and `phase` keep their positions, `dydx` is `ad<T>(&)[3]`, and the return value is the trailing `out`. `AAD_HD` matches the forward.
- **TBR/ARGS format:** exactly two lines. ARGS is in signature order and leaves out `out`.

**Tests:** I ran `ctest -R adjoint_hydro_rhs -V`; everything passes (3/3 cases, 12318 assertions).
- **V1:** 18 specs, 10–12 points each. The largest relative error is 3.9e-8 (PPv, dir+1), under the 1e-6 bound.
- **V2:** all pass. The check is relative to the rescaled output scale (verify.hpp:395), so the large absolute errors (up to 2.1e22) are expected. The largest condition factor is 731.6 (Brg, dir−1).
- **V3:** ok on all 18 specs.
- **Harness:** `verify.hpp` is included unchanged. It is the only copy in the tree and was last modified at 10:32, before the adjoint (16:09) and test (16:11) were written. The test sets no tolerance of its own; it only rescales outputs by exact powers of two so the harness's floor of 1 does not make the checks vacuous.
- **Branch and kink coverage:**
  - Both `dir` arms are tested for all 7 phases.
  - Every hand-chosen V1 point is ≥10h from a switch point.
  - The `eos_density` switches are covered: `rho_guess` = 0.6 (V1) and 0.5 (V2/V3), a below-P0 domain, and P = 0.
  - `eos_dTdm`'s r < 1 arm is covered: r = 0.5 (V1, ≥10h from r = 1) and r = 1 − 1e-7 and r = 1 (V2/V3).
  - Also tested: x = Mtot for dir = −1.
- **Aliasing:** n/a, since no index parameters.
- **Registry:** `check_stale.py` says OK, and the hash is not stale.

I couldn't compare `verify.hpp` against the copies in sibling study checkouts: that command was denied because it needed approval and nobody can grant it in this session. Its last-modified time inside this tree is my evidence that it wasn't changed.

**Findings:** none. One optional point, not a finding: `debye3`'s y = 4 kink inside the `eos_dTdm`/`eos_density` callees has no hand-chosen point here. The callees' own verified tests already cover it.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R4, R7–R9 ok (R5/R6 n/a); the dir branch is recorded in b0 and both arms mirror exactly, with eos_density_adj/eos_dTdm_adj at mirrored positions and the Mtot−x argument and negated dT as SSA locals; V1/V2/V3 pass on all 7 phases × both directions plus below-P0 and r<1 centre cases (rho_guess 0.5/0.6, r=1 and x=Mtot hand points), outputs rescaled exactly by powers of two; no format findings.