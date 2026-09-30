## Review: hydro_rhs_adj — APPROVE

**Independent SSA/TBR agree:** yes. The one difference is harmless. For the inside-out case (b1) I expected a local `dT` followed by `dydx[2] = +dT`. The writer instead has `eos_dTdm` write straight into the output slot `dydx[2]` (line 33) and mirrors it with `eos_dTdm_adj(…, dydx[2])` (line 45). That is textually mirrored and matches the callee's contract (it uses the seed, sets it to 0 and recomputes the value), so it is equivalent.

My step-1 conclusions, confirmed against the file:
- **Locals:** `rho` (a nested `eos_density` call on values), `b1 = (dir > 0)` recorded once, and on the outside-in arm `menc = Mtot - x` (a local, because the callee's adjoint needs an lvalue) and `dTdm`, negated into `dydx[2]`. All are single-assignment and stay live.
- **Storage:** no loops and no external state updated in place, so no per-iteration storage or snapshots.
- **Argument classes:** x, y, Mtot, rho_guess and dydx are all private; `shared = []`.
- **Math used:** `+ - * /`, unary `-`, and `pow(u, c)` with c = 4. All have rows in partials.md and none has a kink note that applies.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `menc` and `dTdm` are declared before the branch and assigned only on the outside-in arm, where they are also the only reads. `ad<T>` default-construction zeroes `.a` (`ad.hpp:25`), so neither starts with a stray adjoint. Each `dydx[k]` is assigned once per path, `out` once, and no input is ever assigned.
- **R3:** the reverse sweep mirrors the forward exactly. `adj(out)` comes first, each arm is reversed in full, and `eos_density_adj` runs last, after every use of `rho` has added into `rho.a`.
- **R4:** the reverse sweep reuses the recorded `b1`. `dir` is a plain `int`, so there is no `.v` to read.
- **R7:** all constants are written `T(1)`, `T(-1)`, `T(4 * pi)`, `T(±G)` and `T(4)`, with the forward's `constexpr` pi and G.
- **R8/R9:** the greps for a bare copy on a right-hand side, device primitives, `#if`, `shared` and `std::` all returned nothing.
- **Signature (§4):** `(x, y[3], Mtot, rho_guess, int dir, int phase, dydx[3], out)`. Positions are kept, the array output is `ad<T> (&)[3]`, and the returned density is the trailing `out`.
- **TBR/ARGS format:** exactly two lines. The TBR line lists locals only. The ARGS line names the inputs and the `dydx` slots in signature order and correctly leaves out `out`.

**Tests (as run by me):** `adjoint_hydro_rhs` passes: 3/3 test cases, 50,560/50,560 assertions.
- **V1:** max relative error 6.6e-9 on all 32 runs (every phase × dir = ±1). The value is the same everywhere because a phase-independent output sets the maximum.
- **V2:** every run passes with condition factor 1. The absolute errors (up to 0.25) are power-of-two rounding steps on inner products of order 1e11, within the harness's scaled bound.
- **V3:** ok on every run; no failure line appeared.
- **Registry:** `check_stale.py` reports "registry OK", and `hydro_rhs` is not stale.

**Test content:**
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own.
- **Domains:** r is in [1.5, 3] (so r > 0), and Mtot is always greater than x.
- **Branches and kinks:** both values of `dir` are covered for all 12 phases. The Ice VI/VII random domains stop short of T = 300. The V1 hand points at T = 299 and 301 are more than 10h from that kink; T = 300 itself is used only in V2/V3. For the callee's r < 1 switch, r = 0.5 is used for V1 (more than 10h away) and r = 1 only for V2/V3. The phase-1 below-P0 arm has V1 points at P = 5e5 and V2/V3 points near 1e6.
- **Aliasing:** no indices are parameters, so no aliasing case is needed.

**Findings:** none.

**Not done — two commands were blocked by permissions:**
1. **Hash check on `verify.hpp`:** I wanted to compare it by hash against other copies to confirm it is unmodified. That was denied, so I haven't independently confirmed that it's unmodified. The test does include it by name and states no tolerance of its own.
2. **Build command:** my first build used a wrong target name (`test_hydro_rhs`), so that first run may have used an old binary. I then rebuilt the correct target (`adjoint_hydro_rhs`, "Built target"). All the results above come from reruns after that rebuild.

**Summary for reviewer_notes:** Independent SSA/TBR agree; eos_density on values into local rho with eos_density_adj last, dir>0 recorded in b1, eos_dTdm_adj mirrored into dydx[2] (inside-out) or via locals menc/dTdm (outside-in); R1–R4, R7–R9 ok (R5/R6 n/a), TBR/ARGS in format; V1 ≤ 6.6e-9, V2 ok (factor 1), V3 ok for all 12 phases × dir ±1, with hand points at T = 299/300/301 (Ice VI/VII), r = 0.5/1, below-P0 and a realistic interior point. No findings.