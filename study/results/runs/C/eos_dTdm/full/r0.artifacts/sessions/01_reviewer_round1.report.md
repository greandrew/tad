## Review: eos_dTdm_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked these out from the forward function before reading the adjoint, and the only differences are naming:
- My `bT`/`bc` are its `b2`/`b3`, and it also records the two phase-type checks as `b0`/`b1`.
- Where I kept the forward's constant start value of `alphaP0` (the thermal-expansion coefficient) as a plain constant `T`, it is named `alphaP0_0`.
- My `p0`/`p1` are its `dP0`/`dP1`.
- The forward's temperature parameter `T` is renamed `Temp`, because `T` is the adjoint's template parameter.

The locals that stay live are the same set I found: alphaP0_1, alpha, cp, V, gamma, dTdV, dP0 and dP1. Nothing needs to be stored or snapshotted. All four arguments are private and nothing is shared. The only math function is `pow(u, c)`, which has a row in the partials table with no kink note. The branches I expected to need test points are T = 300 K for the thermal-expansion ice phases and r = 1 cm (the centre, where the Debye result jumps to 0).

**Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok**
- **Structure:** the body is exactly the TBR/ARGS lines, the forward-sweep marker and the reverse-sweep marker. The signature is `(m, r, rho, Temp, int phase, out)`, as DESIGN §4 requires.
- **R1:** the phase table is assigned once in every switch arm, default included, and every value matches the forward. `out` is assigned once on every path, and no input is ever assigned.
- **R3:** each reverse statement has the same text as its forward statement, in reversed order: `out` → `cp` → `alpha` → the `b2` branch for `alphaP0_1`; and on the Debye path, the `b3` branch (`out`, then `eos_dP_adj(...,1,dP1)`, then `eos_dP_adj(...,0,dP0)`) → `dTdV` → `gamma` → `V`. The two `eos_dP` calls follow the composite-call form: plain values going forward, `eos_dP_adj` at the mirrored positions.
- **R4:** the four bools are computed once, `b2` and `b3` from `.v`, and none is re-evaluated in the reverse sweep.
- **R8:** my grep found no `ad<T>` object on any right-hand side. The only hit that isn't a constant is `alphaP0_1 = alphaP0_0`, and `alphaP0_0` is a `const T` constant.
- **R9:** no atomic, warp-intrinsic or `#if` tokens, and no `aad::shared`, which is correct since the registry's `shared` list is empty.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals only, no inputs. The ARGS line is `m, r, rho, Temp private`, in signature order, and leaves out the return output `out`.

**Tests (as run by me: `cmake --build build -j`, `ctest -R adjoint_eos_dTdm -V`): 2716 of 2716 assertions pass.**
- **V1:** max relative error 6.5e-8 (phase 6, PPv); the other phases are between 0 and 6e-9. All 12 phases were run.
- **V2:** max absolute error 3.4e-13 (phase 1, Fe liquid), condition factor 1 on every phase.
- **V3:** passes on all 12 phases.
- **Coverage:** V1 points sit at r = 0, 0.5 and 1.01, all at least 10h from r = 1, and V2/V3 add r = 1 exactly. For the ice phases, V1 uses T = 250 and 400 K and V2/V3 add T = 300 exactly. Debye points stay on either side of the y0 = 4 boundary of the Debye function (`debye3`) with margin, and each phase has a realistic planet-scale point.
- The test states no tolerance of its own and its input domains respect the constraints: ρ, T > 0, and r ≥ 1.5 in the random domain, which also satisfies the ice phases' r ≥ 1 requirement. No arguments are indices, so no aliasing case is needed.

**Findings: none.**

Three things I couldn't check or that sit outside this entry:
1. **`verify.hpp` not confirmed unmodified.** I tried to hash it against sibling study copies and that command was blocked for needing approval. The test includes it as-is and defines no tolerance; the file itself is unconfirmed.
2. **m is only weakly checked by V1.** At the admissible points, ∂f/∂m = f/m is at most about 3e-18, below V1's absolute floor. The test comment says so, and V2 still checks it through the dot product. This is a limit of the harness, not a rule violation.
3. **Registry staleness outside this entry.** `check_stale.py` reports `eos_density` as stale (its forward changed since it was derived), plus the downstream entries that depend on it. That concerns `eos_density`, not this function: `eos_dTdm` itself is not stale.

**Summary for reviewer_notes:** Independent SSA/TBR agree. The adjoint mirrors the forward exactly: phase table assigned once per arm, T>T0 and r<1 recorded in b2/b3, `alphaP0` split into a constant start and a per-arm local, `eos_dP_adj` called at the mirrored positions for dP1 then dP0. R1–R4 and R7–R9 ok (R5/R6 n/a), TBR/ARGS in format. V1 ≤ 6.5e-8, V2 ≤ 3.4e-13 (factor 1), V3 ok on all 12 phases, with hand points at r = 0, 0.5, 1 and 1.01 and at T = 250, 300 and 400. No findings.