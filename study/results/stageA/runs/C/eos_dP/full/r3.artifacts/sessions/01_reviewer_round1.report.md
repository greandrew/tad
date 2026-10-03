## Review: eos_dP_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own SSA list before opening the adjoint. The adjoint's list of statements is the same as mine, and so are its names for the renamed values: `dPth_dx0 → dPth_dx1` with `+dPth_dx0` on the non-electronic arm, `res0` then `out` on the `wrt != 0` arm, and `T → Temp` because `T` is the template parameter. Every local is single-assigned and read in place, so nothing needs to be stored or snapshotted. There is no loop in this body; debye3's loop lives inside `debye3_adj`, which is `verified` in the registry. The phase table is plain `double`/`int`/`bool` of the same types as the forward (R7). All seven cases and the default are checked against the forward. Each switch arm assigns every table local exactly once.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I compared every reverse statement's text with its forward statement (lines 141–186 against 74–136). They match exactly, in reverse order, including the nested `b0 / else-if b1 / else` branch and the `b2` arms. `Dy = debye3(y.v)` pairs with `debye3_adj(y, Dy)`, and `D0 = debye3(y0.v)` with `debye3_adj(y0, D0)`. Every statement that feeds `Dy.a`, `D0.a`, `y.a` or `y0.a` runs before the matching `debye3_adj` call or the `adj(y)`/`adj(y0)` that consumes it.
- **R4:** `bw`, `b0`, `b1` and `b2` are set once from control ints (`wrt`, `eqn`, `electronic`) and are never re-tested.
- **R8:** every hit of `= name;` is a plain R7 table or `bool` assignment, not an `ad<T>` copy.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens in the body. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature (§4):** `(ad& rho, ad& Temp, int phase, int wrt, ad& out)` is correct.
- **Format:** the body is exactly the TBR line, the ARGS line, the forward-sweep marker and the reverse-sweep marker. The TBR line lists locals only, with no inputs. The ARGS line reads `rho private; Temp private`, correctly leaving out the scalar output `out` and the R7 ints.
- **Math functions:** `pow(u,c)`, `exp` and `expm1` all have rows in partials.md with no domain problem here, since x>0 and y>0 on the domain (ρ>0, T≥300). The only composite call is `debye3`.

**Tests (as I ran them):**
- `ctest -R adjoint_eos_dP -V` passes: 14 cases (phases 0–6 × wrt 0/1), 1596 assertions.
- **V1:** worst relative error is 8.5e-10 (PPv, ∂/∂ρ). All ∂/∂T cases are at or below 4.9e-12.
- **V2:** worst absolute error is 2.1e-14, condition factor 1 for every case.
- **V3:** ok for all 14 cases.
- `check_stale.py`: registry OK.
- **V4 was not run:** no CUDA build tree is configured and there are no `cuda_` tests.
- The test includes `verify.hpp` and sets no tolerance of its own. I could not diff `verify.hpp` against a baseline (the repo is not under git), but the test defines no macros before including it.
- Every branch (wrt, eqn 0/2/4, electronic) is covered by its own case.
- I checked the debye3 region switch at y₀=4 (y=4 when T=300) by hand for phase 0. The V1 hand points sit at y₀≈3.8 and ≈4.09, about 0.6 g/cm³ from the crossing near ρ≈22.39, far more than 10h ≈ 1.4e-3. The V2/V3 points sit right at the crossing.
- The switch at y≈35.35 and the changes in the exp-sum term count only change the value by about e^{-2y} or less, far below what V1 can resolve, so they are not real kinks.
- No index parameters, so no aliasing case is needed.

**Findings:** none. One note that is not a finding: the TBR line lists the recorded bools but not the R7 table constants. Those constants are never reassigned, so they are live by construction, like the inputs, and the format does not require them.

**Summary for reviewer_notes:** Independent SSA agrees; the reverse sweep mirrors all 34 statements, the eqn/electronic/wrt branches and the two debye3 composite calls exactly. V1 (≤8.5e-10), V2 (≤2.1e-14) and V3 pass on all 7 phases × wrt, with hand points on both sides of the y₀=4 debye3 switch. V4 was not run because no CUDA tree is configured.