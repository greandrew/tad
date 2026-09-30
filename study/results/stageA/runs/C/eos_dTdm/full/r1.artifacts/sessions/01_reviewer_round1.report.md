## Review: eos_dTdm_adj — APPROVE

I recommend approving: the adjoint matches my own derivation, it follows all nine rules, and all three verification tests pass.

**Independent SSA/TBR agree:** yes. I worked these out from the forward before opening the adjoint:
- **Statements:** `V = T(mmol)/rho` → `gamma = T(gammainf) + T(gamma0-gammainf)*pow(V/T(V0), T(beta))` → `dTdV = -gamma*Temp/V` → recorded bool `r.v < T(1)` → either `out = T(0)`, or two composite calls to `eos_dP` (wrt 0 and 1) on `.v` values followed by the quotient.
- **What must be kept:** nothing needs storing or snapshotting. Single assignment keeps `V`, `gamma`, `dTdV`, `dP0` and `dP1` live, and `eos_dP_adj` recomputes internally.
- **Arguments:** `m`, `r`, `rho` and `T` are private; `phase` is a non-differentiated integer (R7); there are no shared or uniform arguments.
- **Math used:** `pow(u, c)` (in the table; u = V/V0 > 0 because ρ > 0), `/`, `*`, unary `-`. `debye3`, `expm1` and `exp` enter only through `eos_dP_adj`, which is already verified.
- **Kink:** the value jumps at r = 1.
- **Name clash:** the forward's parameter `T` clashes with the template parameter, so the adjoint renames it `Temp`, keeping its position. That rename is necessary.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** the phase table is plain `double`, and every switch arm, including `default`, assigns each value exactly once. `dP0` and `dP1` are declared outside the branch and assigned once, only in the r ≥ 1 arm.
- **R3:** the reverse sweep runs: the `out` quotient (same text), then `eos_dP_adj(...,1,dP1)`, then `eos_dP_adj(...,0,dP0)`, then `dTdV`, `gamma`, `V`. That is the exact reverse order. In the zero arm, `adj(out) = T(0)` clears the seed (`ad.hpp:65`).
- **R4:** the branch bool is computed once from `.v` and reused in the reverse sweep.
- **R8:** the pattern grep only hits plain-`double` constant assignments in the table (lines 29, 30, 36).
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens; the registry's `shared` list is empty.
- **Signature:** matches DESIGN.md §4: `(m, r, rho, Temp, int phase, out)`.
- **TBR/ARGS block:** exactly two lines, `;`-separated items, locals only. The ARGS line names the four inputs and correctly leaves out the scalar return output. Listing the R7 constants is unnecessary but allowed.

**Tests** (I ran them: `ctest -R adjoint_eos_dTdm -V`, 21 cases = 7 phases × interior/near/centre):
- **V1 (finite difference):** passed. Largest relative error was 6.5e-08 (6 PPv near); the other near cases were 1.8e-08, interior cases ≤ 2e-31, centre cases 0.
- **V2 (dot-product):** passed, condition factor 1 everywhere. The largest absolute error, 9.5e-06 (1 Fe liquid near), is small relative to the dot product in that regime; the other near cases were ≤ 1.9e-06, interior ≤ 1.5e-36, centre 0.
- **V3 (contract):** ok in all 21 cases. 3,840 of 3,840 assertions passed.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The declared domains keep ρ > 0, T > 0 and r ≥ 0.
- **The r = 1 kink:** hand points at r = 1.01 and r = 0.99 are 0.01 from it, where 10h is 6.1e-4 and 5.4e-5. The V2/V3 points include r = 1 exactly and r = 1 − 1e-7. The `debye3` region-switch points are reused from the verified `eos_dP` test.
- **Aliasing case:** not applicable, since no argument is an index.

**Findings:** none.

Things to be aware of, none of which block approval:
1. **Unconfirmed check:** I couldn't confirm `verify.hpp` is byte-identical to the baseline. The hash comparison against sibling study trees was blocked because it needed approval, and nothing could grant it in this session. The test file itself does not modify or override it.
2. **The `m` component is never checked numerically.** ∂f/∂m = f/m stays below about 1e-16 for every r ≥ 1, which is under the harness's absolute floor of 1 at any valid point. The test comment says so. Its correctness rests on the text of the reverse sweep, where `m` appears once as a leaf in the mirrored expression. The interior regime (dT/dm ≈ 1e-24) is likewise only a smoke test of values and the contract.
3. **Out-of-domain phase:** for a phase outside 0–6 with r < 1, the forward returns 0, but the adjoint pushes NaN·0 = NaN into `rho.a` and `Temp.a`. This happens because the mirrored `V`/`gamma`/`dTdV` reverse statements still run on NaN table values. It is outside the documented phase domain and is exactly what the mirror rule requires.

**Summary for reviewer_notes:** Exact mirror (phase table as single-assignment `double` constants, r<1 early return recorded once from `.v`, two `eos_dP_adj` composite calls in mirrored order in the r≥1 arm, T→Temp rename); V1/V2/V3 pass on all 21 cases (7 phases × interior/near/centre, V1 points 0.01 from the r=1 jump); no format findings; the m component is below the harness floor by construction.