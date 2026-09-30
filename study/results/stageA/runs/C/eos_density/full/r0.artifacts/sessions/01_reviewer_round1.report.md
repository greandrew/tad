## Review: eos_density_adj — APPROVE

**Independent SSA/TBR agree:** yes. My step-1 list matches the adjoint:
- **Constants and recorded bools:** the phase table (mmol, V0, P0) is R7. The bools `b_in`, `b_rng`, `below_P0` (from `Pg.v`) and `reset` are recorded once. `d_guess` is a plain `T` that only decides a predicate.
- **Start and loop:** `Pg` is live, and `rho[0]` has two arms (reset or `+rho_guess`). The loop is bounded under the forward's `max_iter = 100` with `n` recorded once. Each iteration stores `rho`, `rn`, `f`, `df`, `fn`, `dfn`, `pn` and `pl`, and records the bools `bN`, `bl`, `bh` and `cv`.
- **Arguments:** P, Temp and rho_guess are private. Nothing is shared or uniform, and the output is not on the ARGS line.
- **Only difference:** the adjoint adds a value copy `rho0[i] = +rho[i]`. This is the forward's `const S rho0 = rho` in SSA form, so it is correct.
- **Math functions:** `/`, `*`, `-` and `abs`. `abs` appears only in the `.v` convergence predicate, so no partials.md row is needed. The composite calls are `eos_press` and `eos_dP`, both `verified` in the registry.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** every reverse block mirrors the forward in reverse order, including the three-way limiter arms, the `bN` arms and the `below_P0` arms. Each composite `x = g(a.v, …)` becomes `g_adj(a, …, x)` at the mirrored position.
- **R4:** every predicate, including `cv`, is computed from `.v`. None is re-evaluated in the reverse sweep.
- **R5:** the storage is `[max_iter(+1)]`, the loop breaks on `cv || !finite`, and the reverse loop runs `n-1 … 0` with no exit test.
- **R8:** the grep finds no bare `ad<T>` on any right-hand side; every hit is a constant, a control integer or a full expression.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared` (the registry's `shared = []`).
- **Signature:** (P, Temp, rho_guess, phase, out) follows DESIGN.md §4. Renaming T to Temp is required because T is the template parameter.
- **Format:** exactly two lines, `// TBR:` and `// ARGS:`. The TBR line names no inputs, and the ARGS line lists the three inputs in signature order without the output.

**Tests (run by me with `ctest -R adjoint_eos_density -V`):**

| Check | Result |
|---|---|
| V1, max rel err | 2.0e-10 (Fo); all other cases 3e-21 to 1.3e-13 |
| V2, max abs err | 2.3e-16, condition factor 1 on all 8 cases |
| V3 | ok on all 8 cases |
| Suite | 1116/1116 assertions pass |
| `primal_eos_density` | passes |
| `check_stale.py` | "registry OK" (eos_density is not stale) |

The test includes `verify.hpp` and sets no tolerance of its own. The domains keep P ≥ 0 and stay 10h away from P = 0, P = 1e6 and rho_guess = 0.5. There is a separate below_P0 case (phase 1, P ≤ 9e5) with guesses on both sides of 0.5. V2 and V3 add points exactly on the thresholds. An aliasing case is not needed because no index is a parameter.

**Findings:** none.

**Two things I could not do or am leaving open (neither blocks approval):**
1. **`verify.hpp` checksum:** the command comparing it against other study trees was denied because it needed approval, which this session can't give. So "unmodified" is checked only in that the harness prints its standard V1/V2/V3 lines. The main agent can confirm it with a checksum if needed.
2. **Zero-seed NaN:** `adj()` doesn't skip propagation when the seed is zero. So if a Newton stage that the limiter throws away had a non-finite value, or non-finite `eos_press`/`eos_dP` partials, the gradient would come out NaN (0·NaN) even though the output is finite. That is what the canonical mirror produces, so it is not a rule violation. I didn't see it happen: V2 agrees with the tangent across the whole sampled domain. It's worth keeping in mind for callers that pass very poor guesses.

**Summary for reviewer_notes:** Bounded Newton adjoint (cap 100, n recorded, per-iteration storage for rho/rn/f/df/fn/dfn/pn/pl and bools bN/bl/bh/cv) mirrors the forward exactly, with eos_press_adj/eos_dP_adj at mirrored positions and the start/below_P0/limiter branches recorded once. V1/V2/V3 pass on all 7 phases plus a below_P0 case, with threshold points in V2/V3. No format findings.