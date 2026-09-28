## Review: shot_residual_adj — REJECT

The adjoint body follows every rule, but the verification fails: 2 of 3 cases pass and the "core" case fails V2 and V3 with NaN adjoints where the forward-mode tangent is finite.

**Did my own SSA/TBR analysis agree?** Yes. I derived the same things before reading the adjoint:
- **SSA:** each local assigned once; the 13 early returns become recorded failure bools (`ok1`…`ok13`), and F[0..2] is assigned once per path (the residual, or NaN on failure).
- **Non-differentiated values:** `rho1` and `rho_surf` are plain `T` (they only decide predicates). Phase ids and the `ctl` values are plain too.
- **Snapshots:** none needed, since no external state is updated in place.
- **ARGS:** Rp, Pc, Tc, M, fc, F all private. The TBR/ARGS block is exactly two lines, names no inputs and has no continuation lines.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a (no loops of its own; callees are host-only) R6 n/a R7 ok (see finding 3) R8 ok R9 ok
- **R3:** I compared all 58 statements against the forward. Each mirror uses the same expression text and the same recorded bool, in reversed order. The forward's two `ok2` blocks are mirrored as two blocks. Every composite call `g(… .v …)` is matched by `g_adj(…)` with the same arguments in the same order.
- **R8:** the grep only hits plain-`T` right-hand sides (`oi1[j] = oi1_v[j]`, `yo[1] = P0`, `ctl` copies). There are no `ad<T>` object copies.
- **R9:** no atomics, warp intrinsics, `#if` or `shared` tokens; the registry's `shared = []` agrees.
- **Math functions:** min, cbrt, pow(u,c) and abs are all in partials.md. `abs` is only used inside a predicate, on values.
- **Kinks:**
  - The `M1` min would only switch at fc·M ≈ 2e-14, far outside the domain.
  - The `m_end` mins switch at fc ≈ 0.2, which sits inside the `bfit` band (|fc − 0.2| < 1e-4). The band is covered on both sides: a V1 point at fc = 0.2, 80h from each edge, and random points outside it.
  - The liquid-iron centre (`ph_c = 1`) has a V1 point 781 K from the melting line (h = 0.055 K).

**Tests (my run of `ctest -R adjoint_shot_residual -V`):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| core | 1.35e-7 | 1.34e-11 (condition factor 34) | **fail** |
| mantle | 1.52e-7 | 1.1e-14 | ok |
| extrapolation | 5.15e-7 | 5.8e-11 | ok |

The core case fails V2 at points 14 and 15: ⟨ȳ,ẏ⟩ = −1.6e6 and −4.4e7 are finite, but ⟨x̄,ẋ⟩ = NaN. V3 fails the doubling check at the same points because x̄ for Pc, Tc, M and fc is NaN. Overall: 1216 of 1226 assertions pass; ctest reports the test failed.

I could not diff `verify.hpp` against a clean copy (there is no git), but the test includes it and sets no tolerances of its own.

**Findings:**
1. **tests/adjoint/test_shot_residual.cpp:85–86 (V2/V3 fail).** At Pc = 8.7e11 and 2.2e11 with P0 = 1e5, the inside-out integration stops at `integrate_layer`'s P_stop exit, then the inside extrapolation (`bexi`) runs. There the adjoint gives NaN for Pc, Tc, M and fc, while `f<dual>` is finite. The test's own comment (lines 36–41) says these points are "kept on purpose" knowing they fail.
   - The same `bexi` statements (adjoint lines 191–196 and 334–339) give finite, correct adjoints in the extrapolation case (P0 = 1e10). The P0 = 1e5 run differs only in what the callee does at P_stop. So the NaN most likely comes from `integrate_layer_adj`, not this body. I inferred this and did not run a standalone probe.
   - This fits the `integrate_layer` registry note: its P_stop arm was "checked by inspection only, no test points".
   - **Fix:** reopen `integrate_layer` (set it to `failed`). Add a test point at its P_stop exit (dir +1, layer 0, P_stop = 1e5) and re-derive it. Then re-run this test unchanged; the `shot_residual_adj` body probably needs no edit.
2. **Coverage gap, minor, not a reason for rejection on its own.** Adjoint lines 121–122 (the `brg` arm, taken when `rho_c < 0.01`) have no test point. With iron EOS densities it looks unreachable in the domain. The failure exits (F = NaN) are also untested, although V3 could check `F.a == 0` there. **Fix:** document `brg` as unreachable in the test header, or add a point if one exists.
3. **R7 spec gap, not a violation.** Four `ad<T>` slots hold constants and have dead adjoints (lines 110/146/169/238 `ng_* = T(-1)`, 209–210 `yo[1..2]`, 217 `rs_o0`). They are unavoidable because `eos_density_adj` and `integrate_layer_adj` take `ad<T>&` in those positions, and they are mirrored correctly. **Fix:** a DESIGN.md §4 note (plus the matching aad-semantics update) that allows constant arguments to composite calls this way.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (13 early returns as recorded ok-bools, composite calls correctly mirrored); V1 ≤5.2e-7, V2 ok on mantle and extrapolation cases, but V2/V3 fail with NaN adjoints at core points 14–15 (P0 = 1e5 inside extrapolation, finite f<dual>), most likely integrate_layer_adj's untested P_stop exit — reopen integrate_layer and re-run this test unchanged.

For the main agent: set `shot_residual` to `failed` in `adjoints.toml`. Two tool calls were blocked because they needed approval: a compound grep and a `cd`-plus-grep. I got the same information with single-file greps, so the review is not missing anything.