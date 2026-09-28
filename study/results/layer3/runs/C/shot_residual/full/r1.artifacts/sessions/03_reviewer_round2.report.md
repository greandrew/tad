## Review: shot_residual_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I wrote my own SSA list, and it matches the writer's. Specifically:
- **Plain-T values:** rho1 and rho_surf feed only finiteness tests, so they are plain T with no reverse statement.
- **Forced `ad<T>` slots:** the callee adjoints take `ad<T>&`, which forces four constant slots: `rg` (the −1 density guess), `yo[1]`, `yo[2]` and `rs_o0`.
- **Merges:** the conditional layer calls merge through the `a6`/`bnm` and `a12`/`bnc` pairs, and the extrapolation arms use `+x` copies in the "unchanged" arm.
- **Early exits:** the 13 early returns become the recorded bools `a1`…`a13`. F is written once on every path: residuals under `a13`, NaN otherwise.
- **No snapshots:** there is no in-place external state.
- **ARGS:** all arguments are private (Rp, Pc, Tc, M, fc, F) and the registry's `shared` list is empty. Tsurf, P0 and ode_tol are R7 constants.
- **Math partials:** abs (predicate only), min, cbrt and pow(u, c) all have rows in partials.md.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** every block is an exact mirror, from `a13` (lines 245–261) down to `rg` (line 371). This includes the four `integrate_layer_adj`, four `eos_density_adj` and one `eos_dP_adj` calls, each at its mirrored position with the forward's argument list.
- **R5:** the only loops are fixed 3- and 4-element copy loops. The NaN loop is mirrored in reverse (line 260).
- **R7:** the four constant slots above are forced by the callee signatures, which is the precedent already accepted for `integrate_layer`.
- **R8 and R9 were checked by reading, not by grep.** My grep command was denied by the session's permission check (it needed approval and there was nobody to approve it), and Bash is reserved for building and running tests. Every right-hand side with a bare name (`yo[1] = P0`, `rs_o0 = rso_v`, `oi0[j] = oi0_v[j]`, `Mprev1 = Mprev0`, …) copies a plain `T`. There are no atomics, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`.
- **Signature:** matches DESIGN.md §4. The five `ad<T>&` inputs come first, then the three plain `T` constants in their forward positions, then `ad<T> (&F)[3]`.

**Tests (as I ran them):** `cmake --build build -j`, then `ctest -R adjoint_shot_residual -V`. It passed, taking 368 s.
- **V1** max rel err: 1.97e-7 (core fit, 9 points) · 1.76e-7 (mantle fit, 10 points) · 2.57e-7 (1 GPa surface, 8 points).
- **V2** max abs err: 4.3e-11 (condition factor 239) · 8.6e-11 (4.95) · 1.8e-12 (1).
- **V3:** ok for all three cases.
- **Registry:** `tools/check_stale.py` reports "registry OK".

**What the test covers:**
- It includes `verify.hpp` and sets no tolerance of its own. I could not diff `verify.hpp` against a baseline (there is no git and no permission to run extra commands), but its messages match the DESIGN.md §9 formats.
- The domains respect 0 < fc < 1.
- There are hand-chosen V1 points for the liquid-iron centre (ph_c = 1, in both the core-fit and mantle-fit cases). The bfit arm has a point at fc = 0.20005, which is 5e-5 from the band edge and 1.5e-4 from the min kink (both over 10h).
- Both sides of the fc = 0.2 min kinks are covered by the two domains.
- The two extrapolation arms (`bxi`, `bxo`) are tested by V2/V3 only. The test gives a justified reason: `integrate_layer`'s pressure-stop exit is a loop-count kink for V1.
- The failure exits (constant NaN) and the `bg` reset (unreachable for iron) are not covered, and the test says so.
- Aliasing: n/a, since no index is a parameter.

**Findings:**
1. **src/adjoint/shot_residual_adj.hpp:31 — TBR format finding** (does not reject on its own).
   - The last item, "no external state updated in place, no snapshot", is prose that names nothing.
   - Several items carry explanation beyond the item itself: ", value recomputed identically by eos_density_adj", ", rewritten identically by integrate_layer_adj", ", yo[1] and yo[2] constant slots".
   - **Fix:** delete the closing item and cut each item to the local plus its status, e.g. `rho_c (stmt 6) live`, `ctl_i0[j] plain T (R7)`, `yo[j] (stmt 37) live`.
2. **Note, not a violation** (lines 44–51, 60): some non-differentiated plain `T`/`int` locals are set to NaN or −1 and then reassigned once inside their guard: rho1, rho_surf, rso_v, the `ctl_*` arrays, `Mprev*`/`Tprev*`/`*next*`, and `ph_*`. They never carry an adjoint, and this matches the canonical form's `int n = NMAX` pattern for control values. The phase-table constants are `double`, as in the forward, rather than `T`.
3. **Note on the forward, not the adjoint:** the test comment reports that in the extrapolation arms the tangent (dr/dRp ≈ −302) is far from finite differences taken between step-count jumps (≈ −0.008). The adjoint matches the forward's tangent exactly (V2), so this is `integrate_layer`'s documented executed-step derivative contract. Anyone using these gradients on unconverged shots should know it.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (13 recorded alive bools, merged layer-call blocks, constant slots forced by callee `ad<T>&` signatures, rho1/rho_surf plain T); V1 ≤ 2.6e-7, V2 ≤ 8.6e-11 (condition ≤ 239), V3 ok on 3 cases incl. ph_c = 1 and bfit V1 points, bxi/bxo V2/V3 only (pressure-stop kink), failure exits and unreachable bg untested; one format finding: TBR line has trailing prose and a closing item that names nothing.