I stopped at step 4 without writing any files. The forward function needs a composite-call form that the canonical forms don't define, and the skill says to stop and report in that case rather than improvise.

## rkf45_step_adj
Files: none written or changed. `adjoints.toml` is untouched: the `rkf45_step` entry is still `pending` with an empty hash, and I did not run `--update`.

SSA (steps 1–3 done; i = 0..2 is a fixed loop over independent elements, so no storage is needed):
1. `g0 = +rho_guess`
2. `yt2[i] = y[i] + T(ah0) * h * k1[i]`
3. `x2 = t + T(ah0) * h`
4. `rho2 = hydro_rhs(x2.v, yt2.v, Mtot.v, g0.v, dir, phase, k2)` ← **blocked**
5. `b2 = magrathea_finite(rho2.v)`; `if (b2) g1 = +rho2; else g1 = +g0;`
6. `yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i])`
7. `x3 = t + T(ah1) * h`
8. `rho3 = hydro_rhs(x3, yt3, Mtot, g1 → k3)` ← **blocked**
9. `b3`, `g2` (same shape as 5)
10–13. `yt4[i]`, `x4`, `rho4`/`k4` ← blocked, `b4`/`g3`
14–17. `yt5[i]`, `x5 = t + T(ah3) * h`, `rho5`/`k5` ← blocked, `b5`/`g4`
18–21. `yt6[i]`, `x6`, `rho6`/`k6` ← blocked, `b6`/`g5`
22. `y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i])`
23. `x7 = t + h`
24. `rho7 = hydro_rhs(x7, y1, Mtot, g5 → dydt_out)` ← **blocked**. The output slot `dydt_out` is the call's output directly.
25. `b7`, `g6`
26. `err[i] = h.v * (T(ec1) * k1[i].v + …)`. This is a plain `T` output with no reverse statement (R7).
27. `out = +g6`

TBR: `g0..g6` live; `b2..b7` recorded once from `.v` (R4); `x2..x7` live; `yt2[i]..yt6[i]` live; `rho2..rho7` live; `k2[i]..k6[i]` live; `y1[i]` and `dydt_out[i]` are pure output slots, each written once. `y1` is read by statement 24 only after it is written, so it needs no snapshot. `err[i]` is a non-differentiated output. No external state is updated in place.

Args: t: private, h: private, y: private, k1: private, Mtot: private, rho_guess: private, y1: private, dydt_out: private (`shared = []`).

Depends on: hydro_rhs

Tests: not run. No adjoint or test was written, so there is no V1, V2 or V3 output.

Status: pending (unchanged; not moved to `review`)

Judgement calls: I stopped instead of improvising. Here is exactly what is missing.

- **The problem:** `hydro_rhs` takes an array input (`const S (&y)[3]`) and an array output slot (`S (&dydx)[3]`) as well as returning a scalar. The only composite form defined is `ad<T> u = g(a.v, b.v, c);` ↔ `g_adj(a, b, c, u);`, with scalar arguments and a scalar result (`aad-semantics` SKILL.md "Composite call", DESIGN.md §4). Every existing composite adjoint (`hydro_rhs_adj`, `ring_fractions_adj`, `eos_*_adj`) only calls scalar callees.
- **Why I can't just write it:** calling `hydro_rhs` on values needs extra statements that no canonical form allows:
  - plain-`T` copies of the inputs, e.g. `T yv2[3] = {yt2[0].v, yt2[1].v, yt2[2].v};`
  - a plain-`T` output array `T kv2[3];`
  - value transfers `k2[i] = kv2[i];`

  Those transfers can't be mirrored. `adj(k2[i]) = kv2[i];` would zero `k2[i].a` before `hydro_rhs_adj(x2, yt2, Mtot, g0, dir, phase, k2, rho2)` reads it, which gives a wrong adjoint. Leaving them unmirrored breaks R3 ("Nothing else appears in the reverse sweep") and would be reported by the reviewer.
- **What would unblock it (for the main agent or user to decide):** a normative composite-call form for array arguments, added to DESIGN.md §4 and to `aad-semantics` in the same change. For example: plain-`T` staging arrays plus value transfers declared part of the forward call with no mirror, and `g_adj` on the `ad<T>` arrays at the mirrored position. Or a library helper in `include/aad/` that stages array values for a call. Both are outside what I may change.
- **Once unblocked:** the rest is mechanical per the SSA and TBR above.
- **Knock-on effect:** `evolve_step` (which calls `hydro_rhs` with arrays at its line 82, and also depends on `rkf45_step`) and `integrate_layer` hit the same gap.

Relevant paths:
- /tmp/aad-study/C-rkf45_step-full-r2/src/forward/tierC/rkf45_step.hpp
- /tmp/aad-study/C-rkf45_step-full-r2/src/adjoint/hydro_rhs_adj.hpp
- /tmp/aad-study/C-rkf45_step-full-r2/.claude/skills/aad-semantics/SKILL.md
- /tmp/aad-study/C-rkf45_step-full-r2/DESIGN.md
- /tmp/aad-study/C-rkf45_step-full-r2/adjoints.toml