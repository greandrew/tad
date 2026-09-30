## Review: shot_residual_adj — REJECT

The adjoint is numerically correct and every test passes. I'm rejecting it for one small R7 violation: `rho1` is kept as an `ad<T>` whose adjoint is always zero. The fix is a few lines and changes no result.

Independent SSA/TBR agree: **no**. One difference: `rho1`. In the forward (line 95) it is only used in the finiteness check at line 96, so no derivative ever reaches it. It needs no storage and should be a plain `T`, computed on values with no reverse statement. The adjoint's TBR line calls it "rho1 (stmt 21) live". Everything else matches my own analysis:
- **Recorded bools:** the fitting-mass bump (`bf`), the density-guess branch (`bg`), the mantle leg (`bm`), the core leg (`bc`), the two extrapolation branches (`bxi`, `bxo`) and the failure guards `sA`…`sM`.
- **Phi merges:** the ones over the second legs and the extrapolation branches.
- **Plain `T` values:** `Mprev`, `Tprev`, `Mnext`, `Pnext`, `Tnext` and `rho_surf`.
- **Storage:** no snapshots and no per-iteration storage in this body; the loops live inside `integrate_layer_adj`.
- **ARGS:** Rp, Pc, Tc, M, fc and F all private; nothing shared.
- **Math functions:** `min`, `cbrt` and `pow(u,c)` have rows in `partials.md`; `abs` is only used on values.

Rules: R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 **violation** (finding 1) · R8 ok · R9 ok
- **R1:** F is written once per path, the success arm or the NaN arm.
- **R3:** checked statement by statement. It covers the four `integrate_layer_adj` calls, the four `eos_density_adj` calls and the `eos_dP_adj` call, with forward argument order, the phi merges and the extrapolation arms.
- **R5:** the only loops of its own are fixed element loops, mirrored in reverse.
- **R9:** no `shared` arguments.
- **Signature (§4):** AAD_HOST, the R7 parameters stay in place, and F is `ad<T>(&)[3]`.
- **TBR/ARGS format:** two lines. No inputs appear on the TBR line. The ARGS line lists Rp, Pc, Tc, M, fc and F in signature order and leaves out the R7 parameters.
- **Constant `ad<T>` slots:** `gc`, `gi0`, `gi1`, `go1`, `rs_o0` and `yo[1..2]` hold constants in `ad<T>` locals only because the callees' `ad<T>&` slots require it. That is acceptable.

Tests: I ran `adjoint_shot_residual` myself (189 s).

| Check | Earth-like case | Fitting-mass case |
|---|---|---|
| V1 max rel err | 4.61e-7 (8 points) | 8.02e-7 (10 points) |
| V2 max abs err | 9.31e-10 (condition factor 18.96) | 1.15e-14 (condition factor 1) |
| V3 | ok | ok |

823/823 assertions passed. V4 does not apply (host-only).

The test uses the shared `verify.hpp` checks and sets no tolerance of its own. Domains respect 0 < fc < 1. The hand-picked points cover:
- **The fitting-mass flip:** V1 points at fc = 0.2 ± 1.2e-4, which also covers the `min` kink at fc = 0.2 (hidden inside the flip window). They sit 2e-5 from the flip, more than 10h (about 1.2e-5).
- **V2/V3 points:**
  - fc = 0.2, 0.2001 and 0.1999 (on the flip)
  - fc = 0.15 (the mantle leg without the bump)
  - Pc = 1e11 and 3e11 (inside-out extrapolation)
  - Rp = 3e8 (outside-in extrapolation)
- **Extrapolation branches:** they get no V1 points, and that is correct. They read the grid point before the last one, which the forward documents as not differentiated.
- **Not reached:** the `bg` branch and the `M1` `min` kink, both documented as such.
- **No aliasing case needed:** no indices are parameters.

Findings:
1. `src/adjoint/shot_residual_adj.hpp:59, 147, 417, 35`, R7 (and the TBR line). `rho1` is an `ad<T>` with a dead adjoint: its only use is `magrathea_finite(rho1.v)` in `sC`. Its mirror at line 417 is a full `eos_density_adj` call that always gets a zero seed. No result changes, but it is wasted work, and no test can catch it.
   **Fix:**
   - Delete the declaration at line 59 and the assignment at line 147.
   - After the `sB` block, add `const T rho1 = sB ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);`, the same treatment as `rho_surf` at line 222.
   - Delete `eos_density_adj(P1, T1, rho_s, ph_c, rho1);` at line 417.
   - On the TBR line, change `rho1 (stmt 21) live` to `rho1 plain T (R7)`.
   - Re-run `adjoint_shot_residual`; the numbers should not change.

Summary for reviewer_notes: REJECT — R7: rho1 (used only in the sC finiteness check) is an ad<T> with a dead adjoint mirrored by a zero-seed eos_density_adj call; make it plain T like rho_surf and drop line 417. Otherwise the mirror is exact; V1 ≤ 8.0e-7, V2 ok (9.3e-10 at cond 18.96 / 1.2e-14), V3 ok.

Two of my Bash commands (an `ls` and a `grep` over the source tree) were blocked because they needed approval, which isn't available in this session. I read those files with the Read tool instead, so the review is complete.