## Review: integrate_layer_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my analysis from the forward alone, before opening the adjoint, and the adjoint matches it:
- **Signature:** `(m0, y0[3], h0, rho0, m_end, Mtot, T P_stop, T ode_tol, int dir, int layer, int phase0, ad (&out)[4], T (&ctl)[4])`, as I derived it.
- **ARGS:** m0, y0, h0, rho0, m_end, Mtot and out are all private. ctl is not listed, and nothing is shared, which matches the registry's `shared = []`.
- **Differentiated state stored per iteration:** m, y, h, gx, rhot, dydt, gM, gy and grho, plus per-slot storage for the halving loop and per-iterate storage for the boundary Newton loop.
- **Plain values:** pM/pP/pT, hmax, `size`, the h values after h0, and the phase/count/status integers. `size` feeds only the Newton exit test.

The one difference is that the adjoint drops the forward's pM/pP/pT stores inside the halving loop. That is correct: they are plain values, and the grid update after the loop always overwrites them before `ctl` is written.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **R1:** every deque element is assigned once per path. The loop counts `n` and `NN[i]` use the canonical "set to cap, then set at break" form. Inputs are never assigned and out[0..3] are assigned once.
- **R3:** I checked the mirror statement by statement:
  - the grid update is reversed as H, GX, GRHO, GY, GM, and the !br copies, eos_density_adj and the Newton loop run `NN-1…0`;
  - the crossing step (Xg1 back to Xmb) and the C-state copies are reversed;
  - the halving-loop body reverses its eos arm, its Fb1/rkf45 arms, Fhf, Fgx1, hydro_rhs_adj and the restore/advance arms, followed by the reversed initial copies;
  - then eos_density_adj and evolve_step_adj, and the loop-entry initialisation last;
  - every composite call passes the same arguments as its forward call.
- **R4:** all branch decisions are recorded from `.v` (`bd`, and the okA/bc/fB/bdo/fC/okD/br and Drs/Dfa/Ffin/Fb1/Fb2/Frej/Facc/Dfb deques). The reverse sweep combines them but never re-evaluates them.
- **R5:** both uncapped loops use `std::deque` storage, which is allowed because the forward and adjoint are `AAD_HOST` and the registry profile is `host`. The Newton loop is bounded by `nb_max`, and every reverse loop runs `n-1…0` with no exit test.
- **R8:** I read the whole body for bare `ad<T>` right-hand sides. Every one is `+x`, an expression, or a `T` from a composite called on values.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared` in the body.

**Format:** ok. The body is the TBR block, the forward marker, the forward sweep, the reverse marker and the reverse sweep, with nothing else. TBR and ARGS are exactly two lines. The TBR line names no inputs, and the ARGS line lists all differentiated arguments in signature order.

**Tests (run by me):** `ctest -R adjoint_integrate_layer -V` passed, 4430 of 4430 assertions, 37 s, across all 7 cases.
- **V1** max relative error by case:
  - mantle Brg-Rwd in: 3.6e-7
  - mantle Rwd-Brg out: 5.1e-7
  - core hcp-liquid in: 9.0e-7
  - core liquid out: 3.0e-8
  - the other three cases: 5e-11 to 2e-10
- **V2** max absolute error: 1.3e-15 to 1.1e-14, condition factor 1 everywhere.
- **V3:** ok in all 7 cases.
- `tools/check_stale.py` reports `registry OK`, so the forward hash is current.

**Findings** (none of these is a rule violation):
1. **Untested arms.** `tests/adjoint/test_integrate_layer.cpp:36-37` says two sets of arms are never reached: the halving loop's non-finite or rejected fixed step (`Fb1`/`Fb2`/`Frej`, adjoint lines 270-276, 285-298 and 558-574) and the NaN failure exits. I checked those arms by hand and they mirror correctly. They look almost impossible to reach from the public inputs, because they re-step inside an interval that was already accepted and finite. No fix required; a point that forces a rejected fixed step would close the gap if one turns up.
2. **Close V1 margin.** The core hcp-liquid case's V1 error of 9.0e-7 sits near the 1e-6 bound. That is consistent with the forward's documented limit, since the step control is not differentiated. It passes as-is; note it for regressions if `ode_tol` or the domains change.
3. **Constant storage type.** The boundary constants are kept in `std::deque<double>` (adjoint lines 98-101) and used as `T(cP[i])`. This keeps the forward's own `double` type, so I don't count it as an R7 finding. No fix required.

**Summary for reviewer_notes:** Matches my independent SSA/TBR/ARGS; R1–R9 clean, TBR/ARGS in format; host-only deque loops (layer, halving) and bounded Newton loop (nb_max) mirrored exactly; V1 ≤ 9.0e-7, V2 ≤ 1.1e-14 (factor 1), V3 ok on all 7 cases; halving-loop reject/non-finite arms checked by inspection only (not reachable by the tests).