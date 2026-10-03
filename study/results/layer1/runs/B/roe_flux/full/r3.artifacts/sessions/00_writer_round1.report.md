## roe_flux_adj
Files: `/tmp/aad-study/B-roe_flux-full-r3/src/adjoint/roe_flux_adj.hpp` (new), `/tmp/aad-study/B-roe_flux-full-r3/tests/adjoint/test_roe_flux.cpp` (new), `/tmp/aad-study/B-roe_flux-full-r3/adjoints.toml` (the roe_flux entry changed from `pending` to `review`; its hash was set by `check_stale.py --update roe_flux`, `a036d713d235…`)
SSA: 1 `rL = +qL[0]`; 2 `uL = +qL[1]`; 3 `pL = +qL[2]`; 4 `rR = +qR[0]`; 5 `uR = +qR[1]`; 6 `pR = +qR[2]`; 7 `EL`; 8 `ER`; 9 `HL`; 10 `HR`; 11 `wL = sqrt(rL)`; 12 `wR = sqrt(rR)`; 13 `ut`; 14 `Ht`; 15 `ct`; 16 `rt`; 17 `l1 = ut - ct`; 18 `l2 = +ut`; 19 `l3 = ut + ct`; 20 `dr`; 21 `du`; 22 `dp`; 23 `a1`; 24 `a2`; 25 `a3`; 26 `delta = T(roe_eps)*ct`; 27 `b1 = (abs(l1.v) >= delta.v)`, then `s1 = abs(l1)` or `(l1*l1 + delta*delta)/(T(2)*delta)`; 28 `s2 = abs(l2)`; 29 `b3 = (abs(l3.v) >= delta.v)`, then `s3` with the same two arms; 30 `w1`; 31 `w2`; 32 `w3`; 33 `F[0]`; 34 `F[1]`; 35 `F[2]`. The reverse sweep is statements 35 to 1, with the `b3` and `b1` blocks mirrored on the recorded bools.
TBR: every local (stmts 1–32) is SSA and never overwritten, so all are live at their reverse position with no storage. `b1` and `b3` are each recorded once from `.v` (R4). `F[0..2]` are pure output slots, written once and never read, so there is no snapshot. There is no external state.
Args: qL: private, qR: private, F: private (registry `shared = []`)
Depends on: none
Tests: V1 max rel err 7.39664e-11 (13 points, 3 outputs) | V2 max abs err 8.43076e-16 | V3 ok
Status: review
Judgement calls:
- **Local constants.** The forward's `constexpr double roe_gamma = 1.4; roe_eps = 0.2;` are kept as local constexpr scalars at the top of the forward sweep (R7, §8). Constants are written `T(roe_gamma - 1.0)`, not `T(0.4)`, so the forward text and the values match bitwise. They are not mirrored because they are not assignments.
- **Named copies.** The forward's named copies (`const S rL = qL[0];` …, `const S l2 = ut;`) became `+x` value-copy statements (R8), each mirrored. This follows the `ode_rk4_step` precedent. The alternative would have been to substitute them away.
- **Signature.** The adjoint signature drops `const` on `qL`/`qR`, giving `ad<T> (&)[3]` because their adjoints accumulate. This is the `ba_reproj` precedent.
- **Test point margins.** Python was denied permission, so I could not check the branch margins with a script. I derived them by hand from the Roe formulas; they are written in the test's header comment.
  - At random points every predicate is at least 0.1 from its threshold, which is more than 10h.
  - The hand points reach the entropy-fix arm of `b1` (fix1, about 0.23 from the flip), the fix arm of `b3` (fix3), `ut < 0`, and `l1 > 0`.
  - The `ut == 0` point and the `|l1| ≈ delta` point are in V2/V3 only.
- **Remaining pending entries.** `check_stale.py` prints "registry OK" with no STALE (transitive) entries. The only PENDING entries are burgers_steps, lorenz_rk4, stencil_inplace, libor_pathwise and piecewise_mix.

Nothing was committed.