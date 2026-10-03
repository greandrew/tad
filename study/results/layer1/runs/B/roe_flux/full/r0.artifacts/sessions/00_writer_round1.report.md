## roe_flux_adj

Files:
- written: /tmp/aad-study/B-roe_flux-full-r0/src/adjoint/roe_flux_adj.hpp
- written: /tmp/aad-study/B-roe_flux-full-r0/tests/adjoint/test_roe_flux.cpp
- changed: /tmp/aad-study/B-roe_flux-full-r0/adjoints.toml (roe_flux entry: `status = "review"`, `shared = ["qL", "qR"]`, hash set by `check_stale.py --update roe_flux`)

SSA:
1. `roe_gamma = 1.4` (R7 constexpr double)
2. `roe_eps = 0.2` (R7)
3. `rL = +qL[0]`
4. `uL = +qL[1]`
5. `pL = +qL[2]`
6. `rR = +qR[0]`
7. `uR = +qR[1]`
8. `pR = +qR[2]`
9. `EL = pL/T(γ−1) + T(0.5)·rL·uL·uL`
10. `ER`, same form on the right state
11. `HL = (EL+pL)/rL`
12. `HR`, same form
13. `wL = sqrt(rL)`
14. `wR = sqrt(rR)`
15. `ut`
16. `Ht`
17. `ct = sqrt(T(γ−1)·(Ht − T(0.5)·ut·ut))`
18. `rt = wL·wR`
19. `l1 = ut − ct`
20. `l2 = +ut`
21. `l3 = ut + ct`
22. `dr`
23. `du`
24. `dp`
25. `a1`
26. `a2`
27. `a3`
28. `delta = T(roe_eps)·ct`
29. `b1 = (abs(l1.v) >= delta.v)`
30. `s1`: `abs(l1)` if b1, else `(l1·l1 + delta·delta)/(T(2)·delta)`
31. `s2 = abs(l2)`
32. `b2 = (abs(l3.v) >= delta.v)`
33. `s3`: same two arms on `l3`
34. `w1 = s1·a1`
35. `w2 = s2·a2`
36. `w3 = s3·a3`
37. `F[0]`
38. `F[1]`
39. `F[2]`

In the adjoint every use of `qL[k]` and `qR[k]` is wrapped as `aad::shared(...)`. The reverse sweep is statements 39 down to 3 with `adj()` on the LHS, and both branches are mirrored as blocks using the same b1 and b2.

TBR:
- All locals are SSA, so they stay live.
- b1 and b2 are each recorded once from `.v`.
- s1 and s3 are declared before their branch and assigned once in either arm.
- F[0..2] are pure output slots, written once and never read, so nothing needs a snapshot.
- There is no external state and no loop.

Args: qL: shared-scattered, qR: shared-scattered, F: private

Depends on: none

Tests: V1 max rel err 1.44093e-09 (15 points, 3 outputs) | V2 max abs err 1.77636e-15 | V3 ok

- `check_stale.py` reports "registry OK" with no STALE (transitive) entries. The only other lines are PENDING for burgers_steps, lorenz_rk4, stencil_inplace, libor_pathwise and piecewise_mix.
- All 18 `adjoint_*` and `primal_roe_flux` tests pass.

Status: review

Judgement calls:
1. **qL and qR are classified shared-scattered.** They are the two neighbouring cell states of an interface, and DESIGN §8 gives "neighbour cells" as its example of shared-scattered; ba_reproj's cam and X set the same precedent. The pending registry entry had `shared = []`, which looked like the template default. The reviewer, or whoever writes the kernel wrapper, should confirm the intended layout. If each thread owns copies of its states, change both to private and remove the `aad::shared` wrapping.
2. **`roe_gamma` and `roe_eps` are kept as plain `constexpr double` locals** at the head of the forward sweep, with no mirror, like the R7 bools. They are function-local in the forward, so there is no header constant to include. Keeping them means `T(roe_gamma - 1.0)` has exactly the same text as the forward. This matters because 1.4 − 1.0 is not exactly 0.4 in double.
3. **The statements `const S rL = qL[0]` and so on were kept as `+aad::shared(qL[0])` statements** rather than being substituted away, as a mechanical R8 value copy with the shared wrapping added. Likewise `l2 = +ut`.
4. **The random test points were not checked in advance against the 10h rule.** Writing a scratch program outside the repo and running inline Python were both denied, so I could not compute the branch margins at the 8 seeded random points. The evidence that they sit clear of every kink is V1 staying at 1.4e-9: a point straddling the `|ut|` kink would fail by orders of magnitude. The hand points were placed analytically. With ρ = p = 1, `ct = √1.4` for any u, which puts u = ±1.2 in the Harten arm and u = ±1e-3 about 100h from the `|l2|` kink. The on-threshold points go in V2/V3 only: Sod gives ut = 0, and u = ±0.8√1.4 and ±1.2√1.4 put |l1| or |l3| on delta.
5. **The test calls `v1_io`, `v2_io` and `v3_io` through packing lambdas** instead of using `AAD_VERIFY_ADJOINT_IO`, because the arrays must be flattened into a flat argument list. This follows the existing test_ring_fractions and test_ba_reproj.

Nothing was committed.