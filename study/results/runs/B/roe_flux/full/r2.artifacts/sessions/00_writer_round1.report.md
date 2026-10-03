## roe_flux_adj

I derived the adjoint, the tests pass (V1/V2/V3 below) and it is registered at `review`, ready for the reviewer. One argument classification is a judgement call you should look at (point 2 at the end).

Files:
- written: `/tmp/aad-study/B-roe_flux-full-r2/src/adjoint/roe_flux_adj.hpp`
- written: `/tmp/aad-study/B-roe_flux-full-r2/tests/adjoint/test_roe_flux.cpp`
- changed: `/tmp/aad-study/B-roe_flux-full-r2/adjoints.toml` (status `pending` → `review`, hash recorded by `check_stale.py --update roe_flux`)

SSA:
1. rL = +qL[0]
2. uL = +qL[1]
3. pL = +qL[2]
4. rR = +qR[0]
5. uR = +qR[1]
6. pR = +qR[2]
7. EL = pL/T(γ−1) + T(0.5)·rL·uL·uL
8. ER (same form, right state)
9. HL = (EL+pL)/rL
10. HR = (ER+pR)/rR
11. wL = sqrt(rL)
12. wR = sqrt(rR)
13. ut = (wL·uL + wR·uR)/(wL+wR)
14. Ht = (wL·HL + wR·HR)/(wL+wR)
15. ct = sqrt(T(γ−1)·(Ht − T(0.5)·ut·ut))
16. rt = wL·wR
17. l1 = ut − ct
18. l2 = +ut
19. l3 = ut + ct
20. dr = rR − rL
21. du = uR − uL
22. dp = pR − pL
23. a1 = (dp − rt·ct·du)/(T(2)·ct·ct)
24. a2 = dr − dp/(ct·ct)
25. a3 = (dp + rt·ct·du)/(T(2)·ct·ct)
26. delta = T(ε)·ct
27. b1 = (abs(l1.v) ≥ delta.v); s1 = b1 ? abs(l1) : (l1·l1 + delta·delta)/(T(2)·delta)
28. s2 = abs(l2)
29. b3 = (abs(l3.v) ≥ delta.v); s3 = b3 ? abs(l3) : (l3·l3 + delta·delta)/(T(2)·delta)
30. w1 = s1·a1
31. w2 = s2·a2
32. w3 = s3·a3
33. F[0] (forward text)
34. F[1] (forward text)
35. F[2] (forward text)

The reverse sweep is statements 35 → 1, each wrapped in `adj(...)`. The branches mirror as blocks on the same recorded b1 and b3.

TBR:
- Every local from statements 1–32 is single-assignment and still unchanged when the reverse sweep reads it, so nothing is stored or snapshotted.
- b1 and b3 are each recorded once from `.v` (R4).
- The `abs(l1)`, `abs(l2)` and `abs(l3)` calls are library selects, so they need no recorded bool.
- F[k] are pure output slots, written once and never read. They need no snapshot.
- There is no external state written and no loop.

Args: qL: private, qR: private, F: private

Depends on: none

Tests: V1 max rel err 1.35208e-09 (16 points, 3 outputs) | V2 max abs err 1.77636e-15 (condition factor 1) | V3 ok (679/679 assertions)

`check_stale.py` reports "registry OK", so there are no transitive STALE dependents.

Status: review

Judgement calls:
1. **Array arguments.** The adjoint signature is `roe_flux_adj(aad::ad<T> (&qL)[3], aad::ad<T> (&qR)[3], aad::ad<T> (&F)[3])`. The forward's `const S rL = qL[0]` style copies become `+qL[0]` value copies (R8). I copied the forward's `constexpr` constants `roe_gamma` and `roe_eps` into the forward sweep, as the existing `libor_pathwise_adj` does.
2. **Private vs shared-scattered (the one to check).** I classified qL and qR as private, matching the existing `shared = []` entry and the `stencil_inplace` precedent, where neighbour states are private arguments. That is only right if a kernel passes each thread its own copies of the states. If a one-thread-per-interface kernel passed neighbouring cells' arrays directly, qL and qR would be touched by more than one thread. They would then need to be shared-scattered and wrapped in `aad::shared(...)`, which means re-deriving. The forward does not say how it is called, so this needs your decision.
3. **Test points.** I could not run a scratch script here because permission was denied, so I checked the branch margins at the hand-picked points by hand, using the Roe-average sound-speed formula. They are:
   - Random points: every branch threshold is at least 0.17 away, far beyond 10h (about 7e-5).
   - Hand-picked V1 points: the Harten-fix arm of λ1 and of λ3 on each side of zero, ut < 0, supersonic flow in each direction, and the Sod shock-tube states with u = 0.05. Each is at least about 0.1 from any threshold.
   - V2/V3 only: two points sitting exactly on the `abs(l2)` kink at ut = 0.

   The Harten-fix switch is C1 but not C2, so I kept V1 points away from it too. There is no point exactly on |λ| = δ, because floating point cannot hit that exactly.

No commit was made.