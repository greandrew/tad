## roe_flux_adj
Files: written `/tmp/aad-study/B-roe_flux-full-r3/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-full-r3/tests/adjoint/test_roe_flux.cpp`; changed `/tmp/aad-study/B-roe_flux-full-r3/adjoints.toml` (the `roe_flux` entry went from `pending` to `review`, and `--update` set its `forward_sha256` to `a036d713…`).

SSA:
1. `roe_gamma = 1.4` (R7, constexpr)
2. `roe_eps = 0.2` (R7, constexpr)
3. `rL = +qL[0]`
4. `uL = +qL[1]`
5. `pL = +qL[2]`
6. `rR = +qR[0]`
7. `uR = +qR[1]`
8. `pR = +qR[2]`
9. `EL = pL/T(γ-1) + T(0.5)·rL·uL·uL`
10. `ER` (same form as 9, right state)
11. `HL = (EL+pL)/rL`
12. `HR = (ER+pR)/rR`
13. `wL = sqrt(rL)`
14. `wR = sqrt(rR)`
15. `ut = (wL·uL + wR·uR)/(wL+wR)`
16. `Ht = (wL·HL + wR·HR)/(wL+wR)`
17. `ct = sqrt(T(γ-1)·(Ht − T(0.5)·ut·ut))`
18. `rt = wL·wR`
19. `l1 = ut − ct`
20. `l2 = +ut`
21. `l3 = ut + ct`
22. `dr = rR − rL`
23. `du = uR − uL`
24. `dp = pR − pL`
25. `a1`
26. `a2`
27. `a3`
28. `delta = T(roe_eps)·ct`
29. `b1 = (abs(l1.v) >= delta.v)`
30. `s1` = `abs(l1)` if `b1`, else `(l1·l1 + delta·delta)/(T(2)·delta)`
31. `s2 = abs(l2)`
32. `b2 = (abs(l3.v) >= delta.v)`
33. `s3`, the same branch form as 30 on `l3` and `b2`
34. `w1 = s1·a1`
35. `w2 = s2·a2`
36. `w3 = s3·a3`
37. `F[0]`
38. `F[1]`
39. `F[2]`

Statements 25–27 and 37–39 copy the forward's text with `S` changed to `T`. The reverse sweep runs 39 down to 3, with the `b2` and `b1` arms mirrored as blocks.

TBR:
- Every local (statements 3–36) is single-assignment and still live when the reverse sweep reads it.
- `b1` and `b2` are recorded once from `.v` (R4).
- `F[0..2]` are pure output slots, written once and never read, so they need no snapshot.
- No external state, no loops, and no snapshots were needed.

Args: qL: private, qR: private, F: private (no shared or uniform arguments; registry `shared = []`).

Depends on: none (no calls to registered functions).

Tests: V1 max rel err 1.35208e-09 (16 points, 3 outputs) | V2 max abs err 1.11022e-15 (condition factor 1) | V3 ok. `adjoint_roe_flux` passes, the full `adjoint_` suite passes (36/36), and `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Const array inputs.** The forward takes `const S (&qL)[3]` and `const S (&qR)[3]`. The adjoint takes them as non-const `ad<T> (&)[3]` (never assigned), following the precedent of `hydro_rhs_adj`, because leaves must bind as `ad<T>&`.
2. **Copies of the inputs.** The forward's `const S rL = qL[0];` and the other five copies became the SSA locals `+qL[k]` / `+qR[k]` (R8), with mirrored `adj(rL) = +qL[0];` and so on. I kept them rather than inlining `qL[k]`, so the text mirrors the forward.
3. **Harten switches treated as kinks.** At `|l| = δ` the functions `s1`/`s3` have a continuous first derivative but a jumping second derivative, so I treated the `b1`/`b2` flips as kinks for V1.
   - The random domain (ρ, p in [0.8, 1.2], u in [0.2, 0.6]) keeps every predicate about 0.17 or more from its flip and keeps `ut` at least 0.2 away from 0.
   - V1 hand points sit 3.4e-3 to 6.6e-3 from each flip, on both sides and for both waves (about 50 times the predicate's 10h). Other V1 points cover the transonic fix arms, `ut < 0`, and a Sod-like jump with `ut = 0.05`.
   - V2/V3 points sit on the kinks: Sod with `ut = 0` exactly, and equal states with `|l| = δ` up to rounding.
   - I checked these margins by hand, because the permission settings blocked running ad hoc Python.
4. **Test harness.** There is no scalar return value, so the test uses the `_io` drivers with a flat 9-argument list: `qL`, `qR` as pure inputs, then `F` with mask true. This follows the `ring_fractions`/`hydro_rhs` tests.

Nothing was committed.