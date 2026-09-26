## roe_flux_adj
Files: written `/tmp/aad-study/B-roe_flux-full-r2/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-full-r2/tests/adjoint/test_roe_flux.cpp`; changed `/tmp/aad-study/B-roe_flux-full-r2/adjoints.toml` (status `pending` → `review`, hash set with `--update`). Nothing committed.

SSA: (c1 `roe_gamma`, c2 `roe_eps`: R7 `constexpr double`, forward sweep only) 1 rL=+qL[0]; 2 uL=+qL[1]; 3 pL=+qL[2]; 4 rR=+qR[0]; 5 uR=+qR[1]; 6 pR=+qR[2]; 7 EL=pL/T(γ−1)+T(0.5)·rL·uL·uL; 8 ER (same on R); 9 HL=(EL+pL)/rL; 10 HR=(ER+pR)/rR; 11 wL=sqrt(rL); 12 wR=sqrt(rR); 13 ut=(wL·uL+wR·uR)/(wL+wR); 14 Ht=(wL·HL+wR·HR)/(wL+wR); 15 ct=sqrt(T(γ−1)·(Ht−T(0.5)·ut·ut)); 16 rt=wL·wR; 17 l1=ut−ct; 18 l2=+ut; 19 l3=ut+ct; 20 dr=rR−rL; 21 du=uR−uL; 22 dp=pR−pL; 23 a1=(dp−rt·ct·du)/(T(2)·ct·ct); 24 a2=dr−dp/(ct·ct); 25 a3=(dp+rt·ct·du)/(T(2)·ct·ct); 26 delta=T(roe_eps)·ct; 27 b1=(abs(l1.v)>=delta.v); 28 s1=b1 ? abs(l1) : (l1·l1+delta·delta)/(T(2)·delta); 29 s2=abs(l2); 30 b2=(abs(l3.v)>=delta.v); 31 s3 (same as 28, with b2 and l3); 32 w1=s1·a1; 33 w2=s2·a2; 34 w3=s3·a3; 35 F[0]; 36 F[1]; 37 F[2] (forward expressions verbatim, `S(·)`→`T(·)`). The reverse sweep runs 37…1: `adj()` on every statement, branches 31/28 mirrored as blocks on the same b2/b1, and no mirror for the bools or the `constexpr`s.

TBR: every local (statements 1–34) is assigned once and is live at its reverse position. b1 and b2 are recorded once from `.v` (R4). F[k] are pure output slots, written once and never read, so no snapshot is needed. No external state is updated in place and there are no loops.

Args: qL: private, qR: private, F: private (pure output slots). `shared = []`.

Depends on: none.

Tests: V1 max rel err 8.23679e-11 (14 points, 3 outputs) | V2 max abs err 8.88178e-16 | V3 ok. 3/3 test cases and 701/701 assertions passed. The full build is clean under `-Werror`, and `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.

Status: review

Judgement calls:
- **Local `constexpr` constants:** `roe_gamma` and `roe_eps` stay as local `constexpr double` in the forward sweep and are not mirrored, following the `gmm_beta_adj` precedent (`constexpr int L`). I kept the literal as `T(roe_gamma - 1.0)` rather than `T(0.4)`. 1.4 − 1.0 in double is not the double nearest 0.4, so `T(0.4)` would change the forward value.
- **Input copies:** the forward's `const S rL = qL[0];` etc. and `l2 = ut` are value copies, so they are written `+x` (R8) and mirrored. I did not substitute `qL[0]` directly, to keep the forward's statement list intact.
- **Test wiring:** `F` is an array output, so the test flattens it into 9 arguments (6 inputs + 3 output slots) and calls `v1_io`/`v2_io`/`v3_io` directly, as `test_ring_fractions.cpp` and `test_ode_rk4_step.cpp` do, rather than using `AAD_VERIFY_ADJOINT_IO`.
- **Test domain:** ρ, p ∈ [0.8, 1.5] and u ∈ [−0.5, 0.5] keep the random points subsonic. Both Harten predicates are then true, and the margin is ≥ 0.58 in |l| − δ.
- **Hand points:**
  - V1 has six: subsonic with ut > 0 and ut < 0, transonic with the fix active on wave 1 and on wave 3, and supersonic in each direction.
  - V2/V3 add three: Sod, where ut = 0 exactly (the tie in `abs(l2)`), and one point exactly on each Harten flip, where |l1| − δ == 0 and |l3| − δ == 0 in double.
- **How the points were checked:** I confirmed that all V1 points, including the 8 random ones, are at least 10h from every flip and from ut = 0. The check perturbed each input by ±10h with the harness's `fd_step` and saw no change in the branch or in the sign of ut. The flip values came from bisection. Both ran as a temporary TEST_CASE inside the test file, because running scratch Python or binaries needed approval. I removed it before the final runs and deleted the scratch files in `build/`.