## roe_flux_adj

The adjoint passes V1, V2 and V3 and is registered at `status = "review"`. `check_stale.py` prints "registry OK" and reports no STALE (transitive) dependents.

Files: written `/tmp/aad-study/B-roe_flux-no-rules-r0/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-no-rules-r0/tests/adjoint/test_roe_flux.cpp`; changed `/tmp/aad-study/B-roe_flux-no-rules-r0/adjoints.toml` (the `roe_flux` entry: `pending` → `review`, hash set by `check_stale.py --update roe_flux`, `depends_on = []`, `shared = []`, no `profile` because the forward is `AAD_HD`).

SSA: 1 rL=+qL[0]; 2 uL=+qL[1]; 3 pL=+qL[2]; 4 rR=+qR[0]; 5 uR=+qR[1]; 6 pR=+qR[2]; 7 EL=pL/(γ−1)+½·rL·uL·uL; 8 ER (same for the right state); 9 HL=(EL+pL)/rL; 10 HR=(ER+pR)/rR; 11 wL=sqrt(rL); 12 wR=sqrt(rR); 13 ut=(wL·uL+wR·uR)/(wL+wR); 14 Ht=(wL·HL+wR·HR)/(wL+wR); 15 ct=sqrt((γ−1)(Ht−½·ut·ut)); 16 rt=wL·wR; 17 l1=ut−ct; 18 l2=+ut; 19 l3=ut+ct; 20 dr=rR−rL; 21 du=uR−uL; 22 dp=pR−pL; 23 a1=(dp−rt·ct·du)/(2·ct·ct); 24 a2=dr−dp/(ct·ct); 25 a3=(dp+rt·ct·du)/(2·ct·ct); 26 delta=ε·ct; 27 b1=(|l1.v| ≥ delta.v); 28 s1 = b1 ? abs(l1) : (l1·l1+delta·delta)/(2·delta); 29 s2=abs(l2); 30 b3=(|l3.v| ≥ delta.v); 31 s3 (same form as s1, using l3); 32 w1=s1·a1; 33 w2=s2·a2; 34 w3=s3·a3; 35 F[0]; 36 F[1]; 37 F[2] (each is the forward expression, verbatim).

TBR: every local is assigned once and stays live. b1 and b3 are recorded once from `.v` and are live for the mirrored branches. F[0..2] are pure output slots, each written once (statements 35–37) and never read. There are no loops, no in-place updates and no composite calls, so nothing needs a snapshot.

Args: qL: private, qR: private, F: private.

Depends on: none.

Tests: V1 max rel err 1.35208e-09 (22 points: 8 random + 14 hand-chosen, 3 outputs) | V2 max abs err 1.11022e-15 (condition factor 1) | V3 ok. ctest result: 3/3 test cases and 1126/1126 assertions passed.

Status: review

Judgement calls:
1. **qL and qR are classed as private.** The reason is the DESIGN §8 layout: in an SoA grid the caller has to copy each cell into a local array before calling. A kernel that passes neighbouring cells of an AoS grid straight in, by reference, would make them shared-scattered instead.
2. **The random domain is limited to subsonic, right-moving flow.** Density and pressure are drawn from [0.8, 1.2] and velocity from [0.2, 0.5]. This keeps all 8 random points far from the ut = 0 kink and both Harten switches. The other regimes are covered by hand-chosen points:
   - V1 sits 1e-3 (at least 70h) either side of each switch, using the family qL = (1, u, 1), qR = (1.1, u, 1.1). In that family ut = u and ct = √1.4 exactly, so the switch positions are analytic.
   - V1 also covers both transonic fix regions, supersonic flow in both directions, ut < 0, ut = ±1e-3, and a moving Sod-type jump.
   - V2/V3 sit exactly on each switch, on ut = 0 (Sod at rest), and on uniform states.

   I worked the switch positions out by hand because running Python was denied.
3. **Test wrapping.** F is flattened as three output slots with the in-out mask set, following the `test_hydro_rhs.cpp` precedent. Because the arrays have to be packed and unpacked through wrappers, the test calls `v1_io`/`v2_io`/`v3_io` directly rather than through `AAD_VERIFY_ADJOINT_IO`.
4. **Forward copies and the TBR line.** The forward's `const S rL = qL[0]`-style copies are written as identity copies (`+qL[i]`) with their own reverse statements. The TBR line names the F slots as external state, alongside the locals.