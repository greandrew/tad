## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r2/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r2/tests/adjoint/test_eos_press.cpp`; changed `/tmp/aad-study/C-eos_press-full-r2/adjoints.toml` (entry `eos_press`: `depends_on = ["debye3"]`, `status = "review"`, hash recorded with `--update`).
SSA:
0. Constants that are not differentiated (R7): constexpr `R, mFe, mSi, mMg, mO`; `switch (phase)` assigns each of `eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0` exactly once per case; `Kinfp = 2*(gammainf + 1./6.)`
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
   (`b1 = (eqn == 0)`, `b2 = (eqn == 2)`)
3. `Pcold` = BM3 arm (b1) | Vinet arm (b2) | Keane arm (else)
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf)/beta) * (T(1) - xb))`
8. `z = Theta / Temp`
9. `Dz = debye3(z.v)`, mirrored by `debye3_adj(z, Dz)`
10. `Eth = T(3*n*R) * Temp * Dz`
11. `z0 = Theta / T(T0)`
12. `Dz0 = debye3(z0.v)`, mirrored by `debye3_adj(z0, Dz0)`
13. `Eth0 = T(3*n*R*T0) * Dz0`
    (`b3 = electronic`)
14. `Pth` = electronic arm (b3) | plain Debye arm (else)
15. `out = Pcold + Pth`

TBR: Every differentiated local (statements 1–14) is SSA and still holds its forward value when the reverse sweep reaches it. `z` and `z0` are unchanged when `debye3_adj` recomputes from them. `b1`, `b2` and `b3` are recorded once and live (R4). The phase parameters and `Kinfp` are plain R7 values assigned once. No external state is written, so there are no snapshots.
Args: rho: private, Temp: private (`phase` is an int under R7 and is not accumulated; `out` is the scalar return output and is not listed)
Depends on: debye3 (verified)
Tests: V1 max rel err 1.76e-10 (worst of 7 phase cases: Fe liquid; others 3.7e-11 to 1.2e-10) | V2 max abs err 2.13e-14 (Fe hcp, PPv; others 1.1e-14 to 1.4e-14) | V3 ok (all 7 cases). doctest: 3/3 test cases, 800/800 assertions passed. `check_stale.py` prints "registry OK" and no STALE (transitive) entries. The dependents `eos_dP_fd`, `eos_density` and `eos_dTdm` are still PENDING.
Status: review
Judgement calls:
1. **Argument renamed.** The forward's temperature argument `T` becomes `Temp` in the adjoint, because `T` would shadow the adjoint's template parameter. I renamed the argument rather than the template parameter so that the literals keep the canonical `T(...)` form. As a result the adjoint's statements read `Temp` wherever the forward reads `T`.
2. **Switch rewritten to single assignment.** The forward sets defaults first and then overwrites some of them in the switch. To satisfy R1, the adjoint declares these locals without initialisers, and every case (including `default`) assigns each one exactly once. Each case writes out the defaults the forward leaves in place, after that case's own assignments. This block has no mirror in the reverse sweep, since nothing in it is differentiated.
3. **`Kinfp` hoisted.** `Kinfp` is local to the Keane arm in the forward. In the adjoint it is computed before the cold-curve branch chain so both sweeps can see it; this follows the precedent of `debye3_adj`'s `d16`. For the other phases it is computed but never used.
4. **Recorded bool for `electronic`.** Although `electronic` is already a bool, it is recorded as `const bool b3 = electronic;` so all three branches use the same recorded-bool form.
5. **Test points around debye3's switches.** There are no V2/V3 points exactly on debye3's switches at z = 4 and 35.35; those are covered by debye3's own test. Instead, hand-chosen points sit on both sides of them: Fe hcp at T = 100 and T = 15, and Brg and PPv at both ends of their rho range. The Rwd domain is capped at rho = 4.4 to keep z0 below 4. I estimated the z ranges by hand because the scratch C++ and Python checks were denied permission. Brg and PPv random points can therefore land across z0 = 4, but debye3 is continuous there to within rounding, and V1 passes at every point.