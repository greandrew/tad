## eos_press_adj
The adjoint passes V1, V2 and V3 for all seven phases. It is registered at `status = "review"`. Nothing is committed and I did not set `verified`.

Files:
- written: `/tmp/aad-study/C-eos_press-full-r4/src/adjoint/eos_press_adj.hpp`
- written: `/tmp/aad-study/C-eos_press-full-r4/tests/adjoint/test_eos_press.cpp`
- changed: `/tmp/aad-study/C-eos_press-full-r4/adjoints.toml` (the eos_press entry now has `depends_on = ["debye3"]`, `status = "review"`, and a hash set by `--update`)

SSA:
- Before the numbered statements, the phase table assigns plain R7 constants once per case. Then `Kinfp` is computed and `b1 = (eqn == 0)`, `b2 = (eqn == 2)`, `b3 = electronic` are recorded.
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `Pcold`: BM3 arm if `b1`, Vinet arm if `b2`, Keane arm otherwise
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf) / beta) * (T(1) - xb))`
8. `u = Theta / Temp`
9. `D = debye3(u.v)`; reverse: `debye3_adj(u, D)`
10. `Eth = T(3 * n * R) * Temp * D`
11. `u0 = Theta / T(T0)`
12. `D0 = debye3(u0.v)`; reverse: `debye3_adj(u0, D0)`
13. `Eth0 = T(3 * n * R * T0) * D0`
14. `Pth`: electronic arm if `b3`, otherwise the plain arm
15. `out = Pcold + Pth`

TBR:
- Every local in statements 1–14 is SSA and still live at its reverse position.
- `b1` and `b2` are recorded once from `eqn`, and `b3` once from `electronic` (R4).
- The table constants and `Kinfp` are plain R7 values that are never changed after they are set.
- No external state is written, so no snapshot is needed. There are no loops.

Args: rho: private, Temp: private (`phase` is R7 and receives nothing)

Depends on: debye3 (verified)

Tests (per phase: Fe hcp, Fe liquid, Fo, Wds, Rwd, Brg, PPv):
- V1 max rel err: 1.62e-10 | 1.97e-10 | 5.07e-11 | 2.99e-11 | 4.06e-11 | 6.21e-11 | 3.31e-11
- V2 max abs err: 7.1e-15 | 7.1e-15 | 7.1e-15 | 4.3e-14 | 1.4e-14 | 1.1e-14 | 2.8e-14
- V3: ok on all seven
- `check_stale.py`: "registry OK", with no STALE (transitive) dependents. Its PENDING list includes the eos_press dependents `eos_dP_fd`, `eos_density` and `eos_dTdm`, which are not yet derived.

Status: review

Judgement calls:
1. **Renamed parameter.** The forward's temperature parameter is named `T`, which clashes with the adjoint's scalar template parameter `T`. I renamed the argument to `Temp`, keeping its position. The expression text is otherwise identical to the forward.
2. **Phase table rewritten for R1.** The forward sets defaults and then overwrites some of them inside the switch. The adjoint declares the constants without values, and every case, including `default`, assigns each one exactly once, with the forward's defaults written out where they apply. The reviewer should check these values against the forward's defaults and cases.
3. **`Kinfp` moved up.** It is a plain constant that the forward computes only inside the Keane arm. I compute it once before the cold-curve branch so that both sweeps can read it without recomputing it in the reverse sweep.
4. **Test points.** The only switches the function goes through are inside debye3 (Chebyshev vs exp-sum at Θ/T = 4 and Θ/T0 = 4). There, D3 is smooth up to rounding error. At ρ₀, the V1 points sit at Θ/T = 3.2 and 5.33, each at least 16 K from the switch, where 10h is at most 0.4 K. The V2/V3 list adds a point exactly on Θ/T = 4. The test comment says Θ/T0 may pass 4 at the compressed end of the phase 2–6 domains. My hand estimate supports this, but my inline script to confirm it was denied, so the wording says "may".