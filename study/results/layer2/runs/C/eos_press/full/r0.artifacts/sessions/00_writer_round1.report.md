## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r0/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r0/tests/adjoint/test_eos_press.cpp`; changed the `eos_press` entry in `/tmp/aad-study/C-eos_press-full-r0/adjoints.toml`.

SSA (the `switch (phase)` only sets plain-double phase constants, so it runs in the forward sweep only):
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `b1 = (eqn == 0)`, `b2 = (eqn == 2)`; `Pcold` = BM3 (b1) | Vinet (b2) | Keane (else, reads `Kinfp`)
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf) / beta) * (T(1) - xb))`
8. `th = Theta / Temp`
9. `D = debye3(th.v)`, mirrored as `debye3_adj(th, D)`
10. `Eth = T(3 * n * R) * Temp * D`
11. `th0 = Theta / T(T0)`
12. `D0 = debye3(th0.v)`, mirrored as `debye3_adj(th0, D0)`
13. `Eth0 = T(3 * n * R * T0) * D0`
14. `b3 = electronic`; `Pth` = electronic | plain
15. `out = Pcold + Pth`

TBR: every differentiated local (stmts 1–14) is SSA and still live at its reverse position, so nothing is stored. The phase constants are set once in the switch and never changed after it. `Kinfp` is a plain-double constant (R7). `b1`, `b2` and `b3` are recorded once from `eqn` and `electronic` (R4). There are no loops and no external state is written, so there are no snapshots.

Args: rho: private, Temp: private (`phase` is an R7 int and receives nothing)

Depends on: debye3

Tests (all 7 phases, 12–13 points each):
- V1 max rel err 1.8e-10, worst in phase 1 (per phase: 1.30e-10, 1.83e-10, 3.91e-11, 3.78e-11, 4.26e-11, 4.61e-11, 2.48e-11)
- V2 max abs err 1.8e-14, worst in phase 2 (range 3.6e-15 to 1.78e-14)
- V3 ok on all 7

Status: review

The registry hash is recorded with `--update` and `check_stale.py` reports "registry OK". No dependents are STALE (transitive). Its dependents `eos_dP_fd` and `eos_density` are still at `pending`. Nothing was committed.

Judgement calls:
1. **Parameter renamed.** The forward's temperature parameter `T` is called `Temp` in the adjoint, because `T` is the adjoint's scalar template parameter. So the statement text differs from the forward only by `S`→`T` and `T`→`Temp`.
2. **Switch not mirrored.** The `switch (phase)` assigns only plain-double constants, so it stays in the forward sweep only, with no reverse counterpart. That is the same treatment `debye3_adj` gives `q` and its count loop.
3. **`Kinfp` moved.** This Keane-arm constant is now computed before the branch chain for every phase, so the reverse Keane arm can read it without adding a statement to the reverse sweep. For phases 0–5 its value is unused.
4. **`debye3` arguments get their own locals.** `Theta / T` and `Theta / T0` became the SSA locals `th` and `th0`, because the call-and-mirror form needs an `ad<T>` argument to pass to `debye3_adj`.
5. **Test design.**
   - There is one spec per phase, since `phase` selects the branch arms.
   - I placed test points using hand estimates of the `debye3` argument, because running a scratch program outside the repo was not permitted. The tests then passed with these points.
   - For Brg and PPv, `Theta/T0` and `Theta/T` cross 4 inside the domain, where `debye3` switches from its Chebyshev arm to its exp-sum arm. I treated that as below V1's resolution: both arms approximate the same smooth function to about 1e-16, which is how `test_debye3.cpp` treats its count changes. Hand-chosen V1 points still sit on both sides of it, well beyond 10h.
   - No V2/V3 point sits exactly on that switch.
   - Phase ids outside 0–6 (which return NaN) are not tested.