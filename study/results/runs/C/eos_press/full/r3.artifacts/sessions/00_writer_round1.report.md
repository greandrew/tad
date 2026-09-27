## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r3/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r3/tests/adjoint/test_eos_press.cpp`; changed the `eos_press` entry in `/tmp/aad-study/C-eos_press-full-r3/adjoints.toml` (status `review`, `depends_on = ["debye3"]`, `shared = []`, hash set by `--update`)
SSA:
Set-up, all R7 constants: `switch (phase)` gives R7 double/int/bool constants; `Kinfp`; recorded bools `b0 = (eqn == 0)`, `b1 = (eqn == 2)`, `b2 = electronic`.
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `Pcold =` BM3 if `b0`, else Vinet if `b1`, else Keane (the forward's expression text in each arm)
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf) / beta) * (T(1) - xb))`
8. `r1 = Theta / Temp`
9. `D1 = debye3<T>(r1.v)`, mirrored as `debye3_adj(r1, D1)`
10. `Eth = T(3 * n * R) * Temp * D1`
11. `r0 = Theta / T(T0)`
12. `D0 = debye3<T>(r0.v)`, mirrored as `debye3_adj(r0, D0)`
13. `Eth0 = T(3 * n * R * T0) * D0`
14. `Pth =` with the electronic term if `b2`, without it otherwise
15. `out = Pcold + Pth`

The reverse sweep is statements 15 down to 1, with `b2` / `b0` / `b1` mirrored as blocks.
TBR: The phase constants and `Kinfp` are R7 constants. `b0`, `b1`, `b2` are recorded once (R4). Statements 1–14 are all live SSA locals. There are no loops, no external state is written, and no snapshot is needed.
Args: rho: private, Temp: private (phase is an R7 int, not accumulated; the scalar return output is not listed)
Depends on: debye3 (verified)
Tests: V1 max rel err 4.27e-10 (worst spec, Fe liquid; the other 8 specs are 3.2e-10 or lower) | V2 max abs err 4.26e-14 (Wds/Rwd; condition factor 1 on all 9 specs) | V3 ok (all 9 specs). The suite passed: 998 of 998 assertions. `check_stale.py` says "registry OK" and there are no `STALE (transitive)` dependents (`eos_dP` and the other `eos_*` functions are still `PENDING`).
Status: review
Judgement calls:
1. **Temperature argument renamed to `Temp`.** The forward calls it `T`, which would shadow the adjoint's `template <class T>`. It keeps the same position. Only the text of statements 8, 10 and 14 differs from the forward (`T` → `Temp`).
2. **Phase constants set once per path (R1).** The forward sets defaults and then overrides them per case. In the adjoint every case, including `default`, assigns every constant exactly once, with the forward's defaults written out. The values match the forward; they are plain `double`/`int`/`bool`, as in the forward (R7).
3. **`Kinfp` moved out of the Keane arm.** It sits just before the branches (computed for every phase) so that both sweeps' Keane arms can read it. The reverse sweep then contains nothing but mirror statements.
4. **`b2 = electronic` recorded** as a const bool, matching `b0`/`b1`, although `electronic` is already assigned only once.
5. **`debye3` arguments given their own locals.** The forward passes the expressions `Theta / T` and `Theta / S(T0)` directly, so they became SSA locals `r1`/`r0` to fit the composite-call form.
6. **Test points near the `debye3` boundaries were not measured.** Running a scratch binary or a python probe needed approval, so I placed the points by working out Θ(ρ) by hand. I created a scratch file under `build/` and deleted it before the run. The `debye3` regions agree at their boundaries to within rounding, so a crossing is not a V1 kink, as `debye3`'s own test argues for its count flips. The hand-chosen V1 points sit on both sides of r0 = 4 (Fo ρ = 4.30 / 4.40). The V2/V3 point at ρ = 4.35 is only near the crossing, not exactly on it. I did not check that the 8 random points per spec stay 10h from these boundaries.
7. **phase outside 0–6 is not tested.** It returns NaN, and V3 cannot compare NaN values.