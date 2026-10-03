## eos_press_adj

I derived the adjoint, and V1, V2 and V3 all pass for all seven phases. The entry is registered at `status = "review"`. Nothing is committed.

Files:
- written: `/tmp/aad-study/C-eos_press-full-r0/src/adjoint/eos_press_adj.hpp`
- written: `/tmp/aad-study/C-eos_press-full-r0/tests/adjoint/test_eos_press.cpp`
- changed: `/tmp/aad-study/C-eos_press-full-r0/adjoints.toml` (entry `eos_press`: `depends_on = ["debye3"]`, `shared = []`, `status = "review"`, hash set by `check_stale.py --update eos_press`)

SSA:
0. Phase table (plain `double`/`int`/`bool`, R7): the `switch (phase)` arms each assign every table local once. Then the hoisted `Kinfp = 2 * (gammainf + 1./6.)`, and the recorded bools `b0 = (eqn == 0)`, `b1 = (eqn == 2)`, `b2 = electronic` (R4).
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `Pcold` = b0: BM3 | b1: Vinet | else: Keane
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf) / beta) * (T(1) - xb))`
8. `r = Theta / Temp`
9. `D = debye3(r.v)`, mirrored as `debye3_adj(r, D)`
10. `Eth = T(3 * n * R) * Temp * D`
11. `r0 = Theta / T(T0)`
12. `D0 = debye3(r0.v)`, mirrored as `debye3_adj(r0, D0)`
13. `Eth0 = T(3 * n * R * T0) * D0`
14. `Pth` = b2: Debye + electronic | else: Debye
15. `out = Pcold + Pth`

TBR: the table locals and `Kinfp` are R7 constants. b0, b1 and b2 are recorded once (R4). Locals from statements 1–14 are live under R1/R2. `debye3_adj` recomputes from `r.v` and `r0.v`, which never change. There is no external state, so no snapshot is needed.

Args: rho: private, Temp: private (phase is an R7 int and receives no accumulation)

Depends on: debye3 (verified)

Tests: V1 max rel err 1.05e-9 (PPv; 2.4e-11 to 5.0e-10 for the other phases) | V2 max abs err 1.14e-13 (PPv; condition factor 1 in every phase) | V3 ok (all seven phases). doctest reported 798 of 798 assertions passed.

`check_stale.py` says "registry OK". There are no STALE (transitive) dependents; the only other lines are the PENDING entries eos_dP, eos_density, eos_dTdm, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual.

Status: review

Judgement calls:
1. **Temperature argument renamed.** The forward's parameter `T` is called `Temp` in the adjoint, because the name clashes with the scalar template parameter `T` and would not compile. Everything else about the signature is unchanged: `eos_press_adj(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)`.
2. **Phase table in single-assignment form.** The forward sets defaults and then overwrites some of them in the `switch`, which breaks R1 for plain locals. In the adjoint the locals are declared uninitialised, and every arm, `default` included, assigns all 15 once. Where the forward's case doesn't override a value, it gets the forward's initial value. A wrong table value would show up in V3's value check against `f<double>`, and all phases pass it.
3. **`Kinfp` hoisted** from the Keane arm to just after the table, so both sweeps of that arm can see it. This follows the precedent of `d16` in `debye3_adj`.
4. **`electronic` recorded as `b2`** rather than used directly as the branch condition, so the adjoint matches the canonical recorded-bool form.
5. **debye3 region switches not treated as kinks.** These are r = Θ/T and r0 = Θ/T0 crossing 4, plus the exp-sum count flips. D3 matches across them to within double rounding, which is far below V1's resolution; `test_debye3.cpp` treats count flips the same way. V1 hand points still keep r0 on each side of 4 with a margin much larger than 10h. The V2/V3 points near the crossing were placed from hand-estimated Θ(ρ), because running scratch scripts was not permitted. They are therefore near the crossing, not exactly on it.
6. **Test domains** come from the golden rows in `tests/primal/test_eos_press.cpp`, with T starting at 300 K. Phase is fixed per case by the wrapper lambdas, following `test_mode8_loglik.cpp`.