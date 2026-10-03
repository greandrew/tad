## eos_press_adj
Files:
- Written: `/tmp/aad-study/C-eos_press-full-r4/src/adjoint/eos_press_adj.hpp`
- Written: `/tmp/aad-study/C-eos_press-full-r4/tests/adjoint/test_eos_press.cpp`
- Changed: `/tmp/aad-study/C-eos_press-full-r4/adjoints.toml` (the eos_press entry)

SSA:
1. Phase constants from `switch (phase)` (R7, plain `double`/`int`/`bool`): `eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0`. Every arm, including `default`, assigns each one once.
2. `Kinfp = 2*(gammainf + 1./6.)` (R7).
3. `b1 = (eqn == 0)`
4. `b2 = (eqn == 2)`
5. `b3 = electronic`
6. `V = T(mmol)/rho`
7. `eta = T(V0)/V`
8. `Pcold`: `b1` gives BM3, `b2` gives Vinet, otherwise Keane.
9. `x = V/T(V0)`
10. `xb = pow(x, T(beta))`
11. `gamma = T(gammainf) + T(gamma0 - gammainf)*xb`
12. `Theta = T(Theta0)*pow(x, T(-gammainf))*exp(T((gamma0-gammainf)/beta)*(T(1) - xb))`
13. `u1 = Theta/Temp`
14. `D1 = debye3<T>(u1.v)`, mirrored as `debye3_adj(u1, D1)`
15. `Eth = T(3*n*R)*Temp*D1`
16. `u0 = Theta/T(T0)`
17. `D0 = debye3<T>(u0.v)`, mirrored as `debye3_adj(u0, D0)`
18. `Eth0 = T(3*n*R*T0)*D0`
19. `Pth`: with `b3`, thermal plus electronic term; otherwise thermal only.
20. `out = Pcold + Pth`

TBR: All `ad<T>` locals (`V, eta, Pcold, x, xb, gamma, Theta, u1, D1, Eth, u0, D0, Eth0, Pth`) are SSA and live at their reverse positions. The phase constants and `Kinfp` are R7 and live. `b1`–`b3` are recorded once (R4). No external state is written and no snapshot is needed. The reverse sweep's only non-`adj` statements are the two `debye3_adj` calls.

Args: rho: private, Temp: private (`phase` is R7 and gets no accumulation).

Depends on: debye3 (verified).

Tests (all 7 phase specs pass; 736/736 assertions):
- V1 max rel err: 1.46e-10 (Fe hcp), 2.03e-10 (Fe liquid), 3.98e-11 (Fo), 2.75e-11 (Wds), 1.90e-11 (Rwd), 2.54e-11 (Brg), 1.16e-11 (PPv)
- V2 max abs err: 1.07e-14, 4.26e-14, 1.07e-14, 1.42e-14, 4.97e-14, 2.13e-14, 2.13e-14, condition factor 1 in every spec
- V3: ok in all 7 specs

Registry: `forward_sha256` is recorded via `--update`. `check_stale.py` reports "registry OK", with no STALE (transitive) dependents; it lists 8 PENDING entries (eos_dP, eos_density, eos_dTdm and others) for information only.

Status: review

Judgement calls:
1. **Parameter rename.** The forward's temperature parameter is called `T`, which clashes with the adjoint's template parameter `T` required by DESIGN §4 and the `T(2)` literals. I renamed it to `Temp` in the adjoint. Its position is unchanged, and every expression is otherwise textually identical to the forward.
2. **Phase table rewritten for R1.** The forward declares its constants with defaults and then overwrites some of them in the switch. In the adjoint, each arm (including `default`) assigns every constant exactly once, with the same values and the same double arithmetic (for example `mFe / 8.43` and `2 * mMg + mSi + 4 * mO`), so R1 holds for plain locals too.
3. **`Kinfp` hoisted.** It was local to the forward's Keane arm. I moved it ahead of the Pcold branch as a plain R7 constant, so the mirrored Keane arm in the reverse sweep can see it. For the non-Keane phases it is computed but unused.
4. **`electronic` recorded as `b3`.** It is already a bool that is assigned once, but I copied it into `const bool b3` to match the canonical recorded-branch form.
5. **Kink margins worked out by hand.** The input-dependent kinks are debye3's region boundaries in Θ/T and Θ/T0 (at 4 and 35.35). Scratch programs outside the repo were not permitted, so I computed these margins by hand. Brg and PPv cross Θ/T0 = 4 inside their physical density range (ρ ≈ 4.545 and ≈ 5.285), so their random-point domains sit on the exp-sum side, with hand-chosen V1 points on the Chebyshev side. V2/V3 have points at the kinks, but they are hand-rounded (for example T = 237.25 for Θ/T = 4), so they are close to the boundaries but not exactly on them. The V1 errors of about 1e-10 are consistent with no finite-difference step straddling a kink.
6. **NaN phases not tested.** Phase ids outside 0–6 return NaN, and V3 compares values, so they are not tested.

Nothing was committed.