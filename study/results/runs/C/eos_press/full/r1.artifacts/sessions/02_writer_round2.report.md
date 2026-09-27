## eos_press_adj
I fixed all three reviewer findings, and V1, V2 and V3 pass for all 7 phases. The entry is back at `status = "review"`. Nothing was committed.

Files:
- `/tmp/aad-study/C-eos_press-full-r1/src/adjoint/eos_press_adj.hpp` (changed)
  - Finding 1: the 15 phase constants are now declared without initialisers. Every `case`, including `default:`, assigns each one exactly once. Where the forward leaves a constant unset in a case, that case assigns the forward's initial value. `default:` sets everything to NaN except P0 = 0.0, T0 = 300.0, n = 1, eqn = 0 and electronic = false. The header comment now describes this.
  - Finding 2: the prose TBR item "no external state written, no snapshot" is deleted.
- `/tmp/aad-study/C-eos_press-full-r1/tests/adjoint/test_eos_press.cpp` (changed, comment only)
  - Finding 3: the comment now says the harness adds 8 seeded random points per phase. One could land within 10h of z = 4 (or z0 = 4) with probability about 1e-4, and debye3's two arms agree there to rounding.
- `/tmp/aad-study/C-eos_press-full-r1/adjoints.toml` (status changed from `failed` to `review`; forward hash rerecorded with `--update`, unchanged at `d5da0bd344e0…`)

SSA:
- 0 (plain constants, forward sweep only): `switch(phase)` assigns eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0 once per case; then Kinfp = 2(gammainf + 1/6)
- 1 V = T(mmol)/rho
- 2 eta = T(V0)/V
- b1 = (eqn == 0), b2 = (eqn == 2)
- 3 Pcold = [BM3 | Vinet | Keane], chosen by b1/b2/else
- 4 x = V/T(V0)
- 5 xb = pow(x, T(beta))
- 6 gamma
- 7 Theta
- 8 z = Theta/Temp
- 9 D = debye3(z.v)
- 10 Eth
- 11 z0 = Theta/T(T0)
- 12 D0 = debye3(z0.v)
- 13 Eth0
- b3 = electronic
- 14 Pth = [with electronic term | without], chosen by b3
- 15 out = Pcold + Pth

The reverse sweep mirrors statements 15 to 1, with `debye3_adj(z0, D0)` and `debye3_adj(z, D)` at the mirrored positions of statements 12 and 9.

TBR:
- R, mFe, mSi, mMg, mO are R7 constexpr constants.
- The 15 phase constants are plain R7 values, assigned once in every switch case (R1). Kinfp is a plain R7 constant.
- Every local from statement 1 to 14 stays live.
- b1, b2 and b3 are recorded once (R4).
- There is no external state.

Args: rho: private, Temp: private

Depends on: debye3

Tests: V1 max rel err 1.38e-10 (Fe liquid; the other phases 4.1e-11 to 1.2e-10, 11 points each) | V2 max abs err 2.13e-14 (Rwd; the other phases 1.07e-14 to 1.42e-14) | V3 ok (all 7 phases). All 786 assertions pass, and the build is clean under `-Werror`.

`check_stale.py` prints "registry OK": nothing is stale, including transitive dependents. The only other lines are PENDING entries for functions not derived yet.

Status: review

Judgement calls:
- I kept the `switch` and assigned every constant in every case, rather than using the reviewer's alternative of `AAD_HD constexpr` helpers. This keeps the case rows side by side with the forward's, so they are easy to compare.
- I left `reviewer_notes` as it was (the old REJECT text). The registry rules make the main agent responsible for that field, so it should be updated at the next verdict.
- Finding 4 (the phase constants are `double`, not `T`) needed no change, as the reviewer said.