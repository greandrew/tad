## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint I wrote my own version from the forward. It had the same 14 statements: V, eta, Pcold (3 arms), x, xb, gamma, Theta, then `z = Theta/T`, `Dz = debye3(z.v)`, Eth, `z0 = Theta/T(T0)`, `Dz0 = debye3(z0.v)`, Eth0, Pth (2 arms), out.
- **Liveness:** every value the partials need is an SSA local that is never overwritten. There are no loops and nothing outside the function is written, so nothing needs to be stored or snapshotted.
- **Arguments:** rho and T are private. `phase` is a non-differentiated `int`, so it receives nothing.
- **Math functions:** `pow(u, c)` with a constant exponent, `exp`, `log`, `/`, `*`, and the composite call `debye3`, which is already `verified`. Every one has a row in `partials.md`, and none of those rows carries a kink or domain note that this function reaches (u > 0 because rho > 0).
- **Kinks:** they come only from debye3's arm switches at z or z0 = 4, 35.35 and 708.4.

The only real difference from my version is naming: the adjoint calls the temperature argument `Temp`, because `T` is already the template parameter. That rename is needed and the file explains it.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (registry `shared = []`, nothing is wrapped)
- **R1:** the forward sets defaults and then overwrites some of them in a `switch`. The adjoint instead assigns every parameter exactly once in each case, including `default`. I checked all 15 values in all 8 cases against the forward and they match.
- **R3:** each reverse statement has exactly the same text as its forward statement, in reverse order. This covers lines 76–77↔123–124, 79–80↔126–127, 82–83↔129–130, 88↔118 and 98–99↔107–108. The two debye3 calls are mirrored at the right positions (`debye3_adj(z0, Dz0)` at line 113, `debye3_adj(z, Dz)` at line 116).
- **R4:** the branch choices `b1`, `b2` and `b3` are each recorded once and reused unchanged in the reverse sweep.
- **Hoisted constant:** `Kinfp` was moved out of the Keane arm to line 69. It is a plain constant computed from constants, so this changes nothing.
- **R7:** the non-differentiated constants stay `double`, as in the forward, and are converted with `T(...)` where they are used. For `T = float` this rounds exactly as the forward's `S(...)` does, which is what a faithful mirror needs.
- **R8/R9 greps:** the `= name;` grep only matches plain `double`, `int` and `bool` table assignments, never an `ad<T>`. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Signature (§4):** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)`, which matches the forward's argument order.

**Tests (run by me, `ctest -R adjoint_eos_press -V`): 800/800 assertions passed.**

| Check | Result |
|---|---|
| V1 (finite difference) | max relative error 1.8e-10 (Fe liquid). The other phases range from 3.7e-11 to 1.2e-10, against a limit of 1e-6. |
| V2 (dot product) | max absolute error 2.1e-14 or less on all seven phases, against a limit of 1e-12·scale. |
| V3 (contract) | ok on all seven phases. |

- The test includes `verify.hpp` and sets no tolerance of its own. There is no checksum in the repo to prove `verify.hpp` is unmodified, so I could only check it by reading it: its constants match §9.
- All seven phases are covered as separate cases, which exercises every arm: BM3, Vinet, Keane and the electronic term.
- **Kink distances, checked by hand:**
  - Brg: z0 ≈ 3.60 at rho = 4.2 and ≈ 5.60 at rho = 6.0.
  - PPv: z0 ≈ 3.55 at rho = 4.8 and ≈ 5.06 at rho = 6.5.
  - Fe hcp: z ≈ 6.0 at T = 100, in debye3's exp-sum arm, and z ≈ 40 at T = 15, in its asymptotic arm.

  Every one of these is far more than 10h from a switch.
- Fo, Wds and Rwd reach z0 of only about 3.92, 3.83 and 3.87 at their upper rho limits, so they stay below 4 as the test comment claims.
- No aliasing case is needed because the function has no index parameters.
- `check_stale.py` reports "registry OK".

**Findings:**
1. **Format finding** at `src/adjoint/eos_press_adj.hpp:16`: the `// TBR:` line doesn't follow the required format. It groups several names into one item (`R, mFe, mSi, mMg, mO R7 constexpr constants`; `eqn, n, … T0 plain R7, assigned once per switch case, never modified`; `b1, b2 recorded once, live (R4)`), and it ends with a prose item (`no external state written, no snapshot`). **Fix:** use one `;`-separated item per local, e.g. `V (stmt 1) live; eta (stmt 2) live; …; b1 recorded (R4); b2 recorded (R4); b3 recorded (R4)`, and drop the prose item. This does not cause the rejection.

**Summary for reviewer_notes:** Phase table in SSA form (every case incl. default assigns each constant once, checked against the forward), three recorded branches and two debye3 composite calls mirror exactly; V1/V2/V3 pass on all seven phases with debye3 arm-switch points well clear of the kinks; one TBR format nit (grouped/prose items, line 16).