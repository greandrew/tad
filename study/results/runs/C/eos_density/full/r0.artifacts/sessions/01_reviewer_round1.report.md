## Review: eos_density_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the following from the forward alone:
- **Phase table:** plain R7 values.
- **NaN early returns:** two, each with a recorded bool.
- **`Pg`:** a live `ad<T>` local.
- **`below_P0` and `reset`:** recorded from `.v`.
- **`d_guess`:** only decides `reset`, so it is a plain `T`, computed by calling `eos_dP` on values with no reverse statement.
- **Newton iteration:** a bounded loop capped at 100. `rho/f/df` and the Newton-step state are stored per iteration; the not-zero-slope and step-limit decisions are recorded per iteration; `n` is recorded.
- **Tail:** a failure test, then the thermal-expansion arm or `+rho[n]`.
- **Arguments:** `P`, `Temp`, `rho_guess` are private; `phase` is R7; the output is not listed.

The adjoint matches all of this: its `rn/fn/dfn` and `rho/f/df[i+1]` split with `nz[i]`, `lo[i]`, `hi[i]` is my derivation.

- **Math used:** `+ − * /`, `exp`, `pow(u,c)` (u = 1+4·Pg/K0 > 0), and `abs` only on `.v`. All have rows in partials.md.
- **Kinks:**
  - Fe liquid (phase 1) at P = 10⁶ µbar (`below_P0`).
  - Ice VI/VII (phases 9, 10) at T = 300 K.
  - `rho_guess` = 0.5 (reset).
  - The step limiter and changes in the recorded count (these only move the result at the stopping-tolerance level).

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** each reverse arm mirrors its forward arm in reverse order:
  - `eos_dP_adj`, then `adj(f)`, then `eos_press_adj`, then `adj(rho)`.
  - The `nz` arm comes after the limiter arms.
  - After the loop: `f[0]/df[0]`, then `rho[0]`, then `Pg`.
  - The calls are `eos_press_adj(rho, Temp, phase, out)` and `eos_dP_adj(rho, Temp, phase, wrt, out)`, matching the callees' signatures.
- **R4:** `b_exp` is recorded up front, which is fine because it depends only on `phase` and `Temp.v`. `hi[i]` is recorded without checking `lo[i]` first, but both sweeps use `if (lo) … else if (hi)`, so the branch taken is the forward's.
- **R5:** the loop is bounded under `max_iter` = 100, `n` is recorded from `.v` at the `break`, the reverse loop runs `n-1 … 0` with no exit test, and the failure test uses `cv[n-1]`, as the forward does.
- **R8:** the grep hits are only plain-double table lines and expressions; there are no bare `ad<T>` copies. Default-constructed `ad<T>` array elements start with `a == 0` (checked in `ad.hpp`).
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no shared arguments (the registry's `shared` list is empty).
- **Signature:** `(P, Temp, rho_guess, int phase, out)`. The rename T → Temp is needed because `T` is the template parameter.
- **TBR/ARGS format:** exactly two lines. The ARGS line is in signature order and leaves out `out` and `phase`. The TBR line ends with "no external state written, no snapshot", which the verified adjoints for `eos_press`, `eos_dP` and `eos_dTdm` also use, so it is not a finding.

**Tests (run by me with `ctest -R adjoint_eos_density`):** 28 cases, 3474 assertions, all passed.
- **V1:** max rel err 1.1e-13 (Fe hcp default).
- **V2:** max abs err 3.6e-16 (Wds guess), condition factor 1 throughout.
- **V3:** ok on all 28 cases.
- **Coverage:** the tests state no tolerance of their own, and there is a hand point for every kink I found:
  - Phase 1 below P0: V1 points at P ≤ 9×10⁵ (h ≈ 5), with `rho_guess` ≥ 0.6 against the 0.5 reset; V2/V3 points at P = 10⁶ exactly and at `rho_guess` = 0.5 and 0.4999.
  - Ice VI/VII: V1 at T = 299 and 301 (10h ≈ 0.03 K); V2/V3 at T = 300.
  - Default-start and supplied-guess cases for every phase, with guess ranges that trigger both step limits.
  - Aliasing is n/a (no index parameters).
- **`check_stale.py`:** `eos_density` is not stale. It reports only the blinded downstream entries as transitively stale, which is expected.

**Findings:** none.

**Not checked because two commands needed approval and were refused:**
- I could not confirm `tests/adjoint/verify.hpp` is unmodified by comparing its hash with the other study runs, because that meant reading outside this run's directory. The test includes it unchanged and all tolerances come from the harness.
- Configure output could not be written to a log outside the workspace. The existing `build` tree built and ran fine, so this made no difference.

**Summary for reviewer_notes:** Independent SSA/TBR agree; the bounded Newton loop (cap 100, n recorded) stores rho/f/df and the Newton state per iteration with nz/lo/hi recorded; eos_press_adj and eos_dP_adj sit at the mirrored positions; d_guess is plain T (R7, no reverse). R1–R9 clean, TBR/ARGS normative. V1 1.1e-13, V2 3.6e-16, V3 ok on 28 cases, with hand points at P = 1e6 (phase 1 below P0), T = 300 (Ice VI/VII) and rho_guess = 0.5.