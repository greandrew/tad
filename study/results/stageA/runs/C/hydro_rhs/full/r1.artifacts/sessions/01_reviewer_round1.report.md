## Review: hydro_rhs_adj — APPROVE

I checked the adjoint, found no rule violations, and all of V1, V2 and V3 pass when I ran them. One check is still open: I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified, because comparing its hash against the other study trees needed approval and was blocked.

**Independent SSA/TBR agree: yes.** My own analysis, done before opening the adjoint, matched it with no differences:
- **SSA:** `rho = eos_density(y1.v, y2.v, rho_guess.v, phase)`, then a bool recorded from `dir > 0`.
  - `+` arm: `dydx[0]`, `dydx[1]`, then `eos_dTdm(x, y0, rho, y2)`.
  - `−` arm: `dydx[0]`, `dydx[1]`, then `m2 = Mtot − x` (needs its own local because `eos_dTdm_adj` takes `ad<T>&`), then `dT = eos_dTdm(m2, …)`, then `dydx[2] = −dT`.
  - Finally `out = +rho`.
- **TBR:** `rho`, `m2` and `dT` are live locals. There is no in-out state and nothing needs a snapshot; `dydx` is output-only.
- **Argument classes:** all private, matching the registry's `shared = []`.
- **Math used:** `pow(u, c)` with c = 4, which has a row in `partials.md` and no kink note, and division. The branches that matter live in the two callees: the `r < 1` branch in `eos_dTdm`, and the start, limiter, loop-count and `below_P0` switches in `eos_density`.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1:** inputs are never assigned. `m2` and `dT` are assigned once, only in the `−` arm. Each `dydx[k]` and `out` is written once on every path.
- **R3:** the reverse sweep is `adj(out)`, then the mirrored arm under the same `b0`, then `eos_density_adj` last. Running `eos_density_adj` last means `rho.a` has already collected its adjoint from `dydx[0]`, from `eos_dTdm_adj` and from `out`. Callee argument orders match their signatures.
- **R4:** `b0` comes from the control integer `dir` and is not evaluated again.
- **R7:** the `constexpr double pi` and `G` copy the forward's own constants, and literals are written `T(4 * pi)`, `T(-G)`, `T(1)`. This is allowed (DESIGN.md §8 permits `constexpr` scalars).
- **R8:** the grep for bare `ad<T>` on a right-hand side found nothing; value copies are `+rho` and `-dT`.
- **R9:** the grep found no atomics, warp intrinsics or `#if`, and no `aad::shared`, which is correct since nothing is listed as shared.
- **Signature (DESIGN.md §4):** differentiated arguments stay in place, `dir` and `phase` keep their type and position, `dydx` becomes `ad<T> (&)[3]`, and the returned density is the trailing `out`.
- **Two borderline points I accepted:**
  - In the `+` arm the composite result goes straight into the output slot `dydx[2]`, mirrored by `eos_dTdm_adj(..., dydx[2])`. That meets the callee contract exactly as a separate local would.
  - The `TBR` and `ARGS` comment lines follow the required format: two lines, locals only on the `TBR` line (the `dydx` item states the no-snapshot conclusion), and the `ARGS` line in signature order without `out`.

**Test:** it includes `verify.hpp` and sets no tolerance of its own.
- **Scaling:** outputs are rescaled by exact powers of two so V1 and V2 don't fall back to the floor of 1. This makes the checks stricter and doesn't change any ratio.
- **Coverage:** 8 phase cases, including the `below_P0` case, and within each: both `dir` arms (`in`/`out`) plus a `centre` case on the `r < 1` arm. V1 points sit at r = 0.5, with a step of about 5.5e-6, so they are far more than 10h from r = 1. The V2/V3 points include r = 1 − 1e-7 and r = 1 exactly, plus the `eos_density` threshold points.
- **Domain:** Mtot − x > 0 everywhere and r > 0.
- **Aliasing:** not applicable, since no index is a parameter.

**Results (as I ran them, `ctest -R adjoint_hydro_rhs -V`):**

| Check | Result |
|---|---|
| V1 | Pass on all 24 cases. Max relative error 4.8e-7 (Fe liquid, centre); the rest are 1e-8 or below. |
| V2 | Pass on all 24 cases. The absolute errors are large only because the outputs are scaled up by as much as 2^186; condition factor 1 to 956 (worst: Fo). |
| V3 | Ok on all 24 cases. |
| Overall | 15618 of 15618 assertions passed. |

`tools/check_stale.py` reports "registry OK". The only other lines are four pending entries for functions whose adjoints don't exist yet.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror: `b0` records `dir > 0` once; composite `eos_density`/`eos_dTdm` calls are mirrored by `eos_dTdm_adj` (into `dydx[2]` directly in the `+` arm, via SSA locals `m2`/`dT` in the `−` arm) and `eos_density_adj` last, after all of `rho`'s adjoint has been collected. V1/V2/V3 pass on 8 phase cases × (`in`, `out`, `centre` r<1), with exact power-of-two output rescaling and r = 1 edge points in V2/V3; no format findings.