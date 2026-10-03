The adjoint `roe_flux_adj` is written, all its tests pass, and an independent reviewer approved it, so its registry entry is now `verified`.

**Files**
- `src/adjoint/roe_flux_adj.hpp`: a forward sweep, then the same statements in exact reverse order with `adj()` on the left.
  - The inputs and `l2` are copied by value with `+x`, so every statement keeps the forward source's text.
  - The two entropy-fix tests (whether `|λ1|` and `|λ3|` are at least `δ`) are recorded once from `.v` in `b1` and `b3`, and the reverse sweep takes the same branches.
  - `F[0..2]` are output slots, each written once.
  - All arguments are thread-private, so the registry's `shared` list is empty.
- `tests/adjoint/test_roe_flux.cpp`: V1, V2 and V3 on five input domains: wide (the primal test's), subsonic, near-sonic right-moving (u ≈ c), near-sonic left-moving (u ≈ −c), and supersonic.
  - Hand-chosen points: Sod (shifted off `ut = 0` for V1, exact for V2/V3), Lax, a pure contact, equal states, and points on both sides of each entropy-fix switch.
  - V2/V3 also run exactly on the kinks: `ut = 0`, `|λ| = δ` and `λ = 0`.
  - An extra coverage case checks that each fix branch takes both arms (V1 points: λ1 fix 23 times, λ3 fix 28 times, neither 59 times) and that every V1 point is at least 1e-3 from every kink.
- `adjoints.toml`: forward hash stored, status `verified`, dated 2026-10-03, with the reviewer's notes. `tools/check_stale.py` reports `registry OK`.

**Review:** the reviewer checked rules R1–R9 and the statement-by-statement mirror, and confirmed the forward matches the textbook Roe scheme. It found no problems.

**Not done**
- **Mutation check:** I wanted to deliberately break the adjoint (drop the `δ` path, perturb a fix arm) in a scratch copy to confirm the test catches it. The command was refused because it needed approval and this session can't grant any, so it didn't run.
- **Device tests:** there is no V4 device test for `roe_flux` yet, and nothing was run on a GPU.

The largest value across the five domains, as printed by `ctest -R adjoint_roe_flux -V`:

Tests: V1 max rel err 3.75578e-09 | V2 max abs err 7.10543e-15 | V3 ok