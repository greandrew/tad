## eos_press_adj
I wrote the adjoint and its test, and all seven phases pass V1, V2 and V3. The registry entry is at `status = "review"` with `depends_on = ["debye3"]`, `shared = []` and the hash recorded by `--update`. Nothing was committed and no files under `include/aad/`, `DESIGN.md`, `.claude/` or `verify.hpp` were touched.

Files: written `/tmp/aad-study/C-eos_press-full-r2/src/adjoint/eos_press_adj.hpp`, `/tmp/aad-study/C-eos_press-full-r2/tests/adjoint/test_eos_press.cpp`; changed `/tmp/aad-study/C-eos_press-full-r2/adjoints.toml` (eos_press entry).

SSA: (the constants come first, as plain types: `R` and the molar masses as constexpr; the phase table (`eqn`, `n`, `electronic`, `V0` … `T0`) assigned once per switch path; `Kinfp` hoisted; b1 = (eqn == 0), b2 = (eqn == 2), b3 = electronic)
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `Pcold`: arms b1 (BM3), b2 (Vinet), else (Keane)
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(...)`
8. `thT = Theta / Temp`
9. `DT = debye3(thT.v)` ↔ `debye3_adj(thT, DT)`
10. `Eth = T(3 * n * R) * Temp * DT`
11. `thT0 = Theta / T(T0)`
12. `DT0 = debye3(thT0.v)` ↔ `debye3_adj(thT0, DT0)`
13. `Eth0 = T(3 * n * R * T0) * DT0`
14. `Pth`: arms b3 (with the electronic term), else
15. `out = Pcold + Pth`

The reverse sweep is statements 15 … 1 mirrored, with the branches on the same recorded b3 and b1/b2.

TBR: all phase-table constants and `Kinfp` are R7 constants. b1, b2 and b3 are recorded once (R4). Every ad local from statements 1–14 stays live (R1/R2). No external state is written, so no snapshots are needed. There are no loops in this body; debye3's bounded loop is inside `debye3_adj`.

Args: rho: private, Temp: private (phase is an R7 int and receives no accumulation).

Depends on: debye3 (verified). `check_stale.py` prints "registry OK" and reports no STALE (transitive) dependents; the only other lines are the 8 PENDING entries, which are informational.

Tests: V1 max rel err 2.35e-10 (worst phase, Fe hcp; others 1.9e-11 – 1.8e-10) | V2 max abs err 3.55e-14 (Rwd; condition factor 1 for every phase) | V3 ok (all 7 phases). 854/854 assertions pass.

Status: review

Judgement calls:
1. **Renamed parameter.** The forward's temperature parameter `T` is called `Temp` in the adjoint. It would clash with the template parameter `T` that the canonical signature requires, which makes the code ill-formed. The expression text is otherwise the same as the forward's.
2. **Phase table written out in full.** For R1, the switch in the adjoint assigns every constant exactly once in every arm, including `default`. The forward instead sets defaults and then overrides some of them per case. The constants keep the forward's plain types (`double`/`int`/`bool`), so expressions like `T(1.5 * K0)` match the forward exactly.
3. **Hoisted `Kinfp`.** This constant of the Keane arm is computed before the cold-curve branch so both sweeps of that arm can see it. This follows the `d16` precedent in `debye3_adj`.
4. **Test design.**
   - There is one spec per phase (0–6), with `phase` fixed in the wrapper lambdas as in `test_mode8_loglik.cpp`.
   - The invalid phase (returns NaN) is not tested, because V3 compares values and NaN != NaN.
   - The only kinks are debye3's region boundaries in `Theta/T` and `Theta/T0`. My hand-chosen V1 points put `Theta/T` into each debye3 region and stay at least 2 % from 4 and 35.35, based on hand-estimated Theta values.
   - I could not run a scratch program to check the random points directly, because ad-hoc binaries and `python3 -` need approval. I relied on V1's per-point check instead, and it passed everywhere.
   - The V2/V3-only boundary points (Fo `Theta/T`≈4, Brg `Theta/T0`≈4, Fe hcp `Theta/T`≈35) are close to the boundary, not exactly on it.
5. **Scratch cleanup.** I briefly put a scratch checker in `build/` and deleted it without running it.