## eos_density_adj

The re-derived adjoint fixes both reviewer findings. V1, V2 and V3 pass on all 16 specs, and the registry entry is back at `status = "review"`. Nothing was committed.

Files: `/tmp/aad-study/C-eos_density-full-r4/src/adjoint/eos_density_adj.hpp` (rewritten); `/tmp/aad-study/C-eos_density-full-r4/adjoints.toml` (`status` changed from `"failed"` to `"review"`; `check_stale.py --update eos_density` run, and the hash is unchanged at c5dca84e… because the forward has not changed). `tests/adjoint/test_eos_density.cpp` is unchanged.

SSA:
1. R7 constants `rho_eps_rel, eps_abs, max_iter, mFe, mSi, mMg, mO`.
2. R7 phase table `mmol, V0, P0`; every switch arm assigns each once.
3. `b_nf` (not-finite check).
4. `b_rng` (range check). The NaN arms of the `b_nf / b_rng / main` chain assign fixed values `below_P0 = false; reset = false; bfail = true;` and then `out = T(NAN)`.
5. `Pg = P / T(1E10)`.
6. `below_P0 = (Pg.v < T(P0))`.
7. `b_guess` (R7).
8. `d_guess` (R7; `eos_dP` called on values).
9. `reset = (b_guess || d_guess < T(0))`.
10. `r[0]`: either `T(mmol / V0) + Pg / T(1E3)` or `+rho_guess`.
11–13. `below_P0` arm: `f[0] = T(P0) - Pg; df[0] = T(0)`. Other arm: `pe[0] = eos_press(r[0].v…)`, `f[0] = pe[0] - Pg`, `df[0] = eos_dP(r[0].v…)`.
14. `bs[i]` (zero-slope test).
15. `rn[i] = r[i] - f[i] / df[i]` when `bs[i]`, otherwise `+r[i]`.
16. `blo[i]` and 17. `bhi[i]`, recorded from `rn[i].v` and `r[i].v` **before** anything is evaluated at `rn[i]`.
18–21. Step-limited arms: `r[i + 1] = T(0.95 | 1.05) * r[i]`, then `pe / f / df[i + 1]` at `r[i + 1]`.
22–24. Unlimited arm only: when `bs[i]`, `pn[i] = eos_press(rn[i].v…)`, `fn[i] = pn[i] - Pg`, `dfn[i] = eos_dP(rn[i].v…)` (constant `fn`/`dfn` when `below_P0`); otherwise `fn[i] = +f[i]`, `dfn[i] = +df[i]`. The arm then sets `r[i + 1] = +rn[i]`, `f[i + 1] = +fn[i]`, `df[i + 1] = +dfn[i]`.
25. `bc[i]` (convergence test).
26. `n = i + 1` on exit (starts at `n = max_iter`).
27. `bfail`.
28. `out`: `T(NAN)` or `+r[n]`.

TBR: `Pg`, `r[0]`, `pe[0]`, `f[0]` and `df[0]` are live. `rn`, `r`, `pe`, `f`, `df`, `pn`, `fn` and `dfn` are stored per iteration (R5). `bs[i]`, `blo[i]`, `bhi[i]` and `bc[i]` are recorded per iteration, and `n` is recorded (R5). `b_nf` and `b_rng` are recorded once. `below_P0`, `reset` and `bfail` are declared without an initialiser and assigned exactly once on every path, as in the `sf_substeps_adj` / `eos_press_adj` precedent. The four bool arrays no longer have `= {}`. No external state is written, so there are no snapshots.

Args: P: private, Temp: private, rho_guess: private

Depends on: eos_press, eos_dP

Tests: V1 max rel err 1.81e-11 (worst spec: Fe liquid above P0; all others ≤ 2.6e-14) | V2 max abs err 8.67e-19 (condition factor 1 on all specs) | V3 ok (16/16; 1816 of 1816 assertions passed)

Status: review

Judgement calls:
- **Finding 2 (zero-seed NaN·0).** I restructured the loop as the reviewer suggested. When a step limit applies, the forward overwrites its residual and slope at the Newton point without reading them. Those evaluations are now made only in the unlimited arm, so the forward values are unchanged. As a result, `eos_press_adj` and `eos_dP_adj` are never called at a discarded Newton point, and a clamped step at ρ ≤ 0 can no longer produce NaN·0 in `Temp.a` or `r[i].a`.
- **Finding 2 is still unconfirmed.** I did not find out whether any input in the test domains actually takes such a step. My scratch scan was blocked by the permission system twice: writing under `/tmp/eosscan`, and running a scratch binary built under `build/`, which I then deleted. For that reason I added no V1/V3 point for it.
- **Locals not assigned in the NaN arms.** `Pg` and the `ad<T>` arrays are assigned only in the main arm, as the previous review accepted (array elements past `n` are never assigned or read). Only the recorded bools get fixed values in the NaN arms.
- **Stale `reviewer_notes`.** The registry entry still holds the previous REJECT text and `verified_at = ""`. Updating those fields is the main agent's job, so I left them.
- **Registry check.** `check_stale.py` reports `registry OK`, with no `STALE (transitive)` dependents; the 6 `PENDING` entries are informational.