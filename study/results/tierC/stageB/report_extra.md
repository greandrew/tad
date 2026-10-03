## Gate C-B, item by item (Session C4, proposed)

| item | holds? | evidence |
|---|---|---|
| 1. registry: `check_stale.py` names exactly the predicted stale set, and nothing after installation | **yes** | after extraction: the 6 direct + 3 transitive adjoints of plan §2d, nothing else; after level 7: `registry OK` (`study/results/runs/C/Blevel7.ctest.log`) |
| 2. every re-derived function has a verified repeat installed | **yes** | 9/9, 14 Stage B runs, all verified, $55.56 in total; first-round APPROVE in 13/14, `integrate_layer` r0 REJECT → APPROVE (judgement call J2); one derivation per function from level 2 on (J1), so pass rates rest on one run each |
| 3. every repeat passes the re-frozen hidden tests, incl. the non-finite retry points | **yes** | 14/14 PASS (`r*.hidden.json`), the `evolve_step` GSL_EBADFUNC pack and `integrate_layer`'s halving included |
| 4. primal equivalence | **yes, with J5** | ice arms of `eos_press`/`eos_dTdm` bitwise, `eos_density` 5e-16; whole model vs MAGRATHEA R ≤ 9.3e-14 (tight) at 25 points; f_w = 0 within 0.2·ode_tol of Stage A's `shot_residual` after the D1 fix (bitwise before it) |
| 5. gradient at B1–B3, near the faces and in Ice VI: on the tight FD plateau, ≥ 5 directions, event counts | **yes** | 7 points: adjoint = dual = implicit ≤ 7e-15, adjoint rows vs dual columns ≤ 3.4e-14, FD plateau 4.6e-10–8.4e-8, 6 directions each ≤ 3.6e-7, every event count 0 (`domain/check_p*.txt`, `counts_p*.txt`) |
| 6a. Earth-like MAP = exact fit from ≥ 3 starts | **yes** | 4/4 starts → M 1.0390, f_c 0.3057, f_m 0.6207, f_w 0.0736, log L ≤ 2.6e-18; Hessian eigenvalues 719, 2603 at h = 1e-3 and 1e-4 |
| 6b. broad prior: ridge documented, u-density mode unique | **yes** | broad-θ: the starts end on the ridge with log L ≈ 0 and a Hessian eigenvalue −3e-8 (the non-identifiable direction); broad-u: 4/4 starts → M 1.0376, f_c 0.5037, f_m 0.3125, f_w 0.1838 (spread ≤ 1.4e-6, objective equal to 4e-11 relative; three L-BFGS exits "ABNORMAL" at the noise floor, J6) |
| 6c. chains: R̂ ≤ 1.01, bulk ESS ≥ 400 per parameter, chain vs grid within 3 MCSE | **CHAINS_PENDING** | Earth-like (4 × 5000): R̂ ≤ 1.002, ESS ≥ 2357, f_w 0.0771 vs grid 0.0770 (0.06 MCSE); broad prior: re-run as 80 × 8000 per sampler (J4) — CHAINS_RESULT |
| 6d. comparison with Rice et al. (2025), reported, not gated | reported | f_w: Earth-like grid 7.70 % ± 2.76 % vs Rice 6.9 % ± 2.0 %; broad grid 15.3 % ± 8.6 % vs Rice 16.2 % ± 9.9 % |
| 7. V4: the changed `AAD_HD` functions on `build-cuda-nofmad` under max(1e-14, 10·d)·c | **yes** | `cuda_test_device_tierC` 17/17 cases (the 7 ice cases new), 153 assertions, on both trees (`v4_nofmad.txt`, `v4_fmad.txt`) |
| 8. judgement calls reviewed by the experimenter | **yes** | J1–J8 below, reviewed and approved by the experimenter on 2026-10-03 |

Performance (C3 protocol, not gated): PERF_RESULT

## Judgement calls of Session C4 (approved 2026-10-03)

- **J1 — one derivation per function.** From level 2 on, `REPEATS=1` (experimenter's decision, 2026-09-30); level 1
  keeps its 5 + 2 repeats. The variant stays `full`, so each run is comparable with Tiers A–C, but Stage B reports no
  repeat spread and its pass rates are single runs.
- **J2 — `integrate_layer` r0 resumed at the reviewer.** The account's spend limit cut the writer off after it had
  written its adjoint and test and before its registry step; the harness resumed the run at the reviewer
  (`--resume-writer`), counting the cut session as writer round 1. Round 1 was REJECTed for a development block the
  writer had not yet removed (its test did not compile in a fresh snapshot); round 2 was APPROVEd. The first attempt is
  kept as `r0.aborted-1`. The alternative was a fresh r0 (same cost, ≈ $12).
- **J3 — level 7 finished by hand.** The batch script stopped after installing `shot_residual` r0 and before its build,
  ctest and commit; those steps were run by hand with the script's commands (ctest 65/65, registry OK, `bf37d22`).
- **J4 — longer broad-prior chains, on a second machine.** At 4 × 5000 steps both broad-prior samplers missed the
  gate's R̂ and ESS thresholds (R̂ 1.07–1.10, ESS 36–42) while agreeing with the grid within 1.4 MCSE: a fixed
  random-walk proposal of 0.1 on a posterior spread along the core–mantle ridge mixes slowly. The samplers are
  unchanged; the chains were re-run as 80 × 8000 per sampler on an HP DL580 whose build reproduces the primary host's
  chain bit for bit. The short chains are kept in `chains_5000/`.
- **J5 — f_w = 0 against Stage A within 0.2·ode_tol, not bitwise.** The plan asked for bitwise equality; the D1 fix
  (at least one Newton step in the boundary solve, approved at the checkpoint) changes where the two-layer planet's
  phase switches land, so equality holds to the ODE tolerance. Stage A's recorded results are left as they are.
- **J6 — L-BFGS "ABNORMAL" exits accepted.** Three of four broad-u starts ended with SciPy's line-search failure; they
  sit at the converged start's point to ≤ 1.4e-6 in every coordinate with the objective equal to 4e-11 relative, i.e.
  at the noise floor of the loose solve.
- **J7 — the largest FD step skipped near f_w = 0.** At the near-face point the h = 1e-2 stencil leaves the simplex;
  that step is reported as such and the plateau is taken from the other eight.
- **J8 — Stage B costs.** 14 runs, $55.56 (the resumed `integrate_layer` r0 $12.47 of it, its cut first writer
  included); `shot_residual` r0 alone $14.10.
