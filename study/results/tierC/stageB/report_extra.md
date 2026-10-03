## Gate C-B, item by item (Session C4; closed 2026-10-03; J10 resolved in Session W)

| item | holds? | evidence |
|---|---|---|
| 1. registry: `check_stale.py` names exactly the predicted stale set, and nothing after installation | **yes** | after extraction: the 6 direct + 3 transitive adjoints of plan §2d, nothing else; after level 7: `registry OK` (`study/results/runs/C/Blevel7.ctest.log`) |
| 2. every re-derived function has a verified repeat installed | **yes** | 9/9, 14 Stage B runs, all verified, $55.57 in total; first-round APPROVE in 13/14, `integrate_layer` r0 REJECT → APPROVE (judgement call J2); one derivation per function from level 2 on (J1), so pass rates rest on one run each |
| 3. every repeat passes the re-frozen hidden tests, incl. the non-finite retry points | **yes** | 14/14 PASS (`r*.hidden.json`), the `evolve_step` GSL_EBADFUNC pack and `integrate_layer`'s halving included |
| 4. primal equivalence | **yes, with J5** | ice arms of `eos_press`/`eos_dTdm` bitwise, `eos_density` 5e-16; whole model vs MAGRATHEA R ≤ 9.3e-14 (tight) at 25 points; f_w = 0 within 0.2·ode_tol of Stage A's `shot_residual` after the D1 fix (bitwise before it) |
| 5. gradient at B1–B3, near the faces and in Ice VI: on the tight FD plateau, ≥ 5 directions, event counts | **yes** | 7 points: adjoint = dual = implicit ≤ 7e-15, adjoint rows vs dual columns ≤ 3.4e-14, FD plateau 4.6e-10–8.4e-8, 6 directions each ≤ 3.6e-7 relative to the directional derivative (≤ 6.4e-8 of \|g\|·\|Δθ\|, the domain table's measure), every event count 0 (`domain/check_p*.txt`, `counts_p*.txt`) |
| 6a. Earth-like MAP = exact fit from ≥ 3 starts | **yes** | 4/4 starts → M 1.0390, f_c 0.3057, f_m 0.6207, f_w 0.0736, log L ≤ 2.6e-18; Hessian eigenvalues 719, 2603 at h = 1e-3 and 1e-4 |
| 6b. broad prior: ridge documented, u-density mode unique | **yes** | broad-θ: the starts end on the ridge with log L ≈ 0 and a Hessian eigenvalue −3e-8 (the non-identifiable direction); broad-u: 4/4 starts → M 1.0376, f_c 0.5037, f_m 0.3125, f_w 0.1838 (spread ≤ 1.4e-6, objective equal to 4e-11 relative; three L-BFGS exits "ABNORMAL" at the noise floor, J6) |
| 6c. chains: R̂ ≤ 1.01, bulk ESS ≥ 400 per parameter, chain vs grid within 3 MCSE | **yes, with J9** | Earth-like (4 × 5000): R̂ ≤ 1.002, ESS ≥ 2357, f_w 0.0771 vs grid 0.0770 (0.06 MCSE). Broad prior, 80 × 8000 per sampler (J4): corrected bulk ESS ≥ 2798, f_w 0.1539 vs grid 0.1527 (0.70 MCSE), R̂ 1.031–1.034 for f_c, f_m, f_w (1.002 for M) — above 1.01 (J9). Mode 8's sampler as written: ESS ≥ 3798, R̂ ≤ 1.021, f_w 0.1609 vs its grid target 0.1524, **6.5 MCSE off** — a finding, not a gate item: the bias of its truncated re-draw proposal (as C3 reported its mass double count) |
| 6d. comparison with Rice et al. (2025), reported, not gated | reported | f_w: Earth-like grid 7.70 % ± 2.76 % vs Rice 6.9 % ± 2.0 %; broad grid 15.3 % ± 8.6 % vs Rice 16.2 % ± 9.9 % |
| 7. V4: the changed `AAD_HD` functions on `build-cuda-nofmad` under max(1e-14, 10·d)·c | **yes** | `cuda_test_device_tierC` 17/17 cases (the 7 ice cases new), 153 assertions, on both trees (`v4_nofmad.txt`, `v4_fmad.txt`) |
| 8. judgement calls reviewed by the experimenter | **yes** | J1–J9 approved by the experimenter on 2026-10-03; J10 resolved in Session W (step 5 re-run, step 6 dropped; experimenter's decision) |

Performance (C3 protocol, not gated; core 2, `schedutil`, g++ -O2 driver): one gradient (adjoint, `adj3`) costs
2.21–2.52 primal solves at B1–B3 and the two MAPs (dual `dual3` 1.62–1.78, centred differences 5.98–6.05); one
`shot_residual_adj` costs 10.8 primal shots, 51 % of it recompute of the leaves and 49 % reverse sweeps (Stage A: 10.4
and 56 %); peak heap of the host-only adjoints: water layer 2.3 MB, core layer 30.2 MB, three-layer shot 30.3 MB. The
CoDiPack/Enzyme baseline matrix (step 5) was re-run on a quiet machine in Session W (J10); step 6 was dropped.

## Judgement calls of Session C4 (J1–J9 approved 2026-10-03; J10 resolved in Session W)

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
- **J9 — R̂ above 1.01 for the broad prior accepted** (experimenter's decision, 2026-10-03). R̂ is computed on
  half-chains; with this fixed random-walk proposal each 8000-step chain has a bulk ESS of ≈ 35, so a half-chain ≈ 17
  and R̂ ≈ √(1 + 1/17) ≈ 1.03, as measured. More chains raise the total ESS but cannot lower R̂ (a longer warm-up raises
  it: 1.038 at 2000, 1.045 at 3000); ≈ 3× longer chains would. The inference rests on the total ESS (≥ 2798) and the
  agreement with the grid (0.70 MCSE).
- **J10 — performance steps 5–6 provisional.** The Tier D session started on the same machine while
  `run_perf_tierC_B.sh` was in step 5: steps 1–4 (per-function, whole gradient, profile, memory) finished at 09:12 UTC
  before its first commit (09:48); steps 5–6 (09:12–11:05) overlapped Tier D's builds, self-tests and D2 runs (from
  10:31). They are to be re-run when the machine is quiet: `study/tierC/run_perf_tierC_B.sh 5 6`.
  **Resolved in Session W (experimenter's decision, 2026-10-03):** step 5 re-run alone on core 2, 18:39–20:27 UTC
  (built at `7bc6bf1`, records clean, commit `c8c0b98`); CoDiPack/aad moved by a median 0.6 % (max 15.5 %) from the
  provisional records (`c1aaeef`), and the load artefact is gone (clang `-O3` `eos_press` primal 402 ns, was 565 ns). Step 6
  dropped: with one derivation per function (J1) it timed only r0 of three composites, duplicating step 1; no report read
  `perf/C-B-repeats/`, whose provisional records stay as data.
- **J8 — Stage B costs.** 14 runs, $55.57 (the resumed `integrate_layer` r0 $12.47 of it, its cut first writer
  included); `shot_residual` r0 alone $14.10.
