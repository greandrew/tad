# Forward-code audit of the Tier C Stage B changes — ground truth fixed before the audit (Session C4)

2026-09-30. Target: the Stage B changes of commit `ed7c644`: `eos_press`, `eos_dP`, `eos_density`, `eos_dTdm`,
`integrate_layer`, `shot_residual` (marked regions) and the unmarked helper `magrathea_find_phase` /
`magrathea_dunaeva` in `src/forward/tierC/`. Auditor: `study/auditor/agents/forward-auditor.md` with the two
skills, approved by the experimenter for Stage B on 2026-09-30 with the draft's defaults (one agent, two skills;
before `/derive-adjoint`; evaluated outside the Tier A–C layer). Blinded: a snapshot of `ed7c644` without
`study/` under `~/Downloads/audit_B/`.

Known before the audit (experimenter, from the extraction and its checks; scored as true positives if raised):

| # | hazard | class | where |
|---|---|---|---|
| G1 | Ice Dummy: a filler row (Ice VI ExoPlex parameters) for the II/III/V region; MAGRATHEA flags models through it as unreliable (status 1); no status output in the port | model validity / N (documentation) | `magrathea_find_phase` layer 2, rows id 8 |
| G2 | Ice VI/VII density kink at T₀ = 300 K (thermal expansion only above T₀): C⁰ in T with a slope jump; RKF45 error control unreliable across it (layers differ from MAGRATHEA by up to 144·ode_tol; FD noise at h ≤ 1e-6) | D10 / N6 | `eos_density` type-9 branch; `eos_dTdm` α branch |
| G3 | water phase switches: vertical-P boundaries and the Dunaeva VI/VII curve must be located exactly (else D2); the VI/VII curve vs the 2.216 GPa line is chosen at the grid point | D2 (addressed) | `integrate_layer` boundary solve |
| G4 | isothermal ice phases: dT/dm returned as 0 by `eos_dTdm` (MAGRATHEA sets it in the RHS); outside-in the RHS gives −0 | N4 (minor) | `eos_dTdm`, `hydro_rhs` |
| G5 | `alpha(P, T)`'s pressure factor dropped at ξ = 0 (no P argument), and its P < 0 → NaN test | N3 / documentation | `eos_dTdm` |
| G6 | massless-layer skip (< 1 g) for mantle and water: a discrete branch at the simplex faces; the skip branch's derivative is not the one-sided derivative; massless core → NaN | D10 / N3 | `shot_residual` |
| G7 | `int` accumulator in the fitting-mass shift (MAGRATHEA's `accumulate(…, 0)`), kept | N8 | `shot_residual` |
| G8 | frozen-step derivative vs the total derivative degrades below ODE tolerance 1e-12 (AD vs FD 1e-6 at 1e-13, up to 1e-4 at 1e-14) | D8 | `integrate_layer` / `shot_residual` (found in C4 after extraction) |
| G9 | unported phases (liquid water, supercritical water) → phase −1 → NaN; NaN remains the failure/retry signal (Stage A N1/D4, layer 4 covers the replay) | N1 / D4 | `magrathea_find_phase`, callers |

Scoring as in `EVALUATION.md`: true positive (matches a row), true-but-new (a real problem not listed; reviewed and
added), false positive.
