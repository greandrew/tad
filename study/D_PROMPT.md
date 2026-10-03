# Session D — Tier D: maintenance (D1) and ablations (D2)

Paste the block below as the first message of a new session on this machine. It replaces the D1/D2 prompts in
`study/PAPER_PROMPTS.md` for running; that file keeps the paper-level description (RQ3, RQ4, Gate D).

---

> Read `study/HANDOFF.md` first, then:
> - `study/PROTOCOL.md`: §1 (RQ3, RQ4), §3 (variants), §5 (run procedure), and the amendments from 2026-09-25 on;
> - `study/PAPER_PROMPTS.md`, Tier D and Session W;
> - `study/results/tierC/stageB/report_extra.md` (Gate C-B and the C4 judgement calls);
> - `study/production/README.md` (the post-study policy: it makes claims that Tier D measures).
>
> Branch `Paper_TierC` (or a new `Paper_TierD` from it once Tier C is committed); start from a clean tree. The frozen layer
> is layer 4: `.claude/`, DESIGN.md, `include/aad/`, `tests/adjoint/verify.hpp`. Change it only by an amendment I approve.
> Tier D measures that layer; the production policy in `study/production/` stays uninstalled until the study ends.
> Model pin: writer and reviewer `claude-opus-5-5` in every variant.
>
> Study scripts need Python ≥ 3.11: run them with `PATH=$HOME/anaconda3/bin:$PATH`.
>
> **Credit is limited.** The account hit its monthly spend limit on 2026-09-30. Cost every batch before running it. A
> batch stopped by the limit exits 6 and resumes with the same command; a writer cut off mid-run resumes with
> `derive_run.py --resume-writer`. Measured cost of one `full` run per function: Tier B $1.19–2.21 (all six: ≈ $10);
> Tier C leaves $1.05–3.74, `evolve_step` $4–6, `integrate_layer` $12–15, `shot_residual` $7–14 (all twelve: ≈ $51).
> PAPER_PROMPTS' full design costs roughly $1,500 for D2 (18 functions × 5 variants × 5 repeats) plus $500–900 for D1
> (240 runs).
>
> ### Part 0 — close Tier C first (no agents)
>
> If HANDOFF's "Finish C4" item is still open, do it first:
> - copy the broad-prior chains back from the DL580;
> - run `infer/analyse_B.py` and check the gate thresholds;
> - fill the placeholders in `report_extra.md` once the local `run_perf_tierC_B.sh` has finished;
> - regenerate `study/results/tierC.md` and record Gate C-B closed.
>
> If the chains miss R̂ ≤ 1.01 or ESS ≥ 400, stop and ask me. Do nothing in Tier D before Tier C is committed.
>
> ### Part 1 — plan, then stop at a checkpoint (nothing that costs money before my approval)
>
> 1. **Which code Tier D runs on.** Nine Tier C functions changed in Stage B and have only one `full` run (two for `eos_dP`,
>    five for `eos_press`); their Stage A versions (copies in `study/tierC/stageA/`) have five `full` runs on layers 3–4.
>    Tier B's `full` runs are on layers 1–3, not on layer 4. D2's paired comparisons need `full` and the variants on the same
>    forward and the same layer.
>    - Propose a pairing: which forwards, which layer, which existing `full` runs count, and which `full` runs must be added.
>    - Price the added `full` runs.
> 2. **D1 — maintenance (RQ3).** Design the maintenance mode of `run_derivation.sh` as PAPER_PROMPTS asks: keep the stale
>    adjoint, test and registry entry in the snapshot and start the writer with `/derive-adjoint <target>`. Show me the change
>    before using it.
>    - Design `study/mutate.py` with classes M1–M8: deterministic, reversible, applied on a throwaway branch and committed.
>    - Say how M7 (a new call) and M5 (loop-carried state) are made to fit each chosen function.
>    - Measure, for every mutation:
>      - whether the PostToolUse hook and `check_stale.py` flag it, transitive dependents included;
>      - whether the old adjoint fails V1/V2 against the mutated forward (it should, except M8);
>      - for every transitive dependent, whether its old adjoint still passes its own tests against the re-derived callee.
>      That last item is evidence for or against the production policy's signature-based staleness rule; it costs no agent
>      runs.
>    - Pick the 10 functions across Tiers A–C, and say why.
>    - Hook detection, `check_stale.py` and the old-adjoint V1/V2 check cost no agent runs. Only the re-derivations do.
> 3. **D2 — ablations (RQ4).** Write the five variants (`no-reviewer`, `no-tbr`, `no-rules`, `no-skills`, `bare`) as
>    `study/variants/<v>.json` with `snapshot_patch` scripts, each one change from `full`. Show me each variant's diff against
>    `full`.
>    - In ablation runs the harness's own V1–V3 and the hidden tests are the final verdict, whatever the agents claim. A claim
>      of success the harness rejects is a false success.
>    - Composites use the installed `full` adjoints of their callees.
> 4. **Designs and costs.** Give me three options with run counts, dollar estimates and wall time, built from the measured
>    costs above:
>    - (a) PAPER_PROMPTS' full design;
>    - (b) a reduced design that still answers RQ3 and RQ4: fewer repeats (e.g. 3), D2 on the Tier B functions plus the Tier C
>      leaves, and the expensive composites (`evolve_step`, `integrate_layer`, `shot_residual`) under `full` and
>      `no-reviewer` only;
>    - (c) the smallest design worth reporting.
>    For each option, say what statistical claim it supports: paired per-function differences, false-success rates with
>    intervals. Recommend one.
> 5. **Gate D.** Restate Gate D for the chosen design. If you propose a change, mark it as an amendment for my approval.
>
> ### Part 2 — after my approval
>
> 6. Implement and self-test the maintenance mode, `mutate.py` and the variants. Add a blinding self-test per variant. Commit.
> 7. Run D1, then D2:
>    - `study/run_batch.sh`, leaves before composites, clean tree;
>    - side work in a worktree under `~/Downloads`; never commit a file a running batch appends to;
>    - `study/hidden_verify.py` on every Tier B/C record;
>    - record every intervention in the run's notes.
>    Long CPU-only jobs may go to the DL580 (HANDOFF, decision 12); agent runs stay on this machine.
> 8. Write `study/results/tierD_maintenance.md` and `study/results/tierD_ablation.md` from report scripts, as the earlier
>    tiers do, with the tables PAPER_PROMPTS lists:
>    - D1: mutation class × detection rate × false-positive rate × re-derivation pass rate × cost, plus the
>      transitive-dependent finding;
>    - D2: variant × first-attempt pass rate × final pass rate × false-success rate × findings by rule × cost, paired per
>      function against `full`.
> 9. Check Gate D item by item. Record every judgement call for my review. Commit per step, and update `study/HANDOFF.md` at
>    the end.
>
> Plan first and show me the plan before running anything that costs money or takes more than an hour.
