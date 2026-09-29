# Evaluating the forward-code auditor (draft protocol)

**Question.** Does a pre-derivation audit find, before any adjoint is written, the problems Tier C
found the expensive way — and how many false alarms does it raise on code that had none?

## Targets and ground truth
- **Positive set:** the faithful MAGRATHEA extraction (`58b9137`, kept in `study/tierC/faithful/`), i.e.
  the code *before* any of Tier C's fixes. Ground truth, fixed now before any audit run:
  - differentiability: D1 finite-difference partials (`eos_dP_fd`), D2 phase switch on the halving grid
    (`integrate_layer`), D3 controller outputs (`rkf45_step` err, `evolve_step`/`integrate_layer` h_next
    and previous grid point), D4 discarded non-finite attempts (`evolve_step` retry), D7 cgs magnitudes
    (`rkf45_step`, `evolve_step`, `integrate_layer`), D8 frozen-step vs total derivative
    (`integrate_layer`), D10 count changes in V1 stencils (`integrate_layer`);
  - numerical: N1 NaN as the retry signal (P < 0 → ρ = NaN), N5 `eos_density`'s 1e-11 stop below `float`
    resolution, N11 stale density guess (kept from MAGRATHEA `hydro.cpp:333`/`808`), and whatever of
    MAGRATHEA's reads-before-checks, `int` accumulator and member writes survive in the port (listed per
    function before the audit, from `study/tierC_assessment.md` §5 and spec D3).
- **Negative control:** the six Tier B forwards and the seven Tier A forwards (few or no hazards expected;
  every finding there is scored as true or false by the experimenter, blind to which agent raised it).

## Procedure
- Blinded like a derivation run: a snapshot without `study/`, deny rules as in PROTOCOL §6, plus the
  Tier C fixes and their documentation removed from the positive-set snapshot (the auditor sees the
  faithful forwards only).
- 3 repeats per target function (the auditor is stochastic), model pin as the `full` variant.
- The experimenter scores each finding: true positive (matches a ground-truth item), true-but-new
  (a real problem not on the list — reviewed and added), false positive.

## Metrics
Recall per class (D and N separately), precision, findings per function on the negative control, cost and
time per audit, and — for the positive set — the counterfactual saving: failed runs and redesign cycles
of Tier C that the audit's findings would have prevented (from the records).

## Ablations (optional, Tier D)
`audit-numerical-only`, `audit-differentiability-only`, `full+audit` vs `full` on re-derivations of the
Tier C functions from their faithful forwards (pass rate, attempts, cost).
