---
name: differentiability-audit
description: Audit a forward function for hazards to differentiating it with the aad library — difference quotients inside the model, discrete events snapped to a grid, rounding-dominated outputs, work discarded after non-finite values, implicit solves, piecewise outputs from solvers, magnitudes that defeat V1/V2, opaque library calls. Use on any function before /derive-adjoint, especially code ported from an existing application; probes with dual<double> and central differences. Produces a hazard report with options; changes nothing without the user's approval.
---

# Differentiability audit (proposal draft — not part of the frozen study layer)

Target `$ARGUMENTS`: `<file>::<name>` (and its callees). Load `aad-semantics` first. The question is:
**will an adjoint of this code be a correct, verifiable derivative of what the user wants?**
Numerical hygiene is `numerical-review`'s job; run that first.

## Hazard classes

| Class | Pattern | How to detect | Options (the user decides — these change the model) |
|---|---|---|---|
| D1 difference quotient inside the model | a numerical derivative (`gsl_deriv_central`, (f(x+h)−f(x−h))/2h) used as a model quantity | read; V2/V1 conditioning ∝ 1/h | analytic derivative of the same model; or keep and accept condition-aware verification |
| D2 event snapped to a grid | a discrete event (phase change, contact, threshold) located by step halving / bisection to a fixed fraction, not solved for | dual vs central differences disagree by O(%) while values are smooth; forcing a single branch makes them agree | locate the event exactly (bounded secant/Newton, differentiated); or report the derivative of the executed path |
| D3 rounding-dominated output | adaptive-step error estimates, suggested step sizes, anything whose value is set by rounding at tight tolerance | tangent linearity defect ≈ its own size; long-double run takes another path | non-differentiated output (`scalar_t<S>&` + `aad::value`, DESIGN §4) |
| D4 discarded non-finite work | an attempt producing NaN/Inf that is then discarded and retried | read; the adjoint replays it (0·NaN) | numerical fix (N1: don't evaluate it); library zero-seed skip covers the replay |
| D5 implicit solve | the output is a root/optimum of an iterative solver (Newton, Brent, hybrids, shooting) | read; unrolled derivative ≠ implicit derivative at loose tolerance | implicit-function rule in the caller; or bounded iterations run to tight tolerance |
| D6 piecewise solver output | the returned value is a bracket end, last trial point, or a selection | read | return the root, not the bracket; differentiate implicitly |
| D7 magnitudes vs verification | derivatives of 1e24 with elasticities of 1e-14; outputs of 1e12 | quick V1/V2 probe at native units with a forward-mode reference adjoint | rescale interfaces, or rely on condition-aware V1/V2 |
| D8 frozen vs total derivative | adaptive control (step counts, iteration counts) that the derivative holds fixed | dual vs FD gap ∝ tolerance | document "derivative at the executed sequence, agrees to O(tol)"; choose V1 tolerances accordingly |
| D9 opaque calls | library calls through `double*`/`void*` (GSL, BLAS, callbacks) | read | templated port of the same algorithm (licence!) |
| D10 cap/count changes | bounded or uncapped loops whose count changes under V1's perturbation | count at x ± h | treat as a kink for V1 (DESIGN §9) |

## Procedure
1. Map loops, solves, events, library calls and outputs (reuse numerical-review's map if present).
2. **Probe**, don't guess: write a scratch driver that instantiates the forward on `dual<double>` and
   compares with central differences (h-sweep 1e-2 … 1e-8) at 2–3 realistic points; repeat with one
   branch forced where D2 is suspected; run a native-units V1/V2 check with a forward-mode reference
   adjoint through `tests/adjoint/verify.hpp`.
3. For each hazard: class, file:line, evidence (numbers), options with their consequence for the primal
   (bitwise / rounding / algorithmic) and for the derivative.
4. Report. Change no file. After the user approves an option, apply it, rerun the primal tests and the
   probe, and record the change (it is a modification of the model the user must be able to cite).

## Report format
```
## Differentiability audit: <target>
Hazards: <n>
D<k> <file>:<line> — <what> — evidence: <probe numbers> — options: (a) … (b) … — primal effect: <…>
...
Probe: dual vs FD max rel <…> (plateau h = …); native V1/V2 with reference adjoint: <pass/fail per output>
```
