# Forward-code auditor — proposal (draft for the experimenter)

2026-09-28 · Status: **draft**. Nothing here is installed in `.claude/`; the frozen study layer is
unchanged. Motivation: every problem Tier C met on MAGRATHEA was visible in the forward source before
any adjoint was written, and cost failed runs or redesign cycles to find:

| hazard (Tier C) | found by | cost | fix adopted |
|---|---|---|---|
| phase switch snapped to the step-halving grid (D2) | experimenter probe after extraction | 1 redesign | exact boundary solve |
| finite-difference EOS partials (D1) | 5 failed runs | $44, 1 redesign | analytic partials |
| rounding-dominated controller outputs (D3) | native-units validation | 2 protocol iterations | non-differentiated outputs |
| cgs magnitudes vs V1 (D7) | native-units validation | 2 protocol iterations | layer-3 V1 scale |
| NaN in discarded attempts replayed (D4, from N1) | 5 failed runs | ≈ $85 | layer-4 zero-seed skip |
| shooting solve returns a trial point; Brent returns a bracket end (D5, D6) | assessment | — | implicit rule in the driver |
| GSL `double*` callbacks (D9) | assessment | — | templated ports (GPL) |

Numerical-practice findings on the same code (assessment §5): reads before null checks, a density guess
from the previous grid pressure, an `int` accumulator, `exit(1)` in EOS routines, members written during
evaluation, NaN as the retry signal, and a `float` instantiation whose 1e-11 tolerance is below `float`
resolution.

## Files
- `skills/numerical-review/SKILL.md` — N1–N11, general numerical soundness (useful without AD).
- `skills/differentiability-audit/SKILL.md` — D1–D10, AD-specific, with probes.
- `agents/forward-auditor.md` — one agent running both passes; proposes, the user approves.
- `EVALUATION.md` — how to measure it against Tier C's recorded ground truth.

## Decisions for you
1. **One agent or two.** Draft: one agent, two skills (reads the source once; either skill can be
   ablated). Alternative: a separate `numerical-reviewer` agent usable on code with no AD.
2. **Where it sits.** Draft: before `/derive-adjoint`, invoked by the main agent on new or ported
   forwards, and on demand after a derivation fails for reasons outside the adjoint.
3. **Study placement.** Not in the Tier A–C layer. Evaluate as its own experiment (`EVALUATION.md`), and
   optionally as a Tier D variant `full+audit`.
