---
name: numerical-review
description: Review forward (primal) numerical code for bad numerical practice before it is differentiated or relied on — NaN/Inf used as a signal, exit/exceptions as control flow, unguarded domain errors, exact float comparisons, ad hoc tolerances, cancellation, magnitudes near overflow or underflow, integer/float mix-ups, reads before null checks, hidden mutable state. Use on any function under src/forward/ before /derive-adjoint, when porting scientific code, or when asked to "review the numerics". Produces a findings report with proposed fixes; changes nothing without the user's approval.
---

# Numerical review (proposal draft — not part of the frozen study layer)

Target `$ARGUMENTS`: a file or `<file>::<name>`. Read the whole function and every function it calls.
The question is only: **is this sound numerical code?** Differentiation is the other skill's
concern (`differentiability-audit`); report a finding there only if it also belongs here.

## Checklist (each finding gets one class)

| Class | Look for | Typical fix (proposed, never applied unasked) |
|---|---|---|
| N1 non-finite as a signal | NaN/Inf produced deliberately or tolerated and then tested (`!isfinite`, `x != x`), e.g. an EOS returning NaN for P < 0 so the caller retries | return a status; do not evaluate the state that would be discarded |
| N2 abort as control flow | `exit`, `abort`, `throw` inside numerical routines | status output; caller decides |
| N3 unguarded domain | `log`, `sqrt`, `pow`, division whose argument can reach ≤ 0 or 0 on a reachable input | guard with a status, or document and assert the domain |
| N4 exact comparison | `==`/`!=` on computed floats, ties decided by rounding | compare with a stated tolerance, or on exact quantities only |
| N5 tolerance hygiene | magic tolerances, absolute tolerances on dimensional quantities, a tolerance below the type's resolution (e.g. 1e-11 relative in `float`) | name, scale and justify; tie to the type |
| N6 cancellation / conditioning | differences of nearly equal large numbers, difference quotients, long unscaled sums | reformulate, scale, or document the condition number |
| N7 magnitudes | quantities spanning > 1e±100, cgs values near 1e12–1e27 mixed with O(1) | rescale or document units at the interface |
| N8 type mix-ups | `int` accumulators for floats (`accumulate(…, 0)`), implicit narrowing, `float` literals in `double` code | correct the type |
| N9 read before check | pointer/optional dereferenced before its null/validity test; uninitialised reads | reorder |
| N10 hidden state | globals, statics, members written during evaluation (defaults filled in on first call), caches | make explicit inputs/outputs |
| N11 stale inputs | a value from a previous iteration or grid point used where the current one is meant (e.g. a density guess from the previous pressure) | use the current value, or document the intent |

## Procedure
1. List every loop, branch, solve, special function and error path, with file:line.
2. For each checklist class, state *found* (with file:line and a one-line reason) or *not found*.
   Evidence beats suspicion: where cheap, run the code (a small driver) to show the problem.
3. For each finding, propose a fix and say whether it changes results (bitwise / rounding level /
   algorithmically). Mark fixes that change results as **needs decision**.
4. Report (below). Change no file. The user approves fixes one by one; only then apply them, rebuild,
   and rerun the function's primal tests.

## Report format
```
## Numerical review: <target>
Findings: <n> (needs decision: <m>)
N<k> <file>:<line> — <what> — evidence: <run/inspection> — fix: <proposal> — changes results: <no|rounding|yes>
...
Not found: N<…>, …
```
