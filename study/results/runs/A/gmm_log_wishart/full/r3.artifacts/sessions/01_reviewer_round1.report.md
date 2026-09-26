## Review: gmm_log_wishart_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own analysis from the forward function before opening the adjoint:
- **SSA:** `e[j] = exp(shared(q[kD+j]))`, `frob[j+1] = frob[j] + e[j]*e[j]`, `sumq[j+1] = sumq[j] + shared(q[kD+j])`, then `frob[D+t+1] = frob[D+t] + shared(l)*shared(l)`. After that come `int n` and `out = T(nD)*log(gamma/sqrt(T(2))) - T(0.5)*gamma*gamma*frob[D+L] + T(m)*sumq[D]`.
- **TBR:** `frob`, `sumq` and `e` are stored per iteration (R5). No external state is written, so nothing needs a snapshot (R6 n/a).
- **ARGS:** `q` and `l` are shared-scattered. `k`, `gamma` and `m` are R7 constants (`gamma` is documented as not differentiated, so it stays `T`) and are not on the ARGS line.
- **Math functions:** `exp` has no note. `log` and `sqrt` are only applied to plain-`T` constants, so their partials are never evaluated. There are no kinks or domain points to test beyond `gamma > 0`.

The adjoint matches all of this, including `frob[0]`/`sumq[0] = T(0)` and the order of the three statements inside the loop body.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is exactly the TBR line, the ARGS line, the forward sweep and the reverse sweep. The signature is `(k, q, l, gamma, m, out)`: forward order, with the output last (DESIGN §4).
- **R3:** each forward/reverse pair has identical expression text: 19↔42, 20↔41, 22↔39, 23↔38, 24↔37, 27↔34, 30↔32. Both loops run in reverse and the loop bodies are reversed.
- **R8:** the grep hits at lines 23, 24, 27, 34, 37 and 38 are all expressions (`x + …`), not bare copies.
- **R9:** the grep for device tokens finds nothing. `aad::shared` wraps every use of `q` and `l` in both sweeps (lines 22, 24, 27×2, 34×2, 37, 39), and no other argument is wrapped. This matches the registry `shared = ["q", "l"]`.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals only; listing the plain-int `L` and `n` is extra but allowed. The ARGS line leaves out `out` and the R7 parameters, which is correct.

**Tests (run by me):** `adjoint_gmm_log_wishart` passed: 6/6 test cases, 880 assertions.
- **Configuration k=1, γ=1.5, m=2:** V1 max relative error 2.90e-10 over 11 points; V2 max absolute error 1.78e-15; V3 ok.
- **Configuration k=0, γ=0.7, m=0:** V1 max relative error 1.48e-10 over 11 points; V2 max absolute error 8.88e-16; V3 ok.
- The test includes `verify.hpp`, whose tolerances are unchanged (1e-6 / 1e-12 / 1e-14 / 1e-14, as in DESIGN §9), and the test sets none of its own.
- The input domain is q ∈ [-1.5, 1.5] and l ∈ [-2, 2], with γ > 0 fixed.
- Hand-chosen points: all zeros, the domain corner, and a mixed-sign point. None are needed for kinks, since there are none.
- Using two values of `k` covers the unread row: its adjoint must be exactly 0, which V1 checks. No element is written, so no aliasing case is needed.
- `check_stale.py` reports "registry OK".

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR match, R1–R9 clean, q/l wrapped in `aad::shared` at every use; V1 ≤ 2.9e-10, V2 ≤ 1.8e-15, V3 ok for both configurations (k=1, m=2 and k=0, m=0).