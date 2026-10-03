## Review: burgers_steps_adj — APPROVE

I approve this adjoint: it follows every rule, all tests pass, and the only problem is a small wording issue in the `// TBR:` comment line. One check is incomplete: I could not confirm that `tests/adjoint/verify.hpp` is unmodified. My checksum command was blocked by the permission layer (a relative path after `cd` needs approval, and this session can't grant it). The test includes it and sets no tolerances of its own, but whether its contents are original is still open.

Independent SSA/TBR agree: yes. My own pass, done before opening the adjoint, found:
- **Stored per step:** the state `u[n][i]` and flux `F[n][i]`, with `u[0][i] = +u0[i]`.
- **Recorded bools:** `b[n][i]`, computed from `.v` with exactly the forward's `T(0.5)*(u_i + u_ip) >= T(0)`.
- **J:** partial sums `Js[i]`, and `J = +Js[M]` assigned once.
- **Math:** only `+ - *`, so there are no partials.md rows to check.
- **Kink:** at `u_i = -u_{i+1}` (the upwind select).
- **ARGS:** `u0 private`. There is no external state and no parameter indices, so no aliasing case is needed.

The adjoint matches all of this, including the reverse order: for each n the update loop is undone first, then the flux loop, both with i running backwards.

Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- R3: each reverse statement has the same text as its forward one (lines 20↔51, 25↔47, 28↔44, 33↔39, 35↔37), with the same recorded `b[n][i]`.
- R8: every right-hand side is `+u0[i]`, `+Js[M]`, `T(0)` or a compound expression, never a bare `ad<T>`.
- R9: no atomic, warp-intrinsic or `#if` tokens; `shared = []` in the registry and nothing is wrapped.
- Signature `<int N, int M, class T>(ad<T> (&u0)[M], ad<T>& J)` follows §4.
- I checked R8/R9 by reading the file, not with grep (see the blocked command above).

Tests (rebuilt the full Release tree, then ran `ctest -R adjoint_burgers_steps`):
- **V1:** max relative error 7.3e-11 (N4 M6) and 5.5e-11 (N3 M5), 10 points each.
- **V2:** max absolute error 4.4e-16 and 2.2e-16.
- **V3:** passes for both cases.
- 470/470 assertions passed.
- **Coverage:** the random domains are sign-definite (the state stays in [lo, hi] and |a| ≥ 0.1), so each takes one arm everywhere. The hand points cover the other arm and a mix of both. I traced the N3 M5 mixed point by hand and got min |a| = 0.1022, as the test's comment says, far more than 10h ≈ 6e-5. Points exactly on the kink (±0.5 blocks and the zero state) are used only in V2/V3, which is correct.

Findings:
1. `src/adjoint/burgers_steps_adj.hpp:11`, TBR line format (format finding; doesn't cause rejection). The line lists `burgers_lambda R7 constexpr constant`, which is a constant, not saved state, and ends with the sentence `no external state written, no snapshot`, which is not an item. Fix: `// TBR: u[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); Js[i] stored per iteration (R5)`.

Summary for reviewer_notes: APPROVE — SSA/mirror/R4 recorded upwind select agree with independent derivation; V1 7e-11, V2 4e-16, V3 ok on both arms + mixed shock/rarefaction points; minor TBR-line format finding (constant and prose item listed); verify.hpp integrity not hash-checked (permission blocked).