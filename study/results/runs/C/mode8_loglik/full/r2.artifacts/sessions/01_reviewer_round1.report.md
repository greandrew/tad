## Review: mode8_loglik_adj — APPROVE

I'm approving this adjoint. The only finding is one extra item on the TBR line, a format finding that doesn't block approval but should be fixed.

**Independent SSA/TBR agree:** yes. I derived the forward sweep (two `pow(·, T(2))` statements, then the scaled sum), the signature (`M` and `R` as `ad<T>&`, the four observations as plain `T` constants in their forward positions, `out` last), and TBR/ARGS (two live locals, nothing stored or snapshotted; `M` and `R` private) before opening the adjoint, and it matches all of it. The only math function is `pow(u, c)`: it has a row in `partials.md` with no kink or domain note, and 2u is finite for any real u.

**Rules:** R1 ok · R2 ok · R3 ok (the reverse sweep is the three statements in order 3, 2, 1 with identical expression text) · R4 n/a · R5 n/a · R6 n/a · R7 ok (`T(2)`, `T(-0.5)`, observations are plain `T`) · R8 ok · R9 ok (registry `shared = []`, no `aad::shared` used).
- The body is exactly the TBR block plus the two sweep markers.
- The signature and argument order follow DESIGN.md §4.
- My grep for R8/R9 tokens was blocked (it needed an approval this session can't give), so I checked those two rules by reading the 18-line file.

**Tests:** I built the project and ran `ctest -R adjoint_mode8_loglik -V`. Everything passed: 3/3 test cases, 210/210 assertions.

| Check | earth-like | sub-neptune |
|---|---|---|
| V1 max rel err | 2.88e-15 (11 points) | 3.85e-15 (10 points) |
| V2 max abs err (condition factor 1) | 2.84e-14 | 3.55e-15 |
| V3 | ok | ok |

- V4 was not run; I only have the host build.
- `check_stale.py` reports "registry OK" and does not list this function as stale.
- The test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm the file is unmodified: this isn't a git repo and I have no clean copy to compare against.
- The domain is fine: σ_M and σ_R are positive constants in each case.
- The hand-picked points cover residuals of both signs and the zero-residual point. That's enough, since there are no branches or kinks. No aliasing case is needed because no index is a parameter.

**Findings:**
1. `src/adjoint/mode8_loglik_adj.hpp:8`, **TBR format finding** (normative block format, aad-semantics). The third `;`-item, `no external state written, no snapshot`, is prose rather than a local or external-state item. The fix is to change the line to `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`.

**Summary for reviewer_notes:** Independent SSA/TBR match; R1–R9 clean; V1 ≤3.9e-15, V2 ≤2.8e-14, V3 ok (host); one format finding: remove the prose item "no external state written, no snapshot" from the TBR line.