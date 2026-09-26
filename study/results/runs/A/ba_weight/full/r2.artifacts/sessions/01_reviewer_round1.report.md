## Review: ba_weight_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote these down before opening the adjoint: one statement `out = T(1) - w*w`. Its partial is −2w, which needs only `w.v`, and `w` is an input, so nothing needs storing and the TBR line is `none`. `w` is private, the registry's `shared` list is empty, and there are no uniform arguments. The function uses only `*` and `-`, both of which have rows in `partials.md`, so there are no kinks or domain limits to test.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Shape:** the body is the two-line TBR block, then the forward sweep marker and line 10, then the reverse sweep marker and line 12. Nothing else is in it.
- **R1/R2:** `out` is assigned once, the input `w` is never assigned, and the left-hand side never appears on the right.
- **R3:** line 12 is `adj(out) = T(1) - w * w;`, the same expression text as line 10.
- **R7:** the forward's `S(1)` becomes `T(1)`.
- **R8/R9:** searching for `= name;` and `= name[` copies, and for `atomic`, `__shfl`, `__sync`, `#if` and `std::`, found nothing. No argument is wrapped in `aad::shared`, which is correct because the `shared` list is empty.
- **Signature:** `(ad<T>& w, ad<T>& out)`. The input stays in place and the return value becomes one trailing output, as DESIGN §4 requires.
- **Format:** there are exactly two comment lines, `// TBR: none` and `// ARGS: w private`. The ARGS line names the input only and leaves out the return output, as required.

**Test:** `tests/adjoint/test_ba_weight.cpp` includes `verify.hpp` and sets no tolerance of its own. Its domain is [−2, 2], which is fine because the function has no constraints. It adds hand-picked points at w = 0, ±1 and 1.9. No kink or aliasing case is needed because the function has no kinks and no index parameters. `verify.hpp` still has the DESIGN §9 tolerances (1e-6, 1e-12, 1e-14, 1e-14), 8 random points, and the V1 step based on the domain size.

**Tests (as run by me):** `ctest -R adjoint_ba_weight -V` passed: 3 of 3 test cases, 84 of 84 assertions.
- V1 max rel err 4.87e-12 over 12 points
- V2 max abs err 5.55e-17
- V3 ok

`check_stale.py` reports "registry OK"; the only other lines are PENDING entries for functions whose adjoints aren't derived yet.

**Two commands were blocked:** both used chained shell commands, which need approval that nobody can give in this session.
1. A file-date comparison meant to show `verify.hpp` hadn't been modified. There's no reference hash for it in the repo, so instead I read the file and compared its content against DESIGN §9.
2. A combined configure/build/test/stale-check command. I reran each step as a separate command and all of them succeeded.

Neither affects the verdict.

**Findings:** none.

**Summary for reviewer_notes:** Single statement 1−w·w mirrored exactly, TBR none / ARGS w private correct, R1–R9 clean; V1 4.9e-12, V2 5.6e-17, V3 ok.