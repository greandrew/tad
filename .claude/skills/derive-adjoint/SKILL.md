---
name: derive-adjoint
description: Write or re-derive the hand-written adjoint of a forward function in this repo, following the tapeless aad conventions, and register it. Use whenever a forward function is added or changed, when the user says "derive/write/update the adjoint", "make this differentiable", or names a function in src/forward/, and whenever tools/check_stale.py reports a stale adjoint. Invoked as /derive-adjoint <file>::<name>.
context: fork
agent: adjoint-writer
---

# Derive an adjoint

Target: `$ARGUMENTS` in the form `src/forward/<file>.hpp::<name>`. If no target was given, return
the list of functions in `adjoints.toml` with status `pending` and those `check_stale.py` reports
as STALE, and stop (you run in a forked context and cannot ask).

Load `aad-semantics` first; its **Canonical forms** section is normative for every step below.
Do not start writing code until step 3 is written down.

## 1. Read the forward function
Read the whole file, not just the marked region. Note every call to another registered function
(it becomes a `g_adj` call and a `depends_on` entry), every branch, every loop (and whether its
trip count is fixed, bounded or uncapped, R5), every in-place update, and every quantity that is not differentiated (R7). Classify every argument for device
accumulation (DESIGN §8): *private*, *shared-scattered* (goes in the registry `shared` list and
is wrapped `aad::shared(...)` at every use) or *uniform* (accumulated thread-privately).

## 2. Normalise to SSA
Rewrite the body as a numbered list of single-assignment statements `v_k = e_k(v_<k)` using the
canonical forms:
- rename overwritten locals (`x = 2*x` → `x1 = 2*x0`); each array element is its own local;
- branches: `const bool b_k = (….v …);` recorded once, arms mirrored as blocks (R4);
- loops (R5): fixed (`constexpr`/template trip count, storage `s[N+1]`); bounded (run-time exit
  under the forward's cap `NMAX`, storage `s[NMAX+1]`, executed count recorded once in `int n`
  from `.v`); host-only (forward marked `AAD_HOST`: no cap, `std::deque<ad<T>>` storage, `n`
  recorded). The reverse loop runs `n-1 … 0` with no exit test;
- passive computation (R7): a loop or library search with no `ad<T>` state (reads `.v` and R7 values
  only, assigns no `ad<T>`, calls no registered function — plain-value `aad::` math is fine) is copied into the forward sweep in the
  forward's own form — no storage, no mirror, no cap needed; its own `if`s and exits are part of it
  (an exit into differentiated code sets a plain `bool`, followed by an R4 branch on it); its results
  are recorded values. A passive real-valued result that varies continuously with a differentiated
  value carries the term the forward injects (a root: the implicit-function rule,
  `x0 + (a - a.v) * dxda` under the forward's gate), mirrored as a branch; if the forward injects
  nothing, mirror the forward and escalate it — never add a term;
- in-place external updates: snapshot statement `ad<T> g0 = +grid[j];` before the write (R6);
- any value copy is `+x`, never a bare `ad<T>` RHS (R8); literals are `T(2)` (R7);
- differentiated locals are `ad<T>`; non-differentiated locals keep their plain type (R7); a
  non-differentiated output (`scalar_t<S>&` in the forward) is a plain `T&` computed from `.v`, with no
  reverse statement;
- an in-out parameter (`S&` in the forward) is external state: snapshot it into the loop/SSA
  locals first (`c[0] = +cold;`), compute on locals, and write it back exactly once at the end
  (`cold = +c[N];`) — see the "In-out slot" canonical form; a branch inside a loop records one
  `bool b[N]` element per iteration.
If a statement cannot be put into this form, stop and report why rather than improvising.

## 3. TBR (to-be-recorded) analysis — write this in the comment block at the top of the adjoint
For each statement k, list which values its partials need and confirm each is still live and
unmodified at the reverse position. The block is exactly two comment lines, `// TBR:` and
`// ARGS:`, however long (no continuation lines). List locals and external state only; inputs
are never assigned (R1) and never appear in the TBR line; a function with no locals writes
`// TBR: none`. The reviewer reports any deviation as a format finding. Under R1/R2 this is automatic for locals; the point of the
step is external state and loops. Anything not live must be snapshotted (R6). Record the outcome in
the normative format:
```
// TBR: t (stmt 1) live; s[i] stored per iteration (R5); grid[j] snapshotted before update (R6)
// ARGS: x private; grid shared-scattered; k uniform
```
(`// TBR: none` for a single-statement function.) The ARGS line lists, in signature order, every
argument that receives an accumulation — inputs, in-out slots, array output slots — and never the
scalar return output (it is seeded, not accumulated). Test points near kinks use the harness step
`h_i = ε^{1/3}·max(|x_i|, max(|lo_i|,|hi_i|))`, not a floor of 1.

## 4. Write `src/adjoint/<name>_adj.hpp`
Template shape and argument order per DESIGN.md §4. Body = TBR block, `// ---- forward sweep ----`,
the SSA list from step 2, `// ---- reverse sweep ----`, the same list reversed with `adj(` … `)` on
the LHS, control flow mirrored per the canonical forms, `ad<T> u = g(a.v, b.v, c);` replaced by
`g_adj(a, b, c, u);`, and an in-out call group (`ad<T> m1 = +m0; g(m1.v, x.v);`) replaced by
`aad::call_io(g_adj<T>, aad::io(m1, m0), x);` per DESIGN §4, and a call with array arguments written
`aad::call_io_fwd(g<T>, ARGS);` in the forward sweep and `aad::call_io(g_adj<T>, ARGS);` in the reverse (DESIGN §4,
"Arrays through a composite call"). Nothing else. Look up each math function you rely on in
`aad-semantics/references/partials.md`; if a needed math function is missing from `math.hpp`,
stop and report — adding math functions is a separate change.

## 5. Write `tests/adjoint/test_<name>.cpp`
The V1/V2/V3 drivers and the DESIGN §9 tolerances live in `tests/adjoint/verify.hpp`; if it is
absent, stop and report (it is library infrastructure, not yours to write). The test declares
only: the function and its adjoint, arity, a per-argument input domain that respects the
function's constraints (`log`, `sqrt`, `pow` …), the 8 seeded random points (harness default),
hand-chosen points near every branch/kink (V1 points ≥ 10h from the kink; V2/V3 may sit on it),
and, if indices are parameters, an aliasing case (`j == k`). Never restate a tolerance.
A state function (in-out parameters) uses `aad::verify::io_spec<N>` (name, in-out mask, domain,
points) and `AAD_VERIFY_ADJOINT_IO(NAME, SPEC)`; choose the domain so that at the random points every
predicate stays ≥ 10h from its threshold (branches may differ between iterations — that is not a
kink); hand-chosen points that exercise the other arm of each branch go in the V1 list too, as
long as their predicates are ≥ 10h from flipping, and points exactly on a flip go in V2/V3 only.
In a project that does not run finite differences, use `AAD_VERIFY_ADJOINT_NO_V1` /
`AAD_VERIFY_ADJOINT_IO_NO_V1` (V2 and V3 only, no `long double` instantiation) — never a local copy of the
macro; the V1 point list is then unused.
The build globs `tests/adjoint/test_*.cpp`; the ctest name is `adjoint_<name>` automatically.

## 6. Build and verify
`cmake --build build -j && ctest --test-dir build -R adjoint_<name> --output-on-failure`.
Then `ctest --test-dir build -R adjoint_<name> -V` to read the harness summary lines
`V1 max rel err`, `V2 max abs err`, `V3 ok|fail` that your report must quote (hidden on pass otherwise).
If V2 fails but V1 passes, the bug is almost always a TBR/aliasing error — go back to step 3.
If V1 fails and V2 passes, the forward function is not what you think it is — re-read step 1.

## 7. Register
Add or update the `[[function]]` entry in `adjoints.toml` with `status = "review"`, `depends_on`,
`shared`, and `profile = "host"` when the forward is `AAD_HOST` (omit it otherwise); then run `python3 tools/check_stale.py --update <name>` to record the forward text this
adjoint mirrors. Do not set `verified` or `verified_at` — only the reviewer's APPROVE does that.
Then run `python3 tools/check_stale.py` and *report* (do not fix) any `STALE (transitive)`
dependents; they are re-derived leaves-first in separate runs. Do not commit.

## 8. Report
Return a short report: SSA list, TBR conclusions, argument classification, files written, test
output summary, any rule that needed a judgement call. The main agent hands the reviewer only
`<file>::<name>`, never this report — the reviewer derives independently.
