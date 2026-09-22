---
name: derive-adjoint
description: Write or re-derive the hand-written adjoint of a forward function in this repo, following the tapeless aad conventions, and register it. Use whenever a forward function is added or changed, when the user says "derive/write/update the adjoint", "make this differentiable", or names a function in src/forward/, and whenever tools/check_stale.py reports a stale adjoint. Invoked as /derive-adjoint <file>::<name>.
context: fork
agent: adjoint-writer
---

# Derive an adjoint

Target: `$ARGUMENTS` in the form `src/forward/<file>.hpp::<name>`. If no target was given, list the
functions in `adjoints.toml` with status `pending` or `stale` and ask which one.

Load `aad-semantics` first. Do not start writing code until step 3 is written down.

## 1. Read the forward function
Read the whole file, not just the marked region. Note every call to another registered function
(it becomes a `g_adj` call and a `depends_on` entry), every branch, every loop, every in-place
update, and every quantity that is not differentiated (R7).

## 2. Normalise to SSA
Rewrite the body as a numbered list of single-assignment statements `v_k = e_k(v_<k)`:
- rename overwritten locals (`x = 2*x` → `x1 = 2*x0`);
- lift conditionals into recorded `bool`s (R4);
- express loops with fixed bound and per-iteration storage (R5);
- for in-place external updates, insert an explicit snapshot statement (R6).
If a statement cannot be put into this form, stop and report why rather than improvising.

## 3. TBR (to-be-recorded) analysis — write this in a comment block at the top of the adjoint
For each statement k, list which values its partials need and confirm each is still live and
unmodified at the reverse position. Under R1/R2 this is automatic for locals; the point of the
step is external state and loops. Anything not live must be snapshotted (R6). Record the outcome as:
```
// TBR: t (stmt 1) live; s[i] stored per iteration (R5); grid[j] snapshotted before update (R6)
```

## 4. Write `src/adjoint/<name>_adj.hpp`
Template shape and argument order per DESIGN.md §4. The forward sweep is the SSA list from step 2
with `ad<T>` locals. The reverse sweep is the same list reversed with `adj(` … `)` on the LHS and
`g(...)` calls replaced by `g_adj(...)`. Nothing else. Look up each partial you rely on in
`aad-semantics/references/partials.md`; if a needed math function is missing from `math.hpp`,
stop and report — adding math functions is a separate change.

## 5. Write `tests/adjoint/test_<name>.cpp`
Use `tests/adjoint/_template.cpp` (create it from `tests/adjoint/test_f_example.cpp` if absent).
It must run V1, V2, V3 from DESIGN.md §9 at 8 seeded random points plus any hand-chosen points near
branches/kinks. Register it in `tests/CMakeLists.txt` as `adjoint_<name>`.

## 6. Build and verify
`cmake --build build -j && ctest --test-dir build -R adjoint_<name> --output-on-failure`.
If V2 fails but V1 passes, the bug is almost always a TBR/aliasing error — go back to step 3.
If V1 fails and V2 passes, the forward function is not what you think it is — re-read step 1.

## 7. Register
Add or update the `[[function]]` entry in `adjoints.toml` (`status = "verified"`, `depends_on`,
`verified_at`), then run `python3 tools/check_stale.py --update <name>` to store the forward hash.

## 8. Report
Return a short report: SSA list, TBR conclusions, files written, test output summary, any rule
that needed a judgement call. The main agent will hand this to `adjoint-reviewer`.
