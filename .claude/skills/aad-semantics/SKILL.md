---
name: aad-semantics
description: Reference for the aad library's number type, assignment semantics, expression nodes and math partials. Load this whenever writing, reviewing or debugging anything that uses ad<T>, adj(), dual<T>, aad::sin etc., or any file under src/adjoint/, src/forward/ or include/aad/ — even if the user just says "the AD type" or "the adjoint of".
---

# aad semantics (reference)

Source of truth is `DESIGN.md`; this is the working summary. If they disagree, DESIGN.md wins and this file needs a fix.

## The two assignments

| Statement | Effect on `.v` | Effect on `.a` |
|---|---|---|
| `y = e;` | `y.v = e.value()` | none |
| `adj(y) = e;` | none | `bar = y.a; y.a = 0; each leaf x_i: x_i.a += (∂e/∂x_i)·bar` |

- Partials are evaluated at the leaves' **current** values. The forward sweep must leave every
  leaf holding the value it had when its statement ran → SSA (R1), no aliasing (R2).
- Plain `T` in an expression is a constant; it receives no adjoint.
- Outputs are seeded by the caller (`y.a = ȳ`); input adjoints accumulate (`+=`).

## Adjoint function shape

```cpp
template <class T>
AAD_HD void NAME_adj(ad<T>& in1, ..., ad<T>& out1, ...) {
    // forward sweep: the forward body, SSA-renamed, every local an ad<T>
    // reverse sweep: same statements, reversed, LHS wrapped in adj(); calls g(...) become g_adj(...)
}
```
Forward functions are templates on the scalar `S` and use `aad::` math so they run on
`double`, `float`, `dual<T>`, and inside kernels.

## Rules R1–R7 (short form; full text in DESIGN.md §5)
R1 single assignment · R2 LHS never on RHS · R3 reverse sweep is the exact mirror ·
R4 branches recorded in a bool · R5 loops fixed-count, per-iteration state in local arrays ·
R6 in-place external state snapshotted into locals · R7 non-differentiated quantities are plain `T`.

## Expression nodes
- CRTP `Expr<D>`; node stores children (`ad<T>&` for lvalues, by value for rvalue nodes and scalars) and an eager `T v`.
- `propagate(bar)` calls children with `partial * bar`.
- Never store a reference to a temporary. Never convert `ad<T>` to `T` implicitly.

## Where things live
`include/aad/{ad,expr,ops,math,dual,cuda}.hpp` · forward functions `src/forward/<name>.hpp` with
`AAD-FORWARD-BEGIN/END <name>` markers · adjoints `src/adjoint/<name>_adj.hpp` ·
tests `tests/adjoint/test_<name>.cpp` · registry `adjoints.toml`.

## Partials
See `references/partials.md` for every math function's derivative and its branch/tie convention.
Read it before writing the reverse sweep of any function that uses `pow`, `abs`, `min`, `max`, `atan2`, `hypot`.
