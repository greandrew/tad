# AAD Library — Design Specification (v0.1)

**Status: normative.** Claude Code and its subagents treat this file as the source of
truth for semantics. If code and this file disagree, the code is wrong. Change this file
by PR, and update `.claude/skills/aad-semantics` in the same PR.

---

## 1. Goals and non-goals

Goals
- Reverse-mode (adjoint) algorithmic differentiation for scalar numerical code via operator overloading.
- **Tapeless.** No runtime recording. Every adjoint is a hand-written function (by a human or by the
  `adjoint-writer` agent) consisting of a forward sweep followed by a reverse sweep.
- Zero abstraction overhead in the forward sweep: expression templates, everything inlinable.
- One source compiles for host (C++20; GCC 13+ / Clang 17+) and device (CUDA 13+, nvcc,
  `-std=c++20 --expt-relaxed-constexpr`).
- No dynamic allocation, virtual functions, exceptions, RTTI, `thread_local`, or global mutable state.
  `ad<T>` is trivially copyable and standard-layout so it can live in SoA/AoS device arrays.

Non-goals for v0.x
- Tapes, checkpoint schedulers, automatic TBR analysis in C++, higher-order derivatives, vector mode.

---

## 2. Types (namespace `aad`)

| Type | Purpose |
|---|---|
| `ad<T>` | Storage: `T v` (value), `T a` (adjoint). Used in forward and adjoint functions. |
| `dual<T>` | Forward-mode tangent type `T v, d`. **Verification only** (dot-product test). |
| `fwd`, `rev` | Empty mode tags. |
| `ref<T, Mode>` | Lightweight assignment proxy. `ref<T,fwd>` is what `ad<T>::operator=` delegates to; `ref<T,rev>` is returned by `adj(y)`. |
| `Expr<Derived>` | CRTP base for expression nodes. |
| nodes | `add, sub, mul, div, neg, sin, exp, …` each with `value()` and `propagate(bar)`. |
| `AAD_HD` | Expands to `__host__ __device__` under nvcc, empty otherwise. |

**Why the mode lives on the assignment, not on the storage.** Kernels and SoA arrays want one
storage type. Putting the mode on a proxy means forward and reverse sweeps are written with
*identical statement text*, differing only in `adj(...)` around the LHS and statement order.
That makes adjoint code mechanically derivable and mechanically reviewable (§5).

---

## 3. Assignment semantics — the core rule

For any expression `e` over leaves `x_i` (each `ad<T>&` or a plain `T` constant):

**Forward assignment** `y = e;`
```
y.v = e.value();          // right-to-left: value
// y.a is NOT touched     // forward sweep never modifies adjoints
```

**Reverse assignment** `adj(y) = e;`
```
T bar = y.a;              // read the incoming adjoint of y ...
y.a   = T(0);             // ... and consume it (adjoint of an overwrite)
e.propagate(bar);         // left-to-right: each leaf does  x_i.a += (∂e/∂x_i) * bar
// y.v is NOT touched     // reverse sweep never modifies values
```

Leaf rules: an `ad<T>` leaf's `propagate(bar)` is `a += bar`. A plain `T` leaf is a constant:
`propagate` is a no-op. Node partials are evaluated at the **current** leaf values, which is why
the forward sweep must leave every leaf holding the value it had when the statement ran (§5).

Consequences the agents rely on:
1. Output adjoints are **seeded by the caller** (`y.a = ȳ`) before calling `f_adj`.
2. Input adjoints are **accumulated** (`+=`); the caller zeros them first.
3. After `adj(y) = e;`, `y.a == 0`. Calling the reverse statement twice is *not* idempotent —
   the second call pushes zero. This is the intended adjoint of a single assignment.
4. The order `read bar → zero → propagate` makes `adj(x) = 2*x;` produce the correct `x̄ ← 2x̄`.
   It does **not** rescue `adj(x) = x*x;` (partial depends on the overwritten value). Hence rule R2.

---

## 4. Function contracts

**Forward function** — generic in the scalar type so it runs on `double`, `float`, `dual<T>`:
```cpp
// src/forward/f_example.hpp
// AAD-FORWARD-BEGIN f_example
template <class S>
AAD_HD S f_example(S x1, S x2) {
    S t = x1 * x2;
    return aad::sin(t) + x1;
}
// AAD-FORWARD-END f_example
```
Math is called as `aad::sin`, `aad::exp`, … (§7). The marker comments delimit what the registry hashes.

**Adjoint function** — named `<name>_adj`, `void`, `AAD_HD`, one `ad<T>&` per argument and per
result, inputs first then outputs:
```cpp
// src/adjoint/f_example_adj.hpp
template <class T>
AAD_HD void f_example_adj(ad<T>& x1, ad<T>& x2, ad<T>& y) {
    // ---- forward sweep (SSA) ----
    ad<T> t = x1 * x2;
    y = aad::sin(t) + x1;
    // ---- reverse sweep: same statements, reversed, LHS wrapped in adj() ----
    adj(y) = aad::sin(t) + x1;
    adj(t) = x1 * x2;
}
```
Contract on entry: inputs hold values, input adjoints hold whatever the caller wants accumulated
into (usually 0); outputs hold the seed adjoint `ȳ` (value ignored).
Contract on exit: outputs hold recomputed value and adjoint 0; input adjoints have `∂y/∂x_i · ȳ` added.

Composite functions call other adjoints: forward sweep calls `g(...)`; reverse sweep calls
`g_adj(...)` at the mirrored position. `g_adj` recomputes `g` internally (tapeless recompute).

---

## 5. Rules for adjoint bodies (checked by `adjoint-reviewer`)

- **R1 SSA.** In the adjoint body every local is assigned exactly once. Rewrite `x = 2*x` in the
  source as `x1 = 2*x0`. Function arguments are never assigned in the forward sweep.
- **R2 No aliasing.** The LHS variable never appears on the RHS of the same statement.
- **R3 Mirror.** The reverse sweep is exactly the forward sweep's statements in reverse order with
  `adj()` on the LHS. Nothing else appears in the reverse sweep except mirrored calls to `*_adj`.
- **R4 Branches.** Record the branch decision in a `bool` in the forward sweep; the reverse sweep
  takes the same branch. At a kink the derivative is that of the branch taken.
- **R5 Loops.** Fixed trip count only in v0.x. Loop-carried state is stored per iteration in a
  local array (`ad<T> s[N+1]`); the reverse loop runs `i = N-1 … 0`. Constant-index loops over
  independent elements need no storage.
- **R6 Snapshots.** If R1/R2 cannot be satisfied for external state (in-place array updates), the
  forward sweep copies the pre-update values into locals before the update, and the reverse sweep
  reads the copies. This is the only form of "recording" allowed.
- **R7 Constants.** Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint.

---

## 6. Expression templates

- `template<class D> struct Expr { AAD_HD const D& self() const; }` — CRTP, no data.
- Binary node `template<class L, class R, class Op> struct binary : Expr<...>` stores
  `L l; R r; T v;`. Storage policy: an `ad<T>` lvalue is stored as `ad<T>&`; a node rvalue is stored
  by value; a scalar is stored by value (`std::conditional_t` on `std::is_lvalue_reference`).
  A node must never hold a reference to a temporary — this is UB on host and a silent wrong answer on device.
- **Eager values.** `v` is computed in the constructor. `value()` returns it. This keeps
  `propagate` O(n) (partials need child values) and keeps the value in registers on device.
- `propagate(bar)` for `mul`: `l.propagate(r.value()*bar); r.propagate(l.value()*bar);`.
- Operators are `AAD_HD constexpr` free functions constrained (concept `IsExpr`) so `ad<T>`,
  nodes and `T` scalars mix freely; `ad<T> op ad<T>` must never fall back to an implicit conversion.
- No `ad<T>` implicit conversion to `T`. Use `.v` explicitly.

---

## 7. Math library (`include/aad/math.hpp`)

Each function has three overloads: `T` (forwards to `std::` on host, CUDA math on device, chosen
with `if constexpr` on `float`/`double`), `dual<T>`, and an expression node. The node's partial is
documented in a comment and in `.claude/skills/aad-semantics/references/partials.md`.

v0.1 set: `sin cos tan exp log log1p expm1 sqrt cbrt pow(x,y) pow(x,c) abs min max tanh sinh cosh
atan atan2 erf hypot`. `fabs`, `min`, `max` are piecewise (R4 applies): the partial is that of
the selected branch; at ties, choose the first argument.

---

## 8. CUDA

- `AAD_HD` on every function. Headers must compile with plain `g++` and with `nvcc -x cu`.
- No `std::function`, no `<iostream>` in headers, no `throw`. Asserts via `AAD_ASSERT` (host only).
- Device tests: one kernel that runs `f` and `f_adj` per thread on an SoA array, results copied back
  and compared with the host run. nvcc contracts FMA by default; device tests compile with
  `--fmad=false` for the bitwise check and with defaults for the tolerance check.
- Relaxed constexpr is required; do not rely on `std::` constexpr math.

---

## 9. Verification protocol (every adjoint, no exceptions)

| Test | What | Pass criterion |
|---|---|---|
| V1 finite difference | central difference on `f<double>`, `h = ε^{1/3}·max(1,|x|)` | relative error ≤ 1e-6 per component |
| V2 dot-product | random `ẋ`, `ȳ`; `ẏ` from `f<dual>`; `x̄` from `f_adj`; check `⟨ȳ,ẏ⟩ = ⟨x̄,ẋ⟩` | abs error ≤ 1e-12 · scale |
| V3 contract | after `f_adj`: `y.a == 0`; calling twice doubles `x̄`; `y.v` matches `f<double>` | exact / ≤ 1e-14 |
| V4 device | V2 and V3 repeated inside a kernel | agreement with host ≤ 1e-14 (or bitwise with `--fmad=false`) |

V1–V3 run on host in CI. V4 runs where a GPU is available. Test inputs: 8 random points from a
seeded generator plus any hand-chosen points near branches/kinks.

---

## 10. Repository layout

```
include/aad/        ad.hpp expr.hpp ops.hpp math.hpp dual.hpp cuda.hpp aad.hpp
src/forward/        one header per forward function, with AAD-FORWARD markers
src/adjoint/        <name>_adj.hpp
tests/              test_core.cpp test_math.cpp adjoint/test_<name>.cpp cuda/
tools/              check_stale.py, gen_test.py (later)
adjoints.toml       registry (see .claude/skills/adjoint-registry)
docs/               DESIGN.md is the spec; decisions.md is the log
```

---

## 11. Decision log

- 2026-09-22 Mode on assignment proxy, not storage (§2).
- 2026-09-22 Reverse assignment does not write `y.v`; values are forward values held by SSA (§3, R1).
- 2026-09-22 Eager node values (§6).
- 2026-09-22 Adjoint functions recompute their forward sweep; no caller-side tapes (§4).
