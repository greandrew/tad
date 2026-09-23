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
| nodes | `add, sub, mul, div, neg, pos, sin, exp, …` each with `value()` and `propagate(bar)`; leaf wrapper `shared` (§3). |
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

**Declarations.** `ad<T> t = e;` (e an expression node or a plain `T`) is `ad<T> t; t = e;`:
`t.v = e.value()`, `t.a = 0`. Every `ad<T>` starts with `.a == 0` (default member initialisers;
the type stays trivially copyable).

**Copies are not assignments.** `ad<T> t = x;` and `t = x;` with a bare `ad<T>` on the RHS are
struct copies (trivially copyable) and copy `.a` as well — they are *not* forward assignments and
never appear in adjoint bodies (rule R8). A value copy is written with the identity node
`+x` (`pos`, partial 1): `ad<T> t = +x;` sets `t.v = x.v`, `t.a = 0`, and its mirror
`adj(t) = +x;` pushes `t̄` into `x.a`.

**Shared leaves.** `aad::shared(x)` is a leaf node with value `x.v` whose `propagate(bar)` is
`atomicAdd(&x.a, bar)` under `__CUDA_ARCH__` and `x.a += bar` on host. It is the only way an
adjoint body may accumulate into a leaf that another device thread may also touch (§8, R9).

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

**Adjoint function** — named `<name>_adj`, `void`, `AAD_HD`. Signature mapping from the forward
function: each differentiated parameter becomes `ad<T>&` in the same position; each
non-differentiated parameter (R7: `int n`, a `T` constant) keeps its forward type and position;
the return value becomes one trailing `ad<T>&` output. Inputs first, then outputs:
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

Composite functions call other adjoints. Forward functions are instantiated on `T` and `dual<T>`
only, never on `ad<T>`, so the forward sweep calls `g` on values and the reverse sweep calls
`g_adj` on the `ad<T>` objects at the mirrored position:
```cpp
ad<T> u = g(a.v, b.v, c);     // forward sweep  (c is an R7 constant)
g_adj(a, b, c, u);            // reverse sweep, mirrored position
```
`g_adj` recomputes `g` internally (tapeless recompute) and obeys the contract above, so `u.a` is
consumed and `a.a`, `b.a` accumulated exactly as `adj(u) = …` would.

Multi-output forward functions and array / in-out parameters are **not yet specified**; define
them (here and in `aad-semantics`) when the first such function is registered.

---

## 5. Rules for adjoint bodies (checked by `adjoint-reviewer`)

- **R1 SSA.** In the adjoint body every local is assigned exactly once on every control path.
  Rewrite `x = 2*x` in the source as `x1 = 2*x0`. Each element of a local array is a distinct
  local. Input arguments are never assigned; each output argument is assigned exactly once;
  in-out external state (arrays updated in place) is assigned only under R6.
- **R2 No aliasing.** The LHS variable never appears on the RHS of the same statement.
- **R3 Mirror.** The reverse sweep is exactly the forward sweep's statements in reverse order with
  `adj()` on the LHS, with control flow mirrored per the canonical forms in
  `.claude/skills/aad-semantics` (branch: same recorded `bool`; loop: same bounds, reversed;
  call: `g(...)` → `g_adj(...)`). Nothing else appears in the reverse sweep.
- **R4 Branches.** Record the branch decision in a `bool` in the forward sweep; the reverse sweep
  takes the same branch. At a kink the derivative is that of the branch taken.
- **R5 Loops.** Fixed trip count only in v0.x. Loop-carried state is stored per iteration in a
  local array (`ad<T> s[N+1]`); the reverse loop runs `i = N-1 … 0`. Constant-index loops over
  independent elements need no storage.
- **R6 Snapshots.** If R1/R2 cannot be satisfied for external state (in-place array updates), the
  forward sweep copies the pre-update values into locals before the update, and the reverse sweep
  reads the copies. This is the only form of "recording" allowed.
- **R7 Constants.** Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint.
  Literals are written `T(2)`, never bare `2`; predicates and other non-differentiated reads use `.v`.
- **R8 No object copies.** An `ad<T>` is never copied from or assigned another `ad<T>` in an
  adjoint body (§3: a struct copy carries `.a`). Value copies — snapshots (R6), loop-state
  initialisation (R5) — are written `+x`.
- **R9 No device primitives.** Adjoint bodies contain no atomics, warp intrinsics, `__syncthreads`
  or `#ifdef` forks. A leaf that other device threads may also accumulate into is accessed only
  through `aad::shared(...)` (§8), in both sweeps, and the function's registry entry lists it under
  `shared`. Reductions of uniform parameters belong to the kernel wrapper, not the adjoint.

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
- `pos` (unary `+`) is the identity node: value `x.v`, `propagate(bar)` = `x.propagate(bar)`.
  `shared(x)` is a leaf node: value `x.v`, `propagate(bar)` = `atomicAdd(&x.a, bar)` on device,
  `x.a += bar` on host.
- Comparison operators (`<`, `<=`, `>`, `>=`, `==`, `!=`) exist for `dual<T>` (compare `.v`) so
  forward functions with branches instantiate on `dual<T>` for V2. They do **not** exist for
  `ad<T>` or nodes: adjoint bodies compare `.v` explicitly (R7).
- Operators are `AAD_HD constexpr` free functions constrained (concept `IsExpr`) so `ad<T>`,
  nodes and `T` scalars mix freely; `ad<T> op ad<T>` must never fall back to an implicit conversion.
- No `ad<T>` implicit conversion to `T`. Use `.v` explicitly.

**Phase-1 note (Session 1, until Session 2 lands the nodes above).** `include/aad/ops.hpp`
implements the operators as ordinary overloads returning a *linear-form node* `lin<T,N>`: the eager
value plus N `(leaf pointer, partial, shared flag)` entries collected left-to-right, one entry per
leaf occurrence (`x*x` holds two entries for `x`), scalars contributing none. It honours every
statement of §3 — `value()`, `propagate(bar)` accumulates `partial·bar` into each leaf
left-to-right, `shared` entries use `atomicAdd` under `__CUDA_ARCH__` — rejects rvalue `ad<T>`
operands (a leaf pointer must never dangle), and is assignable through the same `IsExpr`
constraint the CRTP nodes will satisfy. Session 2 replaces `ops.hpp` (and adds `expr.hpp`) with no
change to any adjoint, test or statement text. An `ad<T>` temporary cannot serve as the operator
result: it has no link back to its leaves, so `adj(y) = x1 * x2` would have nothing to propagate into.

---

## 7. Math library (`include/aad/math.hpp`)

Each function has three overloads: `T` (forwards to `std::` on host, CUDA math on device, chosen
with `if constexpr` on `float`/`double`), `dual<T>`, and an expression node. The node's partial is
documented in a comment and in `.claude/skills/aad-semantics/references/partials.md`.

v0.1 set: `sin cos tan exp log log1p expm1 sqrt cbrt pow(x,y) pow(x,c) abs min max tanh sinh cosh
atan atan2 erf hypot`. `abs`, `min`, `max` are piecewise (R4 applies): the partial is that of
the selected branch; at ties `min`/`max` choose the first argument, and `abs` takes
`sign(0) = +1`.

---

## 8. CUDA

- `AAD_HD` on every function. Headers must compile with plain `g++` and with `nvcc -x cu`.
- No `std::function`, no `<iostream>` in headers, no `throw`. Asserts via `AAD_ASSERT` (host only).
- Device tests: one kernel that runs `f` and `f_adj` per thread on an SoA array, results copied back
  and compared with the host run. nvcc contracts FMA by default; device tests compile with
  `--fmad=false` for the bitwise check and with defaults for the tolerance check.
- Relaxed constexpr is required; do not rely on `std::` constexpr math.
- Build: `CMAKE_CUDA_ARCHITECTURES` defaults to `native` and must be ≥ 60 (`atomicAdd(double*)`);
  `AAD_CUDA_FMAD=OFF` selects the `--fmad=false` configuration. Math is routed by `__CUDA_ARCH__`
  inside `math.hpp` only. `dual<T>` is `AAD_HD` so V2 can run inside a kernel.
- Layout: SoA means one `ad<T>` array per variable, one point per thread. No shared memory in v0.x.

**Adjoint accumulation on device.** `x.a += bar` is a data race when more than one thread can
propagate into `x`. Every adjoint argument is therefore classified (by the writer, in the TBR block
and the registry):
- *thread-private* — the thread owns the slot (its SoA element): plain `+=`.
- *shared-scattered* — other threads may touch the element (neighbour cells, in-place grids): every
  appearance in the adjoint body is `aad::shared(grid[j])`; on device this is an `atomicAdd`.
- *uniform parameter* — one value read by all threads (a constant being calibrated): the adjoint
  accumulates into a thread-private `ad<T>` copy; the kernel wrapper reduces (warp shuffle, then
  one `atomicAdd` per warp, or a block reduction). Warp collectives never appear inside an
  adjoint body (R9): under R4 divergence they are unsafe, and keeping `f_adj` free of them keeps it
  host/device identical and testable by V1–V3.
Whether the uniform-parameter reduction is warp-level or block-level, and whether `shared()` gets a
compile-time single-writer fallback, is decided in Session 3 with measurements.

---

## 9. Verification protocol (every adjoint, no exceptions)

| Test | What | Pass criterion |
|---|---|---|
| V1 finite difference | central difference on `f<double>`, `h = ε^{1/3}·max(1,|x|)` | relative error ≤ 1e-6 per component |
| V2 dot-product | random `ẋ`, `ȳ`; `ẏ` from `f<dual>`; `x̄` from `f_adj`; check `⟨ȳ,ẏ⟩ = ⟨x̄,ẋ⟩` | abs error ≤ 1e-12 · scale |
| V3 contract | seed `y.a = ȳ`, call: `y.a == 0`, `y.v` matches `f<double>`, input `.v` unchanged; **reseed** `ȳ`, call again: `x̄` doubled (§3 consequence 3: without the reseed the second call pushes zero) | `y.a` exact; value `≤ 1e-14·max(1,|y|)`; doubling `≤ 1e-14·max(1,|x̄|)` |
| V4 device | V2 and V3 repeated inside a kernel | thread-private leaves: bitwise with `--fmad=false`, ≤ 1e-14 with defaults; shared / reduced leaves: ≤ 1e-12·scale·√(contributors) against the host serial run (atomic order is not reproducible) |

V1–V3 run on host in CI. V4 runs where a GPU is available. Test inputs: 8 random points from a
seeded generator, drawn from a per-argument domain the test declares (so `log`, `sqrt`, `pow` get
valid inputs), plus hand-chosen points near branches/kinks. V1 kink points sit at distance ≥ 10h
from the kink on each side (a central difference straddling a kink fails by construction); V2/V3
may sit exactly on it. Error definitions: V1 `|fd − ad| ≤ 1e-6·max(1,|fd|)`; V2
`scale = max(1, |⟨ȳ,ẏ⟩|, |⟨x̄,ẋ⟩|)`; V3 doubling `|x̄₂ − 2x̄₁| ≤ 1e-14·max(1,|x̄₁|)`. The doubling is
a tolerance, not a bitwise check: the second call adds every leaf contribution onto the nonzero
running sum left by the first, so a leaf receiving ≥ 2 contributions (e.g. `x*x`) rounds
differently (observed at ≈ 5 % of random points); `y.a == 0` and input `.v` unchanged remain exact.
The drivers and tolerances live once in
`tests/adjoint/verify.hpp`; a test declares only function, arity, domain and hand-chosen points.

---

## 10. Repository layout

```
include/aad/        ad.hpp expr.hpp ops.hpp math.hpp dual.hpp cuda.hpp aad.hpp
src/forward/        one header per forward function, with AAD-FORWARD markers
src/adjoint/        <name>_adj.hpp
tests/              test_core.cpp test_math.cpp adjoint/verify.hpp adjoint/test_<name>.cpp cuda/
tools/              check_stale.py, gen_test.py (later)
adjoints.toml       registry (see .claude/skills/adjoint-registry)
DESIGN.md           this file (the spec); docs/decisions.md is the log
```

---

## 11. Decision log

- 2026-09-22 Mode on assignment proxy, not storage (§2).
- 2026-09-22 Reverse assignment does not write `y.v`; values are forward values held by SSA (§3, R1).
- 2026-09-22 Eager node values (§6).
- 2026-09-22 Adjoint functions recompute their forward sweep; no caller-side tapes (§4).
- 2026-09-22 Registry state machine `pending → review → verified | failed`; `stale` is derived (registry skill).
- 2026-09-22 Identity node `+x` and R8: `ad<T>` objects are never copied in adjoint bodies (§3).
- 2026-09-22 Device accumulation policy on the leaf access (`aad::shared`), never in the body (§8, R9).
- 2026-09-23 Phase-1 operators return `lin<T,N>` linear-form nodes (§6 note); replaced by expression templates in Session 2.
- 2026-09-23 V3 doubling check is `≤ 1e-14·max(1,|x̄|)`, not bitwise (§9).
