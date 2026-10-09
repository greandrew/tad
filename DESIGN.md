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
  `-std=c++20 --expt-relaxed-constexpr`). A function whose loops have no compile-time bound may
  instead be declared **host-only** (R5): it is plain C++ on the CPU and never runs on device.
- No dynamic allocation, virtual functions, exceptions, RTTI, `thread_local`, or global mutable state
  in the library and in host-and-device functions; a host-only adjoint may keep its per-iteration
  storage in a `std::deque` (R5). `ad<T>` is trivially copyable and standard-layout so it can live
  in SoA/AoS device arrays.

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
| nodes | `binary<L,R,Op>`, `unary<X,Op>` (Op tables `op_add, op_mul, op_sin, op_exp, …`), identity `pos<X>`, leaf wrapper `shared_leaf<T>` (§3); each has `value()` and `propagate(bar)`. |
| `AAD_HD` | Expands to `__host__ __device__` under nvcc, empty otherwise. |
| `AAD_HOST` | Expands to `__host__` under nvcc, empty otherwise: marks a host-only function (R5) and its adjoint. |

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
if (bar != T(0))          // a zero seed pushes nothing: the partials are not evaluated
    e.propagate(bar);     // left-to-right: each leaf does  x_i.a += (∂e/∂x_i) * bar
// y.v is NOT touched     // reverse sweep never modifies values
```
**Zero seeds.** A statement whose output adjoint is zero contributes nothing, so its partials are
never evaluated. This matters where the forward computes work it then discards — an adaptive
step rejected because its state is non-finite, a branch value overwritten: the mirror of that
work carries zero seeds, and `0 · NaN = NaN` would otherwise poison every leaf it touches. For
finite partials the skip changes no result (it adds `±0`).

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
A host-only function (R5) is marked `AAD_HOST` instead of `AAD_HD`, and so is its adjoint.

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

**In-out parameters and multiple outputs (state functions).** A forward function may update
state in place: `void f(S& s1, …, S x1, …)` — each `S&` parameter is *in-out* (read, then written),
`S` parameters are pure inputs, and there is no return value (a return value may coexist and is
mapped as above). The adjoint keeps every parameter in place as `ad<T>&`. Contract for an in-out
slot: on entry `.v` holds the pre-state and `.a` the seed for the post-state; on exit `.v` holds
the post-state and `.a` holds the adjoint with respect to the pre-state — the seed is consumed by
the update's reverse statement and the pre-state adjoint is written into the now-empty slot
(it is *replaced*, not accumulated onto a caller-supplied value). Pure inputs and outputs follow
the contract above. In the adjoint body the in-out slot is external state under R6: the forward
sweep snapshots it (`ad<T> s0 = +s;`), all computation reads the snapshot and the SSA locals, and
the update is the single statement `s = +sN;` (or an expression over locals); the reverse sweep
mirrors it, so `adj(s0) = +s;` is what writes the pre-state adjoint. The caller (test driver or
kernel wrapper) owns the pre-state: to call the adjoint again it must restore `.v`.

**In-out arguments through a composite call.** A composite passes a value it owns to a callee's in-out
parameter by giving the callee a *new* SSA local for the post-state: the forward sweep declares the post-state
local as a value copy of the pre-state local and lets the forward function update it in place, on values;
the pre-state local is never written again (R1). The reverse sweep calls the callee's adjoint through
`aad::call_io`, which hands the callee, for each in-out argument, a library-owned scratch slot holding the
pre-state value and the post-state seed, and afterwards adds the scratch slot's pre-state adjoint to the
pre-state local:
```cpp
// forward sweep — the three statements are one definition of m1, g1 (R1)
ad<T> m1 = +m0;
ad<T> g1 = +g0;
g(m1.v, g1.v, rate.v, h.v, dt);
// reverse sweep, at the mirrored position — the single mirror of the three
aad::call_io(g_adj<T>, aad::io(m1, m0), aad::io(g1, g0), rate, h, dt);
```
`aad::io(post, pre)` takes two distinct `ad<T>` lvalues (`aad::io(post, T(c))`, an rvalue constant, for a
pre-state the source starts from a constant: the scratch slot takes it, and nothing is accumulated, R7). Rules a
reviewer checks textually:
- The group is contiguous: one copy per in-out parameter, in the callee's parameter order, immediately before
  the call; nothing reads a post-state local between its copy and the call.
- `aad::io(post, pre)` appears exactly at the callee's in-out (`S&`) positions. Each post-state local appears in
  exactly one `aad::io` and in no other argument of that call; a pure input the source passes from the same
  variable reads the pre-state (`g(m1.v, m0.v)` ↔ `aad::call_io(g_adj<T>, aad::io(m1, m0), m0)`).
- `pre` is defined before the group (an SSA local, an input, or the enclosing in-out slot's snapshot), never a
  post-state of the same call, and is thread-private: a shared element is snapshotted first
  (`ad<T> g0 = +aad::shared(grid[j]);`, R9). An expression pre-state becomes its own SSA local.
- A callee return value is the trailing output, as in the plain composite call
  (`ad<T> m1 = +m0; ad<T> u = g(m1.v, x.v);` ↔ `aad::call_io(g_adj<T>, aad::io(m1, m0), x, u);`).
- Each `aad::io`'s second argument is textually its copy's operand: `post = +pre;` ↔ `aad::io(post, pre)`; for a
  constant pre-state the copy is `ad<T> post = T(c);` (R7) ↔ `aad::io(post, T(c))`. The second argument is never a
  `.v` (`aad::io(post, pre.v)` would drop the pre-state adjoint; the constant overload takes an rvalue only, so it
  does not compile).
- Removing `aad::io(` … `, pre)` and the `.v` suffixes turns the reverse argument list into the forward one.
- The copy-then-call form above is for scalar in-out slots. A call with any array argument (in-out, pure input or
  output) uses `aad::call_io_fwd` in the forward sweep (below); a scalar-only call may use either form.

`call_io` (i) sets each scratch slot's `.v` from `pre.v`
and its `.a` from `post.a`, and zeroes `post.a` (the seed is consumed, as `adj(post) = …` would); (ii) calls the
adjoint with the scratch slots in place of the in-out arguments and every other argument unchanged (pure inputs
accumulate as usual); (iii) adds each scratch slot's `.a` (the pre-state adjoint) to `pre.a`. The restore of the
pre-state happens in library-owned storage, as `shared` hides its atomic: the body itself never writes a `.v` in
the reverse sweep (§3), its text stays a mirror under the canonical forms (R3), and the callee's adjoint and its
in-out contract are unchanged. The enclosing body's own in-out parameter composes with this through the R6 form
(`ad<T> s0 = +s;` … `s = +sN;`). A chain of calls is a chain of post-state locals; in a loop they are array
elements (R5): `s[i + 1] = +s[i]; g(s[i + 1].v, …);` ↔ `aad::call_io(g_adj<T>, aad::io(s[i + 1], s[i]), …);`.

**Arrays through a composite call (`aad::call_io_fwd`).** An `ad<T>` array interleaves values and adjoints, so a
forward function instantiated on `T` cannot take it in place. The forward sweep therefore calls the forward function
through `aad::call_io_fwd`, whose argument list is *textually identical* to the reverse sweep's `aad::call_io`:
```cpp
// forward sweep — one statement defines the posts b1, y1 (R1)
ad<T> y1[NMAX];
ad<T> b1[NMAX];
aad::call_io_fwd(transfer_n<NMAX, T>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
// reverse sweep, at the mirrored position
aad::call_io(transfer_n_adj<NMAX, T>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
```
Argument forms, the same in both calls:
- `aad::io(post, pre)` — a scalar (as above) or a fixed-size array in-out argument, `post` a local `ad<T>[N]` and
  `pre` a local (or a fixed input parameter, below) `ad<T>[N]` (the callee takes `S (&)[N]` / `ad<T> (&)[N]`);
- `aad::io(post, pre, n)` — a bounded array in-out argument: the first `n` elements of two local `ad<T>[NMAX]`
  (the callee takes `std::span<S>` / `std::span<ad<T>>` of length `n`, below);
- `aad::first(x, n)` — a plain bounded array: the first `n` elements of a local `ad<T>[NMAX]`, a pure input or an
  output of the callee (`std::span<const S>` or `std::span<S>` / `std::span<ad<T>>`);
- a local or parameter `ad<T>[N]` — a plain fixed-size array (pure input or output); an `ad<T>` scalar — a pure
  input (the forward call receives its `.v`); R7 constants unchanged.

A pre-state array is a local array, or a fixed-size array *input* parameter of the enclosing function; an enclosing
in-out or output array parameter appears in a call only through its R6 snapshot (`x0[i] = +x[i];`), and a span
parameter likewise (below). A plain array argument is thread-private (never a shared or uniform array, R9), because
`call_io_fwd` stores its values back after the call.

`call_io_fwd` copies each post-state's pre-state values (or each plain array's values) into library-owned value
storage (for a scalar post-state, its own `.v`), calls the forward function on it, and writes the post-state values
and plain-array values back into `.v`;
it never reads or writes an `.a`, and returns what the forward function returns (`ad<T> u = aad::call_io_fwd(g<T>,
…);` ↔ `aad::call_io(g_adj<T>, …, u);`). A pure-input array's write-back stores the values it was given (a no-op).
`call_io` restores array pre-states element-wise as for scalars: scratch arrays hold `.v = pre.v`, `.a = post.a`,
the seeds are consumed, and the scratch adjoints are added to `pre.a` after the call. The group rules above apply
element-wise: post arrays are new locals defined only by the `call_io_fwd` statement (declared, unassigned, just
before it), each post appears in exactly one `aad::io` and no other argument (debug builds assert that no post element
overlaps any pre, plain or other post element; overlaps between plain arrays, and between a plain array and a pre,
are checked textually by the reviewer only — an array the call writes is never also passed to it under another
name), a pre is defined before the call and never a post of the same call,
and the same `n` is used for every bounded argument the callee requires to match. A span *parameter* of the enclosing
function is not itself an `io`/`first` argument: the body first copies it into a local array (`x0[i] = +x[i];`, the
R6 snapshot form, mirrored by `adj(x0[i]) = +x[i];`). Two galaxies (or any two objects) in one call are simply two
`aad::io` arguments; the aliasing rules keep their slots apart. Not yet specified, and rejected by the reviewer: an
array in-out argument whose pre-state is a constant (there is no array form of `aad::io(post, T(c))`), and arrays of
a host-only function's uncapped length (`std::deque` storage) through a composite call.

**Non-differentiated outputs (R7).** A value the program computes and returns but that is not
differentiated — an adaptive integrator's suggested next step or error estimate, a status — is a
`scalar_t<S>&` parameter (`T` for `S = T` and for `S = dual<T>`, `include/aad/dual.hpp`) assigned only
from `aad::value(...)`, so on `dual<T>` it carries no tangent; an `int&`/`bool&` status is the same
case. In the adjoint it keeps its type as a plain `T&` (or `int&`), is computed in the forward sweep from
`.v`, and has no reverse statement; the verification drivers do not check it. Anything that feeds a
differentiated quantity through it is not differentiated through it.

**Fixed-size array parameters** `S (&a)[N]` are N slots
with the contract above applied element-wise (in-out if any element is read before it is written,
pure output otherwise); the adjoint takes `ad<T> (&a)[N]` in the same position and assigns each
element exactly once (R1). Verification of state functions: §9, `*_io` drivers; an array
parameter is flattened into the driver's argument list by the test.

**Bounded array parameters** (run-time length under a stated cap). A forward parameter `std::span<S>` (in-out or
output) or `std::span<const S>` (pure input) whose length `n` is set at run time, under a compile-time cap `NMAX` the
function states (template parameter or `constexpr`). The adjoint takes
`std::span<ad<T>>` in the same position for both; the contract is that of fixed-size arrays, element-wise over the
`n` elements. Every bounded function that uses the length, forward and adjoint alike, begins
`const int n = aad::bounded_size<NMAX>(x);`, with `x` the parameter the forward takes its length from: it asserts `x.size() <= NMAX` and returns the length, read once, a control integer
outside R1. Per-element locals are `ad<T> x[NMAX]` (the storage of R5's bounded form), elements at or past `n`
never assigned or read. A passive table stays an
R7 `std::span<const T>` (`std::span<const double>`), not a bounded array parameter. The functions stay `AAD_HD`:
nothing allocates. A function whose length has no cap is host-only (`AAD_HOST`) with `std::deque` storage (R5).
Verification flattens an instance at chosen lengths (1, an interior length, the cap).

---

## 5. Rules for adjoint bodies (checked by `adjoint-reviewer`)

- **R1 SSA.** In the adjoint body every local is assigned exactly once on every control path.
  Rewrite `x = 2*x` in the source as `x1 = 2*x0`. Each element of a local array is a distinct
  local. An in-out call group (§4: `post = +pre;` then the forward call on `post.v`) is one
  definition of `post`; an `aad::call_io_fwd` statement is one definition of each of its post-states and
  plain output arrays (§4). Input arguments are never assigned; each output argument is assigned
  exactly once; in-out external state (arrays updated in place) is assigned only under R6. The plain
  locals of a passive computation (R7) are outside R1 and R2.
- **R2 No aliasing.** The LHS variable never appears on the RHS of the same statement.
- **R3 Mirror.** The reverse sweep is exactly the forward sweep's statements in reverse order with
  `adj()` on the LHS, with control flow mirrored per the canonical forms in
  `.claude/skills/aad-semantics` (branch: same recorded `bool`; loop: same bounds, reversed;
  call: `g(...)` → `g_adj(...)`; in-out call group: the copies and `g(…)` → one
  `aad::call_io(g_adj<T>, …)` with `post.v` → `aad::io(post, pre)` and `x.v` → `x`, no `adj()` statement
  mirroring the copies; `aad::call_io_fwd(g<T>, ARGS)` → `aad::call_io(g_adj<T>, ARGS)` with ARGS textually
  identical (a return value becomes the trailing output), §4).
  Nothing else appears in the reverse sweep.
- **R4 Branches.** Record the branch decision in a `bool` in the forward sweep; the reverse sweep
  takes the same branch. At a kink the derivative is that of the branch taken.
- **R5 Loops.** The reverse loop runs the iterations the forward loop executed, backwards
  (`i = n-1 … 0`). Loop-carried state is stored per iteration; constant-index loops over
  independent elements need no storage. Three forms (canonical forms in `aad-semantics`):
  - *fixed* — the trip count `N` is `constexpr` or a template parameter; storage `ad<T> s[N+1]`.
  - *bounded* — the trip count is decided at run time (`break`, `while`, iterate to a tolerance, an
    adaptive number of steps) under a compile-time cap `NMAX` that the forward function states
    (template parameter or `constexpr`). The forward sweep records the executed count in a plain
    `int n`, decided on `.v` and never re-evaluated — the loop's counterpart of R4's recorded
    `bool`; storage `ad<T> s[NMAX+1]`, elements past `n` never assigned or read. Host and device.
    A bounded array parameter (§4) is the same idea for a run-time *length*: storage `ad<T> x[NMAX]`, `n` from the
    span's size.
  - *host-only* — a function declared `AAD_HOST` instead of `AAD_HD` (registry `profile = "host"`)
    may loop with no cap. Its adjoint keeps per-iteration state in `std::deque<ad<T>>` (element
    references stay valid while it grows), appends one value-initialised element per iteration
    (`s.emplace_back();`) before assigning it (`s[i + 1] = …;`), and records `n` as in the bounded
    form. It never runs on device.
  Loop indices and the recorded count are control integers, outside R1. Where the recorded count
  changes with the inputs, the derivative is that of the iterations executed, as at a branch (R4).
  R5 governs loops that carry `ad<T>` state. A loop that carries none is a passive computation (R7): it has no
  storage, no recorded count and no reverse loop.
- **R6 Snapshots.** If R1/R2 cannot be satisfied for external state (in-place array updates), the
  forward sweep copies the pre-update values into locals before the update, and the reverse sweep
  reads the copies (on a RHS or as a call argument). This is the only form of recording differentiated
  (`ad<T>`) values allowed; R4's `bool`s, R5's `n` and R7's passive results are plain values.
- **R7 Constants.** Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint;
  that includes non-differentiated outputs (§4: `scalar_t<S>&` in the forward, `T&` in the adjoint).
  Literals are written `T(2)`, never bare `2`; predicates and other non-differentiated reads use `.v`.
  - *Passive computation.* A loop or library algorithm — a search, a scan, a bisection, a fixed-point solve,
    `std::upper_bound` over a passive table — that reads only `.v` values of inputs and SSA locals, R7 parameters and
    R7 constants, assigns no `ad<T>` and calls no registered function (one with a registry entry and a `g_adj`;
    `aad::` math and standard-library functions on plain values are allowed) is R7 computation, not an R5 loop. Reads
    of external state that the sweep writes go through its R6 snapshot (`g0.v`); it writes no `.v` or `.a` member.
    The forward sweep copies it in the forward's own form (`while`, `for … break`, the same library call), so it runs
    once; it has no storage, no mirror and no reverse loop, and the reverse sweep reads its results and never re-runs
    it. Its own control flow — plain `if`s, `?:`, loop conditions, `break` — is part of it, not an R4 branch or an R5
    loop. An exit from inside it into differentiated code (a `return e;` of a differentiated expression, as in a
    solver that gives up) sets a plain `bool` where the forward exits and stops the computation as the forward does;
    the differentiated statement follows the computation as an R4 branch on that `bool`, mirrored as a branch. Its
    plain locals may be reassigned (outside R1/R2), and it may use plain helper lambdas that capture only plain values,
    by value, or nothing; every result that a differentiated statement reads is final before the first such statement
    and is not modified afterwards. Inside an R5 loop body its results are per-iteration plain values, stored per
    iteration as plain arrays (`int idx[NMAX]`) and read by the reverse loop. It needs no cap, because the adjoint
    loops exactly as often as the forward, so by itself it does not make a function host-only (a library call with no
    device form does); a passive loop the forward writes under a cap `NMAX` is the same construct. The TBR item lists
    only its results (values read after it), not its internal locals:
    `<result>[, <result>…] (stmt k[-m]) passive R7 <search|scan|solve> on .v, no mirror`, e.g.
    `x0, dxda (stmts 1-5) passive R7 solve on .v, no mirror; b1 (stmt 6) recorded once from .v (R4)`.
  - *Its derivative.* This covers results that are discrete or piecewise constant in the differentiated values (an
    index, a count, a `bool`, a table entry `grid[idx]`), and only computations the forward itself performs on values
    (`aad::value(...)`, plain `double`/`scalar_t<S>` locals, comparisons). Such a result contributes nothing where it is
    constant; where it changes with the inputs, the derivative is that of the result taken, as at a branch (R4), and V1
    treats the change as a kink. A passive **real-valued** result that varies continuously with a differentiated value
    (an input or SSA local) and feeds a differentiated statement would silently drop its derivative if used as is. It
    carries the derivative the forward injects: for a root, the *implicit-function rule* below; otherwise the forward's
    closed form (`x0 + (a − a.v)·d`, a passive closed-form value with its derivative injected). If the forward injects
    nothing there, the adjoint mirrors the forward and the writer escalates the forward; it never adds a term.
  - *The implicit-function rule.* For a root `x0` of `G(x, a) = 0` solved passively on `a.v`, the forward writes
    `S y{x0}; if (gate) { y = y + (a - S{aad::value(a)}) * S{dxda}; }`, with `dxda = −G_a/G_x` at `x0` a plain value,
    one such term per differentiated argument of `G`, and `gate` a recorded `bool` (R4), the forward's own condition,
    that holds only where the root is accepted (converged, an admissible `G_x`) and every injected multiplier is
    finite. Then `(a − a.v)·dxda` is exactly ±0, the primal is exactly `x0` on both arms, and the gate changes only the
    derivative: that of the root, not of the iterations executed. The adjoint mirrors it as a branch
    (`y = x0 + (a - a.v) * dxda;` ↔ `adj(y) = x0 + (a - a.v) * dxda;`, else `y = x0;` ↔ `adj(y) = x0;`, which consumes
    the seed and pushes nothing).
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

- Child storage is a constraint on the node templates (`expr.hpp`, concept `child`): a child is
  exactly `ad<T>&` (non-const lvalue), a node type by value, or an arithmetic scalar by value.
  `binary<ad<T>&&, …>`, `binary<const ad<T>&, …>` and `binary<node&, …>` are substitution
  failures, so a node holding a reference to a temporary cannot be named, let alone formed
  (`tests/test_core.cpp`, "compile-time contract"). Operators and math functions take nodes as
  `const E&` and copy them into the parent; an `ad<T>` binds only to `ad<T>&`; rvalue `ad<T>`
  overloads are deleted.
- A scalar child has no adjoint, so `propagate` never evaluates its partial (`if constexpr`):
  `pow(x, c)` never computes `log u`, `pow(c, x)` never computes `c·u^(c−1)`.
- Files: `expr.hpp` (base, `child`, nodes, arithmetic op tables), `ops.hpp` (operators, `leaf`,
  `shared`), `math.hpp` (§7). The phase-1 `lin<T,N>` linear-form node (Session 1) was replaced by
  these nodes in Session 2 with no change to any adjoint, adjoint test or statement text.

---

## 7. Math library (`include/aad/math.hpp`)

Each function has three forms: `T` (`float`/`double`; forwards to `std::` on host, CUDA
math on device chosen with `if constexpr` on `float`/`double`; `long double` on host only, as the
reference type of V1, §9), `dual<T>`, and the expression
form (overloads on an `ad<T>&` leaf and on any node, returning `unary`/`binary` nodes; rvalue
`ad<T>` deleted). The partial lives in exactly one place — the function's op table in `math.hpp`,
which the `dual<T>` form reuses — documented in a comment there and, normatively, in
`.claude/skills/aad-semantics/references/partials.md`. `tests/test_partials.cpp` checks every partial against an
independent `long double` closed form of the exact derivative over the representable range, tails included (it
states each tolerance and each excluded domain); a partial is formed from the node's cached value only where that
does not cancel.
`abs`, `min`, `max` are plain selects in
every form (no `fabs`/`fmin`), so host and device agree bitwise and the conventions below are literal.

v0.1 set: `sin cos tan exp log log1p log10 expm1 sqrt cbrt pow(x,y) pow(x,c) abs min max tanh sinh cosh
atan atan2 erf hypot`. `abs`, `min`, `max` are piecewise: the partial is that of
the selected branch; at ties `min`/`max` choose the first argument, and `abs` takes
`sign(0) = +1`. The select lives inside the node and is re-evaluated in the reverse sweep on leaf
values that R1 guarantees unchanged, so it always takes the forward arm: an adjoint body needs no
recorded `bool` (R4) for a library `abs`/`min`/`max` call, only for a source-level `if`.

---

## 8. CUDA

- `AAD_HD` on every function except host-only ones (R5), which carry `AAD_HOST` and are never
  called from device code. Headers must compile with plain `g++` and with `nvcc -x cu`.
- No `std::function`, no `<iostream>` in headers, no `throw`. Asserts via `AAD_ASSERT` (host only).
- Device tests: one kernel that runs `f` and `f_adj` per thread on an SoA array, results copied back
  and compared with the host run. nvcc contracts FMA by default; device tests compile with
  `--fmad=false` for the bitwise check and with defaults for the tolerance check.
- Relaxed constexpr is required; do not rely on `std::` constexpr math.
- Constants read by forward or adjoint code are literals (`T(2)`), `constexpr` scalars, or
  `AAD_HD constexpr` functions — never namespace-scope arrays: device code cannot read a host
  `constexpr` array through a loop index (the one host-code change nvcc 13 forced in Session 3,
  `ring_fractions`' ring radii).
- Build: `CMAKE_CUDA_ARCHITECTURES` defaults to `native` and must be ≥ 60 (`atomicAdd(double*)`);
  `AAD_CUDA_FMAD=OFF` selects the `--fmad=false` configuration. Math is routed by `__CUDA_ARCH__`
  inside `math.hpp` only. `dual<T>` is `AAD_HD` so V2 can run inside a kernel.
- Layout: SoA means one `ad<T>` array per variable, one point per thread. No shared memory in v0.x.

**Adjoint accumulation on device.** `x.a += bar` is a data race when more than one thread can
propagate into `x`. Every adjoint argument that receives an accumulation — inputs, in-out slots and
array output slots — is therefore classified (by the writer, in the `// ARGS:` line and the
registry); a scalar return output is seeded by the caller and consumed, never accumulated, so it is
not listed:
- *thread-private* — the thread owns the slot (its SoA element): plain `+=`.
- *shared-scattered* — other threads may touch the element (neighbour cells, in-place grids): every
  appearance in the adjoint body is `aad::shared(grid[j])`; on device this is an `atomicAdd`.
- *uniform parameter* — one value read by all threads (a constant being calibrated): the adjoint
  accumulates into a thread-private `ad<T>` copy; the kernel wrapper reduces (warp shuffle, then
  one `atomicAdd` per warp, or a block reduction). Warp collectives never appear inside an
  adjoint body (R9): under R4 divergence they are unsafe, and keeping `f_adj` free of them keeps it
  host/device identical and testable by V1–V3.
**Reduction strategy (decided Session 3, measured in `tests/cuda/test_device.cu` on an RTX 4090,
1e6 points):** one `atomicAdd` per thread 1.36 ns/point; warp shuffle + one atomic per warp
0.045 ns/point; warp shuffle + shared-memory block reduction + one atomic per block 0.015 ns/point.
Kernel wrappers reduce uniform parameters **block-level**; `shared()` stays an unconditional
`atomicAdd` in v0.x (no single-writer fallback; revisit only if profiling a real kernel shows the
atomics on shared-scattered leaves dominate).

---

## 9. Verification protocol (every adjoint, no exceptions)

| Test | What | Pass criterion |
|---|---|---|
| V1 finite difference | central difference on `f<long double>` (same step: the reference keeps the truncation error but not double's rounding, which a difference quotient amplifies by 1/h), `h_i = ε^{1/3}·max(|x_i|, D_i)` with ε of `double`, `D_i = max(|lo_i|,|hi_i|)` of the declared domain | error ≤ max(1e-6 · max(1, \|fd\|, \|f(x)\|/D_i), 10·r_i) per component — the term \|f(x)\|/D_i makes the check unit-invariant (an argument whose derivative is large but whose effect on f over its domain is tiny is judged on that effect); r_i is the rounding of the tangent's component i on the same execution path (the split test of V2), so a long chain whose own tangent rounds beyond 1e-6 is held to ten times that |
| V2 dot-product | random `ẋ`, `ȳ`; `ẏ` from `f<dual>`; `x̄` from `f_adj`; check `⟨ȳ,ẏ⟩ = ⟨x̄,ẋ⟩` | abs error ≤ max(1e-12, 10·d) · scale, **condition-aware**: d = \|⟨ȳ, ẏ(ẋ) − ẏ(u) − ẏ(ẋ−u)⟩\|/scale for a random split u — the rounding of the function's own tangent, measured on the same execution path (tangents do not change values or branches); the adjoint may deviate no more than ten times the tangent does (d ≤ 1e-13 for well-conditioned functions, so the bound is 1e-12) |
| V3 contract | seed `y.a = ȳ`, call: `y.a == 0`, `y.v` matches `f<double>`, input `.v` unchanged; **reseed** `ȳ`, call again: `x̄` doubled (§3 consequence 3: without the reseed the second call pushes zero) | `y.a` exact; value `≤ 1e-14·max(1,|y|)`; doubling `≤ 1e-14·max(1,|x̄|)` |
| V4 device | V2 and V3 repeated inside a kernel | thread-private leaves of **arithmetic-only** functions: bitwise with `--fmad=false`, ≤ 1e-14·c with defaults; functions calling §7 math: ≤ max(1e-14, 10·d_s) with `--fmad=false`, ≤ max(1e-14, 10·d_s)·c with defaults, d_s the largest host V2 split defect over the test points (the function's own same-path rounding, as V2 measures it; CUDA device math is not glibc: observed ≤ 5e-16 relative with 4–30 % of values differing in the last bit, amplified by the function's own cancellation); shared / reduced leaves: ≤ 1e-12·scale·√(contributors)·c against the host serial run (atomic order is not reproducible). With defaults the in-kernel V2 and V3 bounds are also multiplied by c. **c = max(1, 10·d/1e-14)**, d the largest relative device-vs-host deviation of the forward-mode tangent `f<dual>` on the same points and tangents: under FMA contraction the adjoint may deviate no more than ten times the function's own tangent does (c = 1 for well-conditioned functions) |

V1–V3 run on host in CI. V4 runs where a GPU is available; host-only functions (R5) have no V4. Test inputs: 8 random points from a
seeded generator, drawn from a per-argument domain the test declares (so `log`, `sqrt`, `pow` get
valid inputs), plus hand-chosen points near branches/kinks. V1 kink points sit at distance ≥ 10h
from the kink on each side (a central difference straddling a kink fails by construction); V2/V3
may sit exactly on it. A change of a loop's recorded count (R5) is treated as a kink: V1 points
keep the count the same at `x ± h`, unless the change moves the value by less than V1 resolves
(an iteration converged to a tolerance far below it). A passive solve's result under the implicit-function rule (R7) is checked by V1 only where the
solve's tolerance moves the root by far less than V1 resolves; otherwise V1 omits those components and V2 (against the
forward's injected tangent) carries them. A flip of its gate is a kink. Error definitions: V1 `|fd − ad| ≤ max(1e-6·max(1, |fd|, |f(x)|/D_i), 10·r_i)`, fd on `f<long double>`; V2
`scale = max(1, |⟨ȳ,ẏ⟩|, |⟨x̄,ẋ⟩|)`, bound `max(1e-12, 10·d)·scale`; V3 doubling `|x̄₂ − 2x̄₁| ≤ 1e-14·max(1,|x̄₁|)`. The doubling is
a tolerance, not a bitwise check: the second call adds every leaf contribution onto the nonzero
running sum left by the first, so a leaf receiving ≥ 2 contributions (e.g. `x*x`) rounds
differently (observed at ≈ 5 % of random points); `y.a == 0` and input `.v` unchanged remain exact.
The drivers and tolerances live once in
`tests/adjoint/verify.hpp`; a test declares only function, arity, domain and hand-chosen points. A project that does not run
finite differences uses `AAD_VERIFY_ADJOINT_NO_V1` / `AAD_VERIFY_ADJOINT_IO_NO_V1`: the same V2 and V3 cases with no
V1 case (and no `long double` instantiation of the forward).
State functions (§4 in-out) use the `_io` drivers with an in-out mask: outputs are the post-states
of the in-out slots (M of them), inputs are all N pre-states. V1 compares each `∂post_m/∂pre_i`
with a central difference; V2 seeds all M slots with random `ȳ`; V3 checks post-state values,
pure inputs unchanged, then **restores the in-out `.v` to the pre-state**, reseeds and calls
again: pure-input adjoints doubled, in-out adjoints equal to the first call (replaced, not
accumulated).

---

## 10. Repository layout

```
include/aad/        ad.hpp expr.hpp ops.hpp math.hpp dual.hpp cuda.hpp aad.hpp
src/forward/        one header per forward function, with AAD-FORWARD markers
src/adjoint/        <name>_adj.hpp
tests/              test_core.cpp test_math.cpp test_partials.cpp adjoint/verify.hpp adjoint/test_<name>.cpp cuda/test_device.cu
bench/              forward_bench.cpp (ctest bench_forward; forward overhead ratio, Gate 2)
                    adjoint_bench.cpp (ctest bench_adjoint; plain / dual / f_adj / CoDiPack cost per point)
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
- 2026-09-23 V1 step floor is the argument's domain magnitude, not 1 (a 0.1 % step on `rgas ≈ 0.005` left V1 at 6e-7); TBR lines naming inputs or using prose/continuation lines are a reviewer format finding (§9, skills).
- 2026-09-23 Session 3: nvcc 13 forced one host-code rule (no namespace-scope constant arrays, §8); V4 bitwise criterion limited to arithmetic-only functions (§9); uniform parameters reduced block-level in the kernel wrapper, `shared()` unconditional atomicAdd (§8).
- 2026-09-26 V4 under FMA contraction is condition-aware: bounds × c = max(1, 10·d/1e-14), d the device-vs-host deviation of the `f<dual>` tangent; `--fmad=false` criteria unchanged. A chaotic `lorenz_rk4` (32 RK4 steps) deviates 3.8e-12 on device with contraction, its tangent 4.7e-12; no fixed bound separates that from a wrong adjoint, the tangent does (§9; study PROTOCOL amendment of 2026-09-26).
- 2026-09-23 In-out parameters (state functions) specified for leaf adjoints: seed in, pre-state adjoint out, slot replaced not accumulated; composite calls with in-out arguments still open (§4, §9).
- 2026-09-24 `// ARGS:` line lists inputs, in-out slots and array output slots in signature order, never the scalar return output (seeded, not accumulated); an omission or an output on the line is a reviewer format finding (§8, skills).
- 2026-09-23 §6 nodes landed (Session 2): child storage is a constraint on the node templates; scalar children never have their partial evaluated; math partials live once, in the op tables, shared by the `dual<T>` forms (§6, §7).
- 2026-09-26 R5 relaxed: besides fixed trip counts, *bounded* loops (run-time count under a compile-time cap `NMAX`, recorded in an `int n` as R4 records a `bool`; host and device) and *host-only* functions (`AAD_HOST`, registry `profile = "host"`, uncapped loops with per-iteration state in `std::deque<ad<T>>`; no V4). Fixed-count loops are the bounded form with `n = N`, so existing adjoints are unaffected (§1, §4, §5, §8, §9).
- 2026-09-27 V1 and V2 condition-aware (layer 3): V1's reference difference is taken on `f<long double>`, its scale gains the unit-invariant term `|f(x)|/D_i`, and its bound the same-path tangent rounding `10·r_i`; V2's bound is `max(1e-12, 10·d)·scale`, d the tangent's own rounding measured on the same execution path as the linearity defect `ẏ(ẋ) − ẏ(u) − ẏ(ẋ−u)`; `long double` scalar forms on host (§7). Reason: a real application's functions (MAGRATHEA, Tier C) carry tangents through ~1,400 adaptive steps (rounding 1e-11–5e-10) and cgs magnitudes (derivatives up to 1e24 of arguments with elasticity 1e-14), so the fixed bounds rejected correct adjoints. A `long double` V2 reference was tried and rejected: adaptive code takes a different step sequence in `long double`, so it is a different program. Same principle as V4's condition factor; every earlier adjoint test runs at d ≤ 1e-13 (bound unchanged) (§7, §9).
- 2026-09-27 Non-differentiated outputs (layer 3, §4, R7): `scalar_t<S>&` in the forward, assigned from `aad::value(...)`, plain `T&` in the adjoint, no reverse statement, not checked by V1–V3. Reason: at tight tolerances an adaptive integrator's error estimate is rounding and its suggested next step inherits that noise, so their derivatives are meaningless and fail V1/V2 even for a correct adjoint (Tier C `rkf45_step`, `evolve_step`, `integrate_layer`).
- 2026-09-29 V4 for functions calling §7 math is condition-aware without contraction too: bound max(1e-14, 10·d_s)(·c), d_s the largest host V2 split defect over the test points. Reason: with `--fmad=false`, MAGRATHEA's EOS adjoints (Tier C: `eos_press`, `eos_dP`) deviate from host by up to 3e-12 because device math differs from glibc in the last bit and their partials cancel; their own tangent rounding (V2 split defect up to 6e-12) shows the same conditioning, and the fixed 1e-14 separates nothing. Arithmetic-only functions stay bitwise; every earlier device test passes under the fixed bound, which implies the new one (§9; study PROTOCOL amendment of 2026-09-29).
- 2026-09-28 Zero seeds push nothing (layer 4, §3): `adj(y) = e` skips `e.propagate` when the consumed seed is exactly 0. Reason: Tier C's adaptive integrator discards non-finite attempts (P < 0 gives ρ = NaN) and retries; the mirrored discarded work carried zero seeds through NaN partials and poisoned the input adjoints (5 of 7 failed Tier C runs). No finite result changes.
- 2026-10-08 `expm1` and `tanh` partials are exp u and sech²u = (1/cosh u)², not v + 1 and 1 − v²: rebuilding them from the cached value cancels (expm1: relative error 1e−13 at u = −10, 30 % at u = −37, 0 for u ≤ −38; tanh: 3e−13 at |u| = 5, 0 for |u| ≳ 19.1, where the exact value is ~4e^(−2|u|)), found by L-Galaxies-AD against exact exp and CoDiPack. Exactness over the representable range comes before reusing v; `tests/test_partials.cpp` checks every partial against its exact derivative on the dual and the reverse paths (§7).
