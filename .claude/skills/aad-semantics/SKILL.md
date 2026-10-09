---
name: aad-semantics
description: Reference for the aad library's number type, assignment semantics, expression nodes, canonical adjoint forms (branch, loop, snapshot, composite call, shared leaf) and math partials. Load this whenever writing, reviewing or debugging anything that uses ad<T>, adj(), dual<T>, aad::sin etc., or any file under src/adjoint/, src/forward/ or include/aad/ — even if the user just says "the AD type" or "the adjoint of".
---

# aad semantics (reference)

Source of truth is `DESIGN.md`; this is the working summary. If they disagree, DESIGN.md wins and this file needs a fix.

## The two assignments

| Statement | Effect on `.v` | Effect on `.a` |
|---|---|---|
| `y = e;` | `y.v = e.value()` | none |
| `adj(y) = e;` | none | `bar = y.a; y.a = 0; if bar ≠ 0, each leaf x_i: x_i.a += (∂e/∂x_i)·bar` |

- Partials are evaluated at the leaves' **current** values. The forward sweep must leave every
  leaf holding the value it had when its statement ran → SSA (R1), no aliasing (R2).
- Plain `T` in an expression is a constant; it receives no adjoint.
- Outputs are seeded by the caller (`y.a = ȳ`); input adjoints accumulate (`+=`).
- `ad<T> t = e;` declares with `t.v = e.value()` and `t.a = 0`.
- A bare `ad<T>` on the RHS (`t = x;`, `ad<T> t = x;`) is a **struct copy** that also copies `.a`.
  It is never written in an adjoint body (R8). A value copy is the identity node `+x`.
- `aad::shared(x)` is a leaf node whose accumulation is an `atomicAdd` on device (R9).

## Adjoint function shape

```cpp
template <class T>
AAD_HD void NAME_adj(ad<T>& in1, ..., T c, int n, ..., ad<T>& out) {
    // TBR: <local> (stmt k) live; ...          ← normative format, see below
    // ---- forward sweep ----
    //   the forward body, SSA-renamed; differentiated locals are ad<T>,
    //   non-differentiated locals keep their plain type (T, int, bool) — R7/R4
    // ---- reverse sweep ----
    //   same statements, reversed, LHS wrapped in adj(); g(...) → g_adj(...)
}
```
Signature mapping (DESIGN §4): differentiated parameters → `ad<T>&` in place; R7 parameters keep
their forward type and position; the return value → one trailing `ad<T>&`. Inputs first, outputs last.
**State functions** (`void f(S& s, …, S x, …)`): every parameter stays in place as `ad<T>&`; an
`S&` slot is in-out — on entry `.v` = pre-state, `.a` = seed for the post-state; on exit `.v` =
post-state, `.a` = adjoint w.r.t. the pre-state (replaced, not accumulated). Composite calls with
in-out or array arguments: see "Composite call with in-out arguments" and "Composite call with array
arguments". A fixed-size array parameter `S (&a)[N]`
is N slots (pure output when every element is written before any read; in-out otherwise), `ad<T>
(&a)[N]` in the adjoint, each element assigned once; the test flattens it for the `_io` drivers.
A **bounded array parameter** `std::span<S>` (in-out/output) or `std::span<const S>` (pure input) has a run-time
length `n` under a cap `NMAX` the forward states; the adjoint takes `std::span<ad<T>>` for both, and every bounded function that uses the length begins (forward and adjoint) with
`const int n = aad::bounded_size<NMAX>(x);` — `x` the parameter the forward takes its length from; it asserts
`n <= NMAX` — and keeps per-element locals in `ad<T> s[NMAX]`
(elements at or past `n` never assigned or read), and loops `0 … n-1` / `n-1 … 0`. A passive table stays an R7
`std::span<const double>`.
Forward functions are templates on the scalar `S`, use `aad::` math, carry `AAD_HD` (or
`AAD_HOST` when host-only, R5 — the adjoint then carries `AAD_HOST` too), and are instantiated on
`double`, `float`, `dual<T>` and, on host, `long double` (the V1 reference) — never `ad<T>`. `dual<T>` has comparison operators (on `.v`) so
forward branches compile for V2; `ad<T>` does not — adjoint bodies compare `.v` explicitly.

## Rules R1–R9 (short form; full text in DESIGN.md §5)
R1 single assignment per control path (inputs never assigned, outputs once, in-out only via R6) ·
R2 LHS never on RHS · R3 reverse sweep is the exact mirror incl. control flow (canonical forms) ·
R4 branches recorded in a bool · R5 loops carrying `ad<T>` state: fixed, bounded (run-time count
under a cap `NMAX`, recorded in an `int n`) or host-only (uncapped, `std::deque` storage); reverse
loop `n-1 … 0` · R6 in-place external state snapshotted into locals · R7 non-differentiated
quantities are plain `T`/`int`/`bool`, literals `T(2)`; a loop with no `ad<T>` state is passive
computation (forward sweep only, no mirror); a passive real-valued result that varies
continuously with a differentiated value carries the term the forward injects (a root: the
implicit-function rule) · R8 no `ad<T>` object copies, value copies are `+x` ·
R9 no atomics/warp intrinsics/`#ifdef` in bodies; shared leaves only via `aad::shared(...)`.

## Canonical forms (normative — the reviewer checks R3–R9 against these textually)

**Markers.** The body is exactly: the `// TBR:` block, `// ---- forward sweep ----`, statements,
`// ---- reverse sweep ----`, statements. Nothing before, between or after.

**Straight line.** `v_k = e_k;` ↔ `adj(v_k) = e_k;` — identical expression text.

**Constants (R7).** Forward `S(2)` → `T(2)`; never bare `2`. Non-differentiated reads use `.v`.

**Branch (R4).**
```cpp
const bool b1 = (x.v > T(0));                 // forward: recorded once, from .v
if (b1) { t = aad::log(x); } else { t = -x; }
...
if (b1) { adj(t) = aad::log(x); } else { adj(t) = -x; }   // reverse: same b1, arms mirrored as blocks
```
R1 means "assigned once on every path". The predicate is never re-evaluated in the reverse sweep.

**Fixed loop (R5).** Trip count is `constexpr` or a template parameter; the index is `int`.
```cpp
ad<T> s[N + 1];
s[0] = +x0;                                                    // R8: value copy via identity node
for (int i = 0; i < N; ++i) { s[i + 1] = s[i] * k + c; }      // forward
...
for (int i = N - 1; i >= 0; --i) { adj(s[i + 1]) = s[i] * k + c; }   // reverse: same body, reversed order
adj(s[0]) = +x0;
```
Each array element is a distinct SSA local. Reverse loops always run backwards, storage or not.

**Bounded loop (R5).** The trip count is decided at run time (`break`, `while`, a tolerance) under
the compile-time cap `NMAX` the forward states. The executed count is recorded once in a plain
`int n` from `.v` and never re-evaluated — the loop's counterpart of a recorded `bool`. Loop
indices and `n` are control integers, outside R1. Elements past `n` are never assigned or read.
```cpp
ad<T> s[NMAX + 1];
ad<T> d[NMAX];
s[0] = +x0;
int n = NMAX;                                                  // recorded trip count
for (int i = 0; i < NMAX; ++i) {
    d[i] = f(s[i]) / g(s[i]);
    s[i + 1] = s[i] - d[i];
    if (aad::abs(d[i].v) < T(1e-13)) { n = i + 1; break; }     // exit decided on .v
}
y = +s[n];
...
adj(y) = +s[n];
for (int i = n - 1; i >= 0; --i) {                             // reverse: n-1 … 0, no exit test
    adj(s[i + 1]) = s[i] - d[i];
    adj(d[i]) = f(s[i]) / g(s[i]);
}
adj(s[0]) = +x0;
```
A fixed loop is this form with `n = N`; the TBR line reads `s[i], d[i] stored per iteration,
n recorded (R5)`.

**Host-only loop (R5).** Only in a function the forward marks `AAD_HOST` (registry
`profile = "host"`); the adjoint is `AAD_HOST` too, includes `<deque>`, and never runs on device.
The loop has no cap: storage is `std::deque<ad<T>>` (references stay valid as it grows), one
value-initialised element appended per iteration before it is assigned; `n` is recorded as above.
```cpp
std::deque<ad<T>> s(1);
std::deque<ad<T>> d;
s[0] = +x0;
int n = 0;
for (int i = 0; ; ++i) {
    d.emplace_back();  d[i] = f(s[i]) / g(s[i]);
    s.emplace_back();  s[i + 1] = s[i] - d[i];
    if (aad::abs(d[i].v) < T(1e-13)) { n = i + 1; break; }
}
y = +s[n];
...  // reverse sweep exactly as in the bounded form
```
`emplace_back()` is storage management, not a statement: it has no mirror.

**Passive computation (R7).** A loop or library algorithm (a search, a scan, a bisection, a
fixed point, `std::upper_bound` over a passive table) that reads only `.v` values, R7 parameters
and R7 constants, assigns no `ad<T>` and calls no registered function (plain-value `aad::` math
and standard-library calls are fine) is not an R5 loop. External state the sweep writes is read
through its R6 snapshot. The forward sweep copies it in the forward's own form; it runs once and
has no storage, no mirror and no reverse loop. Its own `if`s, `?:`, loop conditions and `break`s
are part of it (not R4/R5); an exit from inside it into differentiated code (a solver's
`return e;`) sets a plain `bool` and stops as the forward does, and the differentiated statement
follows as an R4 branch on that `bool`. Its plain locals may be reassigned (outside R1/R2); plain
helper lambdas capture only plain values, by value, or nothing; its results are final before the
first differentiated statement reads them. Inside an R5 loop body its results are stored per
iteration as plain arrays (`int idx[NMAX]`). No cap is needed (the adjoint loops exactly as often
as the forward), so it does not by itself make a function host-only; a passive loop written under
the forward's `NMAX` is the same construct.
```cpp
int idx = 0;                                                   // passive scan: .v and R7 tables only
while (idx + 1 < NMAX && x.v > T(grid[idx + 1])) { ++idx; }
y = T(c[idx]) + (x - T(grid[idx])) * T(slope[idx]);            // reads the recorded idx
...
adj(y) = T(c[idx]) + (x - T(grid[idx])) * T(slope[idx]);       // reverse: reads idx, never re-scans
```
TBR item, results only (values read after it), never its internal locals:
`<result>[, <result>…] (stmt k[-m]) passive R7 <search|scan|solve> on .v, no mirror` — here
`idx (stmt 1) passive R7 scan on .v, no mirror`. A discrete or piecewise-constant result changes
the derivative only as a branch does (R4; V1 treats the change as a kink). A passive real-valued
result that varies continuously with a differentiated value and feeds a differentiated statement
carries the derivative the forward injects (a root: the rule below; otherwise the forward's closed
form `x0 + (a - a.v) * d`); if the forward injects nothing, mirror the forward and escalate it —
never add a term.

**Implicit-function rule (R7 + R4).** A passive root `x0` of `G(x, a) = 0` solved on `a.v`
would drop its derivative if used as is. The forward injects it:
`S y{x0}; if (gate) { y = y + (a - S{aad::value(a)}) * S{dxda}; }`, `dxda = −G_a/G_x` at `x0` (a
plain value; one term per differentiated argument of `G`), `gate` the forward's own condition,
true only where the root is accepted and every injected multiplier is finite — so `(a − a.v)·dxda`
is exactly ±0 and the primal is exactly `x0` on both arms; the derivative is that of the root, not
of the iterations. The adjoint is a branch:
```cpp
const bool b1 = (converged && std::isfinite(dxda));  // the forward's gate, verbatim; at least: every multiplier finite
if (b1) { y = x0 + (a - a.v) * dxda; } else { y = x0; }
...
if (b1) { adj(y) = x0 + (a - a.v) * dxda; } else { adj(y) = x0; }   // else: consumes the seed, pushes nothing
```
TBR item: `x0, dxda (stmts 1-5) passive R7 solve on .v, no mirror; b1 (stmt 6) recorded once from .v (R4)`.

**In-out slot (R6 + R5).** An in-out parameter is external state: snapshot it first, compute on
locals, write it once at the end; the mirror of the snapshot is what delivers the pre-state adjoint.
```cpp
ad<T> c[N + 1];
c[0] = +cold;                                  // snapshot of the in-out slot (R6, R8)
for (int i = 0; i < N; ++i) { c[i + 1] = c[i] - c[i] * k; }
cold = +c[N];                                  // the single update of the slot
...
adj(cold) = +c[N];                             // consumes the seed, pushes it into c[N]
for (int i = N - 1; i >= 0; --i) { adj(c[i + 1]) = c[i] - c[i] * k; }
adj(c[0]) = +cold;                             // writes ∂/∂pre-state into cold.a (now empty)
```

**Snapshot (R6).** An external element written anywhere in the forward sweep appears on a RHS
only inside its snapshot statement:
```cpp
ad<T> g0 = +grid[j];          // forward: snapshot before the update
grid[j] = g0 + x;             // the update (grid[j] is in-out state)
...
adj(grid[j]) = g0 + x;        // reverse
adj(g0) = +grid[j];           // pushes ḡ0 into the pre-update slot
```
If indices are parameters, the test includes an aliasing case (`j == k`).

**Non-differentiated output (§4, R7).** Forward `scalar_t<S>& hnext` assigned `hnext = aad::value(e);`
↔ adjoint parameter `T& hnext`, assigned once in the forward sweep from `.v` values (`hnext = e_v;`, plain
`T` arithmetic), no reverse statement, not on the ARGS line (it receives no accumulation).

**Composite call (§4).** `ad<T> u = g(a.v, b.v, c);` ↔ `g_adj(a, b, c, u);` — `g` called on
values in the forward sweep, `g_adj` on the `ad<T>` objects at the mirrored position, same
argument order (inputs, R7 constants, then outputs). Repeated calls of a registered (pure)
function on arguments that are identical after loop-index substitution (the same expression over
the same SSA locals and R7 constants) may be merged into one SSA local, hoisted into one per-index
loop ahead of the first use; its `g_adj` then collects every use's adjoint before it runs.

**Composite call with in-out arguments (§4).** The post-state is a NEW local: a value copy of the pre-state,
updated in place by the forward function on values; the reverse sweep's single mirror of the group is `aad::call_io`.
```cpp
ad<T> m1 = +m0;                                   // forward: one definition of m1, g1 (R1) —
ad<T> g1 = +g0;                                   //   copy, copy, call
g(m1.v, g1.v, rate.v, h.v, dt);
...
aad::call_io(g_adj<T>, aad::io(m1, m0), aad::io(g1, g0), rate, h, dt);   // reverse: the group's only mirror
```
`aad::io(post, pre)`: scratch `.v = pre.v`, `.a = post.a`, `post.a = 0`; the adjoint runs on the scratch slots;
then `pre.a += scratch.a`. A constant pre-state: `ad<T> m1 = T(c); g(m1.v, …);` ↔
`aad::call_io(g_adj<T>, aad::io(m1, T(c)), …);` (nothing accumulated); the second argument of `aad::io` is never a `.v`. Same argument order as the forward call. No `adj(m1) = +m0;` mirror is written for the
copies: `call_io` is their mirror. In a loop: `s[i + 1] = +s[i]; g(s[i + 1].v, …);` ↔
`aad::call_io(g_adj<T>, aad::io(s[i + 1], s[i]), …);`, the reverse loop running backwards (R5). The TBR line lists
each post-state local as its own item (`m1 (stmts 1-3, in-out call) live; g1 (stmts 1-3, in-out call) live`);
the ARGS line is unchanged. The group's textual check and the aliasing rules are in DESIGN §4
("In-out arguments through a composite call"): a reviewer applies them literally.

**Composite call with array arguments (§4).** Any call with an array argument (in-out, pure input or output) is made
in the forward sweep through `aad::call_io_fwd` with the SAME argument list as its reverse `aad::call_io`:
```cpp
ad<T> b0[NMAX];  ad<T> x0[NMAX];                  // span parameters copied into local arrays (R6 snapshots)
for (int i = 0; i < n; ++i) { b0[i] = +b[i]; x0[i] = +x[i]; }
ad<T> y0[NMAX];                                   // plain output array: defined by the call (R1)
aad::call_io_fwd(scale_n<NMAX, T>, aad::first(x0, n), aad::first(y0, n), k);
ad<T> y1[NMAX];  ad<T> b1[NMAX];                  // posts: declared, then defined by the call (R1)
aad::call_io_fwd(transfer_n<NMAX, T>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
for (int i = 0; i < n; ++i) { b[i] = +b1[i]; }
// ---- reverse sweep ----
for (int i = n - 1; i >= 0; --i) { adj(b[i]) = +b1[i]; }
aad::call_io(transfer_n_adj<NMAX, T>, aad::io(y1, y0, n), aad::io(b1, b0, n), k);
aad::call_io(scale_n_adj<NMAX, T>, aad::first(x0, n), aad::first(y0, n), k);
for (int i = n - 1; i >= 0; --i) { adj(x0[i]) = +x[i]; adj(b0[i]) = +b[i]; }
```
Arguments: `aad::io(post, pre)` scalar or fixed `ad<T>[N]` in-out; `aad::io(post, pre, n)` bounded in-out (two local
`ad<T>[NMAX]`, callee gets a span of length `n`); `aad::first(x, n)` plain bounded array (pure input or output); a
plain `ad<T>[N]`; a plain `ad<T>` scalar (pure input — written WITHOUT `.v`, the library passes the value); R7
constants. `call_io_fwd(g<T>, ARGS)` ↔ `call_io(g_adj<T>, ARGS)`: only the function name changes; a return value
`ad<T> u = aad::call_io_fwd(g<T>, ARGS);` becomes the trailing output `aad::call_io(g_adj<T>, ARGS, u);`. No
`adj()` statement mirrors a `call_io_fwd`. Two objects (two galaxies) in one call are two `io` arguments; post
elements never overlap a pre, plain or other post element (debug builds assert it; plain/plain and plain/pre overlaps
are checked by reading). A pre array is a local or a fixed input parameter; enclosing in-out/output/span parameters go
through their snapshots; plain arrays are thread-private (their values are stored back). Not yet specified (reject):
a constant array pre-state; uncapped (`std::deque`) arrays through a call. A scalar-only call may use either
this form or the copy form above. TBR lists each post and plain output array as its own item
(`b1[i] (stmt 4, in-out call) live; y0[i] (stmt 3, array output of a call) live`).

**Shared leaf (R9).** Every use of an argument the registry lists under `shared`:
`aad::shared(grid[j])` in both sweeps. No other argument is wrapped. Uniform parameters are
accumulated thread-privately; the kernel wrapper reduces them.

**TBR block** (normative; the reviewer reports deviations as a format finding): exactly two
comment lines, `// TBR:` and `// ARGS:`, however long — no continuation lines. The TBR line lists
locals and external state only, one `;`-separated item each, never inputs (R1 makes them live);
with no locals it reads `// TBR: none`.
```
// TBR: t (stmt 1) live; s[i] stored per iteration (R5); grid[j] snapshotted before update (R6)
// ARGS: x private; grid shared-scattered; k uniform
```
ARGS classes (DESIGN §8): *private* (the thread's own SoA element, incl. in-out state),
*shared-scattered* (other threads may write it → `aad::shared`, registry `shared`), *uniform* (one
value read by all threads, e.g. a calibration parameter → accumulated thread-privately, reduced by
the kernel wrapper). The ARGS line names every argument that receives an accumulation — inputs,
in-out slots, array output slots (`frac private`) — in signature order; **a scalar return output
(the trailing `ad<T>& out`) is never listed**: it is seeded and consumed, not accumulated.

## Verification protocol (DESIGN §9, drivers in `tests/adjoint/verify.hpp`)
V1 central FD on `f<long double>` `|fd − ad| ≤ max(1e-6·max(1,|fd|,|f(x)|/D_i), 10·r_i)` (r_i the tangent's same-path rounding) with `h_i = ε^{1/3}·max(|x_i|, max(|lo_i|,|hi_i|))`, kink points ≥ 10h from the kink · V2 dot-product
`≤ max(1e-12, 10·d)·scale`, d the tangent's own rounding ⟨ȳ, ẏ(ẋ) − ẏ(u) − ẏ(ẋ−u)⟩/scale (same execution path) · V3 seed, call, check `y.a == 0`, `y.v`, inputs unchanged; **reseed**, call,
check `|x̄₂ − 2x̄₁| ≤ 1e-14·max(1,|x̄₁|)` (not bitwise); a change of a loop's recorded count is a kink for V1 unless it moves the value below V1's resolution · V4 device (none for host-only functions): bitwise (`--fmad=false`) for private leaves of arithmetic-only functions, `≤ max(1e-14, 10·d_s)` for functions using §7 math (CUDA math ≠ glibc; d_s the largest host V2 split defect over the test points), `≤ 1e-12·scale·√contributors` for shared / reduced leaves; with default FMA contraction every V4 bound × c = max(1, 10·d/1e-14), d the device-vs-host deviation of the `f<dual>` tangent (condition-aware). Constants in forward/adjoint code: literals, `constexpr` scalars or `AAD_HD constexpr` functions, never namespace-scope arrays (§8).
State functions: `AAD_VERIFY_ADJOINT_IO(NAME, SPEC)` with `io_spec<N>` (in-out mask + domain);
outputs are the in-out post-states; V3 restores the in-out `.v` before the second call and expects
in-out adjoints *equal* to the first call, pure-input adjoints doubled.

## Expression nodes (DESIGN §6, `include/aad/expr.hpp`)
- CRTP `Expr<D>`. Nodes: `binary<L,R,Op>`, `unary<X,Op>`, identity `pos<X>` (unary `+`, forwards
  `bar` unchanged), leaf wrapper `shared_leaf<T>` (from `aad::shared(x)`; `atomicAdd` on device).
  Op tables `detail::op_add … op_div, op_neg` (expr.hpp) and `op_sin … op_hypot` (math.hpp) hold
  `value(...)` and the partial (`d`, or `dl`/`dr`), evaluated at the forward values with the
  node's cached `v` where partials.md says so.
- Child storage is a *constraint* (concept `child`): an lvalue `ad<T>` is stored as `ad<T>&`, a
  node by value, a scalar by value; anything else (rvalue or const `ad<T>`, `node&`) is a
  substitution failure. Operators and math functions take nodes as `const E&` and copy them;
  rvalue `ad<T>` overloads are deleted. So a node can never hold a reference to a temporary.
- Every node has an eager `T v` computed in its constructor. `propagate(bar)` pushes
  `partial·bar` into each child left-to-right; a scalar child's partial is never evaluated
  (`pow(x, T(2))` never calls `log`). Leaf: `x.a += bar`.
- `aad::leaf(x)` is `pos<ad<T>&>`; never convert `ad<T>` to `T` implicitly (`.v`).

## Where things live
`include/aad/{ad,expr,ops,math,dual,cuda}.hpp` (ad = type + assignments; expr = nodes; ops =
operators; math = §7 functions in T / dual / expression forms) · `bench/forward_bench.cpp` (ctest
`bench_forward`) · forward functions `src/forward/<name>.hpp` with
`AAD-FORWARD-BEGIN/END <name>` markers · adjoints `src/adjoint/<name>_adj.hpp` ·
tests `tests/adjoint/test_<name>.cpp` + harness `tests/adjoint/verify.hpp` · registry `adjoints.toml`.

## Partials
See `references/partials.md` for every math function's derivative and its branch/tie convention.
`tests/test_partials.cpp` checks every partial against the exact derivative over the representable range; a
partial is built from the cached `v` only where that does not cancel (`expm1` and `tanh` use `u`).
Read it before writing the reverse sweep of any function that uses `pow`, `abs`, `min`, `max`, `atan2`, `hypot`.
