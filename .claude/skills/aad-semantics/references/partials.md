# Math library partials

All functions live in namespace `aad` in three forms: `T` (`float`/`double`), `dual<T>`, and the
expression form (an `ad<T>&` leaf or any node). Each math partial is implemented once, in the op
table `detail::op_<name>` in `include/aad/math.hpp`, and the `dual<T>` math form reuses it; the
arithmetic op tables live in `expr.hpp` and `dual<T>` arithmetic is written out by hand in
`dual.hpp` (hidden friends, same partials). `u`, `w` denote sub-expressions; `c` a plain-`T`
constant; `v` the node's cached value. Partials are evaluated at forward values. A plain-`T`
child receives no adjoint and its partial is never evaluated. Every binary function also has
scalar-left shapes (`pow(c, w)`, `min(c, w)`, …) whose only partial is the `∂/∂w` column.

| Function | ∂/∂u | ∂/∂w | Notes |
|---|---|---|---|
| `u + w` | 1 | 1 | |
| `u - w` | 1 | −1 | |
| `u * w` | w | u | |
| `u / w` | 1/w | −u/w² = −v/w | uses cached value |
| `-u` | −1 | | |
| `+u` (`pos`) | 1 | | identity node; the only way to copy a value (R8) |
| `shared(x)` | 1 | | leaf wrapper; `atomicAdd` into `x.a` on device (R9) |
| `sin(u)` | cos u | | |
| `cos(u)` | −sin u | | |
| `tan(u)` | 1 + tan²u | | use cached value: 1+v² |
| `exp(u)` | exp u | | use cached value v |
| `log(u)` | 1/u | | |
| `log1p(u)` | 1/(1+u) | | |
| `log10(u)` | 1/(u·ln 10) | | |
| `expm1(u)` | exp u = v + 1 | | |
| `sqrt(u)` | 1/(2·sqrt u) = 1/(2v) | | v == 0 → partial is inf; document, do not guard silently |
| `cbrt(u)` | 1/(3·cbrt²u) = 1/(3v²) | | v == 0 → partial is inf; document, do not guard silently |
| `pow(u, c)` | c·u^(c−1) | | c constant |
| `pow(u, w)` | w·u^(w−1) | u^w·log u = v·log u | u ≤ 0 with non-integer w is a domain error upstream; ∂/∂w is NaN for u ≤ 0 whenever w is differentiated (the `dual` form skips it when ẇ = 0, matching `pow(u, c)`) |
| `abs(u)` | sign(u) | | sign(0) = +1 (branch convention); value is the select `u ≥ 0 ? u : −u`, so abs(−0) = −0 |
| `min(u, w)` | u ≤ w ? 1 : 0 | u ≤ w ? 0 : 1 | tie → first argument |
| `max(u, w)` | u ≥ w ? 1 : 0 | u ≥ w ? 0 : 1 | tie → first argument |
| `tanh(u)` | 1 − tanh²u = 1 − v² | | |
| `sinh(u)` | cosh u | | |
| `cosh(u)` | sinh u | | |
| `atan(u)` | 1/(1+u²) | | |
| `atan2(u, w)` | w/(u²+w²) | −u/(u²+w²) | u = y, w = x |
| `erf(u)` | (2/√π)·exp(−u²) | | |
| `hypot(u, w)` | u/v | w/v | v = hypot(u,w); v == 0 → 0/0 = NaN; document, do not guard silently |

Conventions
- Piecewise functions (`abs`, `min`, `max`): the select is inside the node and is re-evaluated in the
  reverse sweep on leaf values R1 keeps unchanged, so the reverse sweep takes the forward arm by
  construction. No recorded `bool` (R4) is needed for a library call; R4 applies to source-level `if`.
- Where the partial can be expressed with the node's cached value `v`, do so (saves a transcendental on device).
- A new function is added in one commit that touches: `math.hpp` (scalar overload, op table,
  `dual<T>` form, expression form — one macro line each), this table, `tests/test_math.cpp`
  (V1 + V2 on the function alone).
