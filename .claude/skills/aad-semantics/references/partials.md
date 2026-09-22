# Math library partials

All functions live in namespace `aad` with overloads for `T`, `dual<T>`, and expression nodes.
`u`, `w` denote sub-expressions; `c` a plain-`T` constant. Partials are evaluated at forward values.

| Function | ∂/∂u | ∂/∂w | Notes |
|---|---|---|---|
| `u + w` | 1 | 1 | |
| `u - w` | 1 | −1 | |
| `u * w` | w | u | |
| `u / w` | 1/w | −u/w² | |
| `-u` | −1 | | |
| `+u` (`pos`) | 1 | | identity node; the only way to copy a value (R8) |
| `shared(x)` | 1 | | leaf wrapper; `atomicAdd` into `x.a` on device (R9) |
| `sin(u)` | cos u | | |
| `cos(u)` | −sin u | | |
| `tan(u)` | 1 + tan²u | | use cached value: 1+v² |
| `exp(u)` | exp u | | use cached value v |
| `log(u)` | 1/u | | |
| `log1p(u)` | 1/(1+u) | | |
| `expm1(u)` | exp u = v + 1 | | |
| `sqrt(u)` | 1/(2·sqrt u) = 1/(2v) | | v == 0 → partial is inf; document, do not guard silently |
| `cbrt(u)` | 1/(3·cbrt²u) | | |
| `pow(u, c)` | c·u^(c−1) | | c constant |
| `pow(u, w)` | w·u^(w−1) | u^w·log u | u ≤ 0 with non-integer w is a domain error upstream |
| `abs(u)` | sign(u) | | sign(0) = +1 (branch convention) |
| `min(u, w)` | u ≤ w ? 1 : 0 | u ≤ w ? 0 : 1 | tie → first argument |
| `max(u, w)` | u ≥ w ? 1 : 0 | u ≥ w ? 0 : 1 | tie → first argument |
| `tanh(u)` | 1 − tanh²u = 1 − v² | | |
| `sinh(u)` | cosh u | | |
| `cosh(u)` | sinh u | | |
| `atan(u)` | 1/(1+u²) | | |
| `atan2(u, w)` | w/(u²+w²) | −u/(u²+w²) | u = y, w = x |
| `erf(u)` | (2/√π)·exp(−u²) | | |
| `hypot(u, w)` | u/v | w/v | v = hypot(u,w); v == 0 → inf |

Conventions
- Piecewise functions (`abs`, `min`, `max`) follow R4: the forward sweep's branch is the reverse sweep's branch.
- Where the partial can be expressed with the node's cached value `v`, do so (saves a transcendental on device).
- A new function is added in one commit that touches: `math.hpp` (three overloads), this table,
  `tests/test_math.cpp` (V1 + V2 on the function alone).
