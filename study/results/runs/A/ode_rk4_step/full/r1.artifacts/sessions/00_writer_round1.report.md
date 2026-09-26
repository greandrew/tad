```
## ode_rk4_step_adj
Files: written /tmp/aad-study/A-ode_rk4_step-full-r1/src/adjoint/ode_rk4_step_adj.hpp,
       written /tmp/aad-study/A-ode_rk4_step-full-r1/tests/adjoint/test_ode_rk4_step.cpp,
       changed /tmp/aad-study/A-ode_rk4_step-full-r1/adjoints.toml (ode_rk4_step: status "review", hash set by --update)
SSA: signature template <int N, class T> ode_rk4_step_adj(ad<T> (&y)[N], ad<T> (&x)[N], T h)
  1  ys[0] = +y[0]
  2  k1[0] = +x[0]
  3  k2[0] = +x[0]
  4  k3[0] = +x[0]
  5  k4[0] = +x[0]
  6  y[0] = ys[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0])
     for i = 1 .. N-1:
  7    ys[i] = +y[i]
  8    k1[i] = x[i] * ys[i - 1]
  9    k2[i] = x[i] * (ys[i - 1] + T(0.5) * h * k1[i - 1])
  10   k3[i] = x[i] * (ys[i - 1] + T(0.5) * h * k2[i - 1])
  11   k4[i] = x[i] * (ys[i - 1] + h * k3[i - 1])
  12   y[i] = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])
  Reverse: loop i = N-1 .. 1 running 12, 11, 10, 9, 8, 7 with adj() on the LHS, then 6, 5, 4, 3, 2, 1.
  The forward's carried values (yprev = yi; k1 = k1i; ...) are index shifts (ys[i-1], k1[i-1], ...), not statements.
TBR: y[i] is external in-out state. It is read only in its snapshot (stmt 1 or 7) and written once (stmt 6 or 12), with no other read (R6).
     ys[i], k1[i], k2[i], k3[i], k4[i] are stored per iteration (R5), because iteration i+1 needs them for its partials.
     x is an input and h is an R7 constant, so neither needs recording.
     The mirror of stmt 7/1, adj(ys[i]) = +y[i], writes the pre-state adjoint into y[i].a after adj(y[i]) has used up the seed.
Args: y: private (in-out slots), x: private
Depends on: none
Tests: V1 max rel err 1.83342e-11 (N=4 and N=1) | V2 max abs err 1.11022e-16 (N=4 and N=1) | V3 ok (N=4 and N=1)
       (560/560 assertions passed; all 10 adjoint_ ctest targets pass)
Status: review
Judgement calls:
  1. h is the forward's non-differentiated S parameter, so it stays a plain T. The _io driver passes every argument
     as ad<double>&, so h cannot be a driver argument. The test fixes h in each instantiation instead:
     N=4 with h=0.5, and N=1 with h=2 (the loop is not entered).
  2. The arrays are flattened for the _io driver with the pack/unpack-lambda pattern of test_ring_fractions.cpp,
     and the TEST_CASEs are written out explicitly, as that test does. Two io_specs are used,
     ode_rk4_step_n4 and ode_rk4_step_n1.
  3. x is classed private: one thread runs one ODE instance. If a future kernel runs many trajectories that share
     one x, x becomes uniform. That changes only the ARGS line and the kernel wrapper, not the body.
  4. The forward's own order is kept: each y[i] is snapshotted and updated inside the loop (the Snapshot form).
     The alternative was to snapshot everything first and write back at the end. Each update is an expression over
     locals, which DESIGN §4 allows.
  5. Possible problem for the Session A3 driver (not fixed): with R5 storage the adjoint holds 5·N ad<T> on the
     stack. At N = 100000 (ode.cpp's largest size) that is about 8 MB of double, which fits a default 8 MB stack
     only barely, or not at all. Fixing it needs a library/design decision (DESIGN §1 forbids allocation), not a
     change to this adjoint.
```

`python3 tools/check_stale.py` says "registry OK" and reports no STALE (transitive) dependents. Only the other gradbench entries remain PENDING. Nothing was committed.