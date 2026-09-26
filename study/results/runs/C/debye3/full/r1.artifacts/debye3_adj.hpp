// src/adjoint/debye3_adj.hpp — adjoint of src/forward/tierC/debye3.hpp::debye3 (derived via derive-adjoint).
// The forward's early returns are an if/else-if chain over five predicates recorded once from x.v (R4).
// The exp-sum arm's term count n is recorded by the forward's counting loop on plain q = xcut / x.v (R5, R7),
// capped by nexp_max; its summation loop is re-indexed i = 0 … n-1 (forward i = n … 1), and iteration 0 is
// peeled because the running sum starts at the constant 0 (no ad<T> holds a constant, R7; n >= 20 there).
// d16, q and rk[i] are not differentiated: plain T (R7).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void debye3_adj(aad::ad<T>& x, aad::ad<T>& out) {
    // TBR: b1, b2, b3, b4, b5 (stmt 0) recorded once from x.v (R4); t (stmt 3) live; y (stmt 4) live; y2 (stmt 5) live; d16 (stmt 6) plain T, live (R7); d15 … d0 (stmts 7–22) live; n (stmt 24) recorded from q = xcut / x.v, plain T (R5, R7); ex (stmt 25) live; rk[i] plain T stored per iteration (R5, R7); xk[i], xki[i], sm[i], s[i] stored per iteration (R5); x3 (stmt 39) live; sum (stmt 40) live
    // ARGS: x private
    // ---- forward sweep ----
    constexpr double val_infinity = 19.4818182068004875;
    constexpr double xcut = -(-7.0839641853226408e+02);
    constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
    constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
    constexpr int nexp_max = 177;
    const bool b1 = (x.v < T(0.0));
    const bool b2 = (x.v < T(x_series));
    const bool b3 = (x.v <= T(4.0));
    const bool b4 = (x.v < T(x_expsum));
    const bool b5 = (x.v < T(xcut));
    aad::ad<T> t;
    aad::ad<T> y;
    aad::ad<T> y2;
    T d16;
    aad::ad<T> d15;
    aad::ad<T> d14;
    aad::ad<T> d13;
    aad::ad<T> d12;
    aad::ad<T> d11;
    aad::ad<T> d10;
    aad::ad<T> d9;
    aad::ad<T> d8;
    aad::ad<T> d7;
    aad::ad<T> d6;
    aad::ad<T> d5;
    aad::ad<T> d4;
    aad::ad<T> d3;
    aad::ad<T> d2;
    aad::ad<T> d1;
    aad::ad<T> d0;
    int n = 0;
    aad::ad<T> ex;
    T rk[nexp_max + 1];
    aad::ad<T> xk[nexp_max + 1];
    aad::ad<T> xki[nexp_max];
    aad::ad<T> sm[nexp_max];
    aad::ad<T> s[nexp_max];
    aad::ad<T> x3;
    aad::ad<T> sum;
    if (b1) {
        out = T(NAN);
    } else if (b2) {
        out = T(1.0) - T(3.0) * x / T(8.0) + x * x / T(20.0);
    } else if (b3) {
        t = x * x / T(8.0) - T(1.0);
        y = (T(2.0) * t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0));
        y2 = T(2.0) * y;
        d16 = T(-0.24e-17);
        d15 = y2 * d16 + T(0.305e-16);
        d14 = y2 * d15 - d16 + T(-0.3820e-15);
        d13 = y2 * d14 - d15 + T(0.48076e-14);
        d12 = y2 * d13 - d14 + T(-0.607797e-13);
        d11 = y2 * d12 - d13 + T(0.7725074e-12);
        d10 = y2 * d11 - d12 + T(-0.987963460e-11);
        d9 = y2 * d10 - d11 + T(0.1272796189e-09);
        d8 = y2 * d9 - d10 + T(-0.16542099950e-08);
        d7 = y2 * d8 - d9 + T(0.217317613962e-07);
        d6 = y2 * d7 - d8 + T(-0.2894032823539e-06);
        d5 = y2 * d6 - d7 + T(0.39243019598805e-05);
        d4 = y2 * d5 - d6 + T(-0.546360009590824e-04);
        d3 = y2 * d4 - d5 + T(0.7963755380173816e-03);
        d2 = y2 * d3 - d4 + T(-0.12945150184440869e-01);
        d1 = y2 * d2 - d3 + T(0.340068135211091751);
        d0 = y * d1 - d2 + T(0.5 * 2.707737068327440945);
        out = d0 - T(0.375) * x;
    } else if (b4) {
        const T q = T(xcut) / x.v;
        while (n < nexp_max && T(n + 1) <= q) {
            ++n;
        }
        ex = aad::exp(-x);
        xk[0] = T(n) * x;
        rk[0] = T(n);
        xki[0] = T(1.0) / xk[0];
        sm[0] = T(0.0) * ex;
        s[0] = sm[0] + (((T(6.0) * xki[0] + T(6.0)) * xki[0] + T(3.0)) * xki[0] + T(1.0)) / rk[0];
        rk[1] = rk[0] - T(1.0);
        xk[1] = xk[0] - x;
        for (int i = 1; i < n; ++i) {
            xki[i] = T(1.0) / xk[i];
            sm[i] = s[i - 1] * ex;
            s[i] = sm[i] + (((T(6.0) * xki[i] + T(6.0)) * xki[i] + T(3.0)) * xki[i] + T(1.0)) / rk[i];
            rk[i + 1] = rk[i] - T(1.0);
            xk[i + 1] = xk[i] - x;
        }
        out = T(val_infinity) / (x * x * x) - T(3.0) * s[n - 1] * ex;
    } else if (b5) {
        x3 = x * x * x;
        sum = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        out = (T(val_infinity) - T(3.0) * sum * aad::exp(-x)) / x3;
    } else {
        out = ((T(val_infinity) / x) / x) / x;
    }
    // ---- reverse sweep ----
    if (b1) {
        adj(out) = T(NAN);
    } else if (b2) {
        adj(out) = T(1.0) - T(3.0) * x / T(8.0) + x * x / T(20.0);
    } else if (b3) {
        adj(out) = d0 - T(0.375) * x;
        adj(d0) = y * d1 - d2 + T(0.5 * 2.707737068327440945);
        adj(d1) = y2 * d2 - d3 + T(0.340068135211091751);
        adj(d2) = y2 * d3 - d4 + T(-0.12945150184440869e-01);
        adj(d3) = y2 * d4 - d5 + T(0.7963755380173816e-03);
        adj(d4) = y2 * d5 - d6 + T(-0.546360009590824e-04);
        adj(d5) = y2 * d6 - d7 + T(0.39243019598805e-05);
        adj(d6) = y2 * d7 - d8 + T(-0.2894032823539e-06);
        adj(d7) = y2 * d8 - d9 + T(0.217317613962e-07);
        adj(d8) = y2 * d9 - d10 + T(-0.16542099950e-08);
        adj(d9) = y2 * d10 - d11 + T(0.1272796189e-09);
        adj(d10) = y2 * d11 - d12 + T(-0.987963460e-11);
        adj(d11) = y2 * d12 - d13 + T(0.7725074e-12);
        adj(d12) = y2 * d13 - d14 + T(-0.607797e-13);
        adj(d13) = y2 * d14 - d15 + T(0.48076e-14);
        adj(d14) = y2 * d15 - d16 + T(-0.3820e-15);
        adj(d15) = y2 * d16 + T(0.305e-16);
        adj(y2) = T(2.0) * y;
        adj(y) = (T(2.0) * t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0));
        adj(t) = x * x / T(8.0) - T(1.0);
    } else if (b4) {
        adj(out) = T(val_infinity) / (x * x * x) - T(3.0) * s[n - 1] * ex;
        for (int i = n - 1; i >= 1; --i) {
            adj(xk[i + 1]) = xk[i] - x;
            adj(s[i]) = sm[i] + (((T(6.0) * xki[i] + T(6.0)) * xki[i] + T(3.0)) * xki[i] + T(1.0)) / rk[i];
            adj(sm[i]) = s[i - 1] * ex;
            adj(xki[i]) = T(1.0) / xk[i];
        }
        adj(xk[1]) = xk[0] - x;
        adj(s[0]) = sm[0] + (((T(6.0) * xki[0] + T(6.0)) * xki[0] + T(3.0)) * xki[0] + T(1.0)) / rk[0];
        adj(sm[0]) = T(0.0) * ex;
        adj(xki[0]) = T(1.0) / xk[0];
        adj(xk[0]) = T(n) * x;
        adj(ex) = aad::exp(-x);
    } else if (b5) {
        adj(out) = (T(val_infinity) - T(3.0) * sum * aad::exp(-x)) / x3;
        adj(sum) = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        adj(x3) = x * x * x;
    } else {
        adj(out) = ((T(val_infinity) / x) / x) / x;
    }
}
