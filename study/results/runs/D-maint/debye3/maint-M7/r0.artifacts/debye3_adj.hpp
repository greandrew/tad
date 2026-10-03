// src/adjoint/debye3_adj.hpp — adjoint of src/forward/tierC/debye3.hpp::debye3 (derived via derive-adjoint).
// x is the only differentiated argument. val_infinity, xcut, x_series, x_expsum, nexp_max are the forward's
// function-local constexpr scalars, kept as R7 constants; d16 is a constant (no dependence on x) and so a plain
// const T (R7), hoisted to the top so both sweeps of the Chebyshev arm see it. The forward's five early returns
// are one if / else if chain on b0..b4, all recorded up front from x.v (each is only consulted when the
// preceding ones are false, as in the forward). Branch-local ad<T> are declared ahead of the chain and assigned
// once in their arm. Exp-sum arm: q and the count n (the forward's nexp) are decided on x.v only, n <= nexp_max
// (bounded loop, R5); iteration k is the forward's i = n - k; rk (= i, integer-valued) is not differentiated and
// is a plain T array (R7). The forward's second-region local `sum` is renamed sum_a (SSA). Chebyshev arm: the
// ba_weight argument 0.01 x is the SSA local w; ba_weight is called on w.v in the forward sweep (result bw) and
// ba_weight_adj(w, bw) runs at the mirrored position (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

template <class T>
AAD_HD void debye3_adj(aad::ad<T>& x, aad::ad<T>& out) {
    // TBR: val_infinity, xcut, x_series, x_expsum, nexp_max, d16 R7 constants; b0, b1, b2, b3, b4 (stmts 1-5) recorded once from x.v (R4); t, y, y2 (stmts 8-10) live; d15 ... d1, d0 (stmts 11-26) live; w (stmt 27) live; bw (stmt 28) live; q (stmt 30) R7; n (stmt 31) recorded once from x.v (R5); ex (stmt 32) live; xk[k], xkinv[k], sm[k], sum[k] stored per iteration, rk[k] R7 stored per iteration, n recorded (R5); x3, sum_a (stmts 42-43) live
    // ARGS: x private
    // ---- forward sweep ----
    constexpr double val_infinity = 19.4818182068004875;
    constexpr double xcut = -(-7.0839641853226408e+02);
    constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
    constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
    constexpr int nexp_max = 177;
    const T d16 = T(-0.24e-17);
    const bool b0 = (x.v < T(0.0));
    const bool b1 = (x.v < T(x_series));
    const bool b2 = (x.v <= T(4.0));
    const bool b3 = (x.v < T(x_expsum));
    const bool b4 = (x.v < T(xcut));
    aad::ad<T> t;
    aad::ad<T> y;
    aad::ad<T> y2;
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
    aad::ad<T> w;
    aad::ad<T> bw;
    int n = 0;
    aad::ad<T> ex;
    aad::ad<T> xk[nexp_max + 1];
    T rk[nexp_max + 1] = {};
    aad::ad<T> sum[nexp_max + 1];
    aad::ad<T> xkinv[nexp_max];
    aad::ad<T> sm[nexp_max];
    aad::ad<T> x3;
    aad::ad<T> sum_a;
    if (b0) {
        out = T(NAN);
    } else if (b1) {
        out = T(1.0) - T(3.0) * x / T(8.0) + x * x / T(20.0);
    } else if (b2) {
        t = x * x / T(8.0) - T(1.0);
        y = (T(2.0) * t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0));
        y2 = T(2.0) * y;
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
        w = T(0.01) * x;
        bw = ba_weight(w.v);
        out = (d0 - T(0.375) * x) * bw;
    } else if (b3) {
        const T q = T(xcut) / x.v;
        while (n < nexp_max && T(n + 1) <= q) { ++n; }
        ex = aad::exp(-x);
        xk[0] = T(n) * x;
        rk[0] = T(n);
        sum[0] = T(0.0);
        for (int k = 0; k < n; ++k) {
            xkinv[k] = T(1.0) / xk[k];
            sm[k] = sum[k] * ex;
            sum[k + 1] = sm[k] + (((T(6.0) * xkinv[k] + T(6.0)) * xkinv[k] + T(3.0)) * xkinv[k] + T(1.0)) / rk[k];
            rk[k + 1] = rk[k] - T(1.0);
            xk[k + 1] = xk[k] - x;
        }
        out = T(val_infinity) / (x * x * x) - T(3.0) * sum[n] * ex;
    } else if (b4) {
        x3 = x * x * x;
        sum_a = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        out = (T(val_infinity) - T(3.0) * sum_a * aad::exp(-x)) / x3;
    } else {
        out = ((T(val_infinity) / x) / x) / x;
    }
    // ---- reverse sweep ----
    if (b0) {
        adj(out) = T(NAN);
    } else if (b1) {
        adj(out) = T(1.0) - T(3.0) * x / T(8.0) + x * x / T(20.0);
    } else if (b2) {
        adj(out) = (d0 - T(0.375) * x) * bw;
        ba_weight_adj(w, bw);
        adj(w) = T(0.01) * x;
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
    } else if (b3) {
        adj(out) = T(val_infinity) / (x * x * x) - T(3.0) * sum[n] * ex;
        for (int k = n - 1; k >= 0; --k) {
            adj(xk[k + 1]) = xk[k] - x;
            adj(sum[k + 1]) = sm[k] + (((T(6.0) * xkinv[k] + T(6.0)) * xkinv[k] + T(3.0)) * xkinv[k] + T(1.0)) / rk[k];
            adj(sm[k]) = sum[k] * ex;
            adj(xkinv[k]) = T(1.0) / xk[k];
        }
        adj(sum[0]) = T(0.0);
        adj(xk[0]) = T(n) * x;
        adj(ex) = aad::exp(-x);
    } else if (b4) {
        adj(out) = (T(val_infinity) - T(3.0) * sum_a * aad::exp(-x)) / x3;
        adj(sum_a) = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        adj(x3) = x * x * x;
    } else {
        adj(out) = ((T(val_infinity) / x) / x) / x;
    }
}
