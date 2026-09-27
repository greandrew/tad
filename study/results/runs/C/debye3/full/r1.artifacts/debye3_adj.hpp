// src/adjoint/debye3_adj.hpp — adjoint of src/forward/tierC/debye3.hpp::debye3 (derived via derive-adjoint).
// The forward's six early returns are one if / else if chain on b1..b5, all recorded up front from x.v (R4).
// Arm-local ad<T> values are declared ahead of the chain (assigned and read only in their own arm); the
// forward's block-scoped `sum` of the asymptotic arm is renamed sum5 (the exp-sum arm's sum is the array sum[i]).
// Non-differentiated values are plain T (R7): the Chebyshev start d16, the exp-sum count ratio q, the integer
// weights rk[i] and the zero start sum0. The exp-sum loop is bounded (R5): its count nexp is decided from q
// (i.e. from x.v) under the forward's cap nexp_max, recorded once, and the loop is reindexed 0 … nexp-1
// (the forward's index is not read in the body). Its first iteration is peeled so that the constant start
// enters as the plain T sum0 (R7); in that arm nexp >= 20 (x < x_expsum gives xcut/x > 20.04).
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void debye3_adj(aad::ad<T>& x, aad::ad<T>& out) {
    // TBR: b1 (stmt 1) recorded once from x.v, live (R4); b2 (stmt 2) recorded once from x.v, live (R4); b3 (stmt 3) recorded once from x.v, live (R4); b4 (stmt 4) recorded once from x.v, live (R4); b5 (stmt 5) recorded once from x.v, live (R4); t (stmt 8) live; y (stmt 9) live; y2 (stmt 10) live; d16 (stmt 11) plain T, live (R7); d15 (stmt 12) live; d14 (stmt 13) live; d13 (stmt 14) live; d12 (stmt 15) live; d11 (stmt 16) live; d10 (stmt 17) live; d9 (stmt 18) live; d8 (stmt 19) live; d7 (stmt 20) live; d6 (stmt 21) live; d5 (stmt 22) live; d4 (stmt 23) live; d3 (stmt 24) live; d2 (stmt 25) live; d1 (stmt 26) live; d0 (stmt 27) live; q (stmt 29) plain T (R7); nexp (stmt 30) recorded once from x.v (R5); ex (stmt 31) live; xk[i] stored per iteration (R5); rk[i] plain T stored per iteration (R5, R7); sum0 (stmt 34) plain T, live (R7); xk_inv[i] stored per iteration (R5); sm[i] stored per iteration (R5); sum[i] stored per iteration (R5); x3 (stmt 41) live; sum5 (stmt 42) live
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
    const T d16 = T(-0.24e-17);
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
    int nexp = 0;
    aad::ad<T> ex;
    aad::ad<T> xk[nexp_max + 1];
    T rk[nexp_max + 1];
    const T sum0 = T(0.0);
    aad::ad<T> xk_inv[nexp_max];
    aad::ad<T> sm[nexp_max];
    aad::ad<T> sum[nexp_max];
    aad::ad<T> x3;
    aad::ad<T> sum5;
    if (b1) {
        out = T(NAN);
    } else if (b2) {
        out = T(1.0) - T(3.0) * x / T(8.0) + x * x / T(20.0);
    } else if (b3) {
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
        out = d0 - T(0.375) * x;
    } else if (b4) {
        const T q = T(xcut) / x.v;
        while (nexp < nexp_max && T(nexp + 1) <= q) {
            ++nexp;
        }
        ex = aad::exp(-x);
        xk[0] = T(nexp) * x;
        rk[0] = T(nexp);
        xk_inv[0] = T(1.0) / xk[0];
        sm[0] = sum0 * ex;
        sum[0] = sm[0] + (((T(6.0) * xk_inv[0] + T(6.0)) * xk_inv[0] + T(3.0)) * xk_inv[0] + T(1.0)) / rk[0];
        rk[1] = rk[0] - T(1.0);
        xk[1] = xk[0] - x;
        for (int i = 1; i < nexp; ++i) {
            xk_inv[i] = T(1.0) / xk[i];
            sm[i] = sum[i - 1] * ex;
            sum[i] = sm[i] + (((T(6.0) * xk_inv[i] + T(6.0)) * xk_inv[i] + T(3.0)) * xk_inv[i] + T(1.0)) / rk[i];
            rk[i + 1] = rk[i] - T(1.0);
            xk[i + 1] = xk[i] - x;
        }
        out = T(val_infinity) / (x * x * x) - T(3.0) * sum[nexp - 1] * ex;
    } else if (b5) {
        x3 = x * x * x;
        sum5 = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        out = (T(val_infinity) - T(3.0) * sum5 * aad::exp(-x)) / x3;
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
        adj(out) = T(val_infinity) / (x * x * x) - T(3.0) * sum[nexp - 1] * ex;
        for (int i = nexp - 1; i >= 1; --i) {
            adj(xk[i + 1]) = xk[i] - x;
            adj(sum[i]) = sm[i] + (((T(6.0) * xk_inv[i] + T(6.0)) * xk_inv[i] + T(3.0)) * xk_inv[i] + T(1.0)) / rk[i];
            adj(sm[i]) = sum[i - 1] * ex;
            adj(xk_inv[i]) = T(1.0) / xk[i];
        }
        adj(xk[1]) = xk[0] - x;
        adj(sum[0]) = sm[0] + (((T(6.0) * xk_inv[0] + T(6.0)) * xk_inv[0] + T(3.0)) * xk_inv[0] + T(1.0)) / rk[0];
        adj(sm[0]) = sum0 * ex;
        adj(xk_inv[0]) = T(1.0) / xk[0];
        adj(xk[0]) = T(nexp) * x;
        adj(ex) = aad::exp(-x);
    } else if (b5) {
        adj(out) = (T(val_infinity) - T(3.0) * sum5 * aad::exp(-x)) / x3;
        adj(sum5) = T(6.0) + T(6.0) * x + T(3.0) * x * x + x3;
        adj(x3) = x * x * x;
    } else {
        adj(out) = ((T(val_infinity) / x) / x) / x;
    }
}
