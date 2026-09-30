// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the attempt loop has no cap (R5 host-only form, std::deque storage,
// executed count recorded in n). t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0 and
// dydt_in pure-input arrays, never assigned); reuse, eps_rel, dir, phase keep their forward type and position (R7).
// y[0..2], dydt_out[0..2] and t are pure output slots (§4), each written exactly once on every exit path: the forward's
// initial copies (y = y0, dydt_out = dydt_in, t = t0) and its per-attempt overwrite of dydt_out are SSA versions, written
// out at the exit that selects them. h_next and status are non-differentiated outputs (§4, R7): plain T& / int&, set
// from .v at each exit as the forward sets them, no reverse statement. The returned density is the trailing output out.
// SSA key (statement numbers used on the TBR line):
//  1 g0 = +rho_guess                 2 dt = t1 - t0                    3 y0_v[j] value view (R7)
//  4 b0 = (reuse == 0)               5 b0: r = hydro_rhs(...), k1[j] = rhs_v[j]  |  else k1[j] = +dydt_in[j]
//  6 b1 = b0 && finite(r)            7 b1: gs[0] = +r  |  else gs[0] = +g0
//  8 bA = b0 && !(finite r, k1)      9 bA: badfunc exit (y = +y0, dydt_out = +dydt_in, t = +t0, out = +gs[0])
// 10 k1_v[j] value view (R7)        11 hs[0] = +h
// 12 attempt loop i: a fs[i] clip predicate; b fs: hc[i] = +dt | else hc[i] = +hs[i]; c gs[i+1] = rkf45_step(...),
//    y1[i][j], d1[i][j] from its value views; d good[i] finiteness; e good: tn[i] = fs ? +t1 : t0 + hc[i], hn[i] =
//    rkf45_hnew on values, rej[i], retry[i], retry: hs[i+1] = T(hn[i]); f exit when !good[i] || !retry[i], n = i + 1
// 13 dydt_out[j] = +d1[n-1][j]      14 good[n-1]: y[j] = +y1[n-1][j], t = +tn[n-1]  |  else y[j] = +y0[j], t = +t0
// 15 out = +gs[n]
// The forward's mid-body exits (badfunc before tn, retry/accept/failure after hn) are written as the per-iteration
// recorded branches good[i] and retry[i] with the single exit test at the end of the body (bounded-loop form); the
// nested `if (reuse == 0) { ...; if (finite(r)) g = r; ... }` is the flat recorded pair b0, b1 = b0 && finite(r).
// Composite calls (§4): hydro_rhs / rkf45_step on values in the forward sweep with plain-T value views for their array
// arguments (rkf45_step_adj precedent), hydro_rhs_adj / rkf45_step_adj on the ad<T> objects at the mirrored positions.
// rkf45_hnew is called on values only: the step-size control is not differentiated, so a retried step T(hn[i]) is a
// constant (its reverse statement consumes the seed and pushes nothing).
#pragma once
#include <deque>
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

template <class T>
AAD_HOST void evolve_step_adj(aad::ad<T>& t0, aad::ad<T> (&y0)[3], aad::ad<T>& h, aad::ad<T>& t1,
                              aad::ad<T> (&dydt_in)[3], int reuse, aad::ad<T>& rho_guess, aad::ad<T>& Mtot, T eps_rel,
                              int dir, int phase, aad::ad<T> (&y)[3], aad::ad<T> (&dydt_out)[3], aad::ad<T>& t,
                              T& h_next, int& status, aad::ad<T>& out) {
    // TBR: g0 (stmt 1) live; dt (stmt 2) live; y0_v[j] plain-T value view (stmt 3, R7), forward sweep only; b0 (stmt 4) recorded once (R4); r, k1[j] (stmt 5) live, values recomputed identically by hydro_rhs_adj, k1[j] adjoint collected from every attempt before hydro_rhs_adj or its copy consumes it; rhs_v[j] plain-T value view (stmt 5, R7), forward sweep only; b1 (stmt 6) recorded once (R4); gs[0] (stmt 7) live; bA (stmt 8) recorded once (R4); k1_v[j] plain-T value view (stmt 10, R7), forward sweep only; hs[i], hc[i], gs[i + 1], y1[i][j], d1[i][j], tn[i] (stmts 11-12) stored per iteration (std::deque, R5), gs[i + 1], y1[i][j], d1[i][j] recomputed identically by rkf45_step_adj; e[i][j], hn[i] (stmt 12) plain-T per-iteration storage (R7), e[i][j] rewritten identically by rkf45_step_adj; fs[i], good[i], rej[i], retry[i] (stmt 12) recorded per iteration (R4); y1_v[j], d1_v[j], hv, tv, yv[j] (stmt 12) plain-T loop-body locals (R7), forward sweep only; n (stmt 12) recorded (R5)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    T y0_v[3];
    T rhs_v[3];
    T k1_v[3];
    aad::ad<T> r;
    aad::ad<T> k1[3];
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> gs(1);
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<aad::ad<T>> tn;
    std::deque<T[3]> e;
    std::deque<T> hn;
    std::deque<bool> fs;
    std::deque<bool> good;
    std::deque<bool> rej;
    std::deque<bool> retry;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    const bool b0 = (reuse == 0);
    if (b0) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, rhs_v);
        for (int j = 0; j < 3; ++j) { k1[j] = rhs_v[j]; }
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
    }
    const bool b1 = (b0 && magrathea_finite(r.v));
    if (b1) { gs[0] = +r; } else { gs[0] = +g0; }
    const bool bA = (b0 && !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                             && (dir > 0 || magrathea_finite(k1[2].v))));
    if (bA) {
        for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +dydt_in[j]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +gs[0];
    } else {
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (fs[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            gs.emplace_back();  y1.emplace_back();  e.emplace_back();  d1.emplace_back();
            T y1_v[3];
            T d1_v[3];
            gs[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gs[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) { y1[i][j] = y1_v[j]; }
            for (int j = 0; j < 3; ++j) { d1[i][j] = d1_v[j]; }
            good.emplace_back();
            good[i] = (magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                       && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                       && (dir > 0 || magrathea_finite(d1[i][2].v)));
            tn.emplace_back();  hn.emplace_back();  rej.emplace_back();  retry.emplace_back();  hs.emplace_back();
            if (good[i]) {
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T hv = hc[i].v;
                const T tv = tn[i].v;
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
                rej[i] = (hn[i] < hv);
                retry[i] = (rej[i] && aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv);
                if (retry[i]) { hs[i + 1] = T(hn[i]); }
            }
            if (!good[i] || !retry[i]) { n = i + 1; break; }
        }
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
        if (good[n - 1]) {
            for (int j = 0; j < 3; ++j) { y[j] = +y1[n - 1][j]; }
            t = +tn[n - 1];
            if (rej[n - 1]) {
                h_next = hn[n - 1];
                status = failure;
            } else {
                h_next = fs[n - 1] ? h.v : hn[n - 1];
                status = ok;
            }
        } else {
            for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
        }
        out = +gs[n];
    }
    // ---- reverse sweep ----
    if (bA) {
        adj(out) = +gs[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +dydt_in[j]; }
        for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
    } else {
        adj(out) = +gs[n];
        if (good[n - 1]) {
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y1[n - 1][j]; }
        } else {
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        }
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
        for (int i = n - 1; i >= 0; --i) {
            if (good[i]) {
                if (retry[i]) { adj(hs[i + 1]) = T(hn[i]); }
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gs[i], dir, phase, y1[i], e[i], d1[i], gs[i + 1]);
            if (fs[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (b1) { adj(gs[0]) = +r; } else { adj(gs[0]) = +g0; }
    if (b0) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
