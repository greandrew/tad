// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop is uncapped, so its per-iteration state lives in
// std::deque storage and the executed count is recorded in n (R5). t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and
// Mtot are differentiated inputs (y0 and dydt_in pure-input arrays, never assigned); reuse, dir, phase are R7 control
// integers and eps_rel an R7 constant (plain T) in the same positions. y[0..2], dydt_out[0..2] and t are pure output
// slots, h_next and status non-differentiated outputs (plain T& / int&, set from .v, no reverse statement); the returned
// density is the trailing output out. SSA normalisation of the forward: the output slots' default writes (y = y0,
// dydt_out = dydt_in, t = t0, h_next = h, status = ok) and the per-attempt dydt_out = d1 are the values those slots hold
// at the exit taken, so each slot is assigned once, in the exit arm (bad0: start derivative not finite; fin[n-1] false:
// attempt not finite; otherwise accepted or GSL_FAILURE, which differ only in h_next and status). The loop-carried step
// hs is hp[i] at the head of attempt i (hp[0] = +h, hp[i+1] = T(hn[i]) on a retry: GSL's S(hn), no derivative) and
// hs[i] after the final-step clip; the density guess g is g[i] into attempt i. rkf45_step and hydro_rhs are called on
// values (their array arguments as plain-T value views, rkf45_step_adj precedent) and their adjoints run at the
// mirrored positions; rkf45_hnew runs on values only (step-size control, R7) and has no mirror.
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
    // TBR: ok, failure, badfunc R7 constexpr constants; g0 (stmt 1) live; dt (stmt 2) live; y0_v[k], k1_r[k], k1_v[k] plain-T value views (R7), forward sweep only; b0 (stmt 3) recorded once (R4); r, k1[k] (stmt 4) live, values recomputed identically by hydro_rhs_adj; bf (stmt 5) recorded once (R4); g[0] (stmt 6 or 9) live; bad0 (stmt 7) recorded once (R4); k1[k] (stmt 8) live; hp[i], fs[i], hs[i], g[i + 1], y1[i][k], e[i][k], d1[i][k], fin[i], tn[i], hn[i], rj[i], rt[i] stored per iteration (std::deque, R5); y1_v[k], d1_v[k], hv, tv, yv[k] plain-T per-iteration views (R7), forward sweep only; n recorded (R5)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> k1[3];
    aad::ad<T> r;
    T y0_v[3];
    T k1_r[3];
    T k1_v[3];
    bool bf = false;
    bool bad0 = false;
    std::deque<aad::ad<T>> hp(1);
    std::deque<bool> fs;
    std::deque<aad::ad<T>> hs;
    std::deque<aad::ad<T>> g(1);
    std::deque<aad::ad<T>[3]> y1;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<bool> fin;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> rj;
    std::deque<bool> rt;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int k = 0; k < 3; ++k) { y0_v[k] = y0[k].v; }
    const bool b0 = (reuse == 0);
    if (b0) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1_r);
        for (int k = 0; k < 3; ++k) { k1[k] = k1_r[k]; }
        bf = magrathea_finite(r.v);
        if (bf) { g[0] = +r; } else { g[0] = +g0; }
        bad0 = !(bf && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v) && (dir > 0 || magrathea_finite(k1[2].v)));
    } else {
        for (int k = 0; k < 3; ++k) { k1[k] = +dydt_in[k]; }
        g[0] = +g0;
    }
    if (bad0) {
        for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
        for (int k = 0; k < 3; ++k) { dydt_out[k] = +dydt_in[k]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g[0];
    } else {
        for (int k = 0; k < 3; ++k) { k1_v[k] = k1[k].v; }
        hp[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = ((dt.v >= T(0) && hp[i].v > dt.v) || (dt.v < T(0) && hp[i].v < dt.v));
            hs.emplace_back();
            if (fs[i]) { hs[i] = +dt; } else { hs[i] = +hp[i]; }
            T y1_v[3];
            T d1_v[3];
            y1.emplace_back();  e.emplace_back();  d1.emplace_back();  g.emplace_back();
            g[i + 1] = rkf45_step(t0.v, hs[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int k = 0; k < 3; ++k) { y1[i][k] = y1_v[k]; }
            for (int k = 0; k < 3; ++k) { d1[i][k] = d1_v[k]; }
            fin.emplace_back();
            fin[i] = (magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                      && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                      && (dir > 0 || magrathea_finite(d1[i][2].v)));
            tn.emplace_back();  hn.emplace_back();  rj.emplace_back();  rt.emplace_back();
            if (fin[i]) {
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hs[i]; }
                const T hv = hs[i].v;
                const T tv = tn[i].v;
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
                rj[i] = (hn[i] < hv);
                rt[i] = (rj[i] && aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv);
                if (rt[i]) { hp.emplace_back();  hp[i + 1] = T(hn[i]); }
            }
            if (!rt[i]) { n = i + 1; break; }
        }
        if (fin[n - 1]) {
            for (int k = 0; k < 3; ++k) { y[k] = +y1[n - 1][k]; }
            for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
            t = +tn[n - 1];
            h_next = rj[n - 1] ? hn[n - 1] : (fs[n - 1] ? h.v : hn[n - 1]);
            status = rj[n - 1] ? failure : ok;
            out = +g[n];
        } else {
            for (int k = 0; k < 3; ++k) { y[k] = +y0[k]; }
            for (int k = 0; k < 3; ++k) { dydt_out[k] = +d1[n - 1][k]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
            out = +g[n];
        }
    }
    // ---- reverse sweep ----
    if (bad0) {
        adj(out) = +g[0];
        adj(t) = +t0;
        for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +dydt_in[k]; }
        for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
    } else {
        if (fin[n - 1]) {
            adj(out) = +g[n];
            adj(t) = +tn[n - 1];
            for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
            for (int k = 2; k >= 0; --k) { adj(y[k]) = +y1[n - 1][k]; }
        } else {
            adj(out) = +g[n];
            adj(t) = +t0;
            for (int k = 2; k >= 0; --k) { adj(dydt_out[k]) = +d1[n - 1][k]; }
            for (int k = 2; k >= 0; --k) { adj(y[k]) = +y0[k]; }
        }
        for (int i = n - 1; i >= 0; --i) {
            if (fin[i]) {
                if (rt[i]) { adj(hp[i + 1]) = T(hn[i]); }
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hs[i]; }
            }
            rkf45_step_adj(t0, hs[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i + 1]);
            if (fs[i]) { adj(hs[i]) = +dt; } else { adj(hs[i]) = +hp[i]; }
        }
        adj(hp[0]) = +h;
    }
    if (b0) {
        if (bf) { adj(g[0]) = +r; } else { adj(g[0]) = +g0; }
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        adj(g[0]) = +g0;
        for (int k = 2; k >= 0; --k) { adj(k1[k]) = +dydt_in[k]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
