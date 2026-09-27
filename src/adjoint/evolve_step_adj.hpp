// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap (R5 host-only form, std::deque storage,
// executed count recorded in n). t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0 and
// dydt_in pure-input arrays, never assigned); reuse, eps_rel, dir and phase are R7 and keep their forward type and
// position. y[0..2], dydt_out[0..2] and t are pure output slots: the forward writes them at entry and again per attempt,
// so in SSA each is written exactly once on every exit path (start badfunc, loop exit). h_next and status are the
// non-differentiated outputs (§4, R7): plain T& / int&, set from .v as the forward sets them, no reverse statement.
// The returned density is the trailing output out, a value copy of the guess g at the exit (R8).
// SSA: g0 = rho_guess; g[0] = the guess at loop entry (b1 records `reuse == 0 && finite(r)`, else value copy of g0);
// g[i+1] = the guess after attempt i. The start early return is the recorded bool sb. The step length hs is renamed
// hs[i] (start of attempt i: hs[0] = h, hs[i+1] = T(hn[i]) on a retry, a constant as in the forward's S(hn)) and hc[i]
// (after the clip, recorded in fs[i]); tn[i] is the attempt's end time. Per attempt the recorded bools are fs[i] (clip),
// fin[i] (all finite), rj[i] (hn < hv) and rt[i] (retry); the loop exits on !(fin[i] && rt[i]), so every attempt
// before n - 1 retried. Composite calls (§4): hydro_rhs and rkf45_step on values in the forward sweep with plain-T value
// views of their array arguments (R7, forward sweep only, no mirror; rkf45_step_adj precedent), hydro_rhs_adj and
// rkf45_step_adj on the ad<T> objects at the mirrored positions; rkf45_hnew is step-size control on values (R7), never
// differentiated, so it has no mirror. e[i] is rkf45_step's non-differentiated error output (plain T per attempt).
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
    // TBR: g0 (stmt 1) live; dt (stmt 2) live; y0_v[j], k1h_v[j], k1_v[j], y1_v[j], d1_v[j], yv[j] plain-T value views (R7), forward sweep only; rs (stmt 3) recorded once (R4); k1[j], rho1 (stmt 4) live, values recomputed identically by hydro_rhs_adj; b1 (stmt 5) recorded once (R4); g[0] (stmt 6) live; sb (stmt 7) recorded once (R4); hs[0] (stmt 9) live; fs[i], fin[i], rj[i], rt[i] recorded once per iteration (R4, std::deque); hs[i], hc[i], g[i], y1[i][j], d1[i][j], tn[i] stored per iteration (R5, std::deque), y1[i][j], d1[i][j], g[i+1] values recomputed identically by rkf45_step_adj; e[i][j], hn[i] plain-T per-iteration storage (R7), not differentiated; n recorded (R5); y[j], dydt_out[j], t pure output slots written once per path, never read, no snapshot; h_next, status non-differentiated outputs (R7), no reverse statement; no external state updated, no snapshot
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;        // GSL_SUCCESS
    constexpr int failure = 1;   // GSL_FAILURE
    constexpr int badfunc = 2;   // GSL_EBADFUNC
    T y0_v[3];
    T k1_v[3];
    aad::ad<T> k1[3];
    aad::ad<T> rho1;
    std::deque<bool> fs;
    std::deque<bool> fin;
    std::deque<bool> rj;
    std::deque<bool> rt;
    std::deque<T> hn;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> g(1);
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<aad::ad<T>> tn;
    int n = 0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    const bool rs = (reuse == 0);
    if (rs) {
        T k1h_v[3];
        rho1 = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1h_v);
        for (int j = 0; j < 3; ++j) { k1[j] = k1h_v[j]; }
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
    }
    const bool b1 = rs && magrathea_finite(rho1.v);
    if (b1) { g[0] = +rho1; } else { g[0] = +g0; }
    const bool sb = rs && !(magrathea_finite(rho1.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                            && (dir > 0 || magrathea_finite(k1[2].v)));
    if (sb) {
        for (int j = 0; j < 3; ++j) {
            y[j] = +y0[j];
            dydt_out[j] = +dydt_in[j];
        }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g[0];
    } else {
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        hs[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = ((dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v));
            hc.emplace_back();
            if (fs[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            T y1_v[3];
            T d1_v[3];
            y1.emplace_back();  e.emplace_back();  d1.emplace_back();  g.emplace_back();
            g[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) {
                y1[i][j] = y1_v[j];
                d1[i][j] = d1_v[j];
            }
            fin.emplace_back();
            fin[i] = (magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                      && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                      && (dir > 0 || magrathea_finite(d1[i][2].v)));
            if (fin[i]) {
                tn.emplace_back();
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn.emplace_back();  hn[i] = rkf45_hnew(hc[i].v, yv, e[i], eps_rel);
                rj.emplace_back();  rj[i] = (hn[i] < hc[i].v);
                rt.emplace_back();
                rt[i] = (rj[i] && aad::abs(hn[i]) < aad::abs(hc[i].v) && tn[i].v + hn[i] != tn[i].v);
                if (rt[i]) { hs.emplace_back();  hs[i + 1] = T(hn[i]); }
            }
            if (!(fin[i] && rt[i])) { n = i + 1; break; }
        }
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
        if (fin[n - 1]) {
            for (int j = 0; j < 3; ++j) { y[j] = +y1[n - 1][j]; }
            t = +tn[n - 1];
            if (rj[n - 1]) {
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
        out = +g[n];
    }
    // ---- reverse sweep ----
    if (sb) {
        adj(out) = +g[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) {
            adj(dydt_out[j]) = +dydt_in[j];
            adj(y[j]) = +y0[j];
        }
    } else {
        adj(out) = +g[n];
        if (fin[n - 1]) {
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y1[n - 1][j]; }
        } else {
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        }
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
        for (int i = n - 1; i >= 0; --i) {
            if (fin[i]) {
                if (rt[i]) { adj(hs[i + 1]) = T(hn[i]); }
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i + 1]);
            if (fs[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
    }
    if (b1) { adj(g[0]) = +rho1; } else { adj(g[0]) = +g0; }
    if (rs) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, rho1);
    } else {
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
