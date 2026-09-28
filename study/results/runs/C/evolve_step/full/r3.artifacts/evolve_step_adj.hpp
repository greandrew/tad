// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap (R5 host-only form, std::deque storage).
// t0, y0[0..2], h, t1, dydt_in[0..2], rho_guess and Mtot are differentiated inputs (y0, dydt_in pure-input arrays, never
// assigned); reuse, dir, phase are R7 control integers and eps_rel an R7 constant (the forward reads only its value), all
// in their forward positions. y[0..2], dydt_out[0..2] and t are pure output slots (§4): the forward's provisional writes
// (initial copies, the per-attempt dydt_out overwrite) are dead on the paths that overwrite them, so each slot is assigned
// once, at the forward's return point, from the SSA value it holds there. h_next and status are non-differentiated
// outputs (§4, R7): plain T& / int&, set from .v in the forward sweep, no reverse statement. The returned density is the
// trailing output out.
// SSA: g = rho_guess is ga; the guess after the start derivative is g[0] (the forward's `if (magrathea_finite(r)) g = r;`
// recorded in bf, else arm a value copy, and the reuse arm a value copy), the guess after attempt i is g[i + 1]. The
// loop-carried step hs is split into hc[i] (value at attempt entry: hc[0] = h, hc[i + 1] = S(hn) on a retry, a constant:
// the retried step carries no derivative) and hs[i] (after the final-step clip, recorded in fs[i]). Early returns: bad0
// (start derivative not finite), bad[i] (attempt not finite), rt[i] (rejected and retried) are recorded per attempt; the
// loop exits at the end of the body when bad[i] or !rt[i], recording n. rj[i] (rejected) selects status/h_next only.
// Composite calls (§4): hydro_rhs / rkf45_step on values (plain-T value views of their array arguments, forward sweep
// only, no mirror, as in rkf45_step_adj), hydro_rhs_adj / rkf45_step_adj on the ad<T> objects at the mirrored positions;
// rkf45_hnew is the non-differentiated control (on values, no mirror).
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
    // TBR: ga (stmt 1) live; dt (stmt 2) live; rs (stmt 3) recorded once (R4); y0_v[j], k1r_v[j], k1_v[j] plain-T value views (R7), forward sweep only; r, k1[j] (stmt 4) live, values recomputed identically by hydro_rhs_adj; bf (stmts 5, 7) recorded once per arm (R4); bad0 (stmts 6, 7) recorded once per arm (R4); k1[j] (stmt 7) live; g[0] (stmts 5, 7) live; hc[0] (stmt 8) live; fs[i], hs[i], y1[i][j], e[i][j], d1[i][j], g[i + 1], bad[i], tn[i], hn[i], rj[i], rt[i], hc[i + 1] stored per iteration (std::deque), n recorded (R5); y1_v[j], d1_v[j], yv[j], hv, tv per-iteration plain-T value views (R7), forward sweep only
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> k1[3];
    aad::ad<T> r;
    T y0_v[3];
    T k1r_v[3];
    T k1_v[3];
    std::deque<aad::ad<T>> g(1);
    std::deque<aad::ad<T>> hc(1);
    std::deque<bool> fs;
    std::deque<aad::ad<T>> hs;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<bool> bad;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> rj;
    std::deque<bool> rt;
    aad::ad<T> ga = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    const bool rs = (reuse == 0);
    bool bf;
    bool bad0;
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    if (rs) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, ga.v, dir, phase, k1r_v);
        for (int j = 0; j < 3; ++j) { k1[j] = k1r_v[j]; }
        bf = magrathea_finite(r.v);
        if (bf) { g[0] = +r; } else { g[0] = +ga; }
        bad0 = !(magrathea_finite(r.v) && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                 && (dir > 0 || magrathea_finite(k1[2].v)));
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
        g[0] = +ga;
        bf = false;
        bad0 = false;
    }
    int n = 0;
    if (!bad0) {
        hc[0] = +h;
        for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = (dt.v >= T(0) && hc[i].v > dt.v) || (dt.v < T(0) && hc[i].v < dt.v);
            hs.emplace_back();
            if (fs[i]) { hs[i] = +dt; } else { hs[i] = +hc[i]; }
            y1.emplace_back();
            e.emplace_back();
            d1.emplace_back();
            g.emplace_back();
            T y1_v[3];
            T d1_v[3];
            g[i + 1] = rkf45_step(t0.v, hs[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) {
                y1[i][j] = y1_v[j];
                d1[i][j] = d1_v[j];
            }
            bad.emplace_back();  bad[i] = !(magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v)
                                            && magrathea_finite(y1[i][2].v) && magrathea_finite(d1[i][0].v)
                                            && magrathea_finite(d1[i][1].v) && (dir > 0 || magrathea_finite(d1[i][2].v)));
            tn.emplace_back();
            hn.emplace_back();
            rj.emplace_back();
            rt.emplace_back();
            hc.emplace_back();
            if (!bad[i]) {
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hs[i]; }
                const T hv = hs[i].v;
                const T tv = tn[i].v;
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
                rj[i] = (hn[i] < hv);
                rt[i] = rj[i] && aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv;
                if (rt[i]) { hc[i + 1] = hn[i]; }
            }
            if (bad[i] || !rt[i]) { n = i + 1; break; }
        }
    }
    if (bad0) {
        for (int j = 0; j < 3; ++j) {
            y[j] = +y0[j];
            dydt_out[j] = +dydt_in[j];
        }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g[0];
    } else if (bad[n - 1]) {
        for (int j = 0; j < 3; ++j) {
            y[j] = +y0[j];
            dydt_out[j] = +d1[n - 1][j];
        }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g[n];
    } else {
        for (int j = 0; j < 3; ++j) {
            y[j] = +y1[n - 1][j];
            dydt_out[j] = +d1[n - 1][j];
        }
        t = +tn[n - 1];
        h_next = rj[n - 1] ? hn[n - 1] : (fs[n - 1] ? h.v : hn[n - 1]);
        status = rj[n - 1] ? failure : ok;
        out = +g[n];
    }
    // ---- reverse sweep ----
    if (bad0) {
        adj(out) = +g[0];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) {
            adj(dydt_out[j]) = +dydt_in[j];
            adj(y[j]) = +y0[j];
        }
    } else if (bad[n - 1]) {
        adj(out) = +g[n];
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) {
            adj(dydt_out[j]) = +d1[n - 1][j];
            adj(y[j]) = +y0[j];
        }
    } else {
        adj(out) = +g[n];
        adj(t) = +tn[n - 1];
        for (int j = 2; j >= 0; --j) {
            adj(dydt_out[j]) = +d1[n - 1][j];
            adj(y[j]) = +y1[n - 1][j];
        }
    }
    if (!bad0) {
        for (int i = n - 1; i >= 0; --i) {
            if (!bad[i]) {
                if (rt[i]) { adj(hc[i + 1]) = hn[i]; }
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hs[i]; }
            }
            rkf45_step_adj(t0, hs[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i + 1]);
            if (fs[i]) { adj(hs[i]) = +dt; } else { adj(hs[i]) = +hc[i]; }
        }
        adj(hc[0]) = +h;
    }
    if (rs) {
        if (bf) { adj(g[0]) = +r; } else { adj(g[0]) = +ga; }
        hydro_rhs_adj(t0, y0, Mtot, ga, dir, phase, k1, r);
    } else {
        adj(g[0]) = +ga;
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(ga) = +rho_guess;
}
