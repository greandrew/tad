// src/adjoint/evolve_step_adj.hpp — adjoint of src/forward/tierC/evolve_step.hpp::evolve_step (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the retry loop has no cap, so its per-iteration state lives in
// std::deque storage (R5 host-only form) and the executed count is recorded in n. t0, y0[0..2], h, t1, dydt_in[0..2],
// rho_guess and Mtot are differentiated; reuse, eps_rel, dir and phase are R7 and keep their forward type and position.
// y and dydt_out are arrays of pure output slots and t a pure output slot (DESIGN §4): the forward writes them several
// times (initial copies, then per attempt), so in SSA each is assigned once, after the loop, on every exit path. h_next
// and status are the non-differentiated outputs (§4, R7): assigned once per path from .v, no reverse statement.
// The start derivative is the composite hydro_rhs on values (value views y0_v, kr_v, rkf45_step precedent) when
// reuse == 0 (b0), a value copy of dydt_in otherwise; the forward's in-arm tests are recorded after the arm as f0 and
// bad0 (both false when !b0), and the guess join g1 has a +g0 arm for the untouched path. Each attempt is the
// composite rkf45_step on values (value views y0_v, k1_v, y1_v, d1_v; its error estimate e[i] is R7 and is passed in
// the same position to rkf45_step_adj). The step control is on values (R7): the clip decision fs[i], the finiteness
// test fin[i], the rejection rej[i] and the retry retry[i] are recorded per iteration; a retried step is the constant
// hs[i + 1] = hn[i]. The forward's mid-body exits (non-finite attempt, failure, acceptance) are one exit test at the end
// of the body, with the statements after the finiteness test under the recorded fin[i]; the loop runs only when the
// start derivative is finite (!bad0, else n = 0).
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
    // TBR: g0 (stmt 1) live; dt (stmt 2) live; b0 (stmt 3) recorded once from reuse (R4); y0_v[j], kr_v[j] (stmt 4) R7 value views, forward sweep only; r, k1[j] (stmt 4) live; f0 (stmt 5) recorded once from r.v (R4); g1 (stmt 6) live; bad0 (stmt 7) recorded once from r.v, k1[j].v (R4); k1_v[j] (stmt 8) R7 value view, forward sweep only; gl[i], hs[i], hc[i], y1[i][j], d1[i][j], tn[i] stored per iteration (std::deque, R5); e[i][j], hn[i] R7 values stored per iteration (std::deque); fs[i], fin[i], rej[i], retry[i] recorded per iteration from .v (R4, R5); n recorded (R5)
    // ARGS: t0 private; y0 private; h private; t1 private; dydt_in private; rho_guess private; Mtot private; y private; dydt_out private; t private
    // ---- forward sweep ----
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> dt = t1 - t0;
    const bool b0 = (reuse == 0);
    T y0_v[3];
    for (int j = 0; j < 3; ++j) { y0_v[j] = y0[j].v; }
    T kr_v[3];
    aad::ad<T> r;
    aad::ad<T> k1[3];
    if (b0) {
        r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, kr_v);
        for (int j = 0; j < 3; ++j) { k1[j] = kr_v[j]; }
    } else {
        for (int j = 0; j < 3; ++j) { k1[j] = +dydt_in[j]; }
    }
    const bool f0 = b0 && magrathea_finite(r.v);
    aad::ad<T> g1;
    if (f0) { g1 = +r; } else { g1 = +g0; }
    const bool bad0 = b0 && !(f0 && magrathea_finite(k1[0].v) && magrathea_finite(k1[1].v)
                              && (dir > 0 || magrathea_finite(k1[2].v)));
    T k1_v[3];
    for (int j = 0; j < 3; ++j) { k1_v[j] = k1[j].v; }
    std::deque<aad::ad<T>> gl;
    std::deque<aad::ad<T>> hs;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<T[3]> e;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<bool> fs;
    std::deque<bool> fin;
    std::deque<bool> rej;
    std::deque<bool> retry;
    int n = 0;
    if (!bad0) {
        gl.emplace_back();  gl[0] = +g1;
        hs.emplace_back();  hs[0] = +h;
        for (int i = 0; ; ++i) {
            fs.emplace_back();  fs[i] = (dt.v >= T(0) && hs[i].v > dt.v) || (dt.v < T(0) && hs[i].v < dt.v);
            hc.emplace_back();
            if (fs[i]) { hc[i] = +dt; } else { hc[i] = +hs[i]; }
            y1.emplace_back();  e.emplace_back();  d1.emplace_back();  gl.emplace_back();
            T y1_v[3];
            T d1_v[3];
            gl[i + 1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v);
            for (int j = 0; j < 3; ++j) { y1[i][j] = y1_v[j]; d1[i][j] = d1_v[j]; }
            fin.emplace_back();
            fin[i] = magrathea_finite(y1[i][0].v) && magrathea_finite(y1[i][1].v) && magrathea_finite(y1[i][2].v)
                     && magrathea_finite(d1[i][0].v) && magrathea_finite(d1[i][1].v)
                     && (dir > 0 || magrathea_finite(d1[i][2].v));
            tn.emplace_back();  hn.emplace_back();  rej.emplace_back();  retry.emplace_back();
            if (fin[i]) {
                if (fs[i]) { tn[i] = +t1; } else { tn[i] = t0 + hc[i]; }
                const T hv = hc[i].v;
                const T tv = tn[i].v;
                const T yv[3] = {y1[i][0].v, y1[i][1].v, y1[i][2].v};
                hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel);
                rej[i] = (hn[i] < hv);
                retry[i] = rej[i] && aad::abs(hn[i]) < aad::abs(hv) && tv + hn[i] != tv;
            }
            if (retry[i]) { hs.emplace_back();  hs[i + 1] = hn[i]; }
            if (!retry[i]) { n = i + 1; break; }
        }
    }
    if (bad0) {
        for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; dydt_out[j] = +dydt_in[j]; }
        t = +t0;
        h_next = h.v;
        status = badfunc;
        out = +g1;
    } else {
        for (int j = 0; j < 3; ++j) { dydt_out[j] = +d1[n - 1][j]; }
        if (fin[n - 1]) {
            for (int j = 0; j < 3; ++j) { y[j] = +y1[n - 1][j]; }
            t = +tn[n - 1];
            h_next = rej[n - 1] ? hn[n - 1] : (fs[n - 1] ? h.v : hn[n - 1]);
            status = rej[n - 1] ? failure : ok;
        } else {
            for (int j = 0; j < 3; ++j) { y[j] = +y0[j]; }
            t = +t0;
            h_next = h.v;
            status = badfunc;
        }
        out = +gl[n];
    }
    // ---- reverse sweep ----
    if (bad0) {
        adj(out) = +g1;
        adj(t) = +t0;
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +dydt_in[j]; adj(y[j]) = +y0[j]; }
    } else {
        adj(out) = +gl[n];
        if (fin[n - 1]) {
            adj(t) = +tn[n - 1];
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y1[n - 1][j]; }
        } else {
            adj(t) = +t0;
            for (int j = 2; j >= 0; --j) { adj(y[j]) = +y0[j]; }
        }
        for (int j = 2; j >= 0; --j) { adj(dydt_out[j]) = +d1[n - 1][j]; }
    }
    if (!bad0) {
        for (int i = n - 1; i >= 0; --i) {
            if (retry[i]) { adj(hs[i + 1]) = hn[i]; }
            if (fin[i]) {
                if (fs[i]) { adj(tn[i]) = +t1; } else { adj(tn[i]) = t0 + hc[i]; }
            }
            rkf45_step_adj(t0, hc[i], y0, k1, Mtot, gl[i], dir, phase, y1[i], e[i], d1[i], gl[i + 1]);
            if (fs[i]) { adj(hc[i]) = +dt; } else { adj(hc[i]) = +hs[i]; }
        }
        adj(hs[0]) = +h;
        adj(gl[0]) = +g1;
    }
    if (f0) { adj(g1) = +r; } else { adj(g1) = +g0; }
    if (b0) {
        hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r);
    } else {
        for (int j = 2; j >= 0; --j) { adj(k1[j]) = +dydt_in[j]; }
    }
    adj(dt) = t1 - t0;
    adj(g0) = +rho_guess;
}
