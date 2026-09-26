// src/adjoint/ba_reproj_adj.hpp — adjoint of src/forward/gradbench/ba_reproj.hpp::ba_reproj (derived via derive-adjoint).
// Array parameters (DESIGN §4): cam[11], X[3] are inputs; err[2] are pure output slots, each written once and never read.
// feat is observation data (R7): it keeps its forward type and position and receives no adjoint.
// cam and X are gathered per observation (camera / point index), so other device threads accumulate into
// the same elements: every use is aad::shared(...) in both sweeps (R9, registry `shared`).
// The rotation locals of the b1 arm are declared ahead of the branch so the mirrored arm can read them;
// on the else path they are neither assigned nor read.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void ba_reproj_adj(aad::ad<T> (&cam)[11], aad::ad<T> (&X)[3], aad::ad<T>& w, const T (&feat)[2],
                          aad::ad<T> (&err)[2]) {
    // TBR: p0, p1, p2 (stmts 1-3) live; theta2 (stmt 4) live; b1 (stmt 5) recorded once from theta2.v, live (R4); theta, c, s, v0, v1, v2, vp (stmts 6-12) assigned only in the b1 arm, read only in its mirror, live; y0, y1, y2 (stmts 13-15 | 16-18) assigned once per arm, live; u0, u1 (stmts 19-20) live; rsq (stmt 21) live; dist (stmt 22) live; err[0], err[1] pure output slots, written once and never read (§4 array parameters), no snapshot
    // ARGS: cam shared-scattered; X shared-scattered; w private; err private
    // ---- forward sweep ----
    aad::ad<T> p0 = aad::shared(X[0]) - aad::shared(cam[3]);
    aad::ad<T> p1 = aad::shared(X[1]) - aad::shared(cam[4]);
    aad::ad<T> p2 = aad::shared(X[2]) - aad::shared(cam[5]);
    aad::ad<T> theta2 = aad::shared(cam[0]) * aad::shared(cam[0]) + aad::shared(cam[1]) * aad::shared(cam[1]) + aad::shared(cam[2]) * aad::shared(cam[2]);
    const bool b1 = (theta2.v > T(0));
    aad::ad<T> theta, c, s, v0, v1, v2, vp;
    aad::ad<T> y0, y1, y2;
    if (b1) {
        theta = aad::sqrt(theta2);
        c  = aad::cos(theta);
        s  = aad::sin(theta);
        v0 = aad::shared(cam[0]) / theta;
        v1 = aad::shared(cam[1]) / theta;
        v2 = aad::shared(cam[2]) / theta;
        vp = v0 * p0 + v1 * p1 + v2 * p2;
        y0 = p0 * c + (v1 * p2 - v2 * p1) * s + v0 * vp * (T(1) - c);
        y1 = p1 * c + (v2 * p0 - v0 * p2) * s + v1 * vp * (T(1) - c);
        y2 = p2 * c + (v0 * p1 - v1 * p0) * s + v2 * vp * (T(1) - c);
    } else {
        y0 = p0 + (aad::shared(cam[1]) * p2 - aad::shared(cam[2]) * p1);
        y1 = p1 + (aad::shared(cam[2]) * p0 - aad::shared(cam[0]) * p2);
        y2 = p2 + (aad::shared(cam[0]) * p1 - aad::shared(cam[1]) * p0);
    }
    aad::ad<T> u0   = y0 / y2;
    aad::ad<T> u1   = y1 / y2;
    aad::ad<T> rsq  = u0 * u0 + u1 * u1;
    aad::ad<T> dist = T(1) + aad::shared(cam[9]) * rsq + aad::shared(cam[10]) * rsq * rsq;
    err[0] = w * (u0 * dist * aad::shared(cam[6]) + aad::shared(cam[7]) - feat[0]);
    err[1] = w * (u1 * dist * aad::shared(cam[6]) + aad::shared(cam[8]) - feat[1]);
    // ---- reverse sweep ----
    adj(err[1]) = w * (u1 * dist * aad::shared(cam[6]) + aad::shared(cam[8]) - feat[1]);
    adj(err[0]) = w * (u0 * dist * aad::shared(cam[6]) + aad::shared(cam[7]) - feat[0]);
    adj(dist) = T(1) + aad::shared(cam[9]) * rsq + aad::shared(cam[10]) * rsq * rsq;
    adj(rsq)  = u0 * u0 + u1 * u1;
    adj(u1)   = y1 / y2;
    adj(u0)   = y0 / y2;
    if (b1) {
        adj(y2) = p2 * c + (v0 * p1 - v1 * p0) * s + v2 * vp * (T(1) - c);
        adj(y1) = p1 * c + (v2 * p0 - v0 * p2) * s + v1 * vp * (T(1) - c);
        adj(y0) = p0 * c + (v1 * p2 - v2 * p1) * s + v0 * vp * (T(1) - c);
        adj(vp) = v0 * p0 + v1 * p1 + v2 * p2;
        adj(v2) = aad::shared(cam[2]) / theta;
        adj(v1) = aad::shared(cam[1]) / theta;
        adj(v0) = aad::shared(cam[0]) / theta;
        adj(s)  = aad::sin(theta);
        adj(c)  = aad::cos(theta);
        adj(theta) = aad::sqrt(theta2);
    } else {
        adj(y2) = p2 + (aad::shared(cam[0]) * p1 - aad::shared(cam[1]) * p0);
        adj(y1) = p1 + (aad::shared(cam[2]) * p0 - aad::shared(cam[0]) * p2);
        adj(y0) = p0 + (aad::shared(cam[1]) * p2 - aad::shared(cam[2]) * p1);
    }
    adj(theta2) = aad::shared(cam[0]) * aad::shared(cam[0]) + aad::shared(cam[1]) * aad::shared(cam[1]) + aad::shared(cam[2]) * aad::shared(cam[2]);
    adj(p2) = aad::shared(X[2]) - aad::shared(cam[5]);
    adj(p1) = aad::shared(X[1]) - aad::shared(cam[4]);
    adj(p0) = aad::shared(X[0]) - aad::shared(cam[3]);
}
