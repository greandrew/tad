// src/adjoint/roe_flux_adj.hpp — adjoint of src/forward/tierB/roe_flux.hpp::roe_flux (derived via derive-adjoint).
// qL[0..2], qR[0..2] are pure-input arrays (ad<T> (&)[3], never assigned); F[0..2] are pure output slots (§4 array
// parameters), each written once and never read. The primitive-variable locals rL … pR are value copies (+x, R8).
// The two Harten-fix branches are recorded once in b1, b2 from .v (R4); s1, s3 are declared ahead of their branch,
// as in the forward source. roe_gamma, roe_eps are the forward's constexpr R7 constants.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void roe_flux_adj(aad::ad<T> (&qL)[3], aad::ad<T> (&qR)[3], aad::ad<T> (&F)[3]) {
    // TBR: roe_gamma (stmt 1) R7 constant; roe_eps (stmt 2) R7 constant; rL (stmt 3) live; uL (stmt 4) live; pL (stmt 5) live; rR (stmt 6) live; uR (stmt 7) live; pR (stmt 8) live; EL (stmt 9) live; ER (stmt 10) live; HL (stmt 11) live; HR (stmt 12) live; wL (stmt 13) live; wR (stmt 14) live; ut (stmt 15) live; Ht (stmt 16) live; ct (stmt 17) live; rt (stmt 18) live; l1 (stmt 19) live; l2 (stmt 20) live; l3 (stmt 21) live; dr (stmt 22) live; du (stmt 23) live; dp (stmt 24) live; a1 (stmt 25) live; a2 (stmt 26) live; a3 (stmt 27) live; delta (stmt 28) live; b1 (stmt 29) recorded once from l1.v, delta.v (R4); s1 (stmt 30) live; s2 (stmt 31) live; b2 (stmt 32) recorded once from l3.v, delta.v (R4); s3 (stmt 33) live; w1 (stmt 34) live; w2 (stmt 35) live; w3 (stmt 36) live; F[0], F[1], F[2] (stmts 37-39) pure output slots, written once and never read (§4 array parameters), no snapshot
    // ARGS: qL private; qR private; F private
    // ---- forward sweep ----
    constexpr double roe_gamma = 1.4;
    constexpr double roe_eps   = 0.2;
    aad::ad<T> rL = +qL[0];
    aad::ad<T> uL = +qL[1];
    aad::ad<T> pL = +qL[2];
    aad::ad<T> rR = +qR[0];
    aad::ad<T> uR = +qR[1];
    aad::ad<T> pR = +qR[2];
    aad::ad<T> EL = pL / T(roe_gamma - 1.0) + T(0.5) * rL * uL * uL;
    aad::ad<T> ER = pR / T(roe_gamma - 1.0) + T(0.5) * rR * uR * uR;
    aad::ad<T> HL = (EL + pL) / rL;
    aad::ad<T> HR = (ER + pR) / rR;
    aad::ad<T> wL = aad::sqrt(rL);
    aad::ad<T> wR = aad::sqrt(rR);
    aad::ad<T> ut = (wL * uL + wR * uR) / (wL + wR);
    aad::ad<T> Ht = (wL * HL + wR * HR) / (wL + wR);
    aad::ad<T> ct = aad::sqrt(T(roe_gamma - 1.0) * (Ht - T(0.5) * ut * ut));
    aad::ad<T> rt = wL * wR;
    aad::ad<T> l1 = ut - ct;
    aad::ad<T> l2 = +ut;
    aad::ad<T> l3 = ut + ct;
    aad::ad<T> dr = rR - rL;
    aad::ad<T> du = uR - uL;
    aad::ad<T> dp = pR - pL;
    aad::ad<T> a1 = (dp - rt * ct * du) / (T(2) * ct * ct);
    aad::ad<T> a2 = dr - dp / (ct * ct);
    aad::ad<T> a3 = (dp + rt * ct * du) / (T(2) * ct * ct);
    aad::ad<T> delta = T(roe_eps) * ct;
    aad::ad<T> s1;
    const bool b1 = (aad::abs(l1.v) >= delta.v);
    if (b1) { s1 = aad::abs(l1); } else { s1 = (l1 * l1 + delta * delta) / (T(2) * delta); }
    aad::ad<T> s2 = aad::abs(l2);
    aad::ad<T> s3;
    const bool b2 = (aad::abs(l3.v) >= delta.v);
    if (b2) { s3 = aad::abs(l3); } else { s3 = (l3 * l3 + delta * delta) / (T(2) * delta); }
    aad::ad<T> w1 = s1 * a1;
    aad::ad<T> w2 = s2 * a2;
    aad::ad<T> w3 = s3 * a3;
    F[0] = T(0.5) * (rL * uL + rR * uR) - T(0.5) * (w1 + w2 + w3);
    F[1] = T(0.5) * (rL * uL * uL + pL + rR * uR * uR + pR)
         - T(0.5) * (w1 * l1 + w2 * l2 + w3 * l3);
    F[2] = T(0.5) * (uL * (EL + pL) + uR * (ER + pR))
         - T(0.5) * (w1 * (Ht - ut * ct) + w2 * T(0.5) * ut * ut + w3 * (Ht + ut * ct));
    // ---- reverse sweep ----
    adj(F[2]) = T(0.5) * (uL * (EL + pL) + uR * (ER + pR))
              - T(0.5) * (w1 * (Ht - ut * ct) + w2 * T(0.5) * ut * ut + w3 * (Ht + ut * ct));
    adj(F[1]) = T(0.5) * (rL * uL * uL + pL + rR * uR * uR + pR)
              - T(0.5) * (w1 * l1 + w2 * l2 + w3 * l3);
    adj(F[0]) = T(0.5) * (rL * uL + rR * uR) - T(0.5) * (w1 + w2 + w3);
    adj(w3) = s3 * a3;
    adj(w2) = s2 * a2;
    adj(w1) = s1 * a1;
    if (b2) { adj(s3) = aad::abs(l3); } else { adj(s3) = (l3 * l3 + delta * delta) / (T(2) * delta); }
    adj(s2) = aad::abs(l2);
    if (b1) { adj(s1) = aad::abs(l1); } else { adj(s1) = (l1 * l1 + delta * delta) / (T(2) * delta); }
    adj(delta) = T(roe_eps) * ct;
    adj(a3) = (dp + rt * ct * du) / (T(2) * ct * ct);
    adj(a2) = dr - dp / (ct * ct);
    adj(a1) = (dp - rt * ct * du) / (T(2) * ct * ct);
    adj(dp) = pR - pL;
    adj(du) = uR - uL;
    adj(dr) = rR - rL;
    adj(l3) = ut + ct;
    adj(l2) = +ut;
    adj(l1) = ut - ct;
    adj(rt) = wL * wR;
    adj(ct) = aad::sqrt(T(roe_gamma - 1.0) * (Ht - T(0.5) * ut * ut));
    adj(Ht) = (wL * HL + wR * HR) / (wL + wR);
    adj(ut) = (wL * uL + wR * uR) / (wL + wR);
    adj(wR) = aad::sqrt(rR);
    adj(wL) = aad::sqrt(rL);
    adj(HR) = (ER + pR) / rR;
    adj(HL) = (EL + pL) / rL;
    adj(ER) = pR / T(roe_gamma - 1.0) + T(0.5) * rR * uR * uR;
    adj(EL) = pL / T(roe_gamma - 1.0) + T(0.5) * rL * uL * uL;
    adj(pR) = +qR[2];
    adj(uR) = +qR[1];
    adj(rR) = +qR[0];
    adj(pL) = +qL[2];
    adj(uL) = +qL[1];
    adj(rL) = +qL[0];
}
