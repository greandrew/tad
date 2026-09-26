// tests/primal/test_roe_flux.cpp — roe_flux against an independent reference in conserved variables.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/roe_flux.hpp"

#include <array>

namespace {
using V3 = std::array<double, 3>;
constexpr double g = 1.4;

V3 phys(const V3& q) {   // physical flux from primitive (rho, u, p)
    const double E = q[2] / (g - 1) + 0.5 * q[0] * q[1] * q[1];
    return {q[0] * q[1], q[0] * q[1] * q[1] + q[2], q[1] * (E + q[2])};
}

// Reference: conserved jumps dU projected on the left eigenvectors (Toro's formulas), flux written as
// F = f(qL) + sum_k (lambda_k - s_k)/2 * alpha_k r_k (equal to the central form by Roe's property).
struct roe_ref {
    V3 F, lam, alpha;
    std::array<V3, 3> r;
};
roe_ref reference(const V3& qL, const V3& qR) {
    const double EL = qL[2] / (g - 1) + 0.5 * qL[0] * qL[1] * qL[1];
    const double ER = qR[2] / (g - 1) + 0.5 * qR[0] * qR[1] * qR[1];
    const double HL = (EL + qL[2]) / qL[0], HR = (ER + qR[2]) / qR[0];
    const double wl = std::sqrt(qL[0]), wr = std::sqrt(qR[0]);
    const double u = (wl * qL[1] + wr * qR[1]) / (wl + wr);
    const double H = (wl * HL + wr * HR) / (wl + wr);
    const double c = std::sqrt((g - 1) * (H - 0.5 * u * u));
    const V3 dU = {qR[0] - qL[0], qR[0] * qR[1] - qL[0] * qL[1], ER - EL};
    roe_ref o{};
    o.alpha[1] = (g - 1) / (c * c) * (dU[0] * (H - u * u) + u * dU[1] - dU[2]);
    o.alpha[0] = (dU[0] * (u + c) - dU[1] - c * o.alpha[1]) / (2 * c);
    o.alpha[2] = dU[0] - (o.alpha[0] + o.alpha[1]);
    o.lam = {u - c, u, u + c};
    o.r = {V3{1, u - c, H - u * c}, V3{1, u, 0.5 * u * u}, V3{1, u + c, H + u * c}};
    const double delta = 0.2 * c;
    const V3 fl = phys(qL);
    o.F = fl;
    for (int k = 0; k < 3; ++k) {
        const double a = std::fabs(o.lam[k]);
        const double s = (k == 1 || a >= delta) ? a : (a * a + delta * delta) / (2 * delta);
        for (int m = 0; m < 3; ++m) o.F[m] += 0.5 * (o.lam[k] - s) * o.alpha[k] * o.r[k][m];
    }
    return o;
}
V3 run(const V3& qL, const V3& qR) {
    double l[3] = {qL[0], qL[1], qL[2]}, r[3] = {qR[0], qR[1], qR[2]}, F[3];
    roe_flux(l, r, F);
    return {F[0], F[1], F[2]};
}
}  // namespace

TEST_CASE("roe_flux: matches the conserved-variable reference") {
    std::mt19937_64 gen(20260925);
    for (int t = 0; t < 2000; ++t) {
        const V3 qL = {primal::uniform(gen, 0.2, 2), primal::uniform(gen, -1.5, 1.5), primal::uniform(gen, 0.2, 2)};
        const V3 qR = {primal::uniform(gen, 0.2, 2), primal::uniform(gen, -1.5, 1.5), primal::uniform(gen, 0.2, 2)};
        const V3 F = run(qL, qR), R = reference(qL, qR).F;
        for (int m = 0; m < 3; ++m) CHECK(primal::close(F[m], R[m], 1e-12));
    }
}

TEST_CASE("roe_flux: consistency, Roe property, mirror symmetry") {
    std::mt19937_64 gen(7);
    for (int t = 0; t < 500; ++t) {
        const V3 qL = {primal::uniform(gen, 0.2, 2), primal::uniform(gen, -1.5, 1.5), primal::uniform(gen, 0.2, 2)};
        const V3 qR = {primal::uniform(gen, 0.2, 2), primal::uniform(gen, -1.5, 1.5), primal::uniform(gen, 0.2, 2)};
        const V3 Fqq = run(qL, qL), fq = phys(qL);
        for (int m = 0; m < 3; ++m) CHECK(primal::close(Fqq[m], fq[m], 1e-13));
        const roe_ref o = reference(qL, qR);   // sum_k lambda_k alpha_k r_k = f(qR) - f(qL)
        const V3 fl = phys(qL), fr = phys(qR);
        for (int m = 0; m < 3; ++m) {
            double s = 0;
            for (int k = 0; k < 3; ++k) s += o.lam[k] * o.alpha[k] * o.r[k][m];
            CHECK(primal::close(s, fr[m] - fl[m], 1e-12));
        }
        const V3 F = run(qL, qR), Fm = run({qR[0], -qR[1], qR[2]}, {qL[0], -qL[1], qL[2]});
        CHECK(primal::close(Fm[0], -F[0], 1e-13));
        CHECK(primal::close(Fm[1], F[1], 1e-13));
        CHECK(primal::close(Fm[2], -F[2], 1e-13));
    }
}

TEST_CASE("roe_flux: dual and float instantiations") {
    const V3 qL = {1, 0.3, 1}, qR = {0.125, 0.1, 0.1};
    aad::dual<double> l[3] = {qL[0], qL[1], qL[2]}, r[3] = {qR[0], qR[1], qR[2]}, F[3];
    roe_flux(l, r, F);
    const V3 Fd = run(qL, qR);
    for (int m = 0; m < 3; ++m) CHECK(F[m].v == Fd[m]);
    float lf[3] = {1, 0.3f, 1}, rf[3] = {0.125f, 0.1f, 0.1f}, Ff[3];
    roe_flux(lf, rf, Ff);
    for (int m = 0; m < 3; ++m) CHECK(primal::close(Ff[m], Fd[m], 1e-5));
}
