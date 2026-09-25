// tests/primal/test_libor_pathwise.cpp — libor_pathwise against an O(N^2) reference.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"

#include <vector>

namespace {
// Reference: drift as the double sum over j (no running sum), updates from a copy of the pre-step
// rates, and the swap value in the form 1 - B_end - K * sum(delta B).
double reference(std::vector<double> L, const std::vector<double>& lam, const std::vector<double>& Z, int Nmat) {
    const int N = Nmat + 40;
    const double d = 0.25;
    for (int n = 0; n < Nmat; ++n) {
        const std::vector<double> old = L;
        for (int i = n + 1; i < N; ++i) {
            double S = 0;
            for (int j = n + 1; j <= i; ++j) S += lam[j - n - 1] * d * old[j] / (1 + d * old[j]);
            const double v = lam[i - n - 1];
            L[i] = old[i] * std::exp((v * S - 0.5 * v * v) * d + v * std::sqrt(d) * Z[n]);
        }
    }
    const int len[5] = {4, 8, 20, 28, 40};
    const double K[3] = {0.045, 0.05, 0.055};
    double pay = 0;
    for (int a = 0; a < 5; ++a)
        for (int b = 0; b < 3; ++b) {
            double B = 1, annuity = 0;
            for (int i = Nmat; i < Nmat + len[a]; ++i) { B /= 1 + d * L[i]; annuity += d * B; }
            const double V = 1 - B - K[b] * annuity;
            if (V > 0) pay += V;
        }
    double disc = 1;
    for (int n = 0; n < Nmat; ++n) disc /= 1 + d * L[n];
    return disc * pay;
}

std::vector<double> normals(std::uint64_t seed, int n) {   // Box-Muller from the seeded generator
    std::mt19937_64 g(seed);
    std::vector<double> z(n);
    for (int i = 0; i < n; ++i) {
        const double u1 = 1 - primal::u01(g), u2 = primal::u01(g);
        z[i] = std::sqrt(-2 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <int Nmat>
void check_random(std::uint64_t seed) {
    constexpr int N = Nmat + 40;
    std::mt19937_64 g(seed);
    for (int t = 0; t < 100; ++t) {
        double L0[N], lam[N - 1], Z[Nmat];
        std::vector<double> vL(N), vl(N - 1);
        for (int i = 0; i < N; ++i) vL[i] = L0[i] = primal::uniform(g, 0.02, 0.08);
        for (int i = 0; i < N - 1; ++i) vl[i] = lam[i] = primal::uniform(g, 0.1, 0.3);
        const std::vector<double> vz = normals(seed * 1000 + t, Nmat);
        for (int n = 0; n < Nmat; ++n) Z[n] = vz[n];
        CHECK(primal::close(libor_pathwise<Nmat>(L0, lam, Z), reference(vL, vl, vz, Nmat), 1e-12));
    }
}
}  // namespace

TEST_CASE("libor_pathwise: matches the O(N^2) reference") {
    check_random<4>(1);
    check_random<1>(2);
    check_random<40>(3);
}

TEST_CASE("libor_pathwise: zero volatility has the closed-form payoff") {
    // flat 5 %, no volatility: rates stay at 5 %, the 4.5 % swaptions pay, the 5 % ones sit at zero
    constexpr int Nmat = 4, N = Nmat + 40;
    double L0[N], lam[N - 1], Z[Nmat] = {1.3, -0.4, 2.1, 0.2};
    for (double& x : L0) x = 0.05;
    for (double& x : lam) x = 0;
    const double d = 0.25, r = 1 / (1 + d * 0.05);
    const int len[5] = {4, 8, 20, 28, 40};
    double pay = 0;
    for (int l : len) {
        double annuity = 0;
        for (int i = 1; i <= l; ++i) annuity += d * std::pow(r, i);
        pay += (0.05 - 0.045) * annuity;
    }
    CHECK(primal::close(libor_pathwise<Nmat>(L0, lam, Z), std::pow(r, Nmat) * pay, 1e-13));
}

TEST_CASE("libor_pathwise: the paper's case, dual and float instantiations") {
    constexpr int Nmat = 4, N = Nmat + 40;
    double L0[N], lam[N - 1], Z[Nmat] = {0.5, -1.0, 0.3, 1.2};
    aad::dual<double> L0d[N], lamd[N - 1], Zd[Nmat];
    float L0f[N], lamf[N - 1], Zf[Nmat];
    for (int i = 0; i < N; ++i) { L0[i] = 0.05; L0d[i] = 0.05; L0f[i] = 0.05f; }
    for (int i = 0; i < N - 1; ++i) { lam[i] = 0.2; lamd[i] = 0.2; lamf[i] = 0.2f; }
    for (int n = 0; n < Nmat; ++n) { Zd[n] = Z[n]; Zf[n] = float(Z[n]); }
    const double p = libor_pathwise<Nmat>(L0, lam, Z);
    CHECK(p > 0);
    CHECK(libor_pathwise<Nmat>(L0d, lamd, Zd).v == p);
    CHECK(primal::close(libor_pathwise<Nmat>(L0f, lamf, Zf), p, 1e-5));
}
