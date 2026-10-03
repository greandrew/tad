// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of the Lorenz-63 system, returns z(N dt).
// N is a template trip count, so thin wrappers fix it for the harness macro (which pastes NAME##_adj):
// N = 32 (the default horizon T = 0.8) and N = 1 (the shortest loop). No branches, no kinks: the
// function is a polynomial in all six arguments. Domain: initial state around the attractor
// (x0, y0 in [-10, 10], z0 in [10, 40]) and parameters around the classical values
// (sigma in [8, 12], rho in [24, 32], beta in [2, 3.5]).
// Hand-chosen points: the classical (1, 1, 1; 10, 28, 8/3) start, and the origin (an equilibrium,
// where dz/dz0 = exp(-beta t) to RK4 accuracy and the x, y derivatives vanish).

template <class S>
S lorenz_rk4_n32(S x0, S y0, S z0, S sigma, S rho, S beta) { return lorenz_rk4<32>(x0, y0, z0, sigma, rho, beta); }
template <class T>
void lorenz_rk4_n32_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho,
                        aad::ad<T>& beta, aad::ad<T>& out) {
    lorenz_rk4_adj<32>(x0, y0, z0, sigma, rho, beta, out);
}
template <class S>
S lorenz_rk4_n1(S x0, S y0, S z0, S sigma, S rho, S beta) { return lorenz_rk4<1>(x0, y0, z0, sigma, rho, beta); }
template <class T>
void lorenz_rk4_n1_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho,
                       aad::ad<T>& beta, aad::ad<T>& out) {
    lorenz_rk4_adj<1>(x0, y0, z0, sigma, rho, beta, out);
}

static const aad::verify::spec<6> lorenz_rk4_n32_spec{
    "lorenz_rk4 N=32",
    {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 40.0}, {8.0, 12.0}, {24.0, 32.0}, {2.0, 3.5}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
};
static const aad::verify::spec<6> lorenz_rk4_n1_spec{
    "lorenz_rk4 N=1",
    {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 40.0}, {8.0, 12.0}, {24.0, 32.0}, {2.0, 3.5}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
};

AAD_VERIFY_ADJOINT(lorenz_rk4_n32, lorenz_rk4_n32_spec)
AAD_VERIFY_ADJOINT(lorenz_rk4_n1, lorenz_rk4_n1_spec)
