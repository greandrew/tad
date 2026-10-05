// tests/test_math.cpp — DESIGN.md §7 math library: V1 (finite difference) and V2 (dot-product)
// on every v0.1 function in isolation, via the tests/adjoint/verify.hpp drivers, including the
// tie / kink points of abs, min, max, plus direct checks of the branch conventions and the
// constant-exponent pow path. V3 runs too: it is free and checks the node contract.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "adjoint/verify.hpp"

#include <type_traits>

using T = double;
using aad::ad;
using aad::adj;
using aad::dual;
using aad::verify::spec;

// One math function in isolation: forward on double / dual<double> (K = the scalar type in
// scope, for constants), adjoint on ad<double> as a single forward + mirrored reverse statement.
#define AAD_MATH_UNARY(TAG, SPEC, EXPR)                                                            \
    TEST_CASE("V1 math: " #TAG) {                                                                  \
        aad::verify::v1(SPEC, [](auto x) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });         \
    }                                                                                              \
    TEST_CASE("V2 math: " #TAG) {                                                                  \
        aad::verify::v2(SPEC, [](auto x) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });         \
    }                                                                                              \
    TEST_CASE("V3 math: " #TAG) {                                                                  \
        aad::verify::v3(SPEC, [](auto x) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });         \
    }
#define AAD_MATH_BINARY(TAG, SPEC, EXPR)                                                                   \
    TEST_CASE("V1 math: " #TAG) {                                                                          \
        aad::verify::v1(SPEC, [](auto x, auto w) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& w, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });       \
    }                                                                                                      \
    TEST_CASE("V2 math: " #TAG) {                                                                          \
        aad::verify::v2(SPEC, [](auto x, auto w) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& w, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });       \
    }                                                                                                      \
    TEST_CASE("V3 math: " #TAG) {                                                                          \
        aad::verify::v3(SPEC, [](auto x, auto w) { using K = decltype(x); (void)sizeof(K); return EXPR; }, \
                        [](ad<T>& x, ad<T>& w, ad<T>& y) { using K = T; (void)sizeof(K); y = EXPR; adj(y) = EXPR; });       \
    }

namespace {
// Domains respect each function's constraints (log, sqrt, pow, hypot, atan2 branch cut).
// V1 kink points sit >= 10h from the kink (h ~ 6e-6 for |x| <= 1); V2/V3 points sit exactly on it.
const spec<1> sin_spec   {"sin",   {{-2.0, 2.0}}};
const spec<1> cos_spec   {"cos",   {{-2.0, 2.0}}};
const spec<1> tan_spec   {"tan",   {{-1.0, 1.0}}};
const spec<1> exp_spec   {"exp",   {{-2.0, 2.0}}};
const spec<1> log_spec   {"log",   {{0.5, 3.0}}};
const spec<1> log1p_spec {"log1p", {{-0.5, 3.0}}};
const spec<1> log10_spec {"log10", {{0.5, 3.0}}};
const spec<1> expm1_spec {"expm1", {{-2.0, 2.0}}};
const spec<1> sqrt_spec  {"sqrt",  {{0.25, 4.0}}};
const spec<1> cbrt_spec  {"cbrt",  {{0.5, 2.0}}};
const spec<1> abs_spec   {"abs",   {{-2.0, 2.0}}, {{1e-3}, {-1e-3}}, {{0.0}, {1e-3}, {-1e-3}}};
const spec<1> tanh_spec  {"tanh",  {{-2.0, 2.0}}};
const spec<1> sinh_spec  {"sinh",  {{-2.0, 2.0}}};
const spec<1> cosh_spec  {"cosh",  {{-2.0, 2.0}}};
const spec<1> atan_spec  {"atan",  {{-2.0, 2.0}}};
const spec<1> erf_spec   {"erf",   {{-2.0, 2.0}}};
const spec<2> pow_xy_spec{"pow_xy", {{0.5, 2.0}, {-2.0, 2.0}}};
const spec<1> pow_c3_spec {"pow_c3",  {{-2.0, -0.5}}};   // negative base: the constant-exponent path must not touch log(u)
const spec<1> pow_c25_spec{"pow_c25", {{0.5, 2.0}}};
const spec<1> pow_cx_spec {"pow_cx",  {{-2.0, 2.0}}};    // constant base: scalar-left shape
const spec<2> min_spec   {"min",   {{-2.0, 2.0}, {-2.0, 2.0}},
                          {{1.0, 1.001}, {1.0, 0.999}, {-1.0, -0.999}, {-1.0, -1.001}},
                          {{1.0, 1.0}, {0.0, 0.0}, {-1.0, -1.0}, {1.0, 1.001}, {1.0, 0.999}}};
const spec<2> max_spec   {"max",   {{-2.0, 2.0}, {-2.0, 2.0}},
                          {{1.0, 1.001}, {1.0, 0.999}, {-1.0, -0.999}, {-1.0, -1.001}},
                          {{1.0, 1.0}, {0.0, 0.0}, {-1.0, -1.0}, {1.0, 1.001}, {1.0, 0.999}}};
const spec<2> atan2_spec {"atan2", {{-2.0, 2.0}, {0.5, 2.0}}};
const spec<2> hypot_spec {"hypot", {{0.5, 2.0}, {0.5, 2.0}}};
}  // namespace

AAD_MATH_UNARY(sin,   sin_spec,   aad::sin(x))
AAD_MATH_UNARY(cos,   cos_spec,   aad::cos(x))
AAD_MATH_UNARY(tan,   tan_spec,   aad::tan(x))
AAD_MATH_UNARY(exp,   exp_spec,   aad::exp(x))
AAD_MATH_UNARY(log,   log_spec,   aad::log(x))
AAD_MATH_UNARY(log1p, log1p_spec, aad::log1p(x))
AAD_MATH_UNARY(log10, log10_spec, aad::log10(x))
AAD_MATH_UNARY(expm1, expm1_spec, aad::expm1(x))
AAD_MATH_UNARY(sqrt,  sqrt_spec,  aad::sqrt(x))
AAD_MATH_UNARY(cbrt,  cbrt_spec,  aad::cbrt(x))
AAD_MATH_UNARY(abs,   abs_spec,   aad::abs(x))
AAD_MATH_UNARY(tanh,  tanh_spec,  aad::tanh(x))
AAD_MATH_UNARY(sinh,  sinh_spec,  aad::sinh(x))
AAD_MATH_UNARY(cosh,  cosh_spec,  aad::cosh(x))
AAD_MATH_UNARY(atan,  atan_spec,  aad::atan(x))
AAD_MATH_UNARY(erf,   erf_spec,   aad::erf(x))
AAD_MATH_BINARY(pow_xy, pow_xy_spec, aad::pow(x, w))
AAD_MATH_UNARY(pow_c3,  pow_c3_spec,  aad::pow(x, K(3)))
AAD_MATH_UNARY(pow_c25, pow_c25_spec, aad::pow(x, K(2.5)))
AAD_MATH_UNARY(pow_cx,  pow_cx_spec,  aad::pow(K(2), x))
AAD_MATH_BINARY(min,   min_spec,   aad::min(x, w))
AAD_MATH_BINARY(max,   max_spec,   aad::max(x, w))
AAD_MATH_BINARY(atan2, atan2_spec, aad::atan2(x, w))
AAD_MATH_BINARY(hypot, hypot_spec, aad::hypot(x, w))

TEST_CASE("tie and kink conventions: min/max choose the first argument, abs has sign(0) = +1") {
    ad<T> x(1), w(1), y;
    y.a = 1;
    adj(y) = aad::min(x, w);
    CHECK(x.a == 1.0);
    CHECK(w.a == 0.0);
    x.a = 0; w.a = 0; y.a = 1;
    adj(y) = aad::max(x, w);
    CHECK(x.a == 1.0);
    CHECK(w.a == 0.0);
    x.a = 0; w.a = 0; y.a = 1;
    adj(y) = aad::max(w, x);          // first argument is now w
    CHECK(w.a == 1.0);
    CHECK(x.a == 0.0);
    ad<T> z(0), nz(-0.0);
    y.a = 1;
    adj(y) = aad::abs(z);
    CHECK(z.a == 1.0);
    y.a = 1;
    adj(y) = aad::abs(nz);            // -0.0 >= 0 → +1, same select as the value
    CHECK(nz.a == 1.0);
    CHECK(aad::abs(-0.0) == 0.0);
    CHECK(aad::abs(-1.5) == 1.5);
    CHECK(aad::min(1.0, 1.0) == 1.0);
    CHECK(aad::max(2.0, 1.0) == 2.0);
    // dual<T> follows the same branch, so V2 agrees at ties by construction.
    dual<T> a(1, 1), b(1, 2);
    CHECK(aad::min(a, b).d == 1.0);
    CHECK(aad::max(a, b).d == 1.0);
    CHECK(aad::max(b, a).d == 2.0);
    CHECK(aad::abs(dual<T>(0, 1)).d == 1.0);
    CHECK(aad::abs(dual<T>(-1, 1)).d == -1.0);
}

TEST_CASE("pow with a constant exponent never evaluates log(u): negative base is exact") {
    ad<T> x(-2), y;
    y.a = 1;
    adj(y) = aad::pow(x, T(3));       // 3 * (-2)^2 = 12, no NaN from log(-2)
    CHECK(x.a == 12.0);
    CHECK(y.a == 0.0);
    dual<T> d(-2, 1);
    CHECK(aad::pow(d, dual<T>(3)).d == 12.0);   // S(3) in a forward function: tangent 0 → log term skipped
    CHECK(aad::pow(d, 3.0).d == 12.0);
    ad<T> c(2), z;
    z.a = 1;
    adj(z) = aad::pow(T(2), c);       // ∂/∂c 2^c = 2^c log 2
    CHECK(c.a == doctest::Approx(4.0 * aad::log(2.0)));
    CHECK(aad::pow(2.0, dual<T>(2, 1)).d == doctest::Approx(4.0 * aad::log(2.0)));
}

TEST_CASE("three forms per function: T (float and double), dual<T>, expression") {
    static_assert(std::is_same_v<decltype(aad::sin(0.5f)), float>);
    static_assert(std::is_same_v<decltype(aad::sin(0.5)), double>);
    static_assert(std::is_same_v<decltype(aad::pow(2.0f, 3.0f)), float>);
    static_assert(std::is_same_v<decltype(aad::hypot(dual<float>(1), dual<float>(2))), dual<float>>);
    static_assert(std::is_same_v<decltype(aad::sin(dual<T>(1))), dual<T>>);
    ad<float> xf(0.25f), yf;
    yf = aad::sqrt(xf) * 2.0f + aad::exp(xf);
    yf.a = 1.0f;
    adj(yf) = aad::sqrt(xf) * 2.0f + aad::exp(xf);
    CHECK(yf.v == doctest::Approx(1.0f + aad::exp(0.25f)));
    CHECK(xf.a == doctest::Approx(1.0f / 0.5f * 0.5f * 2.0f + aad::exp(0.25f)));
    CHECK(aad::sin(0.5f) == doctest::Approx(aad::sin(0.5)));
    CHECK(aad::erf(0.5) == doctest::Approx(0.5204998778130465));
    CHECK(aad::hypot(3.0, 4.0) == 5.0);
    CHECK(aad::atan2(1.0, 1.0) == doctest::Approx(0.7853981633974483));
}
