// aad/math.hpp — the v0.1 math library (DESIGN.md §7). Every function exists in three forms:
//   T        — float/double; std:: on host, CUDA device math under __CUDA_ARCH__ (the only place
//              math is routed by __CUDA_ARCH__, §8); long double on host only (verification references)
//   dual<T>  — forward-mode tangent, verification only (V2)
//   node     — expression forms: on an ad<T>& leaf and on any node
// The partial of every op table below is documented next to it and, normatively, in
// .claude/skills/aad-semantics/references/partials.md. The dual overloads reuse the same op tables,
// so the partial exists in exactly one place.
//
// Section order is load-bearing: the op tables and dual overloads call the qualified aad:: scalar
// overloads, which must already be declared.
#pragma once
#include <aad/ad.hpp>
#include <aad/expr.hpp>
#include <aad/ops.hpp>
#include <aad/dual.hpp>
#include <cmath>
#include <concepts>
#include <type_traits>

namespace aad {

namespace detail {
template <class T>
concept device_float = std::same_as<T, float> || std::same_as<T, double>;   // long double has no device form
// The scalar forms: float and double everywhere; long double on host only, where the verification
// drivers use it as the reference of V1 (DESIGN.md §7, §9). Never instantiated in device code.
#if defined(__CUDA_ARCH__)
template <class T>
concept scalar_float = device_float<T>;
#else
template <class T>
concept scalar_float = device_float<T> || std::same_as<T, long double>;
#endif
}

// ---- 1. scalar overloads ---------------------------------------------------------------------
#if defined(__CUDA_ARCH__)
#  define AAD_SCALAR_UNARY(NAME, DEVD, DEVF)                                       \
    template <detail::device_float T>                                              \
    AAD_HD T NAME(T x) {                                                           \
        if constexpr (std::is_same_v<T, float>) return ::DEVF(x); else return ::DEVD(x); \
    }
#  define AAD_SCALAR_BINARY(NAME, DEVD, DEVF)                                      \
    template <detail::device_float T>                                              \
    AAD_HD T NAME(T a, T b) {                                                      \
        if constexpr (std::is_same_v<T, float>) return ::DEVF(a, b); else return ::DEVD(a, b); \
    }
#else
#  define AAD_SCALAR_UNARY(NAME, DEVD, DEVF) \
    template <detail::scalar_float T>        \
    AAD_HD T NAME(T x) { return std::NAME(x); }
#  define AAD_SCALAR_BINARY(NAME, DEVD, DEVF) \
    template <detail::scalar_float T>         \
    AAD_HD T NAME(T a, T b) { return std::NAME(a, b); }
#endif

AAD_SCALAR_UNARY(sin,   sin,   sinf)
AAD_SCALAR_UNARY(cos,   cos,   cosf)
AAD_SCALAR_UNARY(tan,   tan,   tanf)
AAD_SCALAR_UNARY(exp,   exp,   expf)
AAD_SCALAR_UNARY(log,   log,   logf)
AAD_SCALAR_UNARY(log1p, log1p, log1pf)
AAD_SCALAR_UNARY(log10, log10, log10f)
AAD_SCALAR_UNARY(expm1, expm1, expm1f)
AAD_SCALAR_UNARY(sqrt,  sqrt,  sqrtf)
AAD_SCALAR_UNARY(cbrt,  cbrt,  cbrtf)
AAD_SCALAR_UNARY(tanh,  tanh,  tanhf)
AAD_SCALAR_UNARY(sinh,  sinh,  sinhf)
AAD_SCALAR_UNARY(cosh,  cosh,  coshf)
AAD_SCALAR_UNARY(atan,  atan,  atanf)
AAD_SCALAR_UNARY(erf,   erf,   erff)
AAD_SCALAR_BINARY(pow,   pow,   powf)
AAD_SCALAR_BINARY(atan2, atan2, atan2f)
AAD_SCALAR_BINARY(hypot, hypot, hypotf)
#undef AAD_SCALAR_UNARY
#undef AAD_SCALAR_BINARY

// Piecewise functions are plain selects in every form, so host and device agree bitwise and the
// conventions are literal: sign(0) = +1; ties choose the first argument (§7, R4).
template <detail::scalar_float T> AAD_HD constexpr T abs(T x) { return x >= T(0) ? x : -x; }
template <detail::scalar_float T> AAD_HD constexpr T min(T a, T b) { return a <= b ? a : b; }
template <detail::scalar_float T> AAD_HD constexpr T max(T a, T b) { return a >= b ? a : b; }

// ---- 2. op tables: value(...) and the partial at the forward values (v = cached value) --------
namespace detail {

template <class T> constexpr T two_over_sqrt_pi = T(1.1283791670955125739L);   // 2/√π
template <class T> constexpr T ln_10 = T(2.3025850929940456840L);              // ln 10

struct op_sin   { template <class T> static AAD_HD T value(T a) { return aad::sin(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return aad::cos(a); } };          // cos u
struct op_cos   { template <class T> static AAD_HD T value(T a) { return aad::cos(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return -aad::sin(a); } };         // −sin u
struct op_tan   { template <class T> static AAD_HD T value(T a) { return aad::tan(a); }
                  template <class T> static AAD_HD T d(T, T v)   { return T(1) + v * v; } };         // 1 + tan²u = 1 + v²
struct op_exp   { template <class T> static AAD_HD T value(T a) { return aad::exp(a); }
                  template <class T> static AAD_HD T d(T, T v)   { return v; } };                    // exp u = v
struct op_log   { template <class T> static AAD_HD T value(T a) { return aad::log(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return T(1) / a; } };             // 1/u
struct op_log1p { template <class T> static AAD_HD T value(T a) { return aad::log1p(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return T(1) / (T(1) + a); } };    // 1/(1+u)
struct op_log10 { template <class T> static AAD_HD T value(T a) { return aad::log10(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return T(1) / (a * ln_10<T>); } }; // 1/(u·ln 10)
// expm1: exp u, not v + 1 — that rebuilds exp u by cancellation as v → −1, so its result is a multiple of 2^−53:
// relative error 1e−13 at u = −10, 2e−8 at u = −20, 30 % at u = −37, and 0 for u ≤ −38.
struct op_expm1 { template <class T> static AAD_HD T value(T a) { return aad::expm1(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return aad::exp(a); } };          // exp u
struct op_sqrt  { template <class T> static AAD_HD T value(T a) { return aad::sqrt(a); }
                  template <class T> static AAD_HD T d(T, T v)   { return T(1) / (T(2) * v); } };    // 1/(2·sqrt u) = 1/(2v); v == 0 → inf
struct op_cbrt  { template <class T> static AAD_HD T value(T a) { return aad::cbrt(a); }
                  template <class T> static AAD_HD T d(T, T v)   { return T(1) / (T(3) * v * v); } }; // 1/(3·cbrt²u) = 1/(3v²)
struct op_abs   { template <class T> static AAD_HD constexpr T value(T a) { return aad::abs(a); }
                  template <class T> static AAD_HD constexpr T d(T a, T) { return a >= T(0) ? T(1) : T(-1); } }; // sign(u), sign(0) = +1
// tanh: sech²u, not 1 − v² — that cancels as v → ±1 (relative error 3e−13 at |u| = 5, 2e−4 at |u| = 15, 0 for |u| ≳ 19.1).
// sech u = 1/cosh u is formed first and squared, so no intermediate overflows: the partial is 0 only for |u| ≳ 373.5,
// where the true 4·e^(−2|u|) is below half the smallest subnormal. 1/(cosh u · cosh u) would be 0 from |u| ≈ 355.3
// (cosh² overflows) although the true value there is a non-zero subnormal.
struct op_tanh  { template <class T> static AAD_HD T value(T a) { return aad::tanh(a); }
                  template <class T> static AAD_HD T d(T a, T)   { const T s = T(1) / aad::cosh(a); return s * s; } }; // sech²u
struct op_sinh  { template <class T> static AAD_HD T value(T a) { return aad::sinh(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return aad::cosh(a); } };         // cosh u
struct op_cosh  { template <class T> static AAD_HD T value(T a) { return aad::cosh(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return aad::sinh(a); } };         // sinh u
struct op_atan  { template <class T> static AAD_HD T value(T a) { return aad::atan(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return T(1) / (T(1) + a * a); } }; // 1/(1+u²)
struct op_erf   { template <class T> static AAD_HD T value(T a) { return aad::erf(a); }
                  template <class T> static AAD_HD T d(T a, T)   { return two_over_sqrt_pi<T> * aad::exp(-a * a); } }; // (2/√π)·exp(−u²)

struct op_pow {   // ∂/∂u = w·u^(w−1); ∂/∂w = u^w·log u = v·log u (never evaluated for a constant w)
    template <class T> static AAD_HD T value(T a, T b)   { return aad::pow(a, b); }
    template <class T> static AAD_HD T dl(T a, T b, T)   { return b * aad::pow(a, b - T(1)); }
    template <class T> static AAD_HD T dr(T a, T, T v)   { return v * aad::log(a); }
};
struct op_min {   // u ≤ w ? (1, 0) : (0, 1); tie → first argument
    template <class T> static AAD_HD constexpr T value(T a, T b) { return aad::min(a, b); }
    template <class T> static AAD_HD constexpr T dl(T a, T b, T) { return a <= b ? T(1) : T(0); }
    template <class T> static AAD_HD constexpr T dr(T a, T b, T) { return a <= b ? T(0) : T(1); }
};
struct op_max {   // u ≥ w ? (1, 0) : (0, 1); tie → first argument
    template <class T> static AAD_HD constexpr T value(T a, T b) { return aad::max(a, b); }
    template <class T> static AAD_HD constexpr T dl(T a, T b, T) { return a >= b ? T(1) : T(0); }
    template <class T> static AAD_HD constexpr T dr(T a, T b, T) { return a >= b ? T(0) : T(1); }
};
struct op_atan2 {   // u = y, w = x: ∂/∂u = w/(u²+w²), ∂/∂w = −u/(u²+w²)
    template <class T> static AAD_HD T value(T a, T b) { return aad::atan2(a, b); }
    template <class T> static AAD_HD T dl(T a, T b, T) { return b / (a * a + b * b); }
    template <class T> static AAD_HD T dr(T a, T b, T) { return -a / (a * a + b * b); }
};
struct op_hypot {   // ∂/∂u = u/v, ∂/∂w = w/v with v = hypot(u, w); v == 0 → 0/0 = NaN
    template <class T> static AAD_HD T value(T a, T b) { return aad::hypot(a, b); }
    template <class T> static AAD_HD T dl(T a, T, T v)  { return a / v; }
    template <class T> static AAD_HD T dr(T, T b, T v)  { return b / v; }
};

}  // namespace detail

// ---- 3. dual<T> overloads (verification only): the tangent uses the same op-table partials ----
#define AAD_DUAL_UNARY(NAME, OP)                                                          \
    template <class T>                                                                    \
    AAD_HD dual<T> NAME(const dual<T>& x) {                                               \
        const T v = OP::value(x.v);                                                       \
        return {v, OP::d(x.v, v) * x.d};                                                  \
    }
// A plain-T operand (S(2) in a forward function is already dual; these cover pow(x, 2.0) style).
#define AAD_DUAL_BINARY(NAME, OP)                                                         \
    template <class T>                                                                    \
    AAD_HD dual<T> NAME(const dual<T>& a, const dual<T>& b) {                             \
        const T v = OP::value(a.v, b.v);                                                  \
        T d = OP::dl(a.v, b.v, v) * a.d;                                                  \
        if (b.d != T(0)) d += OP::dr(a.v, b.v, v) * b.d;   /* pow(x, S(2)), x < 0: no NaN·0 */ \
        return {v, d};                                                                    \
    }                                                                                     \
    template <class T>                                                                    \
    AAD_HD dual<T> NAME(const dual<T>& a, std::type_identity_t<T> c) {                    \
        const T v = OP::value(a.v, c);                                                    \
        return {v, OP::dl(a.v, c, v) * a.d};                                              \
    }                                                                                     \
    template <class T>                                                                    \
    AAD_HD dual<T> NAME(std::type_identity_t<T> c, const dual<T>& b) {                    \
        const T v = OP::value(c, b.v);                                                    \
        return {v, OP::dr(c, b.v, v) * b.d};                                              \
    }

AAD_DUAL_UNARY(sin,   detail::op_sin)
AAD_DUAL_UNARY(cos,   detail::op_cos)
AAD_DUAL_UNARY(tan,   detail::op_tan)
AAD_DUAL_UNARY(exp,   detail::op_exp)
AAD_DUAL_UNARY(log,   detail::op_log)
AAD_DUAL_UNARY(log1p, detail::op_log1p)
AAD_DUAL_UNARY(log10, detail::op_log10)
AAD_DUAL_UNARY(expm1, detail::op_expm1)
AAD_DUAL_UNARY(sqrt,  detail::op_sqrt)
AAD_DUAL_UNARY(cbrt,  detail::op_cbrt)
AAD_DUAL_UNARY(abs,   detail::op_abs)
AAD_DUAL_UNARY(tanh,  detail::op_tanh)
AAD_DUAL_UNARY(sinh,  detail::op_sinh)
AAD_DUAL_UNARY(cosh,  detail::op_cosh)
AAD_DUAL_UNARY(atan,  detail::op_atan)
AAD_DUAL_UNARY(erf,   detail::op_erf)
AAD_DUAL_BINARY(pow,   detail::op_pow)
AAD_DUAL_BINARY(min,   detail::op_min)
AAD_DUAL_BINARY(max,   detail::op_max)
AAD_DUAL_BINARY(atan2, detail::op_atan2)
AAD_DUAL_BINARY(hypot, detail::op_hypot)
#undef AAD_DUAL_UNARY
#undef AAD_DUAL_BINARY

// ---- 4. expression overloads: an ad<T>& leaf or any node; an rvalue ad<T> is rejected --------
#define AAD_UNARY_EXPR(NAME, OP)                                                                    \
    template <IsExpr E>                                                                             \
    AAD_HD unary<E, OP> NAME(const E& e) { return unary<E, OP>{e}; }                                \
    template <class T>                                                                              \
    AAD_HD unary<ad<T>&, OP> NAME(ad<T>& x) { return unary<ad<T>&, OP>{x}; }                        \
    template <class T> void NAME(ad<T>&&) = delete;

AAD_UNARY_EXPR(sin,   detail::op_sin)
AAD_UNARY_EXPR(cos,   detail::op_cos)
AAD_UNARY_EXPR(tan,   detail::op_tan)
AAD_UNARY_EXPR(exp,   detail::op_exp)
AAD_UNARY_EXPR(log,   detail::op_log)
AAD_UNARY_EXPR(log1p, detail::op_log1p)
AAD_UNARY_EXPR(log10, detail::op_log10)
AAD_UNARY_EXPR(expm1, detail::op_expm1)
AAD_UNARY_EXPR(sqrt,  detail::op_sqrt)
AAD_UNARY_EXPR(cbrt,  detail::op_cbrt)
AAD_UNARY_EXPR(abs,   detail::op_abs)
AAD_UNARY_EXPR(tanh,  detail::op_tanh)
AAD_UNARY_EXPR(sinh,  detail::op_sinh)
AAD_UNARY_EXPR(cosh,  detail::op_cosh)
AAD_UNARY_EXPR(atan,  detail::op_atan)
AAD_UNARY_EXPR(erf,   detail::op_erf)
#undef AAD_UNARY_EXPR

// Binary: the same eight shapes as the arithmetic operators (ops.hpp). pow(x, c) is the shape
// with a scalar right child, whose partial is never evaluated (expr.hpp binary::propagate).
AAD_BINARY_EXPR(pow,   detail::op_pow)
AAD_BINARY_EXPR(min,   detail::op_min)
AAD_BINARY_EXPR(max,   detail::op_max)
AAD_BINARY_EXPR(atan2, detail::op_atan2)
AAD_BINARY_EXPR(hypot, detail::op_hypot)
#undef AAD_BINARY_EXPR

}  // namespace aad
