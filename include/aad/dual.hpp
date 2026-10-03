// aad/dual.hpp — forward-mode tangent type, verification only (DESIGN.md §2, §6, §9 V2).
#pragma once
#include <aad/cuda.hpp>
#include <type_traits>

namespace aad {

template <class T>
struct dual {
    T v{};   // value
    T d{};   // tangent

    dual() = default;
    AAD_HD constexpr dual(T value) : v(value), d{} {}   // S(2) in a forward function; implicit on purpose
    AAD_HD constexpr dual(T value, T tangent) : v(value), d(tangent) {}

    // Hidden friends are non-templates, so a plain T operand converts through dual(T):
    // d*2.0, 2.0*d, d > 0.0 all work. Free templates would not (deduction ignores conversions).
    friend AAD_HD constexpr dual operator+(const dual& a, const dual& b) { return {a.v + b.v, a.d + b.d}; }
    friend AAD_HD constexpr dual operator-(const dual& a, const dual& b) { return {a.v - b.v, a.d - b.d}; }
    friend AAD_HD constexpr dual operator*(const dual& a, const dual& b) { return {a.v * b.v, a.d * b.v + a.v * b.d}; }
    friend AAD_HD constexpr dual operator/(const dual& a, const dual& b) {
        const T q = a.v / b.v;
        return {q, (a.d - q * b.d) / b.v};
    }
    friend AAD_HD constexpr dual operator-(const dual& a) { return {-a.v, -a.d}; }
    friend AAD_HD constexpr dual operator+(const dual& a) { return a; }

    // Comparisons on .v so forward functions with branches instantiate on dual<T> (§6).
    friend AAD_HD constexpr bool operator< (const dual& a, const dual& b) { return a.v <  b.v; }
    friend AAD_HD constexpr bool operator<=(const dual& a, const dual& b) { return a.v <= b.v; }
    friend AAD_HD constexpr bool operator> (const dual& a, const dual& b) { return a.v >  b.v; }
    friend AAD_HD constexpr bool operator>=(const dual& a, const dual& b) { return a.v >= b.v; }
    friend AAD_HD constexpr bool operator==(const dual& a, const dual& b) { return a.v == b.v; }
    friend AAD_HD constexpr bool operator!=(const dual& a, const dual& b) { return a.v != b.v; }
};

// A forward function's non-differentiated output (DESIGN.md §4, R7): declared scalar_t<S>& and assigned
// from aad::value(...), so on dual<T> it carries the value and no tangent; its adjoint is a plain T&.
template <class S> struct scalar_of { using type = S; };
template <class T> struct scalar_of<dual<T>> { using type = T; };
template <class S> using scalar_t = typename scalar_of<S>::type;

template <class T>
AAD_HD constexpr T value(const dual<T>& x) { return x.v; }
template <class T>
    requires std::is_floating_point_v<T>
AAD_HD constexpr T value(T x) { return x; }

static_assert(std::is_trivially_copyable_v<dual<double>> && std::is_standard_layout_v<dual<double>>);
static_assert(!std::is_convertible_v<dual<double>, double>);

}  // namespace aad
