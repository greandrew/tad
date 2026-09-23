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

static_assert(std::is_trivially_copyable_v<dual<double>> && std::is_standard_layout_v<dual<double>>);
static_assert(!std::is_convertible_v<dual<double>, double>);

}  // namespace aad
