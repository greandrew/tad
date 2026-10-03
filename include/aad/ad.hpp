// aad/ad.hpp — the number type ad<T>, mode tags, assignment proxies ref<T,Mode>, adj() (DESIGN.md §2–§3).
#pragma once
#include <aad/cuda.hpp>
#include <type_traits>

namespace aad {

struct fwd {};
struct rev {};

// Anything assignable to an ad<T>: an eager value() and a propagate(bar) that pushes
// (∂e/∂x_i)·bar into each leaf: the Expr<D> nodes of expr.hpp / ops.hpp / math.hpp.
// ad<T> itself and plain T do not satisfy it, so struct copies and operator=(T) are unaffected.
template <class E>
concept IsExpr = requires(const E& e) {
    e.value();
    e.propagate(e.value());
};

template <class T, class Mode> struct ref;

template <class T>
struct ad {
    T v{};   // value
    T a{};   // adjoint — every ad<T> starts with a == 0 (§3)

    ad() = default;   // defaulted members carry no AAD_HD (nvcc treats them as host+device)

    // ad<T> c = T(2);  — a plain-T declaration (§3). Deliberately implicit.
    AAD_HD constexpr ad(T value) : v(value), a{} {}

    // ad<T> t = e;  — t.v = e.value(), t.a = 0 (§3 "Declarations").
    template <IsExpr E>
    AAD_HD ad(const E& e) : v(e.value()), a{} {}

    // Copy construction / copy assignment from another ad<T> are the implicitly defaulted
    // struct copies: they copy .a as well (§3 "Copies are not assignments", R8).

    // Forward assignment: value only, .a untouched (§3).
    AAD_HD ad& operator=(T value) {
        ref<T, fwd>{*this} = value;
        return *this;
    }
    template <IsExpr E>
    AAD_HD ad& operator=(const E& e) {
        ref<T, fwd>{*this} = e;
        return *this;
    }
};

// y = e;   value right-to-left, y.a untouched.
template <class T>
struct ref<T, fwd> {
    ad<T>& y;
    AAD_HD void operator=(T value) const { y.v = value; }
    template <IsExpr E>
    AAD_HD void operator=(const E& e) const { y.v = e.value(); }
    void operator=(const ad<T>&) const = delete;   // a bare ad<T> RHS is a struct copy, never a forward assignment
};

// adj(y) = e;   read bar → zero y.a → propagate left-to-right; y.v untouched.
template <class T>
struct ref<T, rev> {
    ad<T>& y;
    AAD_HD void operator=(T) const { y.a = T(0); }   // constant RHS: seed consumed, nothing to propagate
    template <IsExpr E>
    AAD_HD void operator=(const E& e) const {
        const T bar = y.a;   // 1. read the incoming adjoint
        y.a = T(0);          // 2. consume it (adjoint of an overwrite)
        if (bar != T(0))     // 3. each leaf: x_i.a += (∂e/∂x_i) * bar; a zero seed pushes nothing, so
            e.propagate(bar);//    discarded work with non-finite partials cannot poison a leaf (§3)
    }
    void operator=(const ad<T>&) const = delete;   // R8: adj(y) = x is not a statement; write adj(y) = +x
};

template <class T>
AAD_HD ref<T, rev> adj(ad<T>& y) { return ref<T, rev>{y}; }
template <class T>
void adj(ad<T>&&) = delete;

static_assert(std::is_trivially_copyable_v<ad<double>> && std::is_standard_layout_v<ad<double>>);
static_assert(std::is_trivially_copyable_v<ad<float>> && std::is_standard_layout_v<ad<float>>);
static_assert(sizeof(ad<double>) == 2 * sizeof(double));
static_assert(!std::is_convertible_v<ad<double>, double>);

}  // namespace aad
