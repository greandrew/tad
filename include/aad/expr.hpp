// aad/expr.hpp — expression nodes (DESIGN.md §6): Expr<D> CRTP base, the child storage policy,
// binary / unary / pos / shared_leaf nodes with eager cached values, and the arithmetic op tables.
// Operators that build these nodes live in ops.hpp; math functions and their op tables in math.hpp.
#pragma once
#include <aad/ad.hpp>
#include <concepts>
#include <type_traits>

namespace aad {

// CRTP base, no data. Every node derives from Expr<node>.
template <class D>
struct Expr {
    AAD_HD constexpr const D& self() const { return static_cast<const D&>(*this); }
};

namespace detail {

template <class X> struct is_ad : std::false_type {};
template <class T> struct is_ad<ad<T>> : std::true_type {};

// A node child is exactly one of:
//   ad<T>&      — an lvalue leaf, stored by reference (non-const: propagate writes .a)
//   node        — a non-reference type derived from Expr<node>, stored by value
//   arithmetic  — a scalar constant, stored by value
// Anything else (ad<T>&&, const ad<T>&, node&, ...) is a substitution failure, so a node holding a
// reference to a temporary cannot even be named (tests/test_core.cpp "compile-time contract").
template <class X>
concept leaf_ref = std::is_lvalue_reference_v<X> && is_ad<std::remove_reference_t<X>>::value &&
                   !std::is_const_v<std::remove_reference_t<X>>;
template <class X>
concept node_val = !std::is_reference_v<X> && std::derived_from<X, Expr<X>>;
template <class X>
concept scalar_val = !std::is_reference_v<X> && std::is_arithmetic_v<X>;
template <class X>
concept child = leaf_ref<X> || node_val<X> || scalar_val<X>;

// The scalar type a child carries: T for ad<T>& and nodes, void for a scalar constant.
template <class X> struct scalar_of { using type = void; };
template <class T> struct scalar_of<ad<T>&> { using type = T; };
template <node_val X> struct scalar_of<X> { using type = typename X::value_type; };
template <class X> using scalar_t = typename scalar_of<X>::type;

// The scalar type of a two-child node: the first non-void one; both must agree when both are set.
template <class L, class R>
struct scalar_of2 {
    using type = std::conditional_t<std::is_void_v<scalar_t<L>>, scalar_t<R>, scalar_t<L>>;
};
template <class L, class R>
concept compatible_children = child<L> && child<R> && (!scalar_val<L> || !scalar_val<R>) &&
    (std::is_void_v<scalar_t<L>> || std::is_void_v<scalar_t<R>> || std::same_as<scalar_t<L>, scalar_t<R>>);

// Child access. val: current value. push: x_i.a += bar (leaf), e.propagate(bar) (node), nothing (scalar).
template <class T> AAD_HD constexpr T val(const ad<T>& x) { return x.v; }
template <class T> AAD_HD constexpr void push(ad<T>& x, T bar) { x.a += bar; }
template <node_val E> AAD_HD constexpr typename E::value_type val(const E& e) { return e.value(); }
template <node_val E> AAD_HD constexpr void push(const E& e, typename E::value_type bar) { e.propagate(bar); }
template <scalar_val C> AAD_HD constexpr C val(C c) { return c; }
template <scalar_val C, class T> AAD_HD constexpr void push(C, T) {}

// Arithmetic op tables: value(a, b), dl(a, b, v), dr(a, b, v) with v = value(a, b) (cached).
// Partials as in .claude/skills/aad-semantics/references/partials.md.
struct op_add {   // ∂/∂u = 1, ∂/∂w = 1
    template <class T> static AAD_HD constexpr T value(T a, T b) { return a + b; }
    template <class T> static AAD_HD constexpr T dl(T, T, T) { return T(1); }
    template <class T> static AAD_HD constexpr T dr(T, T, T) { return T(1); }
};
struct op_sub {   // ∂/∂u = 1, ∂/∂w = −1
    template <class T> static AAD_HD constexpr T value(T a, T b) { return a - b; }
    template <class T> static AAD_HD constexpr T dl(T, T, T) { return T(1); }
    template <class T> static AAD_HD constexpr T dr(T, T, T) { return T(-1); }
};
struct op_mul {   // ∂/∂u = w, ∂/∂w = u
    template <class T> static AAD_HD constexpr T value(T a, T b) { return a * b; }
    template <class T> static AAD_HD constexpr T dl(T, T b, T) { return b; }
    template <class T> static AAD_HD constexpr T dr(T a, T, T) { return a; }
};
struct op_div {   // ∂/∂u = 1/w, ∂/∂w = −u/w² = −v/w
    template <class T> static AAD_HD constexpr T value(T a, T b) { return a / b; }
    template <class T> static AAD_HD constexpr T dl(T, T b, T) { return T(1) / b; }
    template <class T> static AAD_HD constexpr T dr(T, T b, T v) { return -v / b; }
    // The adjoints as quotients, ū = ȳ/w and w̄ = −v·(ȳ/w): 1/w is never formed on its own, so they are
    // representable wherever the products are (a subnormal w makes 1/w overflow while ȳ/w is finite).
    template <class T> static AAD_HD constexpr T bar_l(T, T b, T, T bar) { return bar / b; }
    template <class T> static AAD_HD constexpr T bar_r(T, T b, T v, T bar) { return -v * (bar / b); }
};
struct op_neg {   // ∂/∂u = −1
    template <class T> static AAD_HD constexpr T value(T a) { return -a; }
    template <class T> static AAD_HD constexpr T d(T, T) { return T(-1); }
};

}  // namespace detail

// Binary node. L, R are ad<T>& (reference member), a node type or T (value members): the §6
// storage policy is carried by the template arguments the operators choose. v is eager.
template <class L, class R, class Op>
    requires detail::compatible_children<L, R>
struct binary : Expr<binary<L, R, Op>> {
    using value_type = typename detail::scalar_of2<L, R>::type;
    using T = value_type;
    L l;
    R r;
    T v;

    AAD_HD constexpr binary(L l_, R r_) : l(l_), r(r_), v(Op::value(detail::val(l_), detail::val(r_))) {}

    AAD_HD constexpr T value() const { return v; }

    // Left-to-right (§3). A scalar child has no adjoint, so its partial is never even evaluated
    // (pow(x, c) never computes log u; pow(c, x) never computes c·u^(c−1)).
    AAD_HD constexpr void propagate(T bar) const {
        const T lv = detail::val(l);
        const T rv = detail::val(r);
        // An op with bar_l/bar_r forms each child's adjoint from ȳ directly instead of partial × ȳ.
        if constexpr (!detail::scalar_val<L>) {
            if constexpr (requires { Op::bar_l(lv, rv, v, bar); }) detail::push(l, Op::bar_l(lv, rv, v, bar));
            else detail::push(l, Op::dl(lv, rv, v) * bar);
        }
        if constexpr (!detail::scalar_val<R>) {
            if constexpr (requires { Op::bar_r(lv, rv, v, bar); }) detail::push(r, Op::bar_r(lv, rv, v, bar));
            else detail::push(r, Op::dr(lv, rv, v) * bar);
        }
    }
};

// Unary node: value(a), d(a, v).
template <class X, class Op>
    requires (detail::leaf_ref<X> || detail::node_val<X>)
struct unary : Expr<unary<X, Op>> {
    using value_type = detail::scalar_t<X>;
    using T = value_type;
    X x;
    T v;

    AAD_HD constexpr explicit unary(X x_) : x(x_), v(Op::value(detail::val(x_))) {}

    AAD_HD constexpr T value() const { return v; }
    AAD_HD constexpr void propagate(T bar) const { detail::push(x, Op::d(detail::val(x), v) * bar); }
};

// Identity node `+x` (§3, R8): value x.v, propagate forwards bar unchanged. The only value copy.
template <class X>
    requires (detail::leaf_ref<X> || detail::node_val<X>)
struct pos : Expr<pos<X>> {
    using value_type = detail::scalar_t<X>;
    using T = value_type;
    X x;

    AAD_HD constexpr explicit pos(X x_) : x(x_) {}

    AAD_HD constexpr T value() const { return detail::val(x); }
    AAD_HD constexpr void propagate(T bar) const { detail::push(x, bar); }
};

// Shared leaf (§3, §8, R9): the only way to accumulate into a leaf another device thread may touch.
template <class T>
struct shared_leaf : Expr<shared_leaf<T>> {
    using value_type = T;
    ad<T>& x;

    AAD_HD constexpr explicit shared_leaf(ad<T>& x_) : x(x_) {}

    AAD_HD constexpr T value() const { return x.v; }
    AAD_HD void propagate(T bar) const {
#if defined(__CUDA_ARCH__)
        atomicAdd(&x.a, bar);
#else
        x.a += bar;
#endif
    }
};

}  // namespace aad
