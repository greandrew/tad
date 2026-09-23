// aad/ops.hpp — phase-1 arithmetic: ordinary overloads returning a linear-form node lin<T,N>
// (DESIGN.md §6 "Phase-1 note"). Replaced by expression templates in Session 2; the statement
// text `y = a*b + c;` / `adj(y) = a*b + c;` does not change.
#pragma once
#include <aad/ad.hpp>
#include <type_traits>

namespace aad {

// A linear form over N leaf *occurrences*: value plus (leaf, partial, shared) per occurrence,
// collected left-to-right. `x*x` holds two entries for x; a plain T contributes none.
// Trivially copyable; lives for one statement.
template <class T, int N>
struct lin {
    T      v;
    ad<T>* leaf[N];
    T      partial[N];
    bool   is_shared[N];   // set only by aad::shared(x)

    AAD_HD T value() const { return v; }

    AAD_HD void propagate(T bar) const {
        for (int i = 0; i < N; ++i) {
            const T c = partial[i] * bar;
#if defined(__CUDA_ARCH__)
            if (is_shared[i]) atomicAdd(&leaf[i]->a, c); else leaf[i]->a += c;
#else
            leaf[i]->a += c;
#endif
        }
    }
};
static_assert(std::is_trivially_copyable_v<lin<double, 3>>);

// Leaf wrappers. Leaves are non-const lvalues only: a pointer to a temporary would dangle.
template <class T>
AAD_HD lin<T, 1> leaf(ad<T>& x) {
    lin<T, 1> e{};
    e.v = x.v; e.leaf[0] = &x; e.partial[0] = T(1); e.is_shared[0] = false;
    return e;
}
template <class T>
AAD_HD lin<T, 1> shared(ad<T>& x) {
    lin<T, 1> e = leaf(x);
    e.is_shared[0] = true;
    return e;
}
template <class T> void leaf(ad<T>&&)   = delete;
template <class T> void shared(ad<T>&&) = delete;

namespace detail {

// out = f(l, r) with ∂f/∂l = dl, ∂f/∂r = dr: chain rule over both entry lists, l first.
template <class T, int N, int M>
AAD_HD lin<T, N + M> combine(T v, const lin<T, N>& l, T dl, const lin<T, M>& r, T dr) {
    lin<T, N + M> o{};
    o.v = v;
    for (int i = 0; i < N; ++i) {
        o.leaf[i] = l.leaf[i]; o.partial[i] = dl * l.partial[i]; o.is_shared[i] = l.is_shared[i];
    }
    for (int j = 0; j < M; ++j) {
        o.leaf[N + j] = r.leaf[j]; o.partial[N + j] = dr * r.partial[j]; o.is_shared[N + j] = r.is_shared[j];
    }
    return o;
}

// out = f(l) with ∂f/∂l = dl.
template <class T, int N>
AAD_HD lin<T, N> scale(T v, const lin<T, N>& l, T dl) {
    lin<T, N> o{};
    o.v = v;
    for (int i = 0; i < N; ++i) {
        o.leaf[i] = l.leaf[i]; o.partial[i] = dl * l.partial[i]; o.is_shared[i] = l.is_shared[i];
    }
    return o;
}

// Op tables: value(a, b), dl(a, b, v), dr(a, b, v) with v = value(a, b).
struct op_add {
    template <class T> static AAD_HD T value(T a, T b) { return a + b; }
    template <class T> static AAD_HD T dl(T, T, T) { return T(1); }
    template <class T> static AAD_HD T dr(T, T, T) { return T(1); }
};
struct op_sub {
    template <class T> static AAD_HD T value(T a, T b) { return a - b; }
    template <class T> static AAD_HD T dl(T, T, T) { return T(1); }
    template <class T> static AAD_HD T dr(T, T, T) { return T(-1); }
};
struct op_mul {
    template <class T> static AAD_HD T value(T a, T b) { return a * b; }
    template <class T> static AAD_HD T dl(T, T b, T) { return b; }
    template <class T> static AAD_HD T dr(T a, T, T) { return a; }
};
struct op_div {
    template <class T> static AAD_HD T value(T a, T b) { return a / b; }
    template <class T> static AAD_HD T dl(T, T b, T) { return T(1) / b; }
    template <class T> static AAD_HD T dr(T, T b, T v) { return -v / b; }
};

template <class Op, class T, int N, int M>
AAD_HD lin<T, N + M> binary(const lin<T, N>& l, const lin<T, M>& r) {
    const T v = Op::value(l.v, r.v);
    return combine(v, l, Op::dl(l.v, r.v, v), r, Op::dr(l.v, r.v, v));
}
template <class Op, class T, int N>
AAD_HD lin<T, N> binary_rc(const lin<T, N>& l, T c) {   // node op scalar
    const T v = Op::value(l.v, c);
    return scale(v, l, Op::dl(l.v, c, v));
}
template <class Op, class T, int M>
AAD_HD lin<T, M> binary_lc(T c, const lin<T, M>& r) {   // scalar op node
    const T v = Op::value(c, r.v);
    return scale(v, r, Op::dr(c, r.v, v));
}

}  // namespace detail

// Eight operand shapes per operator plus three deleted rvalue catch-alls.
// The scalar parameter is std::type_identity_t<T> (non-deduced): `2*x` and `x*2.0` convert the
// literal to T; ad<T> and lin never convert to T, so there is no ambiguity. Leaves bind to
// non-const ad<T>& only, so no temporary is ever promoted to a leaf.
#define AAD_PHASE1_BINARY(SYM, OP)                                                                              \
    template <class T, int N, int M>                                                                            \
    AAD_HD lin<T, N + M> operator SYM(const lin<T, N>& l, const lin<T, M>& r) { return detail::binary<OP>(l, r); } \
    template <class T, int N>                                                                                   \
    AAD_HD lin<T, N> operator SYM(const lin<T, N>& l, std::type_identity_t<T> c) { return detail::binary_rc<OP>(l, c); } \
    template <class T, int M>                                                                                   \
    AAD_HD lin<T, M> operator SYM(std::type_identity_t<T> c, const lin<T, M>& r) { return detail::binary_lc<OP>(c, r); } \
    template <class T>                                                                                          \
    AAD_HD lin<T, 2> operator SYM(ad<T>& l, ad<T>& r) { return detail::binary<OP>(leaf(l), leaf(r)); }         \
    template <class T, int M>                                                                                   \
    AAD_HD lin<T, 1 + M> operator SYM(ad<T>& l, const lin<T, M>& r) { return detail::binary<OP>(leaf(l), r); } \
    template <class T, int N>                                                                                   \
    AAD_HD lin<T, N + 1> operator SYM(const lin<T, N>& l, ad<T>& r) { return detail::binary<OP>(l, leaf(r)); } \
    template <class T>                                                                                          \
    AAD_HD lin<T, 1> operator SYM(ad<T>& l, std::type_identity_t<T> c) { return detail::binary_rc<OP>(leaf(l), c); } \
    template <class T>                                                                                          \
    AAD_HD lin<T, 1> operator SYM(std::type_identity_t<T> c, ad<T>& r) { return detail::binary_lc<OP>(c, leaf(r)); } \
    template <class T, class R> void operator SYM(ad<T>&&, R&&) = delete;     /* rvalue leaf would dangle */  \
    template <class L, class T> void operator SYM(L&&, ad<T>&&) = delete;                                       \
    template <class T> void operator SYM(ad<T>&&, ad<T>&&) = delete;          /* resolves (&&, &&) */

AAD_PHASE1_BINARY(+, detail::op_add)
AAD_PHASE1_BINARY(-, detail::op_sub)
AAD_PHASE1_BINARY(*, detail::op_mul)
AAD_PHASE1_BINARY(/, detail::op_div)
#undef AAD_PHASE1_BINARY

// Unary minus.
template <class T, int N>
AAD_HD lin<T, N> operator-(const lin<T, N>& l) { return detail::scale(-l.v, l, T(-1)); }
template <class T>
AAD_HD lin<T, 1> operator-(ad<T>& x) { return detail::scale(-x.v, leaf(x), T(-1)); }
template <class T> void operator-(ad<T>&&) = delete;

// Unary plus: the identity node `pos`. `+x` is the only sanctioned value copy of an ad<T> (R8).
template <class T, int N>
AAD_HD lin<T, N> operator+(const lin<T, N>& l) { return l; }
template <class T>
AAD_HD lin<T, 1> operator+(ad<T>& x) { return leaf(x); }
template <class T> void operator+(ad<T>&&) = delete;

}  // namespace aad
