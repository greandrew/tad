// aad/io.hpp — in-out arguments through composite calls: aad::io and aad::call_io (DESIGN.md §4).
//
// A composite gives a callee's in-out parameter a NEW post-state local (`post = +pre;` then the forward
// function on `post.v`). Its reverse sweep calls the callee's adjoint as
//     aad::call_io(g_adj<T>, aad::io(post, pre), ..., other arguments);
// For each io argument the library hands the adjoint a scratch slot holding the pre-state value and the
// post-state seed, then adds the scratch slot's pre-state adjoint to `pre`. The restore of the pre-state
// lives here, in library-owned storage, so an adjoint body never writes a `.v` in its reverse sweep (§3)
// and stays a textual mirror (R3); the callee's adjoint and its in-out contract are unchanged.
#pragma once
#include <aad/ad.hpp>
#include <type_traits>
#include <utility>

namespace aad {

/// One in-out argument of a composite call: the caller's post-state and pre-state locals and the scratch
/// slot the callee's adjoint runs on. Built only by `aad::io` and consumed only by `aad::call_io`.
template <class T>
struct io_arg {
    ad<T>& post;      ///< The post-state local: its `.a` is the seed, consumed.
    ad<T>& pre;       ///< The pre-state local: its `.v` is the pre-state, its `.a` receives the pre-state adjoint.
    ad<T> scratch{};  ///< Library-owned slot: `.v` = pre-state on entry to the adjoint, `.a` = seed.
};

/// An in-out argument whose pre-state is a plain constant (R7): nothing is accumulated for it.
template <class T>
struct io_const_arg {
    ad<T>& post;      ///< The post-state local: its `.a` is the seed, consumed.
    T pre;            ///< The constant pre-state.
    ad<T> scratch{};  ///< Library-owned slot: `.v` = the constant on entry to the adjoint, `.a` = seed.
};

/// The in-out argument `(post, pre)` of `aad::call_io`. Both are lvalues and must be distinct locals.
template <class T>
AAD_HD constexpr io_arg<T> io(ad<T>& post, ad<T>& pre) { return io_arg<T>{post, pre, ad<T>{}}; }
/// The in-out argument `(post, T(c))` for a pre-state the source starts from a constant (DESIGN.md §4). The constant
/// is an rvalue only: `aad::io(post, pre.v)` does not compile (it would silently drop the pre-state adjoint).
template <class T>
AAD_HD constexpr io_const_arg<T> io(ad<T>& post, std::type_identity_t<T>&& c) { return io_const_arg<T>{post, c, ad<T>{}}; }
template <class T> void io(ad<T>&&, ad<T>&) = delete;    // a temporary post-state would lose its seed
template <class T> void io(ad<T>&, ad<T>&&) = delete;    // a temporary pre-state would lose its adjoint
template <class T> void io(ad<T>&&, ad<T>&&) = delete;

namespace detail {
template <class A> struct is_io_arg : std::false_type {};
template <class T> struct is_io_arg<io_arg<T>> : std::true_type {};
template <class A> inline constexpr bool is_io_arg_v = is_io_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_io_const_arg : std::false_type {};
template <class T> struct is_io_const_arg<io_const_arg<T>> : std::true_type {};
template <class A> inline constexpr bool is_io_const_arg_v = is_io_const_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_ad_arg : std::false_type {};
template <class T> struct is_ad_arg<ad<T>> : std::true_type {};
template <class A> inline constexpr bool is_ad_arg_v = is_ad_arg<std::remove_cvref_t<A>>::value;

// Addresses for the host-only aliasing checks of call_io (DESIGN.md §4): the post-state, the pre-state, and a plain
// ad<T> argument of each argument, or null.
template <class A> AAD_HD const void* io_post_addr(const A& a) {
    if constexpr (is_io_arg_v<A> || is_io_const_arg_v<A>) { return &a.post; } else { return nullptr; }
}
template <class A> AAD_HD const void* io_pre_addr(const A& a) {
    if constexpr (is_io_arg_v<A>) { return &a.pre; } else { return nullptr; }
}
template <class A> AAD_HD const void* io_plain_addr(const A& a) {
    if constexpr (is_ad_arg_v<A>) { return &a; } else { return nullptr; }
}

/// Host-only, debug-only: every post-state is distinct from every other post-state, from every pre-state and from
/// every plain argument of the call (a post read as another argument, or seeded twice, gives a silently wrong adjoint).
template <class... A>
AAD_HD void io_check([[maybe_unused]] const A&... args) {
#if !defined(__CUDA_ARCH__) && !defined(NDEBUG)
    const void* posts[] = {io_post_addr(args)...};
    const void* pres[] = {io_pre_addr(args)...};
    const void* plain[] = {io_plain_addr(args)...};
    constexpr int n = static_cast<int>(sizeof...(A));
    for (int i = 0; i < n; ++i) {
        if (posts[i] == nullptr) { continue; }
        for (int j = 0; j < n; ++j) {
            AAD_ASSERT(posts[i] != pres[j]);
            AAD_ASSERT(posts[i] != plain[j]);
            AAD_ASSERT(i == j || posts[i] != posts[j]);
        }
    }
#endif
}

/// Before the call: scratch `.v` = pre-state, scratch `.a` = the post-state seed, which is consumed.
template <class A>
AAD_HD void io_begin(A& a) {
    if constexpr (is_io_const_arg_v<A>) {
        using T = decltype(a.scratch.v);
        a.scratch.v = a.pre;
        a.scratch.a = a.post.a;
        a.post.a = T(0);
    } else if constexpr (is_io_arg_v<A>) {
        using T = decltype(a.scratch.v);
        a.scratch.v = a.pre.v;
        a.scratch.a = a.post.a;
        a.post.a = T(0);
    }
}

/// The argument the adjoint receives: the scratch slot for an io argument, the argument itself otherwise.
template <class A>
AAD_HD decltype(auto) io_pass(A& a) {
    if constexpr (is_io_arg_v<A> || is_io_const_arg_v<A>) {
        return (a.scratch);
    } else {
        return (a);
    }
}

/// After the call: the scratch slot's `.a` is the pre-state adjoint; it accumulates into `pre`.
template <class A>
AAD_HD void io_end(A& a) {
    if constexpr (is_io_arg_v<A>) {
        a.pre.a += a.scratch.a;
    }
}
}  // namespace detail

/// Call the adjoint @p f_adj of an in-out function from a composite's reverse sweep (DESIGN.md §4).
/// Arguments are passed in the forward call's order; each in-out argument as `aad::io(post, pre)`, every
/// other argument (pure `ad<T>&` inputs, R7 constants, outputs) as the adjoint takes it.
template <class F, class... A>
AAD_HD void call_io(F&& f_adj, A&&... args) {
    detail::io_check(args...);
    (detail::io_begin(args), ...);
    std::forward<F>(f_adj)(detail::io_pass(args)...);
    (detail::io_end(args), ...);
}

}  // namespace aad
