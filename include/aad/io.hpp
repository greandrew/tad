// aad/io.hpp — in-out and array arguments through composite calls: aad::io, aad::first, aad::call_io and
// aad::call_io_fwd (DESIGN.md §4).
//
// A composite gives a callee's in-out parameter a NEW post-state local. Its reverse sweep calls the callee's adjoint as
//     aad::call_io(g_adj<T>, aad::io(post, pre), ..., other arguments);
// For each io argument the library hands the adjoint a scratch slot (or scratch array) holding the pre-state value and
// the post-state seed, then adds the scratch pre-state adjoint to `pre`. The restore of the pre-state lives here, in
// library-owned storage, so an adjoint body never writes a `.v` in its reverse sweep (§3) and stays a textual mirror
// (R3); the callee's adjoint and its in-out contract are unchanged.
//
// Arrays (fixed `ad<T>[N]`, or the first n elements of a bounded local `ad<T>[NMAX]`) also need the forward call made
// on values, which an interleaved {v, a} array cannot provide in place. `aad::call_io_fwd(g<T>, …)` takes the SAME
// argument list as the mirroring `call_io(g_adj<T>, …)`: it copies values into library-owned value storage, calls the
// forward function, and writes the post-state (and array) values back, leaving every `.a` alone.
//
// Storage lives in per-call slot objects (detail::rev_slot / detail::fwd_slot), alive for exactly one call.
#pragma once
#include <aad/ad.hpp>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>

namespace aad {

/// One scalar in-out argument of a composite call: the caller's post-state and pre-state locals. Built only by
/// `aad::io` and consumed only by `aad::call_io` / `aad::call_io_fwd`.
template <class T>
struct io_arg {
    ad<T>& post;      ///< The post-state local: its `.a` is the seed, consumed.
    ad<T>& pre;       ///< The pre-state local: its `.v` is the pre-state, its `.a` receives the pre-state adjoint.
};

/// A scalar in-out argument whose pre-state is a plain constant (R7): nothing is accumulated for it.
template <class T>
struct io_const_arg {
    ad<T>& post;      ///< The post-state local: its `.a` is the seed, consumed.
    T pre;            ///< The constant pre-state.
};

/// An array in-out argument: the first `n` elements of a post-state and a pre-state local array. `Bounded` selects how
/// the callee receives it: `false` — the whole array, `n == N` (a fixed-size parameter `S (&a)[N]`); `true` — a
/// `std::span` of the first `n` elements (a bounded parameter `std::span<S>` under the cap `N`).
template <class T, std::size_t N, bool Bounded>
struct io_array_arg {
    ad<T> (&post)[N];  ///< The post-state local array: the first n `.a` are the seeds, consumed.
    ad<T> (&pre)[N];   ///< The pre-state local array: the first n `.a` receive the pre-state adjoints.
    int n;             ///< Active length (N for the fixed form).
};

/// A plain bounded array argument (a pure input or an output of the callee, not in-out): the first `n` elements of a
/// local `ad<T>[NMAX]`, passed to the callee as a `std::span`. Built only by `aad::first`.
template <class T, std::size_t N>
struct first_arg {
    ad<T> (&x)[N];     ///< The local array.
    int n;             ///< Active length.
};

/// The scalar in-out argument `(post, pre)` of `aad::call_io`. Both are lvalues and must be distinct locals.
template <class T>
AAD_HD constexpr io_arg<T> io(ad<T>& post, ad<T>& pre) { return io_arg<T>{post, pre}; }
/// The scalar in-out argument `(post, T(c))` for a pre-state the source starts from a constant (DESIGN.md §4). The
/// constant is an rvalue only: `aad::io(post, pre.v)` does not compile (it would silently drop the pre-state adjoint).
template <class T>
AAD_HD constexpr io_const_arg<T> io(ad<T>& post, std::type_identity_t<T>&& c) { return io_const_arg<T>{post, c}; }
template <class T> void io(ad<T>&&, ad<T>&) = delete;    // a temporary post-state would lose its seed
template <class T> void io(ad<T>&, ad<T>&&) = delete;    // a temporary pre-state would lose its adjoint
template <class T> void io(ad<T>&&, ad<T>&&) = delete;

/// The fixed-size array in-out argument `(post, pre)`: two distinct local `ad<T>[N]`; the callee takes `S (&)[N]`
/// (forward) / `ad<T> (&)[N]` (adjoint).
template <class T, std::size_t N>
AAD_HD constexpr io_array_arg<T, N, false> io(ad<T> (&post)[N], ad<T> (&pre)[N]) {
    return io_array_arg<T, N, false>{post, pre, static_cast<int>(N)};
}
/// The bounded array in-out argument `(post, pre, n)`: the first `n` elements of two distinct local `ad<T>[NMAX]`; the
/// callee takes `std::span<S>` (forward) / `std::span<ad<T>>` (adjoint) of length `n`. Requires `0 <= n <= NMAX`.
template <class T, std::size_t N>
AAD_HD constexpr io_array_arg<T, N, true> io(ad<T> (&post)[N], ad<T> (&pre)[N], int n) {
    AAD_ASSERT(n >= 0 && n <= static_cast<int>(N));
    return io_array_arg<T, N, true>{post, pre, n};
}

/// A plain bounded array argument: the first `n` elements of a local `ad<T>[NMAX]`, passed as a `std::span` of length
/// `n` (a pure input `std::span<const S>` or an output `std::span<S>` of the callee). Requires `0 <= n <= NMAX`.
template <class T, std::size_t N>
AAD_HD constexpr first_arg<T, N> first(ad<T> (&x)[N], int n) {
    AAD_ASSERT(n >= 0 && n <= static_cast<int>(N));
    return first_arg<T, N>{x, n};
}

/// The length of a bounded array parameter (DESIGN.md §4): `x.size()` as an `int`, after asserting `x.size() <= NMAX`,
/// the cap the function states. The canonical first line of a bounded function, forward and adjoint alike:
/// `const int n = aad::bounded_size<NMAX>(x);`, with `x` the parameter the forward takes its length from.
template <auto NMAX, class X, std::size_t E>
AAD_HD constexpr int bounded_size(std::span<X, E> x) {
    static_assert(NMAX > 0, "the cap of a bounded array parameter is positive");
    AAD_ASSERT(x.size() <= static_cast<std::size_t>(NMAX));
    return static_cast<int>(x.size());
}

namespace detail {
template <class A> struct is_io_arg : std::false_type {};
template <class T> struct is_io_arg<io_arg<T>> : std::true_type {};
template <class A> inline constexpr bool is_io_arg_v = is_io_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_io_const_arg : std::false_type {};
template <class T> struct is_io_const_arg<io_const_arg<T>> : std::true_type {};
template <class A> inline constexpr bool is_io_const_arg_v = is_io_const_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_io_array_arg : std::false_type {};
template <class T, std::size_t N, bool B> struct is_io_array_arg<io_array_arg<T, N, B>> : std::true_type {};
template <class A> inline constexpr bool is_io_array_arg_v = is_io_array_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_first_arg : std::false_type {};
template <class T, std::size_t N> struct is_first_arg<first_arg<T, N>> : std::true_type {};
template <class A> inline constexpr bool is_first_arg_v = is_first_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_ad_arg : std::false_type {};
template <class T> struct is_ad_arg<ad<T>> : std::true_type {};
template <class A> inline constexpr bool is_ad_arg_v = is_ad_arg<std::remove_cvref_t<A>>::value;
template <class A> struct is_ad_array : std::false_type {};
template <class T, std::size_t N> struct is_ad_array<ad<T>[N]> : std::true_type {};
template <class A> inline constexpr bool is_ad_array_v = is_ad_array<std::remove_cvref_t<A>>::value;

// ---- host-only, debug-only aliasing checks (DESIGN.md §4) -----------------------------------------------------------
// Every argument contributes address ranges [lo, hi) of ad<T> slots: its post-state, its pre-state and its plain slots.
struct addr_range {
    std::uintptr_t lo = 0;
    std::uintptr_t hi = 0;
};
template <class T>
AAD_HD addr_range range_of(const ad<T>* p, int n) {
    return addr_range{reinterpret_cast<std::uintptr_t>(p), reinterpret_cast<std::uintptr_t>(p + n)};
}
AAD_HD inline bool overlap(addr_range a, addr_range b) {
    return a.lo < a.hi && b.lo < b.hi && a.lo < b.hi && b.lo < a.hi;
}
template <class A> AAD_HD addr_range post_range(const A& a) {
    if constexpr (is_io_arg_v<A> || is_io_const_arg_v<A>) { return range_of(&a.post, 1); }
    else if constexpr (is_io_array_arg_v<A>) { return range_of(&a.post[0], a.n); }
    else { return addr_range{}; }
}
template <class A> AAD_HD addr_range pre_range(const A& a) {
    if constexpr (is_io_arg_v<A>) { return range_of(&a.pre, 1); }
    else if constexpr (is_io_array_arg_v<A>) { return range_of(&a.pre[0], a.n); }
    else { return addr_range{}; }
}
template <class A> AAD_HD addr_range plain_range(const A& a) {
    if constexpr (is_ad_arg_v<A>) { return range_of(&a, 1); }
    else if constexpr (is_ad_array_v<A>) { return range_of(&a[0], static_cast<int>(std::extent_v<std::remove_cvref_t<A>>)); }
    else if constexpr (is_first_arg_v<A>) { return range_of(&a.x[0], a.n); }
    else { return addr_range{}; }
}

/// Host-only, debug-only: every post-state slot is distinct from every other post-state slot, from every pre-state slot
/// and from every plain argument slot of the call (a post read as another argument, or seeded twice, gives a silently
/// wrong adjoint).
template <class... A>
AAD_HD void io_check([[maybe_unused]] const A&... args) {
#if !defined(__CUDA_ARCH__) && !defined(NDEBUG)
    constexpr int n = static_cast<int>(sizeof...(A));
    if constexpr (n > 0) {
        const addr_range posts[] = {post_range(args)...};
        const addr_range pres[] = {pre_range(args)...};
        const addr_range plain[] = {plain_range(args)...};
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                AAD_ASSERT(!overlap(posts[i], pres[j]));
                AAD_ASSERT(!overlap(posts[i], plain[j]));
                AAD_ASSERT(i == j || !overlap(posts[i], posts[j]));
            }
        }
    }
#endif
}

// ---- reverse: one slot object per argument, alive for the whole adjoint call ----------------------------------------
// Constructor: scratch .v = pre-state, scratch .a = the post-state seed, which is consumed. pass(): what the adjoint
// receives. end(): the scratch .a (the pre-state adjoint) accumulates into pre. Other arguments pass unchanged.
template <class A>
struct rev_slot {
    A& a;
    AAD_HD explicit rev_slot(A& arg) : a(arg) {}
    AAD_HD A& pass() { return a; }
    AAD_HD void end() {}
};
template <class T>
struct rev_slot<io_arg<T>> {
    io_arg<T>& a;
    ad<T> scratch{};
    AAD_HD explicit rev_slot(io_arg<T>& arg) : a(arg) {
        scratch.v = a.pre.v;
        scratch.a = a.post.a;
        a.post.a = T(0);
    }
    AAD_HD ad<T>& pass() { return scratch; }
    AAD_HD void end() { a.pre.a += scratch.a; }
};
template <class T>
struct rev_slot<io_const_arg<T>> {
    io_const_arg<T>& a;
    ad<T> scratch{};
    AAD_HD explicit rev_slot(io_const_arg<T>& arg) : a(arg) {
        scratch.v = a.pre;
        scratch.a = a.post.a;
        a.post.a = T(0);
    }
    AAD_HD ad<T>& pass() { return scratch; }
    AAD_HD void end() {}
};
template <class T, std::size_t N, bool B>
struct rev_slot<io_array_arg<T, N, B>> {
    io_array_arg<T, N, B>& a;
    ad<T> scratch[N]{};
    AAD_HD explicit rev_slot(io_array_arg<T, N, B>& arg) : a(arg) {
        for (int k = 0; k < a.n; ++k) {
            scratch[k].v = a.pre[k].v;
            scratch[k].a = a.post[k].a;
            a.post[k].a = T(0);
        }
    }
    AAD_HD decltype(auto) pass() {
        if constexpr (B) { return std::span<ad<T>>(scratch, static_cast<std::size_t>(a.n)); }
        else { return (scratch); }
    }
    AAD_HD void end() {
        for (int k = 0; k < a.n; ++k) { a.pre[k].a += scratch[k].a; }
    }
};
template <class T, std::size_t N>
struct rev_slot<first_arg<T, N>> {
    first_arg<T, N>& a;
    AAD_HD explicit rev_slot(first_arg<T, N>& arg) : a(arg) {}
    AAD_HD std::span<ad<T>> pass() { return std::span<ad<T>>(a.x, static_cast<std::size_t>(a.n)); }
    AAD_HD void end() {}
};

template <class F, class... S>
AAD_HD void rev_invoke(F&& f_adj, S&&... slots) {
    std::forward<F>(f_adj)(slots.pass()...);
    (slots.end(), ...);
}

// ---- forward: the same argument list, on values ---------------------------------------------------------------------
// Constructor: value storage takes the pre-state (in-out) or the current values (plain arrays). pass(): what the
// forward function receives. end(): post-state and array values are written back into .v; no .a is touched. A pure
// input array's write-back stores the values it was given (the callee cannot change a const parameter): a no-op.
template <class A>
struct fwd_slot {   // R7 constants and anything else: unchanged
    A& a;
    AAD_HD explicit fwd_slot(A& arg) : a(arg) {}
    AAD_HD A& pass() { return a; }
    AAD_HD void end() {}
};
template <class T>
struct fwd_slot<ad<T>> {   // a plain scalar: a pure input, passed by value
    ad<T>& a;
    AAD_HD explicit fwd_slot(ad<T>& arg) : a(arg) {}
    AAD_HD T pass() { return a.v; }
    AAD_HD void end() {}
};
template <class T, std::size_t N>
struct fwd_slot<ad<T>[N]> {   // a plain fixed array: a pure input or an output of the callee
    ad<T> (&a)[N];
    T vals[N]{};
    AAD_HD explicit fwd_slot(ad<T> (&arg)[N]) : a(arg) {
        for (std::size_t k = 0; k < N; ++k) { vals[k] = a[k].v; }
    }
    AAD_HD T (&pass())[N] { return vals; }
    AAD_HD void end() {
        for (std::size_t k = 0; k < N; ++k) { a[k].v = vals[k]; }
    }
};
template <class T>
struct fwd_slot<io_arg<T>> {
    io_arg<T>& a;
    AAD_HD explicit fwd_slot(io_arg<T>& arg) : a(arg) { a.post.v = a.pre.v; }
    AAD_HD T& pass() { return a.post.v; }
    AAD_HD void end() {}
};
template <class T>
struct fwd_slot<io_const_arg<T>> {
    io_const_arg<T>& a;
    AAD_HD explicit fwd_slot(io_const_arg<T>& arg) : a(arg) { a.post.v = a.pre; }
    AAD_HD T& pass() { return a.post.v; }
    AAD_HD void end() {}
};
template <class T, std::size_t N, bool B>
struct fwd_slot<io_array_arg<T, N, B>> {
    io_array_arg<T, N, B>& a;
    T vals[N]{};
    AAD_HD explicit fwd_slot(io_array_arg<T, N, B>& arg) : a(arg) {
        for (int k = 0; k < a.n; ++k) { vals[k] = a.pre[k].v; }
    }
    AAD_HD decltype(auto) pass() {
        if constexpr (B) { return std::span<T>(vals, static_cast<std::size_t>(a.n)); }
        else { return (vals); }
    }
    AAD_HD void end() {
        for (int k = 0; k < a.n; ++k) { a.post[k].v = vals[k]; }
    }
};
template <class T, std::size_t N>
struct fwd_slot<first_arg<T, N>> {
    first_arg<T, N>& a;
    T vals[N]{};
    AAD_HD explicit fwd_slot(first_arg<T, N>& arg) : a(arg) {
        for (int k = 0; k < a.n; ++k) { vals[k] = a.x[k].v; }
    }
    AAD_HD std::span<T> pass() { return std::span<T>(vals, static_cast<std::size_t>(a.n)); }
    AAD_HD void end() {
        for (int k = 0; k < a.n; ++k) { a.x[k].v = vals[k]; }
    }
};

template <class F, class... S>
AAD_HD decltype(auto) fwd_invoke(F&& f, S&&... slots) {
    using R = decltype(std::forward<F>(f)(slots.pass()...));
    if constexpr (std::is_void_v<R>) {
        std::forward<F>(f)(slots.pass()...);
        (slots.end(), ...);
    } else {
        R r = std::forward<F>(f)(slots.pass()...);
        (slots.end(), ...);
        return r;
    }
}
}  // namespace detail

/// Call the adjoint @p f_adj of a function with in-out or array arguments from a composite's reverse sweep
/// (DESIGN.md §4). Arguments are passed in the forward call's order: each in-out argument as `aad::io(post, pre)`
/// (scalar or fixed array) or `aad::io(post, pre, n)` (bounded array); a plain bounded array as `aad::first(x, n)`;
/// every other argument (pure `ad<T>&` inputs, fixed `ad<T>[N]` arrays, R7 constants, outputs) as the adjoint takes it.
template <class F, class... A>
AAD_HD void call_io(F&& f_adj, A&&... args) {
    detail::io_check(args...);
    detail::rev_invoke(std::forward<F>(f_adj), detail::rev_slot<std::remove_reference_t<A>>(args)...);
}

/// The forward mirror of `aad::call_io`: call the forward function @p f (instantiated on `T`) from a composite's forward
/// sweep with the SAME argument list (DESIGN.md §4). Each in-out post-state takes the pre-state value and @p f updates
/// it in place, on values; a plain `ad<T>` scalar passes its `.v`; a plain array passes a value copy that is written
/// back after the call (so an output array receives its values); R7 constants pass unchanged. No `.a` is read or
/// written. Returns what @p f returns.
template <class F, class... A>
AAD_HD decltype(auto) call_io_fwd(F&& f, A&&... args) {
    detail::io_check(args...);
    return detail::fwd_invoke(std::forward<F>(f), detail::fwd_slot<std::remove_reference_t<A>>(args)...);
}

}  // namespace aad
