// Shared helpers for the aad GradBench tool (Session A3).
#pragma once
#include <pthread.h>
#include <cstddef>
#include <exception>
#include <functional>
#include <stdexcept>

// Run f on a thread with `bytes` of stack. A tapeless adjoint keeps its per-iteration storage in
// local arrays (DESIGN.md R5), e.g. five arrays of N ad<double> for ode_rk4_step_adj, which exceeds
// the default 8 MB stack at N = 100000. Each tool runs its whole main on one such thread, so no
// timed evaluation pays for thread creation.
inline void run_with_stack(std::size_t bytes, const std::function<void()>& f) {
  struct Ctx { const std::function<void()>* f; std::exception_ptr e; } c{&f, nullptr};
  pthread_attr_t attr;
  pthread_attr_init(&attr);
  pthread_attr_setstacksize(&attr, bytes);
  pthread_t t;
  auto body = [](void* p) -> void* {
    auto* cx = static_cast<Ctx*>(p);
    try { (*cx->f)(); } catch (...) { cx->e = std::current_exception(); }
    return nullptr;
  };
  if (pthread_create(&t, &attr, body, &c) != 0) throw std::runtime_error("pthread_create failed");
  pthread_join(t, nullptr);
  pthread_attr_destroy(&attr);
  if (c.e) std::rethrow_exception(c.e);
}

constexpr std::size_t aad_tool_stack = std::size_t(512) << 20;   // 512 MiB, reserved not committed
