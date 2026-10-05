// aad — tapeless adjoint AD. Umbrella header (DESIGN.md §10).
#pragma once
#include <aad/cuda.hpp>
#include <aad/ad.hpp>
#include <aad/expr.hpp>   // nodes (§6)
#include <aad/ops.hpp>    // arithmetic operators
#include <aad/dual.hpp>
#include <aad/math.hpp>   // math library (§7): T, dual<T> and node overloads
#include <aad/io.hpp>     // in-out arguments through composite calls (§4)
