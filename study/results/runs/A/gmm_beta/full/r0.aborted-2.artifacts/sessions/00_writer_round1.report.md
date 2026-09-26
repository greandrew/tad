I stopped at step 1 without writing or changing anything: the forward function `gmm_beta` does not exist, so there is nothing to derive an adjoint from.

## gmm_beta_adj
Files: none written or changed
SSA: not derived (no forward function)
TBR: not derived
Args: not derived
Depends on: n/a (the registry has `depends_on = []`, not checked against source)
Tests: V1 not run | V2 not run | V3 not run
Status: pending (unchanged, not moved to `review`)
Judgement calls: I stopped instead of writing the forward myself (see below).

**What is missing**
- `/tmp/aad-study/A-gmm_beta-full-r0/src/forward/gradbench/gmm_beta.hpp` does not exist. The directory holds only `ba_reproj`, `ba_weight`, `gmm_loglik`, `gmm_log_wishart`, `llsq_term` and `ode_rk4_step`.
- No `AAD-FORWARD-BEGIN gmm_beta` marker exists anywhere under `src/`, `include/`, `tests/`, `tools/`, `bench/gradbench/aad/` or `DESIGN.md`.
- `python3 tools/check_stale.py` exits 1 with `MISSING forward file: gmm_beta -> src/forward/gradbench/gmm_beta.hpp`. It also lists six other functions as PENDING.

**What the codebase expects**
- The `adjoints.toml` entry for `gmm_beta` is `pending` with an empty hash, and expects the forward at the path above.
- `/tmp/aad-study/A-gmm_beta-full-r0/src/forward/gradbench/gmm_loglik.hpp` line 7 includes that header. Line 32 calls `gmm_beta<D, K>(k, alpha, mu, q, l, x)` with `k` an `int` component index, `alpha[K]`, `mu[K*D]`, `q[K*D]`, `l[K*D(D-1)/2]` and data `x[D]`, returning an `S`. Its doc comment says this is β_{i,k} from the GradBench `gmm` spec. Because of the missing include, `gmm_loglik` won't compile either, so any test that includes it fails too.

**Why I didn't fill the gap**
Writing a forward function is outside the adjoint-writer role. The derive-adjoint procedure mirrors an existing, hashed forward text, so a forward I wrote myself would leave the reviewer nothing independent to check against. Someone needs to add the forward function `gmm_beta` with `// AAD-FORWARD-BEGIN/END gmm_beta` markers at that path, as a separate change. After that, `/derive-adjoint src/forward/gradbench/gmm_beta.hpp::gmm_beta` can be re-run, followed by `gmm_loglik`, which depends on it (leaves first).