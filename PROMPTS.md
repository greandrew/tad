# Prompts — in order

One session per phase. Start each in plan mode (Shift+Tab twice) for the first prompt, approve
the plan, then let it run. Each phase ends with a verification gate you check yourself before
starting the next. Paste prompts verbatim; the `>` lines are what you type.

---

## Session 0 — establish the agentic layer (no library code yet)

Precondition: the bundle is unpacked at the repo root, `git init` done, `claude` started there.

> Read CLAUDE.md, DESIGN.md, adjoints.toml, everything under .claude/, and tools/check_stale.py.
> Do not write any C++ yet. Produce a critique of the agentic layer against DESIGN.md: (a) any
> statement in the skills or agent prompts that contradicts DESIGN.md; (b) any rule in DESIGN.md
> §3–§5 that the derive-adjoint procedure does not operationalise; (c) any check the reviewer
> cannot actually perform by inspection. Propose concrete edits. Show me the list before changing
> anything.

Approve/adjust, then:

> Apply the agreed edits. Then create the repository skeleton only: CMakeLists.txt (C++20, -Wall
> -Wextra -Werror, optional AAD_CUDA=ON using CUDA 13 with -std=c++20 --expt-relaxed-constexpr),
> tests/doctest.h, tests/CMakeLists.txt, empty include/aad/aad.hpp, src/forward/, src/adjoint/,
> tests/adjoint/, .github/workflows/ci.yml running the build, ctest, and tools/check_stale.py.
> Verify the hook fires: create src/forward/f_example.hpp containing the example from DESIGN.md §4,
> register it in adjoints.toml as pending with an empty hash, run check_stale.py --update
> f_example, then edit the function body and confirm the hook reports it stale. Revert the edit.
> Commit as "agents: bootstrap agentic layer and skeleton".

Gate 0: hook fires on a forward edit; `check_stale.py` exits 0 on a clean tree; CI config exists.

---

## Session 1 — core type, no expression templates

> Implement phase 1 per DESIGN.md: include/aad/ad.hpp (ad<T>, fwd/rev tags, ref<T,Mode>, adj()),
> include/aad/dual.hpp, and the five arithmetic operators plus unary minus as ordinary overloads
> returning ad<T> temporaries — no expression templates yet, no math functions beyond arithmetic.
> The reverse assignment must follow §3 exactly, including the read-bar → zero → propagate order.
> Write tests/test_core.cpp covering §3 consequences 1–4 directly (seeding, accumulation, y.a==0
> after reverse assignment, adj(x) = 2*x). Write tests/adjoint/verify.hpp (the V1/V2/V3 drivers
> with the DESIGN.md §9 tolerances hard-coded; the writer may not edit it). Then, instead of
> writing adjoints for the test functions yourself, add three forward functions to src/forward/ (a polynomial, a rational function with a
> branch on sign, a three-statement chain with an overwritten local) and invoke /derive-adjoint for
> each. After each, run adjoint-reviewer on the result. Report all three review verdicts.

Gate 1: V1–V3 pass for all three; both agents produced reports in the mandated shape; the
overwritten-local case was SSA-renamed, not hand-pushed. If the writer hand-wrote an `x.a +=`
anywhere, fix the skill, not the code.

Follow-up if a review REJECTs:

> The reviewer rejected <name>_adj with findings <paste>. Re-run /derive-adjoint <file>::<name>
> with those findings as additional context, then re-review. If the same finding recurs, tell me
> which line of .claude/skills/derive-adjoint/SKILL.md should change to prevent it.

---

## Session 2 — expression templates and the math library

> Implement DESIGN.md §6: Expr<D> CRTP, binary/unary nodes with the storage policy (lvalue ad<T>
> by reference, rvalue nodes and scalars by value), eager cached values, propagate(). Replace the
> phase-1 operators with expression-template versions; the public API and all existing tests must
> not change. Add a compile-time test that a node holding a reference to a temporary cannot be
> formed. Then implement §7 math.hpp with the v0.1 function set, three overloads each, partials
> per .claude/skills/aad-semantics/references/partials.md, and tests/test_math.cpp running V1 and
> V2 on every function in isolation including tie/kink points for abs/min/max. Finally add
> bench/forward_bench.cpp comparing f_example<double> against the same expression on ad<double>
> at -O2 and report the ratio.

Gate 2: all tests green; forward overhead ratio ≤ 1.1; `partials.md` and `math.hpp` agree
(ask the reviewer to diff them).

> Re-run /derive-adjoint for the three session-1 functions plus two new ones that use exp, log,
> sqrt, pow and max, review each, and confirm the registry is fully verified.

---

## Session 3 — CUDA

> Enable AAD_CUDA. Make every function AAD_HD, route math to CUDA intrinsics under __CUDA_ARCH__
> per §8, and add tests/cuda/test_device.cu: a kernel that runs f_example and f_example_adj per
> thread on an SoA array of 1e6 points, copies back, and compares with the host run. Build once
> with --fmad=false (expect bitwise agreement) and once with defaults (expect ≤ 1e-14). Report
> every place you had to change host code to satisfy nvcc, and whether any of those changes should
> become a rule in DESIGN.md §8.

Gate 3: device tests pass; no `#ifdef` forks, atomics or warp intrinsics in `src/adjoint/`
(R9: adjoint code must stay platform-agnostic — shared leaves go through `aad::shared`, uniform
parameters are reduced by the kernel wrapper; if nvcc forced anything else, that is a library problem).

---

## Session 4 — harden the agents on real code

Bring in a real function from MLAPM or L-Galaxies (a rate, a kernel, a per-cell update with a
loop):

> Here is a forward function ported from <origin>: <paste or path>. Register it and run
> /derive-adjoint, then adjoint-reviewer. This one has a fixed-count loop with loop-carried state
> and an in-place update, so I expect R5 and R6 to be exercised. Show me the TBR block the writer
> produced before you show me the code.

Then the meta-prompt that turns experience into skill:

> Across the derive-adjoint runs so far, list every finding the reviewer raised, grouped by rule.
> For each recurring one, propose the smallest change to derive-adjoint/SKILL.md or
> adjoint-reviewer.md that would have prevented it. Apply the ones I approve, and add each
> reviewed function as a worked example under .claude/skills/derive-adjoint/references/examples.md
> with its SSA list, TBR block, and final adjoint.

Gate 4: reviewer verdicts on new functions are APPROVE on first pass at least two times in three.

---

## Ongoing maintenance prompts

Forward function changed:
> check_stale.py reports <names> stale. Re-derive them in dependency order (leaves first), review
> each, and update the registry. Do nothing else in this session.

New math function needed:
> The writer stopped because aad::<fn> is missing. Add it to math.hpp with all three overloads,
> add its row to partials.md, add V1/V2 cases to tests/test_math.cpp, then resume
> /derive-adjoint <file>::<name>.

Design change:
> I want to change DESIGN.md §<n> to <change>. Before editing, list every file in include/, src/,
> tests/, and .claude/ that depends on the current wording, and the registry entries that will
> become stale. Then make the change, update aad-semantics in the same commit, and re-derive
> everything stale.

Periodic audit:
> Run /verify-adjoint all and check_stale.py. For each verified entry, spot-check that the adjoint
> file still satisfies R3 by mechanically mirroring its forward sweep and diffing against its
> reverse sweep. Report any drift.
