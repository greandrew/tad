# Prompts: bring aad and its agents into a CoDiPack package, then migrate

Four prompts for Claude Code sessions **in the target project**, one after another. Each ends at a checkpoint where you
decide. They follow `study/production/MIGRATING_FROM_CODIPACK.md` (the guide), and CoDiPack stays in place throughout:
aad adjoints enter its tape as external functions.

**Before the first session**
- Start Claude Code in the target project's root. Give it read access to this repository, with
  `claude --add-dir /home/andrew/GitHub/tad` or `/add-dir` in the session.
- Fill in the two placeholders below. Everything else is fixed.

| placeholder | meaning | value |
|---|---|---|
| `<AAD>` | this repository | `/home/andrew/GitHub/tad` |
| `<AAD_COMMIT>` | the commit to take the library, tools, agents and guide from | `7ff4f69` (branch `SessionW`; use the merge commit once `SessionW` is on `master`) |
| `<SUBSYSTEMS>` | which parts of the project to consider (or "all differentiated code") | yours |
| `<BUDGET>` | API spend you allow for agent derivations before the next checkpoint | yours |

**Sessions.** Skills and agents copied into `.claude/` are only picked up by a new session, so prompt 2 ends the session
that installs them and prompt 3 starts a fresh one. State is carried between sessions by `ad/HANDOFF.md`, which prompt 1
creates.

---

## Prompt 1 — plan (read-only apart from the plan and handoff files), then stop

```
We are going to bring a tapeless adjoint library, aad, and its adjoint-writing agents into this project, and over time
migrate our derivative code from CoDiPack to agent-written adjoints. CoDiPack stays in place for now: every aad adjoint
enters the existing CoDiPack tape as an external function, and CoDiPack's gradient is the oracle for each new adjoint.
Nothing that changes our application's gradients beyond our existing test tolerances is acceptable.

Source of aad: the git repository <AAD>, commit <AAD_COMMIT>. Do not read its working tree (the checked-out branch may
differ); export what you need into a scratch directory:
  git -C <AAD> archive <AAD_COMMIT> include tools tests/adjoint/verify.hpp tests/doctest.h DESIGN.md CLAUDE.md \
    .claude study/production study/auditor study/baselines/tierA/codi_shim.hpp study/baselines/tierB/codi_shim.hpp \
    study/baselines/tierC/codi_shim.hpp study/baselines/tierC/codi_adapt.hpp \
    src/forward/f_example.hpp src/adjoint/f_example_adj.hpp | tar -x -C <scratch>/aad
Read, in this order:
  - study/production/MIGRATING_FROM_CODIPACK.md (the guide — follow it; where this project differs, say how);
  - study/production/README.md (the production policy: write once, gate on tests, reviewer on escalation);
  - study/production/codipack_bridge_example.cpp (a CoDiPack external-function bridge, tested against CoDiPack 3.1.2);
  - DESIGN.md §1–§9 and CLAUDE.md (the library's semantics, rules R1–R9, verification V1–V4);
  - .claude/agents/, .claude/skills/, study/production/{agents,skills}/, study/auditor/ (the agents and skills to merge);
  - the codi_shim.hpp / codi_adapt.hpp files (how the same forward headers compile on CoDiPack types).
Then read this project's own CLAUDE.md files, .claude/ (agents, skills, settings, hooks) and build system.

Part 1 is a plan. Do not edit any file except ad/PLAN.md and ad/HANDOFF.md (create ad/ for them), do not run agent
derivations, and do not change the build. Work on a new branch `ad-migration` from a clean tree; commit the two files.

1. Inventory, with file:line evidence:
   - Build: CMake version, how third-party dependencies are pulled (FetchContent / find_package / vendored /
     submodules), how CoDiPack is pulled and which version, C++ standard per target, compilers and flags in use, CUDA
     if any, test framework(s), how tests are registered, CI.
   - CoDiPack use:
     - active types (typedefs, templates on the scalar type);
     - where tapes are activated, inputs and outputs registered, evaluated and reset;
     - external functions, preaccumulation, Jacobian/Hessian helpers, vector mode, higher order, MeDiPack/OpDiLib,
       custom adjoint vectors;
     - anything in the guide's §1 list that aad does not provide.
   - The differentiated call graph within <SUBSYSTEMS>: which functions are on the taped path, which are templated on
     the scalar type already, their callees, loops (fixed / run-time count with a cap / uncapped), branches, in-place
     updates, iterative solves, finite-difference partials, global or static state, allocation, exceptions.
   - Existing gradient tests and regression data: what they compare against, and their tolerances.
   - This project's agentic framework: every agent, skill, hook, permission and CLAUDE.md rule; name clashes with
     adjoint-writer, adjoint-reviewer, derive-adjoint, verify-adjoint, adjoint-registry, aad-semantics, forward-auditor.
   - Where time goes. If the project has benchmarks or a profiler setup, measure (no code changes) the split between
     primal, tape recording and tape evaluation for one representative gradient, on the build we ship. If not, say what
     you would need.

2. Write ad/PLAN.md:
   - Layout (guide §3.1) and the exact CMake changes (guide §3.2) as a diff to apply, adapted to how this project pulls
     dependencies. Explain whether the C++ standard of any existing target must change, or whether aad is confined to
     bridge translation units.
   - The agentic merge (guide §7): files to copy, renames for clashes, the path rewrite, the two check_stale.py patches,
     the settings.json merge as a diff, the CLAUDE.md section and ad/CLAUDE.md. Also how our existing agents and aad's
     divide the work, and how CI enforces that only the writer touches ad/src/adjoint/.
   - Candidate functions, as a table: name, file, level in the call graph (leaf / mid / top), share of gradient time if
     measured, already generic in the scalar type?, blockers from guide §4 with the change each needs, proposed bridge
     point.
   - A pilot function, chosen and justified: a hot leaf, already or nearly generic, with an existing gradient test that
     covers it.
   - The test strategy: V1–V3 (the writer's), the CoDiPack oracle test per function (written by us, not the writer),
     acceptance tests, whole-application gradient regression with bridges on.
   - Cost and time per function, from the study's measurements: about $1–2 and 2–10 min per leaf adjoint, $4–16 and
     20–90 min per deep composite (Opus 5.5, effort high). A total for the candidate list. Where the writer will need
     escalation to the reviewer.
   - Risks, and every place this project departs from the guide.
   - Decisions I must make, each with your recommendation. At least:
     - the licence question (the aad repository has no licence file yet; GSL-derived code is GPL-3.0-or-later and is
       not to be copied);
     - the layout and directory names;
     - renames;
     - which subsystems are in scope;
     - whether device (CUDA) adjoints are in scope;
     - whether to keep CoDiPack as a test-only oracle dependency in the long run.
3. Create ad/HANDOFF.md: branch, commit, what is done, what is next, the decisions taken and pending, how to run things.
   Every later session reads it first and updates it last.

Stop there and show me PLAN.md's decision list, the candidate table and the pilot choice. Run nothing that costs API
money, and nothing longer than an hour, before I answer.
```

---

## Prompt 2 — install the infrastructure, prove the toolchain, then stop

```
Read ad/HANDOFF.md and ad/PLAN.md first; my decisions on PLAN.md are: <paste them>.

Part 2 installs the infrastructure on branch ad-migration. No agent derivations yet (they need a fresh session once the
skills are installed). Commit per step, never push, keep every existing test passing unchanged.

1. Vendor aad at <AAD_COMMIT> the way this project vendors third-party code (`git archive` of include/aad, plus
   tests/adjoint/verify.hpp and doctest.h if we lack doctest), recording the commit. Add the CMake targets from
   PLAN.md: the aad interface target without -Werror propagation, the zero-touch adjoint-test registration, oracle test
   registration. Do not add_subdirectory the aad repository.
2. Set up ad/ as in PLAN.md: DESIGN.md (paths adapted), adjoints.toml (empty registry), tools/check_stale.py (with the
   AAD_ROOT and forward_dirs patches; run its self-check on an empty registry), tests/adjoint/verify.hpp unchanged,
   ad/CLAUDE.md, ad/bridge/, ad/tests/oracle/.
3. Merge the agentic layer per PLAN.md: the production derive-adjoint and adjoint-registry skills and adjoint-writer
   agent, aad-semantics and verify-adjoint unchanged, adjoint-reviewer (escalation only), forward-auditor and its
   skills, the worked examples. Apply the renames. Run the path rewrite, then grep for any unprefixed path and fix it.
   Merge settings.json (append the PostToolUse hook and the allow-list entries; keep our own hooks and deny rules) and
   add the root CLAUDE.md section. Then check that nothing in .claude/ still names a path that does not exist in this
   project: list every path mentioned in the copied skills and agents, and whether it exists.
4. Prove the toolchain without agents:
   - build aad's own example bridge (study/production/codipack_bridge_example.cpp from the export, with
     f_example.hpp and f_example_adj.hpp from <AAD> at <AAD_COMMIT>) inside our build as a test, and run it;
   - write one hand-made oracle test against it;
   - run check_stale.py on the empty registry and the hook on a dummy edit;
   - run the full existing test suite.
   The f_example files are an example only. Remove them from the registry and the build when the step passes, keeping
   the bridge pattern in ad/bridge/README.md.
5. Update ad/HANDOFF.md: what was installed, at which commits, anything that departed from PLAN.md and why, and the
   exact first message for the next session (prompt 3).

Stop and report. Tell me to start a new session so that the new skills and agents load.
```

---

## Prompt 3 — the pilot (in a fresh session)

```
Read ad/HANDOFF.md and ad/PLAN.md first. This session derives the first adjoint: the pilot function <name> from
PLAN.md. Confirm that /derive-adjoint and the adjoint-writer agent are available in this session; if not, stop and say
why. Model: claude-opus-5-5, effort high, for every agent. Budget for this session: <BUDGET>; estimate before every
agent run.

1. Make the pilot derivable (guide §4), as ordinary code changes by you, not the writer:
   - generic in the scalar type, math through aad::;
   - AAD-FORWARD markers, with documentation above BEGIN;
   - loops in one of the three forms; constants and non-differentiated outputs per R7;
   - a `pending` registry entry.
   Show that the forward still compiles and gives the same primal on double and on our CoDiPack type, and that our
   existing gradient tests still pass with the CoDiPack-taped forward: the refactor must change nothing numerically.
2. If the pilot is ported or numerically delicate code, run the forward-auditor on it and show me its report before
   deriving. Fixes need my approval.
3. Run /derive-adjoint <file>::<name>. The gate (production policy) is: the writer's V1–V3 test passes as run by you,
   check_stale.py is clean, and steps 4–5 pass. If the gate fails twice, or the writer reports a judgement call that
   changes the model, escalate to adjoint-reviewer with only <file>::<name>, and show me its verdict. Never edit
   ad/src/adjoint/ yourself.
4. Write the oracle test (guide §6.2) yourself: the same forward on CoDiPack, taped, against the aad adjoint at the
   writer's points and at your own; bound 1e-8 relative, elasticity-scaled if magnitudes are large. Write an acceptance
   test with points on every branch and kink the function has.
5. Write the bridge (guide §5) and switch the pilot's call sites to it behind a CMake option (default OFF until this
   checkpoint). With it ON, run the whole application gradient regression; compare gradients with OFF.
6. Measure: primal, CoDiPack-taped gradient and bridged gradient for the pilot's representative call, median of 20 after
   3 warm-ups, pinned to one core, in every build we ship (and g++/clang × -O2/-O3 if cheap). Record conditions.
7. Record cost, wall time, rounds, and every judgement call in ad/HANDOFF.md and a migration log ad/MIGRATION_LOG.md
   (one row per function: status, commit, cost, rounds, V1/V2 errors, oracle error, speed-up, bridge on/off).

Stop and show me: the gate results, the oracle error, the application gradient comparison, the timings, the cost, and
your recommendation for turning the bridge on by default.
```

---

## Prompt 4 — the rollout, one batch at a time

```
Read ad/HANDOFF.md, ad/PLAN.md and ad/MIGRATION_LOG.md first. My decision on the pilot: <paste>. This session migrates
the next batch: <list of functions, or "the next leaves-first batch from PLAN.md, up to <BUDGET>">.

Rules for every function, unchanged from the pilot:
  - Make it derivable (you), audit it if ported, /derive-adjoint (writer), and pass the gate: V1–V3, oracle,
    acceptance test, check_stale clean. Escalate to the reviewer on two failed gates or a model-changing judgement call.
  - Dependencies first: a composite is derived only when all its callees are verified, and its oracle test runs against
    CoDiPack on the whole composite.
  - Bridge at the largest fully derived node, not at every leaf. Measure before moving a bridge up a level, and stop
    climbing where the aad composite is slower than CoDiPack's tape on our call: that node and everything above it stay
    on the tape (guide §1, §10).
  - After a forward edit anywhere (ours or an agent's), the hook reports stale adjoints. Re-derive them before other
    work, leaves first. Run the oracle tests of every dependent: a dependent whose own text and callee signatures are
    unchanged and whose oracle passes is recorded as such (evidence for the signature-based staleness rule).
  - Commit per function; never push; never hand-edit ad/src/adjoint/; never remove or bypass CoDiPack.
  - Estimate cost before each agent run and stop at <BUDGET>.
At the end of the batch: run the full test suite and the application gradient regression with all bridges ON, and
update MIGRATION_LOG.md and HANDOFF.md, including every judgement call and anything that needed intervention. Then stop
and show me the log rows for this batch, any function you recommend leaving on CoDiPack and why, and the next batch.
```

---

## Later: removing CoDiPack from a subsystem

Not one of these prompts. When a subsystem meets the guide's §9 conditions, write a dedicated prompt for it. The work:
- an aad driver at the top of the subsystem's call tree;
- golden gradients frozen from the CoDiPack runs;
- optionally, CoDiPack kept as a test-only oracle (`PKG_AD_ORACLE=ON`);
- then the subsystem's taping code removed.
