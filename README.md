# aad bootstrap bundle

Drop-in files to start the tapeless AAD library project agent-first. Unpack at the repo root:

```
git init aad && cd aad
unzip ../aad-bootstrap.zip -d .   # or copy the directory contents
git add -A && git commit -m "docs: design spec and agentic layer"
claude
```

Then follow `PROMPTS.md` from Session 0.

Contents
- `DESIGN.md` — the normative semantics. Read it once yourself, carefully: everything the agents
  do is derived from §3 (assignment semantics), §4 (function contract), §5 (rules R1–R7) and §9
  (verification). If you disagree with a decision, change it here before Session 0.
- `CLAUDE.md` — project facts and build commands; stays short on purpose.
- `.claude/agents/adjoint-writer.md`, `adjoint-reviewer.md` — the two adjoint subagents. The reviewer is
  read-only (plus test runs) and is told to derive partials before reading the writer's output.
- `.claude/agents/documentation-engineer.md` — writes Doxygen for `include/aad/` and `src/forward/`
  via the `doxygen-author` skill; never touches `src/adjoint/` or a marked forward region.
- `.claude/skills/` — `aad-semantics` (reference), `derive-adjoint` (procedure, forks into the
  writer), `verify-adjoint` (protocol + symptom table), `adjoint-registry` (registry rules),
  `doxygen-author` (API comment rules).
- `docs/Doxyfile.in` — Doxygen template; `cmake --build build --target docs` writes
  `build/docs/html/`.
- `.claude/settings.json` — permissions for build/test commands and a PostToolUse hook that runs
  `tools/check_stale.py --hook` after every edit.
- `tools/check_stale.py` — registry checker; hashes the marked forward region, detects stale,
  missing, unregistered and transitively stale entries. Needs Python 3.11+ (tomllib).
- `adjoints.toml` — empty registry with the entry schema.
- `PROMPTS.md` — the session-by-session prompts and gates.

Things to verify against the current Claude Code docs before Session 0 (these move):
- subagent frontmatter fields (`tools`, `skills`, `model`) — https://code.claude.com/docs/en/sub-agents
- skill frontmatter `context: fork` / `agent:` — https://code.claude.com/docs/en/skills
- hook JSON shape and exit-code semantics — https://code.claude.com/docs/en/hooks

Design choices you may want to revisit
- The mode lives on the assignment proxy (`adj(y) = e`), not on the storage type. This keeps one
  `ad<T>` for kernels and makes reverse sweeps textual mirrors of forward sweeps, which is what
  makes the writer/reviewer split work. If you prefer `ad<T, Mode>` on storage, change §2 and §3
  and the R3 wording together.
- Reverse assignment does not touch `y.v`. It could (the value is identical under SSA), but not
  touching it makes aliasing bugs fail loudly rather than silently.
- Loops are fixed-count in v0.x. Variable trip counts need a stored count and are a v0.2 rule.
