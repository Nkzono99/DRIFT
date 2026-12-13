---
name: improve-agent-harness
description: Maintain this repository's agent guidance and skills. Use when the user asks to improve AGENTS.md, add or revise a skill under .agents/skills/ or the shipped drift-runops skill, reduce stale agent instructions, or fix harness friction.
---

# Improve Agent Harness

Keep the repository's agent-facing documentation current and concise.

## Scope

- `AGENTS.md`: routing and project baseline. Keep it short; repeatable
  procedures go into skills.
- `.agents/skills/**/SKILL.md`: skills for working on this repository.
- `drift/agent_context/skills/**/SKILL.md`: skills that the wheel ships and
  runops deploys into users' projects (`pyproject.toml` package-data,
  `MANIFEST.in`, `Adapter.agent_context_dir`). A change there changes how
  agents run DRIFT elsewhere after the next release, so keep it in step with
  `drift/runops_adapter.py` and treat it like user-facing documentation.
  `tests/test_runops_adapter.py` checks that the file starts with
  `---\nname: drift-runops\n`. Only `*.md` files are packaged.
- There is no `CLAUDE.md`; Claude Code reads `AGENTS.md` when none exists. If
  one is ever added, make it the single line `@AGENTS.md`, not a copy.

## What to look for

- old test layout names (`test/` is Fortran, `tests/` is Python)
- outdated public API, CLI, or file names; check each path and command a file
  mentions against the tree
- commands that ignore `.venv/bin/python` when it exists
- duplicated prose that should live in one skill instead of `AGENTS.md`

Keep SKILL.md frontmatter to `name` and `description` only.

Validate changed skills when the validator is available:

```bash
python ~/.codex/skills/.system/skill-creator/scripts/quick_validate.py .agents/skills/<skill-name>
```
