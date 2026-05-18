---
name: improve-agent-harness
description: Maintain this repository's agent guidance and local skills under .agents/. Use when the user asks to improve AGENTS.md, add or revise repository skills, reduce stale agent instructions, or fix harness friction.
---

# Improve Agent Harness

Use this skill to keep the repository's agent-facing documentation useful,
current, and concise.

## Scope

- Primary guidance:
  - `AGENTS.md`
  - `.agents/skills/**/SKILL.md`
- Compatibility pointer:
  - `CLAUDE.md`

## Workflow

1. Read current guidance before editing:
   ```bash
   sed -n '1,240p' AGENTS.md
   find .agents -maxdepth 4 -type f
   ```
2. Identify stale assumptions:
   - old test layout names
   - outdated public API names
   - commands that ignore `.venv/bin/python` when it exists
   - duplicated prose that should live in one skill instead of `AGENTS.md`
3. Keep `AGENTS.md` short. Put repeatable procedures into skills and leave
   `AGENTS.md` as the routing and project baseline.
4. For skill changes, keep YAML frontmatter to only `name` and `description`.
5. Validate changed skills when the validator is available:
   ```bash
   python ~/.codex/skills/.system/skill-creator/scripts/quick_validate.py .agents/skills/<skill-name>
   ```

