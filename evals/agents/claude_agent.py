"""The agent under test: Claude Code in headless mode with the assay-audit skill.

Needs the Claude Code CLI (`npm install -g @anthropic-ai/claude-code`, then log in)
and the skill installed in ~/.claude/skills/assay-audit.

Every message, tool call and tool result is streamed to trace.jsonl, so a failed
attempt can be read step by step to see where and why it went wrong.

Environment variables
  CLAUDE_BIN    path to the CLI (default: claude)
  CLAUDE_MODEL  model to test (default: the CLI's default)
  MAX_TURNS     cap on agent turns (default: 60)
"""
import os
import subprocess
import sys
from pathlib import Path

PROMPT = """You are in a folder containing request.md and raw/.
Read request.md and do what it asks, using the assay-audit skill.
Rules for this run:
- Work only inside this folder. Do not read anything outside it.
- Nobody will answer questions: decide, and record each assumption in audit/assumptions.md.
- Finish by writing audit/verdict.json exactly in the schema the skill defines.
"""


def main(workdir):
    wd = Path(workdir)
    cmd = [os.environ.get("CLAUDE_BIN", "claude"), "-p", PROMPT,
           "--output-format", "stream-json", "--verbose",
           "--max-turns", os.environ.get("MAX_TURNS", "60"),
           "--permission-mode", "acceptEdits",
           "--allowedTools", "Read", "Write", "Edit", "Glob", "Grep", "Skill",
           "Bash(python:*)", "Bash(python3:*)", "Bash(ls:*)", "Bash(head:*)", "Bash(mkdir:*)"]
    if os.environ.get("CLAUDE_MODEL"):
        cmd += ["--model", os.environ["CLAUDE_MODEL"]]
    with open(wd / "trace.jsonl", "w", encoding="utf-8") as trace:
        r = subprocess.run(cmd, cwd=wd, stdout=trace, stderr=subprocess.PIPE, text=True, encoding="utf-8")
    if r.returncode != 0:
        sys.stderr.write(r.stderr)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main(sys.argv[1])
