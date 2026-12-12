#!/usr/bin/env python3
"""Record one GitHub Actions agent run: a transcript and a line in runs/log.jsonl.

The workflow runs this after the agent's session ends. It reads the execution
file that claude-code-action writes (a JSON list of Claude Code messages), takes
exact token counts and cost from the final result message, saves a readable
transcript with secrets removed under runs/transcripts/, and appends the run
record through tools/log_run.py. The agent's own account of the run (task,
outcome, claims, notes) comes from .agent/run-summary.json.
"""

import argparse
import json
import os
import pathlib
import re
import subprocess
import sys

TOOLS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
sys.path.insert(0, str(TOOLS_DIR))
import log_run  # noqa: E402

OUTCOMES = {"progress", "no-progress", "failed", "verified", "refuted"}
ROLES = {"lead", "checker", "worker", "replicator"}
TASK_ID = re.compile(r"^[A-Z]+\d+[a-z]?$")
CLAIM_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,19}$")
SECRET_PATTERNS = [
    (re.compile(r"sk-ant-[A-Za-z0-9_\-]{8,}"), "[REDACTED]"),
    (re.compile(r"\bgh[pousr]_[A-Za-z0-9]{20,}"), "[REDACTED]"),
    (re.compile(r"\bgithub_pat_[A-Za-z0-9_]{20,}"), "[REDACTED]"),
    (re.compile(r"(x-access-token:)[^@\s\"']+@"), r"\1[REDACTED]@"),
    (re.compile(r"(authorization:\s*(?:basic|bearer)\s+)[A-Za-z0-9+/=._\-]+", re.IGNORECASE), r"\1[REDACTED]"),
]
INPUT_LIMIT = 2000
RESULT_LIMIT = 1500
TEXT_LIMIT = 6000


def make_redactor(secret_values):
    values = sorted({value for value in secret_values if value and len(value) >= 8}, key=len, reverse=True)

    def redact(text):
        for value in values:
            text = text.replace(value, "[REDACTED]")
        for pattern, replacement in SECRET_PATTERNS:
            text = pattern.sub(replacement, text)
        return text

    return redact


def load_messages(path):
    if not path or not path.is_file():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except ValueError:
        return []
    return [message for message in data if isinstance(message, dict)] if isinstance(data, list) else []


def last_message(messages, message_type, subtype=None):
    for message in reversed(messages):
        if message.get("type") == message_type and (subtype is None or message.get("subtype") == subtype):
            return message
    return None


def usage_from(result):
    """Token counts and cost from a Claude Code result message, summed over models."""
    if not result:
        return {}
    usage = {
        "input_tokens": 0,
        "output_tokens": 0,
        "cache_read_tokens": 0,
        "cache_write_tokens": 0,
    }
    model_usage = result.get("modelUsage")
    if isinstance(model_usage, dict) and model_usage:
        for entry in model_usage.values():
            usage["input_tokens"] += int(entry.get("inputTokens") or 0)
            usage["output_tokens"] += int(entry.get("outputTokens") or 0)
            usage["cache_read_tokens"] += int(entry.get("cacheReadInputTokens") or 0)
            usage["cache_write_tokens"] += int(entry.get("cacheCreationInputTokens") or 0)
    else:
        raw = result.get("usage") or {}
        usage["input_tokens"] = int(raw.get("input_tokens") or 0)
        usage["output_tokens"] = int(raw.get("output_tokens") or 0)
        usage["cache_read_tokens"] = int(raw.get("cache_read_input_tokens") or 0)
        usage["cache_write_tokens"] = int(raw.get("cache_creation_input_tokens") or 0)
    cost = result.get("total_cost_usd")
    usage["cost_usd"] = round(float(cost), 4) if isinstance(cost, (int, float)) else None
    usage["num_turns"] = result.get("num_turns")
    duration = result.get("duration_ms")
    usage["minutes"] = round(duration / 60000, 1) if isinstance(duration, (int, float)) else None
    usage["subtype"] = result.get("subtype")
    usage["is_error"] = bool(result.get("is_error"))
    return usage


def read_summary(path):
    """The agent's run summary, keeping only well-formed fields."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(data, dict):
        return {}
    summary = {}
    task_id = data.get("task_id")
    if isinstance(task_id, str) and TASK_ID.match(task_id.strip()):
        summary["task_id"] = task_id.strip()
    if data.get("role") in ROLES:
        summary["role"] = data["role"]
    if data.get("outcome") in OUTCOMES:
        summary["outcome"] = data["outcome"]
    claims = data.get("claims")
    if isinstance(claims, list):
        summary["claims"] = [c.strip() for c in claims if isinstance(c, str) and CLAIM_ID.match(c.strip())]
    notes = data.get("notes")
    if isinstance(notes, str) and notes.strip():
        summary["notes"] = " ".join(notes.split())[:500]
    return summary


def git(*args):
    return log_run.git(*args)


def text_of(content):
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        parts = []
        for block in content:
            if not isinstance(block, dict):
                continue
            if block.get("type") == "text":
                parts.append(block.get("text", ""))
            else:
                parts.append(f"[{block.get('type', 'content')}]")
        return "\n".join(parts)
    if content is None:
        return ""
    return json.dumps(content, ensure_ascii=False)


def clip(text, limit):
    if len(text) <= limit:
        return text
    return text[:limit] + f"\n… [{len(text) - limit:,} more characters]"


def fence(text):
    longest = max((len(run) for run in re.findall(r"`+", text)), default=0)
    ticks = "`" * max(3, longest + 1)
    return f"{ticks}\n{text}\n{ticks}"


def tool_input_text(name, data):
    if name == "Bash" and isinstance(data, dict) and "command" in data:
        return str(data["command"])
    return json.dumps(data, ensure_ascii=False, indent=1)


def render_transcript(messages, header, prompt_text):
    lines = list(header)
    if prompt_text:
        lines += ["## Prompt", "", fence(prompt_text.strip()), ""]
    lines += ["## Session", ""]
    step = 0
    for message in messages:
        kind = message.get("type")
        who = " (subagent)" if message.get("parent_tool_use_id") else ""
        if kind == "assistant":
            for block in (message.get("message") or {}).get("content") or []:
                if not isinstance(block, dict):
                    continue
                if block.get("type") == "text" and block.get("text", "").strip():
                    lines += [f"**Agent{who}:** " + clip(block["text"].strip(), TEXT_LIMIT), ""]
                elif block.get("type") == "tool_use":
                    step += 1
                    name = block.get("name", "tool")
                    lines += [
                        f"**Step {step}{who}: {name}**",
                        "",
                        fence(clip(tool_input_text(name, block.get("input")), INPUT_LIMIT)),
                        "",
                    ]
        elif kind == "user":
            content = (message.get("message") or {}).get("content")
            if not isinstance(content, list):
                continue
            for block in content:
                if isinstance(block, dict) and block.get("type") == "tool_result":
                    label = "Error" if block.get("is_error") else "Output"
                    lines += [f"*{label}{who}:*", "", fence(clip(text_of(block.get("content")), RESULT_LIMIT)), ""]
        elif kind == "result":
            final = message.get("result")
            lines += ["---", "", f"**Session ended:** {message.get('subtype', 'unknown')}.", ""]
            if isinstance(final, str) and final.strip():
                lines += ["**Final message:** " + clip(final.strip(), TEXT_LIMIT), ""]
    return "\n".join(lines) + "\n"


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--execution-file", type=pathlib.Path, help="claude-code-action's execution file")
    parser.add_argument("--summary", type=pathlib.Path, default=REPO_ROOT / ".agent" / "run-summary.json")
    parser.add_argument("--prompt-file", type=pathlib.Path, help="the prompt the agent was given")
    parser.add_argument("--task", default="", help="task the workflow picked (used if the summary has none)")
    parser.add_argument("--role", default="lead", help="role the workflow picked (used if the summary has none)")
    parser.add_argument("--project", default="helium")
    parser.add_argument("--model", required=True)
    parser.add_argument("--host", default="github-actions")
    parser.add_argument("--commit-before", default="")
    parser.add_argument("--run-id", required=True, help="GitHub Actions run ID, used to name the transcript")
    parser.add_argument("--run-url", default="")
    parser.add_argument("--worktree-dirty", choices=["yes", "no"],
                        help="whether the agent left uncommitted changes (default: read from git status now)")
    parser.add_argument("--extra-note", default="", help="sentence to add to the notes, e.g. from the workflow")
    parser.add_argument("--redact-env", default="", help="comma-separated names of variables whose values to remove")
    parser.add_argument("--raw-out", type=pathlib.Path, help="where to write a redacted copy of the execution file")
    parser.add_argument("--transcripts-dir", type=pathlib.Path, default=REPO_ROOT / "runs" / "transcripts")
    parser.add_argument("--log", type=pathlib.Path, default=log_run.DEFAULT_LOG)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    redact = make_redactor(os.environ.get(name.strip(), "") for name in args.redact_env.split(",") if name.strip())

    # Repository state as the agent left it, before this script writes anything.
    dirty = args.worktree_dirty or ("yes" if git("status", "--porcelain") else "no")
    new_commits = 0
    if args.commit_before:
        count = git("rev-list", "--count", f"{args.commit_before}..HEAD")
        new_commits = int(count) if count and count.isdigit() else 0

    messages = load_messages(args.execution_file)
    result = last_message(messages, "result")
    init = last_message(messages, "system", "init") or {}
    usage = usage_from(result)
    summary = read_summary(args.summary)

    task = summary.get("task_id") or args.task or "unknown"
    role = summary.get("role") or (args.role if args.role in ROLES else "lead")
    if "outcome" in summary:
        outcome = summary["outcome"]
    elif new_commits:
        outcome = "progress"
    elif not result or usage.get("is_error"):
        outcome = "failed"
    else:
        outcome = "no-progress"
    notes = summary.get("notes") or "The agent wrote no run summary; see the transcript."
    if not result:
        notes += " The session did not finish normally (no result message; it may have hit the time limit)."
    elif usage.get("subtype") not in (None, "success"):
        notes += f" Session ended with {usage['subtype']}."
    if args.extra_note.strip():
        notes += " " + " ".join(args.extra_note.split())

    prompt_text = ""
    if args.prompt_file and args.prompt_file.is_file():
        prompt_text = args.prompt_file.read_text(encoding="utf-8")

    def show(value, unit=""):
        return "unknown" if value is None else f"{value}{unit}"

    cost = usage.get("cost_usd")
    header = [
        f"# Agent run gha-{args.run_id}",
        "",
        "| | |",
        "|---|---|",
        f"| Task | {task} ({role}) |",
        f"| Outcome | {outcome} |",
        f"| Model | {args.model} (Claude Code {init.get('claude_code_version', 'unknown')}) |",
        f"| Started from commit | {args.commit_before or 'unknown'} |",
        f"| Workflow run | {args.run_url or 'unknown'} |",
        f"| Turns | {show(usage.get('num_turns'))} |",
        f"| Minutes | {show(usage.get('minutes'))} |",
        f"| Cost | {'unknown' if cost is None else f'${cost:,.2f}'} |",
        "",
        f"Notes: {notes}",
        "",
        f"Tool outputs are cut to {RESULT_LIMIT:,} characters and secrets are removed. "
        "The full session log is kept with the workflow run for 90 days.",
        "",
    ]

    args.transcripts_dir.mkdir(parents=True, exist_ok=True)
    transcript = args.transcripts_dir / f"gha-{args.run_id}.md"
    transcript.write_text(redact(render_transcript(messages, header, prompt_text)), encoding="utf-8")
    if args.raw_out and messages:
        args.raw_out.parent.mkdir(parents=True, exist_ok=True)
        args.raw_out.write_text(redact(json.dumps(messages, ensure_ascii=False, indent=1)), encoding="utf-8")

    try:
        transcript_arg = str(transcript.relative_to(REPO_ROOT))
    except ValueError:
        transcript_arg = str(transcript)
    log_args = [
        "--project", args.project,
        "--milestone", task,
        "--role", role,
        "--model", args.model,
        "--host", args.host,
        "--outcome", outcome,
        "--transcript", transcript_arg,
        "--worktree-dirty", dirty,
        "--notes=" + redact(notes),
        "--log", str(args.log),
    ]
    if args.run_url:
        log_args += ["--run-url", args.run_url]
    if args.commit_before:
        log_args += ["--commit-before", args.commit_before]
    if args.prompt_file and args.prompt_file.is_file():
        log_args += ["--prompt-file", str(args.prompt_file)]
    for key in ("input_tokens", "output_tokens", "cache_read_tokens", "cache_write_tokens"):
        if result:
            log_args += ["--" + key.replace("_", "-"), str(usage[key])]
    if cost is not None:
        log_args += ["--cost-usd", str(cost)]
    if summary.get("claims"):
        log_args += ["--claims", *summary["claims"]]

    # log_run resolves the transcript path from the working directory.
    previous = os.getcwd()
    os.chdir(REPO_ROOT)
    try:
        return log_run.main(log_args)
    finally:
        os.chdir(previous)


if __name__ == "__main__":
    sys.exit(main())
