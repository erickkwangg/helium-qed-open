#!/usr/bin/env python3
"""Decide whether a scheduled agent run should start, and which task it takes.

The GitHub Actions workflow runs this before any model call, so a run with
nothing to do costs nothing. It applies the task rules in CLAUDE.md:

- A task is eligible when its status is `todo` or `in progress` and all its
  prerequisites are `done`.
- Until README.md records an OSF DOI for the preregistration, only tasks
  tagged `setup` or `waived` (a recorded deviation) are eligible.
- Tasks tagged `needs-spark` wait for the DGX Spark.
- Tasks tagged `local` are being worked on a local machine; cloud runs skip them.
- Tasks tagged `review` run only in the separate review workflow
  (.github/workflows/helium-review.yml); the task chain skips them.
- Tasks tagged `paused` were set aside by the owner; the chain skips them
  even when they are `in progress`.
- Tasks tagged `gate` are decisions only the humans make (CLAUDE.md: gates
  belong to humans); the chain never takes them. A task that lists a gate as a
  prerequisite waits until the owner sets the gate's status to `done`.
- A task tagged `fable` runs on Claude Fable 5.2 instead of the workflow's
  default model (output `model`; empty means the default).
- While the time in $FABLE_UNAVAILABLE_UNTIL (ISO 8601, UTC) is in the future,
  tasks tagged `fable` are skipped: Fable's usage limit is reached and a run
  would fail at once. The chain moves on to the next eligible task.
- A task tagged `high` runs at "high" effort instead of the workflow's
  default (output `effort`; empty means the default).
- An `in progress` task comes before any `todo` task; otherwise file order.

It also stops runs once the API spend logged in runs/log.jsonl reaches a cap
(default $18,000, the registered six-month API total; it was $2,000, the
expert gate, until DEVIATIONS.md D-015).

Results go to stdout, and to $GITHUB_OUTPUT and $GITHUB_STEP_SUMMARY when set.
"""

import argparse
import datetime
import json
import os
import pathlib
import re
import subprocess
import sys
import time

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
TASKS_FILE = REPO_ROOT / "helium" / "TASKS.md"
README_FILE = REPO_ROOT / "README.md"
LOG_FILE = REPO_ROOT / "runs" / "log.jsonl"
DEFAULT_CAP_USD = 18000.0  # D-015: the registered six-month total (PREREGISTRATION.md section 5); was 2000, the expert gate
# A run waits while a local session is pushing work, so two agents don't take the same task.
LOCAL_ACTIVE_MINUTES = 90
BOT_AUTHORS = ("claude[bot]", "github-actions[bot]")

TASK_HEADING = re.compile(r"^###\s+(?P<id>[A-Z]+\d+[a-z]?)\s+[—–-]\s+(?P<rest>.+?)\s*$")
TAG = re.compile(r"`([a-z][a-z0-9-]*)`")
TASK_ID = re.compile(r"\b[A-Z]+\d+[a-z]?\b")
OSF_DOI = re.compile(r"10\.17605/OSF\.IO/[A-Z0-9]+", re.IGNORECASE)


class Task:
    def __init__(self, task_id, title, tags, order):
        self.id = task_id
        self.title = title
        self.tags = tags
        self.order = order
        self.status = None
        self.prereqs = []

    @property
    def role(self):
        return "checker" if "checker" in self.tags else "lead"


def normalize_status(text):
    """'blocked (preregistration)' -> 'blocked'; 'In progress' -> 'in progress'."""
    return text.split("(")[0].strip().lower()


def parse_tasks(text):
    tasks = []
    current = None
    for line in text.splitlines():
        heading = TASK_HEADING.match(line)
        if heading:
            rest = heading.group("rest")
            tags = TAG.findall(rest)
            title = TAG.sub("", rest).strip()
            current = Task(heading.group("id"), title, tags, len(tasks))
            tasks.append(current)
            continue
        if line.startswith("#"):
            current = None
            continue
        if current is None:
            continue
        stripped = line.strip()
        if stripped.startswith("- Status:"):
            current.status = normalize_status(stripped[len("- Status:"):])
        elif stripped.startswith("- Prerequisites:"):
            value = stripped[len("- Prerequisites:"):].strip()
            current.prereqs = [] if value.lower() == "none" else TASK_ID.findall(value)
    return tasks


def fable_unavailable(now=None):
    """True while $FABLE_UNAVAILABLE_UNTIL (ISO 8601) is in the future."""
    until = os.environ.get("FABLE_UNAVAILABLE_UNTIL", "").strip()
    if not until:
        return False
    try:
        until_dt = datetime.datetime.fromisoformat(until.replace("Z", "+00:00"))
    except ValueError:
        return False
    if until_dt.tzinfo is None:
        until_dt = until_dt.replace(tzinfo=datetime.timezone.utc)
    now = now or datetime.datetime.now(datetime.timezone.utc)
    return now < until_dt


def eligible_tasks(tasks, preregistered, skip_tags=()):
    done = {task.id for task in tasks if task.status == "done"}
    eligible = [
        task
        for task in tasks
        if task.status in ("todo", "in progress")
        and "needs-spark" not in task.tags
        and "local" not in task.tags
        and "review" not in task.tags
        and "paused" not in task.tags
        and "gate" not in task.tags
        and not any(tag in task.tags for tag in skip_tags)
        and (preregistered or "setup" in task.tags or "waived" in task.tags)
        and all(prereq in done for prereq in task.prereqs)
    ]
    eligible.sort(key=lambda task: (task.status != "in progress", task.order))
    return eligible


def is_preregistered(readme_text):
    return bool(OSF_DOI.search(readme_text))


def logged_spend(log_path):
    """Total cost_usd over all records in the run log; unreadable lines are skipped."""
    total = 0.0
    if not log_path.is_file():
        return total
    for line in log_path.read_text(encoding="utf-8").splitlines():
        try:
            cost = json.loads(line).get("cost_usd")
        except (ValueError, AttributeError):
            continue
        if isinstance(cost, (int, float)):
            total += float(cost)
    return total


def head_commit():
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def minutes_since_local_commit(bots=BOT_AUTHORS):
    """Minutes since the newest commit not made by GitHub Actions, or None if there is none."""
    try:
        log = subprocess.run(
            ["git", "log", "-n", "200", "--format=%ct%x09%an"],
            cwd=REPO_ROOT, capture_output=True, text=True, check=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    for line in log.splitlines():
        stamp, _, author = line.partition("\t")
        if author not in bots and stamp.isdigit():
            return (time.time() - int(stamp)) / 60
    return None


def decide(tasks, preregistered, has_key, spend, cap, local_minutes=None):
    """Return (run, reason, task)."""
    if not has_key:
        return (
            False,
            "No credentials: set the CLAUDE_CODE_OAUTH_TOKEN repository secret (from `claude setup-token`, "
            "runs on the Claude subscription) or ANTHROPIC_API_KEY.",
            None,
        )
    if local_minutes is not None and local_minutes < LOCAL_ACTIVE_MINUTES:
        return (
            False,
            f"Someone pushed outside GitHub Actions {local_minutes:.0f} minutes ago. "
            f"Waiting until {LOCAL_ACTIVE_MINUTES} minutes have passed, so two agents don't take the same task.",
            None,
        )
    if spend >= cap:
        return (
            False,
            f"Logged API spend ${spend:,.2f} has reached the ${cap:,.0f} cap. "
            "A person must review before more spending (raise AGENT_SPEND_CAP_USD to continue).",
            None,
        )
    eligible = eligible_tasks(tasks, preregistered, ("fable",) if fable_unavailable() else ())
    if not eligible:
        if preregistered:
            return False, "No eligible task in helium/TASKS.md.", None
        return (
            False,
            "No eligible setup task. The project is waiting for the preregistration (OSF DOI in README.md).",
            None,
        )
    task = eligible[0]
    return True, f"Next eligible task: {task.id} ({task.status}).", task


MODEL_TAGS = {"fable": "claude-fable-5-2"}


def task_model(task):
    """Model ID a task's tags ask for, or "" for the workflow default."""
    for tag, model in MODEL_TAGS.items():
        if task is not None and tag in task.tags:
            return model
    return ""


EFFORT_TAGS = ("high",)


def task_effort(task):
    """Effort a task's tags ask for, or "" for the workflow default."""
    for tag in EFFORT_TAGS:
        if task is not None and tag in task.tags:
            return tag
    return ""


def write_github_files(outputs, summary):
    output_path = os.environ.get("GITHUB_OUTPUT")
    if output_path:
        with open(output_path, "a", encoding="utf-8") as handle:
            for key, value in outputs.items():
                handle.write(f"{key}={value}\n")
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with open(summary_path, "a", encoding="utf-8") as handle:
            handle.write(summary + "\n")


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--has-key", choices=["true", "false"], default="true",
                        help="whether a credential secret (CLAUDE_CODE_OAUTH_TOKEN or ANTHROPIC_API_KEY) is set")
    parser.add_argument("--ignore-local-activity", action="store_true",
                        help="run even if someone pushed outside GitHub Actions recently")
    parser.add_argument("--session-minutes", type=int, default=80,
                        help="minutes the agent has before it must wrap up")
    parser.add_argument("--cap-usd", type=float,
                        help="spend cap; default $AGENT_SPEND_CAP_USD, else 18000")
    parser.add_argument("--tasks", type=pathlib.Path, default=TASKS_FILE)
    parser.add_argument("--readme", type=pathlib.Path, default=README_FILE)
    parser.add_argument("--log", type=pathlib.Path, default=LOG_FILE)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    cap = args.cap_usd
    if cap is None:
        try:
            cap = float(os.environ.get("AGENT_SPEND_CAP_USD") or DEFAULT_CAP_USD)
        except ValueError:
            cap = DEFAULT_CAP_USD

    tasks = parse_tasks(args.tasks.read_text(encoding="utf-8"))
    preregistered = is_preregistered(args.readme.read_text(encoding="utf-8"))
    spend = logged_spend(args.log)
    run, reason, task = decide(
        tasks, preregistered, args.has_key == "true", spend, cap,
        None if args.ignore_local_activity else minutes_since_local_commit(),
    )

    now = datetime.datetime.now(datetime.timezone.utc)
    deadline = (now + datetime.timedelta(minutes=args.session_minutes)).strftime("%H:%M")
    outputs = {
        "run": "true" if run else "false",
        "reason": reason,
        "task": task.id if task else "",
        "role": task.role if task else "",
        "model": task_model(task) if run else "",
        "effort": task_effort(task) if run else "",
        "deadline": deadline,
        "commit_before": head_commit(),
        "spend_usd": f"{spend:.2f}",
    }
    if run:
        summary = (
            f"### Agent run: {task.id} ({task.role})\n\n"
            f"{task.title}. Spend logged so far: ${spend:,.2f} of the ${cap:,.0f} cap. "
            f"The agent wraps up by {deadline} UTC."
        )
    else:
        summary = f"### Agent run skipped\n\n{reason}"
        # Shows as a warning on the run page, so a skipped run is noticed.
        print(f"::warning::Agent run skipped: {reason}")
    write_github_files(outputs, summary)
    for key, value in outputs.items():
        print(f"{key}: {value}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
