#!/usr/bin/env python3
"""Append one agent-run record to the project's run log (JSON Lines).

Every agent session that changes the repository adds a record, so each claim
in CLAIMS.md can be traced to the run that produced it. See runs/README.md.
"""

import argparse
import datetime
import hashlib
import json
import pathlib
import subprocess
import sys
import uuid

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DEFAULT_LOG = REPO_ROOT / "runs" / "log.jsonl"


def git(*args):
    """Return git's output for this repository, or None outside a git repository."""
    try:
        result = subprocess.run(
            ["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    return result.stdout.strip()


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def existing_file(value):
    path = pathlib.Path(value)
    if not path.is_file():
        raise argparse.ArgumentTypeError(f"no such file: {value}")
    return path


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, choices=["helium", "aklt", "shared"])
    parser.add_argument("--milestone", required=True, help="for example H-B, H-0, W1, W2, V")
    parser.add_argument("--role", required=True, choices=["lead", "checker", "worker", "replicator"])
    parser.add_argument(
        "--model",
        required=True,
        help="exact model ID (e.g. claude-fable-5-2), or open-weight name, revision and quantization",
    )
    parser.add_argument("--effort", help="effort level, if the model has one")
    parser.add_argument("--host", required=True, help="machine, e.g. dgx-spark or a cloud instance type")
    parser.add_argument("--run-url", help="link to the job that ran the session, e.g. a GitHub Actions run")
    parser.add_argument("--prompt-file", type=existing_file, help="file holding the task prompt")
    parser.add_argument("--input-tokens", type=int)
    parser.add_argument("--output-tokens", type=int)
    parser.add_argument("--cache-read-tokens", type=int)
    parser.add_argument("--cache-write-tokens", type=int)
    parser.add_argument("--cost-usd", type=float)
    parser.add_argument("--commit-before", help="commit the run started from")
    parser.add_argument(
        "--claims", nargs="*", default=[], help="claim IDs from CLAIMS.md this run created or changed"
    )
    parser.add_argument(
        "--outcome", required=True, choices=["progress", "no-progress", "failed", "verified", "refuted"]
    )
    parser.add_argument("--transcript", type=existing_file, help="saved transcript, secrets removed")
    parser.add_argument(
        "--worktree-dirty",
        choices=["yes", "no"],
        help="whether the session left uncommitted changes (default: read from git status)",
    )
    parser.add_argument("--notes", default="", help="one or two sentences")
    parser.add_argument("--log", type=pathlib.Path, default=DEFAULT_LOG, help="log file to append to")
    return parser.parse_args(argv)


def build_record(args):
    if args.worktree_dirty:
        dirty = args.worktree_dirty == "yes"
    else:
        status = git("status", "--porcelain")
        dirty = bool(status) if status is not None else None
    return {
        "run_id": uuid.uuid4().hex,
        "logged_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "project": args.project,
        "milestone": args.milestone,
        "role": args.role,
        "model": args.model,
        "effort": args.effort,
        "host": args.host,
        "run_url": args.run_url,
        "prompt_file": str(args.prompt_file) if args.prompt_file else None,
        "prompt_sha256": sha256_of(args.prompt_file) if args.prompt_file else None,
        "input_tokens": args.input_tokens,
        "output_tokens": args.output_tokens,
        "cache_read_tokens": args.cache_read_tokens,
        "cache_write_tokens": args.cache_write_tokens,
        "cost_usd": args.cost_usd,
        "commit_before": args.commit_before,
        "commit_after": git("rev-parse", "HEAD"),
        "worktree_dirty": dirty,
        "claims": args.claims,
        "outcome": args.outcome,
        "transcript": str(args.transcript) if args.transcript else None,
        "transcript_sha256": sha256_of(args.transcript) if args.transcript else None,
        "notes": args.notes,
    }


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    record = build_record(args)
    args.log.parent.mkdir(parents=True, exist_ok=True)
    with open(args.log, "a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    print(record["run_id"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
