"""Print one task's entry of helium/TASKS.md and nothing else (W3c run 3).

W3c runs 1 to 3 each broke the blind rule with their first commands, before they had read it: by printing a guessed
line range of the task list, a `grep` of it, the end of the journal, or an unfiltered `git log`. This prints only the
lines from the heading `### <ID> ` up to, not including, the next `### ` heading.

Run:  python3 helium/checks/w3c/print_entry.py W3c
"""
import os
import sys


def entry(task_id, path=None):
    if path is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "TASKS.md")
    lines = open(path, encoding="utf-8").read().split("\n")
    starts = [i for i, line in enumerate(lines) if line.startswith(f"### {task_id} ")]
    if len(starts) != 1:
        raise SystemExit(f"{len(starts)} headings for {task_id}; nothing printed")
    s = starts[0]
    e = next((i for i in range(s + 1, len(lines)) if lines[i].startswith("### ") or lines[i].startswith("## ")),
             len(lines))
    return lines[s:e]


if __name__ == "__main__":
    print("\n".join(entry(sys.argv[1] if len(sys.argv) > 1 else "W3c")))
