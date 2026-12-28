"""How tools/agent_preflight.py treats task W3c under two ways of pausing it (W3c run 138).

Since run 110 the W3c runs have asked the owner whether to pause W3c until the DGX Spark
has run its sub-tasks W3c2 and W3c4. This script shows, on copies of helium/TASKS.md held
in memory (the file is never written), what the task picker would do:

1. as stored;
2. with the tag `paused` added to W3c's heading (the picker skips tasks so tagged, "set
   aside by the owner");
3. with W3c's prerequisites "W3, W3c2, W3c4" (a natural way to make W3c wait for the Spark);
4. with W3c's status "blocked (...)" (W3c run 139: CLAUDE.md's statuses include "blocked
   (why)", and the picker takes only `todo` and `in progress`).

For each it also says what the chain would take instead of W3c, with Fable available and
with tasks tagged `fable` skipped (as while $FABLE_UNAVAILABLE_UNTIL is in the future): how
many other tasks are eligible, and whether the first of them belongs to W3's own family (W3
or its sub-task W3b, the lead's record), whose commit subjects a resumed blind W3c run
would see in its start-up context (W3c run 139, NOTES.md section 158).

It prints only booleans, counts and the IDs of W3c's own family of tasks, never another
task's ID, title or text, so that a blind W3c run may run it (NOTES.md section 157).

    python3 helium/checks/w3c/pause_check.py
"""
import pathlib
import sys

REPO = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import agent_preflight as ap  # noqa: E402

FAMILY = ("W3c", "W3c2", "W3c3", "W3c4")
LEAD_FAMILY = ("W3", "W3b")
HEADING = "### W3c — Blind check of W3 `checker`"
PREREQS = "- Prerequisites: W3"
STATUS = "- Status: in progress"
BLOCKED = "- Status: blocked (until W3c2 and W3c4 are done on the DGX Spark)"


def facts(text, preregistered, skip_tags=()):
    tasks = ap.parse_tasks(text)
    ids = {task.id for task in tasks}
    eligible = ap.eligible_tasks(tasks, preregistered, skip_tags)
    others = [task for task in eligible if task.id != "W3c"]
    w3c = [task for task in tasks if task.id == "W3c"]
    return {
        "parsed as tasks": {i: i in ids for i in FAMILY},
        "W3c prerequisites read": w3c[0].prereqs if w3c else None,
        "W3c eligible": any(task.id == "W3c" for task in eligible),
        "W3c first eligible": bool(eligible) and eligible[0].id == "W3c",
        "other tasks eligible": len(others),
        "first other task in W3's family": bool(others) and others[0].id in LEAD_FAMILY,
    }


def variants(text):
    """The stored text, W3c's heading with `paused`, its prerequisites W3, W3c2, W3c4, and its status blocked."""
    lines = text.split("\n")
    if lines.count(HEADING) != 1:
        raise SystemExit(f"W3c's heading is not {HEADING!r} exactly once; nothing checked")
    i = lines.index(HEADING)
    j = next((k for k in range(i + 1, min(i + 6, len(lines))) if lines[k].startswith("- Prerequisites:")), None)
    if j is None or lines[j] != PREREQS:
        raise SystemExit(f"W3c's prerequisites line is not {PREREQS!r}; nothing checked")
    end = next((k for k in range(i + 1, len(lines)) if lines[k].startswith("#")), len(lines))
    s = next((k for k in range(i + 1, min(i + 6, end)) if lines[k].startswith("- Status:")), None)
    if s is None or not (lines[s] == STATUS or lines[s].startswith(STATUS + " (")):
        raise SystemExit(f"W3c's status line does not start with {STATUS!r}; nothing checked")
    paused = lines[:i] + [HEADING + " `paused`"] + lines[i + 1:]
    waiting = lines[:j] + ["- Prerequisites: W3, W3c2, W3c4"] + lines[j + 1:]
    blocked = lines[:s] + [BLOCKED] + lines[s + 1:]
    return {
        "as stored": text,
        "tag `paused` added to W3c's heading": "\n".join(paused),
        "W3c's prerequisites W3, W3c2, W3c4": "\n".join(waiting),
        "W3c's status blocked": "\n".join(blocked),
    }


def main():
    text = (REPO / "helium" / "TASKS.md").read_text(encoding="utf-8")
    preregistered = ap.is_preregistered((REPO / "README.md").read_text(encoding="utf-8"))
    print(f"preregistered: {preregistered}")
    results, no_fable = {}, {}
    for name, variant in variants(text).items():
        results[name] = facts(variant, preregistered)
        no_fable[name] = facts(variant, preregistered, ("fable",))
        print(f"{name}: {results[name]}")
        print(f"  with tasks tagged `fable` skipped: {no_fable[name]}")
    print(f"TASK_ID on 'W3, W3c2, W3c4': {ap.TASK_ID.findall('W3, W3c2, W3c4')}")
    print(f"TASK_HEADING matches '### W3c2 — x': {bool(ap.TASK_HEADING.match('### W3c2 — x'))}")
    pause_works = not results["tag `paused` added to W3c's heading"]["W3c eligible"]
    prereqs_work = not results["W3c's prerequisites W3, W3c2, W3c4"]["W3c eligible"]
    blocked_works = not results["W3c's status blocked"]["W3c eligible"]
    print(f"the tag `paused` stops W3c: {pause_works}")
    print(f"prerequisites W3c2 and W3c4 stop W3c: {prereqs_work}")
    print(f"the status blocked stops W3c: {blocked_works}")
    for label, res in (("Fable available", results), ("tasks tagged `fable` skipped", no_fable)):
        r = res["tag `paused` added to W3c's heading"]
        n, lead_next = r["other tasks eligible"], r["first other task in W3's family"]
        print(f"with W3c set aside ({label}): other tasks eligible {n}, "
              f"the chain's next task in W3's family (W3, W3b): {lead_next}")


if __name__ == "__main__":
    main()
