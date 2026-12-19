"""Tests for the scheduled-run tools: tools/agent_preflight.py and tools/record_actions_run.py."""

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import agent_preflight as pf  # noqa: E402
import record_actions_run as rec  # noqa: E402

SAMPLE_TASKS = """# Task queue

## Setup phase

### S1 — First `setup`
- Status: done
- Prerequisites: none

### S2 — Second `setup`
- Status: todo
- Prerequisites: S1

### S3 — Third `setup` `checker`
- Status: in progress
- Prerequisites: S1

### S4 — Heavy `setup` `needs-spark`
- Status: todo
- Prerequisites: none

### S5 — Waiting `setup`
- Status: todo
- Prerequisites: S2, S3

## After the preregistration is posted

### R1 — Research task
- Status: todo
- Prerequisites: S1

### R2 — Blocked task
- Status: blocked (preregistration)
- Prerequisites: S1
"""

FAKE_KEY = "sk-ant-api03-" + "x" * 40
FAKE_GITHUB_TOKEN = "ghs_" + "A" * 36


# --- agent_preflight -------------------------------------------------------


def test_parse_tasks():
    tasks = {task.id: task for task in pf.parse_tasks(SAMPLE_TASKS)}
    assert list(tasks) == ["S1", "S2", "S3", "S4", "S5", "R1", "R2"]
    assert tasks["S3"].title == "Third"
    assert tasks["S3"].tags == ["setup", "checker"]
    assert tasks["S3"].role == "checker" and tasks["S2"].role == "lead"
    assert tasks["S1"].prereqs == [] and tasks["S5"].prereqs == ["S2", "S3"]
    assert tasks["R2"].status == "blocked"


def test_eligibility_rules():
    tasks = pf.parse_tasks(SAMPLE_TASKS)
    # In-progress first; S4 waits for the Spark; S5 waits for S2 and S3; R1 waits for the preregistration.
    assert [task.id for task in pf.eligible_tasks(tasks, preregistered=False)] == ["S3", "S2"]
    assert [task.id for task in pf.eligible_tasks(tasks, preregistered=True)] == ["S3", "S2", "R1"]


def test_gate_tasks_are_never_taken_and_hold_their_dependents():
    text = """### G9 — A gate `gate`
- Status: todo
- Prerequisites: none

### W9 — Work after the gate
- Status: todo
- Prerequisites: G9
"""
    tasks = pf.parse_tasks(text)
    assert pf.eligible_tasks(tasks, preregistered=True) == []
    passed = pf.parse_tasks(text.replace("Status: todo\n- Prerequisites: none", "Status: done\n- Prerequisites: none"))
    assert [task.id for task in pf.eligible_tasks(passed, preregistered=True)] == ["W9"]


def test_decide():
    tasks = pf.parse_tasks(SAMPLE_TASKS)
    run, reason, _ = pf.decide(tasks, False, has_key=False, spend=0.0, cap=2000.0)
    assert not run and "CLAUDE_CODE_OAUTH_TOKEN" in reason
    run, reason, _ = pf.decide(tasks, False, has_key=True, spend=2000.0, cap=2000.0)
    assert not run and "cap" in reason
    run, _, task = pf.decide(tasks, False, has_key=True, spend=10.0, cap=2000.0)
    assert run and task.id == "S3"
    run, reason, _ = pf.decide(tasks, False, has_key=True, spend=0.0, cap=2000.0, local_minutes=20.0)
    assert not run and "outside GitHub Actions" in reason
    run, _, _ = pf.decide(tasks, False, has_key=True, spend=0.0, cap=2000.0, local_minutes=120.0)
    assert run
    finished = pf.parse_tasks(SAMPLE_TASKS.replace("Status: todo", "Status: done").replace("Status: in progress", "Status: done"))
    run, reason, _ = pf.decide(finished, False, has_key=True, spend=0.0, cap=2000.0)
    assert not run and "preregistration" in reason


def test_preregistration_detected_only_from_osf_doi():
    assert pf.is_preregistered("Preregistration: https://doi.org/10.17605/OSF.IO/AB12C")
    assert not pf.is_preregistered("Post PREREGISTRATION.md on OSF Registries and add its DOI here")


def test_logged_spend(tmp_path):
    log = tmp_path / "log.jsonl"
    log.write_text('{"cost_usd": 1.5}\n{"cost_usd": null}\nnot json\n[1]\n{"cost_usd": 2}\n')
    assert pf.logged_spend(log) == 3.5
    assert pf.logged_spend(tmp_path / "missing.jsonl") == 0.0


def test_main_writes_github_output(tmp_path, monkeypatch):
    tasks = tmp_path / "TASKS.md"
    tasks.write_text(SAMPLE_TASKS, encoding="utf-8")
    readme = tmp_path / "README.md"
    readme.write_text("No DOI yet.", encoding="utf-8")
    output = tmp_path / "github_output"
    monkeypatch.setenv("GITHUB_OUTPUT", str(output))
    monkeypatch.delenv("GITHUB_STEP_SUMMARY", raising=False)
    monkeypatch.setattr(pf, "minutes_since_local_commit", lambda: None)
    pf.main(["--tasks", str(tasks), "--readme", str(readme), "--log", str(tmp_path / "log.jsonl"), "--cap-usd", "100"])
    values = dict(line.split("=", 1) for line in output.read_text().splitlines())
    assert values["run"] == "true" and values["task"] == "S3" and values["role"] == "checker"
    assert re.fullmatch(r"\d\d:\d\d", values["deadline"])


def test_real_task_queue_is_well_formed():
    """The pre-check depends on this format, so a malformed edit to TASKS.md fails here."""
    tasks = pf.parse_tasks((ROOT / "helium" / "TASKS.md").read_text(encoding="utf-8"))
    ids = [task.id for task in tasks]
    assert ids and len(ids) == len(set(ids))
    for task in tasks:
        assert task.status in {"todo", "in progress", "done", "blocked"}, task.id
        assert all(prereq in ids for prereq in task.prereqs), task.id


# --- record_actions_run ----------------------------------------------------


def execution_messages():
    return [
        {"type": "system", "subtype": "init", "claude_code_version": "9.9.9", "model": "claude-opus-5-5"},
        {"type": "assistant", "message": {"content": [
            {"type": "text", "text": "Starting S1."},
            {"type": "tool_use", "id": "t1", "name": "Bash", "input": {"command": "git remote -v"}},
        ]}},
        {"type": "user", "message": {"content": [
            {"type": "tool_result", "tool_use_id": "t1",
             "content": f"origin https://x-access-token:{FAKE_GITHUB_TOKEN}@github.com/o/r.git (fetch)"},
        ]}},
        {"type": "assistant", "message": {"content": [
            {"type": "tool_use", "id": "t2", "name": "Bash", "input": {"command": f"echo {FAKE_KEY}"}},
        ]}},
        {"type": "user", "message": {"content": [
            {"type": "tool_result", "tool_use_id": "t2", "content": [{"type": "text", "text": FAKE_KEY}]},
        ]}},
        {
            "type": "result", "subtype": "success", "is_error": False, "num_turns": 3, "duration_ms": 120000,
            "total_cost_usd": 1.2345,
            "usage": {"input_tokens": 1, "output_tokens": 2, "cache_read_input_tokens": 3, "cache_creation_input_tokens": 4},
            "modelUsage": {
                "claude-opus-5-5": {"inputTokens": 100, "outputTokens": 50, "cacheReadInputTokens": 1000,
                                    "cacheCreationInputTokens": 200, "costUSD": 1.2},
                "claude-haiku-5-5": {"inputTokens": 10, "outputTokens": 5, "cacheReadInputTokens": 0,
                                     "cacheCreationInputTokens": 0, "costUSD": 0.0345},
            },
            "result": "Done with S1.",
        },
    ]


def test_record_run(tmp_path, monkeypatch):
    execution = tmp_path / "execution.json"
    execution.write_text(json.dumps(execution_messages()), encoding="utf-8")
    summary = tmp_path / "summary.json"
    summary.write_text(json.dumps({
        "task_id": "S1", "role": "lead", "outcome": "progress",
        "claims": ["T-002", "not a claim id!"], "notes": "Pinned the environment.",
    }), encoding="utf-8")
    prompt = tmp_path / "prompt.txt"
    prompt.write_text("Do S1.", encoding="utf-8")
    log = tmp_path / "log.jsonl"
    raw = tmp_path / "raw.json"
    monkeypatch.setenv("FAKE_SECRET", FAKE_KEY)

    status = rec.main([
        "--execution-file", str(execution), "--summary", str(summary), "--prompt-file", str(prompt),
        "--task", "S9", "--role", "checker", "--model", "claude-opus-5-5", "--run-id", "123",
        "--run-url", "https://github.com/o/r/actions/runs/123", "--redact-env", "FAKE_SECRET",
        "--raw-out", str(raw), "--transcripts-dir", str(tmp_path / "transcripts"), "--log", str(log),
    ])
    assert status == 0

    record = json.loads(log.read_text().splitlines()[-1])
    # The agent's summary wins over the workflow's guess.
    assert (record["milestone"], record["role"], record["outcome"]) == ("S1", "lead", "progress")
    assert record["claims"] == ["T-002"]
    # Usage is summed over models.
    assert (record["input_tokens"], record["output_tokens"]) == (110, 55)
    assert (record["cache_read_tokens"], record["cache_write_tokens"]) == (1000, 200)
    assert record["cost_usd"] == 1.2345
    assert record["host"] == "github-actions" and record["run_url"].endswith("/123")
    assert record["prompt_sha256"] and record["transcript_sha256"]

    transcript = (tmp_path / "transcripts" / "gha-123.md").read_text()
    assert "Do S1." in transcript and "Starting S1." in transcript and "$1.23" in transcript
    for text in (transcript, raw.read_text(), log.read_text()):
        assert FAKE_KEY not in text and FAKE_GITHUB_TOKEN not in text


def test_record_run_without_summary_or_result(tmp_path):
    log = tmp_path / "log.jsonl"
    rec.main([
        "--execution-file", str(tmp_path / "missing.json"), "--summary", str(tmp_path / "missing-summary.json"),
        "--task", "S2", "--role", "lead", "--model", "claude-opus-5-5", "--run-id", "7",
        "--transcripts-dir", str(tmp_path / "transcripts"), "--log", str(log),
    ])
    record = json.loads(log.read_text())
    assert (record["milestone"], record["outcome"], record["cost_usd"]) == ("S2", "failed", None)
    assert "did not finish normally" in record["notes"]


def test_redaction_patterns():
    redact = rec.make_redactor([])
    assert redact("https://x-access-token:abc123@github.com/o/r") == "https://x-access-token:[REDACTED]@github.com/o/r"
    assert "sk-ant-" not in redact("key sk-ant-abcdefghijkl")
    assert "ghp_" not in redact("token ghp_" + "a" * 36)
    assert redact("AUTHORIZATION: basic dXNlcjpwYXNz") == "AUTHORIZATION: basic [REDACTED]"


def test_review_tasks_are_skipped_by_the_chain():
    review = pf.Task("RV1", "Review", ["waived", "review"], 0)
    review.status = "todo"
    nxt = pf.Task("H9", "Next", ["waived"], 1)
    nxt.status = "todo"
    assert [t.id for t in pf.eligible_tasks([review, nxt], False)] == ["H9"]


def test_paused_in_progress_task_is_skipped():
    paused = pf.Task("H2", "Paused", ["waived", "paused"], 0)
    paused.status = "in progress"
    nxt = pf.Task("R1", "Next", [], 1)
    nxt.status = "todo"
    assert [t.id for t in pf.eligible_tasks([paused, nxt], True)] == ["R1"]


def test_fable_tag_selects_fable_model():
    r3 = pf.Task("R3", "Gate", ["fable"], 0)
    r1 = pf.Task("R1", "Bound", [], 1)
    assert pf.task_model(r3) == "claude-fable-5-2"
    assert pf.task_model(r1) == ""
    assert pf.task_model(None) == ""


def test_high_tag_selects_high_effort():
    h5 = pf.Task("H5", "Routine", ["waived", "high"], 0)
    r3 = pf.Task("R3", "Gate", ["fable"], 1)
    assert pf.task_effort(h5) == "high"
    assert pf.task_effort(r3) == ""


def test_fable_tasks_wait_while_fable_is_unavailable(monkeypatch):
    fable = pf.Task("R9", "Fable task", ["waived", "fable"], 0)
    fable.status = "todo"
    other = pf.Task("H9", "Other task", ["waived"], 1)
    other.status = "todo"
    monkeypatch.setenv("FABLE_UNAVAILABLE_UNTIL", "2999-01-01T00:00:00Z")
    _, _, task = pf.decide([fable, other], False, has_key=True, spend=0.0, cap=2000.0)
    assert task.id == "H9"
    monkeypatch.setenv("FABLE_UNAVAILABLE_UNTIL", "2000-01-01T00:00:00Z")
    _, _, task = pf.decide([fable, other], False, has_key=True, spend=0.0, cap=2000.0)
    assert task.id == "R9"
    monkeypatch.setenv("FABLE_UNAVAILABLE_UNTIL", "")
    _, _, task = pf.decide([fable, other], False, has_key=True, spend=0.0, cap=2000.0)
    assert task.id == "R9"
