# Run log

Every agent session that changes this repository appends one record to `runs/log.jsonl` using `tools/log_run.py`. Saved transcripts, with secrets removed, go in `runs/transcripts/<run_id>.md`.

## GitHub Actions runs

The scheduled workflow (`.github/workflows/helium-agent.yml`) writes the record itself once the agent's session ends, using `tools/record_actions_run.py`:

- Token counts and cost are exact, taken from Claude Code's own session result.
- Task, role, outcome, claims and notes come from the summary the agent writes to `.agent/run-summary.json`. Without a summary, the outcome is `progress` if the session made commits, and otherwise `failed` or `no-progress`.
- The transcript is `runs/transcripts/gha-<Actions run ID>.md`, with tool output cut to 1,500 characters. The full session log, also with secrets removed, is kept as a workflow artifact for 90 days.

## Fields

| Field | Meaning |
|---|---|
| `run_id` | Random ID, printed by the script |
| `logged_at_utc` | When the record was written |
| `project` | `helium`, `aklt` or `shared` |
| `milestone` | For example `H-B`, `H-0`, `W1`, `W2`, `V` |
| `role` | `lead`, `checker`, `worker` or `replicator` |
| `model` | Exact model ID (for example `claude-fable-5-2`), or an open-weight model's name, revision and quantization |
| `effort` | Effort level, if the model has one |
| `host` | Machine, for example `dgx-spark`, `github-actions` or a cloud instance type |
| `run_url` | Link to the job that ran the session, such as a GitHub Actions run |
| `prompt_file`, `prompt_sha256` | The task prompt and its fingerprint |
| `input_tokens`, `output_tokens`, `cache_read_tokens`, `cache_write_tokens`, `cost_usd` | Usage, from the API response or billing |
| `commit_before`, `commit_after`, `worktree_dirty` | Repository state before and after the run, and whether uncommitted changes remained |
| `claims` | Claim IDs from `CLAIMS.md` that the run created or changed |
| `outcome` | `progress`, `no-progress`, `failed`, `verified` or `refuted` |
| `transcript`, `transcript_sha256` | Saved transcript and its fingerprint |
| `notes` | One or two sentences |

## Example

```bash
python3 tools/log_run.py --project helium --milestone H-0 --role lead --model claude-fable-5-2 --effort high --host dgx-spark --outcome progress --notes "Exact Hylleraas integrals implemented; unit tests pass."
```

Run `python3 tools/log_run.py --help` for every option.
