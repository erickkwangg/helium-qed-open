# helium-qed-open

A verification-first physics project run with AI agents, done in the open: an independent, machine-checked recomputation of the mα⁷ QED correction behind the 9σ disagreement between theory and experiment for the ionization energy of metastable helium.

A second project, a proof that the spin-2 AKLT model on the square lattice is gapped, was withdrawn in draft v0.2 after another team posted a claimed proof on 18 November 2026. See [aklt/README.md](aklt/README.md).

## Status

| Item | State |
|---|---|
| Preregistration | v1.0, registered on OSF Registries 2026-12-14: https://osf.io/fwq37/, DOI 10.17605/OSF.IO/FWQ37; under embargo until 2027-01-31, when the registration and DOI become public |
| Helium | Setup phase, worked by an agent that GitHub Actions starts every 4 hours ([Agent runs](#agent-runs)). Progress: [JOURNAL.md](JOURNAL.md); queue: [helium/TASKS.md](helium/TASKS.md) |
| Expert collaborator | Not yet recruited (required before month-2 spending) |
| AKLT | Withdrawn |

## Where things are

| Path | What it holds |
|---|---|
| [PREREGISTRATION.md](PREREGISTRATION.md) | Questions, uncertainty and decision rules, methods, milestones, stop rules, budget |
| [JOURNAL.md](JOURNAL.md) | Plain-language log of every agent session |
| [CLAUDE.md](CLAUDE.md) | Operating rules for the agents |
| [CLAIMS.md](CLAIMS.md) | Every claim, with its evidence and status |
| [POLICIES.md](POLICIES.md) | AI use, responsible disclosure, negative results, deviations, licenses |
| [DEVIATIONS.md](DEVIATIONS.md) | Changes to the preregistered plan |
| [runs/](runs/README.md) | Agent run log and transcripts |
| [tools/](tools/) | `log_run.py` appends a run record; `agent_preflight.py` picks the next task; `record_actions_run.py` logs a GitHub Actions run |
| [.github/workflows/helium-agent.yml](.github/workflows/helium-agent.yml) | The scheduled agent run |
| [helium/](helium/README.md) | Project work |
| [aklt/](aklt/README.md) | Why the AKLT project was withdrawn |

## Agent runs

[.github/workflows/helium-agent.yml](.github/workflows/helium-agent.yml) starts the research agent on GitHub's servers every 4 hours, so work continues while our computers are off. Each run:

1. Checks, without calling a model, whether a task is eligible under [CLAUDE.md](CLAUDE.md) and whether the API spend logged so far is under the cap. The default cap is $18,000, the preregistration's six-month API total (it was $2,000, the expert gate, until DEVIATIONS.md D-015). The repository variable `AGENT_SPEND_CAP_USD` changes it.
2. Runs Claude Code ([claude-code-action](https://github.com/anthropics/claude-code-action), model `claude-opus-5-5`) on that one task for up to about 80 minutes.
3. Commits a run record with exact token counts and cost to `runs/log.jsonl`, and a transcript with secrets removed to `runs/transcripts/`. The full session log stays with the workflow run for 90 days.

It runs on the owner's Claude subscription. That needs the repository secret `CLAUDE_CODE_OAUTH_TOKEN`, made by running `claude setup-token` on a computer signed in to the subscription. An `ANTHROPIC_API_KEY` secret also works, billed to the API instead. With a subscription, the dollar cap counts API-equivalent cost, and runs share the plan's usage limits. To run it now, open the Actions tab, choose helium-agent and select "Run workflow". To pause it, disable the workflow there.

## How to set up

Use Python 3.12:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.lock
python -m pytest
```

## Reproducing results

Each milestone release will include one command that rebuilds its tables from scratch with pinned tool versions. There are no releases yet.

## License and citation

Code: MIT ([LICENSE](LICENSE)). Data, text and figures: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)). Cite using [CITATION.cff](CITATION.cff).

## Before going public

- [x] Fill in names, affiliations and ORCIDs in PREREGISTRATION.md, CITATION.cff and LICENSE
- [x] Create the GitHub repository (public since 2026-12-14: github.com/erickkwangg/helium-qed-open)
- [ ] Recruit the precision-QED expert collaborator
- [ ] Check that no transcript in `runs/transcripts/` contains a secret
- [ ] Make the repository public and connect it to Zenodo
- [x] Post PREREGISTRATION.md on OSF Registries and add its DOI here: 10.17605/OSF.IO/FWQ37 (https://osf.io/fwq37/), registered text = PREREGISTRATION.md at commit 1b96474
