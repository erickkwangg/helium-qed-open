# helium-qed-open

A verification-first physics project run with AI agents, done in the open: an independent, machine-checked recomputation of the mα⁷ QED correction behind the 9σ disagreement between theory and experiment for the ionization energy of metastable helium.

A second project, a proof that the spin-2 AKLT model on the square lattice is gapped, was withdrawn in draft v0.2 after another team posted a claimed proof on 18 November 2026. See [aklt/README.md](aklt/README.md).

## Status

| Item | State |
|---|---|
| Preregistration | Draft v0.2, not yet posted |
| Helium | Setup phase, worked by a scheduled cloud agent. Progress: [JOURNAL.md](JOURNAL.md); queue: [helium/TASKS.md](helium/TASKS.md) |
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
| [tools/log_run.py](tools/log_run.py) | Appends a run record |
| [helium/](helium/README.md) | Project work |
| [aklt/](aklt/README.md) | Why the AKLT project was withdrawn |

## Reproducing results

Each milestone release will include one command that rebuilds its tables from scratch with pinned tool versions. There are no releases yet.

## License and citation

Code: MIT ([LICENSE](LICENSE)). Data, text and figures: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)). Cite using [CITATION.cff](CITATION.cff).

## Before going public

- [ ] Fill in names, affiliations and ORCIDs in PREREGISTRATION.md, CITATION.cff and LICENSE
- [x] Create the GitHub repository (private for now: github.com/erickkwangg/helium-qed-open)
- [ ] Recruit the precision-QED expert collaborator
- [ ] Make the repository public and connect it to Zenodo
- [ ] Post PREREGISTRATION.md on OSF Registries and add its DOI here
