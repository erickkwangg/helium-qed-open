# helium-aklt-open

Two verification-first physics projects run with AI agents, done in the open.

1. **Helium:** an independent, machine-checked recomputation of the mα⁷ QED correction behind the 9σ disagreement between theory and experiment for the ionization energy of metastable helium.
2. **AKLT:** a computer-assisted attempt to prove that the spin-2 AKLT model on the square lattice has a spectral gap, an open question since 1988.

## Status

| Item | State |
|---|---|
| Preregistration | Draft v0.1, not yet posted |
| Helium | Not started. Next: H-0 warm-up (critical nuclear charge) |
| AKLT | Not started. Next: A-0 honeycomb reproduction |

## Where things are

| Path | What it holds |
|---|---|
| [PREREGISTRATION.md](PREREGISTRATION.md) | Questions, decision rules, methods, milestones, stop rules, budget |
| [CLAIMS.md](CLAIMS.md) | Every claim, with its evidence and status |
| [POLICIES.md](POLICIES.md) | AI use, responsible disclosure, negative results, deviations, licenses |
| [DEVIATIONS.md](DEVIATIONS.md) | Changes to the preregistered plan |
| [runs/](runs/README.md) | Agent run log and transcripts |
| [tools/log_run.py](tools/log_run.py) | Appends a run record |
| [helium/](helium/README.md), [aklt/](aklt/README.md) | Project work |

## Reproducing results

Each milestone release will include one command that rebuilds its tables from scratch with pinned tool versions. There are no releases yet.

## License and citation

Code: MIT ([LICENSE](LICENSE)). Data, text and figures: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)). Cite using [CITATION.cff](CITATION.cff).

## Before going public

- [ ] Fill in names, affiliations and ORCIDs in PREREGISTRATION.md, CITATION.cff and LICENSE
- [x] Create the GitHub repository (private for now: github.com/erickkwangg/helium-aklt-open)
- [ ] Make the repository public and connect it to Zenodo
- [ ] Post PREREGISTRATION.md on OSF Registries and add its DOI here
- [ ] Recruit the two expert collaborators
