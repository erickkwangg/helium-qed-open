# Journal

One entry per agent session, newest at the bottom. The format is in [CLAUDE.md](CLAUDE.md).

## 2026-12-11 — Setup for autonomous work
- Did: added the agent rules (CLAUDE.md), the helium task queue (helium/TASKS.md) and this journal, so a scheduled cloud agent can work while the owner's computers are off.
- Found: nothing yet.
- Next: S1, pinned environment.
- Status: done

## 2026-12-12 03:28 UTC — Agent runs moved to GitHub Actions
- Did: added a GitHub Actions workflow that starts the agent every 6 hours on the next eligible task. A pre-check skips the run, at no cost, when no task is eligible or logged spend reaches the cap. Each run is logged automatically with exact tokens, cost and a transcript.
- Found: the one-off cloud session started on 11 December pushed nothing in about six hours. It most likely never got access to the repository.
- Next: the owner adds the ANTHROPIC_API_KEY secret. The first run then takes S1.
- Status: done

## 2026-12-12 03:35 UTC — S1 Pinned environment
- Did: pinned exact package versions in requirements.lock (Python 3.12.16, same as the GitHub Actions runs), added smoke tests that check each package works (high-precision pi, an exact integral, exact fractions and certified error bounds), and a "How to set up" section in README.md.
- Found: in a fresh environment, installing from requirements.lock and running the tests passes (15 tests).
- Next: S2, the source inventory: pinpoint the exact tables and equations for every number we will compare against.
- Status: done
