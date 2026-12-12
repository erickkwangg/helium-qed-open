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

## 2026-12-12 03:41 UTC — S2 Source inventory
- Did: listed every paper that supplies a number we compare against or use, and pinned each number to its table or equation (helium/targets/SOURCES.md). Read the LaTeX sources of 13 papers.
- Found: the 9σ gap checks out from the two primary tables: the measured ionization energy is 0.477 MHz larger than theory, and the theory error bar (52 kHz) is almost entirely the estimate of the next order, α⁸. The term-by-term α⁷ numbers are in one table (Table 5 of the 2021 paper). The all-order quantity behind the reported "inconsistency" for helium-like ions is not printed anywhere; our cross-check must rebuild it from the 2022 paper's tables.
- Next: S7, exact two-electron integrals (the S3 transcription is left for the scheduled cloud agent).
- Status: done
