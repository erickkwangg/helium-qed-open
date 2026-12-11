# Policies

## AI use and disclosure

- **Record exactly what ran.** For API models, the exact model ID (for example `claude-fable-5-2`, `claude-opus-5-5`, `claude-sonnet-5-5`) and effort level. For local open-weight models, the model name, the exact weights revision and the quantization.
- **Roles.** AI agents derive, code, compute, search the literature and check each other's work. Humans choose the questions, approve each gate, review the evidence and write the papers.
- **Authorship.** AI systems are not authors. The human authors take full responsibility for everything published, in line with Nature Portfolio and arXiv policies.
- **Logs.** Every run is logged ([runs/README.md](runs/README.md)), and transcripts are published with secrets removed.
- **Draft Methods statement:** "Claude models (Anthropic) were used for derivation, coding, numerical work and independent checking; model IDs, effort levels and full transcripts are in the run log [DOI]. Every result reported here was independently reproduced as described in Section [X]. The authors reviewed all results and take full responsibility for the content."

## Responsible disclosure

If our work suggests an error in another group's published calculation:

1. **Confirm it first.** Independent reproduction and an expert check, recorded in [CLAIMS.md](CLAIMS.md).
2. **Write privately** to the corresponding authors with the evidence: the specific term, our numbers and the code.
3. **Wait four weeks** for a response before posting. Keep the affected files on a private branch until then.
4. **Credit their response** in the paper, whatever it is.

## Negative results

Failed gates and abandoned approaches are written up (what was tried, why it failed, what it cost) and released with a DOI, like any other milestone.

## Deviations

Any change to the preregistered plan is logged in [DEVIATIONS.md](DEVIATIONS.md) before it takes effect: the date, what changed, why, and who approved it.

## Licenses

Code: MIT ([LICENSE](LICENSE)). Data, text and figures: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)).
