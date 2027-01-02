# 🦖 Contributing to ClawBio

We welcome skills from anyone working in bioinformatics, computational biology, or related fields.

**Join the contributors community on Slack: the [`#all-clawbio` channel](https://clawbioworkspace.slack.com/channels/all-clawbio) ([invite](https://clawbio.ai/join/slack/))**

## Set up

Install [uv](https://docs.astral.sh/uv/getting-started/installation/)
(`curl -LsSf https://astral.sh/uv/install.sh | sh` or `brew install uv`). It provides Python 3.12–3.14
and every dependency, so you do not need a system Python. Then run `uv sync`.

Run every command in this guide and in [`AGENTS.md`](AGENTS.md) through `uv run`
(`uv run python clawbio.py list`, `uv run pytest ...`): a bare `python` may be missing or older than 3.12.

## Working on an Issue

Claim the issue before you start, so two people do not fix the same thing:

1. Check that nobody has it: look for open PRs that link the issue (`gh pr list --state open --search "<issue#>"`) and read the issue's comments.
2. If it is free, comment "I'd like to work on this" on the issue. A maintainer will assign it to you.

## How to Contribute a Skill

### 1. Copy the template

```bash
mkdir -p skills/your-skill-name/tests skills/your-skill-name/examples
cp templates/SKILL-TEMPLATE.md skills/your-skill-name/SKILL.md
```

### 2. Define your skill

Use [`templates/SKILL-TEMPLATE.md`](templates/SKILL-TEMPLATE.md) as the structural source of truth.

Edit `SKILL.md` with:
- **Top-level YAML fields**: `name`, `description`, and `license`
- **`metadata` fields**: `version`, `author`, `domain`, `tags`, `inputs`, `outputs`, `dependencies`, `demo_data`, and `endpoints`
- **`metadata.openclaw` fields**: runtime and routing metadata such as `requires`, `always`, `emoji`, `homepage`, `os`, `install`, and `trigger_keywords`
- **Markdown body**: follow the template sections and keep them aligned with the PR audit expectations in [`AGENTS.md`](AGENTS.md)

If there is any discrepancy between documents, follow the template for structure and `AGENTS.md` for audit requirements.

### 3. Add supporting code (optional)

If your skill needs Python/R scripts, add them alongside the SKILL.md:

```
skills/your-skill-name/
├── SKILL.md           # Required
├── your_script.py     # Optional
├── tests/             # Encouraged
│   └── test_script.py
└── examples/          # Encouraged
    ├── input.csv
    └── expected_output.md
```

If your skill requires a conda environment, add an `environment.yml` using `conda-forge` as the sole channel and `nodefaults` to prevent fallback to the Anaconda `defaults` channel (which has commercial licensing restrictions):

```yaml
channels:
  - conda-forge
  - nodefaults
```

### 4. Test locally

```bash
# Confirm the runner is working
uv run python clawbio.py list

# Test a registered skill through the real CLI
uv run python clawbio.py run <registered-alias> --demo

# Test a new skill directly before registration
uv run python skills/your-skill-name/your_skill.py --demo --output /tmp/your-skill-demo
```

Use the direct script path until the skill is registered in `clawbio.py`. Once you add the alias to `clawbio.py`, confirm it appears in `uv run python clawbio.py list` and then validate it through `uv run python clawbio.py run <registered-alias> --demo`.

If the skill includes tests, run:

```bash
uv run pytest skills/your-skill-name/tests/ -v
```

Use pytest's built-in fixtures where needed: `tmp_path` for temporary files and
`monkeypatch` for environment/cwd changes. See
[Pytest conventions](AGENTS.md#pytest-conventions) for the full fixture guidance.

If the skill computes scores, applies thresholds, parses files or converts
coordinates, include at least one Hypothesis property test. See
[Property-based tests for maths and parsing](AGENTS.md#property-based-tests-for-maths-and-parsing)
in `AGENTS.md`.

If the skill has a `--demo`, add a demo snapshot test that pins the demo's
outputs inline. See [Demo snapshot tests](AGENTS.md#demo-snapshot-tests).

If you changed `SKILL.md` YAML frontmatter, regenerate the catalog:

```bash
uv run python scripts/generate_catalog.py
```

### 5. Submit

**Option A: Pull request to this repo**
```bash
git checkout -b add-your-skill-name
git add skills/your-skill-name/
git commit -m "Add your-skill-name skill"
git push -u origin add-your-skill-name
# Open PR on GitHub
```

**Option B: Submit to ClawHub**
Follow the [ClawHub submission guide](https://clawhub.ai/docs/submit).

## Skill Guidelines

1. **Local-first**: No mandatory cloud data uploads. Network calls only for public databases (PubMed, PDB, UniProt).
   Declare every host your code fetches from in the spec's `compatibility` field, as one sentence:

   ```yaml
   compatibility: "Needs network access to clinicaltrials.gov, www.ebi.ac.uk"
   ```

   Hosts take srt's allow-list syntax (`*.example.org`, `host:port`). Other requirements can share the
   field, separated by `; `. Leave the field out if the skill never goes online. `read_skill_manifest`
   reads the list, and a test fails a sentence it can't parse.
2. **Reproducible**: Generate audit logs and reproducibility bundles.
3. **One job well**: Each skill does one thing. Compose via the Bio Orchestrator.
4. **Documented**: Include example queries, expected outputs, and dependency lists.
5. **Safe**: Minimal permissions. Warn before destructive actions. No hardcoded credentials.

## Licensing

Two separate things carry licences, and conflating them is how people get
this wrong. Declare both.

### 1. Your skill code: MIT or Apache-2.0

```yaml
license: MIT
```

ClawBio is the open trust layer for agentic genomics. A trust layer that
hospitals, diagnostics companies and pharma cannot build on is not a trust
layer, and a single restrictively-licensed file triggers legal review of the
whole repository rather than of that one skill. So contributed skill code is
expected to be permissive.

Anything else is an exception. Ask in the PR and say why; we grant them (the
catalog already carries a few) but they are declared, not assumed.

### 2. Models, weights and reference data: declare, do not relicense

If your skill downloads or requires a third-party model, weights, or a
reference dataset, declare its terms separately:

```yaml
license: MIT                          # your wrapper code
metadata:
  model_license: cc-by-nc-sa-4.0      # the weights it downloads
  data_license: CC0-1.0               # any bundled reference data
```

The two extra fields go under `metadata`, not beside `license`. The
agentskills spec allows only `name`, `description`, `license`, `allowed-tools`,
`compatibility` and `metadata` at the top level, and `agentskills validate`
fails the skill on anything else; `metadata` is the free-form key. The catalog
generator reads both placements, so older skills that declare them at the top
level keep working.

**Putting MIT on a wrapper does not make non-commercial weights commercially
usable.** The restriction lives in the artefact, not in your code, and no
licence in this repository can grant rights over someone else's model. Marking
the wrapper MIT while staying silent about NC weights publishes a promise that
is false, which is worse for a downstream user than an honest restriction.

Equally, do not apply a non-commercial licence to your *own* wrapper code
because the weights are non-commercial. That adds a second, redundant
restriction on top of one that already binds, and it propagates the limit to
code that did not need it.

Many academic genomics models are non-commercial, and skills wrapping them are
welcome. Declare the fields honestly and the catalog will carry the signal.

Omit `model_license` / `data_license` if your skill has no such dependency.
The most restrictive of the three fields governs any given use; see `LICENSE`.

## Naming Conventions

- Skill folder: lowercase, hyphens (`vcf-annotator`, not `VCF_Annotator`)
- Python files: lowercase, underscores (`equity_scorer.py`)
- Skill name in YAML: matches folder name exactly

## Code Standards

- Python 3.12–3.14
- Type hints encouraged
- pathlib for all file paths
- No hardcoded absolute paths
- Tests with pytest

## For AI Agents Contributing Skills

AI coding agents (Codex, Devin, Claude Code, Cursor, etc.) should follow the same workflow as human contributors, plus:

1. Read [`AGENTS.md`](AGENTS.md) for setup, commands, code style, and project structure
2. Read the target skill's `SKILL.md` before modifying any code
3. Use `uv run python clawbio.py list` to verify skills still load after changes
4. Run `uv run pytest skills/your-skill-name/tests/ -v` to confirm your skill's tests pass
5. Regenerate `skills/catalog.json` if you changed any SKILL.md YAML frontmatter: `uv run python scripts/generate_catalog.py`
6. Do not hand-type skill, demo or CLI counts anywhere (README, llms.txt, CITATION.cff, .zenodo.json, .claude-plugin/). The only count is `skill_count` in `skills/catalog.json`, and the README badge reads it live. `tests/test_public_claims.py` fails if a literal count appears in those files.
7. If `skills/catalog.json` conflicts with `main`, take `main`'s version (`git checkout origin/main -- skills/catalog.json`), run `uv run python scripts/generate_catalog.py` to add your skill back, and commit the result. Never resolve the conflict by hand.

### SKILL.md Quality Checklist

Treat this as a contributor summary, not as a second source of truth.

- [`templates/SKILL-TEMPLATE.md`](templates/SKILL-TEMPLATE.md) defines the canonical `SKILL.md` structure.
- [`AGENTS.md`](AGENTS.md) defines the formal PR audit and conformance checklist.
- Every skill should cover `Trigger`, `Scope`, `Workflow`, `Example Output`, `Gotchas`, `Safety`, and `Agent Boundary`.
- Include synthetic demo data and support `--demo` whenever the skill has executable automation.
- Add tests for demo mode and the main expected path when the skill includes code.
- Keep dependencies, installation steps, inputs, outputs, and safety boundaries accurate and specific.
- Regenerate `skills/catalog.json` whenever you change YAML frontmatter.

If you are unsure whether a `SKILL.md` is PR-ready, defer to the checklist in `AGENTS.md`.

## 🦖 Skill Ideas We Need

If you are looking for something to build:

- **GWAS Pipeline**: PLINK/REGENIE automation
- **Metagenomics Classifier**: Kraken2/MetaPhlAn wrapper
- **Pathway Enricher**: GO/KEGG enrichment analysis
- **Clinical Variant Reporter**: ACMG classification
- **Phylogenetics Builder**: IQ-TREE/RAxML automation
- **Proteomics Analyser**: MaxQuant/DIA-NN wrapper
- **Spatial Transcriptomics**: Visium/MERFISH analysis

## External Validation

ClawBio skills are independently audited by [clawbio_bench](https://github.com/biostochastics/clawbio_bench), a standalone safety, correctness, and honesty benchmark maintained by Sergey Kornilov (Biostochastics, LLC). The benchmark runs in CI on every PR and produces tamper-evident verdict artifacts.

If you find a scientific error in ClawBio, you can:
- Open an issue on this repo with the finding
- Add a test case to clawbio_bench (the external standard)
- Both (preferred)

We commit to triaging all externally reported findings and referencing the finding ID in fix commits.

## Acknowledgements

- **Sergey Kornilov** ([Biostochastics](https://github.com/biostochastics)) for building the independent [clawbio_bench](https://github.com/biostochastics/clawbio_bench) audit suite and identifying critical correctness and honesty findings across multiple skills.

## Questions?

Open an issue or reach out via the repo discussions.
