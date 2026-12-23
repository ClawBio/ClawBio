---
title: 'Authored skills in agentic pharmacogenomics'
description: Trust is engineered, and then checked. Eight AI models, 110 pharmacogenomic cases, 13,200 evaluations of authored skills against retrieval and model memory.
---

# Authored skills in agentic pharmacogenomics

**Trust is not a property of the model. It is engineered, and then checked.**

Corpas M, Iacoangeli A, Bourdenx M, Aldraimli M, Jabalameli MR, Skene N, Guio H, Fatumo S. _Authored skills improve accuracy in agentic pharmacogenomics but do not establish end-to-end clinical validation._ Cell Genomics 7, 101449 (2027). Open access, CC BY 4.0.

[Read the paper](https://doi.org/10.1016/j.xgen.2026.101449){.md-button .md-button--primary}
[ClawBio on GitHub](https://github.com/ClawBio/ClawBio){.md-button}
[Write-up](https://manuelcorpas.com/2026/12/10/cell-genomics-trust-is-engineered-agentic-genomics/){.md-button}

![Graphical abstract: generation with and without authored rules, and execution of authored rules as deterministic code that returns a recommendation or abstains](/assets/images/cell-genomics-101449-graphical-abstract.png){width="600" height="600"}

---

## The question

The Cell Genomics Perspective [Agentic genomics: from pipeline automation to autonomous validation](https://doi.org/10.1016/j.xgen.2026.101305) argued that agents move the bottleneck of genomics from producing an analysis to validating it. This paper measures what it takes to engineer trust into an agent: 8 AI models, 110 pharmacogenomic cases, 13,200 attempted evaluations.

Pharmacogenomics was chosen because it is one of the few places in genomics where the right answer is already written down: CPIC rules take a diplotype to a phenotype and a phenotype to a recommendation. If trust has to be engineered even here, it has to be engineered everywhere.

## What builds trust

| Configuration                                 | Agreement with authored recommendations |
| --------------------------------------------- | --------------------------------------- |
| Model memory (free generation)                | 63.0%                                   |
| Model handed guideline prose (RAG generation) | 55.5%                                   |
| Model given the authored skill                | 97.1%                                   |
| Authored skill executed as code               | 97.2%                                   |

Executed as code, the decision is deterministic (the same input gives the same answer, whichever model is in front of it), auditable (every answer traces to its rule) and able to abstain instead of guessing.

## Where trust is not yet built

- **AI could not write the rules itself.** Single-pass extraction from the guidelines reached 49.4% phenotype concordance across all calls, against 96.7% for the authored table.
- **Accuracy on curated cases did not transfer to real genomes.** Across 7,240 genomes in four cohorts, agreement with the caller's phenotype was 63.9% (Corpas family), 61.2% (1000 Genomes IBS), 55.4% (Peru) and 38.4% (Uganda), against 96.6% on curated cases. The paper does not attribute this spread to ancestry: cohort size, exposed states and assay differ.
- **Skills do not guarantee clinical validation of the end-to-end system.** References share an authored source with the rules; a shared RYR1 reference error showed that execution is deterministic even when the supplied mapping is wrong.

## Related

- Talk: [Agentic genomics: can we trust it? (PMFG Summit 2026, Doha)](https://www.youtube.com/watch?v=i1MGJK0Q5BY)
