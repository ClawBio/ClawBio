---
title: 'Validated skills are necessary but not sufficient for trustworthy agentic genomics'
description: "Science after pipelines: Manuel Corpas's Crick AI Club talk, recorded 14 September 2026, with slides, video and podcast audio."
---

# Validated skills are necessary but not sufficient for trustworthy agentic genomics

Manuel Corpas, Crick AI Club, Francis Crick Institute. Recorded on Zoom, 14 September 2026.

_Science after pipelines._ This talk asks what changes when scientists direct agents through objectives instead of manually connecting computational tools. It introduces ClawBio's inspectable scientific skills and the separation between reasoning, specification and execution, then uses two pharmacogenomics figures to examine what validated rules improve and what remains outside their guarantee.

[Download the slides as a PDF](/presentations/crick-science-after-pipelines-2026/Crick-Science-After-Pipelines-Slides.pdf){.md-button .md-button--primary}

[Download the PowerPoint with speaker notes](/presentations/crick-science-after-pipelines-2026/Crick-Science-After-Pipelines-Slides.pptx){.md-button}

[Watch the full talk on YouTube](https://www.youtube.com/watch?v=k-oJZjFLWuU){.md-button}

[Listen to the podcast](https://manuelcorpas.github.io/podcast/#crick-2026){.md-button}

## Three ideas to remember

1. Scientists should be able to direct scientific inquiry through objectives while retaining judgement over methods and evidence.
2. Explicit, versioned skills make scientific methods inspectable. Deterministic execution adds reproducibility and an auditable decision boundary.
3. Validating one component does not validate the whole system. Inputs, tool selection and the connections between skills need their own evidence.

## Evidence in the talk

- A controlled pharmacogenomics comparison shows the effect of supplying validated rules on recommendation accuracy.
- A separate input-interpretation experiment shows why coverage and accuracy must be examined together, even when allele definitions are supplied.
- Figures 2 and 4 from manuscript v90 connect the architecture to these measured results. The high-severity error counts depend on the scoring rule and are not measurements of patient harm.

The study evaluates components, not an end-to-end autonomous clinical system. The recording is **34 minutes 13 seconds** and includes the talk and closing remarks; the announced Q&A and possible demo are not included. The downloadable deck contains **22 slides**, including two appendix slides. Repository figures in the slides are dated snapshots.

[Benchmark data and provenance](https://doi.org/10.5281/zenodo.22141182) | [Event page](https://luma.com/clawbio-7ibq)

[Read the documentation](https://docs.clawbio.ai/) | [Follow the events calendar](https://luma.com/clawbio) | [Join the ClawBio Slack channel](https://clawbio.ai/join/slack/)
