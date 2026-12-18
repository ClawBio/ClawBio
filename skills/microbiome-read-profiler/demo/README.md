# SYNTHETIC test data, not from any person

Demo reads for `microbiome-read-profiler`, written by `microbiome_read_profiler_make_demo.py`
(seed 20261205). Every read is a random A/C/G/T sequence of 100 bp: no organism, no person.
Without `--kraken2-db` the demo reports "not run" with the planned commands. With a real database the tools run,
but Kraken2 leaves random reads unclassified, so Bracken is skipped and demoA-C are excluded as
`no_reads_classified` (measured 5 Dec 2026 with Standard-8; see SKILL.md, Demo).

| Files | Case | Expected |
|---|---|---|
| demoA_R1.fastq.gz, demoA_R2.fastq.gz | paired, gzip, 200 pairs | scanned; with a database: fastp, Kraken2, then excluded `no_reads_classified` |
| demoB_1.fq, demoB_2.fq | paired, plain, 150 pairs | as demoA |
| demoC.fastq.gz | interleaved, gzip, 120 pairs | de-interleaved, then as demoA |
| demoD.fastq.gz | interleaved gzip cut short on purpose | excluded: truncated_gzip |
| sample_sheet.csv row demoE | no reads | listed as a sheet-only sample |

Regenerate: `uv run python skills/microbiome-read-profiler/microbiome_read_profiler_make_demo.py`
