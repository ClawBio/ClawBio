# microbiome-pipeline demo data

The pipeline has no demo file of its own. `--demo` runs each stage's own demo, so the data are:

- Stage 1, `skills/microbiome-read-profiler/demo/`: SYNTHETIC random reads (fixed seed, not from any
  organism or person), written by that skill's `microbiome_read_profiler_make_demo.py`. Without a
  Kraken2 database the profiler checks the files, excludes the deliberately truncated one, and
  lists the commands it would run.
- Stage 2, `skills/microbiome-cohort-stats/demo/`: SYNTHETIC Bracken tables and sample sheet
  (fixed seeds, not from any person), written by that skill's `microbiome_cohort_stats_make_demo.py`.

Stage 2 does not read stage 1's output in the demo: the demo reads are random and classify to
nothing. The report says so: "Demo: stage 2 ran on the statistics skill's synthetic species tables,
not on stage 1's output."
