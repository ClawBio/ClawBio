# SYNTHETIC test fixtures, not from any person or real sample

Hand-written for the microbiome-read-profiler tests (5 Dec 2026). The numbers are
chosen so the expected values can be worked out by hand; they are not real results.

- `synthetic.kreport`: Kraken2 standard 6-column report (pct, clade reads, direct
  reads, rank, taxid, name). 200 unclassified + 800 root = 1000 fragments;
  Homo sapiens (taxid 9606) clade = 50.
- `synthetic_minimizer.kreport`: the 8-column layout written with
  `--report-minimizer-data` (two extra minimizer columns before rank). 400 + 600 =
  1000 fragments; Homo sapiens clade = 300.
- `synthetic.bracken`: Bracken species output, columns as documented in the team
  spec (`name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads,
  new_est_reads, fraction_total_reads`). Homo sapiens new_est_reads = 50; the other
  two rows sum to 700 (600 + 100).
- `synthetic_unclassified.kreport`: every one of 200 fragments unclassified (what the
  random demo reads give with a real database; Bracken 3.0.1 then exits with
  "Error: no reads found", seen 5 Dec 2026).
- `synthetic_fastp.json`: hand-written fastp JSON (SYNTHETIC). 1000 pairs before
  (2000 reads), 900 pairs after (1800 reads) = 90.00% of pairs passing; mean read
  length before (150 + 148) / 2 = 149, after (140 + 138) / 2 = 139. Its `command`
  holds made-up absolute paths so tests can check they are removed.
- `fastp_1.4.0_demoA_real.json`: the JSON written by a real `fastp 1.4.0` (Homebrew,
  arm64) run on 5 Dec 2026 over the SYNTHETIC demo pair `demo/demoA_R1.fastq.gz` +
  `demo/demoA_R2.fastq.gz` with `-w 1`. Only its `command` field was edited (absolute
  paths replaced by file names). Used as the reference for fastp's JSON key layout:
  200 pairs before and after, mean length 100. Two runs differed only in `command`.
