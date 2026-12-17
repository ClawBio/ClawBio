# Genome Build Check

**Skill**: genome-build-check 0.1.0

| File | Verdict | Reason |
|---|---|---|
| synthetic_conflicting.vcf | **conflicting** | Header lengths say GRCh38, but positions run past its chromosome ends. |
| synthetic_grch37.vcf | **GRCh37** | Every primary contig length in the header matches GRCh37. |
| synthetic_grch38.vcf | **GRCh38** | Every primary contig length in the header matches GRCh38. |
| synthetic_no_contigs.vcf | **indeterminate** | No contig length in the header matches GRCh37 or GRCh38. |

## Evidence: synthetic_conflicting.vcf

| Evidence | Build | Chromosomes / value |
|---|---|---|
| contig_length_match | GRCh37 | - |
| position_past_end | GRCh37 | - |
| header_text | GRCh37 | - |
| contig_length_match | GRCh38 | 1 |
| position_past_end | GRCh38 | 1 |
| header_text | GRCh38 | - |
| contig_length_unknown | neither | - |

## Evidence: synthetic_grch37.vcf

| Evidence | Build | Chromosomes / value |
|---|---|---|
| contig_length_match | GRCh37 | 1,2 |
| position_past_end | GRCh37 | - |
| header_text | GRCh37 | - |
| contig_length_match | GRCh38 | - |
| position_past_end | GRCh38 | - |
| header_text | GRCh38 | - |
| contig_length_unknown | neither | - |

## Evidence: synthetic_grch38.vcf

| Evidence | Build | Chromosomes / value |
|---|---|---|
| contig_length_match | GRCh37 | - |
| position_past_end | GRCh37 | - |
| header_text | GRCh37 | - |
| contig_length_match | GRCh38 | 1,2 |
| position_past_end | GRCh38 | - |
| header_text | GRCh38 | - |
| contig_length_unknown | neither | - |

## Evidence: synthetic_no_contigs.vcf

| Evidence | Build | Chromosomes / value |
|---|---|---|
| contig_length_match | GRCh37 | - |
| position_past_end | GRCh37 | - |
| header_text | GRCh37 | yes |
| contig_length_match | GRCh38 | - |
| position_past_end | GRCh38 | - |
| header_text | GRCh38 | - |
| contig_length_unknown | neither | - |

`indeterminate` and `conflicting` mean: do not assume a build. Confirm it with whoever produced the file. This check reads no reference FASTA and converts no coordinates.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
