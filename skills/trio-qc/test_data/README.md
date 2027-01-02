# Trio QC Test Data

This directory contains test scenarios for the Trio QC skill, using realistic data based on 1000 Genomes Project sample IDs and published Somalier statistics.

## Data Sources

- **Sample IDs**: Real 1000 Genomes Project sample IDs
- **Statistics**: Based on [Somalier paper](https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-020-00761-2) and documentation
- **Pedigree**: Based on [1KG pedigree file](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt)

## Test Scenarios

| Scenario | Description | Expected Result |
|----------|-------------|-----------------|
| `pass_valid_trio` | Valid trio with correct relationships | All 12 checks PASS |
| `fail_sample_swap` | Same sample used twice (duplicate) | Duplicate detection FAIL |
| `fail_wrong_parent` | Unrelated sample as parent | Relatedness FAIL, IBS0 FAIL |
| `fail_sex_mismatch` | PED sex doesn't match inferred | Sex concordance FAIL |
| `fail_low_quality` | Low genotype call count | Integrity check FAIL |
| `warn_consanguinity` | Related parents | Parents unrelated WARN |

## Expected Statistics (from Somalier docs)

| Relationship | Relatedness | IBS0 |
|--------------|-------------|------|
| Parent-child | 0.45-0.55 | 0 |
| Siblings | ~0.50 | small (>0) |
| First cousins | ~0.125 | varies |
| Unrelated | <0.05 | >1000 |
| Duplicates | >0.95 | 0 |

## File Format

Each scenario directory contains:
- `trio.ped` - Pedigree file (6-column format)
- `samples.tsv` - Somalier samples output
- `pairs.tsv` - Somalier pairs output

## Generating Real Data (Optional)

If you have `somalier` installed, you can generate real data from 1KG:

```bash
./download.sh  # Downloads .somalier files from Zenodo
somalier relate -o real_output 1kg-somalier/*.somalier
```

## License

Test data uses publicly available 1000 Genomes Project sample identifiers.
Statistics are synthetic but based on published values.
