# Maintenance and scaling up

When the skill goes stale, what to rebuild on a release, and how to serve many variants.

## Scaling up

Each lookup reads every outcome file live, so cost grows with outcomes x variants. For many
variants, the same rows can be precomputed: stream each outcome file once and keep the
records at a fixed variant list (for example the lead variants of Open Targets GWAS credible
sets), storing values as float64 so they equal the live read exactly. That is a cluster job
in the files' cloud region, not a laptop one: Pan-UK Biobank European-ancestry files total
about 7.4 TB, and a laptop read the bucket at 7.3 MB/s (measured 2026-10-17), about 12 days
per full pass (an estimate from those two numbers). A reader that returns the same records
from such a table plugs into `lookup_variant(readers=...)`, and every downstream step
(orientation, status accounting, harmonization, replication, figures) is unchanged.

## Maintenance

- **Review cadence**: on each Pan-UK Biobank, FinnGen or GWAS Catalog MVP release.
- **Staleness signals**: FinnGen R13 (released June 2, 2026; this skill reads R12); a changed
  manifest md5 (the catalog rebuild script `snp_phewas_build_catalogs.py` fails loudly on a
  mismatch); the GWAS Catalog harmonizing more MVP studies (refresh the snapshots with
  `snp_phewas_mvp_catalog.refresh_snapshot`, re-pin, rebuild with
  `snp_phewas_build_catalogs.py --families mvp`); the FinnGen API changing its reporting
  threshold; Open Targets changing its variant id format.
- **On a release bump**: rebuild the outcome catalogs, the crosswalk, the demo slices and
  the golden test values together; the index cache is keyed by release, so old indexes are
  never reused.
- **Deprecation**: if every biobank ships a full-null PheWAS API, replace the file reads.
