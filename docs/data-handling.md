# Data handling: what leaves your machine

ClawBio is local-first. This page says exactly what that means, skill by skill,
so that an institution can decide which skills it may run on data it is
responsible for. It was written against `main` on 2026-09-04, and updated on 2026-09-23 when the archive-fetch skills landed, by reading the
code, not the descriptions. `tests/test_data_handling_doc.py` scans every skill
for outbound-call code and fails if a networked skill is missing from this page,
so the list cannot silently fall behind the code.

## The short version

- The `clawbio` package (CLI, runner, shared helpers) makes no network calls
  of its own. There is no telemetry, no update check, no analytics, and the
  audit layer in `clawbio/common/audit.py` writes a local JSONL file. It has
  one opt-in exception, described next.
- **Audit spans can be exported, if you ask for it.** Setting
  `CLAWBIO_OTLP_ENDPOINT` sends every audit span to that collector over OTLP,
  in addition to the local JSONL. There is no default endpoint, and with the
  variable unset nothing is sent and the exporter package is not even
  imported. A span carries: the skill name and version, the input file path,
  the output directory, the input checksum, each tool or phase name, its
  command line and keyword arguments, the exit code, up to 500 characters of
  `stderr` on failure, and the error text. In practice that means VCF paths,
  output directories and anything a caller passes, which can include sample
  identifiers. Setting `OPENINFERENCE_HIDE_INPUTS=true` and
  `OPENINFERENCE_HIDE_OUTPUTS=true` replaces those values with
  `__REDACTED__`, but only the values: span names, tool names and attribute
  keys are always sent, so an identifier put in a skill or attribute *name*
  is outside their reach. The transport is plain OTLP/HTTP, so point the
  variable at a collector on this machine or at an `https://` URL. A local
  collector (Phoenix, say) keeps all of it on this machine; a remote one does
  not. Every exported span also carries the resource: `service.name` and
  `openinference.project.name` default to `clawbio`, and whatever is set in
  `OTEL_SERVICE_NAME` and `OTEL_RESOURCE_ATTRIBUTES` is added or overrides
  them, so an agent that runs ClawBio can file the spans under its own project.
  `CLAWBIO_AUDIT_LOG` moves the local JSONL file, which carries the same
  paths and identifiers, so point it somewhere you would keep them.
- Most skills never touch the network. They read your files, compute, and write
  to the output directory you name.
- The skills that do reach the network are all listed below, in five classes,
  from least to most sensitive. Nothing is sent unless you run the skill, and a
  `--demo` run is offline unless the table says otherwise.
- Credentials are read from the environment variables named below. ClawBio
  never stores them, and reproducibility bundles do not contain them.

## The classes

| Class | What is sent | Typical example |
|-------|--------------|-----------------|
| 1 | Nothing of yours. The skill downloads public reference data, summary statistics, package metadata or model weights. | `gwas-prs` fetching a PGS Catalog scoring file |
| 2 | Query terms you typed: gene symbols, rsIDs, regions, drug names, trial IDs, SQL, free text. | `clinpgx` looking up a gene and drug |
| 3 | Your variants: chromosome, position and alleles read from your VCF or genotype file, sometimes as HGVS strings or rsIDs. No sample identifier is sent, but a set of variants can identify a person on its own. | `vcf-annotator` sending each variant to Ensembl VEP |
| 4 | Whole sequences or files uploaded to a third-party service or a hosted model. | `gi-annotation` uploading a FASTA sequence |
| 5 | Your chat messages, photos and voice notes to a hosted language model. | Whichever agent host you chat to ClawBio through |

## Class 3: skills that send your variants

| Skill | Host(s) | What is sent | When | Offline |
|-------|---------|--------------|------|---------|
| `clinical-variant-reporter` | rest.ensembl.org, grch37.rest.ensembl.org (VEP) | Each variant as a region or HGVS string. No sample ID, no genotype for other loci. | Every non-demo run | `--demo` uses the bundled evidence cache and makes no call |
| `vcf-annotator` | rest.ensembl.org (VEP), gnomad.broadinstitute.org (GraphQL), eutils.ncbi.nlm.nih.gov (ClinVar) | Per variant: `chrom:g.posref>alt` to VEP, `chrom-pos-ref-alt` to gnomAD, the rsID to ClinVar. NCBI requests carry `NCBI_TOOL_EMAIL` if set. | Every non-demo run | `--demo` uses bundled fixtures |
| `variant-annotation` | rest.ensembl.org (VEP region endpoint) | A batch of variant strings in one POST body. | On a cache miss. Results are cached under `~/.clawbio/variant_annotation_cache` with a TTL. | Runs from the cache only for variants already seen |

There is currently no local Ensembl VEP backend for these three skills. An
air-gapped deployment must exclude them or supply its own annotation source.

## Class 4: skills that upload sequences or files

| Skill | Host(s) | What is sent | When | Credential |
|-------|---------|--------------|------|------------|
| `gi-annotation`, `gi-chromatin`, `gi-enhancer`, `gi-expression`, `gi-promoter`, `gi-splice` | api.genomicintelligence.ai (or `GI_BASE_URL`) | The entire nucleotide sequence from your FASTA, in the request body, through `clawbio/gi/gi_client.py`. | Every non-demo run. Fails without a key; there is no local fallback. | `GI_API_KEY` |
| `galaxy-bridge` | usegalaxy.org by default, or `GALAXY_URL` (usegalaxy.eu is the other documented server) | Only with `--run`: your input file is uploaded to a history on that Galaxy server and the tool runs there. Without `--run` the skill only fetches the public tool catalogue (class 1). | `--run` only | `GALAXY_API_KEY` |
| `flow-bio` | app.flow.bio (or `FLOW_URL`) | Queries against your own Flow account and, if you use the upload path, the sample files you name. | On run | `FLOW_TOKEN`, or `FLOW_USERNAME` and `FLOW_PASSWORD` |

Each `gi-*` SKILL.md carries the same warning the client enforces: do not submit
identifiable patient data to the hosted service without a data-use agreement.

## Class 2: skills that send what you asked about

| Skill | Host(s) | What is sent | Credential |
|-------|---------|--------------|------------|
| `gwas-lookup` | rest.ensembl.org, www.ebi.ac.uk (GWAS Catalog, eQTL Catalogue), gtexportal.org, r12.finngen.fi, pheweb.org, pheweb.jp, portaldev.sph.umich.edu, api.platform.opentargets.org, sashagusev.github.io | The rsID you pass with `--rsid`, and the gene and region derived from it. If that rsID is one of your own variants, it leaves the machine. Results cache locally; `--demo` uses pre-fetched data. | none |
| `fine-mapping` | rest.ensembl.org | Region and gene lookups for the locus being fine-mapped, used to annotate the report. Summary statistics are processed locally. | none |
| `locuscompare-region-render` | rest.ensembl.org (plus the class 1 downloads below) | Region and gene lookups for the plotted locus. | none |
| `snp-phewas` | api.platform.opentargets.org, rest.ensembl.org, r12.finngen.fi, pan-ukb-us-east-1.s3.amazonaws.com, storage.googleapis.com (FinnGen bucket), ftp.ebi.ac.uk (GWAS Catalog, Million Veteran Program files) | The variant you pass: an rsID goes to Open Targets (variant search, and the GWAS credible-set count and allele frequency of each allele the rsID names); its position goes to Ensembl (assembly mapper) and to the FinnGen API. Pan-UK Biobank, FinnGen and Million Veteran Program summary-statistic files are then read by HTTP range request at that position, so the byte ranges requested reveal it. Tabix indexes are cached under `~/.clawbio/snp_phewas/index` (or `SNP_PHEWAS_INDEX_CACHE`); a first default run downloads about 4.53 GB of them (summed from Content-Length). `--demo` is offline. FinnGen asks users to fill its access form (finngen.fi/en/access_results) before downloading summary statistics. | none |
| `pathway-enricher` | maayanlab.cloud (Enrichr) | Your gene list, in full. | none |
| `clinical-trial-finder` | clinicaltrials.gov, www.clinicaltrialsregister.eu, api.platform.opentargets.org, www.ebi.ac.uk, id.nlm.nih.gov and hl7.org terminology lookups | The gene, rsID, condition or free-text query you pass; a `--input` file of genes is sent term by term. | none |
| `clinpgx` | api.clinpgx.org | Gene, drug and star-allele names. | none |
| `omics-target-evidence-mapper` | api.platform.opentargets.org, rest.uniprot.org, clinicaltrials.gov, eutils.ncbi.nlm.nih.gov | Target and gene symbols. | none |
| `lit-synthesizer` | eutils.ncbi.nlm.nih.gov, api.biorxiv.org | Your free-text literature query. | none |
| `pubmed-summariser` | eutils.ncbi.nlm.nih.gov; with `--summary-method llm`, api.openai.com or localhost:11434 by default, or the configured provider endpoint | Your free-text query goes to PubMed. LLM mode additionally sends each retrieved public article's title and complete abstract to the selected provider. Default `first-sentence` mode makes no LLM requests. | PubMed and local Ollama: none. OpenAI: `OPENAI_API_KEY` (or `LLM_API_KEY`). |
| `article-data-fetcher` | eutils, pmc, ftp and edata at ncbi.nlm.nih.gov, api.crossref.org, api.datacite.org, api.figshare.com, datadryad.org, www.ebi.ac.uk | Article identifiers (PMID, PMCID, DOI). | none |
| `protocols-io` | www.protocols.io | Search terms and protocol identifiers, against your account. | `PROTOCOLS_IO_ACCESS_TOKEN` |
| `labstep` | The Labstep service, through the `labstepPy` client | Reads and writes to your own Labstep workspace: experiment, protocol and inventory records you ask for or create. `--demo` is offline synthetic data. | `LABSTEP_API_KEY` |
| `illumina-bridge` | ica.illumina.com (or `ILLUMINA_ICA_BASE_URL`) | Metadata queries against your own Illumina Connected Analytics projects. | `ILLUMINA_ICA_API_KEY` |
| `xena-tcga-gene-query` | biotree.top:38123 over plain HTTP by default (or `UCSCXENA_API_BASE_URL`) | Gene symbols and cohort names. Note the default endpoint is unencrypted HTTP to a third-party host. | `UCSCXENA_API_KEY` |
| `bigquery-public` | Google BigQuery (www.googleapis.com) | The SQL you write against public datasets, under your Google credentials. | Google application default credentials |
| `ukb-navigator` | Voyage AI, only if `VOYAGE_API_KEY` is set | The text of your query, for embedding. Without the key the skill uses the local ChromaDB default embedding and makes no call. | `VOYAGE_API_KEY` (optional) |
| `bgpt-mcp` | bgpt.pro (remote MCP server at `/mcp/sse` and `/mcp/stream`) | Your free-text literature question. This skill has no code of its own; the agent connects to the remote server directly. Free for the first results, key thereafter. | optional bgpt.pro key |

## Class 1: skills that download reference data only

Nothing derived from your data is sent. These skills fetch public files and
cache them locally where noted.

| Skill | Host(s) | What is fetched | Credential |
|-------|---------|-----------------|------------|
| `gwas-prs` | www.pgscatalog.org, ftp.ebi.ac.uk | PGS Catalog score metadata and harmonised scoring files. Your genotypes are scored locally and never leave. | none |
| `just-prs-mcp` | PyPI, through `uvx`, on first run | The pinned `just-prs-mcp` package. The MCP server it starts is local stdio, not remote. | none |
| `eqtl-catalogue-region-fetch` | ftp.ebi.ac.uk, www.ebi.ac.uk | eQTL Catalogue summary statistics for a region. Cache: `EQTL_CATALOGUE_CACHE_DIR`. | none |
| `gwas-catalog-region-fetch` | ftp.ebi.ac.uk | GWAS Catalog summary statistics for a region. Cache: `GWAS_CATALOG_CACHE_DIR`. | none |
| `ld-1000g-region-compute` | ftp.1000genomes.ebi.ac.uk, www.cog-genomics.org | 1000 Genomes reference genotypes for the region, and the plink binary if `PLINK_BIN` is unset. LD is computed locally. | none |
| `ukb-ppp-region-fetch` | www.synapse.org, repo-prod.prod.sagebase.org | UKB-PPP summary statistics for a region. Cache: `UKB_PPP_CACHE_DIR`. | `SYNAPSE_AUTH_TOKEN` |
| `bioconductor-bridge` | bioconductor.org | Package metadata for recommendations. | none |
| `busco-assessor` | eutils.ncbi.nlm.nih.gov, ftp.ensemblgenomes.org | Taxonomy lookups and BUSCO lineage datasets. | `NCBI_API_KEY` (optional) |
| `deepspot-m` | huggingface.co | Model weights on first use. Inference is local. | none |
| `proteomics-clock` | raw.githubusercontent.com | Published coefficient tables, cached under `CLAWBIO_CACHE`. | none |
| `arrayexpress-fetch` | www.ebi.ac.uk (BioStudies API, BioSamples), ftp.ebi.ac.uk | The accession or search phrase you typed. `--command download` fetches MAGE-TAB, raw or processed files from the FTP host the API advertises; `--command sdrf` and `--command samplesheet` read the attached SDRF from that same host. It emits no download script: FASTQ reads are brokered to ENA, so use `ena-fetch` for those. | none |
| `biostudies-fetch` | www.ebi.ac.uk (BioStudies API, BioSamples), ftp.ebi.ac.uk | The accession or search phrase you typed. `--command download` fetches the study's attached files from the FTP host the API advertises. | none |
| `ena-fetch` | www.ebi.ac.uk (ENA Portal + Browser), ftp.sra.ebi.ac.uk | The accession or Portal query you typed. `--command download` fetches FASTQ or submitted files. `--command download-script` only writes a script; `--run`/`--submit` execute it and are off by default. | none |
| `geo-fetch` | eutils.ncbi.nlm.nih.gov, www.ncbi.nlm.nih.gov (GEO accession pages), ftp.ncbi.nlm.nih.gov, www.ebi.ac.uk (ENA Portal) | The accession or search phrase you typed. GEO series are resolved to their SRA project and then to ENA for FASTQ links; `samplesheet`, `runtable` and `metadata-table` also read GEO's accession pages on www.ncbi.nlm.nih.gov. `--command download` fetches series matrix / SOFT / MINiML / supplementary files. | `NCBI_EMAIL`, `NCBI_API_KEY` — read from the environment but **only sent with `--use-ncbi-credentials`**; presence of the variable is not consent |
| `pride-fetch` | www.ebi.ac.uk (PRIDE API), ftp.pride.ebi.ac.uk | The accession or keyword you typed. `--command download` fetches project files, and a submitter SDRF is read from the FTP host. `--command download-script` only writes a script. | none |
| `nfcore-rnaseq-wrapper`, `nfcore-sarek-wrapper`, `nfcore-scrnaseq-wrapper` | nf-co.re, github.com, and the container registries the pipeline declares | Nextflow pulls the pinned pipeline and its containers. Your samples stay in the local work directory. Set `NXF_OFFLINE=true` with pre-pulled assets to forbid all of it. | none (Sentieon licence variables for that sarek path only) |
| `bj-expression-wrapper` | ftp.ncbi.nlm.nih.gov and ftp.ensembl.org (public genome, annotation and transcript files, only if you build your own references with `download_references.sh`), public.ecr.aws and quay.io (container images, pulled by `apptainer_sandboxes.py` and by the Nextflow run), bioskryb-public-data.s3.amazonaws.com (BioSkryb's reference bundle, the pipeline's default `genomes_base`, not readable anonymously), and any remote FASTQ URLs you put in the sample sheet. | The wrapper makes no network call itself and sends no email or notification: it writes files and runs `nextflow`. The pipeline arrives as a zip file you unpack, so nothing is cloned. The Nextflow run fetches reference files and containers; your FASTQs stay in the local work directory unless the sheet already points at remote URLs. Container pulls can also contact blob or CDN hosts that only appear at pull time, so the registry list above is the declared minimum, not a complete allow-list. Not verified: whether the pipeline's own configuration enables reporting to an external service. To avoid the reference download, point `--genomes-base` at the supplied GenomeReferences archive or a local mirror; `NXF_OFFLINE=true` with pre-pulled sandboxes covers the rest. | none |

### Allowlisting for the public-archive skills

The archive skills split their traffic across two kinds of host, and networks
routinely allow one and block the other. That produces a confusing failure in
which `metadata` and `search` work normally while `download` hangs and times
out. It looks like a bad accession; it is a firewall.

**This is not a port problem, and opening FTP ports will not fix it.** Despite
the `ftp.*` hostnames, these skills never speak the FTP protocol: every
`ftp://` URL an archive advertises is rewritten to `https://` before it is
opened, so all traffic is ordinary **HTTPS on TCP/443**. What differs is the
destination host, not the port or protocol.

Checked 2026-09-22, the EBI file hosts share one address, distinct from the
metadata host:

| Host | Role | Address (2026-09-22) |
|---|---|---|
| `www.ebi.ac.uk` | BioStudies / ENA / PRIDE **metadata** APIs | `193.62.193.80` |
| `ftp.ebi.ac.uk` | BioStudies + ArrayExpress **file bytes** | `193.62.193.165` |
| `ftp.sra.ebi.ac.uk` | ENA **FASTQ** bytes | `193.62.193.165` |
| `ftp.pride.ebi.ac.uk` | PRIDE **file** bytes, submitter SDRFs | `193.62.193.165` |
| `eutils.ncbi.nlm.nih.gov` | GEO E-utilities | `34.107.134.59` |
| `www.ncbi.nlm.nih.gov` | GEO accession pages (SRA project, sample SOFT) | `34.107.134.59` (2026-09-30) |
| `ftp.ncbi.nlm.nih.gov` | GEO series matrix / SOFT / supplementary | `130.14.250.7`, `130.14.250.10` |

So the request to a network administrator is *"allow these destination
hostnames outbound on TCP/443"*, not *"open a port"*. Prefer allowlisting by
hostname — the addresses above are load balancers and can change.

Diagnose with the host, not the accession:

```bash
for h in www.ebi.ac.uk ftp.ebi.ac.uk ftp.sra.ebi.ac.uk ftp.pride.ebi.ac.uk \
         eutils.ncbi.nlm.nih.gov www.ncbi.nlm.nih.gov ftp.ncbi.nlm.nih.gov; do
  printf '%-26s %s\n' "$h" "$(curl -sS -o /dev/null -m 15 -w '%{http_code}' "https://$h/" 2>&1)"
done
# 200/3xx/403 = reachable (the server answered);  000 = blocked before it could
```

Generated download scripts are built to survive a flaky link. **`curl` is the
default**; `--tool wget` is the alternative, and both resume a dropped
multi-gigabyte transfer rather than restarting it (`-C -` for curl, `-c` for
wget — verified against GNU Wget 1.25.0 on 2026-09-23: a truncated file
produced `206 Partial Content`, only the remainder was transferred, and the
result was byte-identical to a fresh download). Both also get `--retry 5` with
a 10 s wait and a 30 s connect timeout.

curl is the default for the two things wget cannot do. It aborts a transfer
that has stalled near 0 B/s (`--speed-limit`/`--speed-time`) instead of hanging
until the job's walltime, and it retries an HTTP **403** — which EBI returns
under a burst of requests, and which a plain `--retry` does not cover.
`--retry-all-errors` is probed for at run time rather than hardcoded, because
it needs curl >= 7.71 and older clusters ship 7.29.

Two traps worth knowing. A generated `download-script` is often run on a
compute node with stricter egress than the login node it was written on, so
test the hosts where the script will actually run. And `geo-fetch` reads run
metadata from **ENA**, so the samplesheets it writes carry
`ftp.sra.ebi.ac.uk` URLs even though the skill itself only touched NCBI hosts.

## Class 5: agent hosts

ClawBio does not ship a chat bot. Whichever agent host you use to drive ClawBio (Claude Code,
an OpenClaw gateway, Hermes Agent, or a local model) sends your messages, photos and voice notes
to its own language-model provider, and any messaging platform it runs on sees every message by
construction. Check that host's own data handling. `drug-photo` has no code of its own: the photo
is interpreted by the vision model of whichever agent is driving the skill.

## Viewer assets

Two skills reference public CDNs for display only. Neither sends any data.

| Skill | Host(s) | What is fetched |
|-------|---------|-----------------|
| `struct-predictor` | cdnjs.cloudflare.com | 3Dmol.js, fetched when the HTML viewer is built, with an inline copy as fallback. |
| `analyze-fasta` | fonts.googleapis.com | Web fonts referenced by the HTML report, loaded by your browser when you open it. |

## Checked and found to make no outbound call

These were on the list of things to check because their names or descriptions
suggest a service, and they do not call one: `bioqc-mcp` (a local stdio MCP
server), `turingdb-graph` (localhost only), `affinity-proteomics`, `wgs-prs`,
`genome-compare`, `pharmgx-reporter` (the Ensembl URLs in its source are
comments and citation links), and `drug-photo` (no code).

## Running ClawBio with egress blocked

- Everything not in classes 2 to 5 works with outbound network blocked once
  class 1 assets are cached.
- Class 3 skills need Ensembl VEP, gnomAD or ClinVar. Until a local backend
  exists, exclude them or route their hosts through an internal mirror you
  control.
- Never put an API key in a skill's input file or output directory.
  Reproducibility bundles record commands and file paths, so review them
  before sharing.
- ClawBio is a research tool, not a medical device. This page is a factual
  description of network behaviour, not a compliance statement under GDPR,
  HIPAA or any other regime. Your institution's own review still applies.

## Keeping this page true

`tests/test_data_handling_doc.py` scans every skill for outbound-call code
(`requests`, `urllib`, `httpx`, the Genomic Intelligence client, Nextflow and
`uvx` launches, cloud SDKs) and for declared remote endpoints in SKILL.md
frontmatter, and fails when a skill it finds is not named on this page. When
you add a network call to a skill, add a row here in the same pull request and
say what is sent.
