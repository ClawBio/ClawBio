# Replication across biobanks

How replication is called for each biobank pair and across all three, and which pairs are
never compared.

**Replication**: per pair, `n_shared` = harmonized outcomes BOTH catalogs carry with a
readable file, whatever the lookup could read (an outage cannot loosen the threshold; an
unreadable MVP study is known from the catalog before any read). Default three biobanks:
Pan-UK Biobank x FinnGen 589, Pan-UK Biobank x MVP 724, FinnGen x MVP 157. Replicates = both
p < 0.05 / n_shared, same sign. Other verdicts: same direction significant in one only;
opposite directions significant in both; significant in one only, direction not shared;
significant in both with a direction withheld; tested in both, significant in neither; and
three no-comparison verdicts (not tested in one, not read in one, low confidence in one). An
outcome one dataset of a pair does not carry is `no_counterpart` for that pair: drawn blank,
not counted. With three datasets, outcomes all three carry (157 by default) get a
`three_way` class at 0.05 / n_shared_3: replicates in all three, in two (the pair named),
discordant, a direction unavailable, significant in one only, null in all three, or the
worst missing cell's no-comparison class. Fewer outcomes are shared by all three than by a
pair, so that line is looser than the pairs'; the figure says so. 5e-8 is drawn on the
figures for reference and decides nothing.

**Sample overlap**: each dataset in `datasets.yaml` declares the participant groups it is
computed from (`samples:`; `mvp_meta` lists the four MVP groups). Two datasets whose groups
intersect share participants, and agreement between them is not independent replication
(the bias participant overlap causes is documented for two-sample Mendelian randomization:
Burgess S, Davies NM, Thompson SG. Genet Epidemiol. 2016;40(7):597-608.
doi:10.1002/gepi.21998. PMID 27625185). Such a pair is
never compared: it has no `n_shared`, threshold, verdicts, counts, strip or panel; it is
listed in `result.json` under `replication.excluded_pairs` with the reason `not_independent`,
and the report names it and the shared participants; the matrix title names it. With three
datasets, any such pair withholds the three-way class. No dataset's rows are dropped.
When an MVP group and the MVP meta-analysis are both read with a third biobank, each can
replicate against it; those two verdicts are not independent of each other (the group's
participants are in both), so they are one piece of evidence, not two.
Overlap is declared rather than derived from ancestry labels so that a meta-analysis pooling
two biobanks (FinnGen publishes FinnGen + UK Biobank meta-analyses) is caught against either.
That UK Biobank, FinnGen and MVP share no participants rests on study design, not
measurement; `datasets.yaml` marks it `assumed_by_design (unverified)`. A pair from one
biobank and two ancestry groups (separate participants, shared outcome definitions) is
compared and headed "same biobank, different ancestry group".

**Cross-ancestry pairs**: a compared pair of different ancestry groups (FinnGen's Finnish
participants count as European), or one with a multi-population meta-analysis, carries
"Effect sizes are not compared across ancestry groups (allele frequency and linkage with the
causal variant differ); the verdict uses sign and significance only." The verdicts are
unchanged; that pair's paired-effects panel gives no correlation.
