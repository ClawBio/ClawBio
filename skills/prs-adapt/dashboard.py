"""Generate a self-contained, local view of a PRS-Adapt demo result."""
import argparse
import json
from pathlib import Path


PAGE = """<!doctype html>
<html lang="en">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PRS-Adapt | Qatar type 2 diabetes</title>
<style>
:root{font:16px system-ui,sans-serif;color:#203230;background:#f5f7f4}
body{margin:0}main{max-width:880px;margin:auto;padding:40px 22px}
h1{font-size:clamp(2rem,5vw,3.4rem);letter-spacing:-.04em;margin:0}
h2{font-size:1.25rem;margin:0 0 12px}p{line-height:1.55}
section{background:white;border:1px solid #d6e0db;border-radius:12px;padding:22px;margin:18px 0}
label{display:block;font-weight:650;margin-bottom:6px}
select{background:white;font:inherit;padding:7px 10px;border-radius:5px;border:1px solid #849790;color:inherit}
table{width:100%;border-collapse:collapse;margin-top:12px}
th,td{padding:9px 6px;text-align:left;border-bottom:1px solid #e4ebe7}
a{color:#236050}figure{margin:1rem 0 0}img{width:100%;height:auto}
</style>
<main>
<h1>PRS-Adapt</h1>
<p>Evidence-guided adaptation for prevalent type 2 diabetes in Qatar</p>
<section>
<h2>Real public reference genotypes</h2>
<p id="coverage"></p>
<label for="pop">1000 Genomes superpopulation</label>
<select id="pop"></select>
<p id="distribution" aria-live="polite"></p>
<figure>__DISTRIBUTION__</figure>
</section>
<section>
<h2>Real Qatar aggregate evidence</h2>
<p id="partial" aria-live="polite"></p>
<p>The comparison uses the same selected, allele-aligned loci in Qatar and the chosen reference group. This estimates part of the raw score, without measuring how well it predicts diabetes.</p>
</section>
<section>
<h2>Published Qatar Biobank benchmark</h2>
<table><thead><tr><th>Score</th><th>Score-only AUC</th><th>With age, sex and BMI</th></tr></thead><tbody id="benchmark"></tbody></table>
<p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11059680/">Elashi et al., Results and Figure 4</a></p>
</section>
<section>
<h2>Simulated outcomes on real raw scores</h2>
<label for="model">Model</label><select id="model"></select>
<p id="metrics" aria-live="polite"></p>
<p>The source predictor is illustrative. AUC measures ranking, and a lower Brier score means smaller probability errors on this simulated holdout.</p>
<figure>__CALIBRATION__</figure>
</section>
<p>Independent Qatar outcome-linked validation is pending.</p>
</main>
<script type="application/json" id="source">__DATA__</script>
<script>
const data = JSON.parse(document.querySelector('#source').textContent);
const byId = id => document.getElementById(id);
const n = v => v.toLocaleString('en-US');
const fixed = (v, precision=4) => v === null ? '—' : v.toFixed(precision);
const percent = v => (v*100).toFixed(1)+'%';
const {reference, target, outcomes, evidence} = data;
byId('coverage').textContent = n(reference.scored)+' participants scored, '
  +n(reference.matched_rows)+'/'+n(reference.published_rows)+' scoring rows matched, '
  +percent(reference.absolute_weight_coverage)+' of absolute catalog weight covered. '+(reference.author_excluded_rows || 0)+' Catalog rows are marked unused by the authors.';
function choose(id, entries, update) {
  const select = byId(id);
  for (const entry of entries) {
    const option = document.createElement('option');
    option.value = entry;
    option.textContent = entry.replaceAll('_', ' ');
    select.append(option);
  }
  select.addEventListener('change', () => update(select.value));
  update(select.value);
}
choose('pop', Object.keys(reference.by_superpopulation), group => {
  const s = reference.by_superpopulation[group], q = target.comparisons[group];
  byId('distribution').textContent = 'n='+n(s.n)+' | Mean '+fixed(s.mean)
    +' | 5th–95th percentiles '+fixed(s.p05)+' to '+fixed(s.p95)+'.';
  byId('partial').textContent = n(target.variants)+' loci | Qatar expected partial score '
    +fixed(target.target_expected_partial_score,5)+' | Qatar minus '+group+' '
    +fixed(q.target_minus_reference,5)+'.';
});
for (const b of evidence.prevalent_t2d) {
  const row = byId('benchmark').insertRow();
  for (const value of [b.id, fixed(b.auroc,2), fixed(b.with_covariates,2)]) {
    row.insertCell().textContent = value;
  }
}
choose('model', Object.keys(outcomes.models), model => {
  const m = outcomes.models[model].metrics;
  byId('metrics').textContent = 'Test n='+n(outcomes.test_n)+' | AUROC '+fixed(m.auroc)
    +' | AUPRC '+fixed(m.auprc)+' | Brier '+fixed(m.brier)
    +' | Calibration intercept '+fixed(m.calibration_intercept)+' | Slope '+fixed(m.calibration_slope)+'.';
});
</script>
</html>"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path, help="Demo result.json produced with both plots")
    args = parser.parse_args()
    source = args.result
    data = json.loads(source.read_text(encoding="utf-8"))["data"]
    if not data.get("simulated") or not data.get("target", {}).get("variants"):
        parser.error("The dashboard expects a demo with simulated outcomes and matched Qatar loci")
    selected = {key: data[key] for key in ("reference", "target", "outcomes", "evidence")}
    payload = json.dumps(selected, ensure_ascii=False).replace("<", "\\u003c")
    plots = [
        (token, (source.parent / filename).read_text(encoding="utf-8"))
        for token, filename in (("__DISTRIBUTION__", "population_scores.svg"), ("__CALIBRATION__", "calibration.svg"))
    ]
    page = PAGE.replace("__DATA__", payload)
    for token, plot in plots:
        page = page.replace(token, plot, 1)
    (source.parent / "dashboard.html").write_text(page + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
