"""Two-parameter logistic updates and fixed-test evaluation."""
import math
import random
from collections import defaultdict
from itertools import groupby
from statistics import mean


def sigmoid(x):
    if x < 0:
        e = math.exp(x)
        return e / (1 + e)
    return 1 / (1 + math.exp(-x))


def logit(p):
    return math.log(p) - math.log1p(-p)


def finite(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Inputs must be finite")
    return result


def fit(x, y, fixed=None):
    if len(set(y)) < 2:
        raise ValueError("Calibration needs both outcome classes")
    if fixed is None and max(x) - min(x) < 1e-10:
        raise ValueError("Slope needs varying predictor values")
    a, b = 0.0, fixed if fixed is not None else 0.0

    def loss(a, b):
        total = 0.0
        for value, outcome in zip(x, y):
            eta = a + b * value
            total += max(eta, 0) - eta * outcome + math.log1p(math.exp(-abs(eta)))
        return total

    for _ in range(90):
        residual, weight = [], []
        for v, outcome in zip(x, y):
            p = sigmoid(a + b * v)
            residual.append(outcome - p)
            weight.append(p * (1 - p))
        h00 = sum(weight)
        if h00 < 1e-9:
            break
        g0 = sum(residual)
        da, db = g0 / h00, 0.0
        if fixed is None:
            g1 = sum(v * r for v, r in zip(x, residual))
            h01 = sum(v * w for v, w in zip(x, weight))
            h11 = sum(v * v * w for v, w in zip(x, weight))
            determinant = h00 * h11 - h01 ** 2
            if determinant < 1e-12:
                break
            da = (g0 * h11 - g1 * h01) / determinant
            db = (g1 * h00 - g0 * h01) / determinant
        if max(abs(da), abs(db)) < 1e-8:
            return {"intercept": a, "slope": b}
        step = 1
        old = loss(a, b)
        while step > 1e-8 and loss(a + step * da, b + step * db) > old + 1e-10:
            step /= 2
        a, b = a + step * da, b + step * db
        if max(abs(a + b * min(x)), abs(a + b * max(x))) > 45:
            break
    raise ValueError("Logistic fit is unstable or separated")


def metrics(p, y, calibration=True):
    n_pos, n_neg = sum(y), len(y) - sum(y)
    brier = mean((a - b) ** 2 for a, b in zip(p, y))
    result = {"brier": brier, "auroc": None, "auprc": None,
              "calibration_intercept": None, "calibration_slope": None}
    if not n_pos or not n_neg:
        return result
    tp = fp = ap = roc = 0
    ranked = sorted(zip(p, y), reverse=True)
    for _, tied in groupby(ranked, key=lambda item: item[0]):
        group = [outcome for _, outcome in tied]
        positives, negatives = sum(group), len(group) - sum(group)
        roc += negatives * (tp + positives / 2)
        tp, fp = tp + positives, fp + negatives
        ap += positives * tp / (tp + fp)
    result.update(auroc=roc / (n_pos * n_neg), auprc=ap / n_pos)
    if calibration:
        logits = [logit(min(max(value, 1e-12), 1 - 1e-12)) for value in p]
        for name, frozen in (("intercept", 1.0), ("slope", None)):
            try:
                result[f"calibration_{name}"] = fit(logits, y, frozen)[name]
            except ValueError:
                pass
    return result


def quantile(values, p):
    values = sorted(values)
    index = (len(values) - 1) * p
    low = int(index)
    return values[low] + (index - low) * (values[min(low + 1, len(values) - 1)] - values[low])


def evaluate(rows, bootstrap=100):
    if not rows:
        raise ValueError("An outcome-linked table is required")
    features = [f for f in ("source_probability", "score") if any(row.get(f, "") for row in rows)]
    if len(features) != 1:
        raise ValueError("Provide exactly one complete predictor column")
    feature = features[0]
    train, test, seen, families = [], [], set(), {}
    for row in rows:
        name, split = row.get("id"), row.get("split")
        if not name or name in seen or split not in {"calibration", "test"}:
            raise ValueError("Require a unique id and calibration or test split")
        seen.add(name)
        family = ("family", row["family_id"]) if row.get("family_id") else ("person", name)
        if families.setdefault(family, split) != split:
            raise ValueError("A family crosses the calibration and test split")
        y = row.get("outcome")
        if y not in {"0", "1"} or not row.get(feature):
            raise ValueError("Require a binary outcome and a complete predictor")
        x = finite(row[feature])
        if feature == "source_probability":
            if not 0 < x < 1:
                raise ValueError("Frozen probabilities must be strictly between zero and one")
            x = logit(x)
        target = train if split == "calibration" else test
        target.append((x, int(y), family))
    if not train or not test:
        raise ValueError("Both calibration and test splits are required")

    train_x, train_y, _ = zip(*train)
    test_x, test_y, test_groups = zip(*test)
    if len(set(train_y)) != 2 or len(set(test_y)) != 2:
        raise ValueError("Both splits require both outcome classes")
    per_class = min(sum(train_y), len(train_y) - sum(train_y))
    if per_class < 10:
        raise ValueError("Insufficient calibration data: require at least 10 observations in each class")
    if feature == "score" and per_class < 20:
        raise ValueError("Insufficient calibration data for a local slope: require at least 20 per class")
    if feature == "score":
        center = mean(train_x)
        sd = math.sqrt(mean((x - center) ** 2 for x in train_x))
        if sd == 0:
            raise ValueError("Training scores must vary")
        train_x = [(x - center) / sd for x in train_x]
        test_x = [(x - center) / sd for x in test_x]
        models = {}
        options = [("local_logistic", None)]
    else:
        models = {"original": {"fit": {"intercept": 0, "slope": 1}}}
        options = [("intercept_only", 1.0), ("intercept_slope", None)]
    skipped = {}
    for name, fixed in options:
        if fixed is None and per_class < 20:
            skipped[name] = "Require at least 20 calibration observations in each class to estimate a slope"
            continue
        try:
            models[name] = {"fit": fit(train_x, train_y, fixed)}
        except ValueError as e:
            skipped[name] = str(e)
    if feature == "score" and models:
        models["local_logistic"]["score_center"] = center
        models["local_logistic"]["score_sd"] = sd

    predictions = {}
    for name, model in models.items():
        a, b = model["fit"].values()
        probs = [sigmoid(a + b * v) for v in test_x]
        predictions[name] = probs
        model["metrics"] = metrics(probs, test_y)
        bins = defaultdict(list)
        for p, y in zip(probs, test_y):
            bins[min(9, int(10 * p))].append((p, y))
        model["calibration_bins"] = [
            {"predicted": mean(p for p, _ in values), "observed": mean(y for _, y in values), "n": len(values)}
            for _, values in sorted(bins.items())
        ]
    if bootstrap and predictions:
        groups = defaultdict(list)
        for i, group in enumerate(test_groups):
            groups[group].append(i)
        units = list(groups.values())
        rng = random.Random(1597)
        draws = defaultdict(list)
        for _ in range(bootstrap):
            sample = [i for unit in rng.choices(units, k=len(units)) for i in unit]
            ys = [test_y[i] for i in sample]
            estimates = {name: metrics([p[i] for i in sample], ys, calibration=False)
                         for name, p in predictions.items()}
            for name, stats in estimates.items():
                for metric in ("auroc", "auprc", "brier"):
                    value = stats[metric]
                    if value is not None:
                        draws[name, "test_ci", metric].append(value)
                        baseline = estimates.get("original", {}).get(metric)
                        if baseline is not None and name != "original":
                            draws[name, "delta_vs_original_ci", metric].append(value - baseline)
        for (name, key, metric), values in draws.items():
            models[name].setdefault(key, {})[metric] = [quantile(values, 0.025), quantile(values, 0.975)]
    return {"feature": feature, "calibration_n": len(train), "calibration_events": sum(train_y),
            "test_n": len(test), "test_events": sum(test_y), "models": models, "skipped": skipped,
            "bootstrap": {"replicates": bootstrap, "scope": "held-out sampling uncertainty conditional on fitted models",
                          "resampling_unit": "family where supplied, otherwise individual"}}


def simulate(scores):
    """Simulate outcomes from real raw scores and construct an illustrative frozen predictor."""
    rng = random.Random(804)
    order = rng.sample(range(len(scores)), len(scores))
    training_size = len(order) // 3
    training = [scores[i] for i in order[:training_size]]
    center = mean(training)
    sd = math.sqrt(mean((x - center) ** 2 for x in training))
    return [
        {"id": str(i), "split": "calibration" if j < training_size else "test",
         "source_probability": str(sigmoid(-1.3 + 0.8 * (scores[i] - center) / sd)),
         "outcome": str(int(rng.random() < sigmoid(-0.9 + 0.55 * (scores[i] - center) / sd)))}
        for j, i in enumerate(order)
    ]
