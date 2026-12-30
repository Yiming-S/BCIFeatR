"""Verify BCIFeatR default benchmark tables with Python's standard library."""

import csv
import math
from collections import Counter, defaultdict
from statistics import mean, stdev


METHODS = {
    "logvar", "logvar_pca", "CSP", "FBCSP", "FBCSSP", "TS", "ACM_TS",
    "Riemannian", "ATM", "FB_TS", "TWSB", "RW_FBCSP", "bandpower",
    "Hjorth", "MVAR", "MSVAR", "MDM", "MF", "MSVAR_direct", "CSP_MSVAR",
}
METRICS = ("accuracy", "BA", "train_s", "test_s", "total_s")
TOTALS = {"bnci": 2241, "zhou": 1199}
DIRECT = {"MDM", "MF", "MSVAR_direct", "CSP_MSVAR"}

# Fixed split sizes from the previous cross-session protocol. Each entry
# gives training count, test class 1 count and test class 2 count.
BNCI = [
    (324, 109, 119), (329, 122, 123), (296, 122, 108),
    (399, 154, 153), (382, 134, 139), (295, 123, 128),
    (356, 114, 118), (328, 119, 111), (317, 121, 124),
]
ZHOU = [
    [(200, 60, 59), (219, 50, 50), (219, 50, 50)],
    [(190, 50, 50), (200, 45, 45), (190, 50, 50)],
    [(200, 50, 50), (200, 50, 50), (200, 50, 50)],
    [(200, 45, 45), (190, 50, 50), (190, 50, 50)],
]
SPLITS = {("bnci", f"B{i:02d}", "1"): size for i, size in enumerate(BNCI, 1)}
SPLITS.update({("zhou", f"sub{i}", str(j)): size
               for i, sessions in enumerate(ZHOU, 1)
               for j, size in enumerate(sessions, 1)})


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(root, version, name, index, expected):
    rows = {}
    with (root / name).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        check(len(columns) == len(set(columns)), f"{name} has duplicate column names")
        check(set(index + METRICS) <= set(columns), f"{name} missing required columns")
        for row in reader:
            check(None not in row and None not in row.values(),
                  f"{name} row {reader.line_num} has the wrong number of fields")
            key = tuple(row[k] for k in index)
            check(key not in rows, f"{name} duplicate key {key}")
            check((name == "subjects.csv" or row.get("version") == version), f"{name} {key} wrong release")
            rows[key] = row
    missing, extra = expected - rows.keys(), rows.keys() - expected
    check(not missing and not extra,
          f"{name} missing {sorted(missing)[:5]}, unexpected {sorted(extra)[:5]}")
    return rows


def compare(key, row, calculated):
    for field, expected in calculated.items():
        actual = float(row[field])
        check(math.isfinite(actual) and math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-12),
              f"{key} {field} is {actual}, expected {expected}")


def evaluate_fold(key, row):
    a, b, c, d = (int(row[field]) for field in ("c11", "c12", "c21", "c22"))
    train, n = int(row["n_train"]), int(row["n_test"])
    check(min(a, b, c, d) >= 0 and a + b + c + d == n, f"{key} invalid confusion matrix")
    check((train, a + b, c + d) == SPLITS[key[:3]], f"{key} split size or class counts differ")
    fit, predict = float(row["train_s"]), float(row["test_s"])
    check(all(math.isfinite(t) and t > 0 for t in (fit, predict)), f"{key} invalid time")
    return dict(accuracy=(a + d) / n, BA=(a / (a + b) + d / (c + d)) / 2,
                train_s=fit, test_s=predict, total_s=fit + predict)


def aggregate(root, version, groups, name, index, with_sd=False):
    table = read(root, version, name, index, groups.keys())
    results = {}
    for key, points in groups.items():
        values = {m: mean(r[m] for r in points) for m in METRICS}
        if with_sd:
            values.update({m + "_sd": stdev(r[m] for r in points) for m in METRICS})
        compare(key, table[key], values)
        if with_sd:
            check(int(table[key]["n_subjects"]) == len(points), f"{key} participant count differs")
        results[key] = values
    return results


def verify(root, version):
    check(version in ("0.4.0", "0.4.1"), "Unknown benchmark version")
    expected = {split + (method,) for split in SPLITS for method in METHODS}
    folds = read(root, version, "folds.csv", ("dataset", "subject", "fold", "method"), expected)
    totals = Counter()
    by_subject = defaultdict(list)
    for key, row in folds.items():
        dataset, subject, _, method = key
        expected_estimator = method if method in DIRECT else "LW_LDA"
        check(row["estimator"] == expected_estimator, f"{key} unexpected estimator")
        check(int(row["warnings"]) == 0, f"{key} warning during fit or prediction")
        if method == "RW_FBCSP":
            expected_features = 8 if version == "0.4.1" else (12 if dataset == "zhou" else 9)
            check(int(row["features"]) == expected_features, f"{key} unexpected RW_FBCSP width")
        scores = evaluate_fold(key, row)
        compare(key, row, scores)
        totals[dataset, method] += int(row["n_test"])
        by_subject[dataset, subject, method].append(scores)
    for method in METHODS:
        for dataset, n in TOTALS.items():
            check(totals[dataset, method] == n, f"{dataset} {method} expected {n} test trials")

    subjects = aggregate(root, version, by_subject, "subjects.csv", ("dataset", "subject", "method"))
    by_dataset = defaultdict(list)
    for (dataset, subject, method), scores in subjects.items():
        by_dataset[dataset, method].append(scores)
    summary = aggregate(root, version, by_dataset, "summary.csv", ("dataset", "method"), with_sd=True)
    print(f"Verified {len(folds)} confusion matrices for {len(METHODS)} methods, "
          "each with 21 splits and 3,440 test trials (1,199 Zhou and 2,241 BNCI).")
    print(f"Verified {len(subjects)} participant and {len(summary)} dataset rows. "
          "Accuracy, balanced accuracy, training, prediction and total time agree, "
          "including all five between-subject sample standard deviations.")
