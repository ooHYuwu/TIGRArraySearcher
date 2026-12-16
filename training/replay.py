"""Reproduce the held-out metrics or replay one archived numerical fit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "fit"))


def load(path):
    return json.loads(path.read_bytes())


def file_hash(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def parameter_hash(model):
    data = json.dumps(model, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode("utf-8")).hexdigest()


def unpack(model, package):
    if model == "M1":
        return {k: value for k, value in package.items() if k != "feature_names"}
    return package["full_model"]


def weighted_auc_ap(scores, positive, multiplicity):
    import numpy as np

    order = np.argsort(-scores, kind="stable")
    scores = scores[order]
    p = positive[order]
    w = multiplicity[order]
    end = np.r_[np.flatnonzero(np.diff(scores)), len(scores) - 1]
    tp = np.r_[0., np.cumsum(w * p, dtype=float)[end]]
    fp = np.r_[0., np.cumsum(w * ~p, dtype=float)[end]]
    recall, fpr = tp / tp[-1], fp / fp[-1]
    auc = np.sum(np.diff(fpr) * (recall[:-1] + recall[1:]) * 0.5)
    ap = np.sum(np.diff(recall) * tp[1:] / (tp[1:] + fp[1:]))
    return float(auc), float(ap)


def run(data_dir, model, refit, variant):
    import numpy as np
    import boost_ranking as dr
    import learned_stem_probe_snapshot as sl

    audit = load(data_dir / "checks" / (model + ".json"))
    matrix = data_dir / "matrices" / ("rows." + model + ".npz")
    if file_hash(matrix) != audit["source_matrix_sha256"]:
        raise ValueError(f"{model} candidate matrix differs from the frozen input")
    if variant not in audit["package_sha256"]:
        raise ValueError(f"No archived {model} fit named {variant}")
    path = data_dir / "fits" / model / (variant + ".json")
    if file_hash(path) != audit["package_sha256"][variant]:
        raise ValueError(f"{model}/{variant} fit differs from the archived file")
    package = load(path)
    with np.load(matrix, allow_pickle=False) as z:
        if z["feature_names"].tolist() != package["feature_names"]:
            raise ValueError("Matrix feature order differs from the archived fit")
        x = np.asarray(z["X"], dtype=np.float64)
        y = np.asarray(z["y"], dtype=np.float64)
        fold = z["fold"] if "fold" in z else z["inner_fold"]
        fitted = unpack(model, package)
        if parameter_hash(fitted) != audit["parameter_sha256"][variant]:
            raise ValueError(f"{model}/{variant} parameter checksum mismatch")
        if refit:
            keep = fold >= 0
            if variant != "full_train":
                excluded = int(variant.rsplit("_", 1)[1])
                keep &= fold != excluded
                if variant.startswith("nested_"):
                    keep &= fold != (excluded + 1) % 5
            if model == "M1":
                weight = np.asarray(z["weight"], dtype=np.float64)
                rebuilt = sl.fit_ranker(x[keep], y[keep], weight[keep], 30)
            else:
                rebuilt = dr.train(x[keep], y[keep], trees=20 if model == "M3" else 30)
            digest = parameter_hash(rebuilt)
            result = dict(model=model, fit=variant, rows=int(keep.sum()),
                          computed_parameter_sha256=digest, archived_parameter_sha256=audit["parameter_sha256"][variant])
            print(json.dumps(result), flush=True)
            if digest != audit["parameter_sha256"][variant]:
                raise ValueError("Numerical refit differs from the archived parameters; check the numerical environment.")
            return
        test = fold == -1
        scores = sl.predict(x[test], fitted) if model == "M1" else dr.infer(x[test], fitted)
        positive = y[test] > 0 if model in ("M3", "M4") else y[test] >= .5
        auc, ap = weighted_auc_ap(scores, positive, z["multiplicity"][test])
        expected = load(data_dir / "checks/held_out.json")[model]["test"]
        if not np.allclose([auc, ap], [expected["AUROC"], expected["AP"]], rtol=0., atol=1e-12):
            raise ValueError(f"{model} held-out metrics differ from the published values")
        print(json.dumps(dict(model=model, held_out_rows=int(test.sum()), AUROC=auc, AP=ap)), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("verify", "refit"))
    parser.add_argument("--data-dir", type=Path, default=HERE,
                        help="Training data directory containing matrices/, fits/ and checks/ (default: beside replay.py)")
    parser.add_argument("--model", choices=("M1", "M2", "M3", "M4"))
    parser.add_argument("--fit", default="full_train",
                        help="full_train, oof_0 through oof_4, or nested_0 through nested_4 (M2 only)")
    args = parser.parse_args()
    if args.action == "verify" and args.fit != "full_train":
        parser.error("Held-out verification uses the full training fit.")
    if args.action == "refit" and not args.model:
        parser.error("Select one archived model with --model.")
    missing = [name for name in ("matrices", "fits", "checks") if not (args.data_dir / name).is_dir()]
    if missing:
        parser.error(f"Missing training data in {args.data_dir} ({', '.join(missing)}). "
                     "Pass --data-dir PATH to the extracted TIGR-AS training data.")
    try:
        for model in ([args.model] if args.model else ["M1", "M2", "M3", "M4"]):
            run(args.data_dir, model, args.action == "refit", args.fit)
    except FileNotFoundError as error:
        parser.error(f"Missing training file {error.filename}. Check the download and --data-dir.")


if __name__ == "__main__":
    main()
