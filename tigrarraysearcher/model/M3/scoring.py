"""Frozen inference-only NumPy ridge and histogram-tree evaluator."""
import numpy as np

from tigrarraysearcher.model.trees import histogram_bins, tree_prediction


def infer(x, model):
    if len(x) == 0:
        return np.empty(0)
    baseline = model["baseline"]
    pred = (
        (x - np.array(baseline["mean"])) / np.array(baseline["sd"])
    ) @ np.array(baseline["beta"]) + baseline["intercept"]
    bins = histogram_bins(x, model["cuts"])
    for tree in model["trees"]:
        pred += model["learning_rate"] * tree_prediction(bins, tree)
    return pred
