"""Histogram binning and tree traversal shared by the frozen scoring models."""
import numpy as np


def histogram_bins(x, cuts):
    return np.stack(
        [np.searchsorted(c, x[:, j], side="right") for j, c in enumerate(cuts)], axis=1
    )


def tree_prediction(bins, tree):
    out = np.empty(len(bins))

    def descend(node, idx):
        if "feature" not in node:
            out[idx] = node["value"]
            return
        mask = bins[idx, node["feature"]] <= node["bin"]
        descend(node["left"], idx[mask])
        descend(node["right"], idx[~mask])

    descend(tree, np.arange(len(bins)))
    return out
