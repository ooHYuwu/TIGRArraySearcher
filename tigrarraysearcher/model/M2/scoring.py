"""Evaluate the frozen Dual histogram-tree ranker without training inputs."""

from tigrarraysearcher.model.trees import histogram_bins, tree_prediction as tree_predict

from .features import predict


def infer(x, model):
    bins = histogram_bins(x, model["cuts"])
    pred = predict(x, model["baseline"])
    for tree in model["trees"]:
        pred += model["learning_rate"] * tree_predict(bins, tree)
    return pred
