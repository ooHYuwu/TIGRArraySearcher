import numpy as np


def fit_model(x, y, weights, alpha):
    weights = weights / weights.sum()
    mean = weights @ x
    scale = np.sqrt(weights @ ((x - mean) ** 2))
    scale[scale < 1e-8] = 1
    z = np.column_stack((np.ones(len(x)), (x - mean) / scale))
    penalty = np.eye(z.shape[1]) * alpha
    penalty[0, 0] = 0
    coef = np.linalg.solve(z.T @ (weights[:, None] * z) + penalty, z.T @ (weights * y))
    return dict(mean=mean.tolist(), scale=scale.tolist(), coef=coef.tolist(), alpha=alpha)


def predict(x, model):
    result = model["coef"][0] + ((x - np.asarray(model["mean"])) / np.asarray(model["scale"])) @ np.asarray(model["coef"][1:])
    if model.get("trees"):
        bins = np.stack([np.searchsorted(c, x[:, j], side="right") for j, c in enumerate(model["cuts"])], axis=1)
        for tree in model["trees"]:
            result += model["learning_rate"] * tree_prediction(bins, tree)
    return result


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


def tree_fit(bins, residual, weights, idx, depth=3):
    w, y = weights[idx], residual[idx]
    total_w, total_y = w.sum(), w @ y
    value = float(total_y / total_w)
    if depth == 0 or len(idx) < 80:
        return dict(value=value)
    best = (-1.0, None, None)
    for j in range(bins.shape[1]):
        b = bins[idx, j]
        counts = np.cumsum(np.bincount(b, minlength=17))[:-1]
        wc = np.cumsum(np.bincount(b, weights=w, minlength=17))[:-1]
        yc = np.cumsum(np.bincount(b, weights=w*y, minlength=17))[:-1]
        gain = yc**2 / np.maximum(wc, 1e-12) + (total_y-yc)**2 / np.maximum(total_w-wc, 1e-12) - total_y**2/total_w
        gain[(counts < 40) | (len(idx)-counts < 40)] = -1
        k = int(np.argmax(gain))
        if gain[k] > best[0]:
            best = (float(gain[k]), j, k)
    gain, j, k = best
    if j is None or gain < 1e-9:
        return dict(value=value)
    mask = bins[idx, j] <= k
    return dict(feature=j, bin=k, value=value,
                left=tree_fit(bins, residual, weights, idx[mask], depth-1),
                right=tree_fit(bins, residual, weights, idx[~mask], depth-1))


def fit_ranker(x, y, weights, tree_count):
    model = fit_model(x, y, weights, 0.01)
    if not tree_count:
        return model
    cuts = [np.unique(np.quantile(x[:, j], np.linspace(0, 1, 17)[1:-1])) for j in range(x.shape[1])]
    bins = np.stack([np.searchsorted(c, x[:, j], side="right") for j, c in enumerate(cuts)], axis=1)
    predictions = predict(x, model)
    forest = []
    for _ in range(tree_count):
        tree = tree_fit(bins, y-predictions, weights, np.arange(len(y)))
        forest.append(tree)
        predictions += 0.2 * tree_prediction(bins, tree)
    model.update(cuts=[c.tolist() for c in cuts], trees=forest, learning_rate=0.2)
    return model
