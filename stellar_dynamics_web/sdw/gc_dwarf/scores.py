"""Peak-normalized MC expectations and inclusive interval fractions."""
import numpy as np


def valid_values(samples, positive=False):
    values = np.asarray(samples, dtype=float)
    return np.isfinite(values) & ((values > 0) if positive else True)


def gaussian_mc_compatibility(samples, mean, width, *, positive=False):
    values = np.asarray(samples, dtype=float)
    valid = valid_values(values, positive)
    n = int(valid.sum())
    if mean is None or not np.isfinite(mean):
        return dict(value=None, n_valid=n, status="structure_mean_missing"), None
    if width is None or not np.isfinite(width) or width <= 0:
        return dict(value=None, n_valid=n, status="reference_width_invalid"), None
    if not n:
        return dict(value=None, n_valid=0, status="target_dimension_missing_or_no_valid_samples"), None
    weights = np.full(values.shape, np.nan)
    with np.errstate(over="ignore", invalid="ignore"):
        weights[valid] = np.exp(-.5*((values[valid]-mean)/width)**2)
    return dict(value=float(weights[valid].mean()), n_valid=n, status="ok"), weights


def interval_mc_fraction(samples, lo, hi):
    values = np.asarray(samples, dtype=float)
    valid = valid_values(values)
    if not valid.any():
        return dict(value=None, n_valid=0, status="target_dimension_missing_or_no_valid_samples"), None
    weights = np.full(values.shape, np.nan)
    weights[valid] = ((values[valid] >= lo) & (values[valid] <= hi)).astype(float)
    return dict(value=float(weights[valid].mean()), n_valid=int(valid.sum()), status="ok"), weights


def joint_score(weights):
    """Mean of row-wise products on the intersection, never marginal products."""
    usable = {k:v for k,v in weights.items() if v is not None}
    if not usable:
        return dict(value=None, n_valid=0, dimensions=[])
    matrix = np.stack(list(usable.values()), axis=1)
    valid = np.isfinite(matrix).all(axis=1)
    return dict(value=float(np.prod(matrix[valid], axis=1).mean()) if valid.any() else None,
                n_valid=int(valid.sum()), dimensions=list(usable), method="mean_rowwise_product")
