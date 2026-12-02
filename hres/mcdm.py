"""CRITIC weighting and TOPSIS ranking (plus WSM, VIKOR and entropy weights for cross-checks).

X is an (alternatives x criteria) matrix; benefit[j] is True when larger is better.
"""
import numpy as np
from scipy.stats import kendalltau


def minmax(X, benefit):
    """Scale every column to [0, 1], 1 = best. A constant column becomes 0 everywhere."""
    X = np.asarray(X, float)
    lo, hi = X.min(0), X.max(0)
    span = np.where(hi > lo, hi - lo, 1.0)
    Z = np.where(benefit, (X - lo) / span, (hi - X) / span)
    Z[:, hi == lo] = 0.0
    return Z


def critic(X, benefit):
    """CRITIC weights: C_j = sigma_j * sum_k (1 - r_jk) on min-max scaled data (Diakoulaki 1995)."""
    Z = minmax(X, benefit)
    sd = Z.std(0, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.corrcoef(Z.T)
    R = np.nan_to_num(R, nan=0.0)
    np.fill_diagonal(R, 1.0)
    C = sd * (1.0 - R).sum(1)
    return C / C.sum()


def entropy_weights(X, benefit):
    """Shannon-entropy weights on min-max scaled data (shifted by a small constant to avoid log 0)."""
    Z = minmax(X, benefit) + 1e-9
    P = Z / Z.sum(0)
    n = Z.shape[0]
    E = -(P * np.log(P)).sum(0) / np.log(n)
    d = 1.0 - E
    return d / d.sum()


def topsis(X, w, benefit, norm="vector"):
    """Closeness coefficient in [0, 1] (1 = closest to the ideal). norm = 'vector' or 'minmax'."""
    X = np.asarray(X, float)
    w = np.asarray(w, float)
    if norm == "vector":
        den = np.sqrt((X ** 2).sum(0))
        den = np.where(den > 0, den, 1.0)
        V = X / den * w
    else:
        V = minmax(X, benefit) * w
    ideal = np.where(benefit, V.max(0), V.min(0))
    anti = np.where(benefit, V.min(0), V.max(0))
    dp = np.sqrt(((V - ideal) ** 2).sum(1))
    dm = np.sqrt(((V - anti) ** 2).sum(1))
    den = dp + dm
    return np.where(den > 0, dm / np.where(den > 0, den, 1.0), 0.0)


def wsm(X, w, benefit):
    """Weighted sum of min-max scaled criteria (higher = better)."""
    return minmax(X, benefit) @ np.asarray(w, float)


def vikor(X, w, benefit, v=0.5):
    """VIKOR compromise index Q (LOWER = better); returned negated so higher = better, like the others."""
    X = np.asarray(X, float)
    lo, hi = X.min(0), X.max(0)
    span = np.where(hi > lo, hi - lo, 1.0)
    best = np.where(benefit, hi, lo)
    worst = np.where(benefit, lo, hi)
    D = np.abs(best - X) / np.abs(best - worst).clip(min=1e-12) * np.asarray(w, float)
    S = D.sum(1)
    Rr = D.max(1)
    sS = (S - S.min()) / max(S.max() - S.min(), 1e-12)
    sR = (Rr - Rr.min()) / max(Rr.max() - Rr.min(), 1e-12)
    return -(v * sS + (1 - v) * sR)


def ranks(score):
    """Rank 1 = highest score; ties get the average rank."""
    from scipy.stats import rankdata
    return rankdata(-np.asarray(score), method="average")


def tau(a, b):
    return float(kendalltau(a, b)[0])
