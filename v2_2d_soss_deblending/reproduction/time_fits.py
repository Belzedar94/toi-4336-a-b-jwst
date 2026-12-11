"""Registered time-domain estimators and the v1 out-of-transit noise estimator."""

import itertools
import math
import statistics

import numpy as np

NBOOT = 65536


def trap(t, duration):
    return np.clip((duration / 2 - np.abs(t)) / (0.1 * duration), 0, 1)


def coverage(t, d):
    # Each timestamp contributes at most one nominal integration, even across a gap.
    dt = np.median(np.diff(t))
    return (
        float(np.sum(t < -d / 2) * dt),
        float(np.sum(t > d / 2) * dt),
        float(min(1.0, np.sum(abs(t) <= d / 2) * dt / d)),
    )


def block_scores(t, h, resid, minutes, off=0):
    ids = np.floor((t - t.min()) / minutes + off).astype(int)
    return np.bincount(ids, weights=h * resid)


def null_draws(scores):
    rng = np.random.default_rng(4711)
    out = np.empty(NBOOT)
    for i in range(0, NBOOT, 1024):
        signs = (
            rng.integers(0, 2, size=(min(1024, NBOOT - i), len(scores)), dtype=np.int8)
            * 2
            - 1
        )
        out[i : i + len(signs)] = signs @ scores
    return out


def regress(t, nuis, shape, y, controls=True):
    use = np.isfinite(y) & np.isfinite(nuis).all(axis=1) & np.isfinite(shape)
    t, nuis, shape, y = t[use], nuis[use], shape[use], y[use]
    X = np.column_stack([nuis, -shape])
    if len(y) <= len(X.T) + 3 or np.linalg.matrix_rank(X) < len(X.T):
        raise ValueError("Non-identifiable event")
    pinv = np.linalg.pinv(X)
    co = pinv @ y
    residual = y - X @ co
    h = pinv[-1]
    se_white = np.sqrt((h @ h) * (residual @ residual) / (len(y) - len(co)))
    se = se_white
    for length in (5, 10, 20):
        for off in (0, 0.5):
            sc = block_scores(t, h, residual, length, off)
            n = len(np.unique(np.floor((t - t.min()) / length + off)))
            if n > 1:
                se = max(
                    se,
                    np.linalg.norm(sc)
                    * np.sqrt(n / (n - 1) * (len(y) - 1) / (len(y) - len(co))),
                )
    if not np.isfinite(se) or se <= 0:
        raise ValueError("Invalid uncertainty")
    ans = {
        "ppm": float(co[-1]),
        "se_ppm": float(se),
        "se_white_ppm": float(se_white),
        "z_param": float(co[-1] / se),
        "n": len(y),
    }
    if not controls:
        return ans, None
    for length in (5, 10, 20):
        noise = null_draws(block_scores(t, h, residual, length))
        k = int(np.sum(abs(noise) >= abs(co[-1])))
        ans[f"p_block{length}"] = (k + 1) / (NBOOT + 1)
        if length == 10:
            noise10 = noise
            ans["exceedances10"] = k
    # Restricted-null sensitivity: keep the variability at the actual event in the null,
    # including components that could be astrophysical or systematic. HC2 corrects leverage.
    nb = np.linalg.pinv(nuis)
    under = y - nuis @ (nb @ y)
    lev = np.sum(nuis * nb.T, axis=1)
    null = null_draws(
        block_scores(t, h, under / np.sqrt(np.maximum(1.0 - lev, 0.01)), 10)
    )
    ans["p_null10"] = (1 + int(np.sum(abs(null) >= abs(co[-1])))) / (1 + NBOOT)
    return ans, noise10


def oot_control(t, nuis, event, d, y):
    values = []
    # Only use physically disjoint out-of-event stretches with adequate controls.
    for side in (-1, 1):
        ix = (side * t > d / 2) & np.isfinite(y)
        if sum(ix) < 12 or np.ptp(t[ix]) < d + 40:
            continue
        mid = (t[ix].max() + t[ix].min()) / 2
        q = t[ix] - mid
        if min(coverage(q, d)[:2]) < 20:
            continue
        # The small out-of-event segments may lack the other-event or ramp columns.
        n = nuis[ix]
        keep = [0]
        for k in range(1, n.shape[1]):
            if np.linalg.matrix_rank(n[:, keep + [k]]) > len(keep):
                keep.append(k)
        try:
            fit, _ = regress(q, n[:, keep], trap(q, d), y[ix], False)
            values.append(fit["z_param"])
        except ValueError:
            pass
    return values


def noise_curve(residual, times, mask):
    """Non-overlapping time averages and adjacent-block Allan variance within each OOT run."""
    cadence = statistics.median(b - a for a, b in itertools.pairwise(times))
    sigma = statistics.stdev(
        v for v, keep in zip(residual, mask) if keep and math.isfinite(v)
    )
    runs = []
    for i, (v, keep) in enumerate(zip(residual, mask)):
        if keep and math.isfinite(v):
            if (
                i == 0
                or not mask[i - 1]
                or not math.isfinite(residual[i - 1])
                or times[i] - times[i - 1] > 1.6 * cadence
            ):
                runs.append([])
            runs[-1].append(v)
    sizes = {1} | {
        max(2, round(m / (cadence * 1440))) for m in (1, 2, 4, 8, 12, 16, 24)
    }
    result = []
    for k in sorted(sizes):
        blocks = [
            [statistics.fmean(run[i : i + k]) for i in range(0, len(run) - k + 1, k)]
            for run in runs
        ]
        means = [v for seg in blocks for v in seg]
        if len(means) < 4:
            continue
        white = sigma / math.sqrt(k)
        rms = statistics.stdev(means)
        adjacent = [(b - a) ** 2 for seg in blocks for a, b in itertools.pairwise(seg)]
        allan = statistics.fmean(adjacent) / 2 if adjacent else None
        result.append(
            {
                "n": k,
                "minutes": k * cadence * 1440,
                "groups": len(means),
                "rms_ppm": rms,
                "white_ppm": white,
                "beta": rms / white,
                "allan_variance_ppm2": allan,
            }
        )
    return max([1.0] + [r["beta"] for r in result]), result
