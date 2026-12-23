"""Pure feature kernels for minute-level activity arrays."""

import numpy as np


def clean(values):
    """Return finite, non-negative values as a one-dimensional float array."""
    x = np.asarray(values, dtype=float).reshape(-1)
    return x[np.isfinite(x) & (x >= 0)]


def mx(values, minutes):
    """Return the lower boundary of the largest ``minutes`` observations."""
    x = clean(values)
    minutes = int(minutes)
    if minutes <= 0 or len(x) < minutes:
        return float("nan")
    return float(np.partition(x, len(x) - minutes)[len(x) - minutes])


def top_share(values, minutes):
    """Return the share contributed by the largest ``minutes`` observations."""
    x = clean(values)
    minutes = int(minutes)
    total = x.sum()
    if minutes <= 0 or len(x) < minutes or total <= 0:
        return float("nan")
    return float(np.partition(x, len(x) - minutes)[-minutes:].sum() / total)


def _adjacent_minutes(minute):
    """Identify contiguous minute pairs, including the circular midnight edge."""
    if len(minute) < 2:
        return np.zeros(0, dtype=bool)
    return (np.diff(minute) == 1) | ((minute[:-1] == 1439) & (minute[1:] == 0))


def fragmentation_metrics(values, minute_index, threshold):
    """Summarize threshold bouts, closing a run at every non-adjacent minute."""
    x = np.asarray(values, dtype=float).reshape(-1)
    minute = np.asarray(minute_index, dtype=int).reshape(-1)
    if len(x) != len(minute):
        raise ValueError("values and minute_index must have the same length")
    valid = np.isfinite(x) & (x >= 0)
    state = valid & (x >= float(threshold))
    adjacent = _adjacent_minutes(minute)
    lengths = []
    run = 0
    for i, on in enumerate(state):
        if on and run and i > 0 and not adjacent[i - 1]:
            lengths.append(run)
            run = 0
        if on:
            run += 1
        elif run:
            lengths.append(run)
            run = 0
    if run:
        lengths.append(run)
    eligible = adjacent & valid[:-1] & valid[1:]
    eligible_pairs = int(eligible.sum())
    transitions = int(((state[1:] != state[:-1]) & eligible).sum())
    return {
        "minutes": int(state.sum()),
        "bout_count": len(lengths),
        "mean_bout": float(np.mean(lengths)) if lengths else 0.0,
        "max_bout": max(lengths, default=0),
        "transition_rate": float(transitions / eligible_pairs)
        if eligible_pairs
        else float("nan"),
    }


def gini(values):
    """Return the Gini coefficient of finite, non-negative observations."""
    x = np.sort(clean(values))
    n = len(x)
    total = x.sum()
    if n == 0 or total <= 0:
        return float("nan")
    i = np.arange(1, n + 1)
    return float(np.sum((2 * i - n - 1) * x) / (n * total))


def contribution_entropy(values):
    """Return normalized Shannon entropy of positive contributions."""
    positive = clean(values)
    positive = positive[positive > 0]
    n = len(positive)
    if n < 2 or positive.sum() <= 0:
        return float("nan")
    p = positive / positive.sum()
    return float(-(p * np.log(p)).sum() / np.log(n))


def contribution_hhi(values):
    """Return the Herfindahl-Hirschman concentration of positive contributions."""
    positive = clean(values)
    positive = positive[positive > 0]
    if len(positive) == 0 or positive.sum() <= 0:
        return float("nan")
    p = positive / positive.sum()
    return float((p * p).sum())


def distribution_metrics(values):
    """Return inequality, concentration, zero-share, and log-moment metrics."""
    x = clean(values)
    positive = x[x > 0]
    keys = (
        "gini_all",
        "gini_pos",
        "entropy",
        "hhi",
        "zero_share",
        "cv_pos",
        "log_skew",
        "log_kurt",
    )
    if len(x) == 0 or positive.sum() <= 0:
        return {key: float("nan") for key in keys}

    p = positive / positive.sum()
    z = np.log1p(positive)
    n = len(z)
    m2 = np.mean((z - z.mean()) ** 2) if n else np.nan
    if n >= 20 and m2 > 0:
        skew = np.sqrt(n * (n - 1)) / (n - 2) * np.mean((z - z.mean()) ** 3) / m2**1.5
        g2 = np.mean((z - z.mean()) ** 4) / m2**2 - 3
    else:
        skew = np.nan
        g2 = np.nan
    kurt = (
        (n - 1) / ((n - 2) * (n - 3)) * ((n + 1) * g2 + 6)
        if n >= 20 and np.isfinite(g2)
        else np.nan
    )
    return {
        "gini_all": gini(x),
        "gini_pos": gini(positive),
        "entropy": float(-(p * np.log(p)).sum() / np.log(n)) if n >= 4 else np.nan,
        "hhi": float((p * p).sum()),
        "zero_share": float(np.mean(x == 0)),
        "cv_pos": float(positive.std(ddof=1) / positive.mean()) if n >= 2 else np.nan,
        "log_skew": float(skew),
        "log_kurt": float(kurt),
    }


def _nan_timing():
    return {
        "shares": np.full(4, np.nan),
        "concentration": np.nan,
        "sin": np.nan,
        "cos": np.nan,
        "peak_sin": np.nan,
        "peak_cos": np.nan,
        "entropy": np.nan,
    }


def timing_metrics(values, clock_minute, valid):
    """Return four-window shares and circular timing summaries."""
    x = np.asarray(values, dtype=float).reshape(-1)
    clock = np.asarray(clock_minute, dtype=int).reshape(-1)
    valid = np.asarray(valid, dtype=bool).reshape(-1)
    if not (len(x) == len(clock) == len(valid)):
        raise ValueError("values, clock_minute, and valid must have the same length")
    keep = valid & np.isfinite(x) & (x >= 0) & (clock >= 0) & (clock < 1440)
    window = clock // 360
    counts = np.bincount(window[keep], minlength=4)[:4]
    sums = np.bincount(window[keep], weights=x[keep], minlength=4)[:4]
    if (counts < 180).any() or sums.sum() <= 0:
        return _nan_timing()
    shares = sums / sums.sum()
    angle = 2 * np.pi * clock[keep] / 1440
    sx = np.sum(x[keep] * np.sin(angle))
    cx = np.sum(x[keep] * np.cos(angle))
    concentration = np.hypot(sx, cx) / x[keep].sum()
    phase = np.arctan2(sx, cx)
    scores = []
    kept_clock = clock[keep]
    kept_values = x[keep]
    for start in range(1440):
        inside = ((kept_clock - start) % 1440) < 180
        scores.append(kept_values[inside].mean() if inside.sum() >= 144 else -np.inf)
    entropy = -(shares[shares > 0] * np.log(shares[shares > 0])).sum() / np.log(4)
    if not np.isfinite(scores).any():
        return {
            "shares": shares,
            "concentration": float(concentration),
            "sin": float(np.sin(phase)),
            "cos": float(np.cos(phase)),
            "peak_sin": np.nan,
            "peak_cos": np.nan,
            "entropy": float(entropy),
        }
    midpoint = (int(np.argmax(scores)) + 90) % 1440
    peak = 2 * np.pi * midpoint / 1440
    return {
        "shares": shares,
        "concentration": float(concentration),
        "sin": float(np.sin(phase)),
        "cos": float(np.cos(phase)),
        "peak_sin": float(np.sin(peak)),
        "peak_cos": float(np.cos(peak)),
        "entropy": float(entropy),
    }


def multiscale_metrics(values, clock_minute, valid, scale):
    """Return variability and top-block share after an 80% validity filter."""
    x = np.asarray(values, dtype=float).reshape(-1)
    clock = np.asarray(clock_minute, dtype=int).reshape(-1)
    valid = np.asarray(valid, dtype=bool).reshape(-1)
    scale = int(scale)
    if not (len(x) == len(clock) == len(valid)):
        raise ValueError("values, clock_minute, and valid must have the same length")
    if scale <= 0:
        return {"cv": np.nan, "top10_share": np.nan}
    keep = valid & np.isfinite(x) & (x >= 0) & (clock >= 0) & (clock < 1440)
    block = clock // scale
    means = []
    required = int(np.ceil(0.8 * scale))
    for block_id in np.unique(block[keep]):
        take = keep & (block == block_id)
        if take.sum() >= required:
            means.append(x[take].mean())
    means = np.asarray(means, dtype=float)
    if len(means) < 20 or means.sum() <= 0:
        return {"cv": np.nan, "top10_share": np.nan}
    top_n = max(1, int(np.ceil(0.1 * len(means))))
    return {
        "cv": float(means.std(ddof=1) / means.mean()),
        "top10_share": float(
            np.partition(means, len(means) - top_n)[-top_n:].sum() / means.sum()
        ),
    }
