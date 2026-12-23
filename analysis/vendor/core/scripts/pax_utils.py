#!/usr/bin/env python3
"""Pure functions for NHANES 2011-2014 wrist-PAX time reconstruction."""

from __future__ import annotations
import re
import numpy as np


TIME_RE = re.compile(r"^(\d{1,2}):(\d{2}):(\d{2})$")


def hhmmss_to_seconds(value: str) -> int:
    match = TIME_RE.match(str(value).strip())
    if not match:
        raise ValueError(f"Invalid HH:MM:SS: {value!r}")
    hour, minute, second = map(int, match.groups())
    if hour > 23 or minute > 59 or second > 59:
        raise ValueError(f"Out-of-range HH:MM:SS: {value!r}")
    return hour * 3600 + minute * 60 + second


def reconstruct_clock(start_seconds: np.ndarray, sample_number: np.ndarray):
    """Return protocol day (1-based), second-of-day, minute and 5-min bin.

    PAXSSNMP is the starting 80-Hz sample number relative to PAXFTIME.
    The released values are expected to align to minute boundaries. Numerical
    tolerance is used only for floating-point representation, not imputation.
    """
    elapsed = np.asarray(sample_number, dtype=np.float64) / 80.0
    absolute = np.asarray(start_seconds, dtype=np.float64) + elapsed
    rounded = np.rint(absolute)
    if np.any(np.abs(absolute - rounded) > 1e-6):
        raise ValueError("PAX sample numbers do not reconstruct integer seconds")
    whole = rounded.astype(np.int64)
    protocol_day = whole // 86400 + 1
    second_of_day = whole % 86400
    minute_of_day = second_of_day // 60
    bin5 = minute_of_day // 5
    return protocol_day, second_of_day, minute_of_day, bin5


def expected_weekday(first_weekday: np.ndarray, protocol_day: np.ndarray) -> np.ndarray:
    first = np.asarray(first_weekday, dtype=np.int64)
    day = np.asarray(protocol_day, dtype=np.int64)
    return ((first - 1 + day - 1) % 7) + 1


def circular_interpolate(values: np.ndarray) -> np.ndarray:
    x = np.asarray(values, dtype=float)
    observed = np.isfinite(x)
    if observed.sum() < 2:
        raise ValueError("At least two observed bins are required")
    idx = np.arange(x.size)
    obs_idx = idx[observed]
    obs_val = x[observed]
    xp = np.concatenate([obs_idx - x.size, obs_idx, obs_idx + x.size])
    fp = np.concatenate([obs_val, obs_val, obs_val])
    result = x.copy()
    result[~observed] = np.interp(idx[~observed], xp, fp)
    return result
