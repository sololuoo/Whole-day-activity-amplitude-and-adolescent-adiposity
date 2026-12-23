#!/usr/bin/env python3
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def circular_interpolate(x):
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(x)
    if ok.all():
        return x
    idx = np.arange(x.size)
    obs = idx[ok]
    vals = x[ok]
    xp = np.r_[obs - x.size, obs, obs + x.size]
    fp = np.r_[vals, vals, vals]
    return np.interp(idx, xp, fp)


def iv_is(g, min_is_days=2):
    z = g[np.isfinite(g.mims_5min_mean)].copy()
    if z.empty:
        return pd.Series({'intradaily_variability': np.nan, 'interdaily_stability': np.nan,
                          'metric_valid_bins': 0, 'metric_valid_days': 0, 'iv_adjacent_pairs': 0})
    x = z.mims_5min_mean.to_numpy(float)
    var = np.mean((x - x.mean()) ** 2)
    diffs = []
    for _, d in z.sort_values(['day_calculated', 'bin5']).groupby('day_calculated', sort=False):
        b = d.bin5.to_numpy(int)
        y = d.mims_5min_mean.to_numpy(float)
        keep = np.diff(b) == 1
        if keep.any():
            diffs.extend(np.diff(y)[keep].tolist())
    iv = np.mean(np.square(diffs)) / var if var > 0 and diffs else np.nan
    nd = z.day_calculated.nunique()
    if var > 0 and nd >= min_is_days:
        grand = x.mean()
        by = z.groupby('bin5').mims_5min_mean.agg(['count', 'mean'])
        between = np.sum(by['count'].to_numpy() * (by['mean'].to_numpy() - grand) ** 2)
        total = np.sum((x - grand) ** 2)
        isv = min(1.0, max(0.0, between / total)) if total > 0 else np.nan
    else:
        isv = np.nan
    return pd.Series({'intradaily_variability': iv, 'interdaily_stability': isv,
                      'metric_valid_bins': len(z), 'metric_valid_days': nd,
                      'iv_adjacent_pairs': len(diffs)})


def main(root):
    root = Path(root)
    src = root / 'data_derived/curve_stage3/pax_5min_valid_days.parquet'
    out = root / 'data_derived/stage13_weekday_weekend_metrics'
    res = root / 'results/stage13_weekday_weekend_metrics'
    out.mkdir(parents=True, exist_ok=True)
    res.mkdir(parents=True, exist_ok=True)
    use = ['cycle', 'SEQN', 'day_calculated', 'weekday_calculated', 'bin5',
           'valid_minutes_in_bin', 'mims_5min_mean']
    d = pd.read_parquet(src, columns=use)
    d = d[(d.valid_minutes_in_bin >= 4) & np.isfinite(d.mims_5min_mean)].copy()
    d['period'] = np.where(d.weekday_calculated.isin([1, 7]), 'weekend', 'weekday')
    d_all = d.copy()
    daytab = d_all[['cycle','SEQN','day_calculated','period']].drop_duplicates()
    counts = daytab.pivot_table(index=['cycle','SEQN'], columns='period', values='day_calculated',
                                aggfunc='nunique', fill_value=0).reset_index()
    for c in ['weekday','weekend']:
        if c not in counts: counts[c] = 0
    counts = counts.rename(columns={'weekday':'n_weekdays','weekend':'n_weekend_days'})
    eligible = counts[(counts.n_weekdays >= 2) & (counts.n_weekend_days >= 1)][['cycle','SEQN']]
    d = d_all.merge(eligible, on=['cycle','SEQN'], how='inner', validate='many_to_one')

    matrices = []
    qc_parts = []
    metric_parts = []
    for period, min_days in [('overall', 2), ('weekday', 2), ('weekend', 1)]:
        z = d_all if period == 'overall' else d[d.period == period]
        agg = z.groupby(['cycle','SEQN','bin5']).mims_5min_mean.agg(['mean','count']).reset_index()
        agg.loc[agg['count'] < min_days, 'mean'] = np.nan
        wide = agg.pivot(index=['cycle','SEQN'], columns='bin5', values='mean').reindex(columns=range(288))
        nobs = wide.notna().sum(axis=1)
        keep = nobs >= 274
        wide = wide.loc[keep]
        arr = np.vstack([circular_interpolate(row) for row in wide.to_numpy()])
        cols = [f'{period}_bin_{j:03d}' for j in range(288)]
        m = pd.DataFrame(arr, index=wide.index, columns=cols).reset_index()
        matrices.append(m)
        q = pd.DataFrame({'cycle': wide.index.get_level_values(0), 'SEQN': wide.index.get_level_values(1),
                          'period': period, 'observed_bins': nobs.loc[keep].to_numpy(),
                          'interpolated_bins': (288 - nobs.loc[keep]).to_numpy()})
        qc_parts.append(q)
        met = z.groupby(['cycle','SEQN'], sort=False).apply(iv_is, include_groups=False).reset_index()
        met['period'] = period
        metric_parts.append(met)

    paired = matrices[0]
    for m in matrices[1:]:
        paired = paired.merge(m, on=['cycle','SEQN'], how='inner', validate='one_to_one')
    paired = paired.merge(counts, on=['cycle','SEQN'], how='left', validate='one_to_one')
    paired.to_parquet(out / 'paired_overall_weekday_weekend_curves.parquet', index=False)
    paired.to_csv(out / 'paired_overall_weekday_weekend_curves.csv.gz', index=False, compression='gzip')
    qc = pd.concat(qc_parts, ignore_index=True)
    qc.to_csv(res / 'curve_completeness_qc.csv', index=False)
    metrics = pd.concat(metric_parts, ignore_index=True)
    metrics.to_csv(out / 'daily_rhythm_metrics.csv', index=False)
    counts['eligible_2weekday_1weekend'] = (counts.n_weekdays >= 2) & (counts.n_weekend_days >= 1)
    counts.to_csv(res / 'weekday_weekend_day_counts.csv', index=False)
    report = {
        'daily_source_rows_after_bin_qc': int(len(d_all)),
        'eligible_before_curve_completeness': int(len(eligible)),
        'paired_complete_curves_before_frozen_join': int(len(paired)),
        'mean_weekdays_paired': float(paired.n_weekdays.mean()),
        'mean_weekend_days_paired': float(paired.n_weekend_days.mean()),
        'weekend_two_days_paired': int((paired.n_weekend_days >= 2).sum()),
        'criteria': {'weekday_days': 2, 'weekend_days': 1, 'observed_bins': 274,
                     'weekday_bin_days': 2, 'weekend_bin_days': 1}
    }
    (res / 'curve_build_report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('STAGE13_CURVE_BUILD_PASS', json.dumps(report, sort_keys=True))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '.')
