"""Prepare frozen aggregate tables; no fitting or P-value recalculation.
Derived from the frozen 2026-11-06 table assembly, with S7b added.
Standard-library only. Paths are relative to the supplied results root.
"""
from pathlib import Path
import csv, json, hashlib

def prepare(input_root):
    root = Path(input_root)
    harmonized = root / 'BH_harmonized_integration_20261105'
    sources = {}

    def read(p):
        p = Path(p)
        sources[str(p.relative_to(root))] = hashlib.sha256(p.read_bytes()).hexdigest()
        with p.open(encoding='utf-8-sig', newline='') as f:
            return list(csv.DictReader(f))
    ledger = read(harmonized / 'ALL_RESULTS_HARMONIZED.csv')
    registry = read(harmonized / 'FAMILY_REGISTRY.csv')
    spec = []

    def number(v):
        if v in ('', None, 'NA', 'NaN', 'nan'):
            return None
        try:
            return float(v)
        except (ValueError, TypeError):
            return v
    outcome_labels = {'total_fat': 'Total fat (%)', 'DXDTOPF': 'Total fat (%)', 'trunk_fat': 'Trunk fat (%)', 'DXDTRPF': 'Trunk fat (%)', 'fmi': 'FMI (kg/m²)', 'almi': 'ALMI (kg/m²)', 'logvat': 'log VAT', 'ag': 'Android/gynoid ratio', 'bmiz': 'BMI z-score', 'whtr': 'Waist/height ratio', 'obesity': 'Obesity'}
    term_labels = {'D': 'Daily', 'P': 'Peak-60', 'S': 'SHARE30', 'Dn': 'Daily normalized to 1440 min', 'daily_mims_z': 'Daily', 'peak60_mims_z': 'Peak-60', 'daily_std1440_z': 'Daily normalized to 1440 min'}

    def rowview(r):
        z = dict(r)
        if 'label' in r:
            z['label'] = {'daily_mims': 'Daily MIMS, daily sum', 'peak60_mims': 'Peak-60 MIMS, minute-level mean'}.get(r.get('variable', ''), r['label'])
        z['outcome'] = outcome_labels.get(r.get('outcome', ''), r.get('outcome', ''))
        z['term'] = term_labels.get(r.get('term', ''), r.get('term', ''))
        z['n'] = r.get('n', '') or r.get('n_model', '')
        z['scenario'] = r.get('scenario', '') or r.get('analysis', '')
        z['hypothesis'] = r.get('comparison', '') or r.get('test', '') or r.get('terms', '') or r.get('term', '') or r.get('label', '')
        z['source_ref'] = r['source'].replace('\\', '/') + '::' + str(r['source_row']) if r.get('source') else ''
        return z

    def add(name, rows, keys):
        if not rows:
            raise ValueError(f'Empty table: {name}')
        values = [[number(row.get(key, '')) for key in keys] for row in map(rowview, rows)]
        spec.append({'name': name, 'keys': keys, 'rows': values})

    def subset(branches):
        rows_to_prepare = [r for r in ledger if r['branch'] in branches]
        if set(branches) == {'bridge_conditional', 'bridge_MI_conditional'}:
            order = {'primary': 0, 'MI40': 1, 'all4_common': 2, 'opportunity': 3, 'wear_normalized': 4, 'flex_DP': 5}
            rows_to_prepare = sorted(rows_to_prepare, key=lambda r: order.get(r.get('scenario', ''), 9))
        return rows_to_prepare
    base = ['outcome', 'scenario', 'model', 'term', 'hypothesis', 'n', 'estimate', 'lower_95', 'upper_95', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref']
    t1 = read(root / 'IJBNPA_reconstruction_20261106/table1/table1_tidy.csv')
    for r in t1:
        r['label'] = {'daily_mims': 'Daily MIMS, daily sum', 'peak60_mims': 'Peak-60 MIMS, minute-level mean'}.get(r['variable'], r['label'])
    add('S1a_Characteristics', t1, ['domain', 'domain_n', 'label', 'level', 'statistic', 'n_available', 'n_level', 'estimate', 'se'])
    add('S1b_Denominators', read(root / 'IJBNPA_reconstruction_20261106/table1/TableS1_variable_denominators.csv'), ['domain', 'label', 'n_available', 'n_not_available', 'weighted_denominator'])
    add('S2_Model_trajectories', read(harmonized / 'tables/Model_trajectories_descriptive.csv'), ['outcome', 'scenario', 'model', 'term', 'n', 'estimate', 'se', 'lower_95', 'upper_95', 'p_raw'])
    add('S3_Bridge_models', subset(['bridge_conditional', 'bridge_MI_conditional']), base)
    add('S4_FMI_quantiles', [r for r in ledger if r['branch'].startswith('FMI_quantile')], ['scenario', 'term', 'tau', 'contrast', 'n', 'estimate', 'se', 'lower_95', 'upper_95', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref'])
    cv = []
    for r in read(root / 'daily_peak_share_bridge_20261104/results/cv/model_summary.csv'):
        for metric in ['RMSE', 'MAE', 'R2']:
            cv.append(dict(record_type='model', outcome=r['outcome'], model=r['model'], n=r['n'], complete_repeats=r['complete_repeats'], metric=metric, estimate=r['mean_' + metric], split_p025=r[metric + '_split_p025'], split_p975=r[metric + '_split_p975']))
    for r in read(root / 'daily_peak_share_bridge_20261104/results/cv/increment_summary.csv'):
        for metric in ['RMSE', 'MAE', 'R2']:
            cv.append(dict(record_type='paired increment', outcome=r['outcome'], reference=r['reference'], candidate=r['candidate'], term=r['added_term'], n=r['n'], complete_repeats=r['complete_repeats'], metric=metric, estimate=r['mean_delta_' + metric], split_p025=r['delta_' + metric + '_split_p025'], split_p975=r['delta_' + metric + '_split_p975'], reference_mean=r['mean_reference_' + metric], candidate_mean=r['mean_candidate_' + metric], rmse_improvement_fraction=r['rmse_improvement_fraction'] if metric == 'RMSE' else ''))
    add('S5_Cross_validation', cv, ['record_type', 'outcome', 'model', 'reference', 'candidate', 'term', 'n', 'complete_repeats', 'metric', 'estimate', 'split_p025', 'split_p975', 'reference_mean', 'candidate_mean', 'rmse_improvement_fraction'])
    rcsb = ['bridge_SHARE_RCS', 'Daily_Peak_RCS_cumulative12', 'Daily_Peak_RCS_overall4', 'Daily_Peak_RCS_sensitivity_nonlinear4', 'FMI_RCS_MI_single', 'FMI_shape_RCS_single', 'Lshape_joint_MI', 'Lshape_joint_primary', 'shape_sensitivity2']
    add('S6_Curvature_shape', subset(rcsb), ['branch', 'outcome', 'scenario', 'exposure', 'hypothesis', 'n', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref'])
    add('S7a_Cycle_interactions', subset(['bridge_SHARE_cycle']), base)
    cycles = read(root / 'daily_peak_share_bridge_20261104/results/share_cycle_slopes.csv')
    for i, r in enumerate(cycles, 1):
        r['source'] = 'daily_peak_share_bridge_20261104/results/share_cycle_slopes.csv'
        r['source_row'] = i
    add('S7b_Cycle_slopes', cycles, ['outcome', 'cycle', 'estimate', 'lower_95', 'upper_95', 'df', 'source_ref'])
    add('S8_fPC_benchmark', subset(['fPC_given_conventional', 'fPC_benchmark_exploratory', 'benchmark_exposure_all_models']), base)
    add('S9_Body_composition', subset(['bodycomp_unconditioned8', 'bodycomp_fPC_unconditioned4', 'regional_corrected_CC4', 'regional_corrected_MI4', 'regional_fPC_corrected_CC2', 'regional_fPC_corrected_MI2', 'regional_totalfat_form2']), base)
    add('S10_GMM', subset(['original_tableS_gmm_dxa_global_tests', 'GMM_pairwise_across_outcomes']), ['analysis', 'outcome', 'profile_a', 'profile_b', 'n', 'estimate', 'se', 'lower_95', 'upper_95', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref'])
    hist = [r for r in ledger if r['branch'].startswith('original_') and r['branch'] not in ('original_GMM_pairwise', 'original_tableS_gmm_dxa_global_tests', 'original_fPC_traditional_metrics')]
    add('S11a_Original_fPC', hist, ['branch', 'analysis', 'scenario', 'outcome', 'term', 'hypothesis', 'n', 'scale', 'estimate', 'lower_95', 'upper_95', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref'])
    add('S11b_Metric_correspondence', subset(['original_fPC_traditional_metrics']), ['metric', 'metric_type', 'component', 'n', 'estimate_metric_sd', 'se_metric_sd', 'lower_95', 'upper_95', 'estimate_original_units', 'metric_mean_model_scale', 'metric_sd_model_scale', 'p_raw', 'p_BH', 'p_holm', 'm', 'source_ref'])
    add('S12_Family_registry', registry, ['family', 'm', 'display_role', 'family_status', 'decision', 'BH_below_005', 'Holm_below_005'])
    add('S13a_Candidate_ledger', subset(['historical_candidate84']), ['family', 'candidate_id', 'outcome', 'p_raw', 'p_for_adjustment', 'p_BH', 'p_holm', 'm', 'multiplicity_status', 'fit_status', 'failure_stage', 'failure_message', 'source_ref'])
    add('S13b_P2_followup', subset(['P2_SHARE_original']), ['id', 'scenario', 'shape', 'outcome', 'model', 'terms', 'F', 'df_num', 'df_den', 'p_raw', 'p_BH', 'p_holm', 'm', 'family', 'source_ref'])
    assert len(spec) == 17
    return (spec, sources)
