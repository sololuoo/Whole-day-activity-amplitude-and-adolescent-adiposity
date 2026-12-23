"""Render Tables 1 and 2 from checked survey summaries and adjusted coefficients."""
import argparse
import csv
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
T1 = Path('IJBNPA_reconstruction_20261106/table1')
T2 = Path('BH_harmonized_integration_20261105/tables/Main_DPS12.csv')
OUTCOMES = {
    'total_fat': 'Total-body fat (%)',
    'trunk_fat': 'Trunk fat (%)',
    'fmi': 'FMI (kg/m²)',
    'almi': 'ALMI (kg/m²)',
}
ACTIVITY = {'D': 'Daily MIMS', 'P': 'Peak-60', 'S': 'SHARE30'}
EDUCATION = [
    'Less than 9th grade', '9th-11th grade', 'High school/GED',
    'Some college/AA', 'College graduate or above',
]


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def table_one(data, sizes):
    """Format survey summaries and compare each entry with the R table export."""
    columns = {'exposure_1810': 'Exposure domain', 'total_fat_CC': 'Total-body fat',
               'trunk_fat_CC': 'Trunk fat', 'fmi_CC': 'FMI', 'almi_CC': 'ALMI'}
    header = ['Characteristic'] + [f'{name} (n = {sizes[k]})' for k, name in columns.items()]
    cells = {}
    for r in read_rows(data / T1 / 'table1_tidy.csv'):
        domain = r['domain']
        if domain not in columns:
            continue
        if int(r['domain_n']) != sizes[domain]:
            raise ValueError(f'Inconsistent domain size for {domain}')
        label = {'daily_mims': 'Daily MIMS, daily sum',
                 'peak60_mims': 'Peak-60 MIMS, minute-level mean'}.get(r['variable'], r['label'])
        if r['statistic'] == 'weighted_mean':
            decimals = 4 if r['variable'] == 'share' else 2
            formatted = f"{float(r['estimate']):.{decimals}f} ({float(r['se']):.{decimals}f})"
        elif r['statistic'] == 'weighted_percent':
            label += ': ' + r['level']
            formatted = f"{int(r['n_level'])} ({float(r['estimate']):.1f})"
        else:
            raise ValueError(f"Unexpected statistic {r['statistic']}")
        if (label, domain) in cells:
            raise ValueError(f'Duplicate Table 1 entry for {label}, {domain}')
        cells[label, domain] = formatted

    source = read_rows(data / T1 / 'Table1_main.csv')
    reference = {r['row_label']: r for r in source}
    if len(source) != 28 or len(reference) != 28 or len(cells) != 28 * len(columns):
        raise ValueError('Table 1 must have 28 characteristics across five domains')
    education = [f'Household education: {level}' for level in EDUCATION]
    if {k for k in reference if k.startswith('Household education: ')} != set(education):
        raise ValueError('Unexpected household education categories')
    ordered = iter(education)
    rows = [header]
    for key in reference:
        label = next(ordered) if key in education else key
        vals = [cells[label, domain] for domain in columns]
        if vals != [reference[label][domain] for domain in columns]:
            raise ValueError(f'Table 1 differs from the survey export for {label}')
        rows.append([label.replace('kg/m2', 'kg/m²'), *vals])
    return rows


def table_two(data, sizes):
    """Use pointwise intervals and the adjusted P values for the family of 12."""
    records = read_rows(data / T2)
    lookup = {(r['outcome'], r['term']): r for r in records}
    if len(records) != 12 or set(lookup) != {(y, x) for y in OUTCOMES for x in ACTIVITY}:
        raise ValueError('Expected one primary estimate per outcome and activity measure')
    rows = [['Outcome', 'Activity measure', 'n', 'Estimate (95% CI)', 'BH-adjusted P']]
    for outcome, name in OUTCOMES.items():
        for term, activity in ACTIVITY.items():
            r = lookup[outcome, term]
            if (r['scenario'], r['model'], r['family'], int(r['m']), int(r['n'])) != (
                'primary', 'DPS', 'bridge_conditional :: primary', 12, sizes[outcome + '_CC']
            ):
                raise ValueError(f'Unexpected model, family or sample for {outcome}, {term}')
            estimate, lower, upper, bh = (float(r[k]) for k in ('estimate', 'lower_95', 'upper_95', 'p_BH'))
            if not lower <= estimate <= upper or not 0 <= bh <= 1:
                raise ValueError(f'Invalid interval or adjusted P value for {outcome}, {term}')
            ci = f'{estimate:.3f} ({lower:.3f}, {upper:.3f})'.replace('-', '−')
            rows.append([name, activity, r['n'], ci, f'{bh:.4f}'])
    return rows


def build(data, out):
    sizes = {r['domain']: int(r['n']) for r in read_rows(data / T1 / 'sample_domains.csv')}
    tables = [table_one(data, sizes), table_two(data, sizes)]
    notes = json.loads((HERE / 'main_table_content.json').read_text(encoding='utf-8'))
    sections = [
        '# Main tables and figures',
        '## Table 1. Characteristics of the common exposure and outcome-specific complete-case samples',
        notes['T1_NOTE'], notes['T1_TERMS'],
        '## Table 2. Mutually adjusted associations of activity measures with body composition',
        notes['T2_NOTE'],
    ]
    for i, (heading, legend) in enumerate(notes['LEGENDS'], 1):
        sections.extend([f'## Figure {i}. {heading}', legend])
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError(f'Select an empty output directory: {out}')
    for i, rows in enumerate(tables, 1):
        with (out / f'Table_{i}.csv').open('x', encoding='utf-8-sig', newline='') as stream:
            csv.writer(stream, lineterminator='\n').writerows(rows)
    with (out / 'Notes.md').open('x', encoding='utf-8', newline='\n') as stream:
        stream.write('\n\n'.join(sections) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=HERE.parent / 'aggregate')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    build(args.data_root, args.out)
