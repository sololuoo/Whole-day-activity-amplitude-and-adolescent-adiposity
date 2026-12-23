"""Rebuild multiplicity results and vector plots in an isolated aggregate-data tree."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent
BH='BH_harmonized_integration_20261105'
MULT='multiplicity_review_20261104'
PAPER='IJBNPA_reconstruction_20261106'

def rebuild_sample_domains(out):
    """Derive the 13 sample sizes from the branch that defines each domain."""
    def read(path):
        with (out/path).open(encoding='utf-8-sig',newline='') as stream:
            return list(csv.DictReader(stream))
    def common(rows, field):
        values={int(r[field]) for r in rows}
        if len(values)!=1:raise ValueError(f'Domain is ambiguous for {field}: {values}')
        return values.pop()
    flow=read('daily_peak_share_bridge_20261104/results/sample_flow.csv')
    counts={
        ('original_fPC','exposure_eligible'):common(flow,'exposure_original'),
        ('bridge','three_summary_exposure_reference'):common(flow,'three_metric_n'),
        ('bridge','four_outcome_common_complete_case'):common(flow,'all4_common_n'),
    }
    for r in flow:
        counts['bridge',r['outcome']+'_complete_case']=int(r['cc_n'])
        counts['bridge',r['outcome']+'_MI40']=int(r['outcome_valid'])
    for name,path,scenario in [('complete_case','quantile_coefficients.csv','primary'),('MI40','MI_scale_corrected/MI_quantile_coefficients.csv','MI40')]:
        rows=read('mims_fmi_quantile_20261007/results/'+path)
        counts['FMI_quantile',name]=common([r for r in rows if r['scenario']==scenario],'n')
    rel=BH+'/tables/Sample_domains.csv'
    rows=read(rel)
    if set(counts)!={(r['branch'],r['domain']) for r in rows} or len(rows)!=len(counts):
        raise ValueError('Unexpected sample-domain labels')
    for r in rows:r['n']=counts[r['branch'],r['domain']]
    with (out/rel).open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)

def replay(data, out, plots=True):
    if out.exists() and any(out.iterdir()):
        raise ValueError(f'Choose an empty output directory: {out}')
    shutil.copytree(data,out,dirs_exist_ok=True)
    # Frozen bytes remain the comparison standard. A newly fitted run can change
    # CSV serialization (or values); keep both digests and compare numerical results below.
    audit_path=out/MULT/'COMPUTATION_AUDIT.json'
    audit=json.loads(audit_path.read_text(encoding='utf-8'))
    actual={p:hashlib.sha256((out/p).read_bytes()).hexdigest() for p in audit['source_sha256']}
    if actual!=audit['source_sha256']:
        changes={p:{'frozen':h,'current':actual[p]} for p,h in audit['source_sha256'].items() if h!=actual[p]}
        (out/'regenerated_input_hash_changes.json').write_text(json.dumps(changes,indent=2),encoding='utf-8')
        audit['published_source_sha256']=audit['source_sha256'];audit['source_sha256']=actual
        audit['purpose']='Current run input inventory; comparisons with the frozen publication are reported separately.'
        audit_path.write_text(json.dumps(audit,indent=2),encoding='utf-8')
    r=shutil.which('Rscript')
    if not r: raise RuntimeError('Install R and make Rscript available on PATH.')
    run_env=os.environ.copy()
    run_env['FIGURE_QA_PYTHON']=sys.executable
    def run(*args):
        subprocess.run(list(map(str,args)),cwd=out,check=True,env=run_env)
    run(r,'--vanilla',f'{MULT}/recalculate.R')
    run(sys.executable,f'{BH}/harmonize.py')
    rebuild_sample_domains(out)
    run(r,'--vanilla',f'{BH}/independent_validate_adjustments.R')
    run(sys.executable,f'{BH}/independent_validate_sources.py')
    compare_published(out)
    if plots:
        for d in ('figures','figure_qa','figure_source'):
            (out/PAPER/d).mkdir(exist_ok=True,parents=True)
        run(r,'--vanilla',f'{PAPER}/figure_source/render_figures.R')
        for n in ['1','2','3',*['S'+str(k) for k in range(1,10)]]:
            assert (out/PAPER/f'figures/Figure_{n}.pdf').is_file()
    return out

def compare_published(out):
    import csv, math
    def load(path):
        with path.open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
        result={(r['family'],r['source'],r['source_row']):r for r in rows}
        if len(result)!=len(rows): raise ValueError('Duplicate source reference in a family')
        return result
    rel=Path(BH)/'ALL_RESULTS_HARMONIZED.csv'
    expected=load(HERE/'aggregate'/rel);actual=load(out/rel)
    if expected.keys()!=actual.keys(): raise ValueError('Published and regenerated test identity differs')
    inspected=0; issues=[]; maximum=0.0
    for key,r in expected.items():
        for field in ('outcome','term','test','comparison','model','scenario','n','estimate','se','lower_95','upper_95','p_for_adjustment','p_BH','p_holm'):
            a=r.get(field,'');b=actual[key].get(field,'');inspected+=1
            if a==b: continue
            try:
                x,y=float(a),float(b);maximum=max(maximum,abs(x-y))
                if math.isclose(x,y,abs_tol=1e-8,rel_tol=1e-8): continue
            except ValueError: pass
            issues.append({'row':key,'field':field,'published':a,'current':b})
    report={'matched':not issues,'tests':len(expected),'fields_compared':inspected,'max_abs_numeric_difference':maximum,'differences':issues}
    (out/'published_comparison.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    if issues: raise ValueError('Differences from the published results: see published_comparison.json')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root',type=Path,default=HERE/'aggregate')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--skip-plots',action='store_true')
    args=parser.parse_args()
    replay(args.data_root.resolve(),args.out.resolve(),not args.skip_plots)
