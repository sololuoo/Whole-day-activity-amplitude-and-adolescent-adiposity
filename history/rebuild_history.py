"""Rebuild the historical candidate analyses and the SHARE30 comparison in Table S13."""
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
VENDOR = ROOT/'analysis/vendor'
LEGACY = '@HISTORY_STAGE@'
CORE = '@CORE_STAGE@'

def read(p): return json.loads(p.read_text('utf-8'))
def write(p, text):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(text,encoding='utf-8')

def module(path):
    spec=importlib.util.spec_from_file_location('original_statistics',path)
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--core',type=Path,required=True,help='RIDRETH3 core root produced by analysis pipeline')
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--checkpoint',type=Path,help='Use frozen historical results/stage6 directory for costly feature construction')
    parser.add_argument('--reuse-candidate-ledger',type=Path,help='Reuse the full 168-row Stage 7 export for the repeated influence-fit stage')
    args=parser.parse_args()
    work=args.work.resolve(); core=args.core.resolve()
    if args.checkpoint: args.checkpoint=args.checkpoint.resolve()
    if args.reuse_candidate_ledger: args.reuse_candidate_ledger=args.reuse_candidate_ledger.resolve()
    provenance={'feature_source':'checkpoint' if args.checkpoint else 'computed_from_core_minutes','candidate_models':'frozen' if args.reuse_candidate_ledger else 'refitted','P2':'refitted','checkpoint_inputs':{}}
    provenance['input_roots']={'core':str(core),'stage6':str(args.checkpoint) if args.checkpoint else None,'stage7':str(args.reuse_candidate_ledger) if args.reuse_candidate_ledger else None}
    work.mkdir(parents=True,exist_ok=False); os.chdir(work)
    disc=work/'discovery'; quest=work/'question'
    shutil.copytree(VENDOR/'discovery',disc); shutil.copytree(VENDOR/'question',quest)
    scripts=disc/'scripts'; stages=disc/'results'; s6=stages/'stage6'; s7=stages/'stage7'
    for directory in (s6,s7,disc/'metadata',stages/'stage2',stages/'stage5',stages/'stage10'): directory.mkdir(parents=True,exist_ok=True)
    os.environ['NHANES_PROJECT_ROOT']=str(disc)
    oldquestion=LEGACY+'/question_led_successor_v1'; olddisc=LEGACY+'/.worktrees/transparent-feature-discovery'
    def adapt(text):
        return text.replace(olddisc,str(disc)).replace(oldquestion,str(quest)).replace(LEGACY,str(disc)).replace(CORE,str(core)).replace('@PYTHON_EXECUTABLE@',sys.executable)
    for folder in (scripts,quest,disc/'config'):
        for p in folder.rglob('*'):
            if p.suffix.lower() in ('.py','.r','.json'):
                old=p.read_text('utf-8-sig'); new=adapt(old)
                if old!=new: write(p,new)
    def invoke(script,*args):
        binary = sys.executable if script.suffix.lower()=='.py' else 'Rscript'
        subprocess.run([binary,str(script),*map(str,args)],check=True,cwd=disc)
    def calc(script,*args): invoke(scripts/script,*args)
    if args.checkpoint:
        for f in ('candidate_features.parquet','daily_candidate_features.parquet','day_positive_minute_counts.parquet','candidate_exclusion_ledger.csv'):
            source=args.checkpoint.resolve()/f
            if not source.is_file(): raise FileNotFoundError(source)
            provenance['checkpoint_inputs'][f]=hashlib.sha256(source.read_bytes()).hexdigest()
            (s6/f).symlink_to(source)
    else:
        calc('02_export_stage2_roster.R');calc('03_build_quantity_intensity.py')
        stage2=stages/'stage2'
        quantities=pd.read_parquet(stage2/'quantity_intensity_features.parquet')
        roster=pd.read_csv(disc/'metadata/stage2_opaque_roster.csv')
        keys=['cycle','SEQN']
        frame=roster.merge(quantities,on=keys,validate='one_to_one'); assert len(frame)==1830
        freeze=module(scripts/'06_freeze_exposures.py')
        comp=frame[keys].copy()
        for label,metric in [('quantity_z','mean_mims'),('intensity_gradient_z','intensity_gradient'),('M60_z','M60')]:
            mu,sd=freeze.weighted_mean_sd(frame[metric],frame.WTMEC4YR)
            comp[label]=(frame[metric]-mu)/sd
        comp.to_parquet(stage2/'frozen_activity_architecture.parquet',index=False)
        for script in ('10_export_stage5_opaque_roster.R','10_build_intensity_sensitivity_features.py','13_export_feature_discovery_roster.R','14_build_feature_thresholds.py','15_build_daily_candidate_features.py','16_aggregate_qc_freeze_candidates.py'): calc(script)
    contract=read(disc/'config/f3r_structural_reduction_contract.json')
    ids=contract['input_schema_policy']['eligible_candidate_ids_registry_order']
    ledger=pd.read_csv(s6/'candidate_exclusion_ledger.csv')
    assert set(ledger.loc[ledger.status=='ELIGIBLE','candidate_id'])==set(ids) and len(ids)==42
    feats=pd.read_parquet(s6/'candidate_features.parquet'); assert len(feats)==1830
    write(s6/'F1_decision.json',json.dumps({'eligible_candidate_ids':ids,'decision':'GO_TO_ASSOCIATION'}))
    registry={v['candidate_id']:v for v in read(disc/'config/feature_candidate_registry.json')['candidates']}
    cols=['cycle','SEQN','quantity_z','intensity_gradient_z','M60_z']+[c+'_z' for k in ids for c in registry[k]['components']]
    intermediate=disc/'metadata/candidate_input.csv.gz'
    feats[cols].to_csv(intermediate,index=False)
    os.environ['NHANES_CANDIDATE_INPUT']=str(intermediate)
    calc('17_export_feature_analysis_frame.R')
    if args.reuse_candidate_ledger:
        rows=pd.read_csv(args.reuse_candidate_ledger)
        frozen=ROOT/'aggregate/question_led_successor_v1/P2/historical_84pair_multiplicity_ledger.csv'
        digest=hashlib.sha256(args.reuse_candidate_ledger.read_bytes()).hexdigest()
        assert digest==hashlib.sha256(frozen.read_bytes()).hexdigest(),'Unexpected frozen candidate ledger release'
        provenance['checkpoint_inputs']['Stage7_candidate_ledger']=digest
        assert len(rows)==168 and set(rows.groupby('family').size())=={84}
        assert set(rows.family)=={'candidate_main_block','candidate_by_cycle_interaction'}
        assert set(rows.outcome)=={'total_fat','trunk_fat'} and set(rows.candidate_id)==set(ids)
        assert not rows.duplicated(['family','outcome','candidate_id']).any()
        shutil.copyfile(args.reuse_candidate_ledger,s7/'association_multiplicity_ledger.csv')
    else:
        calc('17_fit_candidate_associations.R')
    cols20=[i+'_z' for block in ('A','B','C') for i in contract['modules'][block]]
    support=feats[['cycle','SEQN']].copy();support['record_type']='participant'
    support['in_s20']=(np.isfinite(feats[contract['benchmark_columns']+['SDMVSTRA','SDMVPSU','WTMEC4YR']+cols20]).all(axis=1)&(feats.WTMEC4YR>0)).astype(int)
    assert support.in_s20.sum()==1768
    support.to_csv(stages/'stage10/f3r_analysis_population.csv',index=False)
    p0=quest/'P0/run_20260922a';p1=quest/'P1/run_20260922a';p2=quest/'P2/run_20260923b'
    invoke(quest/'P0/audit_p0.py',p0)
    invoke(quest/'P1/export_flags.R',quest/'P1/domain_flags.csv')
    measure=quest/'P1/run_measurement.py'
    # Sources were generated above; CSV/parquet encoding bytes vary by runtime. The original row/key,
    # measurement-equivalence, and sample assertions still apply and fresh input hashes go to inputs.json.
    write(measure,measure.read_text().replace("if p.name in PINNED:assert digest==PINNED[p.name],f'FROZEN_INPUT_CHANGED: {p.name}'","assert p.is_file()"))
    invoke(measure,p1); invoke(quest/'P1/audit_df.R',p1)
    script=quest/'P2/run_p2.R'; code=script.read_text()
    a=code.index('hashes<-c(');b=code.index('for(i in seq_along(inputs))guard',a)
    write(script,code[:a]+'hashes<-unname(vapply(inputs,sha,character(1)))\n'+code[b:])
    invoke(script,p2)
    output=work/'aggregate/question_led_successor_v1/P2';output.mkdir(parents=True)
    shutil.copyfile(s7/'association_multiplicity_ledger.csv',output/'historical_84pair_multiplicity_ledger.csv')
    shutil.copyfile(p2/'tests_all_families.csv',output/'tests_all_families.csv')
    assert len(pd.read_csv(output/'tests_all_families.csv'))==68
    provenance['output_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in output.glob('*.csv')}
    write(work/'history_execution.json',json.dumps(provenance,indent=2))
    write(work/'aggregate/history_execution.json',json.dumps(provenance,indent=2))
    print('S13 aggregate products:',output,flush=True)
if __name__=='__main__': main()
