"""P0 metadata/exposure audit. No adiposity values, no outcome fitting, no LODO."""
import hashlib,json,pathlib,sys
import numpy as np
import pandas as pd

R=pathlib.Path('@HISTORY_STAGE@/.worktrees/transparent-feature-discovery')
U=pathlib.Path('@CORE_STAGE@')
OUT=pathlib.Path(sys.argv[1]).resolve()
assert OUT.is_relative_to(pathlib.Path('@HISTORY_STAGE@/question_led_successor_v1'))
OUT.mkdir(parents=True,exist_ok=False)
inputs=[]
def read(p,cols):
    p=pathlib.Path(p)
    assert not {'DXDTOPF','DXDTRPF'}.intersection(cols)
    inputs.append({'path':str(p),'columns':cols,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
    return pd.read_parquet(p,columns=cols) if p.suffix=='.parquet' else pd.read_csv(p,usecols=cols)

key=['cycle','SEQN']
cov=['SDMVSTRA','SDMVPSU','WTMEC4YR','age_years_exam','RIAGENDR','RIDRETH3','INDFMPIR','RIDEXMON']
exp=['quantity_z','intensity_gradient_z','M60_z','TAIL_SHARE30_raw','DAY_SD_M60_raw']
c=read(R/'results/stage6/candidate_features.parquet',key+cov+exp)
assert not c.duplicated(key).any()
d=read(R/'results/stage6/day_positive_minute_counts.parquet',key+['day_calculated'])
assert not d.duplicated(key+['day_calculated']).any()
q=read(U/'data_derived/pax_stage2/pax_day_qc.csv',key+['protocol_day','valid_minutes','valid_wake_minutes','valid_sleep_minutes','valid_day_primary'])
assert not q.duplicated(key+['protocol_day']).any()
q=q.rename(columns={'protocol_day':'day_calculated'})
d=d.merge(q,on=key+['day_calculated'],validate='one_to_one',how='left',indicator=True)
assert d['_merge'].eq('both').all()
assert (d.valid_minutes>=1200).all()
assert (d.valid_minutes==d.valid_wake_minutes+d.valid_sleep_minutes).all()
meta=d.groupby(key).agg(valid_days=('day_calculated','size'),mean_wake=('valid_wake_minutes','mean'),min_wake=('valid_wake_minutes','min')).reset_index()
c=c.merge(meta,on=key,how='left',validate='one_to_one')
s=read(R/'results/stage10/f3r_analysis_population.csv',['record_type','cycle','SEQN','in_s20'])
s=s.loc[(s.record_type=='participant') & (s.in_s20==1),key]
assert not s.duplicated(key).any()
c=c.merge(s.assign(in_s20=True),on=key,how='left',validate='one_to_one')
c['in_s20']=c.in_s20.fillna(False).astype(bool)
domains=['domain_total_fat_complete_case','domain_trunk_fat_complete_case']
m=read(R/'results/stage7/candidate_analysis_frame.csv.gz',key+cov+domains)
assert not m.duplicated(key).any() and len(m)==19151
c=c.merge(m[key+domains],on=key,how='left',validate='one_to_one')
for col in domains:
    assert c[col].notna().all()
    c[col]=c[col].astype(str).str.upper().isin(['TRUE','1'])
f=np.isfinite(c[exp].to_numpy(float)).all(axis=1)
cc=f & np.isfinite(c[cov+['valid_days','mean_wake']].to_numpy(float)).all(axis=1)
rows=[]
for label,mask in [('roster',np.ones(len(c),bool)),('baseline_finite',np.isfinite(c[exp[:3]]).all(axis=1)),('both_candidates_finite',np.isfinite(c[exp[3:]]).all(axis=1)),('all_five_finite',f),('covariate_complete',cc),('s20',c.in_s20),('new_vs_s20_added',f&~c.in_s20),('total_domain',cc&c[domains[0]]),('trunk_domain',cc&c[domains[1]])]:
    for cycle in ['pooled','G','H']:
        z=c.loc[mask & (True if cycle=='pooled' else c.cycle.eq(cycle))]
        rows.append({'sample':label,'cycle':cycle,'n':len(z),'weight_sum':z.WTMEC4YR.sum(),'psu_n':len(z[['cycle','SDMVSTRA','SDMVPSU']].drop_duplicates()),'strata_n':len(z[['cycle','SDMVSTRA']].drop_duplicates())})
pd.DataFrame(rows).to_csv(OUT/'sample_ledger.csv',index=False)
summary={'no_outcome_values_materialized':True,'no_outcome_models':True,'n_day_rows':len(d),'all_days_valid_minutes_ge1200':True,'days_wake_ge1200':int((d.valid_wake_minutes>=1200).sum()),'wake_minute_quantiles':d.valid_wake_minutes.quantile([0,.25,.5,.75,1]).to_dict(),'valid_days_counts':c.valid_days.value_counts().sort_index().to_dict(),'share_range':[float(c.TAIL_SHARE30_raw.min()),float(c.TAIL_SHARE30_raw.max())],'sd_field_semantics':'DAY_SD_M60_raw is log1p(sample SD), not physical raw SD','domain_flag_limitation':'historical complete-case flags may require extra covariates; audited separately'}
(OUT/'audit_summary.json').write_text(json.dumps(summary,indent=2))
(OUT/'input_manifest.json').write_text(json.dumps(inputs,indent=2))
# Server-only minimal frame. No outcome columns; IDs stay on server.
full=m[key+cov].merge(c[key+exp+['valid_days','mean_wake']+domains],on=key,how='left',validate='one_to_one')
for col in domains:
    full[col]=full[col].fillna(False).astype(int)
full.to_csv(OUT/'server_only_design_frame.csv',index=False)
print(json.dumps({'status':'P0_METADATA_COMPLETE','n':len(c),'output':str(OUT)}))
