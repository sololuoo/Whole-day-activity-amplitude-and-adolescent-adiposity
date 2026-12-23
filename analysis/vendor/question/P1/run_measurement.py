"""Frozen P1 execution: fixed two measurements; no outcome values or fits."""
import hashlib,json,pathlib,sys,time
import numpy as np
import pandas as pd
from measurement_core import features,delete_days,summary,gate,change_quantiles

R=pathlib.Path('@HISTORY_STAGE@/.worktrees/transparent-feature-discovery')
BASE=pathlib.Path('@HISTORY_STAGE@/question_led_successor_v1')
OUT=pathlib.Path(sys.argv[1]).resolve();assert OUT.is_relative_to(BASE/'P1')
OUT.mkdir(exist_ok=False)
t0=time.monotonic();manifest=[]
PINNED={
 'server_only_design_frame.csv':'ccc84b4d573c840f34b2b473a99dad38c1fe17ec5af24660132910541285c7de',
 'daily_candidate_features.parquet':'65c554ad34cc923322c15dcfb4f0409473e8742675e6c94f3e99d3468d6a8de6',
 'day_positive_minute_counts.parquet':'1c977dc5ad0587ef50f8f5822e38c1f709bef23b0c308446d822600c9c5eca7c',
}
def read(p,columns=None):
    assert columns is not None and not {'DXDTOPF','DXDTRPF'}.intersection(columns)
    p=pathlib.Path(p);digest=hashlib.sha256(p.read_bytes()).hexdigest()
    if p.name in PINNED:assert digest==PINNED[p.name],f'FROZEN_INPUT_CHANGED: {p.name}'
    manifest.append(dict(path=str(p),sha256=digest,columns=columns))
    return pd.read_parquet(p,columns=columns) if p.suffix=='.parquet' else pd.read_csv(p,usecols=columns)
key=['cycle','SEQN'];daykey=key+['day_calculated']
domains=['domain_total_fat_complete_case','domain_trunk_fat_complete_case']
cov=['SDMVSTRA','SDMVPSU','WTMEC4YR','age_years_exam','RIAGENDR','RIDRETH3','INDFMPIR','RIDEXMON']
exp=['quantity_z','intensity_gradient_z','M60_z','TAIL_SHARE30_raw','DAY_SD_M60_raw']
f=read(BASE/'P0/run_20260922a/server_only_design_frame.csv',key+cov+exp+['valid_days','mean_wake']+domains)
for col in domains:f[col+'_old']=f[col]
flags=read(BASE/'P1/domain_flags.csv',key+['domain_total_fat','domain_trunk_fat'])
assert len(flags)==19151 and not flags.duplicated(key).any()
f=f.merge(flags,on=key,how='left',validate='one_to_one',indicator=True)
assert f['_merge'].eq('both').all();f=f.drop(columns='_merge')
for new,old in zip(['domain_total_fat','domain_trunk_fat'],domains):
    assert flags[new].notna().all()
    assert set(f[new].unique())<= {True,False}
    f[old]=f[new].astype(int)
    assert not ((f[old+'_old']==1)&(f[old]!=1)).any(),'OLD_DOMAIN_NOT_SUBSET_OF_RAW_DOMAIN'
daily=read(R/'results/stage6/daily_candidate_features.parquet',daykey+['TAIL_SHARE30','M60'])
keys=read(R/'results/stage6/day_positive_minute_counts.parquet',daykey)
assert not daily.duplicated(daykey).any() and not keys.duplicated(daykey).any()
assert set(map(tuple,daily[daykey].to_numpy()))==set(map(tuple,keys[daykey].to_numpy()))
keep=np.isfinite(f[exp]).all(axis=1)&np.isfinite(f.WTMEC4YR)&(f.WTMEC4YR>0)
p=f.loc[keep].copy().sort_values(key).reset_index(drop=True);assert len(p)==1801
groups={k:g.sort_values('day_calculated') for k,g in daily.groupby(key)}
attempt_rows=[];person=[];maxerr=0.;all_deleted=[]
for row in p.itertuples(index=False):
    g=groups[(row.cycle,row.SEQN)]; assert len(g)==row.valid_days
    a=g.TAIL_SHARE30.to_numpy(float);b=g.M60.to_numpy(float)
    full=features(a,b);expected=np.array([row.TAIL_SHARE30_raw,row.DAY_SD_M60_raw])
    assert np.isfinite(full).all()
    err=float(np.max(np.abs(full-expected)));maxerr=max(maxerr,err);assert err<=1e-10
    deleted=delete_days(a,b);all_deleted.append(deleted)
    person.append(dict(cycle=row.cycle,days=len(g),first_day=int(g.day_calculated.min()),last_day=int(g.day_calculated.max())))
    for j,v in enumerate(deleted):
        for h,name in enumerate(exp[-2:]):
            attempt_rows.append(dict(cycle=row.cycle,SEQN=row.SEQN,deleted_day=int(g.day_calculated.iloc[j]),indicator=name,full=float(full[h]),deleted=float(v[h]),valid=bool(np.isfinite(v[h])),reason='' if np.isfinite(v[h]) else 'NONFINITE_AFTER_DELETION'))
# Participant-level evidence remains server-only.
pd.DataFrame(attempt_rows).to_csv(OUT/'server_only_deletion_ledger.csv',index=False)
f[key+cov+exp+['valid_days','mean_wake']+domains].to_csv(OUT/'server_only_design_frame.csv',index=False)
cc=np.isfinite(p[cov+['valid_days','mean_wake']]).all(axis=1)
sets={'measurement':np.ones(len(p),bool),'total_domain':cc&p[domains[0]].eq(1),'trunk_domain':cc&p[domains[1]].eq(1)}
results=[];samples=[]
for label,mask in sets.items():
 for cycle in ['pooled','G','H']:
    k=np.asarray(mask & (True if cycle=='pooled' else p.cycle.eq(cycle)))
    z=p.loc[k]; ids=np.flatnonzero(k)
    samples.append(dict(sample=label,cycle=cycle,n=len(z),weight_sum=float(z.WTMEC4YR.sum()),at_least5=int((z.valid_days>=5).sum()),old_domain_n=None if label=='measurement' else int(z[domains[0 if label=='total_domain' else 1]+'_old'].eq(1).sum())))
    for h,name in enumerate(exp[-2:]):
        s=summary(z[name],z.WTMEC4YR,[all_deleted[i][:,h] for i in ids])
        threshold=.90 if cycle=='pooled' else .85
        s.update(sample=label,cycle=cycle,indicator=name,coverage_threshold=threshold)
        s['pass']=gate(s,cycle)
        chunks=[np.abs(all_deleted[i][:,h]-p[name].iloc[i]) for i in ids if len(all_deleted[i])]
        s['deletion_absolute_change_unweighted_quantiles']=change_quantiles(chunks)
        s['full_indicator_range']=[float(z[name].min()),float(z[name].max())] if len(z) else []
        results.append(s)
with (OUT/'measurement_results.json').open('w') as handle:json.dump(results,handle,indent=2,allow_nan=False)
pd.DataFrame(samples).to_csv(OUT/'sample_ledger.csv',index=False)
day_distribution=pd.DataFrame(person).groupby(['cycle','days','first_day','last_day']).size().reset_index(name='n')
day_distribution.to_csv(OUT/'protocol_day_composition.csv',index=False)
decision={name:all(x['pass'] for x in results if x['sample']=='measurement' and x['indicator']==name) for name in exp[-2:]}
audit=dict(status='P1_COMPUTATION_COMPLETE_REVIEW_REQUIRED',primary_decisions=decision,max_reference_error=maxerr,participants=len(p),participant_deletion_attempts=sum(len(a) for a in all_deleted),source_daily_rows=len(daily),outcome_models=False,outcome_values_in_measurement=False,elapsed_seconds=time.monotonic()-t0)
(OUT/'audit.json').write_text(json.dumps(audit,indent=2));(OUT/'inputs.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(audit))
