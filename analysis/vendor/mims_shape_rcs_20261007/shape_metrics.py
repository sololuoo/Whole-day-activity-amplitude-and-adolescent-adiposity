"""Outcome-blind, fixed L-moment distribution summaries. No plots or DXA reads."""
import sys,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
SRC=Path('@CORE_STAGE@')
def lmom(a):
    x=np.sort(np.asarray(a,dtype=float));n=len(x)
    if n<3 or not np.isfinite(x).all() or (x<0).any():raise ValueError('Invalid minute sample')
    j=np.arange(n,dtype=float);b0=x.mean();b1=np.mean(x*j/(n-1));b2=np.mean(x*j*(j-1)/((n-1)*(n-2)))
    l2=2*b1-b0;l3=6*b2-6*b1+b0
    if l2<=0:raise ValueError('Degenerate L-scale')
    return l2,l3/l2
def wcorr(a,b,w):
    a,b,w=(np.asarray(v,dtype=float) for v in (a,b,w))
    if a.ndim!=1 or a.shape!=b.shape or a.shape!=w.shape or not all(np.isfinite(v).all() for v in (a,b,w)) or (w<=0).any():raise ValueError('Invalid weighted correlation inputs')
    aa=a-np.average(a,weights=w);bb=b-np.average(b,weights=w)
    denom=np.sqrt(np.sum(w*aa*aa)*np.sum(w*bb*bb))
    if not np.isfinite(denom) or denom<=0:raise ValueError('Undefined weighted correlation')
    return float(np.clip(np.sum(w*aa*bb)/denom,-1,1))
def residual(y,X,w):
    y,X,w=(np.asarray(v,dtype=float) for v in (y,X,w))
    if y.ndim!=1 or X.ndim!=2 or len(y)!=len(X) or w.shape!=y.shape or not all(np.isfinite(v).all() for v in (y,X,w)) or (w<=0).any():raise ValueError('Invalid weighted projection inputs')
    centered=X-np.average(X,axis=0,weights=w);scale=np.sqrt(np.average(centered**2,axis=0,weights=w))
    if (scale<=0).any():raise ValueError('Degenerate projection covariate')
    Z=np.c_[np.ones(len(X)),centered/scale]
    if np.linalg.matrix_rank(Z)!=Z.shape[1]:raise ValueError('Rank deficient projection')
    beta=np.linalg.lstsq(Z*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0];return y-Z@beta
def split_days(g,rng):
    ids=np.arange(len(g));m=len(ids)//2
    if len(ids)%2:ids=np.delete(ids,rng.integers(len(ids)))
    A=[];B=[]
    for weekend in (True,False):
        block=[int(i) for i in ids if bool(g.iloc[i].weekend)==weekend];rng.shuffle(block)
        for i in block:
            side=A if len(A)<len(B) else B if len(B)<len(A) else A if rng.random()<.5 else B
            side.append(i)
    assert len(A)==len(B)==m and not(set(A)&set(B));return A,B
def main():
    sys.path.insert(0,'@STAGE_ROOT@/fpc_mims_benchmark_20260929')
    from metrics import validate_minutes,sha256,DAY_KEYS,PERSON_KEYS
    out=Path('.');(out/'private_derived').mkdir(exist_ok=True,mode=0o700);(out/'results').mkdir(exist_ok=True)
    if (out/'results/TECHNICAL_COMPLETE.json').exists():raise FileExistsError('Technical outputs frozen')
    cfg=json.loads((out/'config.json').read_text());hashes={rel:sha256(SRC/rel) for rel in cfg['expected_hashes']}
    if hashes!=cfg['expected_hashes']:raise ValueError('Frozen hash mismatch')
    ancillary_paths=[SRC/'data_derived/pax_stage2/pax_day_qc.csv',Path('@STAGE_ROOT@/fpc_mims_benchmark_20260929/private_derived/person_mims_metrics.csv'),Path('@STAGE_ROOT@/fpc_mims_benchmark_20260929/metrics.py'),out/'config.json']
    ancillary_before={str(path):sha256(path) for path in ancillary_paths}
    keys=pd.read_csv(SRC/'data_derived/stage4_exposure/fpca_scores.csv',usecols=PERSON_KEYS+['WTMEC4YR']);assert len(keys)==1830 and not keys.duplicated(PERSON_KEYS).any()
    qc=pd.read_csv(SRC/'data_derived/pax_stage2/pax_day_qc.csv').merge(keys,on=PERSON_KEYS,validate='many_to_one');q=qc.rename(columns={'protocol_day':'day_calculated'});q=q[q.valid_day_primary]
    if q.duplicated(DAY_KEYS).any():raise ValueError('Duplicate valid-day QC keys')
    cols=DAY_KEYS+['minute_of_day','weekday_calculated','PAXMTSM','PAXQFM','PAXPREDM','is_valid_minute'];rows=[]
    for cy in ('G','H'):
        ids=keys.loc[keys.cycle==cy,'SEQN'].tolist();x=pd.read_parquet(SRC/f'data_derived/pax_stage2/pax_minutes/cycle_{cy}.parquet',columns=cols,filters=[('SEQN','in',ids)])
        validate_minutes(x);v=x[x.is_valid_minute].merge(q.loc[q.cycle==cy,DAY_KEYS+['valid_minutes']],on=DAY_KEYS,validate='many_to_one')
        for key,g in v.groupby(DAY_KEYS,sort=True):
            a=g.PAXMTSM.to_numpy(float);n=len(a);assert n==g.valid_minutes.iloc[0] and n>=1200 and g.weekday_calculated.nunique()==1
            l2,skew=lmom(a);rows.append((*key,int(g.weekday_calculated.iloc[0]),n,float(a.sum()),float(np.partition(a,n-60)[-60:].mean()),l2,skew))
        print('CYCLE_PASS',cy,flush=True)
    d=pd.DataFrame(rows,columns=DAY_KEYS+['weekday','valid_minutes','daily_mims','peak60_mims','lscale','lskew']);assert len(d)==len(q) and not d.duplicated(DAY_KEYS).any();d['weekend']=d.weekday.isin([1,7])
    features=['lscale','lskew'];p=d.groupby(PERSON_KEYS,sort=True).agg(lscale=('lscale','mean'),lskew=('lskew','mean'),daily_mims=('daily_mims','mean'),peak60_mims=('peak60_mims','mean'),valid_days=('valid_minutes','size')).reset_index().merge(keys,on=PERSON_KEYS,validate='one_to_one');assert len(p)==1830 and (p.valid_days>=4).all()
    old=pd.read_csv('@STAGE_ROOT@/fpc_mims_benchmark_20260929/private_derived/person_mims_metrics.csv');check=p.merge(old,on=PERSON_KEYS,suffixes=('_new','_old'),validate='one_to_one');assert len(check)==1830 and np.allclose(check.daily_mims_new,check.daily_mims_old,rtol=0,atol=1e-8) and np.allclose(check.peak60_mims_new,check.peak60_mims_old,rtol=0,atol=1e-10)
    d.to_csv('private_derived/day_shape.csv',index=False);p.to_csv('private_derived/person_shape.csv',index=False)
    grouped=list(d.groupby(PERSON_KEYS,sort=True));groups=[g.reset_index(drop=True) for _,g in grouped];pk=p.sort_values(PERSON_KEYS).reset_index(drop=True)
    group_keys=[tuple(key) if isinstance(key,tuple) else (key,) for key,_ in grouped]
    if group_keys!=list(pk[PERSON_KEYS].itertuples(index=False,name=None)):raise ValueError('Split/person key alignment mismatch')
    w=pk.WTMEC4YR.to_numpy();rng=np.random.default_rng(20261007);reps=[]
    for rep in range(20):
        halves=[[],[]]
        for g in groups:
            A,B=split_days(g,rng)
            for i,idx in enumerate((A,B)):halves[i].append(g.iloc[idx][features+['daily_mims','peak60_mims']].mean().to_numpy())
        H=[np.asarray(h) for h in halves]
        for j,feat in enumerate(features):
            raw=wcorr(H[0][:,j],H[1][:,j],w);r0=residual(H[0][:,j],H[0][:,2:4],w);r1=residual(H[1][:,j],H[1][:,2:4],w);cr=wcorr(r0,r1,w)
            if raw<=-1 or cr<=-1:raise ValueError('Undefined Spearman-Brown denominator')
            reps.append({'feature':feat,'split':rep+1,'raw_r':raw,'raw_SB':2*raw/(1+raw),'conditional_r':cr,'conditional_SB':2*cr/(1+cr)})
    rr=pd.DataFrame(reps);rr.to_csv('results/split_reliability.csv',index=False);gates=[]
    residuals={};X=pk[['daily_mims','peak60_mims']].to_numpy()
    for feat in features:
        y=pk[feat].to_numpy();r=residual(y,X,w);residuals[feat]=r;ratio=np.average(r*r,weights=w)/np.average((y-np.average(y,weights=w))**2,weights=w);z=rr[rr.feature==feat]
        raw=z.raw_SB.median();cond=z.conditional_SB.median();passed=raw>=.60 and cond>=.60 and ratio>.05
        gates.append({'feature':feat,'median_raw_SB':raw,'median_conditional_SB':cond,'residual_variance_fraction':ratio,'volume_peak_R2':1-ratio,'pass_initial':bool(passed)})
    cross=wcorr(residuals['lscale'],residuals['lskew'],w);selected=[x['feature'] for x in gates if x['pass_initial']]
    if len(selected)==2 and abs(cross)>=.95:selected=['lskew']
    for z in gates:z['pass_final']=z['feature'] in selected
    pd.DataFrame(gates).to_csv('results/TECHNICAL_GATES.csv',index=False)
    status={'status':'PASS','n':1830,'days':len(d),'selected_features':selected,'residual_shape_correlation':cross,'SB_interpretation':'Heuristic projected equal-half measurement-week reliability, not ICC or long-term repeatability','split_day_selection':'equal halves, random omit one day if odd, balance weekend/weekday where possible','thresholds':{'raw_SB':.60,'conditional_SB':.60,'remaining_variance_fraction':.05,'max_cross_correlation':.95},'hashes':hashes}
    if hashes!={rel:sha256(SRC/rel) for rel in cfg['expected_hashes']}:raise ValueError('Input changed')
    ancillary_after={str(path):sha256(path) for path in ancillary_paths}
    if ancillary_before!=ancillary_after:raise ValueError('Ancillary input changed')
    status['ancillary_hashes_before']=ancillary_before;status['ancillary_hashes_after']=ancillary_after
    (out/'results/TECHNICAL_COMPLETE.json').write_text(json.dumps(status,indent=2));print(json.dumps(status),flush=True)
if __name__=='__main__':main()
