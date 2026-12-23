"""Minute-to-day-to-person conventional MIMS summaries. No DXA inputs."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

DAY_KEYS = ['cycle', 'SEQN', 'day_calculated']
PERSON_KEYS = ['cycle', 'SEQN']

def validate_minutes(x):
    if x.duplicated(DAY_KEYS+['minute_of_day']).any():
        raise ValueError('Duplicate participant-day-minute')
    if not x.minute_of_day.between(0,1439).all():
        raise ValueError('Invalid clock minute')
    status=pd.to_numeric(x.PAXPREDM,errors='coerce')
    valid=np.isfinite(x.PAXMTSM)&(x.PAXMTSM>=0)&(x.PAXQFM==0)&status.isin([1,2])
    if not np.array_equal(valid.to_numpy(),x.is_valid_minute.to_numpy()):
        raise ValueError('Frozen validity flag differs from recorded minute definition')

def aggregate_days(x, qc, minimum_valid_minutes=1200, peak_minutes=60):
    validate_minutes(x)
    q=qc.rename(columns={'protocol_day':'day_calculated'}).copy()
    if q.duplicated(DAY_KEYS).any():
        raise ValueError('Duplicate day QC key')
    if not np.array_equal(q.valid_day_primary.to_numpy(),(q.valid_minutes>=minimum_valid_minutes).to_numpy()):
        raise ValueError('Frozen valid day threshold differs')
    q=q[q.valid_day_primary][DAY_KEYS+['valid_minutes']]
    v=x[x.is_valid_minute].merge(q,on=DAY_KEYS,how='inner',validate='many_to_one')
    rows=[]
    for key,g in v.groupby(DAY_KEYS,sort=True):
        arr=g.PAXMTSM.to_numpy(dtype=float); n=len(arr)
        if n!=int(g.valid_minutes.iloc[0]) or n<minimum_valid_minutes or n>1440 or n<peak_minutes:
            raise ValueError('Valid minute count mismatch')
        rows.append((*key,n,float(arr.sum()),float(np.partition(arr,n-peak_minutes)[-peak_minutes:].mean()),float(arr.sum()*1440/n)))
    out=pd.DataFrame(rows,columns=DAY_KEYS+['valid_minutes','daily_mims','peak60_mims','daily_std1440'])
    if len(out)!=len(q):
        raise ValueError('Valid day coverage mismatch')
    return out

def aggregate_people(d, minimum_valid_days=4):
    if d.duplicated(DAY_KEYS).any():
        raise ValueError('Duplicate aggregated day')
    out=d.groupby(PERSON_KEYS,sort=True).agg(daily_mims=('daily_mims','mean'),peak60_mims=('peak60_mims','mean'),daily_std1440=('daily_std1440','mean'),mean_valid_minutes=('valid_minutes','mean'),valid_days=('valid_minutes','size')).reset_index()
    if (out.valid_days<minimum_valid_days).any():
        raise ValueError('Exposure participant has fewer than four valid days')
    return out

def sha256(p):
    h=hashlib.sha256()
    with open(p,'rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''): h.update(block)
    return h.hexdigest()

def main(config_path):
    cfg=json.loads(Path(config_path).read_text()); src=Path(cfg['source_root']); run=Path(cfg['run_root'])
    dest=run/'private_derived'; dest.mkdir(exist_ok=True,mode=0o700)
    target=dest/'person_mims_metrics.csv'
    if target.exists(): raise FileExistsError('Refusing to overwrite completed metrics')
    for rel,want in cfg['expected_hashes'].items():
        if sha256(src/rel)!=want: raise ValueError('Frozen input hash mismatch: '+rel)
    keys=pd.read_csv(src/'data_derived/stage4_exposure/fpca_scores.csv',usecols=PERSON_KEYS)
    if len(keys)!=cfg['expected_exposure_n'] or keys.duplicated(PERSON_KEYS).any(): raise ValueError('Frozen exposure key mismatch')
    qc=pd.read_csv(src/'data_derived/pax_stage2/pax_day_qc.csv').merge(keys,on=PERSON_KEYS,how='inner',validate='many_to_one')
    pieces=[]
    columns=DAY_KEYS+['minute_of_day','PAXMTSM','PAXQFM','PAXPREDM','is_valid_minute']
    for cy in ['G','H']:
        x=pd.read_parquet(src/f'data_derived/pax_stage2/pax_minutes/cycle_{cy}.parquet',columns=columns)
        x=x.merge(keys[keys.cycle==cy],on=PERSON_KEYS,how='inner',validate='many_to_one')
        pieces.append(aggregate_days(x,qc[qc.cycle==cy],cfg['minimum_valid_minutes'],cfg['peak_minutes'])); print('CYCLE_METRICS_PASS',cy,flush=True)
    days=pd.concat(pieces,ignore_index=True); people=aggregate_people(days,cfg['minimum_valid_days'])
    if len(people)!=cfg['expected_exposure_n'] or not people[PERSON_KEYS].equals(keys.sort_values(PERSON_KEYS).reset_index(drop=True)):
        raise ValueError('Person key coverage mismatch')
    days.to_csv(dest/'day_mims_metrics.csv',index=False); people.to_csv(target,index=False)
    qc_summary={'status':'PASS','n':len(people),'days':len(days),'minimum_valid_days':int(people.valid_days.min()),'minimum_valid_minutes':int(days.valid_minutes.min()),'peak60_definition':'top60 nonconsecutive valid minute values per day; equally averaged across frozen valid days'}
    (run/'metric_validation.json').write_text(json.dumps(qc_summary,indent=2))
    print('METRICS_VALIDATED_PASS',flush=True)

if __name__=='__main__': main(sys.argv[1])
