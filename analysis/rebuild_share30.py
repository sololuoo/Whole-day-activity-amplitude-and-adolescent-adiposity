"""Rebuild the existing SHARE30 definition from eligible minute records; no outcome fit."""
import argparse,json,importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

def main():
 p=argparse.ArgumentParser();p.add_argument('--core',required=True);p.add_argument('--kernel',required=True);p.add_argument('--out',required=True);a=p.parse_args()
 core=Path(a.core);out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
 spec=importlib.util.spec_from_file_location('original_feature_kernel',a.kernel);kernel=importlib.util.module_from_spec(spec);spec.loader.exec_module(kernel)
 qc=pd.read_csv(core/'data_derived/pax_stage2/pax_day_qc.csv')
 scores=pd.read_csv(core/'data_derived/stage4_exposure/fpca_scores.csv',usecols=['cycle','SEQN'])
 if qc.valid_day_primary.dtype!=bool:qc.valid_day_primary=qc.valid_day_primary.astype(str).str.lower().isin(['true','1'])
 days=qc.loc[qc.valid_day_primary].merge(scores,on=['cycle','SEQN'],validate='many_to_one').rename(columns={'protocol_day':'day_calculated'})
 keys=['cycle','SEQN','day_calculated'];eligible=set(map(tuple,days[keys].itertuples(index=False,name=None)))
 rows=[];parts=[];last=None
 def flush():
  nonlocal parts,last
  if last is None:return
  d=pd.concat(parts,ignore_index=True);v=pd.to_numeric(d.PAXMTSM,errors='coerce').to_numpy(float)
  wake=d.is_wake_valid.fillna(False).astype(bool).to_numpy();minute=pd.to_numeric(d.minute_of_day,errors='coerce').to_numpy()
  valid=wake&np.isfinite(v)&(v>=0)&(minute>=0)&(minute<1440)
  rows.append((*last,kernel.top_share(v[valid],30)));parts=[]
 for cy in ['G','H']:
  pf=pq.ParquetFile(core/f'data_derived/pax_stage2/pax_minutes/cycle_{cy}.parquet')
  for b in pf.iter_batches(columns=keys+['PAXMTSM','is_wake_valid','minute_of_day'],batch_size=250000):
   d=b.to_pandas();mask=[tuple(x) in eligible for x in d[keys].itertuples(index=False,name=None)];d=d.loc[mask]
   for key,g in d.groupby(keys,sort=False):
    key=(str(key[0]),int(key[1]),int(key[2]))
    if last is not None and key!=last:flush()
    last=key;parts.append(g)
 flush();daily=pd.DataFrame(rows,columns=keys+['share30'])
 assert not daily.duplicated(keys).any() and set(map(tuple,daily[keys].itertuples(index=False,name=None)))==eligible
 daily=daily.merge(days[keys+['valid_wake_minutes']],on=keys,validate='one_to_one')
 result=daily.groupby(['cycle','SEQN'],sort=True).agg(TAIL_SHARE30_raw=('share30',lambda x:float(x.mean()) if np.isfinite(x).all() else np.nan),mean_wake=('valid_wake_minutes','mean'),valid_days=('share30','size')).reset_index()
 result.to_csv(out/'share30_person.csv',index=False)
 summary={'source':'original top_share kernel; strict across-day mean','exposure_n':len(result),'share_finite_n':int(np.isfinite(result.TAIL_SHARE30_raw).sum()),'valid_days':len(daily),'participant_data_remain_server_only':True}
 (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))

if __name__=='__main__':main()
