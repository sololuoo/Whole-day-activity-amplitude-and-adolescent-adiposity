"""Independent spot-check using sorting, not the production partition routine."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
cfg=json.loads(Path('config.json').read_text());src=Path(cfg['source_root'])
p=pd.read_csv('private_derived/person_mims_metrics.csv');sc=pd.read_csv(src/'data_derived/stage4_exposure/fpca_scores.csv')
qc=pd.read_csv(src/'data_derived/pax_stage2/pax_day_qc.csv')
rng=np.random.default_rng(cfg['seed']);dif=[]
for cy in ['G','H']:
    chosen=rng.choice(p.loc[p.cycle==cy,'SEQN'],size=5,replace=False)
    raw=pd.read_parquet(src/f'data_derived/pax_stage2/pax_minutes/cycle_{cy}.parquet',columns=['SEQN','day_calculated','PAXMTSM','is_valid_minute'])
    raw=raw[raw.SEQN.isin(chosen)]
    for seqn in chosen:
        days=qc.loc[(qc.cycle==cy)&(qc.SEQN==seqn)&qc.valid_day_primary,'protocol_day']
        vals=[]
        for day in days:
            a=raw.loc[(raw.SEQN==seqn)&(raw.day_calculated==day)&raw.is_valid_minute,'PAXMTSM'].to_numpy()
            vals.append([np.sum(a),np.mean(np.sort(a)[-cfg['peak_minutes']:]),np.sum(a)*1440/len(a)])
        got=np.mean(vals,axis=0);want=p.loc[(p.cycle==cy)&(p.SEQN==seqn),['daily_mims','peak60_mims','daily_std1440']].iloc[0].to_numpy()
        dif.append(float(np.max(np.abs(got-want))));assert np.allclose(got,want,rtol=1e-12,atol=1e-8)
json.dump({'status':'PASS','independently_checked_participants':10,'maximum_absolute_difference':max(dif)},open('diagnostics/independent_metric_validation.json','w'),indent=2)
print('INDEPENDENT_METRIC_VALIDATION_PASS')
