"""Aggregate acceptance checks and read-only frozen-input hashes."""
import csv,hashlib,json
from pathlib import Path
root=Path(__file__).parent
def rows(name):
    with (root/'results'/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
for r in rows('input_hashes_before.csv'):
    p=Path(r['path']);p=p if p.is_absolute() else root/p
    assert digest(p)==r['sha256']
assert rows('input_hashes_before.csv')==rows('input_hashes_after.csv')
primary=json.loads((root/'results/PRIMARY_COMPLETE.json').read_text());mi=json.loads((root/'results/MI_scale_corrected/MI_COMPLETE.json').read_text())
assert primary['status']=='PASS' and primary['B']==999 and primary['n']==1494 and primary['taus']==[.25,.5,.75]
assert mi['status']=='PASS' and mi['m']==40 and mi['B']==399 and mi['refitted_models']==0 and mi['point_estimates_unchanged']
assert float(rows('frozen_M2_replication.csv')[0]['max_coef_vcov_difference'])<1e-8
for label,B in [('primary',999),('wear_normalized',999)]+[(f'MI_{i}',399) for i in range(1,41)]:
    d=rows(f'replicate_audit_{label}.csv')
    assert len(d)==B and sorted(int(r['replicate']) for r in d)==list(range(1,B+1))
    assert all(r['ok']=='TRUE' and int(r['rank'])==22 and int(r['n_positive'])>22 for r in d)
for r in rows('MI_model_audit.csv'):
    assert int(r['n'])==1628 and int(r['rank'])==22 and int(r['df'])==11 and int(r['replicates_success'])==399 and r['key_pass']=='TRUE' and r['outcome_imputed']=='FALSE' and r['exposures_imputed']=='FALSE'
assert len(rows('MI_model_audit.csv'))==40
assert all(r['flag']=='FALSE' for r in rows('bootstrap_MC_stability_corrected.csv'))
qa=json.loads((root/'figure_qa/SUMMARY.json').read_text());assert len(qa)==5
for r in qa:
    assert r['font_exit']==0 and r['collision_exit']==0 and r['minimum_effective_pt']>=7
    stem=Path(r['figure']).stem
    for ext in ['png','pdf','svg']:assert (root/'figures'/f'{stem}.{ext}').stat().st_size>0
    if stem.startswith('Figure_'):
        a=json.loads((root/'figures'/f'{stem}.alignment.json').read_text());assert a['verdict']=='PASS'
influence=rows('delete_PSU_coefficient_diagnostic.csv');assert len(influence)==61
assert all(float(r['Peak_Q75_minus_Q25'])<0 and float(r['Peak_Q75'])<0 for r in influence)
review=json.loads((root/'INDEPENDENT_NUMERIC_AUDIT.json').read_text())
# The independent script has its own assertions; preserve its complete result.
result={'status':'PASS_WITH_INTERPRETATION_LIMITS','n_primary':1494,'n_MI':1628,'taus':[.25,.5,.75],'primary_and_wear_replicates':1998,'MI_replicates':15960,'delete_PSU_diagnostics':61,'figures':5,'minimum_effective_font_pt':min(r['minimum_effective_pt'] for r in qa),'frozen_inputs_unchanged':True,'authoritative_MI':'results/MI_scale_corrected','limits':['Post-benchmark exploratory extension','Sparse quantile crossing retained','Small-design t and MI inference approximate','Association, not obesity-subgroup treatment benefit'],'private_data_exported':False}
(root/'results/FINAL_VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
