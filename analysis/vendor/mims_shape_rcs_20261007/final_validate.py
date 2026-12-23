"""Final aggregate and frozen-input verification; no individual exports."""
import csv, hashlib, json
from pathlib import Path
from independent_results_audit import adjust
ROOT=Path(__file__).parent
def rows(name):
    with (ROOT/'results'/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()
technical=json.loads((ROOT/'results/TECHNICAL_COMPLETE.json').read_text())
assert technical['selected_features']==['lskew']
assert technical['n']==1830 and technical['days']==11781
assert technical['ancillary_hashes_before']==technical['ancillary_hashes_after']
for r in rows('TECHNICAL_GATES.csv'):
    passed=(float(r['median_raw_SB'])>=.60 and float(r['median_conditional_SB'])>=.60 and float(r['residual_variance_fraction'])>.05)
    assert passed==(r['pass_final'].lower()=='true')
for r in rows('frozen_M2_replication.csv'):
    assert r['status']=='PASS' and float(r['max_coef_vcov_difference'])==0
for name in ['RCS_model_audit.csv','shape_model_audit.csv','shape_MI_model_audit.csv']:
    for r in rows(name):
        assert int(r['rank'])==int(r['columns'])
        assert int(r['residual_df'])==int(r['design_df'])-int(r['rank'])+1
        assert float(r['condition'])<1e6 and int(r['residual_df'])>0
mi=rows('shape_MI_model_audit.csv')
assert len(mi)==80
for y,n in [('fmi',1628),('almi',1636)]:
    subset=[r for r in mi if r['outcome']==y]
    assert sorted(int(r['imputation']) for r in subset)==list(range(1,41))
    assert all(int(r['n'])==n and r['key_pass']=='TRUE' for r in subset)
for name,method,col in [('shape_joint_tests.csv','holm','p_holm2'),('shape_MI_joint_tests.csv','holm','p_holm2'),('RCS_nonlinearity_combined12.csv','bh','p_bh12')]:
    d=rows(name)
    if name=='shape_joint_tests.csv': d=[r for r in d if r['scenario']=='primary']
    expected=adjust([float(r['p_raw']) for r in d],method)
    assert max(abs(a-float(r[col])) for a,r in zip(expected,d))<1e-12
qa=json.loads((ROOT/'figure_qa/SUMMARY.json').read_text())
assert len(qa)==21
for r in qa:
    assert r['font_exit']==0 and r['collision_exit']==0 and r['minimum_effective_pt']>=7
    stem=Path(r['figure']).stem
    for suffix in ['.png','.pdf','.svg']: assert (ROOT/'figures'/(stem+suffix)).stat().st_size>0
influence=rows('RCS_delete_PSU_diagnostic.csv')
assert len(influence)==244
assert all(float(r['upper_support_minus_median'])<0 for r in influence if r['exposure']=='peak60_mims_z')
snapshots={r['path']:r['sha256'] for r in rows('model_input_hashes.csv')}
source=Path('@CORE_STAGE@')
snapshots.update({str(source/k):v for k,v in technical['hashes'].items()})
snapshots.update(technical['ancillary_hashes_before'])
for name,expected in snapshots.items():
    path=Path(name) if Path(name).is_absolute() else ROOT/name
    assert digest(path)==expected, f'Frozen input changed: {name}'
result={'status':'PASS','figures':21,'formats':['png','pdf','svg'],'minimum_effective_font_pt':min(r['minimum_effective_pt'] for r in qa),'frozen_inputs_rehashed':len(snapshots),'MI_fits':80,'delete_PSU_fits':244,'private_data_exported':False}
(ROOT/'results/FINAL_VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
