from pathlib import Path
import csv,json,hashlib,math
from collections import defaultdict,Counter
BASE=Path(__file__).resolve().parent; ROOT=BASE.parent
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def num(x):
    if x in ('','NA','NaN',None):return None
    return float(x)
def equal(a,b,tol=1e-10):
    x,y=num(a),num(b)
    return x is None and y is None or x is not None and y is not None and abs(x-y)<=tol
rows=read(BASE/'ALL_RESULTS_HARMONIZED.csv'); rr=read(BASE/'INDEPENDENT_R_ADJUSTMENTS.csv'); registry=read(BASE/'FAMILY_REGISTRY.csv')
issues=[]; cache={}; counts=Counter(); maxdiff={'BH':0.,'Holm':0.}; fields_checked=Counter()
assert len(rows)==len(rr)==966 and len(registry)==135
for i,(r,x) in enumerate(zip(rows,rr),1):
    for k in ('family','source','source_row'):
        if r[k]!=x[k]:issues.append([i,'R_row_mismatch',k])
    for k,rc in [('BH','r_bh'),('Holm','r_holm')]:
        v=abs(float(r['p_BH' if k=='BH' else 'p_holm'])-float(x[rc]));maxdiff[k]=max(v,maxdiff[k])
        if v>1e-10:issues.append([i,'adjustment',k,v])
    p=r['source']; cache.setdefault(p,read(ROOT/p)); src=cache[p][int(r['source_row'])-1]
    if not equal(r['p_for_adjustment'],src[r['input_column']]):issues.append([i,'adjustment_input',r['input_column']])
    expectedraw=src['raw_p'] if 'raw_p' in src else src[r['input_column']]
    if not equal(r['p_raw'],expectedraw):issues.append([i,'raw_p_mapping',r['p_raw'],expectedraw])
    for k in ('estimate','se','lower_95','upper_95','n','tau','df','residual_df','n_model','n_domain','numerator_df','denominator_df'):
        if k in src:
            fields_checked[k]+=1
            if not equal(r.get(k),src[k]):issues.append([i,'numeric_source_field',k,r.get(k),src[k]])
    for k in ('scenario','outcome','model','term','contrast','comparison','analysis','test','exposure','profile_a','profile_b'):
        if k in src:
            fields_checked[k]+=1
            if r.get(k)!=src[k]:issues.append([i,'identity_source_field',k,r.get(k),src[k]])
    counts[r['family']]+=1

groups=defaultdict(list)
for r in rows:groups[r['family']].append(r)
for r in registry:
    fam=r['family'];g=groups[fam]
    if counts[fam]!=int(r['m']):issues.append(['family_size',fam])
    if len({(z['source'],z['source_row']) for z in g})!=len(g):issues.append(['duplicate_within_family',fam])
    if sum(float(z['p_BH'])<.05 for z in g)!=int(r['BH_below_005']):issues.append(['registry_BH_count',fam])
    if sum(float(z['p_holm'])<.05 for z in g)!=int(r['Holm_below_005']):issues.append(['registry_Holm_count',fam])

expected_by_branch={'bridge_conditional':12,'bridge_MI_conditional':12,'bridge_SHARE_RCS':4,'bridge_SHARE_cycle':4,'FMI_quantile_slopes':6,'FMI_quantile_MI_slopes':6,'FMI_quantile_Q75_Q25':2,'FMI_quantile_MI_Q75_Q25':2,'GMM_pairwise_across_outcomes':6,'bodycomp_unconditioned8':8,'bodycomp_fPC_unconditioned4':4,'regional_corrected_CC4':4,'regional_corrected_MI4':4,'regional_fPC_corrected_CC2':2,'regional_fPC_corrected_MI2':2,'regional_totalfat_form2':2,'shape_sensitivity2':2,'Daily_Peak_RCS_overall4':4,'Daily_Peak_RCS_sensitivity_nonlinear4':4,'FMI_shape_RCS_single':1,'FMI_RCS_MI_single':1,'historical_candidate84':84,'Daily_Peak_RCS_cumulative12':12}
for r in registry:
    if r['branch'] in expected_by_branch and int(r['m'])!=expected_by_branch[r['branch']]:issues.append(['expected_scientific_family_size',r['family'],r['m']])

historical_branches={'bodycomp_p_bh8','bodycomp_p_bh4','bodycomp_fPC_p_holm4','bodycomp_fPC_p_holm2','Daily_Peak_RCS_new4','original_GMM_pairwise'}
for r in rows:
    if r['branch'] in historical_branches and not(r['family_status']=='historical_scope_only' and r['display_role']=='historical_only'):issues.append(['historical_overlap_role',r['family']])
    if r['branch'] in ('bodycomp_p_bh12','bodycomp_fPC_p_holm6') and r['display_role']!='historical_only':issues.append(['superseded_linear_scope_role',r['family']])

hashes=json.loads((BASE/'SOURCE_HASHES.json').read_text(encoding='utf8')); hashcheck={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in hashes.items()}
for p,ok in hashcheck.items():
    if not ok:issues.append(['source_hash_changed',p])

# Cross-check main output independently against fitted coefficient export, not only increment table.
main=read(BASE/'tables/Main_DPS12.csv'); co=read(ROOT/'daily_peak_share_bridge_20261104/results/all_coefficients.csv')
mainchecks=0
for r in main:
    matches=[z for z in co if z['scenario']=='primary' and z['model']=='DPS' and z['outcome']==r['outcome'] and z['term']==r['term']]
    if len(matches)!=1:issues.append(['main_coefficient_match',r['outcome'],r['term']]);continue
    for k in ('estimate','lower_95','upper_95','n','p_raw'):
        mainchecks+=1
        if not equal(r[k],matches[0][k]):issues.append(['main_table_vs_coefficient',r['outcome'],r['term'],k])
assert len(main)==12

# Cycle n was not originally exported: verify from actual fitting domain and saved flow.
analysis_path=ROOT/'daily_peak_share_bridge_20261104/analysis.R'
analysis_text=analysis_path.read_text(encoding='utf-8-sig')
cycle_mask_evidence=("masks<-lapply(valid,function(v)v&ref&cc)" in analysis_text and "ds<-des[masks[[nm]],]" in analysis_text and "im<-svyglm(update(form(ys[nm],'DPS','primary'),.~.+S:cycle_f),ds,na.action=na.fail)" in analysis_text)
if not cycle_mask_evidence:issues.append(['cycle_fit_domain_code_evidence_missing'])
flow_path=ROOT/'daily_peak_share_bridge_20261104/results/sample_flow.csv'
flow={z['outcome']:z for z in read(flow_path)}
for r in rows:
    if r['branch']=='bridge_SHARE_cycle':
        if not equal(r['n'],flow[r['outcome']]['cc_n']):issues.append(['cycle_n_flow_mismatch',r['outcome']])
        if not r.get('n_source'):issues.append(['cycle_n_provenance_missing',r['outcome']])
    if r['branch']=='bridge_MI_conditional' and r['scenario']!='MI40':issues.append(['MI_scenario_enrichment'])

tablechecks=0
for p in (BASE/'tables').glob('*.csv'):
    for r in read(p):
        if not r.get('source'):continue
        target=[z for z in rows if z['family']==r['family'] and z['source']==r['source'] and z['source_row']==r['source_row']]
        if len(target)!=1:issues.append(['table_ledger_match',p.name,r['family'],r['source_row']]);continue
        for k,v in r.items():
            tablechecks+=1
            if v!=target[0].get(k,''):issues.append(['table_cell_mismatch',p.name,k])

historical_input=[r for r in rows if r['branch']=='historical_candidate84']
placeholders=[r for r in historical_input if num(r['p_raw']) is None and float(r['p_for_adjustment'])==1]
previous_hashes=json.loads((ROOT/'multiplicity_review_20261104/COMPUTATION_AUDIT.json').read_text(encoding='utf8'))['source_sha256']
previous_hashcheck={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in previous_hashes.items()}
for p,ok in previous_hashcheck.items():
    if not ok:issues.append(['previous_review_source_hash_changed',p])
result={'status':'PASS' if not issues else 'FAIL','scope':'Aggregate multiplicity reconciliation, source mapping, key table and lineage audit; no model refitting','records':len(rows),'families':len(groups),'R_adjustment_max_abs_difference':maxdiff,'tolerance':1e-10,'source_mapping_rows_checked':len(rows),'source_numeric_and_identity_fields_checked':dict(fields_checked),'registry_sizes_and_rejection_counts_checked':len(registry),'no_duplicate_source_row_within_family':not any(x[0]=='duplicate_within_family' for x in issues),'original_historical_scope_labels_checked':sorted(historical_branches),'source_hashes_checked':len(hashcheck),'all_source_hashes_unchanged':all(hashcheck.values()),'main_DPS_table_cross_export_cells_checked':mainchecks,'all_ledger_linked_table_cells_checked':tablechecks,'historical84_records':len(historical_input),'historical84_missing_rawP_with_input1_retained':len(placeholders),'issues':issues,'R_script':'independent_validate_adjustments.R','Python_script':'independent_validate_sources.py'}
result['previous_review_source_hashes_checked']=len(previous_hashcheck)
result['all_previous_review_source_hashes_unchanged']=all(previous_hashcheck.values())
result['cycle_n_derivation_checked']={'code_shared_complete_case_mask':cycle_mask_evidence,'n_by_outcome':{k:int(v['cc_n']) for k,v in flow.items()},'analysis_R_sha256':hashlib.sha256(analysis_path.read_bytes()).hexdigest(),'sample_flow_sha256':hashlib.sha256(flow_path.read_bytes()).hexdigest()}
(BASE/'INDEPENDENT_NUMERIC_VALIDATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=False,indent=2))
if issues:raise SystemExit(1)
