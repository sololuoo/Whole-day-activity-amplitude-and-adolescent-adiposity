"""Reconcile aggregate results only. Never fit models or overwrite historical outputs."""
from pathlib import Path
import csv, json, hashlib, math
from collections import defaultdict

ROOT=Path(__file__).resolve().parent.parent
OUT=Path(__file__).resolve().parent
(OUT/'tables').mkdir(exist_ok=True)
sources={}
def read(path):
    p=ROOT/path
    sources[path]=hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write(path,rows,fields=None):
    if fields is None: fields=list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/path).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def adjust(ps,method):
    n=len(ps);order=sorted(range(n),key=lambda i:ps[i]);out=[0.]*n
    if method=='BH':
        x=1.
        for rank in range(n,0,-1):
            i=order[rank-1];x=min(x,ps[i]*n/rank);out[i]=x
    else:
        x=0.
        for rank,i in enumerate(order):
            x=max(x,min(1.,ps[i]*(n-rank)));out[i]=x
    return out

old=read('multiplicity_review_20261104/ALL_DEFINED_FAMILIES_RECALCULATED.csv')
cache={}
ledger=[]
for r in old:
    if r['source'] not in cache: cache[r['source']]=read(r['source'])
    raw=cache[r['source']][int(r['source_row'])-1]
    z={**raw,**r,'family_status':'retained','display_role':'supplementary','decision':'Same scientific question and complete original family; BH primary, Holm sensitivity.'}
    # The manuscript uses one scope per claim; these overlapping exports remain only as lineage.
    if r['branch'] in ('bodycomp_p_bh8','bodycomp_p_bh4','bodycomp_fPC_p_holm4','bodycomp_fPC_p_holm2','Daily_Peak_RCS_new4','original_GMM_pairwise'):
        z.update(family_status='historical_scope_only',display_role='historical_only',decision='Do not select the smallest q across overlapping scopes; use cumulative/revised family for integrated claims.')
    if r['branch'] in ('bodycomp_p_bh12','bodycomp_fPC_p_holm6'):
        z.update(display_role='historical_only',decision='Historical cumulative scope retained; linear total-fat-conditioned rows superseded for current regional interpretation by corrected RCS families.')
    if r['branch']=='bridge_conditional' and raw.get('scenario')=='primary': z['display_role']='main'
    if r['branch'] in ('FMI_quantile_slopes','FMI_quantile_Q75_Q25') and raw.get('scenario')=='primary': z['display_role']='main_support'
    if r['branch']=='bridge_MI_conditional': z['scenario']='MI40'
    if r['branch']=='bridge_SHARE_cycle':
        z['display_role']='main_qualification_and_SI'
        z['n']={'total_fat':1483,'trunk_fat':1517,'fmi':1481,'almi':1488}[raw['outcome']]
        z['n_source']='Same outcome-specific complete-case domain as bridge primary model; see PROTOCOL.md and sample_flow.csv'
    if r['branch']=='fPC_given_conventional' and raw.get('scenario')=='complete_case': z['display_role']='main_support'
    if r['branch']=='historical_candidate84': z['display_role']='selection_context'
    ledger.append(z)

def add(path,branch,groups=(),select=lambda r:True,pcol='p_raw',role='supplementary',decision='',expected=None):
    rr=read(path) if isinstance(path,str) else sum(([dict(r,_file=f) for r in read(f)] for f in path),[])
    batches=defaultdict(list)
    for i,r in enumerate(rr,1):
        if select(r): batches[tuple(r.get(g,'') for g in groups)].append((i,r))
    for key,items in batches.items():
        if expected is not None: assert len(items)==expected,(branch,key,len(items),expected)
        fam=' :: '.join([branch,*key]) if key else branch+' :: all'
        p=[float(r[pcol]) for _,r in items];assert all(0<=v<=1 and math.isfinite(v) for v in p)
        for j,(i,r) in enumerate(items):
            source=r.get('_file',path);srcrows=read(source) if not isinstance(path,str) else rr
            sr=next(k for k,x in enumerate(srcrows,1) if all(r.get(c)==v for c,v in x.items())) if not isinstance(path,str) else i
            label=' | '.join(r[k] for k in ('outcome','term','exposure','test','comparison','model','tau','profile_a','profile_b') if k in r)
            ledger.append({**r,'family':fam,'branch':branch,'source':source,'source_row':sr,'label':label,'m':len(items),'p_raw':p[j],'p_for_adjustment':p[j],'input_column':pcol,'p_BH':adjust(p,'BH')[j],'p_holm':adjust(p,'holm')[j],'family_status':'harmonized_scope','display_role':role,'decision':decision,'original_method':'see_source'})

r='RIDRETH3_full_rebuild_20260828/results/tables/'
add(r+'tableS_gmm_dxa_pairwise_differences.csv','GMM_pairwise_across_outcomes',('analysis',),expected=6,decision='All three class contrasts across both DXA fat outcomes form one six-test family per classification analysis; global tests remain separate.')
b='bodycomp_extension_20261005/results/'
# Retain a clean four-outcome body-composition question, not the superseded regional conditioning model.
add(b+'key_conventional_effects_adjusted.csv','bodycomp_unconditioned8',select=lambda r:r['scenario']=='primary',expected=8,role='supporting_context',decision='Two conventional metrics across all four body-composition outcomes; regional conditional effects are a separate question, with corrected functional form.')
add(b+'key_fpc_increment_adjusted.csv','bodycomp_fPC_unconditioned4',select=lambda r:r['scenario']=='primary',expected=4,decision='fPC block increment across four body-composition outcomes; separate from conditional regional question.')
add(b+'total_fat_form_coefficients.csv','regional_corrected_CC4',select=lambda r:r['model']=='M2' and r['term'] in ('daily_mims_z','peak60_mims_z'),expected=4,decision='Daily and Peak-60 associations with logVAT and A/G conditional on nonlinear total fat and height; correct model-specific raw P.')
add([b+'corrected_condition_MI_coefficients_'+y+'.csv' for y in ('ag','logvat')],'regional_corrected_MI4',select=lambda r:r['model']=='M2' and r['term'] in ('daily_mims_z','peak60_mims_z'),expected=4,decision='Compatible imputation sensitivity to corrected regional CC4; approximate small-design inference retained.')
add(b+'total_fat_form_increment_tests.csv','regional_fPC_corrected_CC2',select=lambda r:r['scenario']=='total_fat_RCS_form_CC' and r['model']=='M4',expected=2,decision='fPC block increment for both corrected regional outcomes; obsolete MI rows excluded.')
add([b+'corrected_condition_MI_tests_'+y+'.csv' for y in ('ag','logvat')],'regional_fPC_corrected_MI2',select=lambda r:r['model']=='M4',expected=2,decision='Compatible MI fPC block increment for two regional outcomes; M2 block is a different question.')
add(b+'total_fat_form_nonlinearity.csv','regional_totalfat_form2',expected=2,decision='Nonlinearity of total fat adjustment for both regional outcomes; model diagnostic, not activity nonlinearity.')
f='fpc_mims_benchmark_20260929/delivery_final/results/'
add(f+'exposure_effects.csv','benchmark_exposure_all_models',('scenario',),select=lambda r:r.get('p_bh_exposure_exploratory','')!='',decision='Retain complete recorded cross-model exposure family; nested models are contextual conditional estimands, not independent replications.')
s='mims_shape_rcs_20261007/results/'
add(s+'shape_joint_tests.csv','shape_sensitivity2',('scenario',),select=lambda r:r['scenario']!='primary',expected=2,decision='Same shape-increment question in each sensitivity; do not treat sensitivity as a fresh independent discovery.')
add(s+'RCS_tests.csv','Daily_Peak_RCS_overall4',('scenario',),select=lambda r:r['test']=='overall' and r['scenario']!='shape_exploratory',expected=4,decision='Joint linear-plus-nonlinear association of each metric with two fat percentage outcomes; separate from curvature.')
add(s+'RCS_tests.csv','Daily_Peak_RCS_sensitivity_nonlinear4',('scenario',),select=lambda r:r['test']=='nonlinear' and r['scenario']=='wear_normalized',expected=4,decision='Curvature sensitivity by scenario. Main curvature conclusion uses cumulative12, not local4.')
add(s+'RCS_tests.csv','FMI_shape_RCS_single',('test',),select=lambda r:r['scenario']=='shape_exploratory',expected=1,decision='Recorded single shape spline for FMI per distinct overall/curvature estimand; exploratory sensitivity, BH equals raw P.')
add(s+'shape_MI_RCS_tests.csv','FMI_RCS_MI_single',('test',),expected=1,decision='Only one FMI activity spline tested per estimand in this MI output; BH=raw P, no artificial extra tests; sensitivity only.')

groups=defaultdict(list)
for z in ledger: groups[z['family']].append(z)
registry=[]
for family,rr in groups.items():
    p=[float(r['p_for_adjustment']) for r in rr]
    assert len(rr)==int(rr[0]['m'])
    bh=adjust(p,'BH');hm=adjust(p,'holm')
    for i,r in enumerate(rr):
        assert abs(float(r['p_BH'])-bh[i])<1e-10
        assert abs(float(r['p_holm'])-hm[i])<1e-10
        r['p_BH']=bh[i];r['p_holm']=hm[i]
        r['adjustment_timing']='Retrospective harmonization 2026-11-05 after results were known'
    registry.append({k:rr[0][k] for k in ('family','branch','m','family_status','display_role','decision')}|{'BH_below_005':sum(x<.05 for x in bh),'Holm_below_005':sum(x<.05 for x in hm),'source_files':' | '.join(dict.fromkeys(r['source'] for r in rr))})
write('ALL_RESULTS_HARMONIZED.csv',ledger)
write('FAMILY_REGISTRY.csv',registry)
cols=['outcome','scenario','model','term','tau','contrast','n','estimate','lower_95','upper_95','p_raw','p_BH','p_holm','family','m','source','source_row']
write('tables/Main_DPS12.csv',[r for r in ledger if r['branch']=='bridge_conditional' and r.get('scenario')=='primary'],cols)
write('tables/Bridge_sensitivity.csv',[r for r in ledger if r['branch'] in ('bridge_conditional','bridge_MI_conditional') and not(r['branch']=='bridge_conditional' and r.get('scenario')=='primary')],cols)
write('tables/FMI_quantiles.csv',[r for r in ledger if r['branch'].startswith('FMI_quantile')],cols)
write('tables/Corrected_regional.csv',[r for r in ledger if r['branch'].startswith('regional_')],cols)
write('tables/GMM_harmonized.csv',[r for r in ledger if r['branch']=='GMM_pairwise_across_outcomes'])
write('tables/Cycle_heterogeneity.csv',[r for r in ledger if r['branch']=='bridge_SHARE_cycle'],cols)
# All descriptive subset models: no post-hoc small family used to manufacture discoveries.
subset=[r for r in read('daily_peak_share_bridge_20261104/results/all_coefficients.csv') if r['scenario']=='primary' and r['term'] in ('D','P','S')]
for r in subset:r['interpretation']='Descriptive same-sample model trajectory; pointwise CI; use full DPS12 for conditional inferential claims.'
write('tables/Model_trajectories_descriptive.csv',subset)
cv=read('daily_peak_share_bridge_20261104/results/cv/increment_summary.csv');write('tables/CV_increments_descriptive.csv',cv)
write('tables/Core_context.csv',[r for r in ledger if r['branch'] in ('fPC_given_conventional','bodycomp_unconditioned8','Daily_Peak_RCS_cumulative12','fPC_benchmark_exploratory')],cols+['comparison','label'])
(OUT/'SOURCE_HASHES.json').write_text(json.dumps(sources,indent=2,ensure_ascii=False),encoding='utf8')
summary={'families':len(groups),'test_records':len(ledger),'note':'Overlapping historical scopes are tagged, not independent discoveries. No model refitting.','source_count':len(sources),'original_rows':len(old),'added_records':len(ledger)-len(old),'source_hashes_unchanged':all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in sources.items())}
(OUT/'BUILD_AUDIT.json').write_text(json.dumps(summary,indent=2),encoding='utf8');print(json.dumps(summary))
