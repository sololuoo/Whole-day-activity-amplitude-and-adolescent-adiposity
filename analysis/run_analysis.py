"""Portable analysis DAG. from-raw never substitutes private frozen inputs.

Use --plan to inspect without executing. resume-frozen explicitly records reused
branches. Historical candidate analyses and BH assembly have separate entrypoints.
No original server result directory is used as a writable working directory.
"""
from pathlib import Path
import argparse,datetime,hashlib,json,os,shutil,subprocess,sys

HERE=Path(__file__).resolve().parent
NAMES={'core':'core','benchmark':'fpc_mims_benchmark_20260929','body':'bodycomp_extension_20261005','shape':'mims_shape_rcs_20261007','quantile':'mims_fmi_quantile_20261007','bridge':'daily_peak_share_bridge_20261104'}
OLD={'core':'@CORE_STAGE@',**{k:'@STAGE_ROOT@/'+v for k,v in NAMES.items() if k!='core'}}
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()

def main():
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['from-raw','resume-frozen']);ap.add_argument('--config',required=True);ap.add_argument('--plan',action='store_true');ap.add_argument('--prepare-only',action='store_true');ap.add_argument('--through');ap.add_argument('--resume',action='store_true');a=ap.parse_args()
 c=json.loads(Path(a.config).read_text(encoding='utf-8-sig'));work=Path(c['run_root']).expanduser().resolve()
 if work==Path('/') or len(work.parts)<4:raise ValueError('Choose a dedicated absolute run directory')
 reuse=set(c.get('reuse_branches',[])) if a.mode=='resume-frozen' else set()
 if a.mode=='from-raw' and c.get('reuse_branches'):raise ValueError('from-raw prohibits frozen branch substitution')
 roots={k:Path(c['frozen_roots'][k]).expanduser().resolve() if k in reuse else work/'stages'/v for k,v in NAMES.items()}
 share=Path(c['frozen_roots']['share']).expanduser().resolve() if 'share' in reuse else work/'stages/share'
 share_frame=share if share.is_file() else share/'private_derived/share_model_frame.rds'
 if share.is_file():share=share.parent
 for k in reuse:
  target=share if k=='share' else roots[k]
  if not target.exists():raise FileNotFoundError('Missing explicitly requested frozen branch: '+k)
 for k in NAMES:
  if k not in reuse and roots[k] in [Path(p).resolve() for p in c.get('frozen_roots',{}).values()]:raise ValueError('Output collides with frozen branch')
 raw=Path(c['raw_root']).expanduser().resolve();py=c.get('python',sys.executable);rs=c.get('Rscript','Rscript')
 cmds=[]
 def add(name,branch,commands,required=()):cmds.append({'name':name,'branch':branch,'commands':commands,'required':[str(x) for x in required]})
 add('core_full_rebuild','core',[[py,str(HERE/'run_core_compute.py'),'--core',str(roots['core']),'--Rscript',rs,'--python',py]+(['--resume'] if a.resume else [])], [roots['core']/'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds'])
 add('benchmark','benchmark',[[py,'-m','unittest','test_metrics'],[rs,'test_models.R'],[py,'metrics.py','config.json'],[rs,'preflight.R','config.json'],[rs,'analyze.R','config.json'],[rs,'diagnostic_plots.R'],[rs,'validate_outputs.R','config.json']], [roots['benchmark']/'private_derived/benchmark_model_objects.rds'])
 add('body_A','body',[[rs,'tests.R'],[rs,'test_join_reference.R'],[rs,'analysis.R','A']], [roots['body']/'private_derived/stageA.rds'])
 add('body_B','body',[[rs,'analysis.R','B']], [roots['body']/'private_derived/stageB.rds'])
 add('body_sensitivity_A','body',[[rs,'sensitivity_curves.R','A']])
 add('body_sensitivity_B','body',[[rs,'sensitivity_curves.R','B']])
 add('body_metadata','body',[[rs,str(HERE/'export_body_aggregates.R'),str(roots['benchmark']/'benchmark_utils.R')]], [roots['body']/'results/nonlinearity_adjusted.csv'])
 add('body_regional_corrected','body',[[rs,'conditional_form.R'],[rs,'conditional_form_mi.R'],[rs,'conditional_compatible_mi.R','logvat'],[rs,'conditional_compatible_mi.R','ag']])
 add('body_validation','body',[[rs,str(HERE/'validate_body_science.R')]], [roots['body']/('results/FINAL_VALIDATION.json' if 'body' in reuse else 'results/PORTABLE_SCIENTIFIC_VALIDATION.json')])
 add('shape_metrics','shape',[[py,'-m','unittest','test_shape'],[py,'shape_metrics.py']], [roots['shape']/'results/TECHNICAL_COMPLETE.json'])
 add('shape_models','shape',[[rs,'test_R_review.R'],[rs,'analysis.R']])
 add('shape_MI','shape',[[rs,'shape_mi.R']], [roots['shape']/'private_derived/shape_MI_fmi.rds'])
 add('quantile_primary','quantile',[[rs,'run_tests.R'],[rs,'analysis.R']])
 add('quantile_MI','quantile',[[rs,'mi_analysis.R'],[rs,'run_MI_tests.R']], [roots['quantile']/'results/MI_quantile_heterogeneity.csv'])
 add('share_minutes','share',[[py,str(HERE/'rebuild_share30.py'),'--core',str(roots['core']),'--kernel',str(HERE/'vendor/discovery/scripts/14_feature_kernels.py'),'--out',str(share/'private_derived')],[rs,str(HERE/'build_share_frame.R'),str(roots['core']),str(share/'private_derived/share30_person.csv'),str(share_frame)]], [share_frame])
 add('bridge_primary','bridge',[[rs,'analysis.R'],[rs,'independent_verify.R']], [roots['bridge']/'private_derived/frame.rds'])
 add('bridge_MI','bridge',[[rs,'mi.R'],[rs,'verify_mi.R']])
 add('bridge_CV','bridge',[[rs,'cv.R'],[rs,'verify_cv_oof.R']])
 add('bridge_interpretation','bridge',[[rs,'interpretive_diagnostics.R'],[rs,'mi_metadata.R']])
 if a.through:
  selected=[x['name'] for x in cmds]
  if a.through not in selected:raise ValueError('Unknown stage: '+a.through)
  cmds=cmds[:selected.index(a.through)+1]
 plan={'mode':a.mode,'run_root':str(work),'raw_root':str(raw),'roots':{k:str(v) for k,v in roots.items()},'share_root':str(share),'reuse_branches':sorted(reuse),'stages':cmds,'history_entry':'history/rebuild_history.py (separate preserved candidate-analysis DAG)','BH_entry':'replay_aggregates.py --data-root <reviewed overlay> --out <new report root>'}
 if a.plan:print(json.dumps(plan,indent=2));return
 if (work/'stage_status.json').exists() and not a.resume:raise FileExistsError('Run already exists; use --resume only to continue this run')
 work.mkdir(parents=True,exist_ok=True);(work/'logs').mkdir(exist_ok=True)
 state=json.loads((work/'stage_status.json').read_text()) if a.resume and (work/'stage_status.json').exists() else {'started':now(),'mode':a.mode,'stages':{},'new_statistical_thresholds':False}
 state['requested_stages_complete']=False;state.pop('finished',None)
 (work/'execution_plan.json').write_text(json.dumps(plan,indent=2));(work/'parameters.json').write_text(json.dumps(c,indent=2))
 replacements={old:roots[k].as_posix() for k,old in OLD.items()}
 replacements['@PYTHON_EXECUTABLE@']=Path(shutil.which(py) or py).resolve().as_posix()
 replacements['@XPT_ROOT@']=raw.as_posix()
 replacements['@SHARE30_FRAME@']=share_frame.as_posix()
 adaptations=[]
 for key,folder in NAMES.items():
  if key in reuse:continue
  target=roots[key];source=HERE/'vendor'/folder
  if not source.is_dir():raise FileNotFoundError(source)
  target.mkdir(parents=True,exist_ok=True)
  for f in source.rglob('*'):
   if not f.is_file():continue
   dst=target/f.relative_to(source)
   if dst.exists() and a.resume:continue
   if 'stage14_cdc_reference' in f.parts:
    dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,dst)
    adaptations.append({'source':str(f.relative_to(HERE)),'source_sha256':digest(f),'staged':str(dst.relative_to(work)),'staged_sha256':digest(dst),'public_reference_bytes_preserved':True})
    continue
   text=f.read_text(encoding='utf-8-sig')
   for old,new in sorted(replacements.items(),key=lambda z:-len(z[0])):text=text.replace(old,new)
   if f.name=='run_full_rebuild.sh':text=text.replace('audit_python="$project_root/.venv-figure-audit/bin/python"','audit_python="'+str(Path(shutil.which(py) or py).resolve())+'"')
   dst.parent.mkdir(parents=True,exist_ok=True);dst.write_text(text,encoding='utf8',newline='\n')
   adaptations.append({'source':str(f.relative_to(HERE)),'source_sha256':digest(f),'staged':str(dst.relative_to(work)),'staged_sha256':digest(dst)})
  for sub in ['metadata','results','results/qc','data_derived','figures','logs']:(target/sub).mkdir(parents=True,exist_ok=True)
  cfg=target/'config.json'
  if cfg.exists():
   z=json.loads(cfg.read_text());z['source_root']=str(roots['core']);z['run_root']=str(target);cfg.write_text(json.dumps(z,indent=2))
 (work/'source_adaptations.json').write_text(json.dumps(adaptations,indent=2))
 if 'share' not in reuse:share.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();threads=str(min(int(c.get('threads',2)),32))
 for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[k]=threads
 if c.get('extra_r_library'):env['R_LIBS_USER']=c['extra_r_library']
 def save(): (work/'stage_status.json').write_text(json.dumps(state,indent=2))
 if a.prepare_only:
  state['status']='PREPARED_NOT_EXECUTED';save();print(json.dumps({'status':'PREPARED_NOT_EXECUTED','root':str(work)}));return
 def refresh_generated_references(branch,cwd):
  if a.mode!='from-raw' or branch=='core':return
  if branch=='body':
   raw_refs=json.loads((HERE/'raw_regional_reference_sha256.json').read_text())
   raw_current={x['file']:digest(raw/x['file']) for x in raw_refs}
   raw_bad=[x['file'] for x in raw_refs if raw_current[x['file']]!=x['sha256']]
   (work/'regional_raw_reference_validation.json').write_text(json.dumps({'scope':'public raw DXXAG byte identity; never rebound','status':'FAIL' if raw_bad else 'PASS','current':raw_current,'mismatch':raw_bad},indent=2))
   if raw_bad:raise ValueError('Regional raw XPT fingerprint mismatch: '+str(raw_bad))
  record_path=work/'generated_input_reference_rebindings.json'
  records=json.loads(record_path.read_text()) if record_path.exists() else []
  cfg=cwd/'config.json'
  if cfg.exists():
   z=json.loads(cfg.read_text());historic=z.get('historical_expected_hashes',dict(z.get('expected_hashes',{})))
   current={rel:digest(roots['core']/rel) for rel in historic}
   z['historical_expected_hashes']=historic;z['expected_hashes']=current;z['hash_authority']='current from-raw derived bytes; original fingerprints retained separately'
   cfg.write_text(json.dumps(z,indent=2));records.append({'branch':branch,'kind':'derived_configuration','historical':historic,'current':current})
  fp=roots['core']/'data_derived/stage4_exposure/fpca_scores.csv'
  historical_fp='3d277a686b57407f9c0eef5911efc06a4875a4841413929daf9ec2ff36140524'
  if fp.exists():
   current_fp=digest(fp)
   for p in cwd.glob('*'):
    if p.suffix not in ['.R','.py']:continue
    txt=p.read_text(encoding='utf8')
    if historical_fp in txt and historical_fp!=current_fp:
     p.write_text(txt.replace(historical_fp,current_fp),encoding='utf8',newline='\n')
     records.append({'branch':branch,'kind':'generated_fpc_reference','file':str(p),'historical':historical_fp,'current':current_fp,'staged_code_sha256':digest(p),'scope':'byte-integrity reference only; model/domain/numeric checks unchanged'})
  record_path.write_text(json.dumps(records,indent=2))
 for st in cmds:
  name=st['name'];branch=st['branch'];cwd=share if branch=='share' else roots[branch]
  if state['stages'].get(name,{}).get('status')=='EXECUTED_PASS':continue
  if branch in reuse:
   missing=[p for p in st['required'] if not Path(p).exists()]
   state['stages'][name]={'status':'REUSED_FROZEN' if not missing else 'MISSING_FROZEN_INPUT','root':str(cwd),'missing':missing,'scope':'not newly refitted','checked':now()};save()
   if missing:raise FileNotFoundError(str(missing))
   continue
  log=work/'logs'/f'{name}.log';state['stages'][name]={'status':'RUNNING','started':now(),'log':str(log)};save()
  try:
   refresh_generated_references(branch,cwd)
   with log.open('a',encoding='utf8') as out:
    for cmd in st['commands']:
     out.write('\nCOMMAND '+json.dumps(cmd)+'\n');out.flush();subprocess.run(cmd,cwd=cwd,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
   for p in st['required']:
    if not Path(p).is_file():raise FileNotFoundError(p)
   if name=='quantile_MI':
    authority=cwd/'results/MI_scale_corrected';authority.mkdir(exist_ok=True)
    for fn in ['MI_quantile_coefficients.csv','MI_quantile_heterogeneity.csv']:
     shutil.copyfile(cwd/'results'/fn,authority/fn)
    (authority/'AUTHORITY.json').write_text(json.dumps({'source':'fresh mi_analysis.R uses correct 1/(B-1) scaling','historical_repair_executed':False}))
   state['stages'][name].update(status='EXECUTED_PASS',finished=now(),outputs=[{'path':p,'sha256':digest(p)} for p in st['required']]);save()
  except Exception as e:
   state['stages'][name].update(status='FAILED',finished=now(),error=str(e));save();raise
 mappings={NAMES[k]+'/results':str(roots[k]/'results') for k in ['benchmark','body','shape','quantile','bridge']}
 mappings['RIDRETH3_full_rebuild_20260828/results']=str(roots['core']/'results')
 (work/'aggregate_output_map.json').write_text(json.dumps(mappings,indent=2))
 state['finished']=now();state['requested_stages_complete']=True;save();print(json.dumps({'status':'REQUESTED_STAGES_COMPLETE','stage_status':str(work/'stage_status.json')}))

if __name__=='__main__':main()
