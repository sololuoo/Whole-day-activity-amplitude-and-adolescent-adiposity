"""Run original core scientific stages 0--14, excluding obsolete manuscript assembly.

The preserved full shell script remains an audit artifact. This computational
entry selects its original run_r/run_py statements through script 70 inclusive,
retains their order/parameters, and records each execution. It does not call the
old JSHS manuscript, font-audit virtualenv, or Word-template pipeline.
"""
from pathlib import Path
import argparse,csv,json,os,re,shlex,shutil,subprocess,sys,datetime

def verify_raw_reference(root):
 """Compare the newly measured raw bytes, never rebind raw fingerprints."""
 reference=Path(__file__).with_name('raw_input_reference_sha256.json')
 expected={x['file']:x['sha256'] for x in json.loads(reference.read_text())}
 with (root/'metadata/raw_file_manifest_sha256.csv').open(newline='') as f:
  actual={x['file']:x['sha256'] for x in csv.DictReader(f)}
 missing=sorted(set(expected)-set(actual))
 mismatch=[k for k in expected if k in actual and expected[k]!=actual[k]]
 report={'scope':'original public raw XPT byte identity; independent of generated object serialization','reference_files':len(expected),'verified':len(expected)-len(missing)-len(mismatch),'missing':missing,'mismatch':mismatch,'status':'PASS' if not missing and not mismatch else 'FAIL','reference_file':reference.name}
 (root/'metadata/raw_reference_validation.json').write_text(json.dumps(report,indent=2))
 if missing or mismatch:raise ValueError('Original raw XPT fingerprint mismatch: '+str(missing+mismatch))
 return report

def core_commands(root,rscript,python):
 original=(root/'scripts/run_full_rebuild.sh').read_text();commands=[]
 for typ,script,rest in re.findall(r'^run_(r|py)\s+(\S+)([^\n]*)',original,re.M):
  extra=[v.replace('${stage12_run_id}','portable_rebuild').replace('$stage12_run_id','portable_rebuild') for v in shlex.split(rest)]
  stage_id=script+('__'+'_'.join(extra) if extra else '')
  commands.append((stage_id,script,[rscript if typ=='r' else python,str(root/'scripts'/script),str(root)]+extra))
  if script=='70_report_secondary_outcomes.R':break
 if not commands or commands[-1][1]!='70_report_secondary_outcomes.R':raise ValueError('Missing explicit scientific endpoint')
 ids=[x[0] for x in commands]
 if len(ids)!=len(set(ids)):raise ValueError('Nonunique computational stage identifiers')
 return commands

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--core',required=True);ap.add_argument('--Rscript',default='Rscript');ap.add_argument('--python',default=sys.executable);ap.add_argument('--through');ap.add_argument('--resume',action='store_true');ap.add_argument('--plan',action='store_true');a=ap.parse_args()
 root=Path(a.core).resolve();commands=core_commands(root,a.Rscript,a.python)
 if a.plan:print(json.dumps([{'stage_id':i,'script':s,'command':c} for i,s,c in commands],indent=2));return
 meta=root/'metadata';meta.mkdir(exist_ok=True)
 # Original stage01 finalizer requires this environment record.
 conda=shutil.which('conda')
 if not conda:raise RuntimeError('Activate the declared Conda analysis environment before the raw core run')
 with (meta/'hum_Database.explicit.txt').open('w') as f:subprocess.run([conda,'list','--explicit'],stdout=f,check=True)
 if not (root/'.git').exists():
  subprocess.run(['git','init','-q',str(root)],check=True)
  subprocess.run(['git','-C',str(root),'add','scripts','config','renv.lock'],check=True)
  subprocess.run(['git','-C',str(root),'-c','user.name=Reproducibility snapshot','-c','user.email=reproducibility@local.invalid','commit','-qm','Preserved computational source snapshot'],check=True)
 status_path=meta/'portable_core_status.json';status=json.loads(status_path.read_text()) if a.resume and status_path.exists() else {'scope':'scientific stages through 70, original scientific rules unchanged','stages':{}}
 logdir=root/'logs/portable_core';logdir.mkdir(parents=True,exist_ok=True)
 for test_name,cmd in [('original_python_tests',[a.python,'-m','unittest','discover','-s','tests','-p','test_*.py','-v']),('original_RIDRETH3_contract',[a.Rscript,'tests/test_ridreth3_contract.R',str(root)])]:
  if status.get('tests',{}).get(test_name)=='PASS':continue
  with (logdir/(test_name+'.log')).open('a') as out:subprocess.run(cmd,cwd=root,stdout=out,stderr=subprocess.STDOUT,check=True)
  status.setdefault('tests',{})[test_name]='PASS';status_path.write_text(json.dumps(status,indent=2))
 for stage_id,script,cmd in commands:
  if status['stages'].get(stage_id,{}).get('status')=='EXECUTED_PASS':
   if script=='01_raw_data_audit.R':verify_raw_reference(root)
   if a.through and script.startswith(a.through):break
   continue
  try:
   with (logdir/(stage_id+'.log')).open('a') as out:subprocess.run(cmd,cwd=root,stdout=out,stderr=subprocess.STDOUT,check=True)
   if script=='01_raw_data_audit.R':verify_raw_reference(root)
   status['stages'][stage_id]={'status':'EXECUTED_PASS','script':script,'command':cmd}
  except Exception as e:
   status['stages'][stage_id]={'status':'FAILED','script':script,'command':cmd,'error':str(e)};status_path.write_text(json.dumps(status,indent=2));raise
  status_path.write_text(json.dumps(status,indent=2))
  if a.through and script.startswith(a.through):break
 if not a.through:subprocess.run([a.Rscript,str(Path(__file__).with_name('export_core_figure_sources.R')),str(root)],cwd=root,check=True)
 print(json.dumps({'scope':a.through or 'all_core_scientific_stages','status':'REQUESTED_STAGES_COMPLETE','records':len(status['stages'])}))

if __name__=='__main__':main()
