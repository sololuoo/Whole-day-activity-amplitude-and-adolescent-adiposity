"""Overlay reviewed aggregate CSVs into an audited publication-data whitelist.

--base/frozen_manifest.json is mandatory. Only its reviewed payload paths can be
published; scripts/JSON are copied unchanged and only approved CSV paths can be
overlaid. No recursive scan of private results and no participant/RDS export.
"""
from pathlib import Path
import argparse,csv,hashlib,json,shutil,tempfile

FORBIDDEN={'seqn','participant_id','subject_id','person_id','ridageyr','wtmec4yr','sdmvpsu','sdmvstra'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def public_csv(p):
 try:
  with p.open(encoding='utf-8-sig',newline='') as f:h=next(csv.reader(f))
 except (UnicodeDecodeError,StopIteration):return False
 return not FORBIDDEN.intersection(x.strip().lower() for x in h)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',required=True);ap.add_argument('--out',required=True);ap.add_argument('--base','--baseline',dest='baseline',required=True);ap.add_argument('--bridge-root');ap.add_argument('--history','--history-root',dest='history_root');ap.add_argument('--table1','--table1-root',dest='table1_root');a=ap.parse_args()
 out=Path(a.out).resolve()
 if out.exists():raise FileExistsError('Create a new aggregate output directory')
 out.parent.mkdir(parents=True,exist_ok=True)
 with tempfile.TemporaryDirectory(prefix='.aggregate-',dir=out.parent) as temporary:
  staging=Path(temporary)/'payload'
  export(a,staging)
  staging.rename(out)
 print(json.dumps({'out':str(out),'participant_data_exported':False}))

def export(a,out):
 run=Path(a.run).resolve();plan=json.loads((run/'execution_plan.json').read_text());status=json.loads((run/'stage_status.json').read_text())
 base=Path(a.baseline).resolve();whitelist=json.loads((base/'frozen_manifest.json').read_text(encoding='utf-8-sig'))
 allowed=[r['file'] for r in whitelist]
 if len(allowed)!=len(set(allowed)):raise ValueError('Duplicate approved payload path')
 for r in whitelist:
  p=base/r['file']
  if not p.resolve().is_relative_to(base) or not p.is_file() or sha(p)!=r['sha256']:raise ValueError('Baseline path/hash mismatch: '+r['file'])
 out.mkdir(parents=True);records={}
 roots={k:Path(v) for k,v in plan['roots'].items()};reuse=set(plan['reuse_branches'])
 mappings=[]
 for key,folder in {'benchmark':'fpc_mims_benchmark_20260929','body':'bodycomp_extension_20261005','shape':'mims_shape_rcs_20261007','quantile':'mims_fmi_quantile_20261007','bridge':'daily_peak_share_bridge_20261104'}.items():
  src=Path(a.bridge_root) if key=='bridge' and a.bridge_root else roots[key]
  scope='REUSED_FROZEN' if key in reuse and not (key=='bridge' and a.bridge_root) else 'NEW_RUN_AGGREGATE'
  mappings.append((folder+'/results/',src/'results',scope))
  if key=='benchmark':mappings.append((folder+'/delivery_final/results/',src/'results',scope))
 core=roots['core'];scope='REUSED_FROZEN' if 'core' in reuse else 'NEW_RUN_AGGREGATE'
 mappings.extend([('RIDRETH3_full_rebuild_20260828/results/',core/'results',scope),('RIDRETH3_full_rebuild_20260828/evidence/results/',core/'results',scope)])
 if a.history_root:mappings.append(('question_led_successor_v1/P2/',Path(a.history_root)/'question_led_successor_v1/P2','HISTORY_REPLAY_AGGREGATE'))
 if a.table1_root:mappings.append(('IJBNPA_reconstruction_20261106/table1/',Path(a.table1_root),'NEW_TABLE1_AGGREGATE'))
 def header(p):
  with p.open(encoding='utf-8-sig',newline='') as f:return next(csv.reader(f))
 output_manifest=[]
 for r in whitelist:
  rel=r['file'];original=base/rel;source=original;scope='CARRIED_FORWARD_PUBLIC_AGGREGATE';candidate_path=None
  if original.suffix.lower()=='.csv':
   for prefix,src,kind in mappings:
    if rel.startswith(prefix):
     candidate_path=src/rel[len(prefix):]
     if candidate_path.is_file():source=candidate_path;scope=kind
     break
   if plan.get('mode')=='from-raw' and source==original:
    if rel.startswith(('BH_harmonized_integration_20261105/','multiplicity_review_20261104/')):scope='PENDING_BH_RECALCULATION'
    else:raise FileNotFoundError('from-raw cannot substitute a frozen source CSV: '+rel)
   if not public_csv(source):raise ValueError('Identifier-bearing data forbidden at approved path: '+rel)
   fields=header(original);incoming=header(source)
   if len(set(fields))!=len(fields) or sorted(incoming)!=sorted(fields):
    raise ValueError('CSV schema differs from approved publication path: '+rel)
  dest=out/rel;dest.parent.mkdir(parents=True,exist_ok=True)
  reordered=original.suffix.lower()=='.csv' and incoming!=fields
  if reordered:
   with source.open(encoding='utf-8-sig',newline='') as src,dest.open('w',encoding='utf-8',newline='') as dst:
    writer=csv.DictWriter(dst,fieldnames=fields,lineterminator='\n')
    writer.writeheader();writer.writerows(csv.DictReader(src))
  else:shutil.copyfile(source,dest)
  records[rel]={'path':rel,'source':str(source),'source_sha256':sha(source),'sha256':sha(dest),'published_sha256':r['sha256'],'columns_reordered':reordered,'scope':scope,'missing_new_source':str(candidate_path) if candidate_path and not candidate_path.is_file() else None}
  output_manifest.append({**r,'sha256':sha(dest),'original_sha256':r.get('original_sha256',r['sha256']),'scope':scope})
 (out/'frozen_manifest.json').write_text(json.dumps(output_manifest,indent=2))
 report={'files':len(records),'approved_payload_files':len(allowed),'sources':list(records.values()),'participant_data_exported':False,'source_stage_status':status,'history_supplied':bool(a.history_root),'table1_supplied':bool(a.table1_root)}
 if a.history_root and (Path(a.history_root)/'history_execution.json').is_file():report['history_execution']=json.loads((Path(a.history_root)/'history_execution.json').read_text(encoding='utf-8-sig'))
 (out/'AGGREGATE_OVERLAY_MANIFEST.json').write_text(json.dumps(report,indent=2))

if __name__=='__main__':main()
