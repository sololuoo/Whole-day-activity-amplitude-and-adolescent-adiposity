"""Compare reviewed aggregate CSV snapshots without fitting or choosing models.

The default tolerance is the original benchmark replication_tolerance. This is
a numerical reproduction diagnostic, not a scientific significance threshold.
Only CSV paths from the reference frozen_manifest.json are opened.
"""
from pathlib import Path
import argparse,csv,json,math,hashlib

MISSING={'','NA','NaN','nan','null','None'}
def number(s):
 try:return float(s)
 except (TypeError,ValueError):return None

def compare(reference,candidate,tolerance=1e-8):
 manifest=json.loads((reference/'frozen_manifest.json').read_text())
 records=[]
 for entry in manifest:
  rel=Path(entry['file'])
  if rel.is_absolute() or '..' in rel.parts:raise ValueError('Unsafe manifest path')
  if rel.suffix.lower()!='.csv':continue
  p,q=reference/rel,candidate/rel
  if hashlib.sha256(p.read_bytes()).hexdigest()!=entry['sha256']:raise ValueError('Reference hash mismatch: '+str(rel))
  z={'file':rel.as_posix(),'status':'REPRODUCED','tolerance':tolerance,'numeric_cells':0,'max_absolute_difference':0.0,'numeric_cells_outside_tolerance':0,'text_differences':0,'missingness_differences':0}
  if not q.exists():z['status']='MISSING_CANDIDATE';records.append(z);continue
  with p.open(encoding='utf-8-sig',newline='') as f:r1=csv.DictReader(f);h1=r1.fieldnames;a=list(r1)
  with q.open(encoding='utf-8-sig',newline='') as f:r2=csv.DictReader(f);h2=r2.fieldnames;b=list(r2)
  z.update(reference_rows=len(a),candidate_rows=len(b))
  if set(h1 or [])!=set(h2 or []) or len(a)!=len(b):z['status']='SCHEMA_OR_ROW_COUNT_DIFFERS';records.append(z);continue
  # Row order is part of the exported schema. Report differences rather than
  # inventing an outcome-dependent matching rule or silently aligning records.
  for x,y in zip(a,b):
   for k in h1:
    u,v=x[k],y[k]
    if u in MISSING or v in MISSING:
     z['missingness_differences']+=int((u in MISSING)!=(v in MISSING));continue
    un,vn=number(u),number(v)
    if un is None or vn is None:z['text_differences']+=int(u!=v);continue
    z['numeric_cells']+=1
    if not math.isfinite(un) or not math.isfinite(vn):
     z['numeric_cells_outside_tolerance']+=int(un!=vn);continue
    d=abs(un-vn);z['max_absolute_difference']=max(z['max_absolute_difference'],d)
    z['numeric_cells_outside_tolerance']+=int(d>tolerance)
  if any(z[k] for k in ['numeric_cells_outside_tolerance','text_differences','missingness_differences']):z['status']='REVIEW_DIFFERENCES'
  records.append(z)
 return {'scope':'reviewed aggregate CSV numerical reproduction; no participant input; no model fitting','tolerance_source':'original benchmark replication_tolerance (1e-8 unless explicitly supplied)','tolerance':tolerance,'row_alignment':'preserved exported row order; no automatic reordering','files':records,'status':'REPRODUCED' if all(x['status']=='REPRODUCED' for x in records) else 'REVIEW_DIFFERENCES'}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--reference',required=True);ap.add_argument('--candidate',required=True);ap.add_argument('--out',required=True);ap.add_argument('--tolerance',type=float,default=1e-8);a=ap.parse_args()
 report=compare(Path(a.reference).resolve(),Path(a.candidate).resolve(),a.tolerance)
 output=Path(a.out).resolve();output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(report,indent=2))
 print(json.dumps({'status':report['status'],'files':len(report['files']),'report':str(output)}))
if __name__=='__main__':main()
