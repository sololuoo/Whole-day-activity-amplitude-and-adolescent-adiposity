"""Reproduce the published analyses from public XPT files, verified checkpoints, or aggregate results."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent

def run(cmd):
    subprocess.run(list(map(str,cmd)),check=True)

def history_directory(work, resume):
    primary=work/'publication_history'
    attempts=[primary,*sorted(work.glob('publication_history_retry_*'))]
    if resume:
        for path in reversed(attempts):
            receipt=path/'aggregate/history_execution.json'
            if not receipt.is_file():
                continue
            results=path/'aggregate/question_led_successor_v1/P2'
            names=('tests_all_families.csv','historical_84pair_multiplicity_ledger.csv')
            hashes=json.loads(receipt.read_text(encoding='utf-8-sig'))['output_sha256']
            if all((results/name).is_file() and hashlib.sha256((results/name).read_bytes()).hexdigest()==hashes.get(name) for name in names):
                return path,True
        if primary.exists():
            i=1
            while (work/f'publication_history_retry_{i:04d}').exists():i+=1
            return work/f'publication_history_retry_{i:04d}',False
    return primary,False

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['from-raw','resume-frozen','render'])
    parser.add_argument('--config',type=Path)
    parser.add_argument('--out',type=Path,required=True,help='New publication output directory')
    parser.add_argument('--data-root',type=Path,default=ROOT/'aggregate')
    parser.add_argument('--font-regular');parser.add_argument('--font-bold')
    parser.add_argument('--font-latin');parser.add_argument('--font-latin-bold')
    parser.add_argument('--resume',action='store_true',help='Resume completed model stages in the specified run directory')
    a=parser.parse_args()
    dest=a.out.resolve(); data=a.data_root.resolve(); font_args=[]
    for k in ('font_regular','font_bold','font_latin','font_latin_bold'):
        if getattr(a,k):font_args.extend(['--'+k.replace('_','-'),getattr(a,k)])
    if a.mode!='render':
        if not a.config: parser.error('The two analysis modes require --config')
        config=json.loads(a.config.read_text(encoding='utf-8-sig'))
        work=Path(config['run_root']).expanduser().resolve()
        py=config.get('python',sys.executable);rs=config.get('Rscript','Rscript')
        run([sys.executable,ROOT/'analysis/run_analysis.py',a.mode,'--config',a.config,*(['--resume'] if a.resume else [])])
        plan=json.loads((work/'execution_plan.json').read_text());core=Path(plan['roots']['core'])
        inputs=config.get('history',{}) if a.mode=='resume-frozen' else {}
        history,history_verified=history_directory(work,a.resume)
        hargs=[]
        for key,option in (('feature_checkpoint','--checkpoint'),('candidate_ledger','--reuse-candidate-ledger')):
            if inputs.get(key):hargs.extend([option,inputs[key]])
        history_results=history/'aggregate'
        if not history_verified:
            run([py,ROOT/'history/rebuild_history.py','--core',core,'--work',history,*hargs])
        t1=work/'publication_table1'
        bridge=Path(plan['roots']['bridge'])
        if not (a.resume and (t1/'TABLE1_COMPLETE.json').is_file()):
            with tempfile.TemporaryDirectory(prefix='.table1-',dir=work) as tmp:
                prepared=Path(tmp)/'table1'
                run([rs,ROOT/'reporting/table1_from_frame.R',bridge/'private_derived/frame.rds',prepared])
                prepared.rename(t1)
        overlay=work/'publication_aggregate'
        if not (a.resume and (overlay/'AGGREGATE_OVERLAY_MANIFEST.json').is_file()):
            run([py,ROOT/'analysis/export_overlay.py','--run',work,'--base',data,'--history',history_results,'--table1',t1,'--out',overlay])
        data=overlay
    run([sys.executable,ROOT/'render.py','--data-root',data,'--out',dest,*font_args])
if __name__=='__main__': main()
