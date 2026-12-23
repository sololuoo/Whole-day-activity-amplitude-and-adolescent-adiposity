"""Regenerate the scientific tables, figures and supplements from aggregate results."""
import argparse
from pathlib import Path
import subprocess
import sys

import fitz

from replay_aggregates import replay, PAPER

ROOT = Path(__file__).resolve().parent


def save_main_figure(source, dest, index):
    """Preserve all vector objects while omitting workstation and creation metadata."""
    with fitz.open(source) as document:
        document.set_metadata({"title": f"Figure {index}"})
        document.del_xml_metadata()
        document.save(dest, garbage=4, deflate=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--data-root', type=Path, default=ROOT/'aggregate')
    for name in ('font-regular','font-bold','font-latin','font-latin-bold'):
        parser.add_argument('--'+name)
    args=parser.parse_args()
    out=args.out.resolve()
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f'Select an empty output directory: {out}')
    checked=replay(args.data_root.resolve(),out/'aggregate_checked')
    vectors=checked/PAPER/'figures'
    upload=out/'upload'
    upload.mkdir(parents=True,exist_ok=True)
    def run(script,*arguments):
        subprocess.run([sys.executable,str(ROOT/script),*map(str,arguments)],check=True)
    font=[]
    for key in ('font_regular','font_bold','font_latin','font_latin_bold'):
        if getattr(args,key):
            font.extend(['--'+key.replace('_','-'),getattr(args,key)])
    run('figures/build_additional_file1.py','--figure-dir',vectors,'--output-dir',out,*font)
    run('tables/build_workbook.py','--data-root',checked,'--output',upload/'Additional_file_2.xlsx','--qa-dir',out/'qa/tables')
    run('reporting/build_main_tables.py','--data-root',checked,'--out',out/'main_tables')
    for i in (1,2,3):
        save_main_figure(vectors/f'Figure_{i}.pdf',upload/f'Figure_{i}.pdf',i)
    print('Tables, figures and supplements saved in',out)

if __name__=='__main__':
    main()

