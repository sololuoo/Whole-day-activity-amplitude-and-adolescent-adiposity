"""Non-rendering source/PDF audits; overlays are QA only, never scientific figures."""
import json, pathlib, subprocess, sys, fitz
root=pathlib.Path(__file__).resolve().parent
qa=root/'figure_qa'; qa.mkdir(exist_ok=True)
reports=[]
for pdf in sorted((root/'figures').glob('*.pdf')):
    if '.collision' in pdf.name: continue
    glyph=subprocess.run([sys.executable,str(root/'audit_pdf_text.py'),str(pdf),'--min-pt','7','--json'],capture_output=True,text=True)
    (qa/(pdf.stem+'.fonts.json')).write_text(glyph.stdout+glyph.stderr,encoding='utf8')
    coll=subprocess.run([sys.executable,str(root/'audit_figure_collisions.py'),str(pdf),'--json-out',str(qa/(pdf.stem+'.collision.json')),'--overlay-pdf',str(qa/(pdf.stem+'.collision.pdf'))],capture_output=True,text=True)
    (qa/(pdf.stem+'.collision.log')).write_text(coll.stdout+coll.stderr,encoding='utf8')
    # R uses nominal Tf=1 and scales glyphs with Tm. A Tf-only audit therefore
    # reports false 1pt text. Check effective rendered sizes, including transforms.
    doc=fitz.open(pdf)
    spans=[s for page in doc for block in page.get_text('dict')['blocks'] if 'lines' in block for line in block['lines'] for s in line['spans'] if s['text'].strip()]
    actual={'minimum_required_pt':7,'minimum_effective_pt':min(s['size'] for s in spans),'text_spans':len(spans),'below_minimum':[{'text':s['text'],'size':s['size']} for s in spans if s['size']<7-0.01],'method':'PyMuPDF effective rendered span size including PDF text matrices','nominal_Tf_audit_preserved':True}
    (qa/(pdf.stem+'.effective-fonts.json')).write_text(json.dumps(actual,indent=2),encoding='utf8')
    reports.append({'figure':pdf.name,'font_exit':int(bool(actual['below_minimum'])),'nominal_Tf_exit':glyph.returncode,'minimum_effective_pt':actual['minimum_effective_pt'],'collision_exit':coll.returncode})
(qa/'SUMMARY.json').write_text(json.dumps(reports,indent=2),encoding='utf8')
print(json.dumps(reports,indent=2))
sys.exit(1 if any(r['font_exit'] or r['collision_exit'] for r in reports) else 0)
