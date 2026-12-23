"""Assemble English supplementary methods, panel legends and vector figures.

Run: python figures/build_additional_file1.py --figure-dir INPUT --output-dir OUTPUT
Dependencies: PyMuPDF and ReportLab. The plots must be the one-page vector
PDFs Figure_S1.pdf through Figure_S9.pdf produced by the study's R renderer.
"""
import argparse
from io import BytesIO
import json
from pathlib import Path
import re
from xml.sax.saxutils import escape

import fitz
import reportlab
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph, SimpleDocTemplate

HERE = Path(__file__).resolve().parent
WIDTH, HEIGHT = A4
CONTENT_WIDTH = 490
LEFT = (WIDTH - CONTENT_WIDTH) / 2
RELEASE = "https://github.com/sololuoo/Whole-day-activity-amplitude-and-adolescent-adiposity/releases/tag/v1.0.0"


def fonts(regular=None, bold=None):
    font_dir = Path(reportlab.__file__).parent / "fonts"
    pdfmetrics.registerFont(TTFont("Body", str(regular or font_dir / "Vera.ttf")))
    pdfmetrics.registerFont(TTFont("Heading", str(bold or font_dir / "VeraBd.ttf")))


def style(name, font, size, leading, **settings):
    return ParagraphStyle(name, fontName=font, fontSize=size, leading=leading,
                          textColor=colors.HexColor("#182126"), **settings)


BODY = style("Body copy", "Body", 10.0, 14, spaceAfter=7, allowOrphans=False, allowWidows=False)
HEADING = style("Section heading", "Heading", 13.1, 18, spaceBefore=8, spaceAfter=6, keepWithNext=True)
TITLE = style("Figure title", "Heading", 14, 19)
LABEL = style("Panel legend", "Body", 9.2, 12.6)
NOTE = style("Figure legend", "Body", 9.4, 13.6)


def paragraph(text, format_):
    return Paragraph(escape(text), format_)


def put(c, text, x, top, width, format_):
    p = paragraph(text, format_)
    _, height = p.wrap(width, HEIGHT)
    p.drawOn(c, x, HEIGHT-top-height)
    return height


def methods(blocks):
    mem = BytesIO()
    story = []
    for block in blocks:
        if block.startswith("## "):
            story.append(paragraph(block[3:], HEADING))
        else:
            story.append(paragraph(block, BODY))
    doc = SimpleDocTemplate(mem, pagesize=A4, leftMargin=LEFT-6,
                            rightMargin=LEFT-6, topMargin=36, bottomMargin=37)
    doc.build(story, canvasmaker=lambda *a, **k: Canvas(*a, **dict(k, invariant=1, initialFontName="Body")))
    return fitz.open(stream=mem.getvalue(), filetype="pdf")


def figure(data, source):
    mem = BytesIO()
    c = Canvas(mem, pagesize=A4, invariant=1, initialFontName="Body")
    y = 36 + put(c, "Figure " + data["id"] + ". " + data["title"], LEFT, 36, CONTENT_WIDTH, TITLE) + 12
    page = source[0]
    sw, sh = page.rect.width, page.rect.height
    slots = []
    panel_areas = []
    def place(clip, x, top, width, legend):
        clip = fitz.Rect(clip)
        h = width * clip.height / clip.width
        rect = fitz.Rect(x, top, x+width, top+h)
        caption_y = top + h + 3
        # Use words for change in R-squared in the legend. The original plot retains its symbol.
        hcap = put(c, legend.replace("out-of-fold ΔR²", "change in out-of-fold R²"),
                   x, caption_y, width, LABEL)
        slots.append((clip, rect))
        panel_areas.append({"clip":list(clip), "destination":list(rect),
                            "legend_top":caption_y, "legend_bottom":caption_y+hcap})
        return caption_y + hcap
    if data["kind"] == "grid":
        gap=14.0
        width=(CONTENT_WIDTH-gap)/2
        for row in range(2):
            bottoms=[]
            for col in range(2):
                clip=(sw*col/2, sh*row/2, sw*(col+1)/2, sh*(row+1)/2)
                bottoms.append(place(clip, LEFT+col*(width+gap), y, width, data["panels"][2*row+col]))
            y=max(bottoms)+10
    else:
        clips = {"single":[(0,0,sw,sh)], "stack8":[(0,35,sw,233),(0,240,sw,sh)],
                 "stack9":[(0,0,sw,220),(0,226,sw,390),(0,410,sw,sh)]}[data["kind"]]
        for clip, legend in zip(clips,data["panels"],strict=True):
            y=place(clip, LEFT, y, CONTENT_WIDTH, legend)+10
    bottom=y+put(c, data["note"], LEFT, y, CONTENT_WIDTH, NOTE)
    if bottom>HEIGHT-32:
        raise ValueError(f'Legend extends below usable page area: {data["id"]}, {bottom:.1f} pt')
    c.showPage()
    c.save()
    result=fitz.open(stream=mem.getvalue(),filetype="pdf")
    for clip, rect in slots:
        # Some readers extract off-panel text from a clipped Form XObject.
        # Remove out-of-panel text from a temporary copy before vector placement.
        # Rules, points, lines, and embedded images remain the source artwork.
        with fitz.open() as panel:
            panel.insert_pdf(source,from_page=0,to_page=0)
            p=panel[0]
            for outside in (fitz.Rect(0,0,sw,clip.y0),fitz.Rect(0,clip.y1,sw,sh),
                            fitz.Rect(0,clip.y0,clip.x0,clip.y1),fitz.Rect(clip.x1,clip.y0,sw,clip.y1)):
                if not outside.is_empty:
                    p.add_redact_annot(outside,fill=False,cross_out=False)
            if list(p.annots() or []):
                p.apply_redactions(images=0,graphics=0,text=0)
            result[0].show_pdf_page(rect,panel,0,clip=clip,overlay=False)
    return result, {"id":data["id"], "panels":panel_areas, "bottom_pt":bottom}


def contents(subtitle, guide, sections, figures):
    mem=BytesIO()
    c=Canvas(mem, pagesize=A4, invariant=1, initialFontName="Body")
    y=44
    y+=put(c, "Additional file 1", LEFT, y, CONTENT_WIDTH, HEADING)+2
    y+=put(c, "Supplementary methods and figures", LEFT, y, CONTENT_WIDTH,
           style("Cover title","Heading",19,24))+7
    y+=put(c, subtitle, LEFT, y, CONTENT_WIDTH,
           style("Study title","Body",10.6,15))+15
    y+=put(c, guide, LEFT, y, CONTENT_WIDTH, NOTE)+13
    areas=[]
    for group,entries in [("Methods",sections),("Figures",figures)]:
        y+=put(c,group,LEFT,y,CONTENT_WIDTH,HEADING)+6
        for label,page in entries:
            h=put(c,label,LEFT,y,CONTENT_WIDTH-44,LABEL)
            c.setFont("Body",9.2)
            c.drawRightString(WIDTH-LEFT,HEIGHT-y-9.2,str(page))
            areas.append((fitz.Rect(LEFT,y,WIDTH-LEFT,y+h+2),page))
            y+=h+5
        y+=12
    if y>HEIGHT-32:
        raise ValueError("Contents exceed one page")
    c.showPage()
    c.save()
    return fitz.open(stream=mem.getvalue(),filetype="pdf"), areas


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure-dir",type=Path,default=HERE/"frozen_pdf")
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--methods",type=Path,default=HERE/"supplementary_methods.md")
    parser.add_argument("--qa-dir",type=Path)
    parser.add_argument("--font-regular","--font-latin",type=Path)
    parser.add_argument("--font-bold","--font-latin-bold",type=Path)
    args=parser.parse_args()
    fonts(args.font_regular,args.font_bold)
    upload=args.output_dir/"upload"
    upload.mkdir(parents=True,exist_ok=True)
    blocks=re.split(r"\n\s*\n",args.methods.read_text(encoding="utf-8").strip())
    figures=json.loads((HERE/"figure_legends.json").read_text(encoding="utf-8"))
    assert [f["id"] for f in figures]==[f"S{i}" for i in range(1,10)]
    if blocks[-2]!="## Guide to the supplementary figures":
        raise ValueError("The final section must introduce the figures")
    method_blocks=blocks[2:-2]
    with methods(method_blocks) as pages, fitz.open() as full:
        normalized=[" ".join(page.get_text().split()) for page in pages]
        sections=[]
        for block in method_blocks:
            if block.startswith("## "):
                title=block[3:]
                sections.append((title, 2+next(i for i,t in enumerate(normalized) if title in t)))
        ftoc=[(f"Figure {f['id']}. {f['title']}",2+len(pages)+i) for i,f in enumerate(figures)]
        cover,links=contents(blocks[1],blocks[-1],sections,ftoc)
        with cover:
            full.insert_pdf(cover)
        full.insert_pdf(pages)
        layouts=[]
        for f in figures:
            with fitz.open(args.figure_dir/f"Figure_{f['id']}.pdf") as src:
                if len(src)!=1:raise ValueError("Expected one page in "+f["id"])
                page,layout=figure(f,src)
                with page:
                    full.insert_pdf(page)
            layouts.append(layout)
        for rect,number in links:
            full[0].insert_link({"kind":fitz.LINK_GOTO,"from":rect,"page":number-1})
        # Use the short version label as a direct link to the release cited in the article.
        for rect in full[1].search_for("release v1.0.0"):
            full[1].insert_link({"kind": fitz.LINK_URI, "from": rect, "uri": RELEASE})
        full.set_toc([[1,"Contents",1],[1,"Supplementary methods",2]]+
                     [[2,label,p] for label,p in sections]+[[1,label,p] for label,p in ftoc])
        full.set_metadata({"title":"Supplementary methods and figures","subject":"Additional file 1"})
        full.del_xml_metadata()
        footer_font = args.font_regular or Path(reportlab.__file__).parent / "fonts" / "Vera.ttf"
        for i,p in enumerate(full,1):
            p.insert_font(fontname="BodyFooter",fontfile=str(footer_font))
            p.insert_textbox(fitz.Rect(30,HEIGHT-29,WIDTH-30,HEIGHT-10),str(i),
                             fontname="BodyFooter",fontsize=8.8,align=1)
        output=upload/"Additional_file_1.pdf"
        full.save(output,garbage=4,deflate=True,no_new_id=True)
    if args.qa_dir:
        args.qa_dir.mkdir(parents=True,exist_ok=True)
        (args.qa_dir/"layouts.json").write_text(json.dumps(layouts,indent=2),encoding="utf-8")
    print(output)


if __name__=="__main__":
    main()

