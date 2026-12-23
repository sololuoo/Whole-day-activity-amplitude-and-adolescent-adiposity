"""Create Supplementary Tables S1–S13 from the published aggregate CSVs.

Requires Python 3.10 or later and openpyxl 3.1 or later.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.writer.theme import theme_xml
from prepare_data import prepare

HERE = Path(__file__).resolve().parent
FONT = "Calibri"
HEADERS = {
    "domain":"Analysis domain", "domain_n":"Domain n", "label":"Variable", "level":"Category",
    "statistic":"Statistic", "n_available":"Available n", "n_not_available":"Unavailable n",
    "n_level":"Category n", "estimate":"Estimate", "se":"SE", "weighted_denominator":"Weighted denominator",
    "outcome":"Outcome", "scenario":"Analysis scenario", "model":"Model", "term":"Exposure or term",
    "n":"n", "lower_95":"Lower 95% CI", "upper_95":"Upper 95% CI", "p_raw":"Raw P",
    "p_BH":"BH-adjusted P", "p_holm":"Holm-adjusted P", "m":"Family size", "family":"Family ID",
    "source_ref":"Source ID and record", "hypothesis":"Hypothesis", "tau":"Quantile (τ)", "contrast":"Contrast",
    "record_type":"Record type", "reference":"Reference model", "candidate":"Candidate model",
    "complete_repeats":"Complete repeats", "metric":"Metric", "split_p025":"Split 2.5th percentile",
    "split_p975":"Split 97.5th percentile", "reference_mean":"Reference mean", "candidate_mean":"Candidate mean",
    "rmse_improvement_fraction":"RMSE improvement fraction", "branch":"Analysis branch", "exposure":"Exposure",
    "cycle":"Survey cycle", "df":"df", "analysis":"Analysis", "profile_a":"Class A", "profile_b":"Class B",
    "scale":"Effect scale", "component":"fPC", "metric_type":"Metric type", "estimate_metric_sd":"Estimate in metric SDs",
    "se_metric_sd":"SE in metric SDs", "estimate_original_units":"Estimate in original units",
    "metric_mean_model_scale":"Metric mean", "metric_sd_model_scale":"Metric SD", "display_role":"Reporting role",
    "family_status":"Scope status", "decision":"Family definition", "BH_below_005":"Number with BH P <0.05",
    "Holm_below_005":"Number with Holm P <0.05", "candidate_id":"Candidate ID", "p_for_adjustment":"P used for adjustment",
    "multiplicity_status":"Multiplicity status", "fit_status":"Fit status", "failure_stage":"Failure stage",
    "failure_message":"Failure details", "id":"Test ID", "shape":"Shape measure", "terms":"Model terms",
    "F":"F", "df_num":"Numerator df", "df_den":"Denominator df", "table":"Table", "sheet":"Worksheet",
    "content":"Contents", "rows":"Data rows", "role":"Purpose", "source_id":"Source ID", "path":"Path in aggregate/",
    "sha256":"SHA-256", "source_status":"Source type"
}
ROLES = {
    "S1":"Sample characteristics and availability", "S2":"Coefficients across models",
    "S3":"Primary associations and sensitivity analyses", "S4":"Conditional FMI quantiles",
    "S5":"Internal prediction", "S6":"Curvature and intensity distribution", "S7":"Survey-cycle differences",
    "S8":"Method comparison", "S9":"Regional adiposity and body composition", "S10":"Exploratory classification",
    "S11":"Earlier fPC analyses", "S12":"Multiple-testing families", "S13":"Earlier candidate comparisons"
}

def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def make_tables(root):
    data_tables, direct_hashes = prepare(root)
    direct = {Path(key).as_posix() for key in direct_hashes}
    published = load_json(HERE/"published_sources.json")
    paths = sorted(set(published) | direct)
    source_ids = {path:f"SRC{i:03d}" for i,path in enumerate(paths,1)}
    map_rows = []
    audit = []
    for path in paths:
        if not (root/path).resolve().is_relative_to(root.resolve()):
            raise ValueError(f"Expected a relative source path: {path}")
        digest = sha256(root/path)
        map_rows.append([source_ids[path],path,digest,"Workbook input" if path in direct else "Underlying aggregate result"])
        audit.append({"source":path,"published_sha256":published.get(path),"current_sha256":digest})
    for table in data_tables:
        keys=table["keys"]
        for row in table["rows"]:
            if "source_ref" in keys:
                i=keys.index("source_ref")
                if row[i]:
                    path,line=row[i].rsplit("::",1)
                    row[i]=f"{source_ids[path]}:{line}"
            if "statistic" in keys:
                i=keys.index("statistic")
                row[i]={"weighted_mean":"Weighted mean","weighted_percent":"Weighted percentage"}[row[i]]
            if table["name"]=="S11a_Original_fPC" and row[keys.index("outcome")]=="Obesity":
                i=keys.index("scale")
                if row[i]=="ratio":row[i]="PR"
    labels=load_json(HERE/"table_notes.json")
    notes=labels["sheets"]
    source_map={"name":"Source_Map","keys":["source_id","path","sha256","source_status"],"rows":map_rows}
    index_rows=[]
    for table in data_tables:
        name=table["name"]
        number=name.split("_")[0]
        index_rows.append([number,name,notes[name][0],len(table["rows"]),ROLES[number.rstrip("ab")]])
    index_rows.append(["Sources","Source_Map",notes["Source_Map"][0],len(map_rows),"Source files and checksums"])
    index={"name":"Index","keys":["table","sheet","content","rows","role"],"rows":index_rows}
    tables=[index,*data_tables,source_map]
    for table in tables:
        title,footnotes=notes[table["name"]]
        table["title"]=title
        table["notes"]=[{"@common":labels["common"],"@source":labels["provenance"]}.get(item,item) for item in footnotes]
    return tables,audit

def width(key):
    if key=="path":return 85
    if key=="sha256":return 70
    if key in ("content","decision"):return 58
    if key in ("sheet","role","source_status","failure_message"):return 34
    if key in ("family","branch","hypothesis","terms"):return 25
    if key in ("label","metric","candidate_id","family_status","multiplicity_status","analysis","display_role"):
        return 22
    if key in ("domain","scenario","term","metric_type","level","contrast","failure_stage","weighted_denominator"):
        return 20
    if key in ("outcome","record_type","source_ref","fit_status"):return 17
    if key in ("model","reference","candidate","statistic","scale","cycle"):return 15
    if key in ("table","rows","m","n","n_available","n_level","n_not_available","domain_n","profile_a","profile_b","component","tau"):
        return 10
    return 13

def number_format(key,value):
    if key in ("rows","m","n","n_available","n_level","n_not_available","domain_n","profile_a","profile_b",
               "complete_repeats","BH_below_005","Holm_below_005"):
        return "0"
    if key=="tau":return "0.00"
    if value and abs(value)<0.0001:return "0.000E+00"
    if key in ("df","df_num","df_den"):
        return "0" if float(value).is_integer() else "0.000"
    return "0.0000"

def font(size=11,bold=False,underline=None):
    return Font(name=FONT,size=size,color="000000",bold=bold,underline=underline)

def merged_text(ws,r,cols,text,bold=False,size=11):
    ws.merge_cells(start_row=r,start_column=1,end_row=r,end_column=cols)
    cell=ws.cell(r,1,text)
    cell.font=font(size,bold)
    cell.alignment=Alignment(vertical="center",horizontal="left",wrap_text=True)

def make_workbook(tables):
    wb=Workbook()
    wb.remove(wb.active)
    wb.properties.creator=None
    wb.properties.lastModifiedBy=None
    wb.properties.title="Supplementary Tables S1–S13"
    wb.properties.subject="Activity and body composition in US adolescents, NHANES 2011–2014"
    theme=theme_xml
    for script,alias in {"Hans":"SimSun","Hant":"PMingLiU","Jpan":"MS PGothic","Hang":"Malgun Gothic"}.items():
        theme=re.sub(rf'(script="{script}" typeface=")[^"]+',lambda m:m.group(1)+alias,theme)
    wb.loaded_theme=theme.encode("utf-8")
    rule=Side(style="medium",color="000000")
    thin=Side(style="thin",color="000000")
    layout=[]
    for t in tables:
        name,keys,rows=t["name"],t["keys"],t["rows"]
        ws=wb.create_sheet(name)
        ncols=len(keys)
        widths=[width(k) for k in keys]
        for i,w in enumerate(widths,1):
            ws.column_dimensions[get_column_letter(i)].width=w
        ws.sheet_view.showGridLines=False
        ws.sheet_view.zoomScale=90
        ws.row_dimensions[1].height=7
        merged_text(ws,2,ncols,t["title"],True,14)
        ws.row_dimensions[2].height=29
        merged_text(ws,3,ncols,"NHANES 2011–2014. Definitions and statistical notes follow the table.",size=10)
        ws.row_dimensions[3].height=20
        for j,k in enumerate(keys,1):
            c=ws.cell(5,j,HEADERS[k])
            c.font=font(bold=True)
            c.alignment=Alignment(horizontal="center",vertical="center",wrap_text=True)
            c.border=Border(top=rule,bottom=thin)
        ws.row_dimensions[5].height=50
        last=5+len(rows)
        for i,row in enumerate(rows,6):
            lines=1
            for j,(k,v,w) in enumerate(zip(keys,row,widths),1):
                c=ws.cell(i,j,v)
                numeric=isinstance(v,(int,float))
                if numeric and not math.isfinite(v):raise ValueError((name,i,k,v))
                c.font=font()
                c.alignment=Alignment(horizontal="right" if numeric else "left",vertical="center",wrap_text=not numeric)
                if numeric:c.number_format=number_format(k,v)
                else:lines=max(lines,math.ceil(len(str(v or ""))/(0.87*max(5,w-2))))
                if i==last:c.border=Border(bottom=rule)
                if name=="Index" and k=="sheet":
                    c.hyperlink=Hyperlink(ref=c.coordinate,location=f"'{v}'!A1",display=v)
                    c.font=font(underline="single")
            ws.row_dimensions[i].height=min(400,max(23,16*lines+6))
        note_row=last+3
        merged_text(ws,note_row,ncols,"Notes",True)
        ws.row_dimensions[note_row].height=23
        for j,note in enumerate(t["notes"],note_row+1):
            merged_text(ws,j,ncols,note)
            lines=math.ceil(len(note)/(0.86*sum(widths)))
            ws.row_dimensions[j].height=17*lines+9
        final=note_row+len(t["notes"])
        ws.freeze_panes="C6" if ncols>7 else "A6"
        ws.auto_filter.ref=f"A5:{get_column_letter(ncols)}{last}"
        ws.print_title_rows="1:5"
        ws.print_area=f"A1:{get_column_letter(ncols)}{final}"
        ws.page_setup.orientation="landscape"
        ws.page_setup.paperSize=ws.PAPERSIZE_A3
        ws.sheet_properties.pageSetUpPr.fitToPage=True
        ws.page_setup.fitToWidth=1
        ws.page_setup.fitToHeight=0
        ws.page_margins.left=.25
        ws.page_margins.right=.25
        ws.page_margins.top=.35
        ws.page_margins.bottom=.35
        ws.oddFooter.center.text="&A | &P / &N"
        ws.oddFooter.center.size=9
        layout.append({"sheet":name,"rows":len(rows),"columns":ncols,"data_first_row":6,"data_last_row":last,"notes_first_row":note_row,"last_row":final})
    return wb,layout

def verify(path,tables):
    numbers=0
    reopened=load_workbook(path)
    if reopened.sheetnames!=[t["name"] for t in tables]:
        raise ValueError("Worksheet order changed")
    for t in tables:
        ws=reopened[t["name"]]
        for i,row in enumerate(t["rows"],6):
            for j,v in enumerate(row,1):
                c=ws.cell(i,j)
                if isinstance(v,(int,float)):
                    if not isinstance(c.value,(int,float)) or not math.isclose(v,c.value,rel_tol=2e-15,abs_tol=1e-15):
                        raise ValueError((ws.title,c.coordinate,c.value,v))
                    numbers+=1
                elif (c.value or "")!=(v or ""):
                    raise ValueError((ws.title,c.coordinate,c.value,v))
    return {"worksheets":len(tables),"numeric_cells":numbers,"rows_by_sheet":{t["name"]:len(t["rows"]) for t in tables}}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root",type=Path,default=HERE.parent/"aggregate")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--qa-dir",type=Path,required=True)
    args=parser.parse_args()
    tables,sources=make_tables(args.data_root)
    wb,layout=make_workbook(tables)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    wb.save(args.output)
    result=verify(args.output,tables)
    result["sha256"]=sha256(args.output)
    args.qa_dir.mkdir(parents=True,exist_ok=True)
    for filename,data in (("layout.json",layout),("numeric_verification.json",result),("source_hash_check.json",sources)):
        (args.qa_dir/filename).write_text(json.dumps(data,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(result))

if __name__=="__main__":
    main()

