#!/usr/bin/env python3
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image
from pypdf import PdfReader
from pypdf.generic import ContentStream


FONT_FLOOR_PT = 7.0


def multiply(left, right):
    a1, b1, c1, d1, e1, f1 = left
    a2, b2, c2, d2, e2, f2 = right
    return (
        a1 * a2 + c1 * b2,
        b1 * a2 + d1 * b2,
        a1 * c2 + c1 * d2,
        b1 * c2 + d1 * d2,
        a1 * e2 + c1 * f2 + e1,
        b1 * e2 + d1 * f2 + f1,
    )


def audit_pdf(path):
    reader = PdfReader(str(path))
    sizes, fonts = [], set()
    for page in reader.pages:
        resources = page.get("/Resources", {})
        for font in resources.get("/Font", {}).values():
            fonts.add(str(font.get_object().get("/BaseFont", "unknown")))
        ctm = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
        text_matrix = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
        stack, font_size = [], None
        stream = ContentStream(page.get_contents(), reader)
        for operands, operator in stream.operations:
            if operator == b"q":
                stack.append(ctm)
            elif operator == b"Q":
                ctm = stack.pop()
            elif operator == b"cm":
                ctm = multiply(tuple(float(x) for x in operands), ctm)
            elif operator == b"Tm":
                text_matrix = tuple(float(x) for x in operands)
            elif operator == b"Tf":
                font_size = float(operands[1])
            elif operator in (b"Tj", b"TJ", b"'", b'"') and font_size is not None:
                _, _, c, d, _, _ = text_matrix
                a0, b0, c0, d0, _, _ = ctm
                sizes.append(font_size * math.hypot(a0 * c + c0 * d, b0 * c + d0 * d))
    page0 = reader.pages[0]
    minimum = min(sizes)
    return {
        "pages": len(reader.pages),
        "width_mm": float(page0.mediabox.width) / 72 * 25.4,
        "height_mm": float(page0.mediabox.height) / 72 * 25.4,
        "font_resources": sorted(fonts),
        "text_show_count": len(sizes),
        "minimum_effective_text_pt": minimum,
        "font_floor_pt": FONT_FLOOR_PT,
        "all_effective_text_at_least_7_pt": minimum >= FONT_FLOOR_PT - 0.01,
        "extractable_text_characters": len("".join(page.extract_text() or "" for page in reader.pages)),
    }


def audit_raster(path, expected_dpi):
    with Image.open(path) as image:
        dpi = image.info.get("dpi")
        dpi_values = [float(x) for x in dpi] if dpi else []
        return {
            "pixels": [image.width, image.height],
            "dpi": dpi_values,
            "expected_dpi": expected_dpi,
            "dpi_pass": len(dpi_values) == 2 and all(abs(x - expected_dpi) <= 2 for x in dpi_values),
            "nontrivial_file": path.stat().st_size > 10_000 and image.width >= 1000 and image.height >= 500,
        }


def audit_svg(path):
    root = ET.parse(path).getroot()
    text_nodes = sum(1 for element in root.iter() if element.tag.endswith("text"))
    use_nodes = sum(1 for element in root.iter() if element.tag.endswith("use"))
    return {
        "width": root.attrib.get("width"),
        "height": root.attrib.get("height"),
        "viewBox": root.attrib.get("viewBox"),
        "text_nodes": text_nodes,
        "use_nodes": use_nodes,
        "editable_or_referenced_text_present": text_nodes > 0 or use_nodes > 0,
    }


root = Path(sys.argv[1]).resolve()
figure_dir = root / "figures" / "manuscript_integration" / "supplementary_figures_v3_ridreth3"
qa_dir = root / "results" / "manuscript_integration" / "supplementary_figures_v3_ridreth3" / "qa"
qa_dir.mkdir(parents=True, exist_ok=True)
report = {
    "status": "PASS",
    "font_floor_pt": FONT_FLOOR_PT,
    "note": "Effective PDF text size composes Tf, text matrix and current transformation matrix.",
    "figures": {},
}
for index in range(1, 8):
    stem = f"Figure_S{index}"
    item = {
        "pdf": audit_pdf(figure_dir / f"{stem}.pdf"),
        "svg": audit_svg(figure_dir / f"{stem}.svg"),
        "tiff": audit_raster(figure_dir / f"{stem}.tiff", 600),
        "png": audit_raster(figure_dir / f"{stem}.png", 300),
    }
    pdf_ratio = item["pdf"]["width_mm"] / item["pdf"]["height_mm"]
    tiff_ratio = item["tiff"]["pixels"][0] / item["tiff"]["pixels"][1]
    png_ratio = item["png"]["pixels"][0] / item["png"]["pixels"][1]
    item["aspect_ratio_pass"] = abs(pdf_ratio - tiff_ratio) < 0.005 and abs(pdf_ratio - png_ratio) < 0.005
    report["figures"][stem] = item
    if not item["pdf"]["all_effective_text_at_least_7_pt"]:
        report["status"] = "FAIL"
    if not item["svg"]["editable_or_referenced_text_present"]:
        report["status"] = "FAIL"
    if not item["tiff"]["dpi_pass"] or not item["png"]["dpi_pass"]:
        report["status"] = "FAIL"
    if not item["tiff"]["nontrivial_file"] or not item["png"]["nontrivial_file"] or not item["aspect_ratio_pass"]:
        report["status"] = "FAIL"

output = qa_dir / "effective_export_audit.json"
output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print(json.dumps(report, indent=2))
raise SystemExit(0 if report["status"] == "PASS" else 1)
