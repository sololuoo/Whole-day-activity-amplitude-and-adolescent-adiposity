#!/usr/bin/env python3
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image
from pypdf import PdfReader
from pypdf.generic import ContentStream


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


def audit_pdf(pdf_path):
    reader = PdfReader(str(pdf_path))
    effective_sizes = []
    fonts = set()
    for page in reader.pages:
        resources = page.get("/Resources", {})
        for font in resources.get("/Font", {}).values():
            obj = font.get_object()
            fonts.add(str(obj.get("/BaseFont", "unknown")))
        ctm = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
        stack = []
        text_matrix = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
        font_size = None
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
                vx = a0 * c + c0 * d
                vy = b0 * c + d0 * d
                effective_sizes.append(font_size * math.hypot(vx, vy))
    page0 = reader.pages[0]
    width_pt = float(page0.mediabox.width)
    height_pt = float(page0.mediabox.height)
    return {
        "pages": len(reader.pages),
        "width_mm": width_pt / 72 * 25.4,
        "height_mm": height_pt / 72 * 25.4,
        "font_resources": sorted(fonts),
        "text_show_count": len(effective_sizes),
        "minimum_effective_text_pt": min(effective_sizes),
        "maximum_effective_text_pt": max(effective_sizes),
        "all_effective_text_at_least_5_pt": min(effective_sizes) >= 5.0,
        "extractable_text_characters": len("".join(page.extract_text() or "" for page in reader.pages)),
    }


def audit_raster(path):
    with Image.open(path) as im:
        return {
            "pixels": [im.width, im.height],
            "dpi": [float(x) for x in im.info.get("dpi", (None, None))]
            if im.info.get("dpi") else None,
            "mode": im.mode,
        }


def audit_svg(path):
    root = ET.parse(path).getroot()
    text_nodes = sum(1 for elem in root.iter() if elem.tag.endswith("text"))
    use_nodes = sum(1 for elem in root.iter() if elem.tag.endswith("use"))
    return {
        "width": root.attrib.get("width"),
        "height": root.attrib.get("height"),
        "viewBox": root.attrib.get("viewBox"),
        "text_nodes": text_nodes,
        "use_nodes": use_nodes,
        "editable_or_referenced_text_present": text_nodes > 0 or use_nodes > 0,
    }


bundle = Path(sys.argv[1]).resolve()
report = {
    "status": "PASS",
    "pdf": audit_pdf(bundle / "figure3_primary_fpc_dxa.pdf"),
    "png": audit_raster(bundle / "figure3_primary_fpc_dxa.png"),
    "tiff": audit_raster(bundle / "figure3_primary_fpc_dxa.tiff"),
    "svg": audit_svg(bundle / "figure3_primary_fpc_dxa.svg"),
    "note": (
        "R Cairo PDFs encode Tf=1 and place the effective point size in Tm. "
        "This audit composes Tf, Tm and CTM, avoiding the known Tf-only false positive."
    ),
}
if not report["pdf"]["all_effective_text_at_least_5_pt"]:
    report["status"] = "FAIL"
if not report["svg"]["editable_or_referenced_text_present"]:
    report["status"] = "FAIL"
out = bundle.parent / "qa_v1" / "figure3_effective_export_audit.json"
out.parent.mkdir(parents=True, exist_ok=True)
with out.open("w", encoding="utf-8", newline="\n") as handle:
    handle.write(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
sys.exit(0 if report["status"] == "PASS" else 1)
