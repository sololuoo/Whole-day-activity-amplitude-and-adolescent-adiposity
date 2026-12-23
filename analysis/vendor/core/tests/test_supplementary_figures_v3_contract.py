import re
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class SupplementaryFiguresV3ContractTests(unittest.TestCase):
    def test_required_implementation_files_exist(self):
        required = [
            ROOT / "scripts" / "supplementary_figure_utils.R",
            ROOT / "scripts" / "79a_build_supplementary_figures_S1_S7.R",
            ROOT / "scripts" / "79b_validate_supplementary_figures_S1_S7.R",
            ROOT / "scripts" / "79c_audit_supplementary_figure_text.py",
        ]
        self.assertEqual([], [str(path.relative_to(ROOT)) for path in required if not path.is_file()])

    def test_build_contract_is_isolated_and_complete(self):
        script = (ROOT / "scripts" / "79a_build_supplementary_figures_S1_S7.R").read_text(encoding="utf-8")
        self.assertIn("supplementary_figures_v3_ridreth3", script)
        self.assertNotIn("supplementary_v2_ridreth3", script)
        for figure in range(1, 8):
            self.assertRegex(script, rf"Figure_S{figure}(?![0-9])")
        for extension in ("pdf", "svg", "tiff", "png"):
            self.assertRegex(script, rf"[\"']\.{extension}[\"']")
        self.assertIn("source_data", script)
        self.assertIn("sha256", script.lower())

    def test_scientific_disclosures_are_explicit(self):
        script = (ROOT / "scripts" / "79a_build_supplementary_figures_S1_S7.R").read_text(encoding="utf-8")
        required_literals = [
            "classification uncertainty",
            "joint interaction",
            "descriptive",
            "REVIEW_REQUIRED",
            "delta_peak_time_h",
            "exploratory",
            "0.70",
            "35",
        ]
        for literal in required_literals:
            self.assertIn(literal, script)

    def test_font_floor_is_seven_points(self):
        util = (ROOT / "scripts" / "supplementary_figure_utils.R").read_text(encoding="utf-8")
        self.assertRegex(util, r"FONT_FLOOR_PT\s*<-\s*7(?:\.0+)?")
        text_sizes = [float(x) for x in re.findall(r"(?:size|base_size)\s*=\s*([0-9]+(?:\.[0-9]+)?)", util)]
        self.assertTrue(text_sizes, "No explicit font sizes found")
        self.assertGreaterEqual(min(text_sizes), 7.0)

    def test_s6e_is_a_compact_gate_decision_plot(self):
        script = (ROOT / "scripts" / "79a_build_supplementary_figures_S1_S7.R").read_text(encoding="utf-8")
        s6 = script[script.index("# Supplementary Figure S6"):script.index("# Supplementary Figure S7")]
        for literal in (
            "gate_table",
            "Criterion",
            "Observed",
            "Status",
            "geom_tile",
            "geom_text",
            "Overall: REVIEW_REQUIRED",
            "Withheld: delta_peak_time_h",
        ):
            self.assertIn(literal, s6)
        self.assertNotIn('annotate("rect"', s6)

    def test_s6_uses_frozen_stage13_loading_gate(self):
        script = (ROOT / "scripts" / "79a_build_supplementary_figures_S1_S7.R").read_text(encoding="utf-8")
        s6 = script[script.index("# Supplementary Figure S6"):script.index("# Supplementary Figure S7")]
        self.assertIn('read_yaml(file.path(root, "config", "stage13_weekday_weekend_metrics_contract.yml"))', s6)
        self.assertIn("loading_gate <-", s6)
        self.assertIn("xintercept = loading_gate", s6)
        self.assertIn('sprintf("Correlation (%.2f gate shown dashed)", loading_gate)', s6)
        self.assertIn('sprintf("≥ %.2f", loading_gate)', s6)
        self.assertNotIn("0.70 gate", s6)
        self.assertNotIn('c("≥ 0.70"', s6)
        assembly = (ROOT / "scripts" / "79_assemble_supplementary_S1_S8.R").read_text(encoding="utf-8")
        self.assertIn("stage13_gate_contract <- read_yaml", assembly)
        self.assertIn("loading_gate <-", assembly)
        self.assertIn('sprintf("a,b, Survey-weighted weekday, weekend and paired difference curves.', assembly)
        self.assertNotIn("prespecified 0.70 gate", assembly)

    def test_runner_contains_new_gates_before_finalizer(self):
        runner = (ROOT / "scripts" / "run_full_rebuild.sh").read_text(encoding="utf-8")
        build = runner.index("79a_build_supplementary_figures_S1_S7.R")
        validate = runner.index("79b_validate_supplementary_figures_S1_S7.R")
        audit = runner.index("79c_audit_supplementary_figure_text.py")
        finalizer = runner.index("81_finalize_reproducibility.R")
        self.assertLess(build, validate)
        self.assertLess(validate, audit)
        self.assertLess(audit, finalizer)


if __name__ == "__main__":
    unittest.main()
