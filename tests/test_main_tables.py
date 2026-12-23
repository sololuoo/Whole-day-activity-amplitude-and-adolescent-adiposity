"""Check the scientific table outputs against the released study inputs."""
import csv
import tempfile
import unittest
from pathlib import Path

from reporting.build_main_tables import T2, build, read_rows


DATA = Path(__file__).resolve().parents[1] / 'aggregate'


class MainTables(unittest.TestCase):
    def test_table_exports(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            build(DATA, out)
            self.assertEqual({p.name for p in out.iterdir()}, {'Table_1.csv', 'Table_2.csv', 'Notes.md'})
            with (out / 'Table_1.csv').open(encoding='utf-8-sig', newline='') as stream:
                header, *rows = csv.reader(stream)
            self.assertEqual(len(rows), 28)
            self.assertEqual(len(header), 6)
            self.assertEqual(rows[4][:2], ['SHARE30, fraction', '0.1204 (0.0011)'])
            self.assertEqual(rows[19][0], 'Household education: Less than 9th grade')
            self.assertEqual(rows[21][0], 'Household education: High school/GED')
            coefficients = read_rows(out / 'Table_2.csv')
            self.assertEqual(len(coefficients), 12)
            self.assertEqual(coefficients[1]['Estimate (95% CI)'], '−1.914 (−3.185, −0.642)')
            self.assertEqual(coefficients[1]['BH-adjusted P'], '0.0868')
            for raw, display in zip(read_rows(DATA / T2), coefficients, strict=True):
                self.assertEqual(raw['n'], display['n'])
                self.assertEqual(f"{float(raw['p_BH']):.4f}", display['BH-adjusted P'])
            notes = (out / 'Notes.md').read_text(encoding='utf-8')
            self.assertEqual(notes.count('## Figure '), 3)
            self.assertEqual(notes.count('## Table '), 2)
            with self.assertRaises(FileExistsError):
                build(DATA, out)
