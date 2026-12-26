"""Stage 02 checks on synthetic candidates, independent of case data."""
import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path
from openpyxl import Workbook


module = Path(__file__).resolve().parents[1] / "lib/02_annotation/compound_annotation_and_review.py"
spec = importlib.util.spec_from_file_location("stage02", module)
stage = importlib.util.module_from_spec(spec)
spec.loader.exec_module(stage)


class RevisionScreening(unittest.TestCase):
    def test_two_screens_share_primary_hits_and_preserve_prefilled_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            book = Workbook()
            sheet = book.active
            sheet.title = "Pipeline_ion_library"
            sheet.append(["Compound_ID", "Canonical_name", "Base_mz", "Diagnostic_ions_mz"])
            sheet.append(["ref1", "Supplement", 186, "93 186"])
            book.save(folder / "som.xlsx")
            def save(name, rows):
                with (folder / name).open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                    writer.writeheader()
                    writer.writerows(rows)
            hit = dict(GlobalFeatureID="F1", Name="Alpha", library="A", rank=5, score_0_1000=950,
                       InChIKey="A"*14+"-K", Formula="C5H7N", RI_status="supported", abs_delta_RI=20)
            save("hits.csv", [hit, dict(hit, Name="Beta", library="B", InChIKey="B"*14+"-K"),
                               dict(hit, Name="Supplement", rank=6)])
            row = dict(ID="F1", Top_8_Ions="93:88 186:100", Base_mz="186", Final_Identification="Alpha")
            save("auto.csv", [row])
            save("manual.csv", [dict(row, ID="F2", Final_Identification="")])
            result = stage.build_complete_review_checkpoint(
                folder/"auto.csv", folder/"manual.csv", folder/"check.csv",
                reference_file=folder/"som.xlsx", candidate_evidence=folder/"hits.csv")
            by_id = {r["ID"]: r for r in result}
            self.assertEqual(by_id["F1"]["Final_Identification"], "Alpha")
            self.assertEqual(by_id["F1"]["Isomer_Competition"], "Alpha | Beta")
            self.assertEqual(by_id["F2"]["Isomer_Competition"], "")
            self.assertEqual(by_id["F2"]["Final_Identification"], "")
            for record in result:
                self.assertEqual(record["SOM_Alternative_Candidate"], "Supplement (93, 186)")
