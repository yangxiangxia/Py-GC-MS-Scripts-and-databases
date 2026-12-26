"""Exercise the native CDF path on independent samples with invented peak IDs."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib/02_annotation"))
from isomer_resolution import competition, read, resolve_isomers, write


class NativeCDF(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.candidates = self.root / "annotation_candidate_evidence.csv"
        self.a = dict(
            GlobalFeatureID="example",
            rank=1,
            Name="one",
            Formula="C4H8",
            InChIKey="A" * 14 + "-A",
            score_0_1000=950,
            RI_status="supported",
            abs_delta_RI=20,
            library="local",
        )
        self.b = dict(self.a, rank=2, Name="two", InChIKey="B" * 14 + "-A")
        write(self.candidates, [self.a, self.b])

    def test_competition(self):
        self.assertEqual(len(competition(self.root, 5)["example"]), 2)
        for change in [
            dict(Formula="C6H6"),
            dict(rank=6),
            dict(abs_delta_RI=20.01),
            dict(score_0_1000=949.9),
            dict(score_0_1000="NaN"),
            dict(abs_delta_RI="NaN"),
            dict(rank=""),
            dict(InChIKey="A" * 14 + "-Z"),
            dict(RI_status="unavailable"),
            dict(GlobalFeatureID="other"),
        ]:
            with self.subTest(change=change):
                write(self.candidates, [self.a, dict(self.b, **change)])
                self.assertFalse(competition(self.root, 5))

    def create_inputs(self):
        d = self.root
        folder = d / "block9"
        folder.mkdir()
        traces = []
        for s in ["alpha", "beta"]:
            with netcdf_file(d / (s + ".CDF"), "w") as f:
                f.createDimension("time", 80)
                f.createDimension("points", 160)
                f.createVariable("scan_acquisition_time", "d", ("time",))[:] = (
                    np.arange(80.0)
                )
                f.createVariable("point_count", "i", ("time",))[:] = 2
                f.createVariable("scan_index", "i", ("time",))[:] = 2 * np.arange(80)
                f.createVariable("mass_values", "i", ("points",))[:] = np.tile(
                    [66, 75], 80
                )
                y = np.zeros((80, 2))
                y[[14, 46], :] = [100, 85]
                f.createVariable("intensity_values", "d", ("points",))[:] = y.ravel()
            for peak, scan, area in [(3, 15, 21), (4, 15, 4), (9, 47, 10)]:
                traces.append(
                    dict(
                        block="block9",
                        sample=s,
                        peak_id=peak,
                        RT=scan / 60,
                        area=area,
                        AlignID=peak,
                    )
                )
        write(folder / "source_peaks.csv", traces)
        write(
            d / "01_post_alignment_feature_consolidation_group_audit.csv",
            [
                dict(
                    original_block_feature_ids="block9__3;block9__4;block9__9",
                    final_feature_id="combined",
                )
            ],
        )
        write(
            d / "02_block_feature_to_global_feature_map.csv",
            [dict(block_feature_id="combined", GlobalFeatureID="example")],
        )
        write(
            d / "02_global_feature_area_matrix.csv",
            [dict(GlobalFeatureID="example", alpha=35, beta=35)],
        )
        write(
            d / "final_compound_membership.csv",
            [dict(CompoundID="Z", GlobalFeatureID="example")],
        )
        write(
            d / "final_compound_area_matrix.csv",
            [dict(CompoundID="Z", alpha=35, beta=35)],
        )
        write(
            d / "final_compounds.csv",
            [
                dict(
                    CompoundID="Z",
                    source_feature_ids="example",
                    final_identification="candidate",
                    representative_characteristic_ions="66:1000 75:850",
                    final_InChIKey="A" * 14,
                    final_SMILES="CC",
                )
            ],
        )
        write(d / "post_review_merge_summary.csv", [dict(final_compounds=1)])

    def test_two_rt_positions_keep_every_area_once(self):
        self.create_inputs()
        d = self.root
        resolve_isomers(d, d, d, d, 2, 5)
        matrix = read(d / "final_compound_area_matrix.csv")
        self.assertEqual([r["CompoundID"] for r in matrix], ["Z.1", "Z.2"])
        for s in ["alpha", "beta"]:
            self.assertEqual([float(r[s]) for r in matrix], [25.0, 10.0])
        self.assertTrue(
            all(not r["final_InChIKey"] for r in read(d / "final_compounds.csv"))
        )
        self.assertTrue(all(not r["final_SMILES"] for r in read(d / "final_compounds.csv")))
        self.assertEqual(len(read(d / "isomer_source_members.csv")), 6)

    def test_without_competition_keep_original_sum(self):
        self.create_inputs()
        write(self.candidates, [self.a])
        d = self.root
        resolve_isomers(d, d, d, d, 2, 5)
        self.assertEqual(
            [r["CompoundID"] for r in read(d / "final_compounds.csv")], ["Z"]
        )
        self.assertFalse(read(d / "isomer_positions.csv"))

    def test_misaligned_input_rejected(self):
        self.create_inputs()
        d = self.root
        write(
            d / "02_global_feature_area_matrix.csv",
            [dict(GlobalFeatureID="example", alpha=12, beta=35)],
        )
        with self.assertRaisesRegex(ValueError, "Unbalanced source area"):
            resolve_isomers(d, d, d, d, 2, 5)
