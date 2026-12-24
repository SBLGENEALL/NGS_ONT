import json
import tempfile
import unittest
from pathlib import Path

from ont_ui.batch import BatchJob, collect_batch_results


class SiteDepthTest(unittest.TestCase):
    def test_target_uses_every_site_and_is_opt_in_for_historical_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            job = BatchJob(root, root / "config", root / "manifest", "exp", 1)
            refs = root / "staged/references/exp"
            refs.mkdir(parents=True)
            (refs / "s.fasta").write_text(">s\nACGT\n")
            sample = root / "results/exp_1/s"
            sample.mkdir(parents=True)
            (sample / "s.flagstat.txt").write_text("200 + 0 in total\n200 + 0 mapped (100.00%)\n")
            manifest = {"samples": [{"sample_name": "s", "reference_name": "r"}]}
            def run(depths, settings):
                manifest["pipeline_settings"] = settings
                job.manifest_path.write_text(json.dumps(manifest))
                (sample / "s.depth.txt").write_text(
                    "".join(f"s\t{i}\t{d}\n" for i, d in enumerate(depths, 1))
                )
                return collect_batch_results(job)["samples"][0]

            for depths, expected_min, expected_below, status in (
                ([200, 100, 99, 101], 99, 1, "REVIEW"),
                ([100] * 4, 100, 0, "CLEAN"),
                ([200] * 3, 0, 1, "REVIEW"),
                ([], 0, 4, "REVIEW"),
            ):
                result = run(depths, {"site_depth_target": 100})
                self.assertEqual(
                    (result["minimum_site_depth"], result["sites_below_target"], result["status"]),
                    (expected_min, expected_below, status),
                )
            for settings in ({"screening_depth": 100}, {"site_depth_target": 0}):
                result = run([90] * 4, settings)
                self.assertIsNone(result["sites_below_target"])
                self.assertEqual(result["status"], "CLEAN")
