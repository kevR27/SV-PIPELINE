"""Regression tests for readable heatmaps."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "plots"))
from plot_results import native_hpo
from plot_candidate_evidence_matrix import render_matrix
from candidate_review import domains_for, STATE_COLORS


class HeatmapLayoutTests(unittest.TestCase):
    def test_native_hpo_plot_has_one_label_per_association(self):
        import tempfile
        data = pd.DataFrame([{"SV_ID":f"sv{i}","GENE":f"G{i}",
            "SV_RANK_CATEGORY":"ACMG_CLASSIFIED_CNV","SV_RANK":str(i+1),
            "EXOMISER_HPO_SCORE":"0" if i==0 else ".",
            "EXOMISER_HPO_STATUS":"EVALUATED" if i==0 else "NOT_EVALUATED_OR_INVALID"}
            for i in range(10)])
        state = {}
        def capture(fig, *args, **kwargs):
            state["labels"] = [lab.get_text() for lab in fig.axes[0].get_yticklabels()]
            state["annotations"] = [item.get_text() for item in fig.axes[0].texts]
            return []
        with tempfile.TemporaryDirectory() as folder, patch("plot_results.save_figure", side_effect=capture):
            native_hpo(data, Path(folder)/"hpo")
        self.assertEqual(len(state["labels"]),10)
        self.assertEqual(state["annotations"].count("Unavailable"),9)

    def test_candidate_matrix_allocates_room_per_row_and_domain(self):
        domains = domains_for("lrs")
        first_state = next(iter(STATE_COLORS))
        observed = {d: (first_state, "Evidence\nunder review") for d in domains}
        data = pd.DataFrame([
            {"SV_ID": f"sv{i}", "GENE": f"G{i}", "CHROM": "chr1",
             "START": str(i * 1000), "SVTYPE": "DEL", "_rank": float(i + 1)}
            for i in range(12)
        ])
        metrics = {}
        def capture(fig, *args, **kwargs):
            metrics["width"], metrics["height"] = fig.get_size_inches()
            metrics["rows"] = len(fig.axes[0].get_yticklabels())
            return []
        with patch("plot_candidate_evidence_matrix.event_evidence", return_value=observed):
            with patch("plot_candidate_evidence_matrix.save_figure", side_effect=capture):
                render_matrix(data, Path("/tmp/unused"), "Evidence", platform="lrs")
        self.assertGreaterEqual(metrics["width"], len(domains) * 2.15)
        self.assertGreaterEqual(metrics["height"], 12 * 0.88)
        self.assertEqual(metrics["rows"], 12)


if __name__ == "__main__":
    unittest.main()
