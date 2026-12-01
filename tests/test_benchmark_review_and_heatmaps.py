"""Regression tests for readable heatmaps."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "plots"))
from plot_gene_hpo_heatmap import make_heatmap
from plot_candidate_evidence_matrix import render_matrix
from candidate_review import domains_for, STATE_COLORS


class HeatmapLayoutTests(unittest.TestCase):
    def test_hpo_heatmap_expands_and_rotates_labels(self):
        mat = pd.DataFrame(np.zeros((10, 14)), index=[f"G{i}" for i in range(10)])
        labels = [f"HP:000{i:04d}\nLong phenotype\nlabel number {i}" for i in range(14)]
        state = {}
        def capture(fig, *args, **kwargs):
            state["width"], state["height"] = fig.get_size_inches()
            state["angles"] = [lab.get_rotation() for lab in fig.axes[0].get_xticklabels()]
            return []
        with patch("plot_gene_hpo_heatmap.save_figure", side_effect=capture):
            make_heatmap(mat, labels, set(), Path("/tmp/unused"), "HPO", list(range(14)))
        self.assertGreater(state["width"], 15)
        self.assertGreater(state["height"], 7)
        self.assertEqual(set(state["angles"]), {90.0})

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
