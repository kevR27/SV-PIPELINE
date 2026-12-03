"""Only scripts actually used by the results-mode plotting runner."""
from pathlib import Path

PLOT_SCRIPTS = [
    "run_thesis_plots.py",
    "plot_results.py",
    "plot_utils.py",
    "candidate_review.py",
    "build_candidate_review.py",
    "plot_event_review_summary.py",
    "plot_lrs_qc.py",
    "plot_caller_concordance.py",
    "plot_sv_landscape.py",
    "plot_genome_wide_sv_map.py",
    "plot_large_sv_overview.py",
    "plot_needlr_population.py",
    "plot_candidate_evidence_matrix.py",
    "plot_breakpoint_gene_tracks.py",
    "plot_candidate_locus.py",
    "plot_straglr.py",
    "plot_mei.py",
    "plot_phasing_qc.py",
    "plot_methylation.py",
    "plot_mitocarta_sv_genes.py",
    "integrate_candidate_context.py"
]

def results_plot_scripts(directory):
    return [str(Path(directory) / name) for name in PLOT_SCRIPTS]
