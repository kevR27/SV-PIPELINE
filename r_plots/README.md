# R plots

The current `plot_results.R` reads each sample's authoritative
`*_results.tsv.gz` and deduplicates master SV–gene pairs. Its three modes
display population evidence by SV-gene relationship, independent review
flags, and native AnnotSV/Exomiser phenotype evidence. They replace old
rank-dependent R figures. `plot_large_sv_depth.R` and
`plot_sequencing_qc.R` retain the original measured technical evidence.

The environment is `envs/r_plot.yaml`. Request `all_thesis_plots` or
`all_saved_thesis_plots` as appropriate. Python/R alternative displays
are not independent findings. Old R scripts are historical standalone
implementations, not scheduled by the current workflows.
