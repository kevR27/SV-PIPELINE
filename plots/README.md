# Python plots

The plotting launcher reads the authoritative sample results table. From the repository root:

```bash
python plots/run_thesis_plots.py --root /path/to/results --sample SAMPLE --platform lrs
```

Use `--platform srs` for short-read results. The launcher selects applicable figures from existing evidence; missing optional evidence is not fabricated. Use `--help` for available resource and plot options.

`plot_results.py` generates results-based figures. Native HPO evidence, SV size distributions, caller support, population evidence and other observations remain separate. Locus figures and modality-specific summaries require the corresponding saved inputs. Historical ranking-table launcher modes are retired.
