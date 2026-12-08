#!/usr/bin/env python3
"""Show panel-region call counts without assigning disease scores."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd
from plot_utils import read_tsv, set_thesis_style


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--out-dir', required=True)
    parser.add_argument('--sample', required=True)
    args = parser.parse_args()
    table = read_tsv(args.input)
    if 'PANEL_REGION' not in table.columns:
        raise ValueError('Panel regions were not assessed in this results table. Rebuild results with candidate_plot_gene_gtf configured.')
    missing = table.loc[table['PANEL_REGION'].eq('Gene missing from GTF'), 'GENE'].nunique()
    regions = ['Promoter window', 'UTR', 'Near exon', 'Deep intron']
    colors = ['#E69F00', '#009E73', '#56B4E9', '#CC79A7']
    counts = {}
    seen = set()
    for row in table.fillna('.').to_dict('records'):
        gene = str(row.get('GENE', '.'))
        if gene == '.' or row.get('PANEL_STATUS') != 'PANEL_GENE':
            continue
        ident = str(row.get('SV_ID', '.'))
        if ident == '.':
            ident = '|'.join(str(row.get(key, '.')) for key in ('CHROM', 'START', 'REF', 'ALT', 'MEI_ID', 'STR_MEI_SOURCE_ID'))
        for region in str(row.get('PANEL_REGION', '')).split('; '):
            key = (gene, ident, region)
            if region in regions and key not in seen:
                counts.setdefault(gene, dict.fromkeys(regions, 0))[region] += 1
                seen.add(key)
    set_thesis_style()
    destination = Path(args.out_dir)
    destination.mkdir(parents=True, exist_ok=True)
    genes = sorted(counts)
    with PdfPages(destination / f'{args.sample}_panel_regions.pdf') as pdf:
        for offset in range(0, max(1, len(genes)), 25):
            selected = genes[offset:offset + 25]
            fig, ax = plt.subplots(figsize=(11, max(4, len(selected) * .28 + 2.4)))
            if selected:
                frame = pd.DataFrame([counts[gene] for gene in selected], index=selected)
                frame[regions].plot.barh(ax=ax, stacked=True, color=colors, width=.8)
                ax.invert_yaxis()
                ax.legend(title=None, loc='upper left', bbox_to_anchor=(1, 1))
                ax.set_xlabel('Call counts by region')
                ax.set_ylabel('Panel gene')
            else:
                ax.text(.5, .5, 'No panel noncoding calls in the results', ha='center', transform=ax.transAxes)
                ax.set_axis_off()
            ax.set_title(f'{args.sample}: calls near and within panel genes', loc='left')
            fig.text(.02, .02, 'Location, not disease effect. Promoter: 2 kb upstream; deep intron: >50 bp from exons.\n'
                     'A call may overlap several regions. Separate caller records may describe the same event.\n'
                     f'No calls does not mean full coverage. Failed/unassessed calls may be included. Genes missing from GTF: {missing}.', fontsize=8)
            fig.tight_layout(rect=(0, .13, 1, 1))
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == '__main__':
    main()
