#!/usr/bin/env python3
"""Locate existing calls in panel transcripts; this is not a disease score.

GTF intervals are converted to zero-based, half-open coordinates internally.
Promoters are exploratory 2 kb upstream windows, not validated regulatory sites.
Deep intron means more than 50 bp from every exon of the named transcript.
"""
import gzip
import math
import re
from collections import defaultdict

from build_integrated_sv_gene_tsv import PANEL_ALIASES


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def chrom_name(chrom):
    name = str(chrom).removeprefix('chr')
    return 'M' if name == 'MT' else name


def overlaps(start, end, interval):
    return start < interval[1] and end > interval[0]


class PanelRegions:
    def __init__(self, path, panel, gene_names=None):
        gene_names = gene_names or {}
        self.transcripts = {}
        self.bins = defaultdict(set)
        with open_text(path) as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 9 or fields[2] not in {'transcript', 'exon', 'CDS', 'UTR', 'five_prime_utr', 'three_prime_utr'}:
                    continue
                attrs = dict(re.findall(r'(\w+)\s+"([^"]*)"', fields[8]))
                gene = attrs.get('gene_name', '').upper()
                transcript = attrs.get('transcript_id')
                if gene not in panel or not transcript or fields[6] not in {'+', '-'}:
                    continue
                gene = gene_names.get(gene, gene)
                key = (gene, transcript, chrom_name(fields[0]))
                record = self.transcripts.setdefault(key, {'gene': gene, 'transcript': transcript,
                    'chrom': key[2], 'strand': fields[6], 'exons': [], 'CDS': [], 'UTR': []})
                interval = (int(fields[3]) - 1, int(fields[4]))
                if fields[2] == 'transcript':
                    record['bounds'] = interval
                elif fields[2] == 'exon':
                    record['exons'].append(interval)
                else:
                    record['CDS' if fields[2] == 'CDS' else 'UTR'].append(interval)
        for key, record in self.transcripts.items():
            if not record['exons']:
                continue
            record['exons'] = sorted(set(record['exons']))
            start, end = record.get('bounds', (record['exons'][0][0], record['exons'][-1][1]))
            record['bounds'] = (start, end)
            record['promoter'] = (max(0, start - 2000), start) if record['strand'] == '+' else (end, end + 2000)
            record['tss'] = start if record['strand'] == '+' else end - 1
            for block in range(min(start, record['promoter'][0]) // 100000,
                               (max(end, record['promoter'][1]) - 1) // 100000 + 1):
                self.bins[(record['chrom'], block)].add(key)
        if not self.bins:
            raise ValueError('The GTF has no panel transcripts with exons. Check gene names and reference assembly.')

    def find(self, chrom, start, end):
        keys = set()
        for block in range(start // 100000, (end - 1) // 100000 + 1):
            keys.update(self.bins.get((chrom_name(chrom), block), ()))
        found = defaultdict(list)
        for key in sorted(keys):
            record = self.transcripts[key]
            regions = []
            if overlaps(start, end, record['promoter']):
                regions.append('Promoter window')
            if overlaps(start, end, record['bounds']):
                coding = any(overlaps(start, end, exon) for exon in record['CDS'])
                utr = any(overlaps(start, end, exon) for exon in record['UTR'])
                exonic = any(overlaps(start, end, exon) for exon in record['exons'])
                if coding:
                    regions.append('Coding exon')
                if utr:
                    regions.append('UTR')
                if exonic and not (coding or utr):
                    regions.append('Exon')
                if not exonic:
                    # Only a call wholly inside a gap is an intronic call.
                    for left, right in zip(record['exons'], record['exons'][1:]):
                        if left[1] <= start and end <= right[0]:
                            distance = min(start - left[1] + 1, right[0] - end + 1)
                            regions.append('Deep intron' if distance > 50 else 'Near exon')
                            break
            for region in regions:
                found[record['gene']].append((region, record['transcript']))
        return found


def small_interval(pos, ref, alt):
    """Remove shared VCF anchor bases; an insertion touches both flanks."""
    start = int(pos) - 1
    while ref and alt and ref[0] == alt[0]:
        start += 1
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return (start, start + len(ref)) if ref else (max(0, start - 1), start + 1)


def row_intervals(row):
    """Use spans for deletions/duplications, endpoints for insertions and breaks."""
    try:
        start = int(row['START']) - 1
    except (KeyError, ValueError, TypeError):
        return []
    chrom = row.get('CHROM', '.')
    kind = row.get('SVTYPE', '.')
    if row.get('SOURCE') == 'MEI':
        gt = dict(zip(row.get('MEI_FORMAT', '').split(':'), row.get('MEI_SAMPLE', '').split(':'))).get('GT', '.')
        alleles = set(re.split(r'[/|]', gt))
        if alleles == {'0'}:
            return []
    if row.get('SOURCE') == 'GENOMISER_SMALL' and row.get('REF', '.') != '.' and row.get('ALT', '.') != '.':
        left, right = small_interval(row['START'], row['REF'], row['ALT'])
        return [(chrom, left, right)]
    if row.get('SOURCE') == 'MEI' or row.get('STR_MEI_RECORD_CLASS') == 'TLDR_ONLY':
        kind = 'INS'
    try:
        end = int(row.get('END', start + 1))
    except (ValueError, TypeError):
        end = start + max(1, len(row.get('REF', 'N')))
    if kind in {'INS', 'BND', 'TRA', 'INV'}:
        intervals = [(chrom, max(0, start), start + 1)]
        if kind == 'INV':
            intervals.append((chrom, max(0, end - 1), end))
        elif kind in {'BND', 'TRA'}:
            try:
                pos = int(row['POS2'])
                intervals.append((row['CHR2'], pos - 1, pos))
            except (KeyError, ValueError, TypeError):
                match = re.search(r'[\[\]]([^:\[\]]+):(\d+)[\[\]]', row.get('ALT', ''))
                if match:
                    intervals.append((match[1], int(match[2]) - 1, int(match[2])))
        return intervals
    return [(chrom, max(0, start), max(start + 1, end))]


def region_fields(hits):
    return {'PANEL_REGION': '; '.join(sorted({region for region, transcript in hits})),
            'PANEL_TRANSCRIPTS': '; '.join(sorted({region + ': ' + transcript for region, transcript in hits})),
            'REGION_NOTE': 'Location only; effect unknown'}


def allele_key(row):
    return (chrom_name(row.get('CHROM', '.')), str(row.get('START', '.')),
            row.get('REF', '.'), row.get('ALT', '.'))


def add_panel_regions(rows, gtf, panel, small_vcf, panel_file, reference_fai):
    """Attach regions to existing rows and retain unranked noncoding calls."""
    with open(panel_file) as handle:
        requested = {line.strip().upper() for line in handle if line.strip() and not line.startswith('#')}
    gene_names = {gene: gene for gene in requested}
    for aliases in PANEL_ALIASES:
        matches = requested.intersection(aliases)
        if matches:
            name = next(gene for gene in aliases if gene in matches)
            gene_names.update(dict.fromkeys(aliases, name))
    annotation = PanelRegions(gtf, panel, gene_names)
    with open(reference_fai) as handle:
        lengths = {chrom_name(fields[0]): int(fields[1]) for line in handle if (fields := line.split())}
    found_genes = set()
    for record in annotation.transcripts.values():
        if not record['exons'] or record['chrom'] not in lengths:
            continue
        found_genes.add(record['gene'])
        if record['chrom'] in lengths and record['bounds'][1] > lengths[record['chrom']]:
            raise ValueError('GTF coordinates exceed the reference length: ' + record['gene'])
    annotation.bins = {key: value for key, value in annotation.bins.items() if key[0] in lengths}
    if not annotation.bins:
        raise ValueError('GTF and reference have no matching panel chromosomes.')
    # Missing annotation must remain visible, rather than looking like no calls.
    for gene in sorted(requested - found_genes):
        rows.append({'SOURCE': 'PANEL_GENE', 'GENE': gene, 'PANEL_REGION': 'Gene missing from GTF',
                     'REGION_NOTE': 'Not assessed; no transcript on a reference chromosome'})
    additions = []
    linked = {(r.get('SV_ID'), gene_names.get(r.get('GENE', '').upper(), r.get('GENE', '').upper())) for r in rows if r.get('SOURCE') == 'SV'}
    for row in rows:
        if row.get('SOURCE') not in {'SV', 'MEI', 'STR_MEI', 'GENOMISER_SMALL', 'GENOMISER_UNMATCHED_SV'}:
            continue
        matches = defaultdict(list)
        for chrom, start, end in row_intervals(row):
            for gene, hits in annotation.find(chrom, start, end).items():
                matches[gene].extend(hits)
        gene = row.get('GENE', '.').upper()
        gene = gene_names.get(gene, gene)
        if gene in matches:
            row.update(region_fields(matches[gene]))
        elif gene in panel:
            row['PANEL_REGION'] = 'Outside annotated regions' if gene in found_genes else 'Gene missing from GTF'
        for other_gene, hits in matches.items():
            if (row.get('SV_ID'), other_gene) in linked or other_gene == gene or not any(region in {'Promoter window', 'Deep intron', 'Near exon', 'UTR'} for region, transcript in hits):
                continue
            # Do not transfer a different gene's disease or phenotype evidence.
            event = {key: row[key] for key in ('SV_ID', 'CHROM', 'START', 'END', 'CHR2', 'POS2',
                     'SVTYPE', 'REF', 'ALT', 'FILTER', 'QUAL', 'MEI_ID', 'MEI_INFO', 'MEI_SAMPLE', 'MEI_FORMAT',
                     'STR_MEI_SOURCE_ID', 'STR_MEI_RECORD_CLASS', 'STR_MEI_SUPPORT', 'STR_MEI_FILTER') if key in row}
            additions.append({**event, 'SOURCE': 'PANEL_REGION', 'GENE': other_gene,
                              'REGION_SOURCE': row['SOURCE'], **region_fields(hits)})
    # One linked row per event/gene even when the master contains several genes.
    seen = set()
    for row in additions:
        key = (row.get('SV_ID', row.get('MEI_ID', row.get('STR_MEI_SOURCE_ID', '.'))),
               allele_key(row), row['GENE'], row['PANEL_TRANSCRIPTS'])
        if key not in seen:
            rows.append(row)
            seen.add(key)
    existing = defaultdict(list)
    for row in rows:
        if row.get('SOURCE') == 'GENOMISER_SMALL' or row.get('REGION_SOURCE') == 'GENOMISER_SMALL':
            existing[allele_key(row)].append(row)
    # Track raw allele observations independently of the destination row.
    # Genomiser rows must receive the same protection as new panel rows.
    observations = {}
    with open_text(small_vcf) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith('#CHROM'):
                if len(line.rstrip().split('\t')) != 10:
                    raise ValueError('Panel review needs a single-sample small-variant VCF.')
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 10:
                raise ValueError('Panel review needs a single-sample small-variant VCF.')
            chrom, pos, ident, ref, alts, qual, filt, info, fmt, sample = fields
            genotype = dict(zip(fmt.split(':'), sample.split(':')))
            called = set(re.split(r'[/|]', genotype.get('GT', '.')))
            for index, alt in enumerate(alts.split(','), 1):
                if alt in {'.', '*'} or alt.startswith('<'):
                    continue
                region_start, region_end = small_interval(pos, ref, alt)
                matches = {
                    gene: hits for gene, hits in annotation.find(chrom, region_start, region_end).items()
                    if any(region in {'Promoter window', 'Deep intron', 'Near exon', 'UTR'}
                           for region, transcript in hits)
                }
                if not matches:
                    continue
                key = allele_key({'CHROM': chrom, 'START': pos, 'REF': ref, 'ALT': alt})
                # ALT order matters because GT contains allele indices.
                signature = (alts, qual, filt, tuple(sorted(genotype.items())))
                if key in observations:
                    previous_signature, previous_line = observations[key]
                    if signature != previous_signature:
                        raise ValueError(
                            f'Conflicting repeated small-variant allele {chrom}:{pos} {ref}>{alt} '
                            f'at VCF lines {previous_line} and {line_number}; '
                            'genotype, FORMAT values, QUAL, FILTER or ALT order differ.'
                        )
                    continue
                observations[key] = (signature, line_number)
                # Check repeats before skipping reference or missing genotypes.
                if str(index) not in called:
                    continue
                start = int(pos) - 1
                row = {'SOURCE': 'PANEL_SMALL', 'CHROM': chrom, 'START': pos,
                       'END': str(start + len(ref)), 'REF': ref, 'ALT': alt,
                       'SVTYPE': 'SNV' if len(ref) == len(alt) == 1 else 'INDEL_OR_OTHER',
                       'FILTER': filt, 'QUAL': qual, 'GENOTYPE': genotype.get('GT', '.'),
                       'READ_DEPTH': genotype.get('DP', '.'), 'GENOTYPE_QUALITY': genotype.get('GQ', '.'),
                       'REGION_NOTE': 'Location only; effect unknown'}
                notes = []
                if '.' in called:
                    notes.append('Genotype incomplete')
                if filt != 'PASS':
                    notes.append('Caller filter not PASS')
                for field, minimum, label in [('DP', 5, 'Depth'), ('GQ', 20, 'Genotype quality')]:
                    try:
                        value = float(genotype.get(field, '.'))
                        if not math.isfinite(value):
                            notes.append(label + ' missing')
                        elif value < minimum:
                            notes.append(label + ' low')
                    except ValueError:
                        notes.append(label + ' missing')
                row['REGION_QUALITY'] = '; '.join(notes) or 'PASS; depth >=5; genotype quality >=20'
                for gene, hits in matches.items():
                    previous = [r for r in existing[allele_key(row)] if gene_names.get(r.get('GENE', '').upper(), r.get('GENE', '').upper()) == gene]
                    if previous:
                        for target in previous:
                            target.update(region_fields(hits))
                            target.update({k: row[k] for k in ('READ_DEPTH', 'GENOTYPE_QUALITY', 'GENOTYPE', 'REGION_QUALITY')})
                    else:
                        added = {**row, 'GENE': gene, **region_fields(hits)}
                        rows.append(added)
                        existing[allele_key(row)].append(added)
    return annotation
