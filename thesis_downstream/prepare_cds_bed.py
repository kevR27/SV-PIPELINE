#!/usr/bin/env python3
"""Generate merged panel CDS intervals, optionally clipped to target BED."""
import argparse
import re
from collections import defaultdict
from core import op, chrom, lengths, read_bed, merge, intersect

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf",required=True);p.add_argument("--panel-bed",required=True);p.add_argument("--reference-fai",required=True)
    p.add_argument("--target-bed");p.add_argument("--output",required=True)
    a=p.parse_args()
    lens=lengths(a.reference_fai);panel={g for g,c in read_bed(a.panel_bed,lens,named=True)}
    scope=read_bed(a.target_bed,lens) if a.target_bed else {c:[(0,n)] for c,n in lens.items()}
    cds=defaultdict(list)
    with op(a.gtf) as f:
        for line in f:
            if line.startswith("#"):continue
            t=line.rstrip("\n").split("\t")
            if len(t)!=9 or t[2]!="CDS":continue
            m=re.search(r'(?:^|;\s*)gene_name\s+"([^"]+)"',t[8])
            if not m or m[1].upper() not in panel:continue
            c=chrom(t[0]);l,r=int(t[3])-1,int(t[4])
            if c not in lens:continue
            if not 0<=l<r<=lens[c]:raise ValueError("GTF coordinates outside FAI")
            cds[m[1].upper(),c].append((l,r))
    if not cds:raise ValueError("No matching panel CDS; check annotation release and gene aliases")
    entries=[]
    for (g,c),ivs in cds.items():
        entries.extend((c,l,r,g) for l,r in intersect(merge(ivs),scope.get(c,[])))
    if not entries:raise ValueError("No panel CDS intervals in target")
    # Keep reference chromosome spelling, not normalized names, for mosdepth/BAM.
    with op(a.reference_fai) as f:
        spell={chrom(t[0]):t[0] for line in f if (t:=line.split())}
    with open(a.output,"x") as f:
        for c,l,r,g in sorted(entries,key=lambda x:(list(lens).index(x[0]),x[1],x[2],x[3])):
            print(spell[c],l,r,g,sep="\t",file=f)
    missing=panel-{g for g,c in cds}
    print(f"Generated {len(entries)} intervals; panel symbols not in CDS annotation: {', '.join(sorted(missing)) or 'none'}")
if __name__=="__main__":main()
