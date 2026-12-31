"""Read-only aggregation helpers for retained SV-PIPELINE results."""
import bisect
import csv
import gzip
import math
import re
from collections import defaultdict, Counter
from pathlib import Path

csv.field_size_limit(128 * 1024 * 1024)

MISSING = {"", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
TYPES = ["DEL", "DUP", "INS", "INV", "BND", "CNV", "OTHER"]

def op(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, encoding="utf-8")

def missing(x):
    return x is None or str(x).strip().upper() in MISSING

def num(x):
    if missing(x):
        return None
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None

def integer(x):
    v = num(x)
    return int(v) if v is not None and v.is_integer() else None

def chrom(x):
    x = str(x).removeprefix("chr")
    return "chrM" if x in {"MT", "M"} else "chr" + x

def read_table(path, required=()):
    with op(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f"{path}: missing columns {set(required)-set(reader.fieldnames or [])}")
        yield from reader

def write_table(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: "." if row.get(k) is None else row.get(k, ".") for k in fields})

def lengths(path):
    result = {}
    with op(path) as f:
        for line in f:
            p = line.split()
            c = chrom(p[0])
            if c in CHROMS:
                if c in result or int(p[1]) <= 0:
                    raise ValueError(f"{path}: duplicate or invalid chromosome {c}")
                result[c] = int(p[1])
    if not result:
        raise ValueError("No canonical reference chromosomes")
    return result

def merge(intervals):
    out = []
    for a,b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a,b))
    return out

def intersect(a,b):
    a,b = merge(a), merge(b)
    i = j = 0
    out = []
    while i < len(a) and j < len(b):
        x,y = max(a[i][0],b[j][0]), min(a[i][1],b[j][1])
        if x < y: out.append((x,y))
        if a[i][1] <= b[j][1]: i += 1
        else: j += 1
    return out

def span(xs):
    return sum(b-a for a,b in xs)

def contains(xs, p):
    i = bisect.bisect_right(xs, (p, float("inf")))-1
    return i >= 0 and xs[i][0] <= p < xs[i][1]

def read_bed(path, lens, named=False):
    out = defaultdict(list)
    with op(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#","track","browser")): continue
            p = line.rstrip("\n").split("\t")
            c = chrom(p[0])
            if c not in lens: continue
            if len(p) < (4 if named else 3):
                raise ValueError(f"{path}: malformed BED")
            a,b = int(p[1]),int(p[2])
            if not 0 <= a < b <= lens[c]:
                raise ValueError(f"{path}: coordinates outside reference: {line.strip()}")
            key = (p[3].strip().upper(),c) if named else c
            out[key].append((a,b))
    if not out:
        raise ValueError(f"{path}: no intervals on reference")
    return {k:merge(v) for k,v in out.items()}

class Depth:
    """Means in nonoverlapping mosdepth bins: never exact per-base breadth."""
    def __init__(self,path,lens):
        self.data = defaultdict(list)
        self.starts = {}
        if not path: return
        with op(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"): continue
                p = line.rstrip("\n").split("\t")
                c = chrom(p[0])
                if c not in lens: continue
                if len(p) < 4: raise ValueError(f"Bad mosdepth row: {line}")
                a,b = int(p[1]),int(p[2]); d = num(p[-1])
                if not 0 <= a < b <= lens[c]: raise ValueError(f"Invalid depth bin {path}: {line}")
                if d is not None and d >= 0: self.data[c].append((a,b,d))
        for c,rows in self.data.items():
            rows.sort()
            if any(x[1] > y[0] for x,y in zip(rows,rows[1:])):
                raise ValueError(f"{path}: overlapping depth bins on {c}")
            self.starts[c] = [r[0] for r in rows]
    def bins(self,c,a,b):
        rows = self.data.get(c,[])
        i = max(0,bisect.bisect_right(self.starts.get(c,[]),a)-1)
        while i < len(rows) and rows[i][0] < b:
            x,y,d = rows[i]
            if y > a: yield max(x,a),min(y,b),d
            i += 1
    def stats(self,c,intervals):
        covered = weighted = 0
        for a,b in intervals:
            for x,y,d in self.bins(c,a,b):
                covered += y-x
                weighted += (y-x)*d
        return covered, weighted/covered if covered else None

def summary(path,lens):
    result={}
    if path:
        for row in read_table(path,["chrom","length","mean"]):
            raw=row["chrom"]
            c=chrom(raw)
            if raw=="total": c="total"
            if c in lens or c=="total":
                if c in result: raise ValueError(f"Duplicate mosdepth summary {c}")
                if c in lens and integer(row["length"]) != lens[c]:
                    raise ValueError(f"mosdepth summary length mismatch {c}")
                result[c] = num(row["mean"])
    return result

def distribution(path,lens,thresholds=(1,10,20)):
    result={}
    if path:
        with op(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"): continue
                c,d,p=line.rstrip("\n").split("\t")[:3]
                c="total" if c=="total" else chrom(c)
                d=integer(d); p=num(p)
                if (c=="total" or c in lens) and d in thresholds:
                    if p is None or not 0<=p<=1: raise ValueError(f"Invalid mosdepth breadth {line}")
                    if (c,d) in result: raise ValueError(f"Duplicate breadth {c},{d}")
                    result[c,d]=p
    return result

def dataset_scope(ds,lens):
    return {c:[(0,n)] for c,n in lens.items()} if ds["strategy"]=="wgs" else read_bed(ds["target_bed"],lens)

def scope_label(scope,c,region):
    n=span(region)
    bp=span(intersect(region,scope.get(c,[])))
    return ("outside_target" if not bp else "full_target" if bp==n else "partial_target"),bp

def coverage_rows(ds,lens,scope,depth,genes):
    sums=summary(ds.get("coverage_summary"),lens)
    dist=distribution(ds.get("global_dist"),lens)
    chrom_rows=[]
    auto_weight=auto_bp=0
    for c,n in lens.items():
        region=scope.get(c,[])
        bp=span(region)
        covered,approx=depth.stats(c,region)
        exact=sums.get(c) if bp==n else None
        mean=exact if exact is not None else approx
        label="full_target" if bp==n else "partial_target" if bp else "outside_target"
        if c in CHROMS[:22] and ds["strategy"]=="wgs" and exact is not None:
            auto_bp += n; auto_weight += exact*n
        chrom_rows.append({"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"chrom":c,
            "scope":label,"reference_bp":n,"target_bp":bp,"bp_with_depth_bins":covered,
            "mean_depth":mean,"mean_source":"mosdepth_summary" if exact is not None else "approx_bin_mean" if approx is not None else None,
            **{f"fraction_ge_{t}x":dist.get((c,t)) if bp==n else None for t in (1,10,20)}})
    auto_total=sum(lens.get(c,0) for c in CHROMS[:22])
    qc={"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"group":ds["group"],"platform":ds["platform"],
        "strategy":ds["strategy"],"reference_bp":sum(lens.values()),"target_bp":sum(span(v) for v in scope.values()),
        "autosomal_mean_depth":auto_weight/auto_bp if auto_bp and auto_bp==auto_total else None,
        "mosdepth_total_mean":sums.get("total") if ds["strategy"]=="wgs" else None,
        **{f"total_fraction_ge_{t}x":dist.get(("total",t)) if ds["strategy"]=="wgs" else None for t in (1,10,20)}}
    gene_rows=[]
    for (g,c),region in genes.items():
        label,bp=scope_label(scope,c,region)
        covered,approx=depth.stats(c,intersect(region,scope.get(c,[])))
        gene_rows.append({"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"gene":g,"chrom":c,
                          "scope":label,"gene_bp":span(region),"target_bp":bp,
                          "bp_with_depth_bins":covered,"approx_mean_depth":approx,
                          "measurement":"binned_gene_body_mean_not_exon_breadth"})
    return qc,chrom_rows,gene_rows

EVENT_FIELDS=["SV_ID","SVTYPE","CHROM","START","END","CHR2","POS2","SV_SIZE_BP","FILTER","MAX_CALLER_READS","CALLER_COUNT",
              "CALLERS","POPULATION_AF","AF_STATUS","DEPTH_RATIO","DEPTH_SUPPORT_CLASS","BLACKLIST_STATUS"]
GEOM=["SVTYPE","CHROM","START","END","CHR2","POS2","SV_SIZE_BP"]

def kind(s):
    s=str(s).upper().split(":")[0]
    return "BND" if s=="TRA" else s if s in TYPES else "OTHER"

def event_geom(r):
    k=kind(r["SVTYPE"])
    c=chrom(r["CHROM"]); p=integer(r["START"])
    q=integer(r.get("END")); c2=chrom(r["CHR2"]) if not missing(r.get("CHR2")) else None
    p2=integer(r.get("POS2"))
    size=integer(r.get("SV_SIZE_BP"))
    size=abs(size) if size not in (0,None) else None
    if k=="BND":
        q=None; size=None
    if k=="INS": q=None
    return k,c,p,q,c2,p2,size

def read_results(ds,lens,selected):
    events={}; candidate=[]; associations=set()
    f=ds["results"]
    for row in read_table(f,["SOURCE","SV_ID","SVTYPE","CHROM","START","GENE"]):
        src=row["SOURCE"]
        gene=row["GENE"].strip().upper()
        status=row.get("CANDIDATE_STATUS","")
        if gene in selected or (status in {"PRIORITY_REVIEW","GENOMISER_CONTRIBUTING_REVIEW"} and not missing(gene) and gene not in {"NO_GENE","UNKNOWN"}):
            candidate.append({"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"group":ds["group"],
                              **{k:(f"[sequence length {len(row[k])}; see full results]" if k in {"REF","ALT"} and len(row.get(k,""))>200 else row.get(k,".")) for k in CANDIDATE_COLUMNS}})
        if src!="SV": continue
        ident=row["SV_ID"]
        if missing(ident): raise ValueError(f"{f}: master SV row without SV_ID")
        geom=event_geom(row)
        if ident not in events:
            k,c,p,q,c2,p2,size=geom
            valid=bool(p and c in lens and 1<=p<=lens[c])
            if k in {"DEL","DUP","CNV","INV"}: valid=valid and q is not None and p<=q<=lens[c]
            if k=="BND": valid=valid and c2 in lens and p2 is not None and 1<=p2<=lens[c2]
            events[ident]={"dataset_id":ds["dataset_id"],"patient_id":ds["patient_id"],"group":ds["group"],"platform":ds["platform"],"strategy":ds["strategy"],
                **{col:row.get(col,".") for col in EVENT_FIELDS},"SVTYPE":k,"CHROM":c,"START":p,"END":q,"CHR2":c2,"POS2":p2,"SV_SIZE_BP":size,
                "geometry_valid":valid,"_geom":geom,"genes":set(),"panel_genes":set()}
        else:
            e=events[ident]
            if e["_geom"]!=geom: raise ValueError(f"{f}: conflicting coordinates for {ident}")
            # Never choose between conflicting event-level fields.
            for field in EVENT_FIELDS:
                if field in GEOM: continue
                v=row.get(field,".")
                if field=="SV_ID": continue
                if not missing(v) and not missing(e[field]) and str(v)!=str(e[field]):
                    raise ValueError(f"{f}: conflicting {field} for {ident}")
                if missing(e[field]) and not missing(v): e[field]=v
        e=events[ident]
        if not missing(gene) and gene not in {"NO_GENE","UNKNOWN","UNRESOLVED"}:
            e["genes"].add(gene)
            associations.add((ident,gene,row.get("PANEL_STATUS",".")))
    return list(events.values()),candidate,associations

CANDIDATE_COLUMNS=["RESULT_ROW","SOURCE","SV_ID","GENE","PANEL_STATUS","CANDIDATE_STATUS","SV_RANK_CATEGORY","SV_RANK",
 "GENOMISER_MODEL_RANK","SVTYPE","CHROM","START","END","REF","ALT","SV_SIZE_BP","PANEL_REGION","VEP_CONSEQUENCES",
 "ALLELE_EFFECT","ALLELE_GENOTYPE","ALLELE_DISEASE_MOI","ALLELE_DISEASE_NAME","GENOMISER_MODEL_ROLE","GENOMISER_MODEL_SUMMARY",
 "MAX_CALLER_READS","FILTER","QUALITY_CHECK","AF_STATUS","POPULATION_AF","ALLELE_POPULATION_AF","DEPTH_SUPPORT_CLASS",
 "DEPTH_RATIO","EXOMISER_HPO_SCORE","EXOMISER_HPO_QUERY_SCOPE","SECOND_HIT_STATUS","ALLELE_INHERITANCE_STATUS"]

def endpoints(e):
    if not e["geometry_valid"]: return []
    p=e["START"]-1;c=e["CHROM"]
    if e["SVTYPE"]=="BND": return [(c,p),(e["CHR2"],e["POS2"]-1)]
    if e["SVTYPE"] in {"DEL","DUP","INV","CNV"}: return [(c,p),(c,e["END"]-1)]
    return [(c,p)]

def event_in_scope(e,scope):
    points=endpoints(e)
    return bool(points) and all(contains(scope.get(c,[]),p) for c,p in points)

def compare_events(left,right,scopes,masks,params):
    """Conservative mutually unique coordinate matches, not allele identities."""
    dist=int(params["breakpoint_distance"]); recip=float(params["reciprocal_overlap"]); ratio=float(params["size_ratio"])
    def coords(e):
        pts=endpoints(e)
        if e["SVTYPE"]=="BND": pts=sorted(pts)
        return pts
    def comparable(e):
        return event_in_scope(e,scopes[0]) and event_in_scope(e,scopes[1])
    def mask_state(e):
        if not comparable(e): return "outside_common_target_or_invalid"
        if any(m is None for m in masks): return "endpoint_callability_unknown"
        return "both_endpoint_masks" if all(event_in_scope(e,m) for m in masks) else "outside_one_endpoint_mask"
    def key(e):
        pts=coords(e)
        return (e["SVTYPE"],pts[0][0],pts[0][1]//(dist+1)) if pts and e["SVTYPE"]!="OTHER" else None
    idx=defaultdict(list)
    for j,e in enumerate(right):
        if comparable(e) and key(e): idx[key(e)].append(j)
    lmatch=defaultdict(list); rmatch=defaultdict(list); metrics={}
    for i,a in enumerate(left):
        k=key(a)
        if not k or not comparable(a): continue
        for bucket in range(k[2]-1,k[2]+2):
            for j in idx.get((k[0],k[1],bucket),[]):
                b=right[j]; ap,bp=coords(a),coords(b)
                if len(ap)!=len(bp) or any(x[0]!=y[0] for x,y in zip(ap,bp)): continue
                d=[abs(x[1]-y[1]) for x,y in zip(ap,bp)]
                if max(d)>dist: continue
                sa,sb=a["SV_SIZE_BP"],b["SV_SIZE_BP"]
                sim=min(sa,sb)/max(sa,sb) if sa and sb else None
                oa=ob=None
                if a["SVTYPE"] in {"DEL","DUP","INV","CNV"}:
                    aa,ae=a["START"]-1,a["END"]; ba,be=b["START"]-1,b["END"]
                    ov=max(0,min(ae,be)-max(aa,ba));oa=ov/(ae-aa);ob=ov/(be-ba)
                    if min(oa,ob)<recip: continue
                    if sim is not None and sim<ratio: continue
                if a["SVTYPE"]=="INS" and (sim is None or sim<ratio): continue
                lmatch[i].append(j);rmatch[j].append(i);metrics[i,j]=(d,oa,ob,sim)
    match_rows=[]; status_rows=[]
    for side,events,links,reverse in [("left",left,lmatch,rmatch),("right",right,rmatch,lmatch)]:
        other=right if side=="left" else left
        for i,e in enumerate(events):
            hits=links[i]
            state=mask_state(e)
            if not comparable(e): status="not_comparable"
            elif e["SVTYPE"]=="OTHER" or (e["SVTYPE"]=="INS" and not e["SV_SIZE_BP"]): status="representation_unresolved"
            elif len(hits)==1 and len(reverse[hits[0]])==1: status="unique_coordinate_match"
            elif hits: status="ambiguous_match"
            else: status="no_coordinate_match"
            status_rows.append({"side":side,"dataset_id":e["dataset_id"],"SV_ID":e["SV_ID"],"SVTYPE":e["SVTYPE"],
                               "status":status,"assessment_scope":state,"candidate_count":len(hits),
                               "candidate_ids":";".join(other[j]["SV_ID"] for j in hits)})
            if side=="left" and status=="unique_coordinate_match":
                j=hits[0];b=right[j];d,oa,ob,sim=metrics[i,j]
                match_rows.append({"left_id":e["SV_ID"],"right_id":b["SV_ID"],"SVTYPE":e["SVTYPE"],"bp1_delta":d[0],
                                   "bp2_delta":d[1] if len(d)>1 else None,"left_reciprocal_overlap":oa,"right_reciprocal_overlap":ob,
                                   "size_similarity":sim,"left_endpoint_scope":state,"right_endpoint_scope":mask_state(b),
                                   "interpretation":"coordinate_compatible_not_allelic_equivalence"})
    return match_rows,status_rows

def af_class(e):
    p=num(e.get("POPULATION_AF"))
    status=str(e.get("AF_STATUS","")).upper()
    if p is None or not 0<=p<=1 or not status.startswith("MEASURED"): return "unknown"
    if p<=.001: return "very_rare"
    if p<=.01: return "low_frequency"
    return "higher_frequency"

def alt_snvs(path,regions,lens):
    """One sequential scan of retained VCF, PASS diploid biallelic SNVs only."""
    by_chrom=defaultdict(list)
    for (gene,c),ivs in regions.items():
        for a,b in ivs: by_chrom[c].append((gene,a,b))
    results=[]
    if not path: return results
    with op(path) as f:
        seen_header=False
        for line in f:
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                if len(line.rstrip("\n").split("\t"))!=10: raise ValueError(f"{path}: expected single-sample VCF")
                seen_header=True;continue
            if line.startswith("#"): continue
            if not seen_header: raise ValueError(f"{path}: missing VCF header")
            p=line.rstrip("\n").split("\t")
            c=chrom(p[0])
            if c not in by_chrom: continue
            pos=int(p[1]);hit={g for g,a,b in by_chrom[c] if a<=pos-1<b}
            if not hit or not 1<=pos<=lens[c] or p[6]!="PASS" or len(p[3])!=1 or len(p[4])!=1 or p[3].upper() not in "ACGT" or p[4].upper() not in "ACGT" or p[3]==p[4]: continue
            qual=num(p[5]);fmt=dict(zip(p[8].split(":"),p[9].split(":")))
            gt=fmt.get("GT","");alleles=re.split(r"[/|]",gt)
            dp=integer(fmt.get("DP"));gq=num(fmt.get("GQ"));ad=[integer(x) for x in fmt.get("AD","").split(",")]
            if len(alleles)!=2 or any(x not in {"0","1"} for x in alleles) or "1" not in alleles or qual is None or qual<5 or gq is None or gq<20 or dp is None or dp<10 or len(ad)!=2 or any(x is None or x<0 for x in ad) or not sum(ad):continue
            for g in sorted(hit):
                results.append({"gene":g,"chrom":c,"pos":pos,"REF":p[3],"ALT":p[4],"GT":gt,"DP":dp,"GQ":gq,"AD_ref":ad[0],"AD_alt":ad[1],"VAF":ad[1]/sum(ad),"PS":fmt.get("PS",".")})
    return results
