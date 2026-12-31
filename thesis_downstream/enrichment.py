"""Exploratory breakpoint feature overlap and conditional random relocation.

Only one prespecified, sequence-resolved simple intrachromosomal deletion
per independent patient/family is eligible for the inferential component.
"""
import random
from collections import defaultdict
from pathlib import Path
from core import read_table, read_bed, chrom, integer, merge, intersect, span, contains, write_table

def resolve(value,base):
    p=Path(value).expanduser()
    return p if p.is_absolute() else base/p

def feasible_starts(left,right,delta,anchor,mode,length):
    # All intervals use 0-based half-open coordinates, including integer starts.
    shifted=[(a-delta,b-delta) for a,b in right]
    a,b=anchor
    if mode=="whole_gene": constraint=[(b-1-delta,a+1)]
    elif mode=="overlap": constraint=[(a-delta,b)]
    elif mode=="intragenic": constraint=[(a,b-delta)]
    else: raise ValueError(f"Unknown ascertainment {mode}; use whole_gene, overlap or intragenic")
    constraint=[(x,y) for x,y in constraint if x<y]
    return intersect(intersect(intersect(left,shifted),constraint),[(0,length-delta)])

def draw(rng,intervals):
    offset=rng.randrange(span(intervals))
    for a,b in intervals:
        if offset<b-a:return a+offset
        offset-=b-a
    raise AssertionError("Invalid sampled offset")

def hits(feature,c,p,radius,lens):
    a=max(0,p-radius);b=min(lens[c],p+radius+1)
    return bool(intersect(feature.get(c,[]),[(a,b)]))

def bh(pvals):
    order=sorted(range(len(pvals)),key=lambda i:pvals[i]);out=[None]*len(pvals);low=1.0
    for j in range(len(order)-1,-1,-1):
        i=order[j];low=min(low,pvals[i]*len(order)/(j+1));out[i]=low
    return out

DESC=["unit","junction_id","chrom1","pos1","chrom2","pos2","feature","hit_bp1","hit_bp2","hit_either","test_requested"]
AUDIT=["unit","junction_id","status","feasible_starts","ascertainment","design_note"]
RESULT=["feature","n_independent_units","observed_units","expected_units","observed_over_expected","empirical_p_upper","BH_q","permutations","seed","status"]

def run(cfg,lens,output):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    desc=[];audit=[];results=[]
    if not cfg.get("enabled",False):
        results=[{"status":"not_requested"}]
    else:
        junction_path=Path(cfg["junctions"]);features_path=Path(cfg["features"])
        features={}
        for r in read_table(features_path,["feature","bed"]):
            if r["feature"] in features:raise ValueError("Duplicate enrichment feature name")
            features[r["feature"]]=read_bed(resolve(r["bed"],features_path.parent),lens)
        if not features:raise ValueError("No feature tracks")
        radius=int(cfg.get("window_bp",50));reps=int(cfg.get("permutations",10000));seed=int(cfg.get("seed",271))
        min_starts=int(cfg.get("min_feasible_starts",100));min_units=int(cfg.get("min_independent_units",5))
        if radius<0 or reps<1000 or min_starts<100 or min_units<5:
            raise ValueError("Require nonnegative window, >=1000 permutations, >=100 feasible starts and >=5 units")
        units=set();junction_ids=set();eligible=[];requested=0
        fields=["unit","junction_id","chrom1","pos1","chrom2","pos2","resolved","include_test","eligible1_bed","eligible2_bed","ascertainment","anchor_start","anchor_end","design_note","event_type"]
        for r in read_table(junction_path,fields):
            unit=r["unit"];jid=r["junction_id"]
            if not unit or not jid or (unit,jid) in junction_ids:raise ValueError("Duplicate or empty junction identifier")
            junction_ids.add((unit,jid))
            a,b=chrom(r["chrom1"]),chrom(r["chrom2"]);p,q=integer(r["pos1"]),integer(r["pos2"])
            test=r["include_test"].lower() in {"yes","true","1"}
            if r["include_test"].lower() not in {"yes","true","1","no","false","0"}: raise ValueError("include_test must be yes/no")
            if test:
                requested+=1
                if unit in units:raise ValueError("Only one prespecified test junction per independent unit")
                units.add(unit)
            valid=a in lens and b in lens and p is not None and q is not None and 1<=p<=lens[a] and 1<=q<=lens[b]
            resolved=r["resolved"].lower() in {"yes","true","1"}
            au={"unit":unit,"junction_id":jid,"ascertainment":r["ascertainment"],"design_note":r["design_note"],"status":"descriptive_only"}
            if not valid or not resolved:
                au["status"]="unresolved_or_invalid";audit.append(au);continue
            for name,ft in features.items():
                h1=hits(ft,a,p-1,radius,lens);h2=hits(ft,b,q-1,radius,lens)
                desc.append({"unit":unit,"junction_id":jid,"chrom1":a,"pos1":p,"chrom2":b,"pos2":q,"feature":name,
                             "hit_bp1":int(h1),"hit_bp2":int(h2),"hit_either":int(h1 or h2),"test_requested":test})
            if test:
                if a!=b or q<=p or r["event_type"].upper()!="DEL" or not r["design_note"].strip() or not r["eligible1_bed"] or not r["eligible2_bed"]:
                    au["status"]="test_requires_simple_ordered_deletion_and_documented_matched_masks";audit.append(au);continue
                asc=r["ascertainment"]
                g0,g1=integer(r["anchor_start"]),integer(r["anchor_end"])
                if g0 is None or g1 is None or not 1<=g0<=g1<=lens[a]:raise ValueError("Invalid ascertainment anchor")
                left=read_bed(resolve(r["eligible1_bed"],junction_path.parent),lens).get(a,[])
                right=read_bed(resolve(r["eligible2_bed"],junction_path.parent),lens).get(a,[])
                delta=q-p
                feasible=feasible_starts(left,right,delta,(g0-1,g1),asc,lens[a])
                au["feasible_starts"]=span(feasible)
                if not contains(feasible,p-1):au["status"]="observed_pair_not_in_null"
                elif span(feasible)<min_starts:au["status"]="insufficient_matched_positions"
                else:
                    au["status"]="eligible";eligible.append((a,p-1,delta,feasible))
            audit.append(au)
        if requested!=len(eligible):
            results=[{"status":"test_skipped_invalid_prespecified_units","n_independent_units":len(eligible)}]
        elif len(eligible)<min_units:
            results=[{"status":"test_skipped_too_few_independent_units","n_independent_units":len(eligible)}]
        else:
            rng=random.Random(seed)
            # Convert feature overlaps into legal start intervals once. This
            # preserves the observed distance between endpoints on every draw.
            starts={}
            for name,ft in features.items():
                for i,(c,p,delta,feasible) in enumerate(eligible):
                    expanded=merge([(max(0,a-radius),min(lens[c],b+radius)) for a,b in ft.get(c,[])])
                    starts[name,i]=merge(expanded+[(a-delta,b-delta) for a,b in expanded])
            obs={n:sum(contains(starts[n,i],p) for i,(c,p,d,f) in enumerate(eligible)) for n in features}
            sums={n:0 for n in features};ge={n:0 for n in features}
            for _ in range(reps):
                draw_positions=[draw(rng,f) for c,p,d,f in eligible]
                for n in features:
                    k=sum(contains(starts[n,i],x) for i,x in enumerate(draw_positions))
                    sums[n]+=k;ge[n]+=k>=obs[n]
            for n in features:
                expected=sums[n]/reps
                results.append({"feature":n,"n_independent_units":len(eligible),"observed_units":obs[n],"expected_units":expected,
                                "observed_over_expected":obs[n]/expected if expected else None,"empirical_p_upper":(ge[n]+1)/(reps+1),
                                "permutations":reps,"seed":seed,"status":"exploratory_conditional_null"})
            for r,q in zip(results,bh([r["empirical_p_upper"] for r in results])):r["BH_q"]=q
    write_table(output/"junction_feature_overlaps.tsv",desc,DESC)
    write_table(output/"matched_background_audit.tsv",audit,AUDIT)
    write_table(output/"breakpoint_enrichment.tsv",results,RESULT)
    return results
