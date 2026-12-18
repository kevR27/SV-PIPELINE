"""Resolve completed samples and existing files only; called by the thesis Snakefile."""
from pathlib import Path
import re
import yaml

def discover(config,workflow_dir):
    cfg=dict(config);src=Path(cfg["input_root"]).expanduser().resolve();out=Path(cfg["output_root"]).expanduser().resolve()
    if not src.is_dir():raise ValueError(f"Existing LRS results directory not found: {src}")
    if out==src or out.is_relative_to(src) or src.is_relative_to(out):raise ValueError("Thesis output_root must be separate from input_root (neither nested nor parent)")
    upstream=Path(workflow_dir).parent/"snakemake_pipelines/lrs/config_lrs.yaml"
    up=yaml.safe_load(upstream.read_text()) or {} if upstream.is_file() else {}
    fai=Path(cfg["reference_fai"]).expanduser()
    if not fai.is_file() and up.get("ref"):fai=Path(str(up["ref"])+".fai")
    if not fai.is_file():raise ValueError(f"Missing hg38 FAI: {fai}; set reference_fai in config.yaml")
    gtf=cfg.get("gene_gtf") or up.get("candidate_plot_gene_gtf")
    if not gtf:
        choices=sorted({p.resolve() for d in cfg.get("gtf_search_dirs",[]) if Path(d).is_dir() for p in Path(d).rglob("gencode*.gtf*") if p.is_file() and (p.name.endswith(".gtf") or p.name.endswith(".gtf.gz"))})
        preferred=[p for p in choices if re.fullmatch(r"gencode\.v\d+\.annotation\.gtf(?:\.gz)?",p.name)]
        if len(preferred)==1:choices=preferred
        if len(choices)!=1:raise ValueError(f"Set gene_gtf in config.yaml to the exact GRCh38 GTF. Discovered candidates: {[str(x) for x in choices]}")
        gtf=choices[0]
    gtf=Path(gtf).expanduser().resolve()
    if not gtf.is_file():raise ValueError(f"Missing gene GTF: {gtf}")
    cfg["reference_fai"]=str(fai.resolve());cfg["gene_gtf"]=str(gtf);cfg["input_root"]=str(src);cfg["output_root"]=str(out)
    genes=cfg["genes"]
    if not isinstance(genes,list) or not genes or any(not re.fullmatch(r"[A-Za-z0-9._-]+",g) for g in genes):raise ValueError("genes must be a nonempty YAML list of gene symbols")
    cfg["genes"]=list(dict.fromkeys(g.upper() for g in genes))
    auto=cfg["samples"]=="auto"
    if not auto and (not isinstance(cfg["samples"],list) or not cfg["samples"]):raise ValueError("samples must be auto or a nonempty YAML list")
    names=sorted(p.name for p in src.iterdir() if p.is_dir() and not p.name.startswith(".")) if auto else list(dict.fromkeys(map(str,cfg["samples"])))
    found={};skipped={}
    required=["small","sv"]+(["results"] if cfg.get("require_final_results",True) else [])
    for sample in names:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+",sample) or sample in {".",".."}:raise ValueError(f"Unsafe sample name: {sample}")
        paths={}
        overrides=cfg.get("sample_input_overrides",{}).get(sample,{})
        for kind,templates in cfg["inputs"].items():
            options=[overrides[kind]] if overrides.get(kind) else templates
            if isinstance(options,str):options=[options]
            for template in options:
                path=Path(template.format(sample=sample)).expanduser()
                if not path.is_absolute():path=src/sample/path
                if path.is_file() and path.stat().st_size>0:
                    paths[kind]=str(path.resolve());break
            else:paths[kind]=None
        missing=[kind for kind in required if not paths.get(kind)]
        if missing:
            if not auto:raise ValueError(f"{sample}: missing required files {missing}")
            skipped[sample]=missing;continue
        found[sample]=paths
    if not found:raise ValueError(f"No completed samples found. Missing inputs: {skipped}")
    cfg["samples"]=found;cfg["skipped_samples"]=skipped
    return cfg
