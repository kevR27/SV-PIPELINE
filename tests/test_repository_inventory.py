"""Repository-wide static dependency inventory; inspect all tracked text sources.

A reference is not proof of production execution. Distinguish workflow-reachable
utilities, documented standalone utilities, and test-only/unreferenced files.
This is conservative: dynamic paths and external invocations require review.
"""
from pathlib import Path
import collections
import re
import subprocess
import unittest

ROOT=Path(__file__).resolve().parents[1]
TEXT_SUFFIXES={".py",".R",".r",".smk",".yaml",".yml",".md",".sh",".txt",".json"}
CODE_SUFFIXES={".py",".R",".r",".smk",".sh"}

def inventory():
    try:
        paths=[ROOT/p for p in subprocess.check_output(["git","ls-files","-z"],cwd=ROOT).decode().split("\0") if p]
    except (OSError,subprocess.CalledProcessError):
        paths=[p for p in ROOT.rglob("*") if p.is_file() and not any(x.startswith(".") or x=="__pycache__" for x in p.relative_to(ROOT).parts)]
    files=[p.relative_to(ROOT).as_posix() for p in paths if p.is_file()]
    texts={}
    for path in paths:
        if path.is_file() and (path.suffix in TEXT_SUFFIXES or path.name.startswith("Snakefile")) and path.stat().st_size<=5*1024*1024:
            texts[path.relative_to(ROOT).as_posix()]=path.read_text(encoding="utf-8",errors="replace")
    scripts=[p for p in files if p.startswith(("scripts/","plots/","r_plots/")) and Path(p).suffix in CODE_SUFFIXES]
    resources=[p for p in files if p.startswith(("envs/","reference/","PANEL_OA/","config/")) or "/validation/" in p]
    refs={}
    for p in scripts+resources:
        name=Path(p).name
        # Exact filename plus explicit Python import. Avoid arbitrary mentions
        # of common stems, which can falsely make an orphan look used.
        pattern=re.compile(r"(?<![A-Za-z0-9_])"+re.escape(name)+r"(?![A-Za-z0-9_.])")
        imports=re.compile(r"(?m)^\s*(?:from\s+"+re.escape(Path(p).stem)+r"\s+import\b|import\s+"+re.escape(Path(p).stem)+r"(?:\s|,|$))") if p.endswith(".py") else None
        refs[p]={q for q,s in texts.items() if q!=p and q!="tests/test_repository_inventory.py" and (pattern.search(s) or (imports and imports.search(s)))}
    workflow={p for p in texts if p.startswith(("snakemake_pipelines/",".github/workflows/")) and (Path(p).suffix in CODE_SUFFIXES or Path(p).name.startswith("Snakefile") or p.endswith(".yml") or p.endswith(".yaml"))}
    reachable=set(workflow)
    while True:
        next_set=reachable|{p for p in refs if refs[p]&reachable}
        if next_set==reachable:
            break
        reachable=next_set
    for p in scripts+resources:
        parents=refs[p]
        if p in reachable:
            kind="WORKFLOW"
        elif any(q.endswith(".md") for q in parents):
            kind="DOCUMENTED"
        elif any(q.startswith("tests/") for q in parents):
            kind="TEST_ONLY_OR_INDIRECT"
        elif parents:
            kind="INDIRECT_OR_UNREACHABLE"
        else:
            kind="NO_STATIC_REFERENCE"
        print(f"INVENTORY {kind} {p} <- {', '.join(sorted(parents)) or '-'}")
    counts=collections.Counter(p.split("/")[0] if "/" in p else "root" for p in files)
    print("INVENTORY TOTAL",len(files),"tracked files;",len(texts),"text files scanned;",len(scripts),"utilities;",len(resources),"resources;",dict(sorted(counts.items())))
    return files,texts

class RepositoryInventoryTests(unittest.TestCase):
    def test_inventory_and_static_python_path_references(self):
        files,texts=inventory()
        known=set(files)
        # Explicit paths embedded in production scripts and workflow files.
        # Historical documentation/tests can deliberately name deleted files.
        # Resolve the shared directory variables used in the active Snakefiles.
        directory_map={"SCRIPTS":"scripts","PLOTS":"plots","R_PLOTS":"r_plots","CONDAENV":"envs"}
        for path,body in texts.items():
            if not path.startswith("snakemake_pipelines/") or path.endswith(".md"):
                continue
            for match in re.finditer(r'\b(SCRIPTS|PLOTS|R_PLOTS|CONDAENV)\s*\+\s*["\']/?([\w.-]+\.(?:py|R|yaml|yml))["\']',body):
                target=directory_map[match.group(1)]+"/"+match.group(2)
                self.assertIn(target,known,f"{path} refers to missing {target}")
        for path,body in texts.items():
            if path.startswith(("tests/","docs/","reference/","PANEL_OA/")) or path.endswith(".md"):
                continue
            if not (path.startswith(("scripts/","plots/","r_plots/","snakemake_pipelines/")) or path.startswith(".github/workflows/")):
                continue
            for match in re.finditer(r"(?<![\w/])((?:scripts|plots|r_plots)/[\w.-]+\.(?:py|R))(?![\w.])",body):
                target=match.group(1)
                # CI asserts that former samplot scripts do not exist.
                if path.startswith(".github/") and "samplot" in target:
                    continue
                self.assertIn(target,known,f"{path} refers to missing {target}")

if __name__=="__main__":
    unittest.main()
