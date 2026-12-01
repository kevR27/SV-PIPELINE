#!/usr/bin/env python3
"""Retrieve reported human gene–phenotype associations from a local Monarch KG.

This module supplies annotations only. Exact HGNC symbols take precedence
over synonyms; ambiguous mappings are never resolved by arbitrary ordering.
Only direct HGNC-to-HPO gene/phenotype edges are used; no model-organism
traversal or semantic similarity calculation is performed.
"""
import argparse
from collections import defaultdict
import csv
import re
import sys

csv.field_size_limit(sys.maxsize)
FIELDS = [
    "gene_symbol", "hgnc_id", "hpo_id", "hpo_label", "association_category",
    "association_predicate", "source", "human_association", "hon_seed_role",
    "optic_neuropathy_anchor", "mitochondrial_syndromic_context",
    "gene_mapping_method",
]
SUMMARY_FIELDS = [
    "MONARCH_HUMAN_HPO_STATUS", "MONARCH_HGNC_ID",
    "MONARCH_GENE_MAPPING_METHOD", "MONARCH_HPO_IDS",
    "MONARCH_CORE_HON_HPO_IDS", "MONARCH_PATIENT_HPO_IDS",
    "MONARCH_OPTIC_ATROPHY_ASSOCIATION", "MONARCH_MATCHED_HPO_EVIDENCE",
]


def load_genes(path):
    with open(path, encoding="utf-8") as handle:
        return sorted({line.strip().upper() for line in handle
                       if line.strip() and not line.startswith("#")})


def load_anchors(path):
    anchors = {}
    with open(path, encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            hpo = str(row.get("hpo_id", "")).strip()
            if not re.fullmatch(r"HP:\d{7}", hpo):
                continue
            role = str(row.get("hon_seed_role") or "").strip().upper()
            # Preserve the historical unlabelled-seed convention, but do
            # not convert an explicitly non-core role into a core HON term.
            anchors[hpo] = {"role": role or "CORE_OCULAR_HON",
                            "label": row.get("hpo_label", "")}
    return anchors


def collect_associations(genes, anchors, nodes_path, edges_path):
    genes = sorted({str(g).strip().upper() for g in genes
                    if str(g).strip() not in {"", "."}})
    query = set(genes)
    exact, aliases = defaultdict(set), defaultdict(set)
    hpo_labels = {}
    with open(nodes_path, encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"id", "name"}.issubset(reader.fieldnames or []):
            raise ValueError("Monarch node file requires id and name columns")
        for row in reader:
            ident = row.get("id", "")
            if ident.startswith("HGNC:"):
                names = {str(row.get(k) or "").strip().upper()
                         for k in ("symbol", "name")}
                for name in names & query:
                    exact[name].add(ident)
                for alias in str(row.get("synonym") or "").split("|"):
                    alias = alias.strip().upper()
                    if alias in query:
                        aliases[alias].add(ident)
            elif ident.startswith("HP:"):
                hpo_labels[ident] = row.get("name", "")

    mapping, methods, by_hgnc = {}, {}, defaultdict(set)
    for gene in genes:
        ids = exact[gene] or aliases[gene]
        if len(ids) == 1:
            ident = next(iter(ids))
            mapping[gene] = ident
            methods[gene] = "EXACT_SYMBOL" if exact[gene] else "UNIQUE_SYNONYM"
            by_hgnc[ident].add(gene)
        elif ids:
            methods[gene] = "AMBIGUOUS_HGNC_MAPPING"
        else:
            methods[gene] = "NO_HGNC_MAPPING"

    rows, seen, found = [], set(), set()
    with open(edges_path, encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"subject", "object", "category", "predicate"}.issubset(reader.fieldnames or []):
            raise ValueError("Monarch edge file lacks required association columns")
        for edge in reader:
            category = edge.get("category") or ""
            subject, obj = edge.get("subject", ""), edge.get("object", "")
            predicate = edge.get("predicate") or ""
            if ("GeneToPhenotypicFeatureAssociation" not in category
                    or subject not in by_hgnc or not re.fullmatch(r"HP:\d{7}", obj)):
                continue
            if (str(edge.get("negated") or "").strip().lower() in {"true", "1", "yes"}
                    or predicate.lower().split(":")[-1] in {"has_no_phenotype", "lacks_phenotype"}):
                continue
            role = anchors.get(obj, {}).get("role", ".")
            for gene in sorted(by_hgnc[subject]):
                row = {
                    "gene_symbol": gene, "hgnc_id": subject,
                    "hpo_id": obj, "hpo_label": hpo_labels.get(obj, ""),
                    "association_category": category,
                    "association_predicate": predicate,
                    "source": edge.get("primary_knowledge_source", ""),
                    "human_association": "YES", "hon_seed_role": role,
                    "optic_neuropathy_anchor": "1" if role == "CORE_OCULAR_HON" else "0",
                    "mitochondrial_syndromic_context": "1" if role == "MITO_SYNDROMIC_CONTEXT" else "0",
                    "gene_mapping_method": methods[gene],
                }
                key = tuple(row[k] for k in FIELDS)
                if key not in seen:
                    seen.add(key)
                    rows.append(row)
                    found.add(gene)

    for gene in genes:
        if gene in found:
            continue
        row = dict.fromkeys(FIELDS, "")
        row.update(gene_symbol=gene, hgnc_id=mapping.get(gene, ""),
                   human_association=("NO_HPO_ASSOCIATION" if gene in mapping
                                      else methods[gene]),
                   hon_seed_role=".", optic_neuropathy_anchor="0",
                   mitochondrial_syndromic_context="0",
                   gene_mapping_method=methods[gene])
        rows.append(row)
    return rows


def summarize_associations(rows, patient_hpo):
    """Report exact annotations without creating another phenotype score."""
    by_gene = defaultdict(list)
    for row in rows:
        by_gene[row["gene_symbol"]].append(row)
    patient_hpo = set(patient_hpo)
    summary = {}
    for gene, evidence in by_gene.items():
        associations = [r for r in evidence if r["human_association"] == "YES"]
        identifiers = {r["hpo_id"] for r in associations}
        core = {r["hpo_id"] for r in associations if r["hon_seed_role"] == "CORE_OCULAR_HON"}
        observed = identifiers & patient_hpo
        matched = core | observed
        def joined(values):
            return ";".join(sorted(values)) or "."
        evaluated = bool(evidence[0]["hgnc_id"])
        summary[gene] = {
            "MONARCH_HUMAN_HPO_STATUS": ("DIRECT_ASSOCIATIONS_REPORTED" if associations
                                         else evidence[0]["human_association"]),
            "MONARCH_HGNC_ID": evidence[0]["hgnc_id"] or ".",
            "MONARCH_GENE_MAPPING_METHOD": evidence[0]["gene_mapping_method"],
            "MONARCH_HPO_IDS": joined(identifiers),
            "MONARCH_CORE_HON_HPO_IDS": joined(core),
            "MONARCH_PATIENT_HPO_IDS": joined(observed),
            "MONARCH_OPTIC_ATROPHY_ASSOCIATION": (
                "EXACT_HP_0000648_REPORTED" if "HP:0000648" in identifiers
                else "NOT_REPORTED" if evaluated else "NOT_EVALUABLE"),
            "MONARCH_MATCHED_HPO_EVIDENCE": joined({
                "|".join([r["hpo_id"], r["hpo_label"] or ".",
                          r["source"] or ".", r["association_predicate"] or "."])
                for r in associations if r["hpo_id"] in matched}),
        }
    return summary


def annotate_ranked_rows(rows, summary):
    """Attach annotations after ranking; never sort or alter a rank."""
    for row in rows:
        gene = row["GENE"]
        fallback = dict.fromkeys(SUMMARY_FIELDS, ".")
        fallback["MONARCH_HUMAN_HPO_STATUS"] = (
            "NO_GENE" if gene == "." else "NOT_IN_MONARCH_QUERY")
        fallback["MONARCH_OPTIC_ATROPHY_ASSOCIATION"] = "NOT_EVALUABLE"
        row.update(summary.get(gene, fallback))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--hpo-anchors", required=True)
    parser.add_argument("--nodes", required=True)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    genes = load_genes(args.genes)
    rows = collect_associations(genes, load_anchors(args.hpo_anchors),
                                args.nodes, args.edges)
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Monarch: {len(genes)} queried genes; {len(rows)} annotation rows", file=sys.stderr)


if __name__ == "__main__":
    main()
