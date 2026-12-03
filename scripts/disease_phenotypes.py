"""Disease-specific phenotype evidence from the existing local Monarch KG.

Only direct human gene–disease and disease–HPO edges are used. Ontology
subclass edges allow a more specific HPO annotation to satisfy a broader
query. A gene association never establishes a disease mechanism or MOI.
"""
import csv
from collections import defaultdict
from functools import lru_cache

OPTIC_ATROPHY = "HP:0000648"
DISEASE_PREFIXES = ("MONDO:", "OMIM:", "ORPHA:", "Orphanet:", "DOID:")
GENE_DISEASE_PREDICATES = {"causes", "gene_associated_with_condition", "contributes_to", "genetically_associated_with"}


def joined(values):
    return ";".join(sorted(values)) or "."


def load_disease_phenotypes(genes, nodes_path, edges_path):
    """Return exact/unique-symbol gene links, disease profiles and HPO parents."""
    names, exact, aliases = {}, defaultdict(set), defaultdict(set)
    with open(nodes_path, encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"id", "name"}.issubset(reader.fieldnames or []):
            raise ValueError("Monarch nodes require id and name")
        for row in reader:
            ident = row["id"]
            if ident.startswith("HGNC:"):
                for name in {(row.get("symbol") or "").strip().upper(), (row.get("name") or "").strip().upper()} & genes:
                    exact[name].add(ident)
                for name in {name.strip().upper() for name in (row.get("synonym") or "").split("|")} & genes:
                    aliases[name].add(ident)
            elif ident.startswith(DISEASE_PREFIXES):
                names[ident] = row["name"] or ident

    by_hgnc = defaultdict(set)
    for gene in genes:
        ids = exact[gene] or aliases[gene]
        if len(ids) == 1:
            by_hgnc[next(iter(ids))].add(gene)

    links = defaultdict(lambda: defaultdict(set))
    profiles = defaultdict(lambda: {"positive": set(), "negative": set(), "sources": set()})
    parents = defaultdict(set)
    with open(edges_path, encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"subject", "object", "category", "predicate"}.issubset(reader.fieldnames or []):
            raise ValueError("Monarch edges require subject, object, category and predicate")
        for edge in reader:
            subject, obj = edge["subject"], edge["object"]
            category = edge["category"] or ""
            predicate = (edge["predicate"] or "").split(":")[-1]
            source = edge.get("primary_knowledge_source") or "Monarch KG"
            negated = (str(edge.get("negated", "")).lower() in {"true", "1", "yes"}
                       or predicate in {"has_no_phenotype", "lacks_phenotype"}
                       or edge.get("frequency_qualifier") == "HP:0040285")
            if subject.startswith("HP:") and obj.startswith("HP:") and predicate == "subclass_of" and not negated:
                parents[subject].add(obj)
            elif (subject in by_hgnc and obj.startswith(DISEASE_PREFIXES)
                  and "GeneToDiseaseAssociation" in category
                  and predicate in GENE_DISEASE_PREDICATES and not negated):
                for gene in by_hgnc[subject]:
                    links[gene][obj].add(source + "|" + predicate)
            elif (subject.startswith(DISEASE_PREFIXES) and obj.startswith("HP:")
                  and "DiseaseToPhenotypicFeatureAssociation" in category
                  and predicate in {"has_phenotype", "has_no_phenotype", "lacks_phenotype"}):
                profile = profiles[subject]
                profile["negative" if negated else "positive"].add(obj)
                profile["sources"].add(source)
    return links, profiles, names, parents


def make_ancestor_lookup(parents):
    """Cache HPO is-a ancestors; exact match works without hierarchy edges."""
    @lru_cache(maxsize=None)
    def ancestors(term):
        found, pending = {term}, [term]
        while pending:
            for parent in parents.get(pending.pop(), ()):
                if parent not in found:
                    found.add(parent)
                    pending.append(parent)
        return frozenset(found)
    return ancestors


def enrich_models(curated, links, profiles, names):
    """Keep curated models; add one unknown-mechanism model per other disease."""
    models = [dict(model) for model in curated]
    existing = {(model["gene"], model["disease_id"]) for model in models}
    for gene, diseases in sorted(links.items()):
        for disease, sources in sorted(diseases.items()):
            if (gene, disease) not in existing:
                models.append({"gene": gene, "disease_id": disease, "moi": "UNKNOWN",
                               "mechanism": "UNKNOWN", "validity": "UNKNOWN",
                               "source": "Monarch KG:" + joined(sources),
                               "hon_relevance": "UNKNOWN", "hon_relevance_source": ".",
                               "hpo_terms": "."})
    for model in models:
        disease = model["disease_id"]
        profile = profiles.get(disease, {})
        model["disease_name"] = names.get(disease, model.get("disease_name", disease))
        model["_disease_positive"] = set(profile.get("positive", ()))
        model["_disease_negative"] = set(profile.get("negative", ()))
        model["_disease_sources"] = set(profile.get("sources", ()))
    return models


def describe_phenotype(model, observed, absent, ancestors, curated_terms):
    """Compare one disease profile, never a union of phenotypes across diseases."""
    positive = set(model.get("_disease_positive", ())) | curated_terms
    negative = set(model.get("_disease_negative", ()))
    sources = set(model.get("_disease_sources", ()))
    if curated_terms:
        source = model.get("hpo_source")
        sources.add(source if source not in {None, "", "."} else model.get("source", "CURATED_MODEL"))
    # Positive match: disease annotation is equal to or more specific than query.
    expanded = set().union(*(ancestors(term) for term in positive))
    matched = observed & expanded
    # Explicit disease exclusions apply to observed descendants of that exclusion.
    excluded = {term for term in observed if ancestors(term) & negative}
    oa_positive = OPTIC_ATROPHY in expanded
    oa_negative = bool(ancestors(OPTIC_ATROPHY) & negative)
    curated_hon = model.get("hon_relevance", "UNKNOWN")
    if (oa_positive and (oa_negative or curated_hon == "OTHER_DISEASE")) or (oa_negative and curated_hon == "SUPPORTS_HON"):
        oa = "CONFLICTING_EVIDENCE"
    elif oa_positive:
        oa = "YES"
    elif oa_negative:
        oa = "EXPLICITLY_EXCLUDED"
    elif positive:
        oa = "NO_REPORTED_MATCH"
    else:
        oa = "UNKNOWN"
    other_matches = {term for term in matched if OPTIC_ATROPHY not in ancestors(term)}
    if oa == "CONFLICTING_EVIDENCE":
        relevance = "CONFLICTING_HON_EVIDENCE"
    elif oa == "YES":
        relevance = "OPTIC_ATROPHY_AND_OTHER_HPO" if other_matches else "OPTIC_ATROPHY"
    elif curated_hon == "SUPPORTS_HON":
        relevance = "CURATED_HON_SUPPORT"
    elif other_matches:
        relevance = "OTHER_PATIENT_HPO"
    elif positive or oa == "EXPLICITLY_EXCLUDED" or curated_hon == "OTHER_DISEASE":
        relevance = "NO_REPORTED_MATCH"
    else:
        relevance = "UNKNOWN"
    return {
        "ALLELE_DISEASE_NAME": model.get("disease_name", model.get("disease_id", ".")),
        "ALLELE_DISEASE_OPTIC_ATROPHY_MATCH": oa,
        "ALLELE_DISEASE_MATCHED_PATIENT_HPO": joined(matched),
        "ALLELE_DISEASE_PHENOTYPE_RELEVANCE": relevance,
        "ALLELE_DISEASE_PHENOTYPE_SOURCE": joined(sources),
        "ALLELE_DISEASE_EXCLUDED_PATIENT_HPO": joined(excluded),
        "ALLELE_DISEASE_ABSENT_PATIENT_HPO_REPORTED": joined(absent & expanded),
    }, positive, matched, excluded
