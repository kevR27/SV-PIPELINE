# SV prioritization migration: stage 1

**Keep Monarch human gene–phenotype annotation.** Remove its custom numerical
ranking only after the replacement is validated. The clinical Phenopacket
used by Genomiser is also the source of the positive HPO query for native
AnnotSV phenotype scoring. No new patient phenotype is inferred.

The configured AnnotSV 3.5.10 distribution expects Exomiser REST prioritiser
14.1.0 and the 2406 phenotype resources in its native installation
(see https://github.com/lgmgeo/AnnotSV/blob/master/Makefile).
The separately installed Genomiser 15.1.0 CLI is not proof of a functioning
AnnotSV backend. Consult the matching AnnotSV installer and inspect its
backend/Java configuration; do not substitute incompatible files.

## Validate before replacing the current ranking

From the normal SRS workflow directory or LRS postprocessing directory
(including the archived downstream workflow), request the exact output path
for a completed patient with a known phenotype-matched gene:

    <results>/<sample>/sv/annotsv/phenotype_test.tsv

Use the usual Snakefile, configuration and conda options. Start with a
Snakemake dry-run. This uses the existing merged SV VCF and the same
Phenopacket as Genomiser. Archived LRS does not schedule BAM-dependent
calling. The existing production AnnotSV TSV is untouched. Check
the log under logs/annotsv/ and verify a known phenotype-matched gene has
a plausible nonzero native Exomiser score. A positive control is required:
all missing, all invalid, all zero or no split-gene scores cause an explicit
failure of this migration gate. In ordinary production scoring after the
migration, an individual zero or missing score is valid and must be retained.

The validation TSV is a migration-only output, not a second final report.
It will be removed from the workflow after the verified phenotype run
replaces the production AnnotSV annotation.

The next stage uses the published knotAnnotSV ordering for classified CNVs
and a separate, clearly identified review order for unclassified/non-CNV SVs.
Preserve SV IDs, affected genes, gene-specific native phenotype scores,
direct vs proximity evidence, inheritance and caller/AF evidence. Do not copy
an event maximum phenotype score to every affected gene. Unknown is not
zero, and non-CNV SVs do not receive fabricated ACMG CNV classifications.
Retain existing rankings until the replacement preserves all master events
and their gene relationships and passes regression and known-case validation.


## Stage 2: validate the new event-level sorting

The shared target output is:

    <results>/<sample>/interpretation/sv_rank_test.tsv.gz

Request this exact path in either workflow. It triggers the phenotype gate
and makes a compact SV–gene review table from the **complete master VCF**.
All VCF events are retained, even if native annotation is missing. This is
a migration-only test, not yet the final integrated biological evidence table.

- CLASSIFIED_CNV: reported full-event ACMG class descending, then best
  exact split-gene Exomiser phenotype score, then OMIM morbid association.
  This follows the event-level knotAnnotSV approach; LOEUF remains a gene
  annotation, not an event-level score.
- UNCLASSIFIED_OR_NON_CNV: direct gene relationship first, then native
  phenotype score and OMIM. A gene merely spanned by an inversion is not
  considered a direct breakpoint disruption. This is an explicit research
  adaptation, not a validated clinical classifier.
- One SV rank per original VCF ID, shared by every affected gene. Rank is
  within each review group only. Ties share the same dense rank; an ID is
  used only for deterministic display. The rank-driving gene or tied genes
  are shown in PRIORITY_GENES.
- A full-row maximum phenotype score is never copied to individual genes.
  Missing or conflicting values remain unknown; a genuine zero stays zero.
- Exact original VCF ID is preferred; a coordinate fallback requires unique
  master and native identities and is not used for breakends.
- FILTER/QUAL and gene geometry are displayed. Population AF, read/caller
  support, inheritance, VEP and MitoCarta must be incorporated in the
  final evidence integration and technical review; do not use this compact
  validation output for clinical conclusions or discard other source evidence.

The remaining migration is gated on successful native scoring on a known
phenotype-matched control and adequate identity/annotation reconciliation.
Then the new order replaces existing custom rankings in one authoritative
integrated table, obsolete rules are removed, and independently confirmed
SVs are benchmarked. Do not equate annotation coverage or sort order with
diagnostic accuracy.

## Stage 3: Monarch as annotation only

The same validation table now contains direct human gene–HPO associations
from the configured local Monarch KG, including exact patient HPO matches,
core HON HPO matches and the explicitly reported HP:0000648 optic atrophy
association. Sources and predicates accompany matched HPO terms. These are
reported associations, not proof of causation. An absent edge is not proof
that a gene is unrelated to HON. Ambiguous HGNC synonyms remain unresolved;
exact symbols take precedence and one HGNC ID may map to multiple queried
symbols without losing rows. Explicitly negated edges are not treated as
positive associations. Monarch annotations are attached after sorting and
never affect the SV review rank. The legacy CLI remains callable until the
complete interpretation migration is verified.

## Read the test table

Open `interpretation/sv_rank_test.tsv.gz`. `SV_RANK` is the order within
`RANK_GROUP`. `SV_ID` identifies the original variant; `GENE` identifies the
associated gene. `PRIORITY_GENES` explains which genes determine the event order.
`ACMG_CLASS` is AnnotSV's CNV classification. `EXOMISER_HPO_SCORE` is the
native gene phenotype score, not a pathogenicity probability. `MONARCH_HON_HPO`
contains exact HON reference HPO matches. A dot means unavailable, not zero.

This test is not the final integrated table. The current pipeline remains in
place while the new ranking and evidence matching are checked on real data.
