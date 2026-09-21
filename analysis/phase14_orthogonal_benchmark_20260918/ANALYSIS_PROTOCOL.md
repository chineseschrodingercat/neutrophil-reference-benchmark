# Phase 14: independent-reference benchmark, version 1

Created before new RNA predictions or reference-vs-method comparisons on these cohorts. This is a dated analysis lock, not prospective registration. Phase 13 already inspected author fractions, sample counts and metadata. Primary priority: Hatje + Kwok; key controls: ABC + plaque. All previous phases remain unchanged.

## Units, domains and inputs

- Hatje: 21 preparations, 6 donors (1–3 across three technologies and two preparations; A/B/C separately for HIVE). Use raw integer counts mapped exactly to the 322,323 author-retained barcodes. The wider 753,435-row export receives QC/loss accounting but is not silently called a clean cell population. Main matched-flow denominator is the author-retained non-platelet compartment; all author-retained barcodes are an explicit denominator sensitivity. This domain uses source annotation for sample eligibility, not as identity truth. The shared 14,966-feature intersection limits original-platform QC reconstruction. Preserve author cached flow medians, donor-2-excluded sensitivity and all platform failures. No inference that annotation can restore uncaptured cells.
- Kwok: 272,993 provided cells, 48 samples, 39 participants, 9 acute/convalescent pairs. Protein-only adjudication is constructed without reading RNA values, RNA predictions, author cell labels or clinical outcomes. Six pairs change batch; three do not.
- ABC: 7,643 provided cells; exact barcode matches to physical sorting. Primary positives are matureN (103); metaN/myeN/proN (382) are separately reported. Primary negatives: naiB, memB, regB, CD4T, CD8T, kineNK, toxiNK, claM, interM, nonM. Other stages and unmapped cells are retained with no invented truth.
- Plaque: only the six measured RNA/ADT samples (26,226 cells) enter protein-reference tests. All six are reported; the symptom split is not a clinical contrast.

## Frozen RNA comparisons

M4_anchor, corrected CellTypist Low/High with the frozen model files and native shared-feature semantics, and SingleR Blueprint/ENCODE classic differential markers with default fine tuning and pruning. Sum duplicate exact gene symbols; never normalize protein features as RNA. Retain every label and rejection.

Evaluate three separately named domains: provided_cell_set (source-preprocessed baseline, no new filter), frozen_QC (UMI >=300, detected genes >=200, mitochondrial fraction <=20%), and P12_relaxed_QC (100 <= genes <=2500, mitochondrial fraction <10%, no added UMI threshold). The latter was source-compatible for the Phase-12 study; it is NOT claimed to be source-specific QC for these new studies. No threshold selection against external results. SingleR initial per-cell scores can be reused; pruning is recalculated on each sample x QC domain to preserve the original query-dependent procedure. QC failure and identity rejection remain distinct.

Run scDblFinder per technical/sample partition on frozen-QC cells; split partitions exceeding 15,000 cells by deterministic barcode hash. Preserve scores, classes and failures; do not add doublet removal to frozen main estimates. Report a singlet sensitivity where available. ABC plate-sorted data are not a droplet collision experiment; computational doublet calls are diagnostic flags only. Empty-droplet background is unavailable in these processed exports; no fabricated emptyDrops result. RNA contamination indicators and conflicting lineage panels are recorded as diagnostics, not new hard filters.

## Protein-only reference v1 (before RNA comparisons)

This is a high-confidence adjudication reference with coverage, not an infallible cell-level gold standard.

Kwok: fit one- and two-Gaussian models to log1p raw counts for each marker within each sample (seed 140918, n_init=5, max_iter=300). Accept a separable two-component marker if BIC improvement >=10, log-mean separation >=1, standardized separation >=2, smaller weight >=0.001 and both expected components >=10 cells. High: upper-component posterior >=0.95 and count >=10; low: lower-component posterior >=0.95. With a non-separable marker, counts <=1 may establish low signal, but no high calls are invented. Save all fitted distributions, thresholds and uncertainty. These algorithm parameters are fixed before reference inspection and never changed after RNA comparisons.

- Positive: CD15 high, at least one of CD16/CD10/CD11b high, and CD14/HLADR/CD19/CD56/CD8 all low.
- Negative: CD15 low and either CD4/CD8/CD19/CD56 high, or both CD14 and HLADR high. Unresolved or conflicting signals are unknown. CD64 is recorded but not a hard exclusion because activated neutrophils can express it.

Plaque: use the nine measured isotypes as a per-cell background envelope, b=max(isotype counts). A marker is high if count >=10 and count >=3*(b+1); low if count <=b+1. Positive: CD66b high, CD15 or CD16 high, and CD193/CD3/CD19/CD56/CD14/HLADR all low. Negative: CD66b and CD15 low with CD3/CD19/CD56 high, or CD14 and HLADR high, or CD193 high. Missing marker mapping or mixed lineage signals produce unknown. This conservative rule does not force all tissue cells into immune labels. Marker identities/aliases are checked exactly before use.

For both studies: report positive/negative/unknown counts, support-marker values, background and mixed-signal diagnostics. Uncertain cells remain in denominator bounds: neutrophil proportion in [positive/N, (positive+unknown)/N]. Conditional adjudicated fraction positive/(positive+negative) is explicitly coverage-dependent, not a whole-sample point truth. Protein-only rules do not consume RNA-based scDblFinder calls; RNA doublet flags provide an independent diagnostic sensitivity.

## Estimands and reporting

- Hatje: sample-level signed and absolute percentage-point composition error; donor-level aggregates, all donor points, technology/preparation strata and donor-2-excluded sensitivity. Primary comparisons use paired errors at the donor level. No pooled-cell p-values or n=21 independent-donor claim.
- Kwok/plaque: sensitivity and false-positive rate within adjudicated cells, reference coverage, QC-dependent retention, and composition error bounds. Treat QC failure as non-recovery for end-to-end sensitivity, and separately show conditional sensitivity among retained positives. SingleR rejection is not a correct negative; retain coverage and conditional specificity separately.
- Kwok: all nine recovery-minus-acute paired differences for each method/domain; protein lower/upper difference bounds and coverage-dependent adjudicated point estimate. Direction agreement only on pairs with informative bounds; comparison to conditional point directions is explicitly exploratory. Show all-nine and three-same-batch results; no mortality, SRSq or suppression optimization.
- ABC: per donor and physical subtype detection/FPR; mature vs earlier neutrophil development. Labels Granulocytes/Neutrophil-myeloid progenitor keep the pre-existing acceptance set, with exact labels visible so broad lineage calls are not relabeled mature-neutrophil accuracy.

No method or cohort is removed because it performs poorly. Main-text evidence can be prioritized for relevance and strength, but all tested conditions and results remain in the evaluation tables and supplementary evidence ledger. No new RNA rule is developed in this phase. A conditional reliability result is useful; a universal superiority claim is not required.
