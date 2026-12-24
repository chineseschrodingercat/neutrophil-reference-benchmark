# Model card for the annotation comparison

## Intended use

This study compares existing annotation procedures and a fixed marker rule for research on neutrophil composition. It includes controlled refits to examine dependence on the training reference. It does not provide a deployable clinical model or claim calibration in a target patient population. The diagnostic in tool/ works on labels supplied by its user and is not itself a learned classifier.

## Models and inputs

- SingleR 2.14.2 compares expression ranks with the preserved 259-profile Blueprint/ENCODE reference, with and without sample-specific pruning. The [celldex package](https://bioconductor.org/packages/celldex/) provides the reference interface.
- CellTypist 1.7.1 uses the [Immune_All_Low and Immune_All_High](https://www.celltypist.org/models) v2 linear classifiers. The coarse model has no distinct Neutrophils class. The original accepted lineage scope, wider scope and strict test are distinct. The additional logistic fits use C = 1 and at most 500 L-BFGS iterations. The hash table identifies the frozen external files. Current hosting does not guarantee byte-identical archived versions.
- Seurat 6.0.1 projects query expression into reference components and transfers labels by anchors. scANVI in scvi-tools 1.5.3 uses a two-layer negative-binomial model with 20 latent dimensions and frozen-classifier scArches query adaptation. SingleCellNet uses pySingleCellNet 0.1.5 with 500 trees and a random rejection class. ScType uses the dated immune marker set and query-specific Leiden clusters. Its graph input uses the 2,000 Sinha-selected genes. This shares a feature-selection step with the reference-based methods. M4 requires fixed neutrophil and exclusion markers.
- No classifier uses protein labels from the evaluation specimens for fitting. Query expression is used by graph construction, transfer, adaptation and native pruning. This is an evaluation of complete workflows. It does not establish how an isolated new cell would be classified without a query context.

## Training and evaluation

Sinha supplied all cells for the shared-reference fits. Up to 2,500 cells per broad class were sampled from a separate mixed-cell object, leaving 17,926 cells. Equality of full count vectors across the 12,842 shared symbols found no exact training overlap with any of the six evaluation studies. Feature ranking used only the training data. Of 16 genes tied after the top 1,991, the recorded models include nine. The reconstruction preserves the recorded list after verifying all non-tied choices. This does not exclude shared donors or verify every observation in third-party pretraining.

Both scVI and scANVI used a 95% reference training fraction and the balance for internal validation. Epoch counts were fixed. The entire unlabelled query was used for scArches adaptation with the classifier frozen. We did not use a validation set to choose hyperparameters or perform classifier cross-validation. The six study exports were evaluated separately. The four original cohorts were already known during revision. Kaiser and Liu served as additional external assessments with the failed initial gates preserved. Secondary phenotype criteria were exploratory. Leave-out calibration for protein controls is separate from training classifiers.

## Performance and limitations

Supplementary Tables 1, 2 and 7 report source-positive recovery, false calls among retained negative controls and rejections. In Kwok, pruned SingleR recovered 146,808/148,138 positives with 6/17,327 false calls. The Sinha CellTypist refit on 2,000 predictors recovered 147,539 with 104 false calls. In Kaiser it called 475/1,421 retained exploratory T-cell controls. High recovery in one population is insufficient evidence for transfer. The 64 SingleR calls among 230 sorted NK cells remain errors with respect to the sorting labels.

The primary estimand includes all retained cells. Sensitivity to class coverage, unresolved labels, selective capture, study-specific protein backgrounds and sample composition limits interpretation. No demographic fairness assessment, clinical validation, bias correction, uniform score calibration, or general prediction of sensitivity is provided.

## Reuse

The frozen model files are not redistributed. Use the input hashes, version records and FULL_ANALYSIS.md. No independently developed foundation model or external model service is required by the diagnostic. The executed analyses used seed 241226 for sensitivity analyses. Resource information is in Supplementary Methods. Subsequent use requires independent checks of the denominator, coverage, study design and reference compatibility.
