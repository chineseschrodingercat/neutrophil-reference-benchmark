# Reproducing the analysis

## Two execution levels

The two repository-root examples reproduce the figures and displayed statistics directly from small archived numerical inputs. They need no downloaded models or large count matrices. Figure inputs are measured/derived values from the cited source datasets, not simulated data.

The original biological analysis additionally requires the public counts, metadata, frozen model files and recorded Python/R environments. The release is an auditable analysis-code archive with a runnable figure/statistics example; it is not a preconfigured container.

## Prepare a working directory

Run tools/prepare_workspace.py with a destination that does not yet exist. It copies the dated analysis directories and changes only explicit C:/P003 roots in Python/R scripts. Relative imports, thresholds, model labels, tests and seeds remain intact. PATH_ADAPTATIONS.json records the old and new hashes. Historical lock hashes still identify the original sources, rather than a relocated copy.

The scripts can then be run using the copied directory structure. They reuse completed checkpoints; use a new working directory for a fresh analysis. Do not run two workers over the same unfinished sample.

## Required public inputs

Use the five accession links in the main README and the archived acquisition/sample metadata. The external benchmark takes:

- Hatje: the public raw count matrix and gene/cell metadata, author-retained annotated H5AD, and provenance-linked flow measurements. Preserve the shared 14,966-feature space and barcode mapping.
- Kwok: matched whole-blood RNA and measured ADT counts with feature, barcode, sample, patient-pair and batch metadata from Zenodo v1.1.
- ABC: the GSE149938 expression matrix and physical sorting-associated barcode lists.
- Plaque: the six GSE253904 RNA–ADT samples with measured surface proteins. The twelve RNA-only samples do not enter the protein benchmark.
- Depth challenge: the seven GSE188288 enriched-neutrophil libraries enumerated in the sample manifest. Broader historical screening entries in that manifest are not additional main-study participants.

Downloading raw files does not replace required extraction and exact barcode linkage. The preparation and audit scripts describe the required file schemas and checks.

## Exact model/reference dependencies

| Working-directory path | SHA256 |
|---|---|
| phase9_20260913/reference_model/Immune_All_Low.pkl | 290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502 |
| phase10_20260913/reference_model/Immune_All_High.pkl | a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448 |
| phase12_external_identity_20260918/reference/BlueprintEncodeData.rds | 6bbb703ae8f4cd31c99d76a2420ad824547c2a56e19be35abf795798515a23a6 |

Use the recorded CellTypist v2 models and Blueprint/ENCODE reference. A newly downloaded file with the same name is not assumed byte-identical. Preserve the recorded version and verify its hash before claiming an exact replay. Model/reference binaries are not bundled.

The Python annotation and general-processing contexts differ; environment/environment_python.json records both. R session records enumerate SingleR, scDblFinder, Matrix and Bioconductor dependencies. The historical private Rlibrary and Python deps locations may be populated explicitly, or installed packages may be supplied by the selected interpreter without changing scientific parameters.

## Main external benchmark order

From the copied phase14_orthogonal_benchmark_20260918 directory:

1. prepare_inputs.py constructs RNA matrices, QC masks and exact cell/sample metadata.
2. build_protein_reference.py constructs measured ADT references without RNA method predictions or clinical outcomes.
3. annotate_rna.py applies the frozen M4 rule and native-equivalent CellTypist calculations.
4. Rscript run_reference_methods.R 0 1 runs native SingleR and sample-partitioned scDblFinder using one scheduling group. The priority script is an alternative scheduling path, not a different method.
5. aggregate_results.py and summarize_inference.py generate composition, performance, patient-pair and bootstrap summaries.
6. add_diagnostics.py, decompose_filter_effects.py, diagnose_annotation_losses.py and label_semantic_sensitivity.py generate the separately labeled explanatory analyses.
7. export_figure_data.py exports panel-level values; verify_phase14.py and audit_singleR_native.R perform original accounting/native-API checks when their full input/checkpoint set is present.

Phase12 supplies the separate enriched-library/depth benchmark. The selected M4 rule is already frozen in Phase11. Its historical training-grid selection is not rerun on external cohorts.

## Release validation

The release preserves primary rule files and small numerical inputs. The publication packaging process checked Python syntax, source-file hashes, regenerated all six graphical outputs, and recomputed all seven sign tests. The large count-matrix annotation pipeline was not executed again solely for packaging. Original model/reference hashes and native-API verification records remain part of provenance.
