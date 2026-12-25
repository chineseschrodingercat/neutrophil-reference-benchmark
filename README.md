# Neutrophil reference benchmark

How much does a reported neutrophil fraction change when a filter removes other cells? This repository follows the same cells through RNA filtering, annotation and sample-level estimation. It compares the estimates with antibody measurements, sorting labels and matched flow measurements across six human single-cell studies.

**Independent references reveal how neutrophil annotation and filtering reshape compositional estimates for individual patients**

## Try a paired comparison

The [diagnostic](tool/README.md) uses only the Python standard library (Python 3.9 or later). Run from the project root and choose an empty output directory.

```sh
python tool/composition_audit.py tool/examples/kwok.tsv --keep primary --after main_after --compare-keep alt --compare-after alt_after --pairs tool/examples/pairs.tsv --out results/paired
```

Each filter produces one row per sample. Open `results/paired/paired.csv` to compare the nine convalescent-minus-acute changes. The primary filter gives nine decreases and the alternative gives three. All nine source protein intervals include zero. This example measures sensitivity to processing choices. It cannot establish a clinical trajectory.

For data without independent cell labels, use the RNA-only example.

```sh
python tool/composition_audit.py tool/examples/hatje.tsv --rna-only --keep primary --after main_after --compare-keep alt --compare-after alt_after --out results/rna
python tool/test_audit.py
```

## Reproduce the figures and statistics

Use a fresh Python 3.13 environment for the numerical checks. The diagnostic itself has no package dependencies.

```sh
python -m pip install -r requirements.txt
python replay.py --figures
```

The script checks the example outputs, the seven Holm-adjusted paired tests and the 216 filter settings in each external blood cohort. It writes five main figures, two supplementary figures and their numerical inputs under `results/`. Omit `--figures` to skip rendering. Matplotlib uses Arial when available and DejaVu Sans otherwise. Keep assertions enabled.

The additional sample-level checks use the joint counts in **Supplementary Software 1**. In the extracted software directory, run `python replay.py --full --figures`. This verifies 9,405 sample comparisons and 482,760 rows from the fixed-label filter grid. To use the repository scripts with the extracted tables, set `BENCHMARK_DATA` to the absolute path of the supplement's `data` directory. The summary calculations use saved calls. Training and inference from expression matrices have separate requirements.

The default run also checks the 21 Hatje preparations against the source RNA labels and verifies ABC retention from the physical sorts. The results in results/metrics/abc_retention.tsv cover the 14 sorting partitions. The file results/metrics/hatje_flow_reference.tsv shows how the two reported values for donor 2 affect the five-point warning. The main analysis uses the notebook value (36.4%). The sensitivity analysis uses the value in Supplementary Table S3 of the source study (13.1%). Both use non-platelet denominators for flow comparisons. The separate RNA-label retention table includes platelets.

## Analysis guide

| Question | Code and inputs |
|---|---|
| Which cells have an independent reference? | [Study inventories](analysis/studies) and [protein and sorting comparisons](analysis/benchmark) |
| How does read depth affect recovery? | [Seven enriched libraries](analysis/depth) |
| What changes when cells are removed or labels reassigned? | [Selection and pruning](analysis/quality) and [composition diagnostic](tool) |
| How do annotation methods transfer? | [Seurat, scANVI, SingleCellNet and ScType](analysis/annotation) and [model specifications](MODEL_CARD.md) |
| Why do predictions differ? | [Matched features, label definitions, score differences and depth controls](analysis/controls) |

See [full reconstruction](FULL_ANALYSIS.md) for command order, environments and source-file checks. The [data guide](DATA_GUIDE.md) defines the denominators and links the [source studies](SOURCES.txt). Input matrices, third-party weights and full cell metadata remain with their depositors.

## Citation and reuse

The [citation file](CITATION.cff) lists the software author. Please record the commit used for your analysis. The [MIT licence](LICENSE) applies to the software. Data and third-party resources retain their original terms.
