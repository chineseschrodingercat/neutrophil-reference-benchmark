# Neutrophil reference benchmark

Analysis code for **Independent references reveal how neutrophil annotation and filtering reshape patient-level estimates**.

Author and maintainer: **Minhao Liu**, Department of Chemistry and Biochemistry, Texas Tech University. Contact: minhliu@ttu.edu.

The study evaluates fixed neutrophil annotation and filtering procedures against measured surface proteins, physical sorting and matched flow cytometry, then follows their effects into paired patient estimates. It combines four public reference cohorts with a separate enriched-library depth challenge.

## Quick reproduction

Python 3.10 or later is sufficient for the figure/statistics example. From the repository root:

    python -m pip install -r requirements-figures.txt
    python reproduce_statistics.py
    python reproduce_figures.py
    python tools/verify_release.py

This regenerates five main figures and a graphical abstract in SVG/PDF/PNG, together with panel source tables, using the archived small numerical inputs. Results are written under results/. The statistics example recomputes the seven paired sign tests and their Holm adjustment. It does not rerun the full RNA annotation.

Arial reproduces the manuscript typography. If unavailable, the renderer uses DejaVu Sans; numerical content is unchanged. The optional P003_FIGURE_OUTPUT environment variable selects a different output directory.

## Full analysis code

The analysis/ directories contain the executed Python and R implementations and frozen settings. The dated folder names preserve their import and file dependencies:

- phase9: shared marker panels, accepted labels and sparse-count helpers.
- phase11: the frozen M4 identity rule and its original selection implementation.
- phase12: enriched-library preparation, annotation, depth perturbation, reference preparation and native-equivalent CellTypist calculations.
- phase13: acquisition helpers and public sample/flow/sorting metadata.
- phase14: independent protein-reference construction, RNA annotation, native SingleR/scDblFinder, aggregation, patient-pair summaries, diagnostics and explanatory sensitivities.

Start with [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) for dependencies and execution order. To create a separate working copy with only Windows filesystem roots adapted:

    python tools/prepare_workspace.py --destination workspace

The original frozen sources remain unchanged in analysis/. The preparation helper records each path-only change. Install the dependencies, obtain the public matrices and exact model/reference files, and follow the documented stages before running the large analysis.

## Data sources

| Reference context | Public accession |
|---|---|
| Hatje technology/flow comparison | [Zenodo 15373124](https://doi.org/10.5281/zenodo.15373124) |
| Kwok whole-blood RNA and measured ADT | [Zenodo 7924238, v1.1](https://doi.org/10.5281/zenodo.7924238) |
| Atlas of Blood Cells physical sorting | [GSE149938](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149938) |
| Atherosclerotic-plaque RNA and measured ADT | [GSE253904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253904) |
| Enriched-neutrophil depth challenge | [GSE188288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188288) |

Small figure inputs and public sample identifiers are included for reproduction. Original sequencing matrices, model binaries, installed environments, downloaded articles and the manuscript are not redistributed here. Dataset-specific terms and attribution remain with the original sources.

## Interpretation and provenance

Protein-reference recovery, physical-sorting agreement, flow-composition error and enriched-library calling fraction are different endpoints. The code retains QC exclusions, rejected predictions, unadjudicated cells and control discordances. Primary rules are not tuned on the external benchmark results; explanatory analyses are labeled separately.

PROVENANCE.json records source hashes and the small adaptations used for release. environment/ contains the archived execution versions. RELEASE_MANIFEST.json verifies repository file integrity. Release validation rechecks the figure data and statistics; it does not represent a fresh complete rerun of the 629,185-cell pipeline.

Version: **v1.0.0**. Citation metadata are provided in CITATION.cff. The original software in this repository is released under the MIT License.
