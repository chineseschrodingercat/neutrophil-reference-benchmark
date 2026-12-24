# Reconstructing results from public studies

The quick checks in [README.md](README.md) run without a network connection after installing the dependencies. To reconstruct the analyses from study deposits, work in a fresh copy of the repository and run each command from the directory named in its section. Use a short path on Windows. Several scripts resume completed partitions, so avoid reusing a directory across different inputs.

## Environments

The small replay and the annotation environments are separate.

- General processing used 64-bit Python 3.13.5, NumPy 2.4.3, pandas 2.3.3, SciPy 1.16.3, scikit-learn 1.7.2, h5py, requests, threadpoolctl and an Excel reader for the published supplement. See environment/annotation/environment_python.json for the earlier annotation packages.
- Use R 4.6.1 with SingleR 2.14.2, scDblFinder 1.26.7, SingleCellExperiment, BiocParallel, SummarizedExperiment, Matrix and jsonlite for the native controls. Use R 4.6.2 with Seurat 6.0.1, SeuratObject 5.4.0, HGNChelper 0.8.16, fitdistrplus 1.2-6, clue and the packages imported by the upstream ScType scripts for mapping. R packages may be supplied through the library search path. For the filtering analysis, set RSCRIPT to the matching Rscript executable if it is not on PATH.
- For feature selection, scANVI, SingleCellNet, graph construction and CellTypist refits, use a separate Python environment matching environment/models/ml_versions.txt. Include scikit-misc for variable-gene selection, Faiss, Leiden, pySingleCellNet and CellTypist. The reference run used PyTorch 2.9.0 with CUDA 12.8 on an RTX 5080. Differences in random number libraries, GPU kernels or graph search can affect retraining. No test labels were used to select a seed or stopping point.
- Check [external files and hashes](environment/input_hashes.tsv) against the original deposits. Model filenames can persist across releases. The checksums identify the versions used here. Use trusted sources for R and Python model objects.

## Original cohorts

The paths in the external file inventory are relative to analysis/. The [study guide](DATA_GUIDE.md) describes the observation units. Use the original compressed files when checking input hashes.

1. Place Immune_All_Low.pkl and Immune_All_High.pkl in analysis/markers/reference_model/. The marker rule and marker sets are in the same analysis module. See [model specifications](MODEL_CARD.md) for reference sources. The [specification inventory](analysis/specifications.json) distinguishes original analysis records from the corresponding English documentation packaged with these scripts.
2. For Figure 2a,b, work in analysis/depth. Use the seven GSE188288 records GSM5676978 through GSM5676984. Run download_sources.py or supply the seven original .h5 files in source_raw/ and run the same command to check their hashes. Supply the original BlueprintEncodeData.rds in reference/ or prepare the object with prepare_R_reference.R and check its version. In a new installation create runtime/Rlibrary first and install BiocManager and the dependencies. A newly downloaded reference may differ. Run the following commands in order, using the CellTypist environment for annotate_locked.py and the native SingleR environment for the R step.

       python -B download_sources.py
       python -B prepare_matrices.py
       python -B annotate_locked.py
       python -B export_R_inputs.py
       Rscript --vanilla run_enriched.R
       python -B aggregate_benchmark.py

   The export includes both reduced-depth matrices. The analysis holds the 43,643 full-depth eligible cells fixed and exports 28 rows for Figure2_A.tsv and 84 for Figure2_B.tsv in tables/.
3. In analysis/studies obtain the public files with the paths shown in environment/input_hashes.tsv. The download_jobs files give source URLs and filenames. Where applicable, use python download_public.py download_jobs_kwok.json or transfer the files individually. The hash table includes optional provenance files. Do not infer group assignments from filenames alone.
   - For Hatje, place raw.tar.gz and annotated.all_merged.h5ad in hatje/. Extract raw/matrix.mtx as hatje/raw_matrix.mtx and the three raw/*.tsv members into hatje/raw_metadata/ with their original basenames. Keep evaluation_all_merged_bbknn.ipynb for checking the published flow table. The two audited reference summaries in audit/ preserve the matched flow medians and the cached preparation fractions.
   - Use all seven Kwok v1.1 matrix, barcode, feature and metadata files in kwok/. The supplied acute and recovery links are in audit/kwok_acute_recovery_pairs.tsv. The two published spreadsheets provide accompanying clinical and antibody information. The metadata, RNA and ADT keys must remain in their original order.
   - For ABC, put the GSE149938 count matrix and the compressed sorting and barcode lists in abc_atlas/. Keep the explicit sort and sample aliases. The exact map used by the benchmark is in audit/abc_sort_identity_map.tsv. The original ABC and Kwok metadata checks are in audit_metadata.py.
   - In atherosclerosis/ place the 18 Matrix Market, feature and barcode files for the six records with ADT measurements in audit/atherosclerosis_sample_inventory.tsv. Use the exact basenames in the input hash table. Run python -B plaque_inputs.py. This produces the six audit/*_ADT_counts.tsv.gz files from the triplets. No family SOFT or additional RNA-only libraries are needed.
4. In analysis/benchmark run prepare_inputs.py and build_protein_reference.py, then annotate_rna.py in the original annotation environment and Rscript --vanilla run_reference_methods.R 0 1 with the native R packages. Leave BENCHMARK_SAMPLES unset. A complete export contains 99 RNA partitions, 54 per-sample protein assignments and 629,185 source cells. Run aggregate_results.py and summarize_inference.py followed by add_diagnostics.py, decompose_filter_effects.py, diagnose_annotation_losses.py and label_semantic_sensitivity.py. The two tables used by the filtering analysis are read directly from tables/.

Run python -B check_inputs.py from analysis/ to verify the method specifications, marker rule, reference checksums and sample manifests. After placing all inputs, including the additional studies below, run python -B check_inputs.py --all in the same directory to validate the actual external files.

## Additional RNA filters

After the original cohort tables are available, run these commands in analysis/quality.

    python -B run_native.py
    python -B analyse.py
    python -B summarise.py
    python -B verify.py

The first step uses two local R workers. Alternatively run Rscript native.R 0 1 for one worker. The grid crosses six mitochondrial caps, four UMI minima, three gene minima and three maxima. All 216 grid settings use fixed source labels. The nominal alternative filter is strict at 10%. The supplementary filters additionally address marker sets and sample-specific outliers.

## External blood cohorts and training data

Run these commands in analysis/annotation unless a different directory is given.

1. From Zenodo 10402868 place the two raw sepsis H5s and process.R under the sibling external/Kaiser_10402868 directory. Run python -B download_kaiser.py. It validates sepsis_final.Rds in sources/ and creates sources/kaiser_confirm.json, which is required by extract_kaiser.R. If you already have the verified-size RDS, place it there before this command to avoid a download. Run kaiser_prepare.py, demux.R, kaiser_sets.py Recon, extract_kaiser.R and kaiser_linkage.py in that order. Verify agreement for all 18,229 cells before proceeding. Do not count reconstructed and author frames twice.
2. In analysis/studies/covid19 place the original GSE161918_AllBatches_SeuratObj.rds.gz, the paper’s mmc6.xlsx and the A1 metadata RData from [the NIAID repository](https://github.com/niaid/covid19-time-resolved/tree/3c913758f92e7492ff901f8d011ef2caebafedef). Retain the names in the input hash table. Run audit_covid_object.R in analysis/studies, then liu_public_keys.R, extract_liu.R and extract_dsb.R in analysis/annotation. The A1 metadata subset has 78 PBMC rows and is used for timing cross-checks only. The analysis frame is defined by the deposited object with 76 unsorted records, verified against S6B and S6C. Never infer eligibility by subtracting two rows from the A1 subset.
3. Place Figshare file 31562957 under sources/ with the prefixed filename in the hash table, or use download_sinha.py 31562957. Run export_ref.R. Use the three files from the [ScType source revision](https://github.com/IanevskiAleksandr/sc-type/tree/630e15cf1e51f2612eda4ad0406dfb17503fa8c9) under sources/. Keep the upstream headers and applicable terms. The recorded source hashes describe the local text line endings.
4. Run prepare_data.py ref liu kwok plaque abc hatje, followed by prepare_R.py Training Liu KaiserRecon Kwok Plaque Abc Hatje. In the ML environment run feature_train.py. Confirm 12,842 common genes and 2,000 training-selected genes. The normalized variances place 1,991 genes strictly above the cutoff and 16 at the cutoff. The order within the tie may vary with numerical software. The script verifies the training statistics and membership outside the tie before using the recorded nine of these 16. It retains the runtime selection separately in audit/hvg_selection_runtime.tsv and records any changes in audit/hvg_resolution.json. Keep environment/models within the repository in this working copy. Run profile_overlap.py. Check that no exact training count vector occurs among the evaluation cells.
5. Run gates.py Liu KaiserRecon, liu_audit.py and liu_bridge.py. The original background experiment in kaiser_audit.py KaiserRecon is expected to stop at the minimum support check. It is preserved as a failed analysis. The separate kaiser_pooled.py KaiserRecon checks that failure and calculates the secondary controls. Read the locked protocol and amendments before interpreting them.

## Four methods and shared reference

Use the same six prefixes in the order shown. Use the original annotation Python for baseline_ct.py and the native R environment for baseline_sr.R. Here python and Rscript denote the interpreter for the current step.

    Rscript baseline_sr.R Liu KaiserRecon
    python baseline_ct.py Liu KaiserRecon
    Rscript map_seurat.R Liu KaiserRecon Kwok Plaque Abc Hatje
    python run_ml.py scanvi Liu Plaque Abc Kwok Hatje
    python run_ml.py scanvi KaiserRecon
    python run_ml.py scn Liu Plaque Abc Kwok Hatje
    python run_ml.py scn KaiserRecon
    python graph.py Liu KaiserRecon Kwok Plaque Abc Hatje
    Rscript run_sctype.R Liu KaiserRecon Kwok Plaque Abc Hatje
    python ct_secondary.py Liu KaiserRecon Kwok Plaque Abc Hatje
    python evaluate.py KaiserRecon Liu Kwok Plaque Abc Hatje
    python evaluate.py --ctref KaiserRecon Liu Kwok Plaque Abc Hatje
    python summaries.py KaiserRecon Liu Kwok Plaque Abc Hatje
    python make_key_tables.py
    python verify_predictions.py
    python external_qc.py

The scANVI workflow includes scArches query adaptation. The additional CellTypist fit is a reference control. The exported counts retain rejections. Run python -B make_strata.py from analysis/ to generate the joint count files in analysis/derived/.

## Mechanism and diagnostic controls

Run the following commands in analysis/controls. Use the machine learning environment for ct_controls.py and the SingleR environment for the R scripts. Each uses the count matrices prepared above. The diagnostic reads the implementation in the top-level tool/ directory and generates fresh aggregated examples in analysis/controls/tool/examples/.

    python prepare.py
    python ct_controls.py
    Rscript sr_controls.R
    python abc_trace.py
    Rscript header_sensitivity.R
    python compare.py
    python refit_gate.py
    python clinical_audit.py
    python diagnostic_validation.py

The training controls and parameter comparisons are retrospective. Inspect the failed gates and the scope of each independent measurement before combining results. For details see [selection and pruning](analysis/quality/PROTOCOL.md), [external evaluation](analysis/annotation/PROTOCOL.md) and [model controls](analysis/controls/PROTOCOL.md).
