# Independent-reference and sample-mapping audit

## Hatje: Table S3 and cached analysis disagree for donor 2

Sources are the downloaded publisher/PMC supplement `hatje/mmc1.pdf` (page 3, visually inspected) and the checksum-verified author notebook `hatje/evaluation_all_merged_bbknn.ipynb` (cells 54, 61, 66, 71, 78, 82). No author code was executed.

For donor 2, Table S3 gives RBC-depleted neutrophil percentages as flow 13.1, 10x 3-prime 38.66, Flex 45.46, Parse 13.1. The notebook reports flow 36.4, 10x 3-prime 13.1, Flex 38.66, Parse 45.46. The analogous PBMC values in the notebook are flow 0.39, 10x 0.72, Flex 0.81, Parse 2.85, whereas Table S3 starts at 0.72 and ends at 0.72. Other donor-2 cell types show the same apparent shift/duplication pattern. This is a source discrepancy; it was not inferred from our model outputs.

The notebook RBC-depleted values reproduce Table S2's published MAEs after rounding: 26.39, 3.70 and 5.12 percentage points. This supports use of the explicit notebook source, but is not a new validation of our methods. The Methods describe averaging three flow replicates, while the displayed notebook uses medians. Preserve this distinction.

Primary feasibility reference: the explicitly printed author notebook flow medians with cell indices retained, including 36.4 and 0.39 for donor 2. Report sensitivity excluding donor 2 and the conflict with printed S3. Do not silently replace or average conflicting sources. The two referenced original flow files are `23_018_flow_cytometry_vs_scRNA-seq.knit.csv` and `20220711_HIVE_table_new.txt`; they are not individual files in the inspected Zenodo root record or raw matrix archive. Notebook DataFrame displays expose only 20 columns plus an ellipsis. The exact neutrophil-gate technical replicate column is not visible there. Do not reconstruct it from CD15-positive totals.

The unannotated matrix has 753,435 rows in 21 sample preparations. HIVE has 14,782 rows with missing `Donor`; the author notebook explicitly remaps its `Donor1/2/3_WB_D0_HIVE` sample IDs to donors A/B/C, distinct from donors 1/2/3 in other platforms. Default grouping originally omitted missing donor fields during inspection; the saved inventory now uses `dropna=False` and preserves every row. Some auxiliary BARCODE fields are missing; the unique matrix row identifier remains available. Do not drop those rows on the auxiliary field.

The downloaded annotated H5AD has 322,323 rows, and every row maps exactly to the unannotated matrix. Its `.X` has only 577 selected features and contains scaled negative values; it is not raw RNA and must not be fed to count-based QC or ordinary log-count normalization. The `.raw` layer has 14,966 features; the separately downloaded raw matrix has 14,966 by 753,435 entries with 426,545,517 stored values. The merge script uses the shared feature space across platforms. These public merged inputs are already processed/filtered; they are not all physical droplets or full per-platform feature universes. All future claims about recovery must be restricted accordingly, or use the full platform archives when required.

## Kwok: correct public version and actual biological units

The old Zenodo record 7723202 lacks barcode/feature files. The authors explicitly direct users to version 1.1; the latest-version API resolves to 7924238. All seven whole-blood files from that version were downloaded with matching MD5 values. RNA/ADT barcode order, metadata order, all RNA library sums, and all detected-gene counts match exactly.

There are 48 sample IDs, comprising 26 acute sepsis, 9 convalescent, 7 post-cardiac-surgery and 6 healthy samples: 39 unique participants, not 48 independent patients or 39 sepsis patients. Each `_CONV` ID has a matching acute ID and consistent age/sex. Six of nine pairs change processing batch; three retain batch D. Future paired analyses must show this dependence and the same-batch sensitivity without treating those three as a fully powered validation.

The public proteins include CD15, CD16, CD14, CD10 and other lineage markers, but not CD66b or isotype controls. Joint TotalVI/RNA-assisted author annotations are not independent protein-only truth. Protein-only adjudication and uncertainty are needed. Public clinical Table 1 reports group-level SOFA and mortality, not patient-level outcome keys. SRSq is expression-related and must not be described as an independent clinical endpoint. Acute-to-convalescent status is a usable longitudinal endpoint.

## ABC physical sorting: exact IDs, maturation and partial mapping

GSE149938 provides 7,643 expression rows and six physical-sort barcode lists with 9,328 entries. Exactly 5,714 list entries match expression rows; 3,614 listed barcodes have no expression row and 1,929 expression rows are outside these lists. Do not rename barcodes to force matches.

The 485 matched neutrophil-lineage cells come from two explicit aliases, nBM1 and nBM2. Only 103 are matureN (50 and 53); the remaining 382 are proN/myeN/metaN. These cannot all be labeled mature neutrophils. There are 5,229 matched entries in other sorted lineages, including progenitors; mature negative-control subsets must be specified separately. The source's 21 total healthy donors cannot be reported as 21 neutrophil donors. Supplementary Figure 1 and supplemental Methods verify physical CD45/CD33/CD11b/CD16 neutrophil-stage sorting and independent B/T/NK/monocyte gates.

## Atherosclerosis: proteins are inside the GEX matrix

GSE253904 has 24 GSM records but only 18 expression matrices. Six paired ADT GSM records say supplementary file NONE because the corresponding GEX matrix contains both 36,601 RNA rows and 283 antibody rows (274 markers and nine isotypes). All six have CD66b, CD15, CD16, CD14, CD193 and lymphoid markers. The six multimodal samples include five symptomatic and one asymptomatic patient; the twelve RNA-only samples do not acquire protein truth by imputation. RNA QC must exclude antibody counts. Tissue dissociation and rarity remain limitations.

## COVID-19: use the matrix's own cell universe and preparation labels

GSE161918's downloaded Seurat object contains 411,902 cells, 32,738 RNA features and 192 measured CITE features (188 markers plus four isotypes). The GitHub annotation CSV has 438,490 entries; do not substitute its larger denominator. The object includes 151,446 sorted and 260,456 unsorted cells. Sorted non-naive lymphocyte enrichments must not be pooled into a PBMC composition estimate.

The object includes 47 subject aliases (33 COVID and 14 healthy) and four deceased COVID participants. Author Granulocytes labels in this object number 826, occurring in 16 subjects (10 COVID), all in batch B2. Mixed/doublet labels are separate. This is a protein-reference and transfer challenge, not a currently certified neutrophil mortality cohort or a whole-blood composition benchmark. The published final analysis may use fewer patients than the supplied object; final eligibility requires the original exclusions to be reconciled.
