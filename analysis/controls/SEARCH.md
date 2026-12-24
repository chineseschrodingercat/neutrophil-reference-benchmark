# Search for matched composition measurements

24 December 2026. Targeted enhancement only. The stopping rule was review of existing candidates, three queries in one batch and eligibility checks of the relevant hits. No ranking of cohorts by method performance. An eligible addition needed public human single-cell counts in an unselected leukocyte population, an independent neutrophil proportion or matched numerator and denominator, a verifiable same-draw key and explicit comparable processing. This search cannot establish that no other data exist.

Queries used

1. whole blood single-cell RNA sequencing neutrophil proportions matched blood cell counts same samples CBC differential data whole blood methods flow neutrophils scRNA-seq dataset public
2. single cell RNA sequencing quantification granulocytes neutrophils "matched" "flow cytometry" white blood proportions whole blood datasets clinical counts cells scRNA-seq peripheral public raw GEO
3. site:ncbi.nlm.nih.gov/geo whole blood neutrophil scRNA-seq blood counts differential matched blood flow CBC RNA samples leukocytes

| Source and checked evidence | Decision |
|---|---|
| [Hatje](https://doi.org/10.5281/zenodo.15373124), notebook tables, flow medians, supp. reconciliation, cell keys | Already included. Twelve red-cell-depleted preparations from six donors, including three donors repeated across three technologies. Use as a descriptive error check. Repeat without donor 2. |
| [Kaiser](https://doi.org/10.5281/zenodo.10402868), source scripts, immunophenotyping panel, integrated metadata, [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11093074/) and Table S1 | Clinical laboratory summaries exist. No individual CBC key linking the plotted laboratory values to the 17 exact library-hashtag identities was established. No plot digitisation or assumed sample order. The separate 10466854 record refers to stroke material. |
| [Kwok](https://doi.org/10.5281/zenodo.7924238), two sheets of clinical Table 1 and metadata | Group summaries without per-sample matched differentials. ADT compartments retained as before. |
| [Liu](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161918), Table S6B, CITE metadata. [GSE167363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167363), public series design | PBMC denominators cannot serve as same-draw unselected whole blood. Retain the separate Liu negative-control test. |
| [O’Connell et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11077736/), SRP429744 publication and 138-sample inventory | Matched circulating counts are useful, but the paired transcriptome is bulk. No per-cell filtering experiment can be represented. |
| [SCAHN](https://doi.org/10.1038/s41590-026-02671-8), full-text results, composition and health-record analyses | Atlas composition was derived from single-cell studies. The electronic health record blood-count analysis is a separate population. Did not establish public paired draws suitable for this comparison. |
| [GSE188288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188288), source experiment and [GSE145033](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145033), GEO series design | The original seven purified libraries have purity measurements. The second dataset is purified bulk RNA. Neither provides an eligible matched leukocyte denominator here. |
| [Sinha](https://doi.org/10.6084/m9.figshare.14330795), reference file 31562957 and metadata | Reserved for training. No reuse as independent evaluation. |
| Existing enriched and density-fraction materials | No additional public mixed sample, draw-specific composition reference or redistribution basis established. No private source files included. |

The six evaluation cohorts remain unchanged. The extra search supplies no eligible independent matched-composition series. The original technology comparison is used for error assessment, with Kaiser and Liu contributing complementary, independently measured protein endpoints. No claim of a second flow-based replication or an additional tissue study is warranted.
