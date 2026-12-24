# Composition audit

Use a source table that includes the cells removed by the filters. The script separates the change caused by selecting a subset from the change caused by running the annotator on that subset.

## Examples

Run from this directory with Python 3.9 or later. Choose a fresh output directory each time.

```sh
python test_audit.py
python composition_audit.py examples/hatje.tsv --rna-only --keep primary --after main_after --compare-keep alt --compare-after alt_after --out results/rna
python composition_audit.py examples/kwok.tsv --keep primary --after main_after --compare-keep alt --compare-after alt_after --pairs examples/pairs.tsv --out results/paired
```

The [Hatje example](https://doi.org/10.5281/zenodo.15373124) covers 21 preparations after excluding platelets. The [Kwok example](https://doi.org/10.5281/zenodo.7924238) covers 48 blood samples and nine ordered pairs. Both use grouped counts derived from CC BY 4.0 data. See [expected outputs](../expected) for the two runs.

## Input

The reader accepts CSV, TSV and their gzip-compressed forms. A row represents one source cell or a group of cells identical in all decision fields.

| Column | Meaning |
|---|---|
| `sample` and `cell` | Unique key within a file. A sample can contain many cell keys. |
| `call` | Source assignment, one of `target`, `other`, `reject`. |
| `keep` | Retention flag. Use 1/0 or true/false. Pass another column name with `--keep`. |
| `count` | Optional positive integer multiplicity. Defaults to one. |
| `reference` | Optional independent classification, one of `positive`, `negative`, `unknown`. Use `--rna-only` to ignore it. |

Use `--after COLUMN` for assignments recalculated after filtering. Without this option source calls stay fixed. Supply the second mask with `--compare-keep` and optionally a second call column with `--compare-after`. Reclassified calls are required only for retained cells. A pairs file contains `pair`, `acute` and `recovery`. Use a separate row for each pair and use each sample at most once.

## Reading the output

In `first.csv` and `second.csv`, rejected cells stay in the denominator. The source fraction plus `selection_pp` and `reclassification_pp` equals the final estimate. These differences are in percentage points. A large RNA shift alone cannot tell whether agreement with an independent measurement improved.

Recovery uses all source positives. Conditional recovery uses only retained positives. The false-positive rate uses all retained negatives. Inspect rejected negatives as well, since a method can make few errors by leaving many cells unassigned.

With P positives and N negatives among n cells, the unknown cells allow any target fraction between P/n and 1 − N/n. The code tests the final call fraction against this interval for the source and retained populations separately. Equality at an endpoint counts as compatible. Without retained negatives the retained upper bound is one. These bounds depend on the reference assignments and do not measure sampling uncertainty.

In `paired.csv` each change is recovery minus acute. Compression is 100 times one minus the ratio of absolute changes. Negative compression denotes expansion. A sign reversal can leave the magnitude unchanged. Ratios are undefined at a zero starting change and can be unstable near zero. Empty denominators give blank rates. The tool neither imputes cells lost before capture nor estimates a corrected fraction.
