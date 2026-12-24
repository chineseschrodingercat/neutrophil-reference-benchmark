# Selection, pruning and reference bounds

The core cohort results and the mitochondrial feature inventories were already known when this sensitivity analysis was specified. The common-feature and ribosomal-RNA contrasts had not yet been evaluated. This is a retrospective analysis.

## Units

Join the source cell keys within sample. Recheck the cell count, RNA sums, detected genes, mitochondrial numerators and both original masks. The Kwok export has 48 samples from 39 people, with nine ordered pairs. Plaque has six samples and Hatje has 21 preparations. Keep PBMC and red-cell-depleted aliquots separate. Compare non-platelet fractions with flow. The ABC matrix lacks mitochondrial features. Exclude its sorting partitions from the mitochondrial grid.

## Estimands

For a population of size n with P positives and N negatives, the feasible range is [P/n, 1 − N/n]. Evaluate the fraction of target calls among all retained cells against the source and retained ranges. Keep rejected calls in the denominator. Compare counts by integer cross-products. Report direction, distance and the minimum number of labels to relax. Repeat after allowing 1%, 5%, 10% and 20% of each corresponding class to be wrong, rounding down. A zero denominator is undefined.

Hold source predictions fixed to estimate selection. Recalculate SingleR pruning on the named masks. Partition the selection shift into contributions of excluded positives, negatives and unadjudicated cells. For each excluded cell, subtract the indicator of a source target call from the source fraction and divide by the retained count. Verify additivity per sample and per pair.

## Filters

Keep the source set, the primary rule (UMI ≥300, genes ≥200, mitochondrial fraction ≤20%) and the alternative rule (100–2,500 genes, fraction <10%) separate. The grid crosses six inclusive caps (5%, 10%, 15%, 20%, 25%, unrestricted), four UMI floors (none, 100, 300, 500), three gene floors (100, 200, 300) and three ceilings (none, 2,500, 5,000). Evaluate all 216 settings.

Additional masks change one component at a time. Check the 10% boundary, each arm of the alternative rule, the primary count minima with a strict 10% cap, omission of MT-RNR1 and MT-RNR2, and the 12 shared coding genes. Repeat with the excluded features removed from the mitochondrial denominator as well. Keep the expression matrix and original gene and UMI counts unchanged. Assess one-sided outliers beyond three scaled median absolute deviations for low log1p RNA sums, low log1p gene counts and high mitochondrial fractions. Skip and report a component with zero dispersion.

## Uncertainty

Subtract acute from convalescent within each pair. Report the three same-batch pairs separately. Average repeats within person and resample people or intact pairs 10,000 times using seed 241226. Report no interval with fewer than five units. The hypergeometric comparison holds the retained count and source calls fixed and uses the central 95% interval. Repeat the matched flow comparison without donor 2. All additional comparisons are descriptive.
