# Statistical annotations for the main figures

This is a presentation-stage addition requested on 19 September 2026 after the completed descriptive results had been inspected. It is explanatory, not a prospectively registered confirmatory analysis. It preserves every original method, reference label, QC rule, sample and reported result.

The complete comparison family is fixed here before calculating its p values:

1. Figure 2C: pruned SingleR versus each of CT Low, CT High and M4 for protein-positive recovery, paired within 39 Kwok participants.
2. Figure 2D: the same three method comparisons for negative-control FPR, paired within the 34 participants with a usable negative reference.
3. Figure 4C: alternative QC versus frozen QC for pruned SingleR recovery-minus-acute composition changes, paired within all nine linked patients.

For Figure 2, repeat samples are averaged within participant before testing. Each comparison uses a two-sided exact paired sign test. The null is an equal probability of positive and negative nonzero within-unit differences. Differences with absolute magnitude no greater than 1e-12 are treated as numerical ties and omitted from the sign count, with both total and non-tied sample sizes recorded. The exact p value is twice the lower Binomial(n, 0.5) tail, capped at one; an all-tied comparison has p = 1. This discrete test does not treat thousands of cells as independent replicates and does not test the magnitude of the displayed mean effect.

All seven raw p values receive one Holm family-wise correction. Every planned comparison remains displayed, including nonsignificant results. Brackets use adjusted p < 0.05 (*), < 0.01 (**), < 0.001 (***), and < 0.0001 (****); ns means adjusted p >= 0.05. Exact raw and adjusted values and sign counts are retained with the figure source data. No additional comparisons are added or removed after viewing these p values.

The descriptive distributions, effect sizes and existing bootstrap intervals remain primary quantitative context. No brackets are added to protein-distribution illustrations, technical thinning, three-donor flow comparisons or two-alias physical positive controls. Their captions do not claim statistical significance. The same-batch patient flag is changed from an asterisk to a dagger to prevent confusion with significance stars.

The tests condition on the current operational references and cohort. They do not isolate the effect of algorithm from reference choice or establish a clinical causal effect. The nine-patient QC contrast concerns a computational change applied to the same paired measurements; its test does not estimate whole-blood ground truth.
