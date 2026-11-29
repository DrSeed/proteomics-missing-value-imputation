# Proteomics Missing-Value Imputation

> In label-free proteomics a missing value usually means "too low to see", not "unknown". Your imputation method decides which proteins look interesting.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated label-free intensities by `demo.py`: where the missing values really sit, how biased each imputation is, and what each does to "on/off" proteins that vanish in one condition.

## Why This Exists

Data-dependent label-free proteomics routinely leaves 20-40% of the intensity matrix empty, and most of that is *missing not at random* (MNAR): low-abundance peptides drop below detection. Imputation methods quietly assume one story or the other. Mean and kNN imputation assume values are missing at random. Left-censored methods (MinProb, half-minimum) assume they're low. This repo simulates intensity-dependent missingness and scores four common methods on what you actually care about.

## What the Demo Measures

| Metric | Question |
|--------|----------|
| RMSE / bias of imputed values | Are the filled-in numbers close to the truth? |
| DE AUC (proteins with gaps) | Can a t-test still rank true changes above non-changes? |
| On/off fold change | When a protein is missing in an entire group, is the change preserved? |

## What You'll See

- **Protein mean and kNN** give the most accurate numbers and the best overall ranking here, but they **erase on/off proteins**: if a protein is missing in every treated sample, mean imputation fills them with the control values and the difference disappears.
- **MinProb** (Perseus-style, left-shifted draws) is biased low and adds noise, but keeps on/off proteins visible.
- **Half-minimum** is the most biased of all. Its large on/off fold changes come from a fixed, arbitrary value, not from data.

## When NOT to Use This

- **DIA or TMT data** have far less missingness, and different missingness patterns. Re-check before borrowing these conclusions.
- **Production analysis.** Consider methods that model missingness directly (for example msqrob2, proDA or limpa) instead of imputing at all.
- **Heavy filtering first.** Requiring valid values in most samples changes which proteins any of this applies to. Report the filter.

## The Uncomfortable Truth

No imputation method is right for both kinds of missingness. Handle on/off proteins separately, report how many values were imputed, and never present imputed intensities as measurements.

## Further Reading

- Lazar C. et al. "Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies." Journal of Proteome Research (2016).
- Tyanova S. et al. "The Perseus computational platform for comprehensive analysis of (prote)omics data." Nature Methods (2016).
- Troyanskaya O. et al. "Missing value estimation methods for DNA microarrays." Bioinformatics (2001).
