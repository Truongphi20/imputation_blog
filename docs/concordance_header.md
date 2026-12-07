---
numbering:
    math: true
---

(concordance-section)=
# Concordance

## Introduction

Genotype concordance is a crucial step for evaluating the effectiveness of an imputation method. This step compares original genotypes with their estimates after the data undergoes downsampling (masking true genotypes) and imputation processes

Among the various concordance metrics available, Pearson correlation ($r^2$) is a straightforward and descriptive choice. Additionally, Minor Allele Frequency (MAF), which reflects variant rarity, has been empirically shown to strongly impact imputation accuracy, particularly for rare variants [@rubinacciEfficientPhasingImputation2021;@chanEvaluatingImputationAlgorithms2016].

To address this, `GLIMPSE2` includes a built-in `concordance` module that computes Pearson correlation matrices and dissects performance across MAF bins.

:::{tip} Tutorial command

```bash
./GLIMPSE2_concordance --input concordance.lst \
                       --min-val-dp 8 \
                       --output GLIMPSE_concordance/output \
                       --min-val-gl 0.9999 \
                       --bins 0.00000 0.00100 0.00200 0.00500 0.01000 0.05000 0.10000 0.20000 0.50000 \
                       --af-tag AF_nfe \
                       --thread 4

```

Command explanation:

- `--input`: The table of input files including 4 columns of region, site, true, and estimate files   
- `--min-val-dp`: Minimum read depth (DP field) required for a site in the validation (true) data.
- `--output`: Prefix or destination directory path for output files. 
- `--min-val-gl`: The minimum of the Genotype likelihood (GL) inferred from the Phred likelihood (PL) field in true data
- `--bins`: Allele frequency bin thresholds used for grouping variants in $r^2$ calculations.
- `--af-tag`: INFO tag name in the site file containing the allele frequencies used for MAF binning
- `--thread`: Number of CPU threads for multi-threading

:::

## Method

In general, the estimated file is compared against a true file containing known ground-truth genotypes. Evaluated variants are restricted to the intersection of the estimate, true, and site files (deliberately defining the target positions).

![](./static/evaluate_methods.png)

Concordance can be evaluated along two axes: sample-wise, where genotype pairs are evaluated per sample across all variants, and bin-wise, where variants are grouped into MAF bins inferred from the site file and evaluated across all samples.

```{math}
:label: pearson-coeffi
\begin{cases}
\begin{aligned}

\text{cov}(x,y) &= \frac{1}{n-1}\sum_{i=1}^n{(x_i - \bar{x})(y_i - \bar{y})} \\
\sigma^2(x) &= \frac{1}{n-1}\sum^{n}_{i=1}(x_i - \bar{x})^2 \\
r &= \frac{\text{cov}(x,y)}{\sigma(x) \cdot \sigma(y)}

\end{aligned}
\end{cases}
```

To measure similarity between the estimated values ($x$) and ground-truth values ($y$), both of length $n$, the [Pearson correlation](https://en.wikipedia.org/wiki/Pearson_correlation_coefficient) is employed.

The primary performance metric is the squared correlation coefficient, $r^2 \in [0,1]$ (Equation [](#pearson-coeffi)). Formally, $r$ is the ratio of sample covariance $\text{cov}(x,y)$ to the product of individual sample standard deviations $\sigma(x)$ and $\sigma(y)$, measuring deviations from their respective means $\bar{x}$ and $\bar{y}$. An $r^2$ value closer to 1 indicates stronger agreement between the imputed and true genotypes.

In practice, $r^2$ is calculated online via Welford's algorithm to circumvent memory and numerical overflow constraints.

:::{tip} Welford algorithm

Standard calculation of the components in Equation [](#pearson-coeffi) presents a technical bottleneck. Computing sample means requires a first pass over the entire dataset, demanding full memory storage for both vectors and risking memory or numerical overflow on large genomic datasets.

To overcome this, [Welford's online algorithm](https://en.wikipedia.org/wiki/Algorithms_for_calculating_variance) incrementally updates running statistical parameters in a single pass as each new pair ($x_{k+1}, y_{k+1}$) is processed.

```{math}
:label: welford-algo
\begin{cases}
\begin{aligned}

\bar{x}_{k+1} &= \bar{x}_{k} + \frac{1}{k+1}(x_{k+1} - \bar{x}_{k}) \\
k\cdot\text{cov}_{(k+1)}(x,y) &= (k-1)\cdot\text{cov}_{(k)}(x,y) + (x_{k+1} - \bar{x}_{k})(y_{k+1} - \bar{y}_{k+1}) \\
k\cdot\sigma_{(k+1)}^2(x) &= (k-1)\cdot\sigma_{(k)}^2(x) + (x_{k+1} - \bar{x}_{k})(x_{k+1} - \bar{x}_{k+1})

\end{aligned}
\end{cases}
```

The recurrence relations in Equation [](#welford-algo) derived from Equation [](#pearson-coeffi) update the variance and covariance terms continuously:

- $\bar{x}_{k}$ and $\bar{y}_{k}$: Streaming means of the estimated and true values after processing $k$ pairs.
- $\text{cov}_{(k)}(x,y)$: Streaming covariance between $x$ and $y$ after processing $k$ pairs.
- $\sigma_{(k)}^2(x)$ and $\sigma_{(k)}^2(y)$: Streaming sample variances of $x$ and $y$ after processing $k$ pairs.

:::

Detailed descriptions and calculation methods for the metrics across all output files are provided in [](#concordance-output-file).

(concordance-output-file)=
## Concordance output files

To evaluate and analyze concordance performance, `GLIMPSE2_concordance` generates several output files:
  - `*.error.spl.txt.gz`: The matrix of comparison per sample
  - `*.error.grp.txt.gz`: The matrix of comparison per frequency-bin
  - `*.error.cal.txt.gz`: Imputation probability calibration metrics across fixed confidence bins.
  - `*.rsquare.grp.txt.gz`: Pearson correlation coefficient ($r^2$) values across MAF bins for all variants (SNPs + indels).
  - `*.rsquare.spl.txt.gz`: Pearson correlation coefficient ($r^2$) values per sample across all variants (SNPs + indels).

:::::{tab-set}
::::{tab-item} samples

In the `*.error.spl.txt.gz` file, sample-wise concordance is evaluated across three variant categories: SNPs, indels, and combined SNPs + indels. The comparison metrics (see [](#tbl:error-spl)) are written sequentially for each category.

:::{table} Header of "*.error.spl.txt.gz" output
:label: tbl:error-spl

<table>
  <thead>
    <tr>
      <th>Header</th>
      <th>Meaning</th>
      <th>Calculation method</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>id</code></td>
      <td>0-based sample index</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>sample_name</code></td>
      <td>Sample ID from VCF header</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>#val_gt_RR</code></td>
      <td>Total count of validation homozygous reference genotypes (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">Identified as the most likely genotype based on rescaled PL (Phred-scaled likelihood) triplets in the validation file</td>
    </tr>
    <tr>
      <td><code>#val_gt_RA</code></td>
      <td>Total count of validation heterozygous genotypes (0/1)</td>
    </tr>
    <tr>
      <td><code>#val_gt_AA</code></td>
      <td>Total count of validation homozygous alternate genotypes (1/1)</td>
    </tr>
    <tr>
      <td><code>#filtered_gp</code></td>
      <td>Number of records where all Genotype Probability (GP) triplet values fall below the threshold (default: 0)</td>
      <td>Evaluated based on the GP field in the estimated file</td>
    </tr>
    <tr>
      <td><code>RR_hom_matches</code></td>
      <td>Total matches for 0/0 genotypes</td>
      <td rowspan="3" style="vertical-align: middle;">Subtract genotype mismatches from total evaluated overlapping sites using estimated GP and validation GL (rescaled from PL)</td>
    </tr>
    <tr>
      <td><code>RA_het_matches</code></td>
      <td>Total matches for 0/1 genotypes</td>
    </tr>
    <tr>
      <td><code>AA_hom_matches</code></td>
      <td>Total matches for 1/1 genotypes</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>Total mismatches for 0/0 genotypes</td>
      <td rowspan="3" style="vertical-align: middle;">Count total mismatched genotypes between estimated GP and validation GL</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>Total mismatches for 0/1 genotypes</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>Total mismatches for 1/1 genotypes</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/0 genotypes (%)</td>
      <td rowspan="3" style="vertical-align: middle;">Calculate the percentage ratio of mismatches over total overlapping evaluated genotypes</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 1/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>non_reference_discordance_rate_percent</code></td>
      <td>Non-reference discordance rate (NRD, %) across non-ref genotypes (0/1 and 1/1)</td>
      <td>Calculate the ratio of non-reference mismatches to total non-reference evaluations: <code>(RA_mismatches + AA_mismatches) / (RA_evals + AA_evals) * 100</code></td>
    </tr>
    <tr>
      <td><code>best_gt_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimated discrete best-guess genotypes and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Computed online via Welford's algorithm using running means, sums of squares, and covariances of best-guess genotypes or dosages vs. true genotypes</td>
    </tr>
    <tr>
      <td><code>imputed_ds_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimated continuous alternate allele dosages (DS) and true genotypes</td>
    </tr>
  </tbody>
</table>

:::
::::

::::{tab-item} f-bins

In the `*.error.grp.txt.gz` file, bin-wise concordance is evaluated across three variant categories: SNPs, indels, and combined SNPs + indels. The comparison metrics (see [](#tbl:error-grp)) are written sequentially for each frequency bin (f-bin) within each category.

:::{table} Header of "*.error.grp.txt.gz" output
:label: tbl:error-grp
<table>
  <thead>
    <tr>
      <th>Header</th>
      <th>Meaning</th>
      <th>Calculation method</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>id</code></td>
      <td>0-based index of the f-bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>n_genotypes</code></td>
      <td>Total number of evaluated genotype pairs in the f-bin</td>
      <td>Inferred from the selected AF field in the site file to assign records into MAF bins (a,b], counting the total evaluated genotypes in each bin</td>
    </tr>
    <tr>
      <td><code>mean_AF</code></td>
      <td>Mean Minor Allele Frequency (MAF) within the f-bin</td>
      <td>Streaming average calculated via Welford's algorithm as variants are binned by MAF</td>
    </tr>
    <tr>
      <td><code>#val_gt_RR</code></td>
      <td>Total count of validation homozygous reference genotypes (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">Identified as the most likely genotype based on rescaled PL (Phred-scaled likelihood) triplets in the validation file</td>
    </tr>
    <tr>
      <td><code>#val_gt_RA</code></td>
      <td>Total count of validation heterozygous genotypes (0/1)</td>
    </tr>
    <tr>
      <td><code>#val_gt_AA</code></td>
      <td>Total count of validation homozygous alternate genotypes (1/1)</td>
    </tr>
    <tr>
      <td><code>#filtered_gp</code></td>
      <td>Number of records where all Genotype Probability (GP) triplet values fall below the threshold (default: 0)</td>
      <td>Evaluated based on the GP field in the estimated file</td>
    </tr>
    <tr>
      <td><code>RR_hom_matches</code></td>
      <td>Total matches for 0/0 genotypes</td>
      <td rowspan="3" style="vertical-align: middle;">Subtract genotype mismatches from total evaluated overlapping sites using estimated GP and validation GL (rescaled from PL)</td>
    </tr>
    <tr>
      <td><code>RA_het_matches</code></td>
      <td>Total matches for 0/1 genotypes</td>
    </tr>
    <tr>
      <td><code>AA_hom_matches</code></td>
      <td>Total matches for 1/1 genotypes</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>Total mismatches for 0/0 genotypes</td>
      <td rowspan="3" style="vertical-align: middle;">Count total mismatched genotypes between estimated GP and validation GL</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>Total mismatches for 0/1 genotypes</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>Total mismatches for 1/1 genotypes</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/0 genotypes (%)</td>
      <td rowspan="3" style="vertical-align: middle;">Calculate the percentage ratio of mismatches over total overlapping evaluated genotypes</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 1/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>best_gt_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimated discrete best-guess genotypes and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Computed online via Welford's algorithm using running means, sums of squares, and covariances of best-guess genotypes or dosages vs. true genotypes</td>
    </tr>
    <tr>
      <td><code>imputed_ds_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimated continuous alternate allele dosages (DS) and true genotypes</td>
    </tr>
  </tbody>
</table>
:::
::::

::::{tab-item} c-bins

In the `*.error.cal.txt.gz` file, calibration concordance is evaluated across three variant categories: SNPs, indels, and combined SNPs + indels. The metrics (see [](#tbl:error-cal)) are written sequentially for each calibration bin (c-bin) within each category.

:::{table} Header of "*.error.cal.txt.gz" output
:label: tbl:error-cal
<table>
  <thead>
    <tr>
      <th>Header</th>
      <th>Meaning</th>
      <th>Calculation method</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>id</code></td>
      <td>0-based index of the calibration bin (c-bin)<br>(fixed 100 bins, width = 0.01)</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>start_bin</code></td>
      <td>Lower bound of the confidence bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>end_bin</code></td>
      <td>Upper bound of the confidence bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>avg_bin</code></td>
      <td>Midpoint of the calibration bin</td>
      <td><code>avg_bin = (start_bin + end_bin)/2</code></td>
    </tr>
    <tr>
      <td><code>RR_hom_matches</code></td>
      <td>Total matches for homozygous reference genotypes (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">Subtract genotype mismatches from total evaluated overlapping sites using estimated GP and validation GL (rescaled from PL)</td>
    </tr>
    <tr>
      <td><code>RA_het_matches</code></td>
      <td>Total matches for heterozygous genotypes (0/1)</td>
    </tr>
    <tr>
      <td><code>AA_hom_matches</code></td>
      <td>Total matches for homozygous alternate genotypes (1/1)</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>Total mismatches for 0/0 genotypes</td>
      <td rowspan="3" style="vertical-align: middle;">Count total mismatched genotypes between estimated GP and validation GL</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>Total mismatches for 0/1 genotypes</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>Total mismatches for 1/1 genotypes</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/0 genotypes (%)</td>
      <td rowspan="3" style="vertical-align: middle;">Calculate the percentage ratio of mismatches over total overlapping evaluated genotypes</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 0/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches_rate_percent</code></td>
      <td>Mismatch rate percentage for 1/1 genotypes (%)</td>
    </tr>
    <tr>
      <td><code>all_mismatches_rate_percent</code></td>
      <td>Overall discordance rate across all three genotypes (%)</td>
      <td>Calculate the percentage ratio of total mismatches to total matches genotypes: <code>(total_mismatches / total_matches) * 100</code></td>
    </tr>
  </tbody>
</table>
:::

::::

::::{tab-item} bin-wise rsquare

The `*.rsquare.grp.txt.gz` file contains Pearson correlation metrics derived from frequency-bin (f-bin) concordance across all variant types (SNPs and indels combined). [](#tbl:rsquare.grp) details the column definitions in order.

:::{table} Column definitions for "*.rsquare.grp.txt.gz" output
:label: tbl:rsquare.grp
<table>
  <thead>
    <tr>
      <th>Column order</th>
      <th>Meaning</th>
      <th>Calculation method</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>1</td>
      <td>0-based index of the frequency bin (f-bin)</td>
      <td>-</td>
    </tr>
    <tr>
      <td>2</td>
      <td>Total number of evaluated genotype pairs (SNPs + indels)</td>
      <td>Records are binned by MAF (a,b] inferred from the site file AF field, and total evaluated genotypes per bin are counted</td>
    </tr>
    <tr>
      <td>3</td>
      <td>Mean MAF of variants within the f-bin</td>
      <td>Streaming mean computed via Welford's algorithm as records are assigned to bins</td>
    </tr>
    <tr>
      <td>4</td>
      <td>Squared Pearson correlation (r-square) between estimated discrete best-guess genotypes and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Calculated online via Welford's algorithm using running means, sums of squares, and covariances of best-guess genotypes or dosages vs. true genotypes</td>
    </tr>
    <tr>
      <td>5</td>
      <td>Squared Pearson correlation (r-square) between estimated continuous alternate allele dosages (DS) and true genotypes</td>
    </tr>
  </tbody>
</table>
:::

::::

::::{tab-item} sample-wise rsquare

The `*.rsquare.spl.txt.gz` file contains Pearson correlation metrics derived from sample-wise concordance across all variant types (SNPs and indels combined). [](#tbl:rsquare.spl) details the column definitions in order.

:::{table} Column definitions for "*.rsquare.spl.txt.gz" output
:label: tbl:rsquare.spl
<table>
  <thead>
    <tr>
      <th>Column order</th>
      <th>Meaning</th>
      <th>Calculation method</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>1</td>
      <td>Sample ID from VCF columns</td>
      <td>-</td>
    </tr>
    <tr>
      <td>2</td>
      <td>Squared Pearson correlation (r-square) between estimated discrete best-guess genotypes and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Calculated online via Welford's algorithm using running means, sums of squares, and covariances of best-guess genotypes or dosages vs. true genotypes</td>
    </tr>
    <tr>
      <td>3</td>
      <td>Squared Pearson correlation (r-square) between estimated continuous alternate allele dosages (DS) and true genotypes</td>
    </tr>
  </tbody>
</table>
:::

::::

:::::

## Summary

To summarize, `GLIMPSE2 concordance` evaluates imputation performance by comparing estimated and true genotypes side by side across both samples and allele frequency bins.

By leveraging Welford's algorithm, the concordance tool efficiently scales to massive genomic datasets without heavy memory overhead, while also taking full advantage of multi-threading. Crucially, users should note that streaming online algorithms can accumulate minor round-off errors over millions of iterations.

As a core evaluation metric, the squared Pearson correlation coefficient ($r^2$) serves as the primary indicator of similarity between true genotypes and estimated best-guess genotypes or alternate allele dosages.