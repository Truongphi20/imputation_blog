---
numbering:
    math: true
---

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

In general, the estimate file produced from imputation is compared with true file, whose known correct genotypes. The checked variants are the overlap of the estimate, true, and the site file (which mainly defines evaluated variant positions).

![](./static/evaluate_methods.png)

There are two directions for this approach: samples-wise where each genotype pairs of each sample is evaluated, and bin-wise which bins variants by its MAF value inferred from the site file and evaluate the pairs of genotypes in each bin. 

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

To particularly evaluate the identity level of two corresponding lists on the estimate and the true files ($x$ and $y$ correspondingly, same length $n$), [Pearson correlation](https://en.wikipedia.org/wiki/Pearson_correlation_coefficient) matrix is employed. 

The key indicator that introduces correlation level is coefficient $r^2 \in [0,1]$, the formula shown by Equation [](#pearson-coeffi). It is the ratio of the covariate $\text{cov}(x,y)$ representing intersecting covariance to partitial variance obtained by standard deviation $\sigma(x)$ and $\sigma(y)$ dedicating deviates from mean $\bar{x}$ and $\bar{y}$. The larger $r^2$, the more likely identical two lists would be.

In practice, $r^2$ computation is performed by Welford algorithm to discard computational limitation.

:::{tip} Welford algorithm

There is a techninical limitation while computing the compositions of the $r$ formula shown in Equation [](#pearson-coeffi). Looping through the lists to compute mean beforehand (demainds the storage of whole list for execution) is required, before delivering targeted compositions. It causes overflowing when tackling a large dataset. 

To address this issue, [Welford's online algorithm](https://en.wikipedia.org/wiki/Algorithms_for_calculating_variance) introduces another approach by updating the current values of compositions when a new $k$-th element ($k\ge1$) added to the list.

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

Equation [](#welford-algo) of the algorithm derrived from arithmetic transformations of Equation [](#pearson-coeffi) features updates of r-square componients when a new pair of evaluation being added. Denotes:

- $\bar{x}_{k}$ is the mean of estimate after adding the $k$-th pair. The formula is the same with true list mean $\bar{y}_{k}$.
- $\text{cov}_{(k)}(x,y)$ is the covariate after adding the $k$-th pair.
- $\sigma_{(k)}^2(x)$ is the variance of estimate list after adding the $k$-th pair. The formula is the same with variance of true list $\sigma_{(k)}^2(y)$.

:::

The intepretations and calculation methods of evaluation properties tucked into variety of outputs are detailed in [](#concordance-output-file). 

(concordance-output-file)=
## Concordance output files

To control and evaluate the concordance process, a several of output files is served by `GLIMPSE2_concordance`:
  - `*.error.spl.txt.gz`: Controlling the comparation by samples
  - `*.error.grp.txt.gz`: Controlling the comparation by frequency-bins
  - `*.error.cal.txt.gz`: A calibration test by default 
  - `*.rsquare.grp.txt.gz`: Collecting Pearson correlation $r^2$ from sample-wise concordance of all variants (SNPs + indels) 
  - `*.rsquare.spl.txt.gz`: Collecting Pearson correlation $r^2$ from bin-wise concordance of all variants (SNPs + indels)

:::::{tab-set}
::::{tab-item} samples

In the `*.error.spl.txt.gz` file, the sample-wise concordance is performed with three categories of variants: SNPs, indels, and both SNPs + indels. The properties of the comparision (see [](#tbl:error-spl)) is written out sequentially for each category.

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
      <td>0-based index of samples</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>sample_name</code></td>
      <td>SampleID by VCF columns</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>#val_gt_RR</code></td>
      <td>The total number of likelihood reference homologous genotype (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">Count the most likelihood genotype based on rescaled PL (Pred-score) triplet on the true file</td>
    </tr>
    <tr>
      <td><code>#val_gt_RA</code></td>
      <td>The total number of likelihood heterogeneous genotype (0/1)</td>
    </tr>
    <tr>
      <td><code>#val_gt_AA</code></td>
      <td>The total number of likelihood alternative homologous genotype (1/1)</td>
    </tr>
    <tr>
      <td><code>#filtered_gp</code></td>
      <td>The total number of records whose all genotype probability (GP) triplet are below than the threshold (fixed by 0)</td>
      <td>Counted based on the GP field on the estimate file</td>
    </tr>
    <tr>
      <td><code>RR_hom_matches</code></td>
      <td>The total matches of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;"> According to GP of estimate file, and GL (rescaled from PL) of true file, compute substraction of the total genotype overlaps and the total mismatches</td>
    </tr>
    <tr>
      <td><code>RA_het_matches</code></td>
      <td>The total matches of 0/1</td>
    </tr>
    <tr>
      <td><code>AA_hom_matches</code></td>
      <td>The total matches of 1/1</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>The total mismatches of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">According to GP of estimate file, and GL of true file, count total mismatch genotypes</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>The total mismatches of 0/1</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>The total mismatches of 1/1</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;"> Compute the ratio of mismatch over the total genotype overlaps</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/1</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>The mismatch ratio of 1/1</td>
    </tr>
    <tr>
      <td><code>non_reference_discordance_rate_percent</code></td>
      <td>The ratio of mismatches over matches of the non-reference genotypes (0/1 and 1/1)</td>
      <td>Bases on match and mismatch counts of genotypes, sum up non-reference genotypes and get the ratio</td>
    </tr>
    <tr>
      <td><code>best_gt_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS), and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</td>
    </tr>
    <tr>
      <td><code>imputed_ds_rsquared</code></td>
      <td>r-square between estimate alternative allele dosages and true genotypes</td>
    </tr>
  </tbody>
</table>

:::
::::

::::{tab-item} f-bins

In the `*.error.grp.txt.gz` file, the concordance is performed with three variant categories by frequency bins (f-bins): SNPs, indels, and both SNPs + indels. The properties of the comparision (see [](#tbl:error-grp)) is written out sequentially for each category.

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
      <td>0-based index of f-bin</td>
      <td>-</td>
  </tr>
  <tr>
      <td><code>n_genotypes</code></td>
      <td>The number of elements in the f-bin</td>
      <td>From the selected AF field in the site file, computing Minor Allele Frequency (MAF) to sort records into f-bins (format (a,b]), counting the total records in each f-bin</td>
  </tr>
  <tr>
      <td><code>mean_AF</code></td>
      <td>The mean of MAF in the f-bin</td>
      <td>MAF mean is streaming updated using Welford's algorithm while records are sorted into f-bins by MAF</td>
  </tr>
  <tr>
      <td><code>#val_gt_RR</code></td>
      <td>The total number of likelihood reference homologous genotype (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">Count the most likelihood genotype based on rescaled PL (Pred-score) triplet on the true file</td>
  </tr>
  <tr>
      <td><code>#val_gt_RA</code></td>
      <td>The total number of likelihood heterogeneous genotype (0/1)</td>
  </tr>
  <tr>
      <td><code>#val_gt_AA</code></td>
      <td>The total number of likelihood alternative homologous genotype (1/1)</td>
  </tr>
  <tr>
      <td><code>filtered_gp</code></td>
      <td>The total number of records whose all genotype probability (GP) triplet are below than the threshold (fixed by 0)</td>
      <td>Counted based on the GP field on the estimate file</td>
  </tr>
  <tr>
      <td><code>RR_hom_matches</code></td>
      <td>The total matches of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">According to GP of estimate file, and GL (rescaled from PL) of true file, compute substraction of the total genotype overlaps and the total mismatches</td>
  </tr>
  <tr>
      <td><code>RA_het_matches</code></td>
      <td>The total matches of 0/1</td>
  </tr>
  <tr>
      <td><code>AA_hom_matches</code></td>
      <td>The total matches of 1/1</td>
  </tr>
  <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>The total mismatches of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">According to GP of estimate file, and GL of true file, count total mismatch genotypes</td>
  </tr>
  <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>The total mismatches of 0/1</td>
  </tr>
  <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>The total mismatches of 1/1</td>
  </tr>
  <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">Compute the ratio of mismatch over the total genotype overlaps</td>
  </tr>
  <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/1</td>
  </tr>
  <tr>
      <td><code>AA_hom_mimatches_rate_percent</code></td>
      <td>The mismatch ratio of 1/1</td>
  </tr>
  <tr>
      <td><code>best_gt_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS), and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</td>
  </tr>
  <tr>
      <td><code>imputed_ds_rsquared</code></td>
      <td>r-square between estimate alternative allele dosages and true genotypes</td>
  </tr>
  </tbody>
</table>
:::
::::

::::{tab-item} c-bins

In the `*.error.cal.txt.gz` file, the concordance is performed with three variant categories by calibration bins (c-bins): SNPs, indels, and both SNPs + indels. The properties of the comparision (see [](#tbl:error-cal)) is written out sequentially for each category.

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
      <td>0-based index of c-bin <br>(fixed 100 bins, bin width is 0.01)</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>start_bin</code></td>
      <td>The leading edge of the c-bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>end_bin</code></td>
      <td>The trailing edge of the c-bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td><code>avg_bin</code></td>
      <td>The middle value of c-bin</td>
      <td><code>avg_bin</code> = <code>start_bin</code> + bin width/2</td>
    </tr>
    <tr>
      <td><code>RR_hom_matches</code></td>
      <td>The total matches of homologous genotype (0/0)</td>
      <td rowspan="3" style="vertical-align: middle;">According to GP of estimate file, and GL (rescaled from PL) of true file, compute substraction of the total genotype overlaps and the total mismatches</td>
    </tr>
    <tr>
      <td><code>RA_het_matches</code></td>
      <td>The total matches of heterogeneous genotype (0/1)</td>
    </tr>
    <tr>
      <td><code>AA_hom_matches</code></td>
      <td>The total matches of homologous genotype (1/1)</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches</code></td>
      <td>The total mismatches of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">According to GP of estimate file, and GL of true file, count total mismatch genotypes</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches</code></td>
      <td>The total mismatches of 0/1</td>
    </tr>
    <tr>
      <td><code>AA_hom_mismatches</code></td>
      <td>The total mismatches of 1/1</td>
    </tr>
    <tr>
      <td><code>RR_hom_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/0</td>
      <td rowspan="3" style="vertical-align: middle;">Compute the ratio of mismatch over the total genotype overlaps</td>
    </tr>
    <tr>
      <td><code>RA_het_mismatches_rate_percent</code></td>
      <td>The mismatch ratio of 0/1</td>
    </tr>
    <tr>
      <td><code>AA_hom_mimatches_rate_percent</code></td>
      <td>The mismatch ratio of 1/1</td>
    </tr>
    <tr>
      <td><code>all_mismatches_rate_percent</code></td>
      <td>The mismatch-per-match ratio of all three genotypes</td>
      <td>Compute the ratio of mismatches over matches of all three genotypes</td>
    </tr>
  </tbody>
</table>
:::

::::

::::{tab-item} bin-wise rsquare

The `*.rsquare.grp.txt.gz` file obtains Pearson correlation information from f-bin-wise concordance in term of both SNP + indel variants. The table [](#tbl:rsquare.grp) introduces the meaning of the columns in order.

:::{table} Meaning of columns in of the "*.rsquare.grp.txt.gz" output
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
      <td>0-based index of f-bin</td>
      <td>-</td>
    </tr>
    <tr>
      <td>2</td>
      <td>The number of total comparative pairs <br>(SNP + indels)</td>
      <td>From the selected AF field in the site file, computing Minor Allele Frequency (MAF) to sort records into f-bins (format (a,b]), counting the total records in each f-bin</td>
    </tr>
    <tr>
      <td>3</td>
      <td>MAF mean of the f-bin</td>
      <td>Streaming MAF mean using Welford's algorithm<td>
    </tr>
    <tr>
      <td>4</td>
      <td>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS), and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</td>
    </tr>
    <tr>
      <td>5</td>
      <td>r-square between estimate alternative allele dosages and true genotypes</td>
    </tr>
  </tbody>
</table>
:::

::::

::::{tab-item} sample-wise rsquare

The `*.rsquare.spl.txt.gz` file obtains Pearson correlation information from sample-wise concordance in term of both SNP + indel variants. The table [](#tbl:rsquare.spl) introduces the meaning of the columns in order.

:::{table} Meaning of columns in of the "*.rsquare.spl.txt.gz" output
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
      <td>SampleID by VCF columns</td>
      <td>-</td>
    </tr>
    <tr>
      <td>2</td>
      <td>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS), and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</td>
    </tr>
    <tr>
      <td>3</td>
      <td>r-square between estimate alternative allele dosages and true genotypes</td>
    </tr>
  </tbody>
</table>
:::

::::

:::::

## Summary

To summarize, `GLIMPSE2 concordance` evaluates imputation performance by comparing estimate and true genotypes side by side in the direction of samples and frequency bins. 

By applying Welford algorithm, concordance process becomes robust and handy to tackle large dataset while being enable multi-threading. Noticeably, this approach also may accumulates round-off errors throughout iterations.  

In term of evaluation matrix, Pearson correlation coefficient ($r^2$) is ultilized as a key dedicator to detect the simmilarity of genotypes and alternative dosage of estimation against true genotypes.