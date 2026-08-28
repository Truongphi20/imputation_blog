# Concordance

## Introduction

## Method

::::::{tip} Headers of concordance output files
:::::{tab-set}
::::{tab-item} Samples
File "*.error.spl.txt.gz": Genotype concordance by sample (SNPs/indels/(SNPs + indels))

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
      <td><code>AA_hom_mimatches</code></td>
      <td>The mismatch ratio of 1/1</td>
    </tr>
    <tr>
      <td><code>non_reference_discordanc_rate_percent</code></td>
      <td>The ratio of mismatches over matches of the non-reference genotypes (0/1 and 1/1)</td>
      <td>Bases on match and mismatch counts of genotypes, sum up non-reference genotypes and get the ratio</td>
    </tr>
    <tr>
      <td><code>best_gt_rsquared</code></td>
      <td>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</td>
      <td rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS) of MAF, and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</td>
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
File "*.error.grp.txt.gz": Genotype concordance by frequency bins (SNPs/indels/(SNPs + indels))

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

File "*.error.cal.txt.gz": Genotype concordance by calibration bins (SNPs/indels/(SNPs + indels))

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
File "*.rsquare.grp.txt.gz": r-squared per frequency bin (SNPs + indels)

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
      <th>1</th>
      <th>0-based index of f-bin</th>
      <th>-</th>
    </tr>
    <tr>
      <th>2</th>
      <th>The number of total comparative pairs <br>(SNP + indels)</th>
      <th>From the selected AF field in the site file, computing Minor Allele Frequency (MAF) to sort records into f-bins (format (a,b]), counting the total records in each f-bin</th>
    </tr>
    <tr>
      <th>3</th>
      <th>MAF mean of the f-bin</th>
      <th rowspan="3" style="vertical-align: middle;">Streaming mean, sum of square (SS) of MAF, and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</th>
    </tr>
    <tr>
      <th>4</th>
      <th>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</th>
    </tr>
    <tr>
      <th>5</th>
      <th>r-square between estimate alternative allele dosages and true genotypes</th>
    </tr>
  </tbody>
</table>
:::

::::

::::{tab-item} sample-wise rsquare
File "*.rsquare.spl.txt.gz": r-squared per sample (SNPs + indels)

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
      <th>1</th>
      <th>SampleID by VCF columns</th>
      <th>-</th>
    </tr>
    <tr>
      <th>2</th>
      <th>Squared Pearson correlation coefficient (r-square) between estimate and true genotypes</th>
      <th rowspan="2" style="vertical-align: middle;">Streaming mean, sum of square (SS) of MAF, and coefficient of estimate genotypes / alter allele dosages and true genotypes using Welford's algorithm and computing r-square</th>
    </tr>
    <tr>
      <th>3</th>
      <th>r-square between estimate alternative allele dosages and true genotypes</th>
    </tr>
  </tbody>
</table>
:::

::::

:::::
::::::

## Summary