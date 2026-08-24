# Concordance

## Method


## Headers of concordance output files

File "*.error.spl.txt.gz": Genotype concordance by sample (SNPs/indels/(SNPs + indels))

| Header                                  |  Meaning                 |  Calculation method  |
| :--------                               | :------------            | :------------------  |
|  `id`                                   | 0-based index of samples |          -           |
|  `sample_name`                          | SampleID by VCF columns  |          -           |
|  `#val_gt_RR`                           | The total number of likelihood reference homologous genotype (0/0)   | Count the most likelihood genotype based on rescaled PL (Pred-score) trios |
|  `#val_gt_RA`                           | The total number of likelihood heterogenous genotype (0/1)           |          ///         |
|  `#val_gt_AA`                           | The total number of likelihood alternative homologous genotype (1/1) |          ///         |
|  `#filtered_gp`                         |                          |                      |
|  `RR_hom_matches`                       |                          |                      |
|  `RA_het_matches`                       |                          |                      |
|  `AA_hom_matches`                       |                          |                      |
|  `RR_hom_mismatches`                    |                          |                      |
|  `RA_het_mismatches`                    |                          |                      |
|  `AA_hom_mismatches`                    |                          |                      |
|  `RR_hom_mismatches_rate_percent`       |                          |                      |
|  `RA_het_mismatches_rate_percent`       |                          |                      |
|  `AA_hom_mimatches`                     |                          |                      |
|  `non_reference_discordanc_rate_percent`|                          |                      |
|  `best_gt_rsquared`                     |                          |                      |
|  `imputed_ds_rsquared`                  |                          |                      |  