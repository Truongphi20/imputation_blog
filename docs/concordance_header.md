# Concordance

## Method


## Headers of concordance output files

File "*.error.spl.txt.gz": Genotype concordance by sample (SNPs/indels/(SNPs + indels))

| Header                                  |  Meaning                 |  Calculation method  |
| :--------                               | :------------            | :------------------  |
|  `id`                                   | 0-based index of samples |                      |
|  `sample_name`                          | SampleID by VCF columns  |                      |
|  `#val_gt_RR`                           |                          |                      |
|  `#val_gt_RA`                           |                          |                      |
|  `#val_gt_AA`                           |                          |                      |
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