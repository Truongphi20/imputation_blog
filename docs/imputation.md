---
numbering:
    math: true
    figure: true
---

# Imputation

## Introduction

:::{tip} Tutorial command

```bash
GLIMPSE2_phase \
    --bam-file ./commands/glimpse2/GLIMPSE/tutorial/NA12878_1x_bam/NA12878.bam \
    --reference ./test_data/1000GP_chr22_1_17316413.bin \
    --output ./test_data/imputed_chr22_1_17316413.bcf
```  

Command explanation:

- `--bam-file`: The mapped file contains low-coverage reads.   
- `--reference`: The data structure of reference panel prepared in binary format.  
- `--output`: The path of the imputed output (accompanied with a coverage stat). 

:::

## Method

Initially, [raw genotype likelihood](#genotype-likelihood) of samples is estimated from reads in the bam file. At which, two set of criteria are utilized to discard poor alignment and artifacts, retain primary alignment location of reads, and assess alignment direction of pair-end reads. From that, genotypes of sample are estimated by pileups of bases on qualified aligned reads at specific variant positions in the reference panel.       

The [phasing loops](#phasing-loops) is conducted to gradually improving the genotype estimates by performing two schemas of Gibbs sampling powered by forward-backward (FB) algorithm, a solution for Hidden Markov Model. In which, reference haplotypes are transition states and alleles on samples serve as emission observed with the transitions representing for haplotype recombination occuring within state haplotypes. 

While the first schema phasing sample haplotypes by weighted sampling at each site using allele likelihood from FB algorithm, the second schema performes diplotype imputation estimating transition likelihood of allele segments to enhance the linkage of estimates and fine-tune genotypes estimated. Throughout the loops, haplotype states are consistently updated using sparse PBWT algorithm to select highly relevent states with new recaribrated sample haplotypes. 

Finally, the ultimate genotype propabilities and allele likelihood are used to derive attributes in the output file (see [](#output-attributes)).

## Summary
