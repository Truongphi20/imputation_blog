---
numbering:
    math: true
    figure: true
---

# Imputation

## Introduction

Genotype imputation is predicting missing genotypes of target haplotypes based on a high-density variant reference panel. Typically, imputation tags along with phasing process, when phasing inffers separated haplotypes and imputation derives final genotypes. Imputation process is able to conduct on diplotypes or separated haplotypes [@rubinacciGenotypeImputationMethods2020].

In the context of low-pass sequencing, imputation have to deal with initial probabilistic genotypes because of poor coverages and interpolate missing variants from reference panel. This requires the leverage of the reference panel to archive proper accuracy, ragging along computation cost. GLIMPS2 efficiently conducts both phasing and imputation by using modified version of Hidden Markov Model (HMM) [@li2003modeling], saving storage with altered PBWT algorithms [@durbinEfficientHaplotypeMatching2014], and reducing operation cost with linear-time sampling algorithms [@rubinacciEfficientPhasingImputation2021].        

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

While the first schema phasing sample haplotypes by weighted sampling at each site using allele likelihood from FB algorithm, the second schema performes diplotype imputation estimating transition likelihood of allele segments to enhance the linkage of estimates and fine-tune genotypes estimated. Throughout the loops, haplotype states are consistently updated using sparse PBWT algorithm to select highly relevent states with new recalibrated sample haplotypes. 

Finally, the ultimate genotype propabilities and allele likelihood are used to derive attributes in the output file (see [](#output-attributes)).

## Summary

To sumarize, the imputation process is performed by looping through phasing haplotype and adjustifying genotypes on dilotypes. Gibbs sampling while tracebacking representitive states integrating realistic uncertainty and reducing biases allows to explore alternative paths in HMM and converge to stable states. Additionally, the stratification of type variants when selecting states using sparse PBWT mitigates nagative biases from rare variants, and raises performance.      
