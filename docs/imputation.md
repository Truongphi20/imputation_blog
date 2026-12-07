---
numbering:
    math: true
    figure: true
---

(imputation-section)=
# Imputation

## Introduction

Genotype imputation is the prediction of missing genotypes for target haplotypes based on a high-density variant reference panel. Typically, imputation goes hand in hand with the phasing process, where phasing infers separated haplotypes and imputation derives the final genotypes. The imputation process can be conducted on diplotypes or separated haplotypes [@rubinacciGenotypeImputationMethods2020].

In the context of low-pass sequencing, imputation has to deal with initial probabilistic genotypes because of low coverage and interpolates missing variants from the reference panel. Leveraging the reference panel is required to achieve good accuracy, which drives up computational cost. GLIMPSE2 efficiently conducts both phasing and imputation by using a modified version of a Hidden Markov Model (HMM) [@li2003modeling], saving storage with modified PBWT algorithms [@durbinEfficientHaplotypeMatching2014], and reducing computational cost with linear-time sampling algorithms [@rubinacciEfficientPhasingImputation2021].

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

Initially, the [raw genotype likelihood](#genotype-likelihood) of samples are estimated from reads in the BAM file. In this step, two sets of criteria are utilized to discard poor alignments and artifacts, retain the primary alignment locations of reads, and assess the alignment orientation of paired-end reads. Subsequently, sample genotypes are estimated from base pileups of qualified aligned reads at specific variant positions in the reference panel.

The [phasing loops](#phasing-loops) are conducted to gradually improve the genotype estimates by performing two schemes of Gibbs sampling powered by the forward-backward (FB) algorithm, an inference method for Hidden Markov Models. In this model, reference haplotypes act as hidden states and sample alleles serve as observed emissions, with state transitions representing haplotype recombination occurring between reference haplotypes.

While the first scheme phases sample haplotypes by weighted sampling at each site using allele likelihoods from the FB algorithm, the second scheme performs diplotype imputation, estimating transition likelihoods of allele segments to enhance the linkage of estimates and fine-tune the estimated genotypes. Throughout the loops, haplotype states are consistently updated using the sparse PBWT algorithm to select highly relevant states for the newly recalibrated sample haplotypes.

Finally, the final genotype probabilities and allele likelihoods are used to derive attributes in the output file (see [](#output-attributes)).

## Summary

To summarize, the imputation process is performed by looping through haplotype phasing and adjusting genotypes on diplotypes. Gibbs sampling, while tracing back representative states, integrating realistic uncertainty and reducing biases, allows the model to explore alternative paths in the HMM and to converge to stable states. Additionally, stratifying variant types when selecting states using sparse PBWT mitigates negative biases from rare variants and improves performance.
