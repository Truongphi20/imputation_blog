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

### Genotype likelihood estimation 

![](./static/genotype_likelihood.png)

According to positions of variants in reference panel, base stacks are determined by base calls of reads in the bam file, which were already mapped on the same reference genome, at that positions. Each base call in the stack carrying quality score ([Phred score](https://en.wikipedia.org/wiki/Phred_quality_score)) through sequencing process. Both base calls and quality score are ultilized to estimate genotypes for sample at these variant positions.  

:::{math}
:label: geno-llh
\begin{cases}
\begin{aligned}

\epsilon_k &= 10^{-0.1Q_k} \\
L_{(n,n)} &= \sum_{k \in \{n\} }{D_k \log(1-\epsilon_k)} + \sum_{k \notin \{n\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)} \\
L_{(n,m)} &= \sum_{k\in\{n,m\}}{D_k \log \left(\frac{1}{2} - \frac{\epsilon_k}{3} \right)} + \sum_{k\notin \{n,m\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)}

\end{aligned}
\end{cases}
:::

The genotype likelihood scores of homogenous genotype - $L_{(n,n)}$, and heterogenous genotype - $L_{(n,m)}$, where $n,m \in \{\text{A},\text{T},\text{G},\text{C}\}$, are introduced by Equation [](#geno-llh). In each base stack, error probability of the base $k$ ($\epsilon_k$) representing the chance that the call of this base is wrong, is derived directly from its Phred score ($Q_k$). Similarly, both types of likelihood scores include two addends, the probability that base $k$ originates from this genotype and the chance that it originates from the other possible genotypes. Notably, $D_k$ is the frequency of base $k$ in the stack, which strengthens signal of highly frequent calls. Note that $L_{(n,m)} = L_{(m,n)}$.

Based on alleles (reference and alternative) of variants on the panel, genotype likelihood (GL) of three genotypes at each variant is called out. The completed prototype of this method can be found in [nu2genotype.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/nu2genotype.py).  

### Phasing loops


#### State selection

```{figure} ./static/imputation_selection_rules.png
:label: imputation_selection_rules

The changes of query zones along reading the sparse PBWT structure across target haplotypes. (a) Transforming while reading through common variants (green bands), (b) being at the transition border between a common chunk and the next rare chunk (red bands), (c) query zones narrow down in rare variants, (d) Transformations go from a rare chunk to the next common chunk.  
```

Based on the data structure which compressed allele type and length of identical intervals across haplotypes in the reference panel while performing sparse PBWT in [](#panel-preparation) section, the PBWT structure is quickly cached while tracking query zones included selected reference haplotypes for each target haplotypes (estimated from the bam file reads). "query zone" is the group of selected reference haplotypes homologous with the target haplotype at a interval of the variants during querying, which is altered from [PBWT algorithm 5](https://truongphi20.github.io/pbwt/posts/pbwt-core/algorithm_25.html) [@durbinEfficientHaplotypeMatching2014].

:::{tip} How sparse PBWT is cached?
haha
:::

The process is likewise the flow of performing of spare PBWT. Exeptionally, the narrow-down way of query zones is specified according to the stages throughout the variants, which shown in the [](#imputation_selection_rules).

a. Travel through common variants 

b. Reach a rare variant chunk

c. Travel through rare variants 

d. Tranform from a rare chunk to a common chunk

## Summary
