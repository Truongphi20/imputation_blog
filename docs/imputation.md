---
numbering:
    math: true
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

![](./static/imputation_selection_rules.png)

#### Sparse PBWT selection

## Summary
