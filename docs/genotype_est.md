---
numbering:
    math: true
    figure: true
---

(genotype-likelihood)=
# Genotype likelihood estimation 

## Reading reads

To estimate likelihood genotypes for samples, reads in the input bam file is utilized. At first, reads meet following criteria are ignored while reading: (1) unmapped reads; (2) not being the primary alignment (the second mapping of a pair of reads); (3) being labeled as QC failures by sequencing flatforms; (4) marked as optical or duplicates PCR; (5) The Phred score of mapping quality bellows the threshold (set by `--mapq`, default: `10`). Noticeably, duplicate and QC failure criteria can be adjusted by option `--keep-duplicates` and `--keep-failed-qc`.

Within filtered reads, only pair-end reads are considered. These pair-end reads are filtered again with extenting criteria: (1) orphan reads, whose their mate read ummatch, are discarded; (2) two reads are on the same chromosome; (3) Reads in pair have direction opposite with one another; (4) Alignment is considered when the first read on the forward strand and the second read on the backward strand; (5) Pair of reads are properly aligned with the aligner. The orphan adoptions of pair-end reads and chromosome verifying (criterion 1 and 2) can be modified by option `--keep-orphan-reads`, and `--ignore-orientation`. Moreover, the proper pair checking can be disable by the option `--check-proper-pairing`. 

Qualified reads are considered to construct pileups of alleles used for genotype likelihood estimate. 

## Genotype likelihood
```{figure} ./static/genotype_likelihood.png
:label: genotype_likelihood
:width: 80%
Genotype estimate based on sequencing reads
```

According to positions of variants in reference panel, pileups are determined by base calls of reads in the bam file, which were already mapped on the same reference genome, at that positions. Each base call in the stack carrying quality score ([Phred score](https://en.wikipedia.org/wiki/Phred_quality_score)) through sequencing process. Both base calls and quality score are ultilized to estimate genotypes for sample at these variant positions.  

:::{math}
:label: geno-llh
\begin{cases}
\begin{aligned}

\log(\epsilon_k) &= -0.1Q_k \\
L_{(n,n)} &= \sum_{k \in \{n\} }{D_k \log(1-\epsilon_k)} + \sum_{k \notin \{n\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)} \\
L_{(n,m)} &= \sum_{k\in\{n,m\}}{D_k \log \left(\frac{1}{2} - \frac{\epsilon_k}{3} \right)} + \sum_{k\notin \{n,m\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)}

\end{aligned}
\end{cases}
:::

The genotype likelihood scores of homogenous genotype - $L_{(n,n)}$, and heterogenous genotype - $L_{(n,m)}$, where $n,m \in \{\text{A},\text{T},\text{G},\text{C}\}$, are introduced by Equation [](#geno-llh). In each base stack, error probability of the base $k$ ($\epsilon_k$) representing the chance that the call of this base is wrong, is derived directly from its Phred score ($Q_k$). Similarly, both types of likelihood scores include two addends, the probability that base $k$ originates from this genotype and the chance that it originates from the other possible genotypes. Notably, $D_k$ is the frequency of base $k$ in the stack, which strengthens signal of highly frequent calls. Note that $L_{(n,m)} = L_{(m,n)}$.

Based on alleles (reference and alternative) of variants on the panel, genotype likelihood (GL) of three genotypes at each variant is called out. The completed prototype of this method can be found in [nu2genotype.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/nu2genotype.py). 