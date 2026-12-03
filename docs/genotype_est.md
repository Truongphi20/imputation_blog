---
numbering:
    math: true
    figure: true
---

(genotype-likelihood)=
# Genotype likelihood estimation 

## Read filtering

To estimate genotype likelihoods for samples, reads in the input BAM file are utilized. First, reads meeting the following criteria are ignored while reading: (1) unmapped reads; (2) non-primary alignments; (3) reads labeled as QC failures by sequencing platforms; (4) reads marked as optical or PCR duplicates; and (5) reads whose mapping quality Phred score falls below the threshold (set by --mapq, default: 10). Notably, the duplicate and QC-failure filters can be adjusted using the `--keep-duplicates` and `--keep-failed-qc` options.

Among the filtered reads, only paired-end reads are considered. These paired-end reads are filtered further with additional criteria: (1) orphan reads whose mate is unmapped are discarded; (2) the two reads must map to the same chromosome; (3) reads in a pair must have opposite orientations; (4) the first read aligns to the forward strand and the second read aligns to the reverse strand; and (5) the read pair is properly aligned according to the aligner. The handling of orphan paired-end reads and same-chromosome checking (criteria 1 and 2) can be modified with the `--keep-orphan-reads` and `--ignore-orientation` options. Moreover, proper-pair checking can be toggled with the `--check-proper-pairing` option.

Qualified reads are then used to construct allele pileups for genotype likelihood estimation. 

## Genotype likelihood
```{figure} ./static/genotype_likelihood.png
:label: genotype_likelihood
:width: 80%
Genotype estimate based on sequencing reads
```

At the positions of variants in the reference panel, pileups are determined from the base calls of filtered reads in the BAM file that are already mapped to the same reference genome at those positions. Each base call in the stack carries a quality score ([Phred score](https://en.wikipedia.org/wiki/Phred_quality_score)) from the sequencing process. Both base calls and quality scores are utilized to estimate genotypes for the sample at these variant positions.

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

The genotype likelihood scores for homozygous genotypes, $L_{(n,n)}$, and heterozygous genotypes, $L_{(n,m)}$, where $n,m \in \{\text{A},\text{T},\text{G},\text{C}\}$, are defined in Equation [](#geno-llh). In each base stack, the error probability of base $k$ ($\epsilon_k$), representing the chance that this base call is wrong, is derived directly from its Phred score ($Q_k$). Similarly, both likelihood scores include two terms: the probability that base $k$ originates from this genotype and the chance that it originates from the other possible genotypes. Notably, $D_k$ is the frequency of base $k$ in the stack, which strengthens the signal of high-frequency calls. Note that $L_{(n,m)} = L_{(m,n)}$.

Based on the reference and alternative alleles of variants in the panel, the genotype likelihoods (GLs) of the three genotypes at each variant are computed. A complete prototype of this method can be found in [nu2genotype.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/nu2genotype.py).