---
numbering:
    math: true
    figure: true
---

(output-attributes)=
# Output attributes

## Format field

### Phased genotypes (GT) 

The genotype phasing is based on the most unphased-genetype likelihood ($r_{i/j}$) normalised after finished the the phasing loops mentioned in the [](#main-stage) section. While homogeneous genotypes (`0/0`, `1/1`) are assingned directly, the genotype `0/1` is phased by comparing normalised allele likelihood (estimated in the [](#posterior-content) section) of alternative allele on both strands ($P^{0}$ of the first strand, $P^{1}$ of the second strand) following Equation [](#phasing-heterogeneous). 

```{math}
:label: phasing-heterogeneous
0/1 \rightarrow \begin{cases}
    0|1 & (P^{1}_{1} > P^{0}_{1}) \\
    1|0 & (P^{1}_{1} \le P^{0}_{1})
\end{cases}
```

### Genotype dosage (DS)

```{math}
:label: genotype-dosage-formula
\text{DS} = r_{0/1} + 2 r_{1/1}
```

The genotype dosage carries probability of alternative allele in a variance inferred from unphased-genetype likelihood of heterogeneous and alternative homogenous genotypes, Equation [](#genotype-dosage-formula).

### Genotype posteriors (GP)

```{math}
:label: genotype-posteriors-formula
\text{GP}_{i/j} = r_{i/j}
```

Genotype posteriors values of three genotypes in the format field of the output file is filled with corresponding unphased-genetype likelihood as Equation [](#genotype-posteriors-formula).

## Info sub-fields

### Alternative allele frequency (RAF, AF)

|         |   RAF   |   AF    |
|:-----   |:--------|:--------|
| Formula | $\text{RAF} = C_1/(C_0 + C_1)$ | $\text{AF} = \left(\sum_{i=1}^{S}{\text{DS}_i}\right)/2S$ |
| Meaning | Alternative allele frequency in the reference panel | Alternative allele dosage frequency across sample haplotypes |

At each variance, two types of alternative allele frequency are offered: (1) RAF, ratio of alternative allele count ($C_1$) over the total number of alleles; (2) AF, accounts for the normalised dosage of alternative alleles across all haplotypes ($S$ is the number of imputed samples).  

### Quality score (INFO)

```{math}
:label: info-formula

\text{INFO} = 1- \frac{\sum\limits_{i=1}^{S}{  \left( r^{i}_{0/1} + 4r^{i}_{1/1} - \text{DS}_i^2 \right)  } }{2S \cdot \text{AF} (1 - \text{AF})}

```

Info-score (`INFO`) measures dispersion of genotype prediction across samples. The range of info-score from 0 - scatter prediction, to 1 - highly concentrating. This scalar has been commonly used in IMPUTE algorithms and as a filter layer for [GWAS](https://www.genome.gov/genetics-glossary/Genome-Wide-Association-Studies-GWAS) calculation [@rubinacciGenotypeImputationMethods2020]. 

:::{tip} INFO score deriving

The numerator of info-score originates from alternative variance formula, Equation [](#info-score-formula), which measures how scatter variable $X$ distributed from the mean in the population. $\mathbb{E}$ is [expected value formula](https://en.wikipedia.org/wiki/Expected_value) for discrete random variable.

```{math}
:label: info-score-formula
\text{Var}(X) = \mathbb{E}[X^2] - [\mathbb{E}(X)]^2
```

From which, the population here consists of sets of three genotype ($r_{0/0}$, $r_{0/1}$, $r_{1/1}$) predictions for appearance of alternative alleles across samples at a certain variant. The expansion follows Equation [](#numberator-prove).

```{math}
:label: numberator-prove
\begin{aligned}
\text{Var}(\{r^{i}_{0/0}, r^{i}_{0/1}, r^{i}_{1/1}\}) &= \sum\limits_{i=1}^{S}{\left( 1^2 r^{i}_{0/1} + 2^2 r^{i}_{1/1} \right)} + \sum\limits_{i=1}^{S}{\left( r^{i}_{0/1} + 2r^{i}_{1/1} \right)} \\
                                                      &= \sum\limits_{i=1}^{S}{  \left( r^{i}_{0/1} + 4r^{i}_{1/1} - \text{DS}_i^2 \right)  }
\end{aligned}
```

The dominator is the variance of binomial Hardy-Weinberg sampling, Equation [](#dominator-variance), interpreting as a standard dispersion level of predictions [@rubinacciGenotypeImputationMethods2020].

```{math}
:label: dominator-variance
\sigma^2_{\text{hw}} = 2S \cdot \text{AF} (1 - \text{AF})
```

In general, the formula of info-score measures dispersion level of prediction scaled by an intrinsic dispersion. The complement of variance ratio is for ascendant assessment. 

:::