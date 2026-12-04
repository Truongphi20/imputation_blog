---
numbering:
    math: true
    figure: true
---

(output-attributes)=
# Output attributes

## Format field

### Phased genotypes (GT) 

Genotype phasing is based on the highest normalized unphased genotype likelihood ($r_{i/j}$) obtained after finishing the phasing loops described in the [](#main-stage) section. While homozygous genotypes (`0/0`, `1/1`) are assigned directly, the heterozygous `0/1` genotype is phased by comparing the normalized likelihoods (estimated in the [](#posterior-content) section) of the alternative allele across both strands ($P^{0}$ for the first strand and $P^{1}$ for the second strand), as shown in Equation [](#phasing-heterogeneous).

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

The genotype dosage represents the expected number of alternative alleles at a variant, computed from the unphased genotype likelihoods of heterozygous and homozygous-alternative genotypes according to Equation [](#genotype-dosage-formula).

### Genotype posteriors (GP)

```{math}
:label: genotype-posteriors-formula
\text{GP}_{i/j} = r_{i/j}
```

The genotype posterior values for the three genotypes in the FORMAT field of the output file are populated with the corresponding unphased genotype likelihoods, as defined in Equation [](#genotype-posteriors-formula).

## Info sub-fields

### Alternative allele frequency (RAF, AF)

|         |   RAF   |   AF    |
|:-----   |:--------|:--------|
| Formula | $\text{RAF} = C_1/(C_0 + C_1)$ | $\text{AF} = \left(\sum_{i=1}^{S}{\text{DS}_i}\right)/2S$ |
| Meaning | Alternative allele frequency in the reference panel | Estimated alternative allele frequency across imputed sample haplotypes |

At each variant, two types of alternative allele frequencies are reported: (1) RAF, the ratio of the alternative allele count ($C_1$) to the total number of alleles in the reference panel; and (2) AF, which represents the normalized dosage of alternative alleles across all imputed sample haplotypes (where $S$ is the number of imputed samples).

### Quality score (INFO)

```{math}
:label: info-formula

\text{INFO} = 1- \frac{\sum\limits_{i=1}^{S}{  \left( r^{i}_{0/1} + 4r^{i}_{1/1} - \text{DS}_i^2 \right)  } }{2S \cdot \text{AF} (1 - \text{AF})}

```

The info score (`INFO`) measures the dispersion of genotype predictions across samples. Its value ranges from 0 (highly dispersed/uncertain predictions) to 1 (highly concentrated/certain predictions). This scalar is commonly used in IMPUTE-family algorithms and as a filtering metric in downstream [GWAS](https://www.genome.gov/genetics-glossary/Genome-Wide-Association-Studies-GWAS) analyses [@rubinacciGenotypeImputationMethods2020].

:::{tip} INFO score deriving

The numerator of the INFO score originates from the alternative variance formula, Equation [](#info-score-formula), which measures how widely a random variable $X$ is distributed around its mean in the population. Here, $\mathbb{E}$ denotes the [expected value](https://en.wikipedia.org/wiki/Expected_value) of a discrete random variable.

```{math}
:label: info-score-formula
\text{Var}(X) = \mathbb{E}[X^2] - [\mathbb{E}(X)]^2
```

Here, the population consists of the sets of three genotype posterior probabilities ($r_{0/0}$, $r_{0/1}$, $r_{1/1}$) representing the probabilities of alternative allele counts of a sample at a given variant. The expansion for total samples is shown in Equation [](#numberator-prove).

```{math}
:label: numberator-prove
\begin{aligned}
\text{Var}(\{r_{0/0}, r_{0/1}, r_{1/1}\}) &= \sum\limits_{i=1}^{S}{\left( 1^2 r^{i}_{0/1} + 2^2 r^{i}_{1/1} \right)} - \left[ \sum\limits_{i=1}^{S}{\left( r^{i}_{0/1} + 2r^{i}_{1/1} \right)} \right]^2 \\
                                                      &= \sum\limits_{i=1}^{S}{  \left( r^{i}_{0/1} + 4r^{i}_{1/1} - \text{DS}_i^2 \right)  }
\end{aligned}
```

The denominator is the variance of binomial sampling under Hardy-Weinberg equilibrium, Equation [](#denominator-variance), which serves as a baseline dispersion level for predictions [@rubinacciGenotypeImputationMethods2020].

```{math}
:label: denominator-variance
\sigma^2_{\text{hw}} = 2S \cdot \text{AF} (1 - \text{AF})
```

In general, the INFO score formula measures the observed dispersion of predictions scaled by their expected baseline dispersion. Taking the complement of this variance ratio ensures that higher values indicate greater imputation certainty.

:::