---
numbering:
    math: true
    figure: true
---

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

\text{INFO} = 1- \frac{\sum\limits_{i=1}^{S}{  \left( r_{0/1} + 4r_{1/1} - \text{DS}_i^2 \right)  } }{2S \cdot \text{AF} (1 - \text{AF})}

```