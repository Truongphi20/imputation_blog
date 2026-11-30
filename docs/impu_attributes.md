---
numbering:
    math: true
    figure: true
---

# Output attributes

## Format field

### Phased genotypes (GT) 

The genotype phasing is based on the most unphased-genetype likelihood ($r_{i/j}$) normalised after finished the the phasing loops mentioned in the [](main-stage) section. While homogeneous genotypes (`0/0`, `1/1`) are assingned directly, the genotype `0/1` is phased by comparing normalised allele likelihood (estimated in the [](#posterior-content) section) of alternative allele on both strands ($P^{0}$ of the first strand, $P^{1}$ of the second strand) following Equation [](#phasing-heterogeneous). 

```{math}
:label: phasing-heterogeneous
0/1 \rightarrow \begin{cases}
    0|1 & (P^{1}_{1} > P^{0}_{1}) \\
    1|0 & (P^{1}_{1} \le P^{0}_{1})
\end{cases}
```

### Genotype dosage (DS)

```{math}
:label: genotype-dosage
\text{DS} = r_{0/1} + 2 r_{1/1}
```

The genotype dosage carries probability of alternative allele in a variance inferred from unphased-genetype likelihood of heterogeneous and alternative homogenous genotypes, Equation [](#genotype-dosage).

### Genotype posteriors (GP)

## Info sub-fields