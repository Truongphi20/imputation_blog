---
numbering:
    math: true
    figure: true
---

# Phasing loops

![](./static/phase_loop_overview.png)


The phasing loops constitutes three consecutive stages: (1) initial stage priming the loops with early parameters; (2) burn-in stage running many iterations to converge the result and reduce errors; (3) main stage recording the output when the loops are quite stable. By default, the numbers of iterations in each stage are 1, 5, 15 correspondingly. In which, the iteration counts of burn-in and main stages can be set by parameters `--burnin`, and `--main`. 

## Initial stage

In the beginning of the initial stage, states which are haplotypes in the reference panel assumed to be highly related with the sample diplotype are constrained random selected based on the genotype estimates for samples in [](#genotype-likelihood) section.   

```{math}
:label: genotype-proportion
\begin{cases}
\begin{aligned}

p(x) &= 10^{-0.1x} \\
y_{i/j} &= \left( \frac{3-(-1)^{i+j}}{2} \right) \frac{p(L_{i/j}) f_i f_j}{p(L_{0/0})f^2_0 + 2p(L_{0/1}) f_0 f_1 + p(L_{1/1})f^2_1}

\end{aligned}
\end{cases}
```
The genotype likelihood proportions of triplet genotypes at each variant ($y_{i/j}$, $(i,j) \in \{(0,0),(0,1),(1,1)\}$) are computed following Equation [](#genotype-proportion) meaning the overall genotype likelihood from both sample and reference panel sides. In which, $p(x)$ is unPred function unscaling logaric likelihood, $L_{i/j}$ is likelihood genotype estimated from reads in the bam file, and $f_i$ stands for the frequency of allele $i$ at the variant.

Only rare haplotype sets of uncertain variants, where the likelihood of major-allele homogenous genotype ($m/m$) are not dominant ($y_{m/m} < y_{0/1} + y_{(2-m)/(2-m)}$), are merged to become the initial states for imputation loops. Particularly, states are randomly sampled a subset from each rare haplotype set to ensure the fairness and the number of initial states is not exceed 80% of the expected number (set in `--Kinit`, default: `1,000`).     


## Burn-in stage


## Main stage