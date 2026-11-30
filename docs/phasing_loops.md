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

Thereafter, two haplotype strands, have not been stated, of the sample are separately sampled using forward-backward algorithms, a method for Hidden Markov Model (HMM). The strand gained after sampling is called [posterior](#posterior-content). In the model, the sample strand is assumed inheriting chunks of alleles from selected states when [recombination events](https://en.wikipedia.org/wiki/Genetic_recombination) occuring. By operating allele likelihood throughout the performance, alleles are weighted sampled obligating Gibbs scheme and reducing biases.

Continuously, the genotypes are recalibrated ([rephasing haplotypes](#rephasing-haplotypes-content)) with a second run of forward-backward algorithms as diploid imputation. In which, the likelihood unit is scaled up to segments of alleles elevating the continuity of estimates while maintaining the fairness avoiding local optimum (only accounting for the most likelihood neigbour transition) with Gibbs sampling in tracebacks. 

The new diplotype enters the next loop of the next stage.   

## Burn-in stage

The new stage starts with [selecting states](#state-selection) for the new estimated diplotype. According to the sparse PBWT data structure prepared in the [panel preparation](#panel-preparation) section, a collection of reference haplotype highly similar with the target haplotype is labelled as a new state set. The new set of states are utilized for sampling a new pair of [posteriors](#posterior-content) and fine-tuning the diplotype with the [rephasing step](#rephasing-haplotypes-content). This circle is conducted couples of times to stablize diplotype and enhance the confidence.         

(main-stage)=
## Main stage

Likewise the burn-in stage, iterations of the main stage travel through [state selection](#state-selection) utilizing sparse PBWT algorithm to selecting similar reference haplotypes and sampling two strands of the sample in the [posteriors](#posterior-content) step before recalibrating diplotype again by [rephasing process](#rephasing-haplotypes-content). Except that the normalised likelihood of observed alleles after performing posteriors are collected to estimate genotype likelihood when the phasing loops finished.     

```{math}
:label: average-genotype-likelihood
\begin{cases}
\begin{aligned}

g_{i/j} &= P^{0}_i P^{1}_j + \left(\frac{1-(-1)^{i+j}}{2} \right) P^{1}_i P^{0}_j \\
r_{i/j} &= \frac{1}{K}\left[ k + \sum_{i=k}^{K}{\frac{g^{(i)}_{i/j}}{g^{(i)}_{0/0}+g^{(i)}_{0/1}+g^{(i)}_{1/1}}} \right]

\end{aligned}
\end{cases}
```

As Equation [](#average-genotype-likelihood), unphased genotype likelihood ($g_{i/j}$) at a variant is constituted from combinations of normalised allele-observed likelihood on two strands of the sample ($P^{0}$ of the first strand, $P^{1}$ of the second strand). Assuming the number of iterations in main stage is $K$, normalised unphased genetype likelihood ($r_{i/j}$) accumulates proportion of corresponding $g_{i/j}$ throughout the main iterations ($i$) since that variant qualified at the $k$-th loop. A variant is considered as qualified when the probability of genotype `0/0` is no longer overdominant (proportion exceeds 0.99999). $k$ is the catch-up addend to be fairly normalised by the total main-loop number $K$.             