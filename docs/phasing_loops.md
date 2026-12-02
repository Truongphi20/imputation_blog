---
numbering:
    math: true
    figure: true
---

(phasing-loops)=
# Phasing loops

![](./static/phase_loop_overview.png)

The phasing loops constitute three consecutive stages: (1) the initial stage, which primes the loops with early parameters; (2) the burn-in stage, which runs multiple iterations to converge the estimates and reduce errors; and (3) the main stage, which records the output probabilities once the loops have stabilized. By default, the number of iterations for each stage is 1, 5, and 15, respectively. Specifically, the iteration counts for the burn-in and main stages can be set using the parameters `--burnin` and `--main`.

## Initial stage

At the beginning of the initial stage, states, haplotypes in the reference panel assumed to be closely related to the sample diplotype, are selected via constrained random sampling based on the genotype estimates from the [](#genotype-likelihood) section.

```{math}
:label: genotype-proportion
\begin{cases}
\begin{aligned}

p(x) &= 10^{-0.1x} \\
y_{i/j} &= \left( \frac{3-(-1)^{i+j}}{2} \right) \frac{p(L_{i/j}) f_i f_j}{p(L_{0/0})f^2_0 + 2p(L_{0/1}) f_0 f_1 + p(L_{1/1})f^2_1}

\end{aligned}
\end{cases}
```
The genotype likelihood proportions for the three possible genotypes at each variant ($y_{i/j}$, $(i,j) \in \{(0,0),(0,1),(1,1)\}$) are computed according to Equation [](#genotype-proportion), representing the overall genotype likelihood incorporating information from both the sample and the reference panel. Here, $p(x)$ is the un-Phred function that unscales Phred-scaled log-likelihoods, $L_{i/j}$ is the genotype likelihood estimated from reads in the BAM file, and $f_i$ stands for the frequency of allele $i$ at the variant.

Only rare haplotype sets of uncertain variants, where the likelihood of the major-allele homozygous genotype ($m/m$) is not dominant ($y_{m/m} < y_{0/1} + y_{(2-m)/(2-m)}$), are merged to form the initial states for the imputation loops. Specifically, a subset of states is randomly sampled from each set of haplotypes obtaining rare allele of uncertain variants to ensure fairness, and the total number of initial states does not exceed 80% of the target number (set by `--Kinit`, default: `1,000`).

Thereafter, the two unphased haplotype strands (have not been physically defined) of the sample are separately sampled using the forward-backward algorithm. Each haplotype strand obtained after sampling is referred to as a [posterior](#posterior-content). In the model, each sample strand is assumed to inherit chunks of alleles from selected states as [recombination events](https://en.wikipedia.org/wiki/Genetic_recombination) occur. By operating allele likelihoods throughout the performance, alleles are selected via weighted sampling following a Gibbs scheme, which reduces bias.

Subsequently, the genotypes are recalibrated ([rephasing haplotypes](#rephasing-haplotypes-content)) with a second run of the forward-backward algorithm for diploid imputation. In this step, the likelihood unit is scaled up to segments of alleles, enhancing the continuity of estimates while preserving diversity and avoiding local optima (which would occur if only the most likely neighboring transition were chosen) by using Gibbs sampling during traceback.

The new diplotype enters the next loop of the next stage.

## Burn-in stage

The new stage starts with [selecting states](#state-selection) for the new estimated diplotype. According to the sparse PBWT data structure prepared in the [panel preparation](#panel-preparation) section, a collection of reference haplotype highly similar with the target haplotype is labelled as a new state set. The new set of states are utilized for sampling a new pair of [posteriors](#posterior-content) and fine-tuning the diplotype with the [rephasing step](#rephasing-haplotypes-content). This circle is conducted couples of times to stablize diplotype and enhance the confidence.         

(main-stage)=
## Main stage

Likewise the burn-in stage, iterations of the main stage travel through [state selection](#state-selection) utilizing sparse PBWT algorithm to selecting similar reference haplotypes and sampling two strands of the sample in the [posteriors](#posterior-content) step before recalibrating diplotype again by [rephasing process](#rephasing-haplotypes-content). Except that the normalised likelihood of observed alleles after performing posteriors are collected to estimate genotype likelihood when the phasing loops finished. The collections are averaged to intergrate uncertainty over iterations.    

```{math}
:label: average-genotype-likelihood
\begin{cases}
\begin{aligned}

g_{i/j} &= P^{0}_i P^{1}_j + \left(\frac{1-(-1)^{i+j}}{2} \right) P^{1}_i P^{0}_j \\
r_{i/j} &= \frac{1}{K}\left[ \sum_{i=1}^{K}{\frac{g^{(i)}_{i/j}}{g^{(i)}_{0/0}+g^{(i)}_{0/1}+g^{(i)}_{1/1}}} \right]

\end{aligned}
\end{cases}
```

As Equation [](#average-genotype-likelihood), unphased genotype likelihood ($g_{i/j}$) at a variant is constituted from combinations of normalised allele-observed likelihood on two strands of the sample ($P^{0}$ of the first strand, $P^{1}$ of the second strand). Assuming the number of iterations in main stage is $K$, normalised unphased genetype likelihood ($r_{i/j}$) accumulates proportion of corresponding $g_{i/j}$ throughout the main iterations ($i$). A variant is considered as qualified when the probability of genotype `0/0` is no longer overdominant (proportion exceeds 0.99999).             