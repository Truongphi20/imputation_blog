---
numbering:
    math: true
    figure: true
---

(posterior-content)=
# Posterior 

## Emission

```{math}
:label: allele-likelihood
\begin{cases}
\begin{aligned}

l_i  &= \frac{0.5 \cdot p(L_{i/\bar{i}}) + p(L_{i/i})}{p(L_{0/0})+p(L_{0/1})+p(L_{1/1})} \\
\mathcal{E}(a)  &= (l_0-l_1)(2\delta_{\text{m}}a - a -\delta_{\text{m}}) + l_0 

\end{aligned}
\end{cases}
```

Using the [genotype likelihoods](#genotype-likelihood), the allele emission probability $\mathcal{E}(a)$ at a given site is computed via Equation [](#allele-likelihood) for the downstream posterior algorithms. Here, the allele likelihood ($l_i$, where $i = 0$ denotes the reference allele and $i = 1$ denotes the alternative allele) incorporates allele support from the likelihoods of homozygous and heterozygous genotypes. Building on this, $\mathcal{E}(a)$ estimates the probability of observing allele $a$ ($a \in \{0,1\}$) given the base pileup. Notably, $\delta_{\text{m}}$ (set by `--err-imp`, default: $10^{-12}$, clamped to $[10^{-12}, 10^{-3}]$) is the imputation error rate, accounting for cases where the observed allele $a$ mismatches the expected allele.

In particular, at flat sites (see the [callout](#classifying-variants)), the allele likelihoods $l_i$ are split equally between the two alleles ($l_0 = l_1 = 0.5$) and floored at a minimum threshold (set by `--min-gl`, default: $10^{-10}$).

```{math}
:label: update-allele-likelihood
l_i = \frac{p(L_{i/t})}{p(L_{0/t}) + p(L_{1/t})}
```

Moreover, in subsequent iterations of the phasing loops, the allele likelihood $l_i$ is updated according to allele $t$ ($t \in \{0,1\}$) on the complementary strand at that site, conditioning on that strand's allele across the corresponding homozygous and heterozygous genotypes (Equation [](#update-allele-likelihood)).

(classifying-variants)=
:::{caution} Classifying variants
After [selecting states](#state-selection), polymorphic sites, including common variants as well as rare variants where any selected state carries a rare allele, are included in the imputation step. They are classified based on the sample's current most likely genotype: heterozygous sites, where the sample genotype is heterozygous (`0/1` or `1/0`); homozygous sites, corresponding to homozygous genotypes (`0/0` or `1/1`); and flat sites, where genotypes have equal likelihood and no single call is favored.

Note that rare and common variant labels are assigned using MAF thresholds computed during [reference panel preparation](#reading-inputs).
:::

## Alpha algorithm

```{math}
:label: alpha_formula
\begin{cases}
\begin{aligned}

\rho_k &= 1 - \exp \left( \frac{-4N_e \Delta d_k}{M} \right) \\
\alpha_{i}^{(k+1)} &= \underbrace{\left[ \frac{\alpha_{i}^{(k)}}{\sum\limits_{i}^{N}{\alpha_{i}^{(k)}}}(1-\bar{\rho}_{k}) + \frac{1}{N}\bar{\rho}_{k} \right]}_{\text{Transition probability}}\mathcal{E}_{(k+1)}(a_{(k+1)i})

\end{aligned}
\end{cases}
```

The posterior pass begins by computing $\alpha_{i}^{(k)}$, which represents the forward probability of the sample allele at site $k$ continuing along reference state $i$. The recursion is given in Equation [](#alpha_formula) and evaluated across polymorphic sites; the transition probability combines the chance of staying on the same reference haplotype with the probability of switching from other states.

Note that $\bar{\rho}_k$ represents the probability of a recombination event occurring between sites $k-1$ and $k$ (see the [callout](#explain-rho)), and $N$ is the number of states. In addition, the emission probability $\mathcal{E}_{(k+1)}$ at site $k+1$ is computed by taking the allele ($a_{(k+1)i}$) carried by reference state $i$ at site $k+1$ and applying the allele likelihood formula in Equation [](#allele-likelihood).

Notably, the alpha recursion is initialized using only the emission probability, and the emission probability is set to 1 at flat sites.

(explain-rho)=
:::{tip} Explain recombination probability ($\rho_k$)
The recombination probability $\rho_k$ is derived from the probability mass function (PMF) of the [Poisson distribution](https://en.wikipedia.org/wiki/Poisson_distribution), Equation [](#posson-pmf), which models the probability of observing $x$ events in a given interval when the average rate is $\lambda$.

```{math}
:label: posson-pmf
P(X = x) = \frac{\lambda^{x}e^{-\lambda}}{x!}
```

In this setting, in a population of $N_e$ individuals ($N_e$ is the effective population size, set by `--ne`, default: `100,000`), there are $4N_e \Delta d_k$ expected recombination events across the genetic interval of length $\Delta d_k$ (in Morgans) between site $k$ and the next site $k+1$. A diploid locus involves two parental haplotypes/loci ($2 \times 2 = 4$ possible recombination products). The expected number of recombination events per haplotype is obtained by dividing by the total number of haplotypes $M$.

By substituting the likelihood to $\lambda$ and 0 to $x$, which expects recombination does not occur in the considered range to Poisson PMF complement, the probability of the chance recombination occur at least once in between the two continuous sites on a haplotype is described by $\rho_k$ clamped in $[0,1]$.

Substituting this expected count for $\lambda$ and setting $x = 0$ (giving the probability of no recombination events in the interval) and taking the complement of the Poisson PMF yields the probability that at least one recombination event occurs between two consecutive sites on a haplotype, given by $\rho_k$ (clamped to $[0, 1]$).

Similarly, $\bar{\rho}_k$ represents the recombination probability over the interval from the previous site $k-1$ to the current site $k$.
:::

## Beta algorithm

```{math}
:label: beta-formula
\beta^{(k-1)}_i = \left[ \frac{\beta^{(k)}_i}{\sum\limits_{i}^{N}{\beta^{(k)}_i}}(1-\rho_k) + \frac{1}{N} \rho_k \right] \mathcal{E}_{(k-1)}(a_{(k-1)i})
```

The beta algorithm runs in reverse order across polymorphic sites. Like the alpha algorithm, it estimates the probability of continuing along a reference haplotype state to the adjacent site in the reverse direction while accounting for possible recombination events. Specifically, $\beta^{(k)}_i$ measures the probability that the allele at polymorphic site $k$ originated from state $i$. The transition probability uses the forward recombination probability $\rho_k$, and the emission probability is evaluated using the preceding allele ($a_{(k-1)i}$) in the backward pass.

As in the alpha algorithm, the beta recursion is initialized using only the emission probability, and the emission probability is set to 1 at flat sites.

```{math}
:label: hidden-probability
\begin{cases}
\begin{aligned}

\mathbb{S}(s,u) &= \frac{1+(-1)^{s+u}}{2} \\
H_u &= \frac{1}{\mathcal{E}(u)} \sum_{i}^{N}{\mathbb{S}(s_i,u) \alpha_i \beta_i}

\end{aligned}
\end{cases}
```

Next, the hidden probability $H_u$ combines the forward and backward probabilities across states to estimate the overall probability of allele $u$ on the sample haplotype at a given polymorphic site. As shown in Equation [](#hidden-probability), the selector function $\mathbb{S}$ selects states whose allele $s_i$ matches allele $u$ (with $u, s_i \in \{0, 1\}$).

```{math}
:label: observed-posterior-probability
\begin{cases}
\begin{aligned}

e(u,i) &= \frac{1+(1-2\delta_{\text{m}})(-1)^{u+i}}{2} \\ 
O_u    &=  \left[ H_0 e(u,0) + H_1 e(u,1) \right] l_u \\
P_u    &= \frac{O_u}{O_0 + O_1}

\end{aligned}
\end{cases}
```

Finally, observe likelihood $O_u$ provides the general apperance probability of allele $u$ at a polymorphic site, accounting for the prolonging hidden probability and the occuring likelihood from bam reads. The normalise of $O_u$ is represented by $P_u$, both shown in Equation [](#observed-posterior-probability). Noticeably, $\delta_{\text{m}}$ is the imputation error rate that observe and expected alleles mismatch, set by `--err-imp` (default: $10^{-12}$ clamped in $[10^{-12}, 10^{-3}]$). 

Finally, the observed likelihood $O_u$ gives the overall probability of allele $u$ at a polymorphic site, combining the hidden probability with the likelihood from the BAM reads. The normalized probability is given by $P_u$, as shown in Equation [](#observed-posterior-probability).

```{math}
:label: monomorphic_observe_prob
O_u = 
    \begin{cases}
        \delta_{\text{m}}l_u   & (a_m \neq u) \\
        (1-\delta_{\text{m}})l_u & (a_m = u)
    \end{cases}
```

At monomorphic sites, the observed likelihood is computed relative to the major allele ($a_m \in \{0,1\}$), which has the highest allele frequency at that site, as shown in Equation [](#monomorphic_observe_prob).

## Sampling haplotype

```{math}
:label: sampling-allele
\begin{cases}
\begin{aligned}

X &\sim \mathcal{U}(0, 1) \\
h &= 
    \begin{cases}
        0 & (X > P_0) \\
        1 & (X \le P_0)
    \end{cases}

\end{aligned}
\end{cases}
```

Ultimately, the allele ($h$) on a sample haplotype at a given site is sampled according to Equation [](#sampling-allele). Here, a random value $X$ is drawn from a uniform distribution ($\mathcal{U}$) over $[0, 1]$. The haplotype is assigned the reference allele (`0`) if $X$ exceeds the normalized probability $P_0$ for the reference allele; otherwise, it is assigned the alternative allele (`1`).

A complete code prototype of the posterior step is available in [posteriors.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/posteriors.py).